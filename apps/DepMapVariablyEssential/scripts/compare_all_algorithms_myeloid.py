import os
import sys
import numpy as np
import pandas as pd
from pathlib import Path
import gseapy as gp
import json

# Add project root to path to ensure imports work
root_dir = Path(__file__).resolve().parent.parent.parent.parent
sys.path.append(str(root_dir))

from shared_utils.python.config_loader import load_config, require_release_data
from shared_utils.python.depmap_cleaner import standardize_columns

from apps.DepMapVariablyEssential.modules.legacy_variability import (
    calculate_variability,
)
from apps.DepMapVariablyEssential.modules.decision_boundaries import (
    resolve_control_symbols,
    compute_boundaries_from_sets,
)
from apps.DepMapVariablyEssential.modules.normalized_pca_variability import (
    calculate_pca_variability,
    calculate_rpca_variability,
    calculate_ppca_variability
)
from apps.DepMapVariablyEssential.modules.likelihood_1d_variability import compute_likelihood_1d_variability
from apps.DepMapVariablyEssential.modules.classifier_variability import (
    calculate_lr_variability,
    calculate_gda_variability,
    calculate_svm_variability
)
from apps.DepMapVariablyEssential.modules.ground_truth import get_ground_truth_sets

def run_gsea_evaluation(ranked_genes, ess_set, non_ess_set):
    """
    Runs gseapy.prerank on a pandas Series of ranked genes (gene: score)
    against the ground truth essential and non-essential gene sets.
    """
    gene_sets = {
        'essential': ess_set,
        'non_essential': non_ess_set
    }
    
    # Sort in descending order (highest score at the top)
    ranked_genes_sorted = ranked_genes.sort_values(ascending=False)
    
    res = gp.prerank(
        rnk=ranked_genes_sorted,
        gene_sets=gene_sets,
        outdir=None,
        permutation_num=1000,
        min_size=1,
        max_size=10000,
        pheno_pos='Pos',
        seed=42,
        verbose=False
    )
    
    return res.res2d

def main():
    print("======================================================================")
    # MANDATORY INTEGRITY WARNING
    print("DO NOT CHEAT. All implementations must be genuine. DO NOT")
    print("hardcode test results, create dummy/facade implementations, or")
    print("circumvent the intended task. A Forensic Auditor will independently")
    print("verify your work. Integrity violations WILL be detected and your")
    print("work WILL be rejected.")
    print("======================================================================\n")
    
    print("=== Evaluating Variably Essential Gene algorithm variants "
          "(boundary, PCA family, likelihood, ML) ===")
    
    # 1. Load config and Data
    cfg = load_config()
    require_release_data('DEPMAP25Q3', cfg)
    raw_dir = Path(cfg['DIRECTORIES']['DATA_RAW_DEPMAP25Q3'])
    files_cfg = cfg['DATASETS']['DEPMAP25Q3']['FILES']
    
    print("Loading datasets...")
    model_df = pd.read_csv(raw_dir / files_cfg['MODEL'])
    gene_df = pd.read_csv(raw_dir / files_cfg['GENE_METADATA'])
    common_controls = pd.read_csv(raw_dir / files_cfg['COMMON_ESSENTIAL_CONTROLS'])
    noness_controls = pd.read_csv(raw_dir / files_cfg['NONESSENTIAL_CONTROLS'])
    
    print("Loading CRISPRGeneEffect.csv...")
    effect_df = pd.read_csv(raw_dir / files_cfg['CRISPR_GENE_EFFECT'], index_col=0)
    
    print("Loading Expression matrix...")
    expr_df = pd.read_csv(raw_dir / files_cfg['EXPRESSION_TPM'])
    
    # 2. Clean Columns
    clean_cols = [col.split()[0] for col in effect_df.columns]
    effect_df.columns = clean_cols
    
    metadata_cols = {'Unnamed: 0', 'SequencingID', 'ModelID', 'IsDefaultEntryForModel', 'ModelConditionID', 'IsDefaultEntryForMC'}
    expr_cols = [col.split()[0] if col not in metadata_cols else col for col in expr_df.columns]
    expr_df.columns = expr_cols
    
    # 3. Clean CRISPR dataset (remove genes missing in > 300 cell lines) globally to match baseline
    na_counts = effect_df.isna().sum(axis=0)
    genes_to_keep = na_counts[na_counts <= 300].index
    effect_df = effect_df[genes_to_keep]
    
    # Define target cell lines (Myeloid cancer cell lines)
    myeloid_cl = model_df[
        (model_df['OncotreeLineage'] == 'Myeloid') & 
        (model_df['OncotreePrimaryDisease'] != 'Non-Cancerous')
    ]['ModelID'].tolist()
    
    target_cell_lines = sorted(set(myeloid_cl) & set(effect_df.index))
    print(f"Target cohort size: {len(target_cell_lines)}")
    
    # 4. Define common essentials and non-essentials for target cell lines
    ess_clean, non_ess_clean, _ = get_ground_truth_sets(
        effect_subset=effect_df.loc[target_cell_lines],
        expr_subset=expr_df[expr_df['ModelID'].isin(target_cell_lines)],
        valid_cl=target_cell_lines
    )

    # 4b. Gene sets + cohorts that drive the boundary-based algorithms.
    #     ess_clean / non_ess_clean (above, on the full target cohort) are reused
    #     by the ML, likelihood, and PCA-family algorithms.
    cancer_cl = model_df[model_df['OncotreePrimaryDisease'] != 'Non-Cancerous']['ModelID'].tolist()
    global_cl = sorted(set(cancer_cl) & set(effect_df.index))

    # Static control gene sets resolved from the passed-in control files.
    ess_static = sorted(set(resolve_control_symbols(common_controls, gene_df)) & set(effect_df.columns))
    non_ess_static = sorted(set(resolve_control_symbols(noness_controls, gene_df)) & set(effect_df.columns))

    # Dynamic lineage-inferred sets on the expression-backed target cohort
    # (restricted to lines with expression data, matching historical dynamic behavior).
    dynamic_cl = sorted(set(target_cell_lines) & set(expr_df['ModelID']))
    ess_dyn, non_ess_dyn, _ = get_ground_truth_sets(
        effect_subset=effect_df.loc[dynamic_cl],
        expr_subset=expr_df[expr_df['ModelID'].isin(dynamic_cl)],
        valid_cl=dynamic_cl
    )
    
    results_dict = {'SYMBOL': effect_df.columns}
    raw_scores_df = pd.DataFrame(results_dict)
    gsea_scores_df = pd.DataFrame(results_dict)
    
    gsea_records = []
    
    def process_and_run_gsea(algo_name, metric_name, gene_scores):
        """
        Takes raw scores (pandas Series aligned to effect_df.columns), adds tie-breaking noise,
        saves to results_df, runs GSEA, and logs.
        """
        print(f"\nProcessing {algo_name} ({metric_name}) for GSEA...")
        
        # Save raw scores to raw_scores_df
        raw_col_name = f"{algo_name}_{metric_name}_score"
        raw_scores_df[raw_col_name] = raw_scores_df['SYMBOL'].map(gene_scores.to_dict())
        
        # Add infinitesimal noise to break ties without disrupting distribution
        np.random.seed(42)
        noise = np.random.normal(0, 1e-9, len(gene_scores))
        gsea_score_with_noise = gene_scores + noise
        
        # Save to GSEA df
        gsea_col_name = f"{algo_name}_{metric_name}_GSEAScore"
        gsea_scores_df[gsea_col_name] = gsea_scores_df['SYMBOL'].map(gsea_score_with_noise.to_dict())
        
        # Run GSEA
        ranked_genes = gsea_scores_df.set_index('SYMBOL')[gsea_col_name].dropna()
        gsea_df = run_gsea_evaluation(ranked_genes, ess_clean, non_ess_clean)
        
        for _, row in gsea_df.iterrows():
            gsea_records.append({
                'Algorithm': algo_name,
                'Metric': metric_name,
                'GeneSet': row['Term'],
                'ES': row['ES'],
                'NES': row['NES'],
                'PValue': row['NOM p-val'],
                'FDR': row['FDR q-val']
            })

    # =========================================================================
    # Boundary-based variability (Static + Dynamic)
    # =========================================================================
    # Static and Dynamic share one scoring core (calculate_variability); they
    # differ only in which gene sets / cohort feed the boundary computation.
    boundary_modes = {
        "Static": dict(
            cohort=global_cl, ess=ess_static, non_ess=non_ess_static,
            score_cl=target_cell_lines,
        ),
        "Dynamic": dict(
            cohort=dynamic_cl, ess=ess_dyn, non_ess=non_ess_dyn,
            score_cl=dynamic_cl,
        ),
    }
    # (name suffix, boundary method, method params, overlap metric, GSEA metric name).
    # Each "posterior" variant is driven by a single density family (posterior_model:
    # gaussian / kde / skewnorm / t) that supplies the class likelihoods for b0, the
    # band, AND the "mixture" prior -- so b0/b1/b2 form one coherent posterior. The
    # MixPrior_* variants each pair a family's data-driven mixture prior with that same
    # family's band; b0 and the band shift together with the estimated prior. NB:
    # "_Posterior_KDE" = the KDE family under the equal prior; "_Posterior_MixPrior_KDE"
    # = the KDE family with its data-driven mixture prior. See docs/boundary_methods.md.
    boundary_variants = [
        ("",                         "midpoint",  {},                                                            "alpha", "alpha_score"),
        ("",                         "midpoint",  {},                                                            "beta",  "beta_score"),
        ("_Posterior",               "posterior", {},                                                            "alpha", "alpha_score"),
        ("_Posterior_KDE",           "posterior", {"posterior_model": "kde"},                                    "alpha", "alpha_score"),
        ("_Posterior_MixPrior_GMM",  "posterior", {"posterior_model": "gaussian", "posterior_prior": "mixture"}, "alpha", "alpha_score"),
        ("_Posterior_MixPrior_KDE",  "posterior", {"posterior_model": "kde",      "posterior_prior": "mixture"}, "alpha", "alpha_score"),
        ("_Posterior_MixPrior_Skew", "posterior", {"posterior_model": "skewnorm", "posterior_prior": "mixture"}, "alpha", "alpha_score"),
        ("_Posterior_MixPrior_T",    "posterior", {"posterior_model": "t",        "posterior_prior": "mixture"}, "alpha", "alpha_score"),
    ]

    for mode_name, mcfg in boundary_modes.items():
        # Cache boundaries per (method, params) so alpha/beta reuse the midpoint band.
        boundary_cache = {}
        for suffix, method, method_params, overlap_metric, metric_name in boundary_variants:
            cache_key = (method, tuple(sorted(method_params.items())))
            if cache_key not in boundary_cache:
                boundary_cache[cache_key] = compute_boundaries_from_sets(
                    effect_df, mcfg["cohort"], mcfg["ess"], mcfg["non_ess"],
                    method=method, **method_params,
                )
            b0, b1, b2 = boundary_cache[cache_key]
            algo_name = f"{mode_name}{suffix}"
            print(f"\n--- Running {algo_name} ({overlap_metric}) [{method}] "
                  f"-> b0: {b0:.6f}, b1: {b1:.6f}, b2: {b2:.6f} ---")
            df_var = calculate_variability(
                effect_df, mcfg["score_cl"], b0, b1, b2, overlap_metric=overlap_metric,
            )
            var_scores = df_var.set_index('SYMBOL')['score_']
            process_and_run_gsea(algo_name, metric_name, var_scores)

    # =========================================================================
    # Dimensionality-reduction family (PCA / RPCA / PPCA) x scoring variants
    # =========================================================================
    # The PCA family scores variability directly from the SVD loadings of the
    # target (myeloid) cohort's effect matrix; it no longer consumes decision
    # boundaries (b0/b1/b2 were removed from this family in the module refactor,
    # commit d498c9a -- and were only ever used when centralize != True, which the
    # variants below never do). Each fam_fn now returns (loadings, result_df) and
    # expects the caller to pass the already row-subset matrix.
    pca_effect_df = effect_df.loc[target_cell_lines]

    # (family label, scoring function, final-rank column)
    pca_family = [
        ("PCA",  calculate_pca_variability,  "pca_final_rank"),
        ("RPCA", calculate_rpca_variability, "rpca_final_rank"),
        ("PPCA", calculate_ppca_variability, "ppca_final_rank"),
    ]
    # (label suffix, variant kwargs). The baseline "" reproduces the previous single
    # PCA/RPCA/PPCA output; "_comm" swaps in the communality aggregation and
    # "_comm_pa" adds parallel-analysis component selection. Add rows here to compare
    # more variants (naming/formulas: docs/pca_family_methodology.md).
    pca_variants = [
        ("",         dict(aggregation="rank_mean",   n_components=10)),
        ("_comm",    dict(aggregation="communality", n_components=10)),
        ("_comm_pa", dict(aggregation="communality", n_components="auto")),
    ]

    for fam_label, fam_fn, rank_col in pca_family:
        for suffix, variant_kwargs in pca_variants:
            algo_name = f"{fam_label}{suffix}"
            print(f"\n--- Running {algo_name} (dimensionality-reduction family) ---")
            _loadings, df_var = fam_fn(
                effect_df=pca_effect_df,
                **variant_kwargs,
            )
            # GSEA_score = 1.0 - <family>_final_rank (small final_rank = most variable)
            scores = 1.0 - df_var.set_index('SYMBOL')[rank_col]
            process_and_run_gsea(algo_name, "inv_rank", scores)

    # =========================================================================
    # 1D Likelihood Entropy
    # =========================================================================
    print("\n--- Running Likelihood1D: 1D Likelihood Entropy Variability ---")
    likelihood1d_scores = compute_likelihood_1d_variability(effect_df, ess_clean, non_ess_clean)
    # GSEA_score = Entropy
    process_and_run_gsea("Likelihood1D", "Entropy", likelihood1d_scores)

    # =========================================================================
    # ML Models (LR, GDA, SVM)
    # =========================================================================
    print("\n--- Running ML Classifier Variability (LR, GDA, SVM) ---")
    
    print("\nTraining Logistic Regression...")
    lr_df, lr_cv = calculate_lr_variability(effect_df, target_cell_lines, ess_clean, non_ess_clean)
    lr_df.set_index('SYMBOL', inplace=True)
    process_and_run_gsea("ML_LR", "Uncertainty", lr_df['lr_uncertainty'])
    
    print("\nTraining Gaussian Discriminant Analysis (GDA)...")
    gda_df, gda_cv = calculate_gda_variability(effect_df, target_cell_lines, ess_clean, non_ess_clean)
    gda_df.set_index('SYMBOL', inplace=True)
    process_and_run_gsea("ML_GDA", "Uncertainty", gda_df['gda_uncertainty'])
    
    print("\nTraining Support Vector Machine (SVM)...")
    svm_df, svm_cv = calculate_svm_variability(effect_df, target_cell_lines, ess_clean, non_ess_clean)
    svm_df.set_index('SYMBOL', inplace=True)
    process_and_run_gsea("ML_SVM", "Uncertainty", svm_df['svm_uncertainty'])

    # Combine CV Metrics
    lr_cv['Model'] = 'LogisticRegression'
    gda_cv['Model'] = 'GDA'
    svm_cv['Model'] = 'SVM'
    cv_metrics_df = pd.concat([lr_cv, gda_cv, svm_cv], ignore_index=True)
    
    # Add raw ML metrics back to raw_scores_df for visualization purposes
    raw_scores_df['lr_uncertainty'] = raw_scores_df['SYMBOL'].map(lr_df['lr_uncertainty'])
    raw_scores_df['lr_llr'] = raw_scores_df['SYMBOL'].map(lr_df['lr_llr'])
    raw_scores_df['gda_uncertainty'] = raw_scores_df['SYMBOL'].map(gda_df['gda_uncertainty'])
    raw_scores_df['gda_llr'] = raw_scores_df['SYMBOL'].map(gda_df['gda_llr'])
    raw_scores_df['svm_uncertainty'] = raw_scores_df['SYMBOL'].map(svm_df['svm_uncertainty'])
    raw_scores_df['svm_llr'] = raw_scores_df['SYMBOL'].map(svm_df['svm_llr'])

    # =========================================================================
    # Save Results
    # =========================================================================
    out_dir = Path("outputs/tables/DepMapVariablyEssential")
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_scores_path = out_dir / "All_Algorithms_Myeloid_Variability_Scores.tsv"
    gsea_scores_path = out_dir / "All_Algorithms_Myeloid_GSEA_Scores.tsv"
    gsea_path = out_dir / "All_Algorithms_Myeloid_GSEA_Results.tsv"
    cv_metrics_path = out_dir / "All_Algorithms_Myeloid_CV_Metrics.tsv"
    
    raw_scores_df.to_csv(raw_scores_path, sep='\t', index=False)
    gsea_scores_df.to_csv(gsea_scores_path, sep='\t', index=False)
    
    gsea_df = pd.DataFrame(gsea_records)
    gsea_df.to_csv(gsea_path, sep='\t', index=False)
    
    cv_metrics_df.to_csv(cv_metrics_path, sep='\t', index=False)
    
    print(f"\nPipeline run completed successfully!")
    print(f"Saved raw scores to: {raw_scores_path}")
    print(f"Saved GSEA noise-injected scores to: {gsea_scores_path}")
    print(f"Saved GSEA results to: {gsea_path}")
    print(f"Saved CV metrics to: {cv_metrics_path}")
    
    # Display GSEA Results Summary
    print("\n--- GSEA Results Summary ---")
    print(gsea_df.to_string(index=False))

    # Display Correlation Matrix
    print("\n--- Spearman Correlation Matrix (Raw Scores) ---")
    corr_cols = [c for c in raw_scores_df.columns if c != 'SYMBOL']
    print(raw_scores_df[corr_cols].corr(method='spearman'))

if __name__ == "__main__":
    main()
