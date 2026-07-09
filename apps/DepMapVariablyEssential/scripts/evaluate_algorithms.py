import pandas as pd
import numpy as np
from pathlib import Path
import sys

# Handle paths robustly from script location
root_dir = Path(__file__).resolve().parent.parent.parent.parent
sys.path.append(str(root_dir))

import gseapy as gp
from scipy.stats import spearmanr
from shared_utils.python.config_loader import load_config, require_release_data
from apps.DepMapVariablyEssential.modules.ground_truth import get_ground_truth_sets
import time

def evaluate():
    print("=== Evaluating Variably Essential Gene Algorithms ===")
    
    cfg = load_config()
    require_release_data('DEPMAP25Q3', cfg)

    files = cfg['DATASETS']['DEPMAP25Q3']['FILES']
    raw_dir = root_dir / cfg['DIRECTORIES']['DATA_RAW_DEPMAP25Q3']
    
    print(f"Loading data from {raw_dir}...")
    effect_df = pd.read_csv(raw_dir / files['CRISPR_GENE_EFFECT'], index_col=0)
    effect_df = effect_df[~effect_df.index.duplicated()]
    effect_df.columns = [col.split()[0] for col in effect_df.columns]
    effect_df = effect_df.loc[:, ~effect_df.columns.duplicated()]
    
    expr_df = pd.read_csv(root_dir / 'data/raw/depmap25q3/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv')
    metadata_cols = {'Unnamed: 0', 'SequencingID', 'ModelID', 'IsDefaultEntryForModel', 'ModelConditionID', 'IsDefaultEntryForMC'}
    expr_cols = [col.split()[0] if col not in metadata_cols else col for col in expr_df.columns]
    expr_df.columns = expr_cols
    expr_df = expr_df.drop_duplicates(subset=['ModelID'])
    
    model_df = pd.read_csv(raw_dir / files['MODEL'])
    myeloid_cl = model_df[(model_df['OncotreeLineage'] == 'Myeloid') & (model_df['OncotreePrimaryDisease'] != 'Non-Cancerous')]['ModelID'].tolist()
    
    target_cls = sorted(set(myeloid_cl) & set(effect_df.index) & set(expr_df['ModelID']))
    
    res_path = root_dir / "outputs/tables/DepMapVariablyEssential/Variability_Algorithm_Comparison.tsv"
    res_df = pd.read_csv(res_path, sep='\t')
    
    # NOTE: this script consumes a legacy comparison table keyed by these
    # per-algorithm score columns (proper method names, no numeric aliases).
    algorithms = {
        'static_score': 'Static',
        'dynamic_score': 'Dynamic',
        'pca_score': 'PCA',
        'rpca_score': 'RPCA',
        'ppca_score': 'PPCA',
        'entropy_score': 'Likelihood1D',
    }
    results_summary = []
    
    # Pre-calculate Common Essentials and Non-Essentials for GSEA
    print("\nIdentifying Common Essentials/Non-Essentials for GSEA Negative Control...")
    comm_ess, comm_noness, _ = get_ground_truth_sets(
        effect_subset=effect_df.loc[target_cls],
        expr_subset=expr_df[expr_df['ModelID'].isin(target_cls)],
        valid_cl=target_cls
    )
    
    # Create GMT-like dictionary for gseapy
    custom_gmt = {
        'Common_Essentials': comm_ess,
        'Common_NonEssentials': comm_noness
    }
    
    # Known AML dependencies
    aml_deps = ['FLT3', 'MYB', 'SPI1', 'CEBPA', 'RUNX1', 'BCL2', 'MCL1', 'NPM1', 'DNMT3A', 'IDH1', 'IDH2', 'TET2', 'KMT2A', 'HOXA9', 'MEIS1']
    
    # Prepare expr matrix (genes in columns)
    expr_matrix = expr_df.set_index('ModelID').loc[target_cls]
    expr_matrix.columns = [col.split()[0] for col in expr_matrix.columns]
    expr_matrix = expr_matrix.loc[:, ~expr_matrix.columns.duplicated()]
    
    eff_matrix = effect_df.loc[target_cls]
    
    for alg, name in algorithms.items():
        print(f"\nEvaluating {name}...")
        
        # Top 100 genes
        top100 = res_df.sort_values(by=alg).head(100)['SYMBOL'].tolist()
        
        # Method 1: Reactome Enrichment
        print("  - Running Enrichr (Reactome)...")
        time.sleep(1) # avoid rate limit
        try:
            enr = gp.enrichr(gene_list=top100, gene_sets=['Reactome_2022'], organism='human', outdir=None)
            enr_res = enr.results
            sig_pathways = enr_res[enr_res['Adjusted P-value'] < 0.05].shape[0]
            top_pathway = enr_res.iloc[0]['Term'] if sig_pathways > 0 else "None"
        except Exception as e:
            print(f"  Enrichr failed: {e}")
            sig_pathways = 0
            top_pathway = "Error"
            
        # Method 2: Expression Correlation
        print("  - Calculating Expression Correlations...")
        corrs = []
        for g in top100:
            if g in expr_matrix.columns and g in eff_matrix.columns:
                x = expr_matrix[g].values
                y = eff_matrix[g].values
                valid_idx = ~(np.isnan(x) | np.isnan(y))
                if valid_idx.sum() > 10:
                    r, _ = spearmanr(x[valid_idx], y[valid_idx])
                    if not np.isnan(r):
                        corrs.append(r)
        median_corr = np.nanmedian(corrs) if len(corrs) > 0 else np.nan
        
        # Method 3: Overlap with AML Deps
        overlap = len(set(top100) & set(aml_deps))
        
        # Method 4: IQR and Range
        print("  - Calculating IQR and Range...")
        iqrs = []
        ranges = []
        for g in top100:
            if g in eff_matrix.columns:
                vals = eff_matrix[g].dropna()
                if len(vals) > 0:
                    iqrs.append(np.percentile(vals, 75) - np.percentile(vals, 25))
                    ranges.append(np.max(vals) - np.min(vals))
        median_iqr = np.nanmedian(iqrs) if len(iqrs)>0 else np.nan
        median_range = np.nanmedian(ranges) if len(ranges)>0 else np.nan
        
        # Method 5: GSEA Negative Control
        print("  - Running GSEA for Negative Control...")
        # Sort ALL genes by variability (most variable = higher value)
        rnk_df = res_df[['SYMBOL', alg]].copy()
        # Invert score so lower score (higher variability) gets higher rank value
        rnk_df['score'] = 1.0 - rnk_df[alg]
        
        # Add infinitesimal noise to break identical ties that cause NaN in gseapy
        np.random.seed(42)
        rnk_df['score'] += np.random.normal(0, 1e-9, len(rnk_df))
        
        rnk_df = rnk_df[['SYMBOL', 'score']].sort_values(by='score', ascending=False)
        
        try:
            pre_res = gp.prerank(rnk=rnk_df, gene_sets=custom_gmt, min_size=5, max_size=20000, outdir=None, seed=42)
            gsea_results = pre_res.res2d.set_index('Term')
            if 'Common_Essentials' in gsea_results.index:
                nes_ess = gsea_results.loc['Common_Essentials', 'NES']
            else:
                nes_ess = np.nan
                
            if 'Common_NonEssentials' in gsea_results.index:
                nes_noness = gsea_results.loc['Common_NonEssentials', 'NES']
            else:
                nes_noness = np.nan
        except Exception as e:
            print(f"  GSEA failed: {e}")
            nes_ess = np.nan
            nes_noness = np.nan
            
        results_summary.append({
            'Algorithm': name,
            'Sig_Pathways': sig_pathways,
            'Top_Pathway': top_pathway,
            'Median_Expr_Corr': f"{median_corr:.3f}",
            'AML_Deps_Overlap': overlap,
            'Median_IQR': f"{median_iqr:.3f}",
            'Median_Range': f"{median_range:.3f}",
            'GSEA_NES_Ess': f"{nes_ess:.3f}" if not pd.isna(nes_ess) else "NaN",
            'GSEA_NES_NonEss': f"{nes_noness:.3f}" if not pd.isna(nes_noness) else "NaN"
        })

    out_df = pd.DataFrame(results_summary)
    out_path = root_dir / "outputs/tables/DepMapVariablyEssential/Algorithm_Evaluation_Summary.tsv"
    out_df.to_csv(out_path, sep='\t', index=False)
    print(f"\nEvaluation complete. Results saved to {out_path}")
    
    # pretty print
    pd.set_option('display.max_columns', None)
    pd.set_option('display.width', 1000)
    print(out_df.to_string(index=False))

if __name__ == '__main__':
    evaluate()
