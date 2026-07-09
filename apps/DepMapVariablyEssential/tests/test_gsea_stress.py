import os
import sys
import pytest
import pandas as pd
import numpy as np
from pathlib import Path
import gseapy as gp

# Add project root to path
sys.path.append(str(Path(__file__).resolve().parent.parent))

from apps.DepMapVariablyEssential.modules.myeloid_classifiers import compute_cv_metrics
from apps.DepMapVariablyEssential.modules.ground_truth import infer_common_essentials, identify_common_non_essentials

def test_gseapy_prerank_duplicates_and_empty():
    """
    Test how gseapy.prerank handles duplicate gene symbols, duplicate ranks, and empty gene lists.
    """
    # 1. Duplicate gene symbols in ranked list
    rnk_with_dups = pd.Series([10.0, 5.0, 1.0, 8.0], index=["GENEA", "GENEB", "GENEC", "GENEA"])
    gene_sets = {"set1": ["GENEA", "GENEB"]}
    
    try:
        res = gp.prerank(
            rnk=rnk_with_dups,
            gene_sets=gene_sets,
            outdir=None,
            permutation_num=10,
            min_size=1,
            max_size=1000,
            seed=42,
            verbose=False
        )
        print("gseapy.prerank with duplicate gene symbols completed without error.")
        print(res.res2d)
    except Exception as e:
        print(f"gseapy.prerank with duplicate gene symbols failed: {type(e).__name__}: {e}")
        
    # 2. Duplicate ranking values (ties)
    rnk_with_ties = pd.Series([10.0, 10.0, 5.0, 1.0], index=["GENEA", "GENEB", "GENEC", "GENED"])
    try:
        res_ties = gp.prerank(
            rnk=rnk_with_ties,
            gene_sets=gene_sets,
            outdir=None,
            permutation_num=10,
            min_size=1,
            max_size=1000,
            seed=42,
            verbose=False
        )
        print("gseapy.prerank with duplicate values completed without error.")
    except Exception as e:
        print(f"gseapy.prerank with duplicate values failed: {type(e).__name__}: {e}")

    # 3. Empty gene sets
    gene_sets_empty = {"set1": []}
    rnk_normal = pd.Series([10.0, 5.0, 1.0], index=["GENEA", "GENEB", "GENEC"])
    try:
        res_empty = gp.prerank(
            rnk=rnk_normal,
            gene_sets=gene_sets_empty,
            outdir=None,
            permutation_num=10,
            min_size=1,
            max_size=1000,
            seed=42,
            verbose=False
        )
        print("gseapy.prerank with empty gene set completed without error.")
    except Exception as e:
        print(f"gseapy.prerank with empty gene set failed as expected: {type(e).__name__}: {e}")

    # 4. No overlap between ranked genes and gene set
    gene_sets_no_overlap = {"set1": ["GENEX", "GENEY"]}
    try:
        res_no_overlap = gp.prerank(
            rnk=rnk_normal,
            gene_sets=gene_sets_no_overlap,
            outdir=None,
            permutation_num=10,
            min_size=1,
            max_size=1000,
            seed=42,
            verbose=False
        )
        print("gseapy.prerank with non-overlapping gene set completed without error.")
    except Exception as e:
        print(f"gseapy.prerank with non-overlapping gene set failed as expected: {type(e).__name__}: {e}")

    # 5. One empty gene set and one non-empty gene set
    gene_sets_mixed = {"empty_set": [], "valid_set": ["GENEA", "GENEB"]}
    try:
        res_mixed = gp.prerank(
            rnk=rnk_normal,
            gene_sets=gene_sets_mixed,
            outdir=None,
            permutation_num=10,
            min_size=1,
            max_size=1000,
            seed=42,
            verbose=False
        )
        print("gseapy.prerank with mixed (empty + valid) gene sets completed without error.")
        print(res_mixed.res2d)
    except Exception as e:
        print(f"gseapy.prerank with mixed gene sets failed: {type(e).__name__}: {e}")

    # 6. Entirely empty ranked list
    rnk_empty = pd.Series([], dtype=float)
    try:
        res_rnk_empty = gp.prerank(
            rnk=rnk_empty,
            gene_sets=gene_sets,
            outdir=None,
            permutation_num=10,
            min_size=1,
            max_size=1000,
            seed=42,
            verbose=False
        )
        print("gseapy.prerank with empty ranked list completed without error.")
    except Exception as e:
        print(f"gseapy.prerank with empty ranked list failed as expected: {type(e).__name__}: {e}")

def test_pipeline_nans_and_missing_cell_lines():
    """
    Test how the pipeline components handle NaNs and missing cell lines in the data matrices.
    """
    cl_names = ["CL1", "CL2", "CL3", "CL4", "CL5"]
    gene_names = [f"GENE_{i}" for i in range(1, 11)]
    
    # 1. CRISPR Gene Effect with NaNs
    effect_data = np.random.uniform(-1.5, 0.5, size=(len(cl_names), len(gene_names)))
    effect_data[0, 0] = np.nan
    effect_data[1, 1] = np.nan
    effect_data[:, 2] = np.nan  # GENE_3 is entirely NaN
    
    effect_df = pd.DataFrame(effect_data, index=cl_names, columns=gene_names)
    
    # Run infer_common_essentials
    try:
        ess_genes = infer_common_essentials(
            cell_lines=cl_names,
            effect_df=effect_df
        )
        print(f"infer_common_essentials completed. Found {len(ess_genes)} essential genes.")
        assert "GENE_3" not in ess_genes
    except Exception as e:
        print(f"infer_common_essentials failed with NaNs: {type(e).__name__}: {e}")
        
    # 2. Expression Data with NaNs
    expr_data = np.random.uniform(0.0, 10.0, size=(len(cl_names), len(gene_names)))
    expr_data[0, 0] = np.nan
    expr_data[:, 2] = np.nan
    
    expr_df = pd.DataFrame(expr_data, columns=gene_names)
    expr_df["ModelID"] = cl_names
    expr_df["IsDefaultEntryForModel"] = "Yes"
    
    # Run identify_common_non_essentials
    try:
        non_ess_genes = identify_common_non_essentials(
            cell_lines=cl_names,
            expr_df=expr_df,
            expr_thresh=0.5,
            cell_frac=0.8
        )
        print(f"identify_common_non_essentials completed. Found {len(non_ess_genes)} non-essential genes.")
    except Exception as e:
        print(f"identify_common_non_essentials failed with NaNs: {type(e).__name__}: {e}")

    # 3. Model training with NaN features (robustness verification)
    X_train = effect_df.T  # Genes as rows, cell lines as columns
    y_train = np.array([1, 1, 1, 0, 0, 0, 1, 0, 1, 0])
    
    # Train classifiers (uses GridSearchCV with cv=5)
    lr_model, gda_model, svm_model = train_and_optimize_classifiers(X_train, y_train)
    assert lr_model is not None
    assert gda_model is not None
    assert svm_model is not None
    
    # Test predictions with NaNs for all models, especially GDA
    probs_gda = gda_model.predict_proba(X_train)[:, 1]
    assert not np.isnan(probs_gda).any(), "GDA predicted probabilities contain NaNs."
    
    # Test CV evaluation handles NaNs robustly for GDA and other models
    models = {
        'LogisticRegression': lr_model,
        'GDA': gda_model,
        'SVM': svm_model
    }
    cv_metrics_df = compute_cv_metrics(models, X_train, y_train)
    assert len(cv_metrics_df) == 15, "Expected 15 CV metric entries."
    
    gda_metrics = cv_metrics_df[cv_metrics_df['Model'] == 'GDA']
    assert len(gda_metrics) == 5, "Expected 5 metrics for GDA."
    for _, row in gda_metrics.iterrows():
        assert pd.notna(row['Mean']), f"GDA metric {row['Metric']} mean is NaN."
        
    # 4. What if a cell line is entirely NaN (an empty feature) during training?
    X_train_empty_cl = X_train.copy()
    X_train_empty_cl["CL3"] = np.nan
    lr_model, gda_model, svm_model = train_and_optimize_classifiers(X_train_empty_cl, y_train)
    assert lr_model is not None
    assert gda_model is not None
    assert svm_model is not None

    # 5. What if CL3 is entirely NaN during training (and dropped by imputer),
    # but contains non-NaN values in X during prediction?
    # Create prediction matrix where CL3 has data
    X_predict = X_train.copy()
    X_predict["CL3"] = np.random.uniform(-1.0, 0.0, size=len(X_predict))
    
    try:
        probs = lr_model.predict_proba(X_predict)[:, 1]
        print(f"Prediction on X_predict with active CL3 completed successfully. Shape: {probs.shape}")
    except Exception as e:
        print(f"Prediction failed when a previously empty feature has data in prediction: {type(e).__name__}: {e}")

if __name__ == "__main__":
    test_gseapy_prerank_duplicates_and_empty()
    test_pipeline_nans_and_missing_cell_lines()
