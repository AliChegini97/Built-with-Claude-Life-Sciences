import os
import sys
import numpy as np
import pandas as pd
import pytest
from pathlib import Path
import gseapy as gp
from sklearn.model_selection import cross_val_score, cross_validate

# Add project root to path
sys.path.append(str(Path(__file__).resolve().parent.parent))

from apps.DepMapVariablyEssential.modules.data_loader import (
    load_myeloid_data,
    train_and_optimize_classifiers
)
from apps.DepMapVariablyEssential.modules.ground_truth import get_ground_truth_sets
from apps.DepMapVariablyEssential.modules.classifier_variability import calculate_uncertainty_llr_variability_metrics

def run_gsea_short(ranked_genes, ess_set, non_ess_set):
    """
    Runs gseapy.prerank with 100 permutations for fast testing.
    """
    gene_sets = {
        'essential': ess_set,
        'non_essential': non_ess_set
    }
    ranked_genes_sorted = ranked_genes.sort_values(ascending=False)
    res = gp.prerank(
        rnk=ranked_genes_sorted,
        gene_sets=gene_sets,
        outdir=None,
        permutation_num=100,
        min_size=1,
        max_size=10000,
        seed=42,
        verbose=False
    )
    return res.res2d

def test_ml_training_dynamism():
    """
    Task 1: Verify that ML model training is fully dynamic and not hardcoded.
    Trains on true labels vs. shuffled labels, and compares CV scores and GSEA NES.
    """
    # 1. Load data and get ground truth
    effect_subset, expr_subset, model_df, valid_cl = load_myeloid_data(release='DEPMAP25Q3')
    ess_clean, non_ess_clean, overlap_genes = get_ground_truth_sets(
        effect_subset, expr_subset, valid_cl, release='DEPMAP25Q3'
    )
    
    X = effect_subset.T  # Genes as rows, cell lines as columns
    train_genes = ess_clean + non_ess_clean
    X_train = X.loc[train_genes]
    y_train = np.array([1] * len(ess_clean) + [0] * len(non_ess_clean))
    
    # Train baseline classifiers
    print("\n--- Baseline Training ---")
    lr_model, gda_model, svm_model = train_and_optimize_classifiers(X_train, y_train)
    baseline_models = {
        'LogisticRegression': lr_model,
        'GDA': gda_model,
        'SVM': svm_model
    }
    
    # Calculate baseline metrics
    baseline_metrics = {}
    for name, model in baseline_models.items():
        scores = cross_validate(model, X_train, y_train, cv=5, scoring=['accuracy', 'roc_auc'], n_jobs=-1)
        mean_acc = scores['test_accuracy'].mean()
        mean_auc = scores['test_roc_auc'].mean()
        print(f"Baseline {name} CV Mean Accuracy: {mean_acc:.4f}, ROC-AUC: {mean_auc:.4f}")
        assert mean_acc > 0.80, f"Expected baseline CV Accuracy to be high, got {mean_acc:.4f}"
        assert mean_auc > 0.85, f"Expected baseline CV ROC-AUC to be high, got {mean_auc:.4f}"
        baseline_metrics[name] = {
            'accuracy': mean_acc,
            'roc_auc': mean_auc
        }
        
    # GSEA baseline NES values
    baseline_nes = {}
    for name, model in baseline_models.items():
        probs_baseline = model.predict_proba(X)[:, 1]
        _, llr_baseline = calculate_uncertainty_llr_variability_metrics(probs_baseline)
        ranked_llr_baseline = pd.Series(llr_baseline, index=X.index)
        gsea_baseline_df = run_gsea_short(ranked_llr_baseline, ess_clean, non_ess_clean)
        essential_nes_baseline = gsea_baseline_df.loc[gsea_baseline_df['Term'] == 'essential', 'NES'].values[0]
        print(f"Baseline {name} GSEA NES for essential genes (LLR): {essential_nes_baseline:.4f}")
        assert essential_nes_baseline < -1.5, f"Expected strong negative NES, got {essential_nes_baseline:.4f}"
        baseline_nes[name] = essential_nes_baseline

    # 2. Adversarial Test: Shuffle training labels
    print("\n--- Shuffled/Adversarial Training ---")
    np.random.seed(42)
    y_train_shuffled = y_train.copy()
    np.random.shuffle(y_train_shuffled)
    
    lr_model_shuffled, gda_model_shuffled, svm_model_shuffled = train_and_optimize_classifiers(X_train, y_train_shuffled)
    shuffled_models = {
        'LogisticRegression': lr_model_shuffled,
        'GDA': gda_model_shuffled,
        'SVM': svm_model_shuffled
    }
    
    for name, model in shuffled_models.items():
        scores = cross_validate(model, X_train, y_train_shuffled, cv=5, scoring=['accuracy', 'roc_auc'], n_jobs=-1)
        shuffled_acc = scores['test_accuracy'].mean()
        shuffled_auc = scores['test_roc_auc'].mean()
        print(f"Shuffled {name} CV Mean Accuracy: {shuffled_acc:.4f}, ROC-AUC: {shuffled_auc:.4f}")
        
        # Verify significant degradation
        base_acc = baseline_metrics[name]['accuracy']
        base_auc = baseline_metrics[name]['roc_auc']
        
        assert shuffled_acc < base_acc - 0.10, (
            f"Expected Accuracy for {name} to degrade significantly. "
            f"Baseline: {base_acc:.4f}, Shuffled: {shuffled_acc:.4f}"
        )
        assert shuffled_auc < base_auc - 0.15, (
            f"Expected ROC-AUC for {name} to degrade significantly. "
            f"Baseline: {base_auc:.4f}, Shuffled: {shuffled_auc:.4f}"
        )
        
        # Run short GSEA on shuffled predictions
        probs_shuffled = model.predict_proba(X)[:, 1]
        _, llr_shuffled = calculate_uncertainty_llr_variability_metrics(probs_shuffled)
        ranked_llr_shuffled = pd.Series(llr_shuffled, index=X.index)
        gsea_shuffled_df = run_gsea_short(ranked_llr_shuffled, ess_clean, non_ess_clean)
        essential_nes_shuffled = gsea_shuffled_df.loc[gsea_shuffled_df['Term'] == 'essential', 'NES'].values[0]
        print(f"Shuffled {name} GSEA NES for essential genes (LLR): {essential_nes_shuffled:.4f}")
        
        # Verify GSEA LLR NES degrades towards 0
        base_nes = baseline_nes[name]
        assert abs(essential_nes_shuffled) < abs(base_nes) - 1.0, (
            f"Expected GSEA NES for {name} to degrade toward 0 when labels are shuffled. "
            f"Baseline NES: {base_nes:.4f}, Shuffled NES: {essential_nes_shuffled:.4f}"
        )

def test_boundary_missing_values():
    """
    Task 2: Stress-test classifier behavior with missing values (NaNs).
    Checks that the pipeline's SimpleImputer handles missing values and predictions degrade gracefully.
    """
    effect_subset, expr_subset, model_df, valid_cl = load_myeloid_data(release='DEPMAP25Q3')
    ess_clean, non_ess_clean, overlap_genes = get_ground_truth_sets(
        effect_subset, expr_subset, valid_cl, release='DEPMAP25Q3'
    )
    
    X = effect_subset.T
    train_genes = ess_clean + non_ess_clean
    X_train = X.loc[train_genes]
    y_train = np.array([1] * len(ess_clean) + [0] * len(non_ess_clean))
    
    # Train baseline classifiers
    lr_model, _, _ = train_and_optimize_classifiers(X_train, y_train)
    probs_baseline = lr_model.predict_proba(X)[:, 1]
    
    # 1. Inject 20% random NaNs into the prediction matrix X
    np.random.seed(42)
    X_nan_20 = X.copy()
    nan_mask = np.random.rand(*X_nan_20.shape) < 0.20
    X_nan_20 = X_nan_20.mask(nan_mask)
    
    # Predict with 20% missing values
    probs_nan_20 = lr_model.predict_proba(X_nan_20)[:, 1]
    assert not np.isnan(probs_nan_20).any(), "Predicted probabilities contain NaNs under 20% missing values."
    
    # Check that predictions are reasonably correlated with baseline
    corr_20 = np.corrcoef(probs_baseline, probs_nan_20)[0, 1]
    print(f"Correlation of predictions with 20% NaNs vs Baseline: {corr_20:.4f}")
    assert corr_20 > 0.80, f"Expected high correlation with 20% missing values, got {corr_20:.4f}"
    
    # 2. Inject 50% random NaNs
    X_nan_50 = X.copy()
    nan_mask_50 = np.random.rand(*X_nan_50.shape) < 0.50
    X_nan_50 = X_nan_50.mask(nan_mask_50)
    
    probs_nan_50 = lr_model.predict_proba(X_nan_50)[:, 1]
    assert not np.isnan(probs_nan_50).any(), "Predicted probabilities contain NaNs under 50% missing values."
    corr_50 = np.corrcoef(probs_baseline, probs_nan_50)[0, 1]
    print(f"Correlation of predictions with 50% NaNs vs Baseline: {corr_50:.4f}")
    assert corr_50 > 0.50, f"Expected moderate correlation with 50% missing values, got {corr_50:.4f}"

    # 3. Extreme Case: 100% missing values for some genes (samples)
    X_nan_extreme = X.copy()
    # Set the first 5 genes completely to NaN
    X_nan_extreme.iloc[0:5, :] = np.nan
    probs_extreme = lr_model.predict_proba(X_nan_extreme)[:, 1]
    assert not np.isnan(probs_extreme).any(), "Predicted probabilities contain NaNs when samples are 100% missing."
    # The first 5 genes should have predictions close to the median imputed value predictions
    print(f"Extreme case (100% NaN genes) predictions: {probs_extreme[0:5]}")

def test_boundary_feature_scaling():
    """
    Task 2: Stress-test scaling and translation of features.
    StandardScaler should make the pipeline invariant to scaling and shifting.
    """
    effect_subset, expr_subset, model_df, valid_cl = load_myeloid_data(release='DEPMAP25Q3')
    ess_clean, non_ess_clean, _ = get_ground_truth_sets(
        effect_subset, expr_subset, valid_cl, release='DEPMAP25Q3'
    )
    
    X = effect_subset.T
    train_genes = ess_clean + non_ess_clean
    X_train = X.loc[train_genes]
    y_train = np.array([1] * len(ess_clean) + [0] * len(non_ess_clean))
    
    # Train baseline classifiers
    lr_model, _, _ = train_and_optimize_classifiers(X_train, y_train)
    probs_baseline = lr_model.predict_proba(X)[:, 1]
    
    # 1. Scale features by 10^5 (multiplication)
    X_train_scaled = X_train * 1e5
    X_scaled = X * 1e5
    lr_model_scaled, _, _ = train_and_optimize_classifiers(X_train_scaled, y_train)
    probs_scaled = lr_model_scaled.predict_proba(X_scaled)[:, 1]
    max_diff_scale = np.max(np.abs(probs_baseline - probs_scaled))
    print(f"Max prediction difference with 1e5 scale (retrained): {max_diff_scale:.4e}")
    assert max_diff_scale < 1e-4, f"Scaling features changed predictions: max difference {max_diff_scale:.4e}"
    
    # 2. Translate features by 10^6 (addition of offset)
    X_train_translated = X_train + 1e6
    X_translated = X + 1e6
    lr_model_translated, _, _ = train_and_optimize_classifiers(X_train_translated, y_train)
    probs_translated = lr_model_translated.predict_proba(X_translated)[:, 1]
    max_diff_translate = np.max(np.abs(probs_baseline - probs_translated))
    print(f"Max prediction difference with 1e6 translation (retrained): {max_diff_translate:.4e}")
    assert max_diff_translate < 1e-4, f"Translating features changed predictions: max difference {max_diff_translate:.4e}"


def test_boundary_extreme_inputs():
    """
    Task 2: Stress-test behavior with extreme input variations/outliers and noise.
    """
    effect_subset, expr_subset, model_df, valid_cl = load_myeloid_data(release='DEPMAP25Q3')
    ess_clean, non_ess_clean, _ = get_ground_truth_sets(
        effect_subset, expr_subset, valid_cl, release='DEPMAP25Q3'
    )
    
    X = effect_subset.T
    train_genes = ess_clean + non_ess_clean
    X_train = X.loc[train_genes]
    y_train = np.array([1] * len(ess_clean) + [0] * len(non_ess_clean))
    
    # Train baseline classifiers
    lr_model, _, _ = train_and_optimize_classifiers(X_train, y_train)
    probs_baseline = lr_model.predict_proba(X)[:, 1]
    
    # 1. Inject extreme outliers (value of 10^10 in a subset of cell lines)
    X_outlier = X.copy()
    X_outlier.iloc[0:10, 0] = 1e10  # Set first 10 genes in the first cell line to a huge outlier
    probs_outlier = lr_model.predict_proba(X_outlier)[:, 1]
    assert not np.isnan(probs_outlier).any(), "Outlier input caused prediction failures or NaNs."
    print(f"Outlier predictions for affected genes: {probs_outlier[0:10]}")
    
    # 2. Add large Gaussian noise (sigma=5.0, whereas gene effects are normally in [-3, 1])
    np.random.seed(42)
    noise = np.random.normal(0, 5.0, size=X.shape)
    X_noisy = X + noise
    probs_noisy = lr_model.predict_proba(X_noisy)[:, 1]
    corr_noisy = np.corrcoef(probs_baseline, probs_noisy)[0, 1]
    print(f"Correlation of predictions with high noise (sigma=5.0) vs Baseline: {corr_noisy:.4f}")
    # Predictions should be heavily degraded (correlation close to 0 or very low) but execute without crash/NaN
    assert not np.isnan(probs_noisy).any(), "Noisy inputs caused prediction failures or NaNs."
    assert corr_noisy < 0.50, f"Expected noise to significantly degrade predictions, but correlation remains {corr_noisy:.4f}"
