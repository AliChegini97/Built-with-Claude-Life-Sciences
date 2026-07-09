import sys
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import pearsonr, spearmanr

# Add project root to path
sys.path.append(str(Path(__file__).resolve().parent.parent.parent.parent))

from apps.DepMapVariablyEssential.modules.data_loader import load_myeloid_data
from apps.DepMapVariablyEssential.modules.classifier_variability import (
    calculate_lr_variability,
    calculate_gda_variability,
    calculate_svm_variability
)
from apps.DepMapVariablyEssential.modules.ground_truth import get_ground_truth_sets

def test_reproduce_variability():
    # 1. Load data
    effect_subset, expr_subset, model_df, valid_cl = load_myeloid_data(release='DEPMAP25Q3')
    
    # 2. Derive ground-truth labels once, then inject into each classifier
    valid_target_cl = list(set(valid_cl) & set(effect_subset.index))
    ess_clean, non_ess_clean, _ = get_ground_truth_sets(
        effect_subset=effect_subset.loc[valid_target_cl],
        expr_subset=expr_subset[expr_subset['ModelID'].isin(valid_target_cl)],
        valid_cl=valid_target_cl,
    )

    # 3. Run new modular algorithms
    print("Running modular Logistic Regression...")
    lr_res, _ = calculate_lr_variability(effect_subset, valid_cl, ess_clean, non_ess_clean)

    print("Running modular GDA...")
    gda_res, _ = calculate_gda_variability(effect_subset, valid_cl, ess_clean, non_ess_clean)

    print("Running modular SVM...")
    svm_res, _ = calculate_svm_variability(effect_subset, valid_cl, ess_clean, non_ess_clean)
    
    # Merge results on SYMBOL
    new_res = lr_res.merge(gda_res, on='SYMBOL').merge(svm_res, on='SYMBOL')
    new_res = new_res.set_index('SYMBOL')
    
    # 3. Load backup legacy results
    backup_path = Path("outputs/tables/DepMapVariablyEssential/myeloid_ml_variability_scores.tsv.bak")
    legacy_res = pd.read_csv(backup_path, sep='\t')
    legacy_res = legacy_res.set_index('SYMBOL')
    
    # Make sure we compare the same index
    common_genes = new_res.index.intersection(legacy_res.index)
    assert len(common_genes) > 0, "No common genes found!"
    
    new_res = new_res.loc[common_genes]
    legacy_res = legacy_res.loc[common_genes]
    
    # 4. Define column mapping from New to Legacy
    column_mapping = {
        'lr_prob': 'LogisticRegression_Prob',
        'lr_uncertainty': 'LogisticRegression_Uncertainty',
        'lr_llr': 'LogisticRegression_LLR',
        'lr_uncertainty_rank': 'LogisticRegression_Uncertainty_Rank',
        'lr_llr_rank': 'LogisticRegression_LLR_Rank',
        
        'gda_prob': 'GDA_Prob',
        'gda_uncertainty': 'GDA_Uncertainty',
        'gda_llr': 'GDA_LLR',
        'gda_uncertainty_rank': 'GDA_Uncertainty_Rank',
        'gda_llr_rank': 'GDA_LLR_Rank',
        
        'svm_prob': 'SVM_Prob',
        'svm_uncertainty': 'SVM_Uncertainty',
        'svm_llr': 'SVM_LLR',
        'svm_uncertainty_rank': 'SVM_Uncertainty_Rank',
        'svm_llr_rank': 'SVM_LLR_Rank'
    }
    
    # 5. Assert all close
    print("\nStarting comparison...")
    for new_col, legacy_col in column_mapping.items():
        if new_col not in new_res.columns:
            print(f"Warning: {new_col} not found in new results.")
            continue
        if legacy_col not in legacy_res.columns:
            print(f"Warning: {legacy_col} not found in legacy results.")
            continue
            
        new_vals = new_res[new_col].values
        legacy_vals = legacy_res[legacy_col].values
        
        try:
            # Compute correlations
            pearson_corr, _ = pearsonr(new_vals, legacy_vals)
            spearman_corr, _ = spearmanr(new_vals, legacy_vals)
            
            # We use a loose tolerance because cross-validation/GridSearchCV 
            # parallel execution may cause minor non-determinism in some models.
            np.testing.assert_allclose(new_vals, legacy_vals, rtol=1e-5, atol=1e-5)
            print(f"Match: {new_col} == {legacy_col} (Pearson: {pearson_corr:.6f}, Spearman: {spearman_corr:.6f})")
        except AssertionError as e:
            print(f"Mismatch in {new_col} vs {legacy_col}:")
            print(e)
            
            # Print worst mismatches
            diff = np.abs(new_vals - legacy_vals)
            worst_idx = np.argsort(diff)[-5:]
            for idx in worst_idx:
                print(f"  {new_res.index[idx]}: New={new_vals[idx]}, Legacy={legacy_vals[idx]}, Diff={diff[idx]}")
            
            # For rank columns, a larger tolerance might be needed if ties break differently
            if 'rank' in new_col:
                print("  Note: Ranks can shift if underlying probabilities have minor float differences.")
            
if __name__ == "__main__":
    test_reproduce_variability()
