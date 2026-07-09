import os
import argparse
import pandas as pd
from pathlib import Path
from shared_utils.python.config_loader import load_config, require_release_data
from shared_utils.python.depmap_cleaner import (
    standardize_columns,
    filter_genes_by_missingness,
    clean_option_a,
    clean_option_b
)

def process_release(version_key, raw_dir, effect_filename, interim_dir, impute=True):
    print(f"\n==========================================")
    print(f"Processing DepMap Release: {version_key} (impute={impute})")
    print(f"==========================================")
    
    effect_path = Path(raw_dir) / effect_filename
    if not effect_path.exists():
        raise FileNotFoundError(f"Raw gene effect file not found at {effect_path}")
        
    print(f"Reading raw data from {effect_path}...")
    df_raw = pd.read_csv(effect_path, index_col=0)
    print(f"Raw shape: {df_raw.shape}")
    
    # 1. Standardize columns
    print("Standardizing column names...")
    df_std = standardize_columns(df_raw)
    
    # 2. Basic Clean (Genes with <= 300 missing values, keep all cell lines, keep NaNs)
    print("Generating Basic Clean dataset (genes with <= 300 NaNs)...")
    df_basic = filter_genes_by_missingness(df_std, threshold=300)
    basic_out = Path(interim_dir) / f"depmap{version_key.lower()}_CRISPRGeneEffect_basic_clean.csv"
    df_basic.to_csv(basic_out)
    print(f"Saved Basic Clean to {basic_out}. Shape: {df_basic.shape}")
    
    # 3. Option A (Maximize Genes: genes <= 300 NaNs, exclude Sanger cell lines with >10 NaNs, impute remaining NaNs optional)
    print("Generating Option A dataset (Maximize Genes: exclude Sanger lines)...")
    df_optA = clean_option_a(df_std, row_na_threshold=10, impute=impute)
    suffix = "" if impute else "_no_impute"
    optA_out = Path(interim_dir) / f"depmap{version_key.lower()}_CRISPRGeneEffect_optA_max_genes{suffix}.csv"
    df_optA.to_csv(optA_out)
    print(f"Saved Option A to {optA_out}. Shape: {df_optA.shape}")
    
    # 4. Option B (Maximize Cell Lines: keep genes with <= 10 NaNs, keep all cell lines, impute remaining NaNs optional)
    print("Generating Option B dataset (Maximize Cell Lines: drop Sanger-specific genes)...")
    df_optB = clean_option_b(df_std, gene_na_threshold=10, impute=impute)
    optB_out = Path(interim_dir) / f"depmap{version_key.lower()}_CRISPRGeneEffect_optB_max_celllines{suffix}.csv"
    df_optB.to_csv(optB_out)
    print(f"Saved Option B to {optB_out}. Shape: {df_optB.shape}")
    
    # Check for NaNs if impute is True
    if impute:
        assert df_optA.isna().sum().sum() == 0, "NaNs found in Option A!"
        assert df_optB.isna().sum().sum() == 0, "NaNs found in Option B!"
    else:
        print(f"Option A NaNs remaining: {df_optA.isna().sum().sum()}")
        print(f"Option B NaNs remaining: {df_optB.isna().sum().sum()}")
    
    return {
        "basic_genes": list(df_basic.columns),
        "optA_genes": list(df_optA.columns),
        "optB_genes": list(df_optB.columns),
        "basic_cl": list(df_basic.index),
        "optA_cl": list(df_optA.index),
        "optB_cl": list(df_optB.index)
    }

def main():
    parser = argparse.ArgumentParser(description="Preprocess and clean DepMap CRISPR datasets")
    parser.add_argument("--no-impute", action="store_true", help="Skip median imputation of remaining random NaNs")
    args = parser.parse_args()
    
    impute = not args.no_impute
    
    cfg = load_config()
    require_release_data('DEPMAP25Q3', cfg)
    require_release_data('DEPMAP26Q1', cfg)
    interim_dir = Path(cfg['DIRECTORIES']['DATA_INTERIM'])
    interim_dir.mkdir(parents=True, exist_ok=True)
    
    # Process 25Q3
    dir_25 = cfg['DIRECTORIES']['DATA_RAW_DEPMAP25Q3']
    file_25 = cfg['DATASETS']['DEPMAP25Q3']['FILES']['CRISPR_GENE_EFFECT']
    stats_25 = process_release("25Q3", dir_25, file_25, interim_dir, impute=impute)
    
    # Process 26Q1
    dir_26 = cfg['DIRECTORIES']['DATA_RAW_DEPMAP26Q1']
    file_26 = cfg['DATASETS']['DEPMAP26Q1']['FILES']['CRISPR_GENE_EFFECT']
    stats_26 = process_release("26Q1", dir_26, file_26, interim_dir, impute=impute)
    
    # Cross-release verification
    print("\n==========================================")
    print("CROSS-RELEASE VERIFICATION")
    print("==========================================")
    
    # Verify Basic Clean Gene Overlap
    basic_overlap = set(stats_25["basic_genes"]) & set(stats_26["basic_genes"])
    print(f"Basic Clean (<=300 NaNs) Genes: 25Q3 = {len(stats_25['basic_genes'])}, 26Q1 = {len(stats_26['basic_genes'])}")
    print(f"Overlap of Basic Genes: {len(basic_overlap)}")
    if len(basic_overlap) == len(stats_25["basic_genes"]) == len(stats_26["basic_genes"]):
        print("SUCCESS: The gene sets for Basic Clean are 100% identical between releases!")
    else:
        print("WARNING: The gene sets for Basic Clean differ between releases.")
        
    # Verify Option A Gene Overlap
    optA_overlap = set(stats_25["optA_genes"]) & set(stats_26["optA_genes"])
    print(f"Option A Genes: 25Q3 = {len(stats_25['optA_genes'])}, 26Q1 = {len(stats_26['optA_genes'])}")
    print(f"Overlap of Option A Genes: {len(optA_overlap)}")
    if len(optA_overlap) == len(stats_25["optA_genes"]) == len(stats_26["optA_genes"]):
        print("SUCCESS: The gene sets for Option A are 100% identical between releases!")
    else:
        print("WARNING: The gene sets for Option A differ between releases.")
        
    # Verify Option B Gene Overlap
    optB_overlap = set(stats_25["optB_genes"]) & set(stats_26["optB_genes"])
    print(f"Option B Genes: 25Q3 = {len(stats_25['optB_genes'])}, 26Q1 = {len(stats_26['optB_genes'])}")
    print(f"Overlap of Option B Genes: {len(optB_overlap)}")
    if len(optB_overlap) == len(stats_25["optB_genes"]) == len(stats_26["optB_genes"]):
        print("SUCCESS: The gene sets for Option B are 100% identical between releases!")
    else:
        print("WARNING: The gene sets for Option B differ between releases.")
        
    # Print Cell Line Stats
    print(f"\nCell lines retained in Option A (Maximize Genes): 25Q3 = {len(stats_25['optA_cl'])}, 26Q1 = {len(stats_26['optA_cl'])}")
    print(f"Cell lines retained in Option B (Maximize Cell Lines): 25Q3 = {len(stats_25['optB_cl'])}, 26Q1 = {len(stats_26['optB_cl'])}")
    print("Preprocessing completed successfully!")

if __name__ == "__main__":
    main()

