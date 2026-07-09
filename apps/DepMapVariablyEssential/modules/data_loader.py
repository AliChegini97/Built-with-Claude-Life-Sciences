import os
import numpy as np
import pandas as pd
from pathlib import Path

from shared_utils.python.config_loader import load_config, get_default_release, require_release_data
from shared_utils.python.depmap_cleaner import standardize_columns

def load_myeloid_data(release=None):
    """
    Loads CRISPRGeneEffect, Model metadata, and Expression data for the specified release,
    filters for cancer Myeloid cell lines, and aligns cell lines across datasets.

    ``release`` defaults to ``GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE`` from the global config.
    """
    cfg = load_config()
    if release is None:
        release = get_default_release(cfg)
    require_release_data(release, cfg)
    raw_dir = Path(cfg['DIRECTORIES'][f'DATA_RAW_{release}'])
    files_cfg = cfg['DATASETS'][release]['FILES']
    
    print(f"Loading Model metadata from {files_cfg['MODEL']}...")
    model_df = pd.read_csv(raw_dir / files_cfg['MODEL'])
    
    print(f"Loading CRISPRGeneEffect from {files_cfg['CRISPR_GENE_EFFECT']}...")
    effect_df = pd.read_csv(raw_dir / files_cfg['CRISPR_GENE_EFFECT'], index_col=0)
    effect_df = standardize_columns(effect_df)
    
    print(f"Loading Expression data from {files_cfg['EXPRESSION_TPM']}...")
    expr_df = pd.read_csv(raw_dir / files_cfg['EXPRESSION_TPM'])
    
    # Standardize expression columns to extract gene symbol
    metadata_cols = {'Unnamed: 0', 'SequencingID', 'ModelID', 'IsDefaultEntryForModel', 'ModelConditionID', 'IsDefaultEntryForMC'}
    expr_cols = [col.split()[0] if col not in metadata_cols else col for col in expr_df.columns]
    expr_df.columns = expr_cols
    
    # Filter for cancer Myeloid cell lines (excluding non-cancerous)
    myeloid_cl = model_df[
        (model_df['OncotreeLineage'] == 'Myeloid') & 
        (model_df['OncotreePrimaryDisease'] != 'Non-Cancerous')
    ]['ModelID'].tolist()
    
    # Align cell lines across CRISPR and Expression datasets
    # (sorted() keeps the intersection order deterministic run-to-run)
    valid_cl = sorted(set(myeloid_cl) & set(effect_df.index) & set(expr_df['ModelID']))
    print(f"Filtered to {len(valid_cl)} cancer Myeloid cell lines present in both CRISPR and Expression.")
    
    effect_subset = effect_df.loc[valid_cl]
    expr_subset = expr_df[expr_df['ModelID'].isin(valid_cl)]
    
    return effect_subset, expr_subset, model_df, valid_cl


