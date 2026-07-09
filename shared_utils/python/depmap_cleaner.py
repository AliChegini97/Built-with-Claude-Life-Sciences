import pandas as pd
import numpy as np
import warnings

def standardize_columns(df):
    """
    Extracts gene symbols from column headers of format 'SYMBOL (ENTREZ_ID)'.
    Warns if duplicate symbols are encountered.
    """
    clean_cols = []
    for col in df.columns:
        # Split on space to get the gene symbol (first part)
        symbol = col.split()[0]
        clean_cols.append(symbol)
        
    if len(set(clean_cols)) != len(clean_cols):
        warnings.warn(f"Duplicate gene symbols detected after stripping Entrez IDs! Total: {len(clean_cols)}, Unique: {len(set(clean_cols))}")
        
    df_clean = df.copy()
    df_clean.columns = clean_cols
    return df_clean

def filter_genes_by_missingness(df, threshold=300):
    """
    Filters out genes (columns) that have more than the threshold number of missing values.
    """
    na_counts = df.isna().sum(axis=0)
    genes_to_keep = na_counts[na_counts <= threshold].index
    return df[genes_to_keep]

def clean_option_a(df, row_na_threshold=10, impute=True):
    """
    Option A: Maximize Genes.
    1. Filter out genes with high missingness (threshold=300).
    2. Exclude cell lines with high row-wise missingness (e.g. Sanger cell lines with >10 NaNs).
    3. Impute any remaining random missing values (1-5 NaNs) in retained cell lines using gene-wise medians (optional).
    """
    # 1. Column filter (<= 300 NaNs)
    col_na = df.isna().sum(axis=0)
    df_cols_filtered = df.loc[:, col_na <= 300]
    
    # 2. Row filter (exclude cell lines with > row_na_threshold NaNs)
    row_na = df_cols_filtered.isna().sum(axis=1)
    df_rows_filtered = df_cols_filtered.loc[row_na <= row_na_threshold]
    
    if not impute:
        return df_rows_filtered
        
    # 3. Impute remaining random NaNs with column median
    df_imputed = df_rows_filtered.fillna(df_rows_filtered.median())
    
    # Sanity check
    assert df_imputed.isna().sum().sum() == 0, "Option A dataset still contains NaNs after imputation!"
    
    return df_imputed

def clean_option_b(df, gene_na_threshold=10, impute=True):
    """
    Option B: Maximize Cell Lines.
    1. Keep only genes with <= gene_na_threshold NaNs across all cell lines.
       This automatically drops the 582 Sanger-specific genes and other highly-missing genes.
    2. Retain ALL cell lines.
    3. Impute any remaining random missing values (1-5 NaNs) in genes using gene-wise medians (optional).
    """
    col_na = df.isna().sum(axis=0)
    df_cols_filtered = df.loc[:, col_na <= gene_na_threshold]
    
    if not impute:
        return df_cols_filtered
        
    # Impute remaining random NaNs with column median for ALL cell lines
    df_imputed = df_cols_filtered.fillna(df_cols_filtered.median())
    
    # Sanity check
    assert df_imputed.isna().sum().sum() == 0, "Option B dataset still contains NaNs after imputation!"
    
    return df_imputed

