import numpy as np
import pandas as pd

def compute_likelihood_1d_variability(effect_df: pd.DataFrame, comm_ess: list, comm_non: list) -> pd.Series:
    """
    Likelihood1D: 1D Likelihood Ratio Entropy
    Treats each cell line independently. Fits Gaussian distributions for Essential and Non-Essential controls.
    Calculates the Log-Likelihood Ratio (LLR) for all genes.
    Discretizes each gene into Essential (1) or Non-Essential (0) state per cell line.
    Calculates the Shannon Entropy of these states across cell lines. High entropy = variably essential.
    """
    # Ensure controls only contain genes actually in the dataframe
    # (sorted() keeps the control ordering deterministic run-to-run)
    comm_ess = sorted(set(comm_ess) & set(effect_df.columns))
    comm_non = sorted(set(comm_non) & set(effect_df.columns))
    
    # We will store the states (1 for essential, 0 for non-essential) for each gene and cell line
    # state_matrix will be shape (genes, cell_lines)
    state_matrix = np.full((effect_df.shape[1], effect_df.shape[0]), np.nan)
    
    for i, cell_line in enumerate(effect_df.index):
        row_data = effect_df.loc[cell_line]
        
        # Get control scores for this cell line
        ess_scores = row_data.loc[comm_ess].dropna()
        non_scores = row_data.loc[comm_non].dropna()
        
        if len(ess_scores) < 5 or len(non_scores) < 5:
            continue
            
        # Fit Gaussians
        mu_e, std_e = np.mean(ess_scores), np.std(ess_scores)
        mu_ne, std_ne = np.mean(non_scores), np.std(non_scores)
        
        # Prevent division by zero
        std_e = max(std_e, 1e-6)
        std_ne = max(std_ne, 1e-6)
        
        # Calculate Log Likelihood Ratio for all genes in this cell line
        x = row_data.values
        # Ignore warnings for NaNs in x
        with np.errstate(invalid='ignore'):
            log_p_e = -np.log(std_e) - ((x - mu_e)**2) / (2 * std_e**2)
            log_p_ne = -np.log(std_ne) - ((x - mu_ne)**2) / (2 * std_ne**2)
            
            llr = log_p_e - log_p_ne
            
            # Discretize: 1 if LLR > 0 (more likely essential), 0 if LLR < 0
            state = np.where(llr > 0, 1.0, 0.0)
            
            # Keep NaNs as NaNs
            state[np.isnan(x)] = np.nan
            
            state_matrix[:, i] = state
            
    # Calculate probability of being essential across valid cell lines
    p_ess = np.nanmean(state_matrix, axis=1)
    
    # Calculate Shannon Entropy
    # Handle 0 and 1 by clipping to avoid log2(0)
    p_ess_clipped = np.clip(p_ess, 1e-9, 1.0 - 1e-9)
    entropy = - (p_ess_clipped * np.log2(p_ess_clipped)) - ((1 - p_ess_clipped) * np.log2(1 - p_ess_clipped))
    
    # If p_ess is exactly 0 or 1, entropy is 0
    entropy[p_ess == 0.0] = 0.0
    entropy[p_ess == 1.0] = 0.0
    entropy[np.isnan(p_ess)] = np.nan
    
    return pd.Series(entropy, index=effect_df.columns, name="Likelihood1D_Entropy")
