import numpy as np
import pandas as pd
from ppca import PPCA


def _svd_loadings(matrix, n_components):
    """Exact, deterministic truncated SVD (LAPACK) — loadings invariant to row order.

    Returns ``(abs_loadings, explained_variance_ratio)`` with the same semantics
    as ``sklearn.decomposition.TruncatedSVD`` (no mean-centering, so a custom
    offset such as the boundary midpoint survives the decomposition), but computed
    with an *exact* SVD instead of the default randomized solver.

    Why exact: the randomized solver is an approximation whose error depends on
    sample (row) order. On this data the trailing singular values are near-tied,
    so the randomized basis for that near-degenerate subspace changed with row
    order (~1e-1 loading swings), which flipped gene ranks run-to-run. Exact SVD
    is invariant to sample order to floating-point precision and needs no seed.
    """
    matrix = np.asarray(matrix, dtype=float)
    U, S, Vt = np.linalg.svd(matrix, full_matrices=False)
    k = min(n_components, Vt.shape[0])
    components = Vt[:k]
    transformed = U[:, :k] * S[:k]              # == matrix @ components.T
    exp_var = transformed.var(axis=0)
    full_var = matrix.var(axis=0).sum()
    evr = exp_var / full_var if full_var > 0 else np.zeros_like(exp_var)
    return np.abs(components), evr


def _parallel_analysis_k(matrix, max_k, n_perm=30, seed=42, quantile=0.95):
    """Horn's parallel analysis: how many components are signal above a permutation null.

    Each gene (column) is permuted independently across samples to destroy
    cross-gene structure while preserving each gene's marginal distribution;
    components whose observed singular value exceeds the ``quantile`` of the
    permuted-null spectrum are kept. Seeded, so deterministic. Returns an int in
    ``[1, max_k]``. ``matrix`` must be complete (NaN-free).
    """
    matrix = np.asarray(matrix, dtype=float)
    s_obs = np.linalg.svd(matrix, compute_uv=False)
    max_k = int(min(max_k, len(s_obs)))
    s_obs = s_obs[:max_k]
    rng = np.random.default_rng(seed)
    null = np.empty((n_perm, max_k))
    for p in range(n_perm):
        permuted = rng.permuted(matrix, axis=0)   # shuffle each column independently
        null[p] = np.linalg.svd(permuted, compute_uv=False)[:max_k]
    thresh = np.quantile(null, quantile, axis=0)
    return max(1, int(np.sum(s_obs > thresh)))


def _resolve_n_components(matrix, n_components):
    """Resolve ``n_components`` (an int, or ``"auto"`` for parallel analysis) to an int.

    ``matrix`` must be NaN-free (PPCA passes a mean-imputed copy). Capped at
    ``min(matrix.shape) - 1``.
    """
    hard_cap = min(matrix.shape) - 1
    if isinstance(n_components, str):
        if n_components.lower() != "auto":
            raise ValueError(f"n_components must be an int or 'auto', got {n_components!r}")
        return _parallel_analysis_k(matrix, hard_cap)
    return min(int(n_components), hard_cap)


def _aggregate_variability(loadings, explained_variance_ratio, genes, prefix,
                           aggregation="rank_mean"):
    """Turn per-component absolute loadings into a per-gene variability ranking.

    ``aggregation``:
      - ``"rank_mean"`` (default, original): rank genes by |loading| within each
        component (1 = highest), then take the explained-variance-weighted mean of
        those ranks. Lower mean rank = more variable.
      - ``"communality"``: the explained-variance-weighted sum of squared loadings,
        ``s_g = sum_k evr_k * loading[k, g] ** 2``. Higher = more variable. Unlike
        rank-mean it is (a) invariant to the arbitrary basis within a
        near-degenerate (equal-singular-value) subspace, and (b) magnitude-aware, so
        a gene that merely tops a near-zero component contributes ~0 rather than
        rank 1.

    Both share one output contract: a DataFrame sorted most-variable-first with
    columns ``['SYMBOL', f'{prefix}_score', f'{prefix}_final_rank']``, where
    ``final_rank`` is the fractional rank in ``(0, 1]`` and SMALL = most variable
    (so downstream ``1 - final_rank`` gives the most-variable genes the highest score).
    """
    loadings = np.asarray(loadings, dtype=float)
    evr = np.asarray(explained_variance_ratio, dtype=float)
    n_comp = loadings.shape[0]

    if aggregation == "rank_mean":
        loadings_df = pd.DataFrame(loadings, columns=genes)
        ranks_df = loadings_df.rank(axis=1, ascending=False, method="min")
        score = np.zeros(len(genes))
        for i in range(n_comp):
            score += ranks_df.iloc[i].values * evr[i]
        total_weight = evr.sum()
        if total_weight > 0:
            score = score / total_weight
        ascending = True                      # lower mean rank = more variable
    elif aggregation == "communality":
        score = (evr[:, None] * (loadings ** 2)).sum(axis=0)
        ascending = False                     # higher communality = more variable
    else:
        raise ValueError(
            f"Unknown aggregation {aggregation!r}. Expected 'rank_mean' or 'communality'."
        )

    result_df = pd.DataFrame({"SYMBOL": genes, f"{prefix}_score": score})
    result_df = result_df.sort_values(by=f"{prefix}_score", ascending=ascending)
    n = len(result_df)
    result_df[f"{prefix}_final_rank"] = (np.arange(1, n + 1) / n) if n else np.array([], dtype=float)
    return result_df


def calculate_pca_variability(effect_df: pd.DataFrame,
                              n_components=10,
                              centralize=True,
                              scale: bool = True,
                              aggregation: str = "rank_mean") -> tuple:
    """
    PCA: Computes variably essential genes using PCA on normalized data.
    Normalization behavior is controlled by the `centralize` and `scale` arguments.
    If `centralize` is True, performs standard mean centering.
    If `centralize` is a numeric scalar, shifts all data by that value.
    If `centralize` is an array-like (one value per cell line), shifts each cell line by its corresponding value.

    Variant knobs:
      - `n_components`: int (fixed K) or "auto" (parallel-analysis component selection).
      - `aggregation`: "rank_mean" (default; explained-variance-weighted mean of
        per-component loading ranks) or "communality" (explained-variance-weighted
        sum of squared loadings; rotation-invariant and magnitude-aware).
    Returns a tuple (loadings_matrix, result_df) where result_df contains columns ['SYMBOL', 'pca_score', 'pca_final_rank'] (small final_rank = most variable).
    """
    # 1. Handle missing values
    subset_df = effect_df.copy()
    
    na_counts = subset_df.isna().sum(axis=0)
    missing_genes = na_counts[na_counts > 0].index.tolist()
    
    if len(missing_genes) > 0:
        print(f"PCA - Omitting {len(missing_genes)} genes due to missing values.")
        print(f"PCA - Removed genes (first 20): {missing_genes[:20]}")
    
    subset_df = subset_df.drop(columns=missing_genes)
    print(f"PCA - Matrix shape after dropping missing values: {subset_df.shape}")
    
    # 2. Normalize the matrix
    if isinstance(centralize, bool):
        if centralize:
            subset_df = subset_df - subset_df.mean(axis=0)
    elif isinstance(centralize, (int, float)):
        subset_df = subset_df - centralize
    elif isinstance(centralize, (list, np.ndarray, pd.Series)):
        subset_df = subset_df.sub(centralize, axis=0)
    
    # Optional std normalization
    if scale:
        stds = subset_df.std(axis=0, ddof=1)
        
        # Handle genes with 0 variance (if any)
        zero_var_genes = stds[stds == 0].index.tolist()
        if zero_var_genes:
            print(f"PCA - Omitting {len(zero_var_genes)} genes due to 0 standard deviation.")
            subset_df = subset_df.drop(columns=zero_var_genes)
            stds = stds.drop(index=zero_var_genes)
        
        subset_df = subset_df / stds
    
    # Ensure no nans introduced
    assert not subset_df.isna().any().any(), "NaNs introduced during normalization!"
    
    # 3. Apply Dimensionality Reduction (exact truncated SVD).
    # We must NOT mean-center here: sklearn's PCA subtracts feature means during
    # fit(), which would algebraically cancel our custom normalization
    # offset. An uncentered SVD preserves that offset. We use an *exact* SVD
    # rather than sklearn's default randomized TruncatedSVD because the randomized
    # solver is an approximation whose loadings depend on sample order (it drifted
    # gene ranks run-to-run on the near-degenerate trailing components).
    n_comp = _resolve_n_components(subset_df.values, n_components)
    print(f"PCA - Running exact truncated SVD with {n_comp} components "
          f"(n_components={n_components!r}, aggregation={aggregation!r})...")
    loadings, explained_variance_ratio = _svd_loadings(subset_df.values, n_comp)

    result_df = _aggregate_variability(loadings, explained_variance_ratio,
                                       subset_df.columns.tolist(), "pca", aggregation)
    return loadings, result_df

def rpca(M, lmbda=None, tol=1e-7, max_iter=1000):
    """
    Robust PCA using Principal Component Pursuit (PCP).
    Decomposes matrix M into a low-rank matrix L and a sparse matrix S.
    Uses the Alternating Direction Method of Multipliers (ADMM).
    """
    n1, n2 = M.shape
    if lmbda is None:
        lmbda = 1.0 / np.sqrt(max(n1, n2))
    
    # ADMM parameters
    norm_two = np.linalg.norm(M, ord=2)
    norm_inf = np.linalg.norm(M, ord=np.inf) / lmbda
    dual_norm = max(norm_two, norm_inf)
    
    Y = M / dual_norm
    L = np.zeros_like(M)
    S = np.zeros_like(M)
    
    mu = 1.25 / norm_two
    mu_bar = mu * 1e7
    rho = 1.5
    
    norm_M = np.linalg.norm(M, 'fro')
    
    for i in range(max_iter):
        # 1. Update L using Singular Value Thresholding
        temp_L = M - S + (1/mu)*Y
        U, s, Vt = np.linalg.svd(temp_L, full_matrices=False)
        svp = (s > 1/mu).sum()
        if svp >= 1:
            s_thresh = s[:svp] - 1/mu
            L = U[:, :svp] @ np.diag(s_thresh) @ Vt[:svp, :]
        else:
            L = np.zeros_like(M)
            
        # 2. Update S using Soft Thresholding
        temp_S = M - L + (1/mu)*Y
        S = np.sign(temp_S) * np.maximum(np.abs(temp_S) - lmbda/mu, 0)
        
        # 3. Update dual variable Y
        Z = M - L - S
        Y = Y + mu * Z
        
        # 4. Update penalty parameter mu
        mu = min(mu * rho, mu_bar)
        
        # Check convergence
        err = np.linalg.norm(Z, 'fro') / norm_M
        if err < tol:
            print(f"RPCA converged in {i+1} iterations.")
            break
            
    return L, S

def calculate_rpca_variability(effect_df: pd.DataFrame, 
                               n_components=10,
                               centralize=True,
                               scale: bool = True,
                               aggregation: str = "rank_mean") -> tuple:
    """
    RPCA: Computes variably essential genes using Robust PCA (RPCA).
    Normalization behavior is controlled by the `centralize` and `scale` arguments.
    Separates sparse outliers (PCP/ADMM) before decomposing the low-rank part to score variability.

    Variant knobs (identical to PCA): `n_components` int or "auto" (parallel analysis,
    run on the low-rank matrix L), and `aggregation` "rank_mean" or "communality".
    Returns a tuple (loadings_matrix, result_df) where result_df contains columns ['SYMBOL', 'rpca_score', 'rpca_final_rank'] (small final_rank = most variable).
    """
    # 1. Handle missing values
    subset_df = effect_df.copy()
    
    na_counts = subset_df.isna().sum(axis=0)
    missing_genes = na_counts[na_counts > 0].index.tolist()
    
    if len(missing_genes) > 0:
        subset_df = subset_df.drop(columns=missing_genes)
        
    # 2. Normalize the matrix
    if isinstance(centralize, bool):
        if centralize:
            subset_df = subset_df - subset_df.mean(axis=0)
    elif isinstance(centralize, (int, float)):
        subset_df = subset_df - centralize
    elif isinstance(centralize, (list, np.ndarray, pd.Series)):
        subset_df = subset_df.sub(centralize, axis=0)
    
    # Optional std normalization
    if scale:
        stds = subset_df.std(axis=0, ddof=1)
        
        zero_var_genes = stds[stds == 0].index.tolist()
        if zero_var_genes:
            subset_df = subset_df.drop(columns=zero_var_genes)
            stds = stds.drop(index=zero_var_genes)
        
        subset_df = subset_df / stds
    
    # 3. Apply Robust PCA (PCP)
    print("RPCA - Running Robust PCA (PCP)...")
    L, S = rpca(subset_df.values)
    
    # 4. Apply exact truncated SVD on the Low-Rank signal matrix (L).
    # Exact (not randomized) SVD so the loadings are deterministic and invariant
    # to sample order, while still not mean-centering (preserves the offset).
    n_comp = _resolve_n_components(L, n_components)
    loadings, explained_variance_ratio = _svd_loadings(L, n_comp)

    result_df = _aggregate_variability(loadings, explained_variance_ratio,
                                       subset_df.columns.tolist(), "rpca", aggregation)
    return loadings, result_df

def calculate_ppca_variability(effect_df: pd.DataFrame, 
                               n_components=10,
                               centralize=True,
                               scale: bool = True,
                               aggregation: str = "rank_mean") -> tuple:
    """
    PPCA: Computes variably essential genes using Probabilistic PCA (p-PCA).
    Normalization behavior is controlled by the `centralize` and `scale` arguments.
    Applies EM-based p-PCA to handle missing values natively.

    Variant knobs (identical to PCA): `n_components` int or "auto" (parallel analysis;
    since np.linalg.svd needs a complete matrix, PPCA runs the null on a mean-imputed
    copy while the EM fit itself keeps the NaNs), and `aggregation` "rank_mean" or
    "communality". Returns a tuple (loadings_matrix, result_df) where result_df contains columns ['SYMBOL', 'ppca_score', 'ppca_final_rank'] (small = most variable).
    """
    # 1. Subset matrix (DO NOT drop missing values)
    subset_df = effect_df.copy()
    
    # 2. Normalize the matrix
    if isinstance(centralize, bool):
        if centralize:
            subset_df = subset_df - subset_df.mean(axis=0)
    elif isinstance(centralize, (int, float)):
        subset_df = subset_df - centralize
    elif isinstance(centralize, (list, np.ndarray, pd.Series)):
        subset_df = subset_df.sub(centralize, axis=0)
    
    # Optional std normalization
    if scale:
        # .std() ignores NaNs by default
        stds = subset_df.std(axis=0, ddof=1)
        
        # Handle genes with 0 variance (if any) or all NaNs
        bad_genes = stds[(stds == 0) | (stds.isna())].index.tolist()
        if bad_genes:
            print(f"PPCA - Omitting {len(bad_genes)} genes due to 0 standard deviation or all NaNs.")
            subset_df = subset_df.drop(columns=bad_genes)
            stds = stds.drop(index=bad_genes)
        
        subset_df = subset_df / stds
    else:
        # PPCA still cannot handle completely missing columns
        bad_genes = subset_df.columns[subset_df.isna().all()].tolist()
        if bad_genes:
            print(f"PPCA - Omitting {len(bad_genes)} genes due to all NaNs.")
            subset_df = subset_df.drop(columns=bad_genes)
    
    # 3. Apply Dimensionality Reduction (p-PCA)
    # "auto" selects components by parallel analysis on a mean-imputed copy
    # (np.linalg.svd needs a complete matrix; the EM fit below keeps the NaNs).
    if isinstance(n_components, str):
        n_comp = _resolve_n_components(np.nan_to_num(subset_df.values, nan=0.0), n_components)
    else:
        n_comp = min(int(n_components), min(subset_df.shape) - 1)
    print(f"PPCA - Running Probabilistic PCA with EM ({n_comp} components, "
          f"aggregation={aggregation!r})...")

    # The ppca package initialises its EM latent factors with numpy's global RNG
    # and exposes no random_state argument, so seed here to make ppca_final_rank
    # reproducible run-to-run.
    np.random.seed(42)
    model = PPCA()
    # subset_df is (samples, features). ppca expects (samples, features).
    # .copy() is needed because the ppca library modifies the array in-place
    # (e.g. replacing inf values), which fails on read-only views from pandas.
    model.fit(subset_df.values.copy(), d=n_comp, verbose=False)

    # model.C is (n_features, n_components). NOTE: this ppca build reports `var_exp`
    # as the CUMULATIVE explained-variance curve (monotonic, can exceed 1), not the
    # per-component ratio. Take first differences to recover per-component weights so
    # the weighting matches the per-component evr used by PCA/RPCA (otherwise later,
    # less-important components would be up-weighted).
    loadings = np.abs(model.C).T
    var_exp = np.asarray(model.var_exp, dtype=float)
    explained_variance_ratio = np.clip(np.diff(var_exp, prepend=0.0), 0.0, None)

    result_df = _aggregate_variability(loadings, explained_variance_ratio,
                                       subset_df.columns.tolist(), "ppca", aggregation)
    return loadings, result_df
