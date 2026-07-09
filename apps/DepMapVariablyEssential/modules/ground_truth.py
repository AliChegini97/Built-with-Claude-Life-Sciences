import os
import yaml
import pandas as pd
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import argrelextrema
from scipy.stats import t as student_t, norm, gaussian_kde
from scipy.optimize import minimize
import warnings
from shared_utils.python.config_loader import load_config, get_default_release
from typing import Tuple, List

try:
    from joblib import Parallel, delayed
    _HAS_JOBLIB = True
except Exception:  # pragma: no cover - joblib ships with scikit-learn, but degrade gracefully
    _HAS_JOBLIB = False

def get_ground_truth_sets(effect_subset: pd.DataFrame,
                          expr_subset: pd.DataFrame,
                          valid_cl: list,
                          release: str = None,
                          essential_method: str = "depmap",
                          essential_kwargs: dict = None) -> Tuple[List[str], List[str], List[str]]:
    """
    Defines ground-truth common essential and non-essential sets, removes overlapping genes,
    and returns the cleaned sets.

    The common-essential set can be built with either inference method (both share the same
    ``cell_lines`` / ``effect_df`` / ``dataset_version`` input contract, so they are drop-in
    interchangeable here); the default is the DepMap-faithful one.

    Args:
        effect_subset: DataFrame containing CRISPR gene effect scores (cell lines as rows,
            genes as columns), typically already row-subset to ``valid_cl``.
        expr_subset: DataFrame containing expression data (TPM). Must retain the ``ModelID``
            column and expression-metadata columns (it is re-filtered on ``ModelID`` inside
            :func:`identify_common_non_essentials`), i.e. it is *not* a gene-only matrix.
        valid_cl: List of cell lines (DepMap_IDs) to consider.
        release: DepMap dataset version to use (e.g., 'DEPMAP25Q3', 'DEPMAP26Q1').
            Defaults to GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE from the global config.
        essential_method: which common-essential inference to use for the essential set:
              * ``"depmap"`` (default) -> :func:`infer_common_essentials_depmap`, the faithful
                normalized-rank + Gaussian-KDE-antimode reproduction of DepMap's
                ``CRISPRInferredCommonEssentials`` (closest to DepMap; no effect-size guard).
              * ``"guarded"`` -> :func:`infer_common_essentials`, the raw-rank histogram cutoff
                gated by the essentiality guard (a stricter, small-cohort-robust alternative).
        essential_kwargs: optional dict of keyword arguments forwarded to the chosen
            common-essential function (e.g. ``{"bw_method": 0.3}`` for ``"depmap"``;
            ``{"dependency_threshold": -0.4}`` for ``"guarded"``). Non-essential identification
            is unchanged by this selector.

    Returns:
        A tuple of (clean_essential_genes, clean_non_essential_genes, overlapping_genes).
    """
    if release is None:
        release = get_default_release()

    essential_fns = {
        "depmap": infer_common_essentials_depmap,
        "guarded": infer_common_essentials,
    }
    if essential_method not in essential_fns:
        raise ValueError(
            f"Unknown essential_method '{essential_method}'. Use 'depmap' or 'guarded'."
        )
    essential_kwargs = dict(essential_kwargs or {})

    # identify_common_non_essentials re-filters expr_subset on its 'ModelID' column, so a
    # gene-only expression matrix (a natural mistake, since effect_subset IS gene-only) would
    # otherwise fail with a bare KeyError. Fail early with guidance about the input contract.
    if 'ModelID' not in expr_subset.columns:
        raise KeyError(
            "expr_subset must retain the 'ModelID' column (and expression metadata columns); "
            "identify_common_non_essentials re-filters rows on ModelID. Pass the row-subset "
            "expression frame with its metadata intact, not a gene-only matrix."
        )

    print(f"Inferring common essential genes for {release} (method='{essential_method}')...")
    ess = essential_fns[essential_method](
        cell_lines=valid_cl, effect_df=effect_subset, dataset_version=release, **essential_kwargs
    )

    print(f"Identifying common non-essential genes for {release}...")
    non_ess = identify_common_non_essentials(cell_lines=valid_cl, expr_df=expr_subset, release=release)
    
    # Intersect with the genes available in effect_subset
    available_genes = set(effect_subset.columns)
    ess = [g for g in ess if g in available_genes]
    non_ess = [g for g in non_ess if g in available_genes]
    
    # Handle biological overlap
    overlap_genes = sorted(set(ess) & set(non_ess))
    print(f"Found {len(overlap_genes)} overlapping genes between essential and non-essential sets.")
    print(f"Overlapping genes: {overlap_genes}")

    # Remove overlapping genes from both ground-truth sets
    overlap_set = set(overlap_genes)
    ess_clean = [g for g in ess if g not in overlap_set]
    non_ess_clean = [g for g in non_ess if g not in overlap_set]

    print(f"Ground truth sizes after cleaning: Essential={len(ess_clean)}, Non-Essential={len(non_ess_clean)}")

    return ess_clean, non_ess_clean, overlap_genes


def _load_and_subset_effect(cell_lines: list = None,
                            effect_df: pd.DataFrame = None,
                            dataset_version: str = None) -> pd.DataFrame:
    """
    Load the CRISPR gene-effect matrix (if not supplied) and subset it to ``cell_lines``.

    Shared input handling for the common-essential inference functions, so
    :func:`infer_common_essentials` and :func:`infer_common_essentials_depmap` accept an
    identical ``(cell_lines, effect_df, dataset_version)`` input contract.

    Args:
        cell_lines (list): DepMap_IDs to keep. If None, the full matrix is returned.
        effect_df (pd.DataFrame): CRISPRGeneEffect matrix (cell lines as rows, genes as
            columns). If None, it is loaded from the configured ``dataset_version``.
        dataset_version (str): Release key used only when ``effect_df`` is None.
            Defaults to GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE.

    Returns:
        pd.DataFrame: the (optionally cohort-subset) gene-effect matrix.
    """
    if effect_df is None:
        cfg = load_config()
        if dataset_version is None:
            dataset_version = get_default_release(cfg)
        dataset_key = dataset_version.upper()
        dir_key = f"DATA_RAW_{dataset_key}"

        if dir_key not in cfg['DIRECTORIES'] or dataset_key not in cfg['DATASETS']:
            raise ValueError(f"Dataset version '{dataset_version}' is not configured in global_settings.yaml")

        raw_dir = cfg['DIRECTORIES'][dir_key]
        effect_path = os.path.join(raw_dir, cfg['DATASETS'][dataset_key]['FILES']['CRISPR_GENE_EFFECT'])
        effect_df = pd.read_csv(effect_path, index_col=0)

    if cell_lines is None:
        return effect_df

    missing = [cl for cl in cell_lines if cl not in effect_df.index]
    if missing:
        warnings.warn(f"{len(missing)} cell lines were not found in the effect matrix and will be ignored.")

    valid_cell_lines = [cl for cl in cell_lines if cl in effect_df.index]
    if len(valid_cell_lines) == 0:
        raise ValueError("None of the provided cell lines exist in the effect matrix.")

    return effect_df.loc[valid_cell_lines]


def infer_common_essentials(cell_lines: list = None, effect_df: pd.DataFrame = None, dataset_version: str = None,
                            dependency_threshold: float = -0.5, min_dependent_fraction: float = 0.5,
                            min_valid_fraction: float = 0.5) -> list:
    """
    Infers the pan-dependent (common essential) genes for a specific subset of cell lines
    using a 90th-percentile rank cutoff, gated by an essentiality guard.

    This is the *guarded* variant. It is in the same method family as DepMap's inferred
    common essentials but is **not** a faithful reproduction: it works on raw ranks, picks a
    smoothed-histogram minimum, and adds an effect-size guard. For a DepMap-faithful call
    (normalized ranks + Gaussian-KDE antimode, no guard) use
    :func:`infer_common_essentials_depmap` instead. See
    ``docs/How DepMap Identifies Common Essential Genes.md`` for the comparison.

    The scale-free rank cutoff alone is too permissive: it admits genes that are only
    *consistently mildly* depleted (rank-wise near the top, but effect only ~-0.1 to -0.3
    and never lethal), plus thin-evidence genes measured in a handful of lines. To keep the
    biological meaning of "common essential", candidates that pass the rank cutoff must also
    (a) be measured in at least ``min_valid_fraction`` of the cohort and (b) actually deplete
    (gene effect < ``dependency_threshold``) in at least ``min_dependent_fraction`` of the
    lines where they are measured.

    Args:
        cell_lines (list): A list of DepMap_IDs (cell line model IDs). If None, all available are used.
        effect_df (pd.DataFrame): The CRISPRGeneEffect dataframe (cell lines as rows, genes as columns).
                                  If None, it is loaded from the global configuration automatically.
        dataset_version (str): The dataset version to use when loading automatically from config.
                                  Defaults to GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE.
        dependency_threshold (float): Gene-effect value below which a line is "dependent" on the gene
                                  (DepMap depletion cutoff, default -0.5).
        min_dependent_fraction (float): Minimum fraction of a gene's *measured* lines that must be
                                  dependent for it to count as common essential (default 0.5, i.e. the
                                  median line must be depleted).
        min_valid_fraction (float): Minimum fraction of cohort lines in which the gene must be measured
                                  (non-NaN) to be eligible (default 0.5; drops thin-evidence genes).

    Returns:
        list: A list of gene names that are inferred to be common essentials in this subset.
    """

    # Load + subset the effect matrix (shared input handling).
    effect_subset = _load_and_subset_effect(cell_lines, effect_df, dataset_version)

    # 1. Rank genes by dependency (most negative = most dependent = rank 1)
    ranks = effect_subset.rank(axis=1, ascending=True, method='min')

    # 2. For each gene, find its 90th percentile rank
    # Ignore NaNs during percentile calculation
    r_90 = np.nanpercentile(ranks.values, 90, axis=0)

    # 3. Find the cutoff from the central minimum of the histogram
    # We use 100 bins over the range of ranks. If we have a very small subset of cell lines,
    # the max rank might be small (e.g. 18531 is still the max rank across genes).
    r_90_clean = r_90[~np.isnan(r_90)]
    
    if len(r_90_clean) == 0:
        return []
        
    hist, bin_edges = np.histogram(r_90_clean, bins=100, density=True)
    bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
    
    # Smooth to find robust peaks
    smoothed_hist = gaussian_filter1d(hist, sigma=2)

    # Find local minima
    minima_idx = argrelextrema(smoothed_hist, np.less)[0]
    minima_vals = bin_centers[minima_idx]
    
    # Pick the minimum closest to the midpoint of the range
    # This prevents picking a small local dip on the edges
    mid_point = (np.nanmax(r_90_clean) + np.nanmin(r_90_clean)) / 2
    
    if len(minima_vals) > 0:
        cutoff = minima_vals[np.argmin(np.abs(minima_vals - mid_point))]
    else:
        cutoff = mid_point

    # 4. Threshold genes by rank consistency
    genes = effect_subset.columns
    rank_selected = genes[r_90 <= cutoff]

    # 5. Essentiality + coverage guards (see docstring): a common essential must
    #    be measured widely enough and actually deplete in most measured lines.
    sub = effect_subset[rank_selected]
    n_valid = sub.notna().sum(axis=0)
    frac_valid = n_valid / len(effect_subset)
    with np.errstate(invalid="ignore"):
        frac_dependent = (sub < dependency_threshold).sum(axis=0) / n_valid.replace(0, np.nan)
    keep = (frac_valid >= min_valid_fraction) & (frac_dependent >= min_dependent_fraction)
    pan_dependent_genes = keep.index[keep.fillna(False)].tolist()

    return pan_dependent_genes


def infer_common_essentials_depmap(cell_lines: list = None,
                                   effect_df: pd.DataFrame = None,
                                   dataset_version: str = None,
                                   percentile: float = 90.0,
                                   bw_method=0.1,
                                   search_range: Tuple[float, float] = (0.1, 0.9),
                                   grid_points: int = 1024) -> list:
    """
    Infer common-essential genes with a faithful reproduction of DepMap's algorithm.

    This mirrors DepMap's ``CRISPRInferredCommonEssentials`` pipeline
    (Dempster et al. 2019, Nat Commun 10:5817; ``broadinstitute/depmap-portal``
    ``CE_percentile_rank_analysis.calculate_common_essential_genes``). Unlike
    :func:`infer_common_essentials` (raw-rank histogram + essentiality guard), it applies
    **no** effect-size guard -- the normalized-rank + KDE-antimode rule is self-calibrating:

      1. Within each cell line, rank genes by ascending gene effect (most-depleting = rank 1;
         ``method='min'``, NaNs ranked worst via ``na_option='bottom'``).
      2. Normalize each rank to ``[0, 1]`` by dividing by the number of *scored* (non-NaN)
         genes in that line.
      3. For each gene, take the ``percentile``-th percentile of its normalized ranks across
         cell lines (DepMap uses the 90th).
      4. Estimate the density of those per-gene values with a Gaussian KDE.
      5. Threshold at the **antimode** -- the point of minimum density between the two modes,
         searched over ``search_range`` -- and call every gene at or below it common-essential.

    On the full pan-cancer 25Q3 cohort this reproduces DepMap's released set at Jaccard ~0.95
    (``bw_method=0.1``, the canonical Dempster-2019 width). The result is order-invariant and
    needs no guard, in contrast to the raw-rank histogram cutoff of
    :func:`infer_common_essentials`. See ``docs/How DepMap Identifies Common Essential Genes.md``.

    Args:
        cell_lines (list): DepMap_IDs to analyze. If None, all rows of ``effect_df`` are used.
        effect_df (pd.DataFrame): CRISPRGeneEffect matrix (cell lines as rows, genes as
            columns). If None, loaded from the configured ``dataset_version``. Same input
            contract as :func:`infer_common_essentials`.
        dataset_version (str): Release key used only when auto-loading ``effect_df``.
            Defaults to GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE.
        percentile (float): per-gene across-line percentile of the normalized rank
            (DepMap uses 90).
        bw_method: Gaussian-KDE bandwidth, passed straight to
            :class:`scipy.stats.gaussian_kde`. Scalar factor (default ``0.1``, canonical),
            ``0.3`` to match the live portal, or ``'scott'`` / ``'silverman'`` for scipy's
            adaptive rules.
        search_range (tuple): ``(lo, hi)`` normalized-rank window in which to search for the
            antimode (DepMap searches ``[0.1, 0.9]``).
        grid_points (int): resolution of the density-evaluation grid (matches
            ``VARIABILITY.GRID_POINTS``, default 1024).

    Returns:
        list: gene symbols inferred common-essential, sorted for determinism. Empty if the
            per-gene percentile distribution is degenerate (too few genes / zero variance).
    """
    effect_subset = _load_and_subset_effect(cell_lines, effect_df, dataset_version)

    # Steps 1-2: within-line rank (NaN ranked worst), normalized to [0, 1] per line by the
    # count of scored genes in that line.
    ranks = effect_subset.rank(axis=1, method="min", na_option="bottom")
    n_scored = effect_subset.notna().sum(axis=1)
    ranks = ranks.div(n_scored.where(n_scored > 0, np.nan), axis=0)

    # Step 3: per-gene percentile of the normalized rank across cell lines.
    p = ranks.quantile(q=percentile / 100.0, axis=0)  # Series indexed by gene
    p_clean = p.dropna()
    if p_clean.size < 2 or float(p_clean.std()) == 0.0:
        return []

    # Step 4: Gaussian KDE of the per-gene percentile-rank distribution (bimodal:
    # a low-p common-essential mode and a high-p non-essential mode).
    kde = gaussian_kde(p_clean.values, bw_method=bw_method)
    lo, hi = search_range
    grid = np.linspace(lo, hi, int(grid_points))
    density = kde(grid)

    # Step 5: antimode = minimum density inside the search window; genes at or below it are
    # common-essential. No effect-size guard is applied (DepMap applies none).
    antimode = float(grid[int(np.argmin(density))])
    common_essential = sorted(p.index[p <= antimode])

    return common_essential


def identify_common_non_essentials(cell_lines: list = None,
                                    expr_df: pd.DataFrame = None,
                                    expr_thresh: float = None,
                                    cell_frac: float = None,
                                    release: str = None) -> list:
    """
    Identifies common non-essential genes from expression data using the expression threshold method.
    
    Args:
        cell_lines (list): List of cell line ModelIDs to analyze. If None, uses all default cell lines.
        expr_df (pd.DataFrame): Preloaded expression dataframe. If None, loads from global settings.
        expr_thresh (float): log2(TPM + 1) threshold for low expression. If None, loads from local_config.
        cell_frac (float): Required fraction of cell lines meeting the threshold. If None, loads from local_config.
        release (str): The dataset release to load ('DEPMAP25Q3' or 'DEPMAP26Q1').
            Defaults to GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE from the global config.

    Returns:
        list: Identified common non-essential genes.
    """
    cfg = load_config()
    if release is None:
        release = get_default_release(cfg)

    # Load thresholds from local config if not provided
    if expr_thresh is None or cell_frac is None:
        # Load local configuration
        app_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        local_config_path = os.path.join(app_dir, 'local_config.yaml')
        with open(local_config_path, 'r') as f:
            local_cfg = yaml.safe_load(f)
        
        if expr_thresh is None:
            expr_thresh = local_cfg.get('NON_ESSENTIAL', {}).get('EXPRESSION_THRESHOLD', 0.2)
        if cell_frac is None:
            cell_frac = local_cfg.get('NON_ESSENTIAL', {}).get('CELL_LINE_FRACTION', 0.95)
            
    # Load expression dataframe if not provided
    if expr_df is None:
        if release not in cfg['DATASETS']:
            raise ValueError(f"Dataset release {release} is not registered in global settings.")
            
        raw_dir = cfg['DIRECTORIES'][f'DATA_RAW_{release}']
        exp_file = cfg['DATASETS'][release]['FILES']['EXPRESSION_TPM']
        exp_path = os.path.join(raw_dir, exp_file)
        
        # Load full matrix
        expr_df = pd.read_csv(exp_path)
        
    # Standardize column index structure
    # Metadata columns to drop
    metadata_cols = ['Unnamed: 0', 'SequencingID', 'ModelID', 'IsDefaultEntryForModel', 'ModelConditionID', 'IsDefaultEntryForMC']
    
    # Subset rows to cell lines of interest
    if cell_lines is not None:
        missing = [cl for cl in cell_lines if cl not in expr_df['ModelID'].values]
        if missing:
            warnings.warn(f"{len(missing)} cell lines were not found in expression data and will be ignored.")
        
        expr_subset = expr_df[expr_df['ModelID'].isin(cell_lines)]
    else:
        # If no cell lines specified, use default cell lines
        expr_subset = expr_df[expr_df['IsDefaultEntryForModel'] == 'Yes']
        
    if len(expr_subset) == 0:
        raise ValueError("No cell lines available for non-essential gene identification.")
        
    # Get only the gene columns
    gene_cols = [c for c in expr_subset.columns if c not in metadata_cols]
    exp_matrix = expr_subset[gene_cols]
    
    # Calculate fraction of cell lines with expression < expr_thresh for each gene
    unexpressed_fraction = (exp_matrix < expr_thresh).mean(axis=0)
    
    # Select genes where unexpressed_fraction >= cell_frac
    common_non_essentials = unexpressed_fraction[unexpressed_fraction >= cell_frac].index.tolist()

    return common_non_essentials


# ---------------------------------------------------------------------------
# Strongly Selective Dependency (SSD) detection via the NormLRT statistic
# ---------------------------------------------------------------------------
#
# Replicates DepMap's operative definition of a *strongly selective* dependency
# (Dharia et al. 2021, Nat Genet, PMC8049517): a gene is an SSD when
#   NormLRT >= 100, the gene-effect profile is left-skewed (mean < median),
#   and the gene is neither common-essential nor non-essential.
# The statistic is  NormLRT = 2 * (logL_skew_t - logL_normal),  a per-gene
# likelihood-ratio test of a 4-parameter Azzalini skew-t fit versus a normal
# fit to the gene's effect vector across a cohort of cell lines.
#
# DepMap fits the skew-t with R's `sn::selm`; here we fit the same
# Azzalini-Capitanio density in pure Python by maximum likelihood, including
# the nu-cycling fallback of Krill-Burger et al. 2023. Numerical optima will
# not be byte-identical to the R `sn` package, so absolute NormLRT magnitudes
# (and therefore the thresholded SSD calls) differ somewhat from the portal;
# quantifying that agreement is the point of the validation notebook.

# nu (degrees-of-freedom) restart ladder used both as multi-start seeds and as
# the Krill-Burger 2023 two-step fallback when the default fit fails.
_NU_RESTARTS: Tuple[float, ...] = (2.0, 5.0, 10.0, 25.0, 50.0, 100.0, 250.0, 500.0, 1000.0)


def _skewt_neg_loglik(params: np.ndarray, x: np.ndarray, fixed_log_nu: float = None) -> float:
    """
    Negative log-likelihood of the 4-parameter Azzalini-Capitanio skew-t.

    Density (location xi, scale omega>0, slant alpha, dof nu>0), with z=(x-xi)/omega:

        f(x) = (2/omega) * t_nu(z) * T_{nu+1}( alpha * z * sqrt((nu+1)/(nu+z^2)) )

    where t_nu is the Student-t pdf and T_{nu+1} the Student-t cdf. omega and nu
    are optimized in log-space for positivity; ``fixed_log_nu`` holds nu fixed
    (the first stage of the two-step fallback).
    """
    if fixed_log_nu is None:
        xi, log_omega, alpha, log_nu = params
    else:
        xi, log_omega, alpha = params
        log_nu = fixed_log_nu

    if not np.all(np.isfinite([xi, log_omega, alpha, log_nu])):
        return np.inf

    # Clip the log-parameters to keep exp() from overflowing on runaway steps;
    # nu ~ e^20 is already indistinguishable from the normal-tail limit.
    log_omega = float(np.clip(log_omega, -20.0, 20.0))
    log_nu = float(np.clip(log_nu, -2.0, 20.0))
    omega = np.exp(log_omega)
    nu = np.exp(log_nu)
    if omega <= 0 or nu <= 0 or not np.isfinite(omega) or not np.isfinite(nu):
        return np.inf

    z = (x - xi) / omega
    w = alpha * z * np.sqrt((nu + 1.0) / (z * z + nu))
    log_density = np.log(2.0) - log_omega + student_t.logpdf(z, df=nu) + student_t.logcdf(w, df=nu + 1.0)

    if not np.all(np.isfinite(log_density)):
        return np.inf
    return -float(np.sum(log_density))


def _fit_skewt_max_loglik(x: np.ndarray, ll_normal: float) -> float:
    """
    Maximized skew-t log-likelihood for a single gene's effect vector.

    Runs Nelder-Mead from several ``nu`` seeds (spanning light to heavy tails)
    and returns the best log-likelihood. If none is finite, the Krill-Burger
    two-step fallback is invoked (fix nu, fit (xi, omega, alpha), then refine
    all four) across the full ``_NU_RESTARTS`` ladder. Falls back to
    ``ll_normal`` if every attempt fails, so NormLRT is never spuriously large.
    """
    med = float(np.median(x))
    scale = float(np.std(x, ddof=1))
    if not np.isfinite(scale) or scale <= 0:
        return ll_normal
    log_scale = np.log(scale)
    # Seed the slant with the observed skew direction (left skew -> negative alpha).
    alpha0 = -2.0 if float(np.mean(x)) < med else 2.0

    opts = {"maxiter": 1000, "xatol": 1e-4, "fatol": 1e-4}

    def _optimize(p0, fixed_log_nu=None):
        try:
            res = minimize(
                _skewt_neg_loglik, np.asarray(p0, dtype=float),
                args=(x, fixed_log_nu), method="Nelder-Mead", options=opts,
            )
            ll = -float(res.fun)
            return ll if np.isfinite(ll) else -np.inf
        except Exception:
            return -np.inf

    best = -np.inf
    # Default: full 4-parameter fit from a few dof seeds spanning the range.
    for nu0 in (4.0, 25.0, 250.0):
        best = max(best, _optimize([med, log_scale, alpha0, np.log(nu0)]))

    # Fallback (Krill-Burger 2023): only if the default never produced a finite fit.
    if not np.isfinite(best):
        for nu0 in _NU_RESTARTS:
            fixed = float(np.log(nu0))
            try:
                res_a = minimize(
                    _skewt_neg_loglik, np.array([med, log_scale, alpha0], dtype=float),
                    args=(x, fixed), method="Nelder-Mead", options=opts,
                )
            except Exception:
                continue
            ll_a = -float(res_a.fun)
            if np.isfinite(ll_a):
                best = max(best, ll_a)
            # Second step: release nu, starting from the fixed-nu solution.
            xi_a, log_omega_a, alpha_a = res_a.x
            best = max(best, _optimize([xi_a, log_omega_a, alpha_a, fixed]))

    return best if np.isfinite(best) else ll_normal


def _normlrt_for_column(x: np.ndarray, min_lines: int) -> Tuple[float, float, float, int]:
    """
    Compute (normlrt, mean, median, n) for one gene's non-NaN effect vector.

    Returns NaN normlrt when there are fewer than ``min_lines`` observations or
    the sample is degenerate (zero variance).
    """
    x = x[~np.isnan(x)]
    n = int(x.size)
    if n < min_lines:
        return (np.nan, np.nan, np.nan, n)

    mu = float(np.mean(x))
    med = float(np.median(x))
    sd = float(np.std(x, ddof=0))  # MLE (population) standard deviation
    if not np.isfinite(sd) or sd <= 0:
        return (np.nan, mu, med, n)

    ll_normal = float(np.sum(norm.logpdf(x, mu, sd)))
    ll_skewt = _fit_skewt_max_loglik(x, ll_normal)
    normlrt = 2.0 * (ll_skewt - ll_normal)
    return (float(normlrt), mu, med, n)


def _normlrt_worker(matrix: np.ndarray, col_index: int, min_lines: int):
    """Top-level joblib worker: NormLRT for one column of a shared effect matrix."""
    return _normlrt_for_column(matrix[:, col_index], min_lines)


def compute_normlrt_scores(effect_df: pd.DataFrame,
                           cell_lines: list = None,
                           min_lines: int = 20,
                           n_jobs: int = -1,
                           max_genes: int = None,
                           cache_path: str = None,
                           verbose: bool = True) -> pd.DataFrame:
    """
    Compute per-gene NormLRT selectivity scores for a cohort of cell lines.

    For each gene the effect vector across ``cell_lines`` is fit to a normal and
    to a 4-parameter Azzalini skew-t by maximum likelihood, and
    ``NormLRT = 2 * (logL_skew_t - logL_normal)`` is returned along with the
    mean/median (for the left-skew test) and the sample size.

    Args:
        effect_df (pd.DataFrame): Gene-effect matrix (cell lines as index,
            genes as columns; more-negative = more essential).
        cell_lines (list, optional): Cohort to score over. Defaults to all rows.
        min_lines (int): Minimum non-NaN observations required to fit a gene.
        n_jobs (int): Parallelism for the per-gene fits (joblib; -1 = all cores).
        max_genes (int, optional): Cap the number of genes (debug/subsample).
        cache_path (str, optional): If given and the file exists, load it and
            skip computation; otherwise compute and write the result there.
        verbose (bool): Print progress.

    Returns:
        pd.DataFrame: Indexed by gene symbol with columns
            ``normlrt, mean_effect, median_effect, n_lines, left_skew``.
    """
    if cache_path is not None and os.path.exists(cache_path):
        if verbose:
            print(f"Loading cached NormLRT scores from {cache_path}")
        return pd.read_csv(cache_path, sep="\t", index_col=0)

    if cell_lines is not None:
        valid_cl = [cl for cl in cell_lines if cl in effect_df.index]
        missing = len(cell_lines) - len(valid_cl)
        if missing:
            warnings.warn(f"{missing} cell lines not found in the effect matrix and were ignored.")
        subset = effect_df.loc[valid_cl]
    else:
        subset = effect_df

    genes = list(subset.columns)
    if max_genes is not None:
        genes = genes[:max_genes]

    if verbose:
        print(f"Computing NormLRT for {len(genes)} genes over {subset.shape[0]} cell lines "
              f"(min_lines={min_lines}, n_jobs={n_jobs})...")

    matrix = subset[genes].to_numpy(dtype=float)  # loky memmaps this shared array across workers

    if _HAS_JOBLIB and n_jobs != 1:
        results = Parallel(n_jobs=n_jobs, verbose=(5 if verbose else 0))(
            delayed(_normlrt_worker)(matrix, j, min_lines) for j in range(len(genes))
        )
    else:
        results = [_normlrt_for_column(matrix[:, j], min_lines) for j in range(len(genes))]

    scores = pd.DataFrame(
        results, index=pd.Index(genes, name="gene"),
        columns=["normlrt", "mean_effect", "median_effect", "n_lines"],
    )
    scores["left_skew"] = scores["mean_effect"] < scores["median_effect"]

    if cache_path is not None:
        os.makedirs(os.path.dirname(os.path.abspath(cache_path)), exist_ok=True)
        scores.to_csv(cache_path, sep="\t")
        if verbose:
            print(f"Wrote NormLRT scores to {cache_path}")

    return scores


def identify_strongly_selective(cell_lines: list = None,
                                effect_df: pd.DataFrame = None,
                                dataset_version: str = None,
                                normlrt_threshold: float = 100.0,
                                threshold_mode: str = "fixed",
                                top_n: int = None,
                                require_left_skew: bool = True,
                                common_essential: list = None,
                                non_essential: list = None,
                                expr_df: pd.DataFrame = None,
                                exclude_controls: bool = True,
                                scores: pd.DataFrame = None,
                                return_scores: bool = False,
                                **normlrt_kwargs):
    """
    Identify strongly selective dependency (SSD) genes for a set of cell lines.

    Replicates DepMap's SSD criteria (Dharia et al. 2021): NormLRT above a
    threshold, left-sided skew (mean gene effect < median), excluding
    common-essential and non-essential genes.

    Args:
        cell_lines (list, optional): Cohort to analyze. Defaults to all lines in
            ``effect_df``.
        effect_df (pd.DataFrame, optional): Gene-effect matrix. Loaded from the
            configured ``dataset_version`` when omitted.
        dataset_version (str): DepMap release key used for auto-loading.
            Defaults to GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE from the global config.
        normlrt_threshold (float): Cutoff for the fixed threshold mode. DepMap
            uses 100 on the full pan-cancer cohort.
        threshold_mode (str): ``"fixed"`` uses ``normlrt_threshold`` directly;
            ``"empirical"`` uses ``mean(normlrt) + 2*std(normlrt)`` (the Score2
            ">2 SD" rule), appropriate for small cohorts where NormLRT is not
            comparable to the pan-cohort scale.
        top_n (int, optional): If set, ignore the threshold entirely and return
            the ``top_n`` genes with the highest NormLRT among the left-skew,
            non-control candidates, ranked most-selective first. Use to build a
            size-matched selective set for comparison against an external list.
        require_left_skew (bool): Require mean < median (DepMap's left-skew test).
        common_essential / non_essential (list, optional): Gene sets to exclude.
            Injected when available (consistent with the pipeline's design); if
            omitted and ``exclude_controls`` is True they are computed via
            :func:`infer_common_essentials` / :func:`identify_common_non_essentials`.
        expr_df (pd.DataFrame, optional): Expression matrix needed only to derive
            ``non_essential`` internally.
        exclude_controls (bool): Apply the common-essential / non-essential exclusion.
        scores (pd.DataFrame, optional): Precomputed NormLRT scores (from
            :func:`compute_normlrt_scores`) to reuse instead of recomputing.
        return_scores (bool): If True, also return the scored DataFrame.
        **normlrt_kwargs: Forwarded to :func:`compute_normlrt_scores`
            (e.g. ``min_lines``, ``n_jobs``, ``cache_path``).

    Returns:
        list | (list, pd.DataFrame): Sorted SSD gene symbols, optionally with the
            NormLRT score table.
    """
    if dataset_version is None:
        dataset_version = get_default_release()
    if effect_df is None:
        cfg = load_config()
        dataset_key = dataset_version.upper()
        dir_key = f"DATA_RAW_{dataset_key}"
        if dir_key not in cfg["DIRECTORIES"] or dataset_key not in cfg["DATASETS"]:
            raise ValueError(f"Dataset version '{dataset_version}' is not configured in global_settings.yaml")
        raw_dir = cfg["DIRECTORIES"][dir_key]
        effect_path = os.path.join(raw_dir, cfg["DATASETS"][dataset_key]["FILES"]["CRISPR_GENE_EFFECT"])
        effect_df = pd.read_csv(effect_path, index_col=0)
        effect_df.columns = [c.split()[0] for c in effect_df.columns]

    if scores is None:
        scores = compute_normlrt_scores(effect_df, cell_lines=cell_lines, **normlrt_kwargs)

    valid = scores.dropna(subset=["normlrt"])

    # Resolve the control sets to exclude (shared by both selection paths).
    if exclude_controls:
        if common_essential is None:
            common_essential = infer_common_essentials(cell_lines=cell_lines, effect_df=effect_df,
                                                        dataset_version=dataset_version)
        if non_essential is None:
            if expr_df is not None:
                non_essential = identify_common_non_essentials(cell_lines=cell_lines, expr_df=expr_df,
                                                               release=dataset_version)
            else:
                warnings.warn("No non_essential set and no expr_df provided; skipping the "
                              "non-essential exclusion from the SSD list.")
                non_essential = []
        exclude = set(common_essential) | set(non_essential)
    else:
        exclude = set()

    if top_n is not None:
        # Rank the left-skew, non-control candidates by NormLRT and take the top N
        # (ignores the threshold) -- a size-matched selective set.
        pool = valid[valid["left_skew"]] if require_left_skew else valid
        pool = pool[~pool.index.isin(exclude)]
        selected = pool.sort_values("normlrt", ascending=False).head(int(top_n))
        ssd_genes = list(selected.index)  # ranked most-selective first
        rng = (f"{selected['normlrt'].min():.1f}-{selected['normlrt'].max():.1f}"
               if len(selected) else "n/a")
        print(f"Selected top {len(ssd_genes)} strongly selective genes by NormLRT "
              f"(from {len(pool)} left-skew, non-control candidates; score range {rng}).")
        return (ssd_genes, scores) if return_scores else ssd_genes

    if threshold_mode == "empirical":
        cutoff = float(valid["normlrt"].mean() + 2.0 * valid["normlrt"].std(ddof=1))
        print(f"Empirical NormLRT cutoff (mean + 2*SD): {cutoff:.2f}")
    elif threshold_mode == "fixed":
        cutoff = float(normlrt_threshold)
    else:
        raise ValueError(f"Unknown threshold_mode '{threshold_mode}'. Use 'fixed' or 'empirical'.")

    selected = valid[valid["normlrt"] >= cutoff]
    if require_left_skew:
        selected = selected[selected["left_skew"]]
    ssd_genes = sorted(set(selected.index) - exclude)
    print(f"Identified {len(ssd_genes)} strongly selective genes "
          f"(NormLRT cutoff {cutoff:.1f}, left_skew={require_left_skew}, "
          f"exclude_controls={exclude_controls}).")

    return (ssd_genes, scores) if return_scores else ssd_genes
