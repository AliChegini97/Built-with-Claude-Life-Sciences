"""
Variability Scoring Engine
==========================

Turns a cohort's CRISPR gene-effect matrix and pre-computed decision boundaries into a
per-gene **variability score** (``score_``): the shared scoring core of the
Static / Dynamic algorithms.

Given the transition-band boundaries ``(b0, b1, b2)`` — computed by
``decision_boundaries.py`` — this module measures, for each gene across the target cell
lines, three quantities and combines them:

- **Overlap** — how much of the gene's across-cell-line distribution falls inside the
  band ``[b2, b1]`` (pluggable via ``OVERLAP_METRICS`` / ``get_overlap_metric``:
  ``"alpha"`` count-with-centering-penalty, ``"beta"`` KDE density-mass ratio).
- **Std** — dispersion across cell lines (sample std, ``ddof=1``).
- **Uniformity** — Wasserstein distance of the standardized gene from a uniform
  reference (``get_uniform_reference``); lower = more uniform / spread.

``rank_and_score`` converts the three into fractional ranks and averages them into
``score_``; ``calculate_variability`` is the end-to-end entry point (boundaries
injected). Only ``b1`` / ``b2`` enter the scoring; ``b0`` is accepted for signature
parity with the PCA family.

**Boundary functions moved out.** All ``b0`` / ``b1`` / ``b2`` machinery now lives in
``decision_boundaries.py``. It is re-exported below for backward compatibility, so
existing ``from ...legacy_variability import <boundary fn>`` call sites keep working;
new code should import boundaries from ``decision_boundaries`` directly. See
``docs/variability_module_schema.md`` and ``docs/boundary_methods.md``.
"""

from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, wasserstein_distance

# ---------------------------------------------------------------------------
# Backward-compatibility re-exports. The decision-boundary functions were moved
# to ``decision_boundaries``; importing them here keeps existing call sites
# (tests, scripts, notebooks) working unchanged. Prefer importing from
# ``decision_boundaries`` in new code.
# ---------------------------------------------------------------------------
from apps.DepMapVariablyEssential.modules.decision_boundaries import (  # noqa: F401
    _grid_points,
    approxfun_density,
    _gaussian_density_crossing,
    kde_density_crossing,
    _subsample,
    _class_densities,
    _fit_mixing_weight,
    _prior_mixture,
    _estimate_prior,
    _posterior_crossing_gaussian,
    _posterior_crossing_density,
    _admissible_window,
    _model_posterior_roots,
    _equal_density_crossing,
    _band_midpoint,
    _band_posterior,
    BOUNDARY_METHODS,
    get_boundary_method,
    posterior_decision_boundary,
    calculate_boundaries,
    resolve_control_symbols,
    compute_boundaries_from_sets,
)


def get_uniform_reference() -> np.ndarray:
    """
    Return a uniform reference vector for uniformity calculation.
    
    Reads the reference size from local_config.yaml (defaults to 1000).

    Returns:
        np.ndarray: A vector of uniformly distributed random numbers.
    """
    import yaml
    
    size = 1000
    config_path = Path(__file__).parent.parent / "local_config.yaml"
    if config_path.exists():
        with open(config_path, "r") as f:
            config = yaml.safe_load(f)
            if config and "VARIABILITY" in config and "UNIFORM_REFERENCE_SIZE" in config["VARIABILITY"]:
                size = int(config["VARIABILITY"]["UNIFORM_REFERENCE_SIZE"])

    # Draw from a *local* RandomState so we never reseed or advance the global
    # NumPy RNG as a side effect (that would silently perturb any other
    # ``np.random.*`` consumer and undercut the project's determinism guarantees).
    # ``RandomState(123)`` reproduces the previous global-seed draw byte-for-byte,
    # so variability scores are unchanged.
    rng = np.random.RandomState(123)
    return rng.uniform(-3**0.5, 3**0.5, size)


def overlap_metric_alpha(value: np.ndarray, b1: float, b2: float) -> float:
    """
    Calculate the original overlap metric score.
    
    The metric balances the proportion of values strictly between `b2` and `b1` (s1) 
    against a normalized distance penalty (s2) from the mean to the boundary center.

    Args:
        value (np.ndarray): The data points to evaluate.
        b1 (float): The upper bound.
        b2 (float): The lower bound.

    Returns:
        float: The calculated overlap metric score.
    """
    s1 = np.sum((value < b1) & (value > b2)) / len(value)
    
    if s1 > 0.25:
        return float(s1)
        
    band_width = abs(b1 - b2)
    if band_width == 0:
        # Degenerate zero-width band: the centering penalty is undefined (the
        # in-band proportion s1 is necessarily 0 over an empty open interval), so
        # fall back to s1 instead of dividing by zero.
        return float(s1)

    mean_val = np.mean(value)
    mean_b = (b1 + b2) / 2.0
    s2 = abs(mean_val - mean_b) / band_width

    return float(s1 - s2)


def overlap_metric_beta(value: np.ndarray, b1: float, b2: float) -> float:
    """
    Calculate KDE-based overlap as the density area ratio between boundaries.

    The score is the ratio of the area under the fitted density curve between
    `b2` and `b1` to the total area under the fitted density curve. Invalid or
    non-estimable inputs return np.nan.

    Args:
        value (np.ndarray): The data points to evaluate.
        b1 (float): The upper bound.
        b2 (float): The lower bound.

    Returns:
        float: KDE area ratio between the boundaries, bounded to [0, 1], or
            np.nan for invalid inputs.
    """
    values = np.asarray(value, dtype=float)
    values = values[np.isfinite(values)]

    # Non-estimable inputs return np.nan; downstream ranking (``rank_and_score``)
    # treats a NaN overlap as the least-variable rank, so no per-gene diagnostics
    # are emitted here (this runs once per gene over ~18k genes).
    if len(values) < 2 or not np.isfinite([b1, b2]).all():
        return np.nan

    lo, hi = sorted((float(b1), float(b2)))
    if hi <= lo:
        return np.nan

    std_val = float(np.std(values, ddof=1))
    if std_val <= 0:
        return np.nan

    try:
        kde = gaussian_kde(values, bw_method="silverman")
        interval_area = float(kde.integrate_box_1d(lo, hi))
        total_area = float(kde.integrate_box_1d(-np.inf, np.inf))
    except Exception:
        return np.nan

    if not np.isfinite(interval_area) or not np.isfinite(total_area) or total_area <= 0:
        return np.nan

    return float(np.clip(interval_area / total_area, 0.0, 1.0))


OVERLAP_METRICS: dict[str, Callable[[np.ndarray, float, float], float]] = {
    "alpha": overlap_metric_alpha,
    "beta": overlap_metric_beta,
}


def get_overlap_metric(overlap_metric: str) -> Callable[[np.ndarray, float, float], float]:
    """
    Resolve a named overlap metric from the central registry.

    Args:
        overlap_metric (str): Name of the overlap metric to use.

    Returns:
        Callable[[np.ndarray, float, float], float]: The selected overlap metric function.
    """
    try:
        return OVERLAP_METRICS[overlap_metric]
    except KeyError as exc:
        valid_metrics = ", ".join(sorted(OVERLAP_METRICS))
        raise ValueError(
            f"Unknown overlap_metric '{overlap_metric}'. Choose from: {valid_metrics}."
        ) from exc


def calculate_variability_metrics(
    gene_effect_df: pd.DataFrame, 
    cell_line_ids: list, 
    b1: float, 
    b2: float, 
    s_vector: np.ndarray,
    overlap_metric: str = "alpha"
) -> pd.DataFrame:
    """
    Calculate the raw metrics (Mean, Std, Overlap, Uniformity) for all genes.

    Args:
        gene_effect_df (pd.DataFrame): Gene effect matrix (cell lines as index, genes as columns).
        cell_line_ids (list): List of cell line IDs to include in the calculation.
        b1 (float): Upper overlap boundary.
        b2 (float): Lower overlap boundary.
        s_vector (np.ndarray): Reference uniform vector for Wasserstein distance.
        overlap_metric (str, optional): Named overlap metric used to compute the
            Overlap column. Defaults to "alpha" for backward compatibility.

    Returns:
        pd.DataFrame: DataFrame containing variability metrics per gene.
    """
    overlap_metric_fn = get_overlap_metric(overlap_metric)
    subset_df = gene_effect_df.loc[cell_line_ids]
    results = []
    
    for idx, col in enumerate(subset_df.columns):
        gene_effects = subset_df[col].dropna().values
        n_cell = len(gene_effects)
        
        if n_cell < 2:
            metrics = {
                'Mean': np.nan,
                'Std': np.nan,
                'Overlap': np.nan,
                'Uniformity': np.nan
            }
        else:
            mean_val = np.mean(gene_effects)
            std_val = np.std(gene_effects, ddof=1)
            
            if std_val == 0:
                scaled_gene_effects = np.zeros_like(gene_effects)
            else:
                scaled_gene_effects = (gene_effects - mean_val) / std_val
                
            metrics = {
                'Mean': mean_val,
                'Std': std_val,
                'Overlap': overlap_metric_fn(gene_effects, b1, b2),
                'Uniformity': wasserstein_distance(scaled_gene_effects, s_vector)
            }
            
        results.append({
            'gene_i': idx + 1,  # 1-indexed to match R
            'SYMBOL': col,
            'NCell': n_cell,
            **metrics
        })
        
    return pd.DataFrame(results)


def rank_and_score(df: pd.DataFrame) -> pd.DataFrame:
    """
    Assign fractional ranks to each metric and average them into the final score.

    Ranks are in ``(0, 1]``:
    - overlap_rank: Overlap ranked ascending (higher overlap -> higher rank)
    - std_rank: Std ranked ascending (higher dispersion -> higher rank)
    - uniformity_rank: Uniformity ranked descending (more uniform/spread -> higher rank)

    Ties share an averaged rank (``method="average"``) rather than being split
    arbitrarily by input order. A NaN metric -- a gene with too few cell lines
    (whole-row NaN) or a NaN overlap returned by the KDE ``beta`` metric on a
    zero-variance gene -- is assigned the *smallest* rank on that axis
    (``na_option="top"``), i.e. treated as least variable, so degenerate /
    under-observed genes can never inflate to the top of the ranking.

    On a strictly tie-free, NaN-free column this reproduces the previous
    sort/``arange`` ranks exactly. Note the ``alpha`` overlap metric is *not*
    tie-free in practice -- its ``s1 > 0.25`` branch returns the discrete in-band
    proportion ``k/n``, so a sizeable fraction of genes tie -- so ``alpha`` scores
    shift slightly versus the old arbitrary input-order tie-breaking (on the real
    DepMap myeloid cohort: ~17% of genes change, ``max|delta score_| ~ 0.002``,
    Spearman ~ 1.0). That shift is the intended fix; the ``beta`` metric is
    near-continuous and effectively unchanged.

    Args:
        df (pd.DataFrame): DataFrame containing 'Overlap', 'Std', and 'Uniformity' columns.

    Returns:
        pd.DataFrame: The DataFrame (row order stable on 'gene_i') updated with
            rank columns and a final 'score_'.
    """
    n_genes = len(df)

    # Stable, deterministic row order for the returned frame.
    df = df.sort_values(by='gene_i').copy()

    df['overlap_rank'] = df['Overlap'].rank(method='average', ascending=True, na_option='top') / n_genes
    df['std_rank'] = df['Std'].rank(method='average', ascending=True, na_option='top') / n_genes
    df['uniformity_rank'] = df['Uniformity'].rank(method='average', ascending=False, na_option='top') / n_genes

    # Compute the final ensemble score
    df['score_'] = (df['overlap_rank'] + df['std_rank'] + df['uniformity_rank']) / 3.0

    return df


def calculate_variability(
    effect_df: pd.DataFrame,
    target_cell_lines: list,
    b0: float,
    b1: float,
    b2: float,
    overlap_metric: str = "alpha",
) -> pd.DataFrame:
    """
    Score gene variability for a target cohort against pre-computed density boundaries.

    This is the shared scoring core of the former ``calculate_static_variability`` and
    ``calculate_dynamic_variability``: once the ``(b0, b1, b2)`` boundaries are supplied,
    "static" vs "dynamic" differ only in which control gene sets and cohort were used to
    compute those boundaries. The caller builds them (via :func:`resolve_control_symbols`
    or ``get_ground_truth_sets`` + :func:`compute_boundaries_from_sets`) and injects the
    result here. Only ``b1``/``b2`` enter the scoring; ``b0`` is accepted for signature
    parity with the PCA-family algorithms.
    """
    valid_target_cl = sorted(set(target_cell_lines) & set(effect_df.index))

    # Reference uniform distribution for the Wasserstein uniformity metric
    s_vector = get_uniform_reference()

    variability_df = calculate_variability_metrics(
        effect_df,
        valid_target_cl,
        b1,
        b2,
        s_vector,
        overlap_metric=overlap_metric,
    )

    variability_df = rank_and_score(variability_df)

    return variability_df
