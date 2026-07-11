"""
Mixture-KDE Posterior Transform  ``GeneEffect -> P(essential | x)``
==================================================================

Turn a DepMap CRISPR **gene-effect** matrix (cell lines x genes; more negative =
more essential) into a **posterior essentiality probability** matrix
``P(essential | x)`` of the same shape, calibrated from the gold-standard
Achilles control gene sets. This is the DepMap ``CRISPRGeneDependency`` idea
re-derived with the project's own mixture-KDE machinery, so the two can be
compared directly (both live in ``[0, 1]``, higher = more essential).

The transform mirrors the ``"mixture_kde"`` configuration of
``decision_boundaries.py`` and **reuses its fitted objects verbatim** rather than
re-implementing them:

- **Class likelihoods** ``f_E`` / ``f_N`` are the Silverman-bandwidth Gaussian KDEs
  fit to the pooled essential / non-essential control scores
  (:func:`decision_boundaries._class_densities` with ``model="kde"``).
- **Prior** ``pi_E = P(essential)`` is the data-driven **mixture** weight fit under
  those same KDE class densities on the pooled cohort population
  (:func:`decision_boundaries._estimate_prior` with ``posterior_prior="mixture"``,
  ``posterior_model="kde"`` -- i.e. the coherent "mixture-KDE" prior). It is the
  concave, deterministic fixed-component EM of :func:`_fit_mixing_weight`.
- **Posterior** is Bayes' rule with those pieces::

      P(essential | x) = pi_E f_E(x) / ( pi_E f_E(x) + (1 - pi_E) f_N(x) )

  the ``q``-agnostic form of the ``P(essential | x) = q`` contour that
  ``decision_boundaries`` solves for the ``b0`` / ``b1`` / ``b2`` boundaries. The
  crossover ``b0`` (``P = 0.5``) of the *same* posterior is retained only to
  resolve the far tails (see below).

Tail handling
-------------

``_class_densities("kde", ...)`` returns ``interp1d`` callables that yield ``NaN``
outside the control grid ``[min - 3bw, max + 3bw]``. Following the module's own
convention (:func:`_fit_mixing_weight` does ``np.nan_to_num(..., nan=0.0)``), an
out-of-support density is treated as ``0``. That leaves only the doubly-out-of-support
tail (both densities ``0``), which is resolved by the sign of ``x - b0``: below the
crossover -> essential (``P = 1``), above -> non-essential (``P = 0``). A missing
gene-effect score (``NaN``) stays ``NaN`` so downstream comparisons drop it.

Entry points
------------

- :func:`resolve_control_genes` -- intersect the Achilles control tables with the
  effect matrix columns (the ``"SYMBOL (ENTREZ)"`` join key is shared, no metadata
  needed).
- :func:`fit_posterior_transform` -- pool the controls over a cohort, fit
  ``(f_N, f_E, pi_E, b0)`` and return a :class:`PosteriorTransform`.
- :func:`PosteriorTransform.posterior` -- vectorized ``x -> P(essential | x)``.
- :func:`transform_effect_matrix` -- apply the fit to a whole effect matrix.

Per-cell-line variant
---------------------

The global fit above pools every cell line into one ``(f_N, f_E, pi_E, b0)`` applied
uniformly. :func:`fit_posterior_transform_per_line` instead fits an independent
transform for **each** cell line -- from that line's own control scores and gene-effect
population -- by delegating to :func:`fit_posterior_transform` with a single-line
``cohort=[cl]`` (so it reuses the exact global-fit code path). The posterior is then
*line-relative* and absorbs per-screen scale differences, closer to how DepMap's
``CRISPRGeneDependency`` is calibrated. Thin lines (< ``min_controls`` controls on a
side) are guarded to an all-NaN row (default) or a pooled fallback. The result is a
:class:`PerLinePosteriorTransform`, whose ``.transform`` builds the posterior matrix and
``.params_table`` exposes the per-line ``pi_E`` / ``b0`` diagnostics.
"""

from __future__ import annotations

import contextlib
import io
from dataclasses import dataclass, field
from typing import Callable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

# Reuse the validated mixture-KDE machinery verbatim so this transform stays
# byte-faithful to the boundary engine's "mixture_kde" configuration.
from apps.DepMapVariablyEssential.modules.decision_boundaries import (
    _class_densities,
    _estimate_prior,
    _subsample,
    posterior_decision_boundary,
)

__all__ = [
    "PosteriorTransform",
    "PerLinePosteriorTransform",
    "resolve_control_genes",
    "fit_posterior_transform",
    "fit_posterior_transform_per_line",
    "transform_effect_matrix",
]


def resolve_control_genes(
    effect_df: pd.DataFrame,
    ess_control_df: pd.DataFrame,
    non_control_df: pd.DataFrame,
    gene_col: str = "Gene",
) -> Tuple[List[str], List[str]]:
    """Resolve the essential / non-essential control gene identifiers present in ``effect_df``.

    The Achilles control tables (``AchillesCommonEssentialControls.csv`` /
    ``AchillesNonessentialControls.csv``) carry a single ``gene_col`` column of
    DepMap ``"SYMBOL (ENTREZ)"`` identifiers -- exactly the column labels of the
    gene-effect / gene-dependency matrices -- so the two intersect directly with no
    ``Gene.csv`` metadata join. Results are ``sorted`` for run-to-run determinism
    (the pooled-population order feeds the seeded mixture-prior subsample).

    Args:
        effect_df: Gene-effect matrix (cell lines x genes) whose columns are the
            ``"SYMBOL (ENTREZ)"`` identifiers.
        ess_control_df: Achilles common-essential control table.
        non_control_df: Achilles non-essential control table.
        gene_col: Name of the identifier column in both control tables.

    Returns:
        ``(ess_genes, non_ess_genes)`` -- the control identifiers found in
        ``effect_df.columns``.
    """
    cols = set(effect_df.columns)
    ess = sorted(set(ess_control_df[gene_col].astype(str)) & cols)
    non = sorted(set(non_control_df[gene_col].astype(str)) & cols)
    if not ess or not non:
        raise ValueError(
            "No control genes matched effect_df.columns. Expected the Achilles "
            f"'{gene_col}' 'SYMBOL (ENTREZ)' identifiers to match the effect-matrix "
            f"columns (matched: {len(ess)} essential, {len(non)} non-essential). "
            "Are the effect columns still in 'SYMBOL (ENTREZ)' form?"
        )
    return ess, non


@dataclass
class PosteriorTransform:
    """A fitted mixture-KDE posterior transform.

    Holds the two class-likelihood callables, the mixture prior, and the crossover
    ``b0`` -- everything :func:`posterior` needs to map a gene-effect score ``x`` to
    ``P(essential | x)``. Produced by :func:`fit_posterior_transform`.

    Attributes:
        f_noness / f_ess: class-conditional density callables ``f_N(x)`` / ``f_E(x)``.
        pi_e: mixture prior ``P(essential)``.
        b0: crossover ``P(essential | x) = 0.5`` (used only for the doubly-out-of-support
            tail fill).
        posterior_model / posterior_prior: the density family / prior strategy used.
        n_ess / n_non: pooled finite control-score counts backing ``f_E`` / ``f_N``.
        cohort_size: number of cell lines pooled.
        meta: free-form fit diagnostics (medians, control caps, etc.).
    """

    f_noness: Callable[[np.ndarray], np.ndarray]
    f_ess: Callable[[np.ndarray], np.ndarray]
    pi_e: float
    b0: float
    posterior_model: str = "kde"
    posterior_prior: str = "mixture"
    n_ess: int = 0
    n_non: int = 0
    cohort_size: int = 0
    meta: dict = field(default_factory=dict)

    def posterior(self, x) -> np.ndarray:
        """Vectorized ``x -> P(essential | x)`` for the mixture-KDE posterior.

        Applies Bayes' rule ``pi_E f_E / (pi_E f_E + (1 - pi_E) f_N)`` with
        out-of-support densities treated as ``0`` (mirroring the module's
        ``nan_to_num`` convention), the doubly-out-of-support tail resolved by the
        sign of ``x - b0``, and ``NaN`` inputs preserved as ``NaN``.

        Args:
            x: scalar or array of gene-effect scores.

        Returns:
            ``np.ndarray`` (same shape as ``x``) of posteriors in ``[0, 1]``; ``NaN``
            where ``x`` is ``NaN``.
        """
        x = np.asarray(x, dtype=float)
        finite = np.isfinite(x)

        fe = np.nan_to_num(np.asarray(self.f_ess(x), dtype=float), nan=0.0)
        fn = np.nan_to_num(np.asarray(self.f_noness(x), dtype=float), nan=0.0)

        num = self.pi_e * fe
        den = num + (1.0 - self.pi_e) * fn

        with np.errstate(invalid="ignore", divide="ignore"):
            post = np.where(den > 0, num / den, np.nan)

        # Doubly-out-of-support tail (both densities 0): resolve by side of the
        # crossover -- below b0 is essential, above is non-essential.
        tail = finite & ~(den > 0)
        post = np.where(tail, np.where(x < self.b0, 1.0, 0.0), post)

        post = np.clip(post, 0.0, 1.0)
        return np.where(finite, post, np.nan)


def fit_posterior_transform(
    effect_df: pd.DataFrame,
    ess_genes: Sequence[str],
    non_ess_genes: Sequence[str],
    cohort: Optional[Sequence[str]] = None,
    posterior_model: str = "kde",
    posterior_prior: str = "mixture",
    control_cap: Optional[int] = None,
    seed: int = 42,
) -> PosteriorTransform:
    """Fit the mixture-KDE posterior transform from pooled control scores.

    Pools the essential / non-essential control effect scores over ``cohort`` (all
    cell lines by default), fits the KDE class densities and the mixture prior with
    ``decision_boundaries``' own helpers, and locates the crossover ``b0``. The
    defaults (``posterior_model="kde"``, ``posterior_prior="mixture"``) are the
    coherent **mixture-KDE** configuration: under the KDE family a bare ``"mixture"``
    prior *is* the ``"mixture_kde"`` prior.

    Args:
        effect_df: gene-effect matrix (cell lines x genes; more negative = more
            essential), columns in ``"SYMBOL (ENTREZ)"`` form.
        ess_genes / non_ess_genes: control identifiers (see
            :func:`resolve_control_genes`).
        cohort: cell lines to pool over. Defaults to every row of ``effect_df``.
        posterior_model: density family for ``f_E`` / ``f_N`` (``"kde"`` default;
            ``"gaussian"`` / ``"skewnorm"`` / ``"t"`` also accepted, forwarded to
            :func:`decision_boundaries._class_densities`).
        posterior_prior: prior strategy for ``pi_E`` (``"mixture"`` default;
            ``"equal"`` / ``"controls"`` / a float / a pinned ``"mixture_*"`` also
            accepted, forwarded to :func:`decision_boundaries._estimate_prior`).
        control_cap: if set, deterministically subsample each pooled control array to
            at most this many points before the KDE fit (speed; the density is
            indistinguishable). ``None`` uses every control score.
        seed: subsample seed (shared with the module's ``_subsample``).

    Returns:
        A fitted :class:`PosteriorTransform`.
    """
    # sorted() keeps the pooled-array order deterministic -- the seeded mixture-prior
    # subsample depends on it (mirrors compute_boundaries_from_sets).
    cohort = sorted(set(cohort) & set(effect_df.index)) if cohort is not None else list(effect_df.index)
    if not cohort:
        raise ValueError("No cohort cell lines are present in effect_df.index.")

    ess_cols = sorted(set(ess_genes) & set(effect_df.columns))
    non_cols = sorted(set(non_ess_genes) & set(effect_df.columns))
    if not ess_cols or not non_cols:
        raise ValueError("No control genes present in effect_df.columns after intersection.")

    sub = effect_df.loc[cohort]

    df_ess = sub[ess_cols].to_numpy(dtype=float).ravel()
    df_ess = df_ess[np.isfinite(df_ess)]
    df_noness = sub[non_cols].to_numpy(dtype=float).ravel()
    df_noness = df_noness[np.isfinite(df_noness)]
    if df_ess.size < 2 or df_noness.size < 2:
        raise ValueError("Too few finite control scores to fit the posterior.")

    # Full population for the mixture prior (pooled cohort effect matrix), matching
    # compute_boundaries_from_sets.
    population = sub.to_numpy(dtype=float).ravel()
    population = population[np.isfinite(population)]

    # Optional deterministic control subsample (KDE grid eval is O(n_grid * n_ctrl)).
    ess_fit = _subsample(df_ess, cap=control_cap, seed=seed) if control_cap else df_ess
    non_fit = _subsample(df_noness, cap=control_cap, seed=seed) if control_cap else df_noness

    # Class likelihoods f_N, f_E (order: noness, ess) -- verbatim module fit.
    f_noness, f_ess = _class_densities(posterior_model, non_fit, ess_fit)

    # Mixture prior pi_E under the same family (coherent "mixture_kde").
    pi_e = _estimate_prior(
        posterior_prior, df_noness, df_ess, population=population, posterior_model=posterior_model
    )

    # Crossover b0 = P(essential | x) = 0.5 of the same posterior, over the
    # data-driven interval between the control medians (matches calculate_boundaries).
    mu_ess = float(np.median(df_ess))
    mu_non = float(np.median(df_noness))
    lo, hi = sorted((mu_ess, mu_non))
    b0 = float(posterior_decision_boundary(df_noness, df_ess, pi_e, interval=(lo, hi),
                                           posterior_model=posterior_model))

    return PosteriorTransform(
        f_noness=f_noness,
        f_ess=f_ess,
        pi_e=float(pi_e),
        b0=b0,
        posterior_model=str(posterior_model),
        posterior_prior=str(posterior_prior),
        n_ess=int(df_ess.size),
        n_non=int(df_noness.size),
        cohort_size=len(cohort),
        meta={
            "median_ess": mu_ess,
            "median_non": mu_non,
            "n_ess_genes": len(ess_cols),
            "n_non_genes": len(non_cols),
            "control_cap": control_cap,
            "population_size": int(population.size),
        },
    )


def transform_effect_matrix(
    effect_df: pd.DataFrame,
    fit: PosteriorTransform,
    block_genes: int = 2000,
) -> pd.DataFrame:
    """Apply a fitted transform to a whole gene-effect matrix.

    Maps every ``(cell line, gene)`` effect score to ``P(essential | x)``,
    column-blocking to bound peak memory. The result has the same index and columns
    as ``effect_df`` (so it aligns cell-for-cell / gene-for-gene with DepMap's
    ``CRISPRGeneDependency``), with ``NaN`` preserved where the effect is missing.

    Args:
        effect_df: gene-effect matrix to transform.
        fit: a :class:`PosteriorTransform`.
        block_genes: number of gene columns to process per block.

    Returns:
        A cell-lines x genes ``DataFrame`` of posteriors in ``[0, 1]``.
    """
    n_genes = effect_df.shape[1]
    out = np.empty(effect_df.shape, dtype=float)
    values = effect_df.to_numpy(dtype=float)
    for start in range(0, n_genes, block_genes):
        stop = min(start + block_genes, n_genes)
        out[:, start:stop] = fit.posterior(values[:, start:stop])
    return pd.DataFrame(out, index=effect_df.index, columns=effect_df.columns)


# ---------------------------------------------------------------------------
# Per-cell-line variant
# ---------------------------------------------------------------------------
@dataclass
class PerLinePosteriorTransform:
    """A per-cell-line collection of mixture-KDE posterior fits.

    Each cell line gets its **own** transform, fit from that line's control scores and
    its own gene-effect population, so the posterior is *line-relative*: the same effect
    score can map to a different ``P`` in different lines because each line's controls
    define its own essential / non-essential reference. This mirrors the per-screen
    calibration behind DepMap's ``CRISPRGeneDependency`` and contrasts with the single
    global fit of :func:`fit_posterior_transform`.

    A line with fewer than ``min_controls`` finite scores on either control side is
    "thin": it gets no per-line fit (``fits[cl] is None``) and, per ``thin_line``, either
    an all-``NaN`` row (``"nan"``) or the pooled ``global_fit`` (``"global"``).

    Attributes:
        fits: ``{cell_line: PosteriorTransform | None}`` (``None`` = thin line).
        global_fit: pooled fallback, used only when ``thin_line == "global"``.
        min_controls: per-side finite-control threshold to attempt a per-line fit.
        thin_line: thin-line policy, ``"nan"`` (default) or ``"global"``.
        posterior_model / posterior_prior: density family / prior used per line.
    """

    fits: dict
    global_fit: Optional["PosteriorTransform"] = None
    min_controls: int = 30
    thin_line: str = "nan"
    posterior_model: str = "kde"
    posterior_prior: str = "mixture"

    def _fit_for(self, cl):
        """The transform to use for cell line ``cl`` (its own fit, or the global
        fallback for a thin line under ``thin_line="global"``; else ``None``)."""
        fit = self.fits.get(cl)
        if fit is None and self.thin_line == "global":
            return self.global_fit
        return fit

    @property
    def n_fit(self) -> int:
        """Number of cell lines with a successful per-line fit."""
        return sum(1 for v in self.fits.values() if v is not None)

    def params_table(self) -> pd.DataFrame:
        """Per-line diagnostics indexed by cell line.

        Columns: ``pi_e``, ``b0``, ``n_ess``, ``n_non`` (finite control-score counts),
        and ``status`` (``"fit"`` or ``"thin"``). The distribution of ``pi_e`` / ``b0``
        across lines is the per-line heterogeneity the global fit collapses to a scalar.
        """
        rows = {}
        for cl, fit in self.fits.items():
            if fit is None:
                rows[cl] = {"pi_e": np.nan, "b0": np.nan, "n_ess": 0, "n_non": 0,
                            "status": "thin"}
            else:
                rows[cl] = {"pi_e": fit.pi_e, "b0": fit.b0, "n_ess": fit.n_ess,
                            "n_non": fit.n_non, "status": "fit"}
        cols = ["pi_e", "b0", "n_ess", "n_non", "status"]
        return pd.DataFrame.from_dict(rows, orient="index").reindex(columns=cols)

    def transform(self, effect_df: pd.DataFrame) -> pd.DataFrame:
        """Apply each line's own transform to its row of ``effect_df``.

        Returns a cell-lines x genes ``DataFrame`` of posteriors in ``[0, 1]``; a thin
        line under ``thin_line="nan"`` is an all-``NaN`` row. Rows / columns follow
        ``effect_df`` so the result aligns with the global posterior and DepMap's
        ``CRISPRGeneDependency``.
        """
        values = effect_df.to_numpy(dtype=float)
        out = np.full(effect_df.shape, np.nan)
        for i, cl in enumerate(effect_df.index):
            fit = self._fit_for(cl)
            if fit is not None:
                out[i, :] = fit.posterior(values[i, :])
        return pd.DataFrame(out, index=effect_df.index, columns=effect_df.columns)


def fit_posterior_transform_per_line(
    effect_df: pd.DataFrame,
    ess_genes: Sequence[str],
    non_ess_genes: Sequence[str],
    posterior_model: str = "kde",
    posterior_prior: str = "mixture",
    min_controls: int = 30,
    thin_line: str = "nan",
    n_jobs: int = 1,
    verbose: bool = False,
) -> PerLinePosteriorTransform:
    """Fit an independent mixture-KDE posterior for every cell line.

    For each cell line the transform is fit from **that line's** control scores and its
    own gene-effect population, by delegating to :func:`fit_posterior_transform` with a
    single-line ``cohort=[cl]`` -- so the per-line fit reuses the exact, validated
    global-fit code path (no separate math). Lines with fewer than ``min_controls``
    finite scores on either control side are left unfit and handled per ``thin_line``
    (see :class:`PerLinePosteriorTransform`).

    The chatty per-line boundary prints from ``decision_boundaries`` are suppressed; a
    fit that raises is caught and treated as a thin line, so one bad line never aborts
    the sweep.

    Args:
        effect_df: gene-effect matrix (cell lines x genes), columns in
            ``"SYMBOL (ENTREZ)"`` form.
        ess_genes / non_ess_genes: control identifiers (see
            :func:`resolve_control_genes`).
        posterior_model / posterior_prior: forwarded to each per-line
            :func:`fit_posterior_transform` (defaults ``"kde"`` / ``"mixture"``).
        min_controls: per-side finite-control threshold to attempt a per-line fit
            (default 30 -- a KDE wants more points than a Gaussian's two moments).
        thin_line: policy for lines below ``min_controls`` -- ``"nan"`` (default,
            all-``NaN`` row) or ``"global"`` (fall back to a pooled global fit).
        n_jobs: parallelism for the per-line fits (joblib; ``1`` = serial).
        verbose: print progress every 100 lines (serial path).

    Returns:
        A :class:`PerLinePosteriorTransform`.
    """
    if thin_line not in ("nan", "global"):
        raise ValueError(f"thin_line must be 'nan' or 'global', got {thin_line!r}.")
    # Per-line fitting keys everything by cell line; a duplicate label cannot be skipped
    # or keyed unambiguously (and would collapse silently in the fits dict / transform),
    # so fail fast with a clear message rather than a cryptic downstream error.
    if effect_df.index.has_duplicates:
        dups = effect_df.index[effect_df.index.duplicated()].unique().tolist()
        raise ValueError(
            f"effect_df.index has {len(dups)} duplicate cell-line label(s) (e.g. {dups[:3]}); "
            "per-line fitting requires unique cell-line identifiers. Deduplicate the rows first."
        )

    ess_cols = sorted(set(ess_genes) & set(effect_df.columns))
    non_cols = sorted(set(non_ess_genes) & set(effect_df.columns))
    if not ess_cols or not non_cols:
        raise ValueError("No control genes present in effect_df.columns after intersection.")

    # Per-line control coverage (vectorized once as positional arrays, so the thin-line
    # guard never does an index-label lookup -- robust even if the caller's index is odd).
    ess_counts = effect_df[ess_cols].notna().sum(axis=1).to_numpy()
    non_counts = effect_df[non_cols].notna().sum(axis=1).to_numpy()
    lines = list(effect_df.index)

    def _fit_one(i, cl):
        if ess_counts[i] < min_controls or non_counts[i] < min_controls:
            return cl, None
        try:
            # A per-line fit IS the global fit on a cohort of one line. Suppress the
            # boundary module's per-crossing prints (pure noise at 1000+ lines).
            with contextlib.redirect_stdout(io.StringIO()):
                fit = fit_posterior_transform(
                    effect_df, ess_cols, non_cols, cohort=[cl],
                    posterior_model=posterior_model, posterior_prior=posterior_prior,
                )
            return cl, fit
        except Exception:
            return cl, None

    if n_jobs != 1:
        try:
            from joblib import Parallel, delayed
            pairs = Parallel(n_jobs=n_jobs, verbose=(5 if verbose else 0))(
                delayed(_fit_one)(i, cl) for i, cl in enumerate(lines)
            )
        except Exception:
            pairs = [_fit_one(i, cl) for i, cl in enumerate(lines)]
    else:
        pairs = []
        for k, cl in enumerate(lines):
            pairs.append(_fit_one(k, cl))
            if verbose and (k + 1) % 100 == 0:
                print(f"  fit {k + 1}/{len(lines)} lines")
    fits = dict(pairs)

    global_fit = None
    if thin_line == "global":
        with contextlib.redirect_stdout(io.StringIO()):
            global_fit = fit_posterior_transform(
                effect_df, ess_cols, non_cols, cohort=None,
                posterior_model=posterior_model, posterior_prior=posterior_prior,
            )

    return PerLinePosteriorTransform(
        fits=fits, global_fit=global_fit, min_controls=min_controls,
        thin_line=thin_line, posterior_model=str(posterior_model),
        posterior_prior=str(posterior_prior),
    )
