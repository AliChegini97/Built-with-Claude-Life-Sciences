"""
Decision Boundaries for CRISPR Essentiality (``b0`` / ``b1`` / ``b2``)
=====================================================================

This module computes the three decision boundaries that separate "non-essential"
from "essential" behaviour on the DepMap CRISPR gene-effect axis (more negative =
more essential), calibrated from gold-standard **control gene sets**:

- ``b0`` — the **crossover**: the posterior decision boundary ``P(essential | x) = 0.5``.
- ``b1`` — the **upper** transition boundary (toward non-essential, ``b1 > b0``).
- ``b2`` — the **lower** transition boundary (toward essential, ``b2 < b0``).

They are always ordered ``b2 < b0 < b1``. The open interval ``(b2, b1)`` is the
**transition band** — the ambiguous zone a *variably essential* gene must straddle
across cell lines; its width ``b1 - b2`` sets how strict the "must cross the boundary"
criterion is. The boundaries are consumed downstream by the variability-scoring engine
(``legacy_variability.py``) and the PCA family, which take injected ``(b0, b1, b2)``.

Full math reference: ``docs/boundary_methods.md``. Module-schema companion:
``docs/variability_module_schema.md``.


Workflow
--------

1. **Resolve / pool the controls.** Turn the curated Achilles control tables into
   gene-symbol lists (``resolve_control_symbols``), then pool their effect scores over
   a cohort (``compute_boundaries_from_sets``) to form the two control arrays
   ``df_noness`` (non-essential) and ``df_ess`` (essential). Direct callers can skip
   this and hand the two arrays straight to ``calculate_boundaries``.

2. **Pick one density family** (``posterior_model``) — the single modelling choice for
   the ``"posterior"`` method. It fits the two class likelihoods ``f_E`` / ``f_N`` to
   the controls and drives the prior, ``b0``, and the band **together**, so the three
   boundaries are one coherent posterior.

3. **Estimate the prior** ``pi_E = P(essential)`` (``posterior_prior``): equal, a
   control-count proportion, a data-driven ``"mixture"`` weight fit under the family,
   or an explicit float. The prior is resolved once and reused for ``b0`` and the band.

4. **Compute ``b0``** = the family's ``P(essential | x) = 0.5`` contour
   (``posterior_decision_boundary``): the equal-density crossing (where ``f_E = f_N``)
   at ``pi_E = 0.5``, shifted by the prior otherwise — a lower essential prior pushes
   ``b0`` toward the essential side.

5. **Place the band** ``b1`` / ``b2`` with the chosen ``method``:
   - ``"midpoint"`` — geometric halving between ``b0`` and each control median.
   - ``"posterior"`` — the ``P = posterior_tail`` (``b1``) and ``P = 1 - posterior_tail``
     (``b2``) contours of the same posterior, solved with the chosen family.


Options
-------

- ``method``          — ``"midpoint"`` (default) or ``"posterior"``.
- ``posterior_model`` — density family for the ``"posterior"`` method: ``"gaussian"``
  (default), ``"kde"``, ``"skewnorm"``, ``"t"``. Fits ``f_E`` / ``f_N`` to the controls
  and feeds ``b0``, the band, and the ``"mixture"`` prior. (``posterior_likelihood`` is
  a back-compat alias accepting ``"gaussian"`` / ``"kde"``.)
- ``posterior_prior`` — source of ``pi_E``: ``"equal"`` (default), ``"controls"``
  (``n_E / (n_E + n_N)``), ``"mixture"`` (weight fit under ``posterior_model``), the
  pinned ``"mixture_gaussian"`` / ``"mixture_kde"`` / ``"mixture_skewnorm"`` /
  ``"mixture_t"``, or a float in ``(0, 1)``.
- ``posterior_tail``  — band tail level ``p`` in ``(0, 0.5)`` (default ``0.1``); smaller
  → wider, stricter band.
- ``population``      — flattened gene-effect scores a ``"mixture*"`` prior needs to
  estimate the class balance (built automatically by ``compute_boundaries_from_sets``).

The KDE / crossing / posterior grids share one resolution knob,
``VARIABILITY.GRID_POINTS`` in ``local_config.yaml`` (default ``1024``).


Use-case advice
---------------

- **Reproduce the validated baseline, or small / noisy controls** → ``method="midpoint"``.
  Purely geometric and variance-agnostic; byte-identical to the legacy behaviour.
- **Well-sampled controls, want a variance-calibrated band** → ``method="posterior"``
  (Gaussian family, equal prior — the defaults). The band tightens when controls are
  clean and well-separated; ``posterior_tail`` tunes the strictness.
- **Controls look skewed / heavy-tailed** → ``posterior_model="kde"`` (non-parametric),
  or ``"skewnorm"`` / ``"t"`` for a parametric asymmetry / heavy-tail fit.
- **Encode a known essential base rate** → ``posterior_prior=<float>`` (externally
  justified), giving a controlled prior-driven shift.
- **Data-driven prior from a genuinely two-class population** →
  ``posterior_model="kde", posterior_prior="mixture"`` — the recommended coherent,
  non-parametric configuration; validate first that the population is truly bimodal.

Every setting degrades gracefully to the midpoint band (never a malformed or unordered
boundary). The default paths are deterministic; a ``"mixture*"`` prior's only randomness
is a seeded population subsample, so pool the cohort in a stable (``sorted``) order for
reproducibility.


Entry points
------------

- ``calculate_boundaries(df_noness, df_ess, method=..., **method_params)`` →
  ``(b0, b1, b2)`` from two control-score arrays.
- ``compute_boundaries_from_sets(effect_df, cohort, ess_genes, non_ess_genes, ...)`` →
  pools the controls over a cohort (and builds the mixture ``population`` when needed),
  then calls ``calculate_boundaries``.
- ``resolve_control_symbols(control_df, gene_df)`` → de-duplicated control gene SYMBOLs
  from a DepMap control table.
- ``BOUNDARY_METHODS`` / ``get_boundary_method(method)`` — the band-method registry.
"""

from functools import lru_cache
from pathlib import Path
from typing import Callable, Tuple

import numpy as np
import pandas as pd
from scipy.interpolate import interp1d
from scipy.stats import gaussian_kde


@lru_cache(maxsize=1)
def _grid_points() -> int:
    """Number of grid points for KDE density evaluation and crossing/boundary searches.

    Read once (cached) from ``local_config.yaml`` (``VARIABILITY.GRID_POINTS``);
    defaults to 1024 if the file or key is absent. A single knob for every grid so
    the density/crossing resolution stays consistent across the boundary machinery.
    """
    default = 1024
    try:
        import yaml
        config_path = Path(__file__).parent.parent / "local_config.yaml"
        if config_path.exists():
            with open(config_path, "r") as f:
                config = yaml.safe_load(f) or {}
            val = config.get("VARIABILITY", {}).get("GRID_POINTS")
            if val:
                return int(val)
    except Exception:
        pass
    return default


def approxfun_density(x: np.ndarray) -> interp1d:
    """
    Compute KDE density of x and return a linear interpolation function.
    
    This function computes the density of x using gaussian_kde and 
    returns a linear interpolation function.

    Args:
        x (np.ndarray): 1-dimensional array of data points.

    Returns:
        interp1d: A linear interpolation function representing the PDF of x.
    """
    kde = gaussian_kde(x, bw_method='silverman')
    bw = np.sqrt(kde.covariance[0, 0])
    
    grid_min = np.min(x) - 3 * bw
    grid_max = np.max(x) + 3 * bw
    grid = np.linspace(grid_min, grid_max, _grid_points())
    
    y = kde.evaluate(grid)
    
    return interp1d(grid, y, kind='linear', bounds_error=False, fill_value=np.nan)


def _gaussian_density_crossing(
    df_noness: np.ndarray,
    df_ess: np.ndarray,
    lo: float,
    hi: float,
) -> float:
    """
    Analytic equal-density crossing of two Gaussians fit to the control sets.

    Used as a robust fallback when the empirical KDEs do not cross inside the
    search interval. Returns the in-range root closest to the midpoint of the
    two means, or ``None`` if neither root falls within ``[lo, hi]``.

    Args:
        df_noness (np.ndarray): Data array for the non-essential distribution.
        df_ess (np.ndarray): Data array for the essential distribution.
        lo (float): Lower bound of the admissible interval.
        hi (float): Upper bound of the admissible interval.

    Returns:
        float: The crossover x-coordinate, or None if no in-range root exists.
    """
    m1, s1 = float(np.mean(df_noness)), float(np.std(df_noness, ddof=1))
    m2, s2 = float(np.mean(df_ess)), float(np.std(df_ess, ddof=1))

    if s1 <= 0 or s2 <= 0:
        return None

    # Coefficients of a*x^2 + b*x + c = 0 obtained from equating the two
    # Gaussian log-densities.
    a = 1.0 / (2 * s2 ** 2) - 1.0 / (2 * s1 ** 2)
    b = m1 / s1 ** 2 - m2 / s2 ** 2
    c = (m2 ** 2) / (2 * s2 ** 2) - (m1 ** 2) / (2 * s1 ** 2) - np.log(s1) + np.log(s2)

    if abs(a) < 1e-12:
        if abs(b) < 1e-12:
            return None
        roots = [-c / b]
    else:
        disc = b ** 2 - 4 * a * c
        if disc < 0:
            return None
        sqrt_disc = np.sqrt(disc)
        roots = [(-b + sqrt_disc) / (2 * a), (-b - sqrt_disc) / (2 * a)]

    in_range = [r for r in roots if lo <= r <= hi]
    if not in_range:
        return None

    target = (m1 + m2) / 2.0
    return float(min(in_range, key=lambda r: abs(r - target)))


def kde_density_crossing(
    df_noness: np.ndarray, 
    df_ess: np.ndarray, 
    interval: Tuple[float, float] = (-1.0, 0.0)
) -> float:
    """
    Find the crossover point of two density functions within a given interval.

    Locates the x where the non-essential and essential PDFs genuinely cross
    (a sign change of ``f_noness - f_ess``) instead of merely minimizing their
    squared difference, which can settle in a shared low-density tail or get
    pinned to an interval edge. When several crossings exist, the one where both
    densities are largest (the true overlap region) is returned. If the KDEs do
    not cross inside the interval, an analytic Gaussian crossing is used, falling
    back to the interval midpoint.

    Args:
        df_noness (np.ndarray): Data array for the non-essential distribution.
        df_ess (np.ndarray): Data array for the essential distribution.
        interval (Tuple[float, float], optional): Bounds for the crossover search. Defaults to (-1.0, 0.0).

    Returns:
        float: The x-coordinate of the crossover point.
    """
    df_noness = np.asarray(df_noness, dtype=float)
    df_noness = df_noness[np.isfinite(df_noness)]
    df_ess = np.asarray(df_ess, dtype=float)
    df_ess = df_ess[np.isfinite(df_ess)]

    lo, hi = float(min(interval)), float(max(interval))
    if hi <= lo:
        print("The crossing point calculated by interval midpoint")
        return float((lo + hi) / 2.0)

    # Empirical KDE sign-change crossing (primary). Guarded: a zero-variance or
    # otherwise degenerate control set makes gaussian_kde raise (singular covariance);
    # fall through to the analytic Gaussian crossing / midpoint instead of propagating.
    try:
        func_noness = approxfun_density(df_noness)
        func_ess = approxfun_density(df_ess)

        grid = np.linspace(lo, hi, _grid_points())
        diff = func_noness(grid) - func_ess(grid)

        crossings = []
        for i in range(len(grid) - 1):
            d_lo, d_hi = diff[i], diff[i + 1]
            if np.isnan(d_lo) or np.isnan(d_hi):
                continue
            if d_lo == 0.0:
                xc = float(grid[i])
            elif d_lo * d_hi < 0:
                t = d_lo / (d_lo - d_hi)
                xc = float(grid[i] + t * (grid[i + 1] - grid[i]))
            else:
                continue
            density_here = min(float(func_noness(xc)), float(func_ess(xc)))
            crossings.append((xc, density_here))

        if crossings:
            print("The crossing point calculated by empirical KDE")
            return float(max(crossings, key=lambda c: c[1])[0])
    except Exception as e:
        print(f"KDE crossing unavailable ({e}); trying the analytic Gaussian crossing.")

    gaussian_b0 = _gaussian_density_crossing(df_noness, df_ess, lo, hi)
    if gaussian_b0 is not None:
        print("The crossing point calculated by analytic Gaussian")
        return gaussian_b0

    print("The crossing point calculated by interval midpoint")
    return float((lo + hi) / 2.0)


def _subsample(values, cap: int = 100_000, seed: int = 42) -> np.ndarray:
    """Finite values, deterministically subsampled when very large. Shared by the
    mixture-prior estimators for speed/reproducibility."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) > cap:
        rng = np.random.default_rng(seed)
        v = rng.choice(v, size=cap, replace=False)
    return v


def _class_densities(model: str, df_noness, df_ess) -> Tuple[Callable, Callable]:
    """Return ``(f_N, f_E)`` class-conditional density callables for one family.

    ``model`` selects the density fit to each control class independently
    (``df_noness`` -> ``f_N``, ``df_ess`` -> ``f_E``):

    - ``"gaussian"`` -- ``N(mean, std)`` (sample mean/std, ``ddof=1``).
    - ``"kde"``      -- Silverman-bandwidth Gaussian KDE (``approxfun_density``).
    - ``"skewnorm"`` -- skew-normal MLE per class (captures class asymmetry).
    - ``"t"``        -- Student-t (fixed ``df = 4``) MLE per class (heavy tails).

    Any fit failure (or a degenerate class) falls back to a Gaussian for that class,
    so the caller always gets usable callables. This single family is what drives the
    prior, ``b0``, and the band together, so a posterior built from ``(f_N, f_E, pi_E)``
    is internally coherent.
    """
    from scipy.stats import norm

    model = str(model).lower()

    def _gaussian(x1d):
        mu, sd = float(np.mean(x1d)), float(np.std(x1d, ddof=1))
        if not np.isfinite(sd) or sd <= 0.0:
            sd = 1e-6
        return lambda x: norm.pdf(x, mu, sd)

    def _fit(x1d):
        x1d = np.asarray(x1d, dtype=float)
        x1d = x1d[np.isfinite(x1d)]
        if len(x1d) < 2:
            return lambda x: np.zeros_like(np.asarray(x, dtype=float))
        if model == "kde":
            try:
                return approxfun_density(x1d)
            except Exception:
                return _gaussian(x1d)
        if model == "skewnorm":
            try:
                from scipy.stats import skewnorm
                a, loc, scale = skewnorm.fit(x1d)
                if not np.isfinite([a, loc, scale]).all() or scale <= 0:
                    raise ValueError("degenerate skew-normal fit")
                return lambda x: skewnorm.pdf(x, a, loc, scale)
            except Exception:
                return _gaussian(x1d)
        if model == "t":
            try:
                from scipy.stats import t as t_dist
                # Fix df = 4 (matches the legacy Student-t prior) and fit loc/scale.
                _, loc, scale = t_dist.fit(x1d, f0=4.0)
                if not np.isfinite([loc, scale]).all() or scale <= 0:
                    raise ValueError("degenerate Student-t fit")
                return lambda x: t_dist.pdf(x, 4.0, loc, scale)
            except Exception:
                return _gaussian(x1d)
        return _gaussian(x1d)          # "gaussian" and any unknown model

    return _fit(df_noness), _fit(df_ess)


def _fit_mixing_weight(f_noness, f_ess, population) -> float:
    """Essential mixing weight ``pi_E`` under fixed class densities ``f_E``/``f_N``.

    Fits the single weight ``pi`` that maximizes the population's 2-component mixture
    likelihood ``prod_i [pi f_E(x_i) + (1-pi) f_N(x_i)]``. With the component densities
    fixed, the log-likelihood is concave in ``pi``, so this fixed-component EM (E-step
    responsibilities, M-step ``pi <- mean(responsibility)``) converges to the global
    MLE. Deterministic. Family-agnostic generalization of the old KDE-mixture prior
    (byte-identical numbers for the KDE family).
    """
    if population is None:
        return 0.5
    x = _subsample(population)
    if len(x) < 2:
        return 0.5
    fe = np.nan_to_num(np.asarray(f_ess(x), dtype=float), nan=0.0)
    fn = np.nan_to_num(np.asarray(f_noness(x), dtype=float), nan=0.0)
    keep = (fe > 0) | (fn > 0)                 # points outside both supports carry no info
    fe, fn = fe[keep], fn[keep]
    if len(fe) < 2:
        return 0.5
    pi = 0.5
    for _ in range(1000):
        num = pi * fe
        den = num + (1.0 - pi) * fn
        den = np.where(den > 0, den, 1.0)
        new_pi = float(np.mean(num / den))
        if abs(new_pi - pi) < 1e-9:
            pi = new_pi
            break
        pi = new_pi
    return pi if 0.0 < pi < 1.0 else 0.5


def _prior_mixture(model: str, df_noness, df_ess, population) -> float:
    """Data-driven ``pi_E``: fit the essential mixing weight under the ``model``'s
    control-fitted class densities. Coherent by construction -- the same ``f_E``/``f_N``
    that define ``b0`` and the band. Falls back to ``0.5`` on any failure."""
    if population is None or len(np.asarray(df_ess)) < 2 or len(np.asarray(df_noness)) < 2:
        return 0.5
    try:
        f_n, f_e = _class_densities(model, df_noness, df_ess)
        return _fit_mixing_weight(f_n, f_e, population)
    except Exception as e:
        print(f"Warning: '{model}' mixture prior failed ({e}). Falling back to equal prior (0.5).")
        return 0.5


def _estimate_prior(
    posterior_prior,
    df_noness: np.ndarray,
    df_ess: np.ndarray,
    population: np.ndarray = None,
    posterior_model: str = "gaussian",
) -> float:
    """
    Resolve the prior probability of the essential class, ``pi_E``.

    Every mixture strategy uses the **same coherent estimator**: fit the class
    densities ``f_E``/``f_N`` of a chosen family to the labeled controls, then fit only
    the mixing weight that maximizes the population's 2-component mixture likelihood
    (fixed-component EM, concave -> global MLE; see ``_fit_mixing_weight``). The family
    is exactly the one used for ``b0`` and the band, so the prior is coherent with them.

    Supported strategies:

    - ``"equal"`` (default): ``pi_E = 0.5`` (the equal-prior assumption; yields a
      zero prior log-odds, leaving the posterior path byte-identical).
    - ``"mixture"``: weight fit under ``posterior_model``'s control densities (so the
      prior matches whatever model the band/``b0`` use).
    - ``"mixture_gaussian"`` / ``"mixture_kde"`` / ``"mixture_skewnorm"`` / ``"mixture_t"``:
      the same weight fit, but pinning the density family to Gaussian / KDE /
      skew-normal / Student-t regardless of ``posterior_model``.
    - ``"controls"``: the proportion of essential control measurements,
      ``len(df_ess) / (len(df_ess) + len(df_noness))``.
    - an explicit ``float`` in ``(0, 1)``: used directly as ``pi_E``.

    Any invalid or failed case (non-finite, outside ``(0, 1)``, mixture fit
    failure, or missing ``population`` for a ``"mixture*"`` prior) falls back to ``0.5``.

    Args:
        posterior_prior: One of "equal", "controls", "mixture", "mixture_gaussian",
            "mixture_kde", "mixture_skewnorm", "mixture_t", or a float in (0, 1).
        df_noness (np.ndarray): Effect scores of non-essential control genes.
        df_ess (np.ndarray): Effect scores of essential control genes.
        population (np.ndarray, optional): Flattened gene-effect scores whose class
            balance the mixture prior estimates. Defaults to None.
        posterior_model (str, optional): Density family used by a bare ``"mixture"``
            prior ("gaussian" default, "kde", "skewnorm", "t"). Ignored by the pinned
            ``"mixture_<family>"`` variants and by the non-mixture strategies.

    Returns:
        float: The prior probability ``pi_E`` of the essential class, in (0, 1).
    """
    if isinstance(posterior_prior, str):
        key = posterior_prior.lower()
        if key == "equal":
            return 0.5
        if key == "controls":
            n_e, n_n = len(df_ess), len(df_noness)
            if n_e + n_n == 0:
                return 0.5
            pi_e = n_e / (n_e + n_n)
            return pi_e if 0.0 < pi_e < 1.0 else 0.5
        # Mixture family: one estimator, the density family pinned by the variant name
        # (a bare "mixture" defers to posterior_model so the prior matches the band).
        mix_models = {
            "mixture": str(posterior_model).lower(),
            "mixture_gaussian": "gaussian",
            "mixture_kde": "kde",
            "mixture_skewnorm": "skewnorm",
            "mixture_t": "t",
        }
        if key in mix_models:
            return _prior_mixture(mix_models[key], df_noness, df_ess, population)
        return 0.5

    # Per the documented contract, any invalid/failed case (non-numeric, non-finite,
    # or outside the open interval (0, 1)) falls back to the equal prior (0.5),
    # mirroring the string-strategy branches above rather than raising.
    try:
        pi_e = float(posterior_prior)
    except (TypeError, ValueError):
        print(f"Warning: invalid posterior_prior {posterior_prior!r}; falling back to equal prior (0.5).")
        return 0.5
    if not np.isfinite(pi_e) or not (0.0 < pi_e < 1.0):
        print(f"Warning: posterior_prior {pi_e} outside (0, 1); falling back to equal prior (0.5).")
        return 0.5
    return pi_e


def _posterior_crossing_gaussian(
    mu_n: float,
    sigma_n: float,
    mu_e: float,
    sigma_e: float,
    q: float,
    prior_logodds: float = 0.0,
) -> list:
    """
    Real roots of the Gaussian posterior cutoff ``P(essential | x) = q``.

    The posterior on the essential class is ``sigmoid(LLR(x) + L)`` where
    ``LLR(x)`` is the log-likelihood ratio of the two fitted Gaussians
    ``N(mu_e, sigma_e)`` (essential) and ``N(mu_n, sigma_n)`` (non-essential),
    and ``L = prior_logodds = ln(pi_E / pi_N)`` is the prior log-odds. Requiring
    ``P(essential | x) = q`` is equivalent to ``LLR(x) = logit(q) - L``, a
    quadratic ``A x^2 + B x + C(q) = 0`` with

    - ``A = 1/(2 sigma_n^2) - 1/(2 sigma_e^2)``
    - ``B = mu_e/sigma_e^2 - mu_n/sigma_n^2``
    - ``C(q) = mu_n^2/(2 sigma_n^2) - mu_e^2/(2 sigma_e^2) + ln(sigma_n/sigma_e) - logit(q) + L``

    With equal priors (``L = 0``) and ``q = 0.5`` this reduces to the analytic
    equal-density crossing of the two Gaussians.

    Args:
        mu_n (float): Mean of the non-essential Gaussian.
        sigma_n (float): Standard deviation of the non-essential Gaussian.
        mu_e (float): Mean of the essential Gaussian.
        sigma_e (float): Standard deviation of the essential Gaussian.
        q (float): Target posterior probability of the essential class, in (0, 1).
        prior_logodds (float, optional): Prior log-odds ``ln(pi_E / pi_N)``. Defaults to 0.0.

    Returns:
        list: Real roots of the quadratic (length 0, 1, or 2).
    """
    logit_q = float(np.log(q / (1.0 - q)))

    a = 1.0 / (2 * sigma_n ** 2) - 1.0 / (2 * sigma_e ** 2)
    b = mu_e / sigma_e ** 2 - mu_n / sigma_n ** 2
    c = (
        mu_n ** 2 / (2 * sigma_n ** 2)
        - mu_e ** 2 / (2 * sigma_e ** 2)
        + np.log(sigma_n / sigma_e)
        - logit_q
        + prior_logodds
    )

    if abs(a) < 1e-12:
        if abs(b) < 1e-12:
            return []
        return [float(-c / b)]

    disc = b ** 2 - 4 * a * c
    if disc < 0:
        return []

    sqrt_disc = np.sqrt(disc)
    return [float((-b + sqrt_disc) / (2 * a)), float((-b - sqrt_disc) / (2 * a))]


def _posterior_crossing_density(
    f_noness: Callable,
    f_ess: Callable,
    pi_e: float,
    q: float,
    lo: float,
    hi: float,
) -> list:
    """
    Real roots of the posterior cutoff ``P(essential | x) = q`` for arbitrary class
    densities.

    Family-agnostic: ``f_E``/``f_N`` are any density callables (KDE, skew-normal,
    Student-t, or a Gaussian). With prior ``pi_E`` (``pi_N = 1 - pi_E``), the condition
    ``pi_E f_E(x) / (pi_E f_E(x) + pi_N f_N(x)) = q`` is equivalent to the sign-change
    roots of

        ``g_q(x) = pi_E f_E(x) (1 - q) - pi_N f_N(x) q``.

    Roots are found by scanning ``g_q`` on a ``GRID_POINTS``-point grid over ``[lo, hi]``
    and linearly interpolating each sign change, mirroring ``kde_density_crossing``.

    Args:
        f_noness (Callable): Non-essential class density ``f_N(x)`` (vectorized).
        f_ess (Callable): Essential class density ``f_E(x)`` (vectorized).
        pi_e (float): Prior probability of the essential class, in (0, 1).
        q (float): Target posterior probability of the essential class, in (0, 1).
        lo (float): Lower bound of the search interval.
        hi (float): Upper bound of the search interval.

    Returns:
        list: Real roots within ``[lo, hi]`` (possibly empty).
    """
    if hi <= lo:
        return []

    pi_n = 1.0 - pi_e
    grid = np.linspace(lo, hi, _grid_points())
    fe = np.asarray(f_ess(grid), dtype=float)
    fn = np.asarray(f_noness(grid), dtype=float)
    g = pi_e * fe * (1.0 - q) - pi_n * fn * q

    roots = []
    for i in range(len(grid) - 1):
        g_lo, g_hi = g[i], g[i + 1]
        if np.isnan(g_lo) or np.isnan(g_hi):
            continue
        if g_lo == 0.0:
            roots.append(float(grid[i]))
        elif g_lo * g_hi < 0:
            t = g_lo / (g_lo - g_hi)
            roots.append(float(grid[i] + t * (grid[i + 1] - grid[i])))

    return roots


def _admissible_window(df_noness, df_ess) -> Tuple[float, float]:
    """``(win_lo, win_hi)`` = the controls' combined finite range plus a one-standard-
    deviation margin, or ``(None, None)`` if fewer than 2 finite points. Shared by the
    ``b0`` prior shift and the band's root filter so both use the same search window.
    """
    data = np.concatenate([np.asarray(df_noness, dtype=float), np.asarray(df_ess, dtype=float)])
    data = data[np.isfinite(data)]
    if len(data) < 2:
        return None, None
    margin = float(np.std(data, ddof=1))
    return float(np.min(data)) - margin, float(np.max(data)) + margin


def _model_posterior_roots(model, df_noness, df_ess, pi_e, q, lo, hi) -> list:
    """Real roots of ``P(essential | x) = q`` under the chosen density family.

    One dispatch so ``b0`` (``q = 0.5``) and the band (``q = p`` and ``1 - p``) always
    use the *same* model:

    - ``"gaussian"`` -> the closed-form quadratic (``_posterior_crossing_gaussian``);
      the prior enters via ``prior_logodds = ln(pi_E / pi_N)``.
    - ``"kde"`` / ``"skewnorm"`` / ``"t"`` -> the generic grid solver over the
      fitted class densities (``_class_densities`` + ``_posterior_crossing_density``).
    """
    model = str(model).lower()
    if model == "gaussian":
        mu_n, sigma_n = float(np.mean(df_noness)), float(np.std(df_noness, ddof=1))
        mu_e, sigma_e = float(np.mean(df_ess)), float(np.std(df_ess, ddof=1))
        if sigma_n <= 0 or sigma_e <= 0:
            return []
        prior_logodds = float(np.log(pi_e / (1.0 - pi_e)))
        return _posterior_crossing_gaussian(mu_n, sigma_n, mu_e, sigma_e, q, prior_logodds)
    f_n, f_e = _class_densities(model, df_noness, df_ess)
    return _posterior_crossing_density(f_n, f_e, pi_e, q, lo, hi)


def _equal_density_crossing(model, df_noness, df_ess, lo, hi) -> float:
    """The equal-prior class-density crossing ``f_E = f_N`` under ``model`` over
    ``[lo, hi]`` — the ``b0`` anchor / short-circuit value.

    - ``"kde"``      -> ``kde_density_crossing`` (byte-identical legacy ``b0``).
    - ``"gaussian"`` -> the analytic Gaussian crossing (``_gaussian_density_crossing``).
    - ``"skewnorm"`` / ``"t"`` -> the densest-overlap sign-change crossing of the
      fitted class densities.

    Falls back to the interval midpoint when no crossing is found.
    """
    model = str(model).lower()
    if model == "kde":
        return kde_density_crossing(df_noness, df_ess, interval=(lo, hi))
    if model == "gaussian":
        b0 = _gaussian_density_crossing(df_noness, df_ess, lo, hi)
        return b0 if b0 is not None else float((lo + hi) / 2.0)
    try:
        f_n, f_e = _class_densities(model, df_noness, df_ess)
        grid = np.linspace(lo, hi, _grid_points())
        diff = np.asarray(f_n(grid), dtype=float) - np.asarray(f_e(grid), dtype=float)
        best = None
        for i in range(len(grid) - 1):
            d_lo, d_hi = diff[i], diff[i + 1]
            if np.isnan(d_lo) or np.isnan(d_hi):
                continue
            if d_lo == 0.0:
                xc = float(grid[i])
            elif d_lo * d_hi < 0:
                t = d_lo / (d_lo - d_hi)
                xc = float(grid[i] + t * (grid[i + 1] - grid[i]))
            else:
                continue
            dens = min(float(f_n(xc)), float(f_e(xc)))
            if best is None or dens > best[1]:
                best = (xc, dens)
        if best is not None:
            return best[0]
    except Exception:
        pass
    return float((lo + hi) / 2.0)


def _band_midpoint(
    df_noness: np.ndarray,
    df_ess: np.ndarray,
    b0: float,
    mu_non: float,
    mu_ess: float,
    **_: float,
) -> Tuple[float, float]:
    """
    Geometric transition band: midpoints between the crossover and each anchor.

    - ``b1`` (upper bound, toward non-essential) = midpoint(``mu_non``, ``b0``)
    - ``b2`` (lower bound, toward essential)     = midpoint(``mu_ess``, ``b0``)

    This is the legacy band formula. Extra keyword arguments (e.g.
    ``posterior_tail``) are accepted and ignored so callers can forward method
    parameters uniformly without breaking the default path.

    Args:
        df_noness (np.ndarray): Effect scores of non-essential control genes.
        df_ess (np.ndarray): Effect scores of essential control genes.
        b0 (float): Crossover point between the control distributions.
        mu_non (float): Robust center (median) of the non-essential controls.
        mu_ess (float): Robust center (median) of the essential controls.

    Returns:
        Tuple[float, float]: Upper boundary ``b1`` and lower boundary ``b2``.
    """
    b1 = (mu_non + b0) / 2.0
    b2 = (mu_ess + b0) / 2.0
    return b1, b2


def _band_posterior(
    df_noness: np.ndarray,
    df_ess: np.ndarray,
    b0: float,
    mu_non: float,
    mu_ess: float,
    posterior_tail: float = 0.1,
    posterior_prior="equal",
    posterior_likelihood: str = "gaussian",
    posterior_model: str = None,
    population: np.ndarray = None,
    pi_e: float = None,
    **_: float,
) -> Tuple[float, float]:
    """
    Posterior-cutoff transition band with a configurable prior and density model.

    Places the boundaries where the posterior probability of the essential class
    reaches a tail level ``p = posterior_tail``:

    - ``b1`` = root of ``P(essential | x) = p`` on the side ``x > b0`` (toward
      non-essential).
    - ``b2`` = root of ``P(essential | x) = 1 - p`` on the side ``x < b0``
      (toward essential).

    The posterior is ``P(essential | x) = pi_E f_E(x) / (pi_E f_E + pi_N f_N)``.
    The prior ``pi_E`` is resolved by ``posterior_prior`` (see ``_estimate_prior``)
    and the class likelihoods ``f_E``/``f_N`` by the density family ``posterior_model``
    (``posterior_likelihood`` is an accepted alias):

    - ``"gaussian"`` (default): ``N(mean, std)`` per control set; roots from the
      closed-form quadratic (``_posterior_crossing_gaussian``).
    - ``"kde"``: Silverman-bandwidth KDEs of the controls; grid roots.
    - ``"skewnorm"`` / ``"t"``: skew-normal / Student-t (``df = 4``) fit per control
      set; grid roots over the fitted densities.

    All four dispatch through ``_model_posterior_roots``, so the band uses exactly the
    model that ``b0`` (its ``q = 0.5`` contour) and a ``"mixture"`` prior use — one
    coherent posterior. When several admissible roots exist on a side, the one nearest
    ``b0`` is chosen.

    Robustness:

    - Degenerate sigma or ``posterior_tail`` outside ``(0, 0.5)`` falls back to
      the full midpoint band.
    - A side with no admissible real root falls back to its midpoint value.
    - A final guard enforces ``b2 < b1``; otherwise the full midpoint band is
      returned.

    With ``posterior_prior="equal"`` and the Gaussian model the result is identical to
    the original equal-prior Gaussian band.

    Args:
        df_noness (np.ndarray): Effect scores of non-essential control genes.
        df_ess (np.ndarray): Effect scores of essential control genes.
        b0 (float): Crossover point between the control distributions.
        mu_non (float): Robust center (median) of the non-essential controls.
        mu_ess (float): Robust center (median) of the essential controls.
        posterior_tail (float, optional): Tail posterior level ``p`` in (0, 0.5). Defaults to 0.1.
        posterior_prior (optional): Prior strategy for ``pi_E`` ("equal",
            "controls", "mixture", "mixture_gaussian", "mixture_kde",
            "mixture_skewnorm", "mixture_t", or a float in (0, 1)); see
            ``_estimate_prior``. Defaults to "equal".
        posterior_model (str, optional): Density family ("gaussian", "kde",
            "skewnorm", "t"). Defaults to ``posterior_likelihood`` if given, else
            "gaussian".
        posterior_likelihood (str, optional): Back-compat alias for ``posterior_model``
            ("gaussian" or "kde"). Defaults to "gaussian".
        population (np.ndarray, optional): Flattened gene-effect scores used for
            any ``"mixture*"`` prior. Defaults to None.
        pi_e (float, optional): Pre-resolved prior probability of the essential class.
            When provided it is used directly (skipping ``_estimate_prior``), so a
            ``mixture*`` prior is fit only once when the caller already resolved it.
            Defaults to None.

    Returns:
        Tuple[float, float]: Upper boundary ``b1`` and lower boundary ``b2``.
    """
    b1_mid, b2_mid = _band_midpoint(df_noness, df_ess, b0, mu_non, mu_ess)

    p = float(posterior_tail)
    sigma_n = float(np.std(df_noness, ddof=1))
    sigma_e = float(np.std(df_ess, ddof=1))

    if sigma_n <= 0 or sigma_e <= 0 or not (0.0 < p < 0.5):
        print("Returning midpoint boundaries due to degenerate variance or invalid posterior_tail.")
        return b1_mid, b2_mid

    # The density family drives the class likelihoods. posterior_model wins; the legacy
    # posterior_likelihood is honored as an alias; default gaussian.
    model = str(posterior_model).lower() if posterior_model is not None else str(posterior_likelihood).lower()

    if pi_e is None:
        pi_e = _estimate_prior(posterior_prior, df_noness, df_ess, population, posterior_model=model)

    # Admissible window: the controls' combined range plus a one-sigma margin (also the
    # grid search interval). Roots outside it are rejected — the analytic Gaussian
    # quadratic can emit a spurious, enormous second root when the two control sigmas
    # are near-equal, and that finite root would otherwise pass the ordering guard and
    # poison the overlap metric. Legitimate tail roots for real data sit well inside it.
    win_lo, win_hi = _admissible_window(df_noness, df_ess)
    if win_lo is None:
        print("Returning midpoint boundaries due to insufficient control data.")
        return b1_mid, b2_mid

    try:
        upper_all = _model_posterior_roots(model, df_noness, df_ess, pi_e, p, win_lo, win_hi)
        lower_all = _model_posterior_roots(model, df_noness, df_ess, pi_e, 1.0 - p, win_lo, win_hi)
    except Exception as e:
        print(f"Warning: posterior crossing failed ({e}). Returning midpoint boundaries.")
        return b1_mid, b2_mid

    upper_all = [r for r in upper_all if win_lo <= r <= win_hi]
    lower_all = [r for r in lower_all if win_lo <= r <= win_hi]

    # b1: P(essential) == p, toward non-essential (x > b0); nearest root to b0.
    upper_roots = [r for r in upper_all if r > b0]
    b1 = min(upper_roots, key=lambda r: r - b0) if upper_roots else b1_mid

    # b2: P(essential) == 1 - p, toward essential (x < b0); nearest root to b0.
    lower_roots = [r for r in lower_all if r < b0]
    b2 = min(lower_roots, key=lambda r: b0 - r) if lower_roots else b2_mid

    if not np.isfinite([b1, b2]).all() or b2 >= b1:
        print("Returning midpoint boundaries due to invalid or unordered posterior roots.")
        return b1_mid, b2_mid

    msg_b1 = "posterior" if upper_roots else "midpoint fallback"
    msg_b2 = "posterior" if lower_roots else "midpoint fallback"
    print(f"Returning boundaries (b1: {msg_b1}, b2: {msg_b2}, model: {model}).")
    return float(b1), float(b2)


BOUNDARY_METHODS: dict[str, Callable[..., Tuple[float, float]]] = {
    "midpoint": _band_midpoint,
    "posterior": _band_posterior,
}


def get_boundary_method(method: str) -> Callable[..., Tuple[float, float]]:
    """
    Resolve a named boundary (transition-band) method from the central registry.

    Args:
        method (str): Name of the boundary method to use.

    Returns:
        Callable[..., Tuple[float, float]]: The selected band function.
    """
    try:
        return BOUNDARY_METHODS[method]
    except KeyError as exc:
        valid_methods = ", ".join(sorted(BOUNDARY_METHODS))
        raise ValueError(
            f"Unknown boundary method '{method}'. Choose from: {valid_methods}."
        ) from exc


def posterior_decision_boundary(df_noness, df_ess, pi_e, interval, posterior_model="kde"):
    """The crossover ``b0`` as the posterior decision boundary ``P(essential | x) = 0.5``.

    ``P(essential | x) = 0.5`` is equivalent to ``pi_E f_E(x) = (1 - pi_E) f_N(x)``,
    i.e. ``LLR(x) = log f_E(x) - log f_N(x) = log((1 - pi_E) / pi_E) = -prior_logodds``.
    It is exactly the ``q = 0.5`` contour of the ``posterior_model`` posterior — the
    same solver the band uses (:func:`_model_posterior_roots`), so ``b0`` and the band
    are one coherent posterior.

    - With ``pi_E = 0.5`` the prior log-odds is 0, so this reduces to the equal-density
      crossing ``f_E = f_N`` under the model (:func:`_equal_density_crossing`). For the
      KDE model this is exactly ``kde_density_crossing``, keeping the default/equal
      path byte-identical to the legacy ``b0``.
    - With a non-equal prior, ``b0`` is that crossing shifted by the prior: the model's
      ``P = 0.5`` root nearest the equal-density crossing.

    Args:
        posterior_model (str, optional): Density family ("kde" default, "gaussian",
            "skewnorm", "t"). ``calculate_boundaries`` passes the posterior method's
            model here; the default "kde" matches the legacy crossing for direct calls.
    """
    lo, hi = float(min(interval)), float(max(interval))
    model = str(posterior_model).lower()
    b0_eq = _equal_density_crossing(model, df_noness, df_ess, lo, hi)
    if not (0.0 < float(pi_e) < 1.0) or abs(float(pi_e) - 0.5) < 1e-9:
        return b0_eq

    win_lo, win_hi = _admissible_window(df_noness, df_ess)
    if win_lo is None:
        return b0_eq

    try:
        roots = _model_posterior_roots(model, df_noness, df_ess, float(pi_e), 0.5, win_lo, win_hi)
    except Exception as e:
        print(f"Warning: posterior b0 crossing failed ({e}); using the equal-density crossing.")
        return b0_eq
    roots = [r for r in roots if win_lo <= r <= win_hi]
    if roots:
        return float(min(roots, key=lambda r: abs(r - b0_eq)))
    return b0_eq


def calculate_boundaries(
    df_noness: np.ndarray,
    df_ess: np.ndarray,
    method: str = "midpoint",
    **method_params,
) -> Tuple[float, float, float]:
    """
    Define the essentiality crossover (``b0``) and transition-band boundaries.

    The crossover ``b0`` is the **posterior decision boundary** ``P(essential | x) = 0.5``
    (see :func:`posterior_decision_boundary`), searched over the data-driven interval
    between the empirical robust centers (medians) of the control distributions. With the
    default/equal prior this equals the equal-density crossing (``LLR(x) = 0``); with a
    non-equal ``posterior_prior`` it shifts by the prior log-odds. The transition-band
    boundaries ``b1`` (upper, toward
    non-essential) and ``b2`` (lower, toward essential) are then produced by a
    selectable, named band method resolved through ``BOUNDARY_METHODS``:

    - ``"midpoint"`` (default): geometric midpoints between ``b0`` and each
      median anchor (``b1 = midpoint(median(noness), b0)``,
      ``b2 = midpoint(median(ess), b0)``). This is the legacy behavior and is
      preserved byte-for-byte.
    - ``"posterior"``: posterior-cutoff boundaries placed where the posterior
      probability of the essential class reaches ``posterior_tail`` (``b1``) and
      ``1 - posterior_tail`` (``b2``). A single **density family** — chosen by
      ``posterior_model`` ("gaussian" default, "kde", "skewnorm", "t"; the legacy
      ``posterior_likelihood`` is an accepted alias) — supplies the class likelihoods
      for ``b0``, ``b1``, ``b2``, and a data-driven prior, so the three boundaries are
      one coherent posterior. The prior is configurable via ``posterior_prior``
      ("equal" default, "controls", "mixture" (weight fit under ``posterior_model``),
      the pinned "mixture_gaussian"/"mixture_kde"/"mixture_skewnorm"/"mixture_t", or a
      float); any ``"mixture*"`` prior also reads ``population``. See ``_band_posterior``.

    The prior is resolved once and reused for both ``b0`` and the band. ``b0`` is the
    chosen model's ``P = 0.5`` contour, so it shifts with a non-equal ``posterior_prior``
    (and, for the posterior method, is the model's own equal-density crossing under the
    equal prior). The **midpoint** method always uses the KDE family for ``b0``; under
    its default equal prior this is the legacy KDE density crossing, byte-identical to
    the legacy behavior (a non-equal ``posterior_prior`` would shift it, via the same
    ``posterior_decision_boundary`` mechanism).

    Args:
        df_noness (np.ndarray): Effect scores of non-essential control genes.
        df_ess (np.ndarray): Effect scores of essential control genes.
        method (str, optional): Named band method ("midpoint" or "posterior"). Defaults to "midpoint".
        **method_params: Extra parameters forwarded to the band method (e.g.
            ``posterior_tail``, ``posterior_model``/``posterior_likelihood``,
            ``posterior_prior``, ``population`` for "posterior").

    Returns:
        Tuple[float, float, float]: The crossover ``b0`` and boundaries ``b1`` (upper) and ``b2`` (lower).
    """
    mu_non = float(np.median(df_noness))
    mu_ess = float(np.median(df_ess))

    lo, hi = sorted((mu_ess, mu_non))

    # Resolve the density family once (posterior_model, or the posterior_likelihood
    # alias; default gaussian). It drives the mixture prior, b0, and the band.
    posterior_model = method_params.get("posterior_model", None)
    if posterior_model is None:
        posterior_model = method_params.get("posterior_likelihood", "gaussian")
    model = str(posterior_model).lower()

    # Resolve the prior once, then reuse it for both b0 and the band (so a "mixture*"
    # prior is fit only once). For the midpoint method (no prior) and "equal" this is
    # 0.5, leaving b0 = the equal-density crossing and the default path byte-identical.
    posterior_prior = method_params.get("posterior_prior", "equal")
    population = method_params.get("population", None)
    pi_e = _estimate_prior(posterior_prior, df_noness, df_ess, population, posterior_model=model)

    # b0 = posterior decision boundary P(essential | x) = 0.5 (shifts with the prior).
    # The posterior method uses its own density model; the midpoint method keeps the
    # KDE crossing (byte-identical legacy behavior).
    b0_model = model if method == "posterior" else "kde"
    b0 = posterior_decision_boundary(df_noness, df_ess, pi_e, interval=(lo, hi),
                                     posterior_model=b0_model)

    band_fn = get_boundary_method(method)
    b1, b2 = band_fn(df_noness, df_ess, b0, mu_non, mu_ess, pi_e=pi_e, **method_params)
    return b0, b1, b2


def resolve_control_symbols(control_df: pd.DataFrame, gene_df: pd.DataFrame) -> list:
    """
    Resolve a control-gene table into a de-duplicated list of gene SYMBOLs.

    ``control_df`` has a ``'Gene'`` column of DepMap ``"SYMBOL (ENTREZ)"`` organism
    identifiers (as in the Achilles common-essential / non-essential control files).
    ``gene_df`` provides the ``'symbol'`` / ``'entrez_id'`` metadata used to rebuild
    that join key. Callers typically intersect the result with ``effect_df.columns``
    before use. Extracted from the former static algorithm so control gene sets can
    be resolved once by the caller and injected downstream.
    """
    def make_org_id(row):
        symbol = str(row['symbol'])
        entrez = row['entrez_id']
        if pd.isna(entrez):
            return symbol
        return f"{symbol} ({int(entrez)})"

    # Copy to avoid mutating the caller's frame
    gene_df_copy = gene_df.copy()
    gene_df_copy['org_id'] = gene_df_copy.apply(make_org_id, axis=1)
    gene_df_indexed = gene_df_copy.set_index('org_id')

    symbols = gene_df_indexed.reindex(control_df['Gene'])['symbol'].dropna().unique().tolist()
    return symbols


def compute_boundaries_from_sets(
    effect_df: pd.DataFrame,
    cohort_cell_lines: list,
    ess_genes: list,
    non_ess_genes: list,
    method: str = "midpoint",
    **method_params,
) -> Tuple[float, float, float]:
    """
    Pool essential / non-essential control effect scores over a cohort and derive
    the ``(b0, b1, b2)`` boundaries via :func:`calculate_boundaries`.

    Flattens ``effect_df.loc[cohort, ess_genes]`` (and ``non_ess_genes``), dropping
    NaNs, to form the control score arrays. When the posterior ``"mixture"`` prior is
    requested, also pools the full cohort effect matrix as the ``population`` for the
    2-component GMM fit. ``method`` and ``method_params`` are forwarded verbatim to
    :func:`calculate_boundaries`. This centralizes the pooling logic that the former
    static and dynamic algorithms duplicated, so the caller controls which gene sets
    and cohort define the boundaries.
    """
    # sorted() makes the cohort/control ordering deterministic run-to-run. This
    # is what fixes the mixture-prior column: any "mixture*" prior fits its weight on
    # the flattened population, whose seeded rng.choice() subsampling (in _subsample)
    # depends on that array's order (see _estimate_prior / _fit_mixing_weight).
    valid_cohort = sorted(set(cohort_cell_lines) & set(effect_df.index))
    ess_cols = sorted(set(ess_genes) & set(effect_df.columns))
    noness_cols = sorted(set(non_ess_genes) & set(effect_df.columns))

    df_ess = effect_df.loc[valid_cohort, ess_cols].values.flatten()
    df_ess = df_ess[~np.isnan(df_ess)]

    df_noness = effect_df.loc[valid_cohort, noness_cols].values.flatten()
    df_noness = df_noness[~np.isnan(df_noness)]

    population = None
    if str(method_params.get("posterior_prior", "")).lower().startswith("mixture"):
        # Every "mixture*" prior (Gaussian / KDE / skew-normal / Student-t) estimates
        # pi_E from the pooled cohort effect matrix.
        population = effect_df.loc[valid_cohort].values.flatten()
        population = population[~np.isnan(population)]

    return calculate_boundaries(
        df_noness,
        df_ess,
        method=method,
        population=population,
        **method_params,
    )
