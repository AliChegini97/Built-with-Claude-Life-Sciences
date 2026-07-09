"""
Lightweight sanity checks for the "posterior" boundary method.

These tests use small synthetic Gaussians (no real data, no GSEA) and validate
the core math and fallbacks of the posterior-cutoff transition band:

- The posterior crossing at q=0.5 (equal prior) coincides with the density crossing.
- The posterior band is ordered (b2 < b1) and brackets b0.
- The band is sensible (finite, ordered, inside the means; tighter tail widens it).
- Degenerate (sigma=0) or invalid posterior_tail falls back to the midpoint band.
- The default "midpoint" path is unaffected by forwarding posterior_tail.
- Prior strategies: equal+gaussian is byte-identical; float and fallbacks behave;
  the mixture prior recovers a sane pi_E; larger pi_E shifts the band.
- The KDE likelihood reduces to the density crossing at q=0.5 and stays ordered.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

# Mirror the README's `PYTHONPATH=.` convention so the app package imports work.
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from apps.DepMapVariablyEssential.modules.decision_boundaries import (  # noqa: E402
    calculate_boundaries,
    _band_midpoint,
    _band_posterior,
    _estimate_prior,
    _gaussian_density_crossing,
    _posterior_crossing_gaussian,
    _model_posterior_roots,
)


def _make_controls(seed=0, mu_n=0.0, sigma_n=0.25, mu_e=-1.0, sigma_e=0.25, n=2000):
    """Sample non-essential and essential control distributions."""
    rng = np.random.default_rng(seed)
    df_noness = rng.normal(mu_n, sigma_n, n)
    df_ess = rng.normal(mu_e, sigma_e, n)
    return df_noness, df_ess


def test_posterior_crossing_gaussian_at_half_equals_density_crossing():
    """At q=0.5 the posterior crossing matches the analytic Gaussian density crossing."""
    df_noness, df_ess = _make_controls(seed=1, sigma_n=0.25, sigma_e=0.35)
    mu_n, sigma_n = float(np.mean(df_noness)), float(np.std(df_noness, ddof=1))
    mu_e, sigma_e = float(np.mean(df_ess)), float(np.std(df_ess, ddof=1))

    lo, hi = sorted((mu_e, mu_n))
    density_b0 = _gaussian_density_crossing(df_noness, df_ess, lo, hi)
    assert density_b0 is not None

    roots = _posterior_crossing_gaussian(mu_n, sigma_n, mu_e, sigma_e, 0.5)
    in_range = [r for r in roots if lo <= r <= hi]
    assert in_range, f"No in-range posterior root at q=0.5; roots={roots}"

    nearest = min(in_range, key=lambda r: abs(r - density_b0))
    assert nearest == pytest.approx(density_b0, abs=1e-6)


def test_posterior_band_orders_b2_below_b1():
    """The posterior band must satisfy b2 < b1 and bracket the crossover b0."""
    df_noness, df_ess = _make_controls(seed=2, sigma_n=0.2, sigma_e=0.3)
    b0, b1, b2 = calculate_boundaries(
        df_noness, df_ess, method="posterior", posterior_tail=0.1
    )
    assert b2 < b1
    assert b2 < b0 < b1


def test_posterior_band_equal_variance_is_sensible():
    """On well-separated equal-variance Gaussians the band is finite, ordered,
    sits inside the means, and a tighter tail (smaller p) yields a wider band."""
    df_noness, df_ess = _make_controls(
        seed=3, mu_n=0.0, sigma_n=0.25, mu_e=-1.0, sigma_e=0.25
    )
    b0, b1, b2 = calculate_boundaries(
        df_noness, df_ess, method="posterior", posterior_tail=0.1
    )

    assert np.isfinite([b0, b1, b2]).all()
    assert b2 < b1
    # Boundaries lie strictly between the essential and non-essential means.
    assert -1.0 < b2 < b0 < b1 < 0.0
    # Symmetric equal-variance crossing sits near the midpoint of the means.
    assert b0 == pytest.approx(-0.5, abs=0.1)

    _, b1_wide, b2_wide = calculate_boundaries(
        df_noness, df_ess, method="posterior", posterior_tail=0.05
    )
    _, b1_narrow, b2_narrow = calculate_boundaries(
        df_noness, df_ess, method="posterior", posterior_tail=0.4
    )
    assert (b1_wide - b2_wide) > (b1 - b2) > (b1_narrow - b2_narrow)


def test_posterior_falls_back_to_midpoint_when_sigma_zero():
    """Degenerate (zero-variance) controls fall back to exactly the midpoint band."""
    df_noness = np.zeros(500)            # sigma_n = 0
    df_ess = np.full(500, -1.0)          # sigma_e = 0
    b0 = -0.5
    mu_non, mu_ess = float(np.median(df_noness)), float(np.median(df_ess))

    b1, b2 = _band_posterior(df_noness, df_ess, b0, mu_non, mu_ess, posterior_tail=0.1)
    b1_mid, b2_mid = _band_midpoint(df_noness, df_ess, b0, mu_non, mu_ess)

    assert b1 == pytest.approx(b1_mid)
    assert b2 == pytest.approx(b2_mid)


def test_posterior_invalid_tail_falls_back_to_midpoint():
    """posterior_tail outside (0, 0.5) falls back to exactly the midpoint band."""
    df_noness, df_ess = _make_controls(seed=5)
    b0 = -0.5
    mu_non, mu_ess = float(np.median(df_noness)), float(np.median(df_ess))
    b1_mid, b2_mid = _band_midpoint(df_noness, df_ess, b0, mu_non, mu_ess)

    for bad_p in (0.0, 0.5, 0.7, -0.1):
        b1, b2 = _band_posterior(
            df_noness, df_ess, b0, mu_non, mu_ess, posterior_tail=bad_p
        )
        assert (b1, b2) == pytest.approx((b1_mid, b2_mid))


def test_midpoint_default_unaffected_by_posterior_tail():
    """The default midpoint band ignores posterior_tail (byte-identical path)."""
    df_noness, df_ess = _make_controls(seed=4)
    baseline = calculate_boundaries(df_noness, df_ess)
    forwarded = calculate_boundaries(
        df_noness, df_ess, method="midpoint", posterior_tail=0.1
    )
    assert baseline == forwarded


def test_equal_gaussian_is_byte_identical_to_original_posterior():
    """Explicit equal prior + gaussian likelihood reproduces the default posterior."""
    df_noness, df_ess = _make_controls(seed=7, sigma_n=0.2, sigma_e=0.3)
    default = calculate_boundaries(df_noness, df_ess, method="posterior")
    explicit = calculate_boundaries(
        df_noness, df_ess, method="posterior",
        posterior_prior="equal", posterior_likelihood="gaussian",
    )
    assert default == explicit


def test_prior_logodds_default_is_byte_identical():
    """_posterior_crossing_gaussian with default prior_logodds=0 matches an explicit 0.0."""
    args = (0.0, 0.25, -1.0, 0.25, 0.1)
    assert _posterior_crossing_gaussian(*args) == _posterior_crossing_gaussian(*args, prior_logodds=0.0)


def test_estimate_prior_strategies_and_fallbacks():
    """Prior strategies resolve correctly; invalid inputs fall back to 0.5."""
    df_noness, df_ess = _make_controls(seed=8, n=1500)
    # df_ess has 1500 obs, df_noness 1500 -> controls prior = 0.5 here; use uneven sizes.
    df_ess_big = np.concatenate([df_ess, df_ess])  # 3000 essential vs 1500 non-essential

    assert _estimate_prior("equal", df_noness, df_ess_big) == 0.5
    assert _estimate_prior("controls", df_noness, df_ess_big) == pytest.approx(
        len(df_ess_big) / (len(df_ess_big) + len(df_noness))
    )
    assert _estimate_prior(0.3, df_noness, df_ess_big) == pytest.approx(0.3)

    # Invalid / fallback cases -> 0.5
    assert _estimate_prior(0.0, df_noness, df_ess_big) == 0.5
    assert _estimate_prior(1.0, df_noness, df_ess_big) == 0.5
    assert _estimate_prior(1.5, df_noness, df_ess_big) == 0.5
    assert _estimate_prior("mixture", df_noness, df_ess_big, population=None) == 0.5
    assert _estimate_prior("nonsense", df_noness, df_ess_big) == 0.5


def test_mixture_prior_recovers_sane_pi_e():
    """The mixture prior estimates a plausible pi_E on a synthetic 2-cluster population."""
    rng = np.random.default_rng(11)
    # 30% essential (near -1), 70% non-essential (near 0).
    ess = rng.normal(-1.0, 0.2, 3000)
    non = rng.normal(0.0, 0.2, 7000)
    population = np.concatenate([ess, non])

    df_noness, df_ess = _make_controls(seed=11)
    pi_e = _estimate_prior("mixture", df_noness, df_ess, population=population)
    assert 0.0 < pi_e < 1.0
    # Should land near the true essential fraction (0.3), tolerant of fit noise.
    assert pi_e == pytest.approx(0.3, abs=0.1)


def test_larger_prior_shifts_band_toward_non_essential():
    """Increasing pi_E shifts both b1 and b2 toward the non-essential side (larger x)."""
    df_noness, df_ess = _make_controls(seed=12, sigma_n=0.25, sigma_e=0.25)

    _, b1_lo, b2_lo = calculate_boundaries(
        df_noness, df_ess, method="posterior", posterior_prior=0.2
    )
    _, b1_hi, b2_hi = calculate_boundaries(
        df_noness, df_ess, method="posterior", posterior_prior=0.8
    )
    assert b1_hi > b1_lo
    assert b2_hi > b2_lo


def test_kde_crossing_at_half_equals_density_crossing():
    """KDE posterior at equal prior + q=0.5 approximates the KDE density crossing b0."""
    df_noness, df_ess = _make_controls(seed=13, sigma_n=0.25, sigma_e=0.3)
    lo = float(min(df_noness.min(), df_ess.min())) - 0.5
    hi = float(max(df_noness.max(), df_ess.max())) + 0.5

    roots = _model_posterior_roots("kde", df_noness, df_ess, pi_e=0.5, q=0.5, lo=lo, hi=hi)
    assert roots, "KDE crossing returned no roots at q=0.5"

    # b0 over the median-anchored interval (same call calculate_boundaries makes).
    b0, _, _ = calculate_boundaries(df_noness, df_ess)
    nearest = min(roots, key=lambda r: abs(r - b0))
    assert nearest == pytest.approx(b0, abs=0.05)


def test_kde_band_is_ordered():
    """The KDE posterior band is finite and ordered (b2 < b1), bracketing b0."""
    df_noness, df_ess = _make_controls(seed=14, sigma_n=0.2, sigma_e=0.3)
    b0, b1, b2 = calculate_boundaries(
        df_noness, df_ess, method="posterior", posterior_likelihood="kde"
    )
    assert np.isfinite([b0, b1, b2]).all()
    assert b2 < b1
    assert b2 < b0 < b1


if __name__ == "__main__":
    # Allow direct execution (python <file>) in addition to pytest.
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for fn in fns:
        fn()
        print(f"PASSED: {fn.__name__}")
    print(f"\nAll {len(fns)} posterior-boundary sanity checks passed.")
