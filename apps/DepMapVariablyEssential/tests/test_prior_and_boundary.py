"""Unit tests for the boundary/prior work (data-free / synthetic):
GRID_POINTS config, the four mixture-prior estimators, and b0 as the posterior
decision boundary (byte-identical for the equal prior, shifted for non-equal priors).
"""
import numpy as np
import pytest
from scipy.stats import skewnorm

from apps.DepMapVariablyEssential.modules import decision_boundaries as db


def _controls(seed=0):
    rng = np.random.default_rng(seed)
    df_ess = rng.normal(-1.0, 0.25, 3000)
    df_non = rng.normal(-0.05, 0.25, 3000)
    return df_non, df_ess


def _nongaussian_population(pi_true=0.35, n=40000):
    # left-skewed essential near -0.8, right-skewed non-essential near -0.15
    n_e = int(pi_true * n)
    ess = skewnorm.rvs(a=-4, loc=-0.8, scale=0.35, size=n_e, random_state=1)
    non = skewnorm.rvs(a=+4, loc=-0.15, scale=0.25, size=n - n_e, random_state=2)
    df_ess = skewnorm.rvs(a=-4, loc=-0.8, scale=0.35, size=1500, random_state=3)
    df_non = skewnorm.rvs(a=+4, loc=-0.15, scale=0.25, size=1500, random_state=4)
    return df_non, df_ess, np.concatenate([ess, non])


def _overlapping_population(pi_true=0.3, n=40000):
    """Two Gaussian clusters that overlap (like real controls), so every density
    family -- including the bounded-support KDE -- has a genuine crossing region."""
    rng = np.random.default_rng(7)
    n_e = int(pi_true * n)
    ess = rng.normal(-1.0, 0.3, n_e)
    non = rng.normal(-0.1, 0.3, n - n_e)
    df_ess = rng.normal(-1.0, 0.3, 2000)
    df_non = rng.normal(-0.1, 0.3, 2000)
    return df_non, df_ess, np.concatenate([ess, non])


# ---------------------------------------------------------------- Task 1: grid config
def test_grid_points_from_config():
    assert db._grid_points() == 1024        # VARIABILITY.GRID_POINTS in local_config.yaml


# ---------------------------------------------------------------- Task 3: prior estimators
@pytest.mark.parametrize("strategy", ["mixture", "mixture_kde", "mixture_skewnorm", "mixture_t"])
def test_estimators_recover_known_pi(strategy):
    df_non, df_ess, pop = _nongaussian_population(pi_true=0.35)
    pi = db._estimate_prior(strategy, df_non, df_ess, population=pop)
    assert 0.0 < pi < 1.0
    assert abs(pi - 0.35) < 0.05, f"{strategy} recovered pi_E={pi:.3f}, expected ~0.35"


@pytest.mark.parametrize("strategy", ["mixture", "mixture_kde", "mixture_skewnorm", "mixture_t"])
def test_estimators_deterministic(strategy):
    df_non, df_ess, pop = _nongaussian_population()
    a = db._estimate_prior(strategy, df_non, df_ess, population=pop)
    b = db._estimate_prior(strategy, df_non, df_ess, population=pop)
    assert a == b


@pytest.mark.parametrize("strategy", ["mixture", "mixture_kde", "mixture_skewnorm", "mixture_t"])
def test_estimators_fall_back_without_population(strategy):
    df_non, df_ess = _controls()
    assert db._estimate_prior(strategy, df_non, df_ess, population=None) == 0.5


def test_kde_mixture_uses_control_shapes():
    # sanity: with the controls themselves as the population, pi_E is recoverable
    df_non, df_ess, pop = _nongaussian_population(pi_true=0.6)
    pi = db._estimate_prior("mixture_kde", df_non, df_ess, population=pop)
    assert abs(pi - 0.6) < 0.05


# ---------------------------------------------------------------- Task 2: b0 posterior decision boundary
def test_b0_is_the_models_own_crossing_under_equal_prior():
    """b0 is the chosen model's P=0.5 contour. Midpoint and the KDE model keep the
    legacy KDE crossing byte-identically; the (default) Gaussian model uses its own
    analytic crossing."""
    df_non, df_ess = _controls()
    interval = tuple(sorted((np.median(df_ess), np.median(df_non))))
    lo, hi = interval
    b0_kde = db.kde_density_crossing(df_non, df_ess, interval=interval)

    # midpoint keeps the KDE crossing (byte-identical legacy b0)
    assert db.calculate_boundaries(df_non, df_ess, method="midpoint")[0] == b0_kde

    # posterior + KDE model: still the exact KDE crossing
    b0_eq_kde = db.calculate_boundaries(
        df_non, df_ess, method="posterior", posterior_prior="equal", posterior_model="kde"
    )[0]
    assert b0_eq_kde == b0_kde
    # posterior_decision_boundary defaults to the KDE model for direct callers
    assert db.posterior_decision_boundary(df_non, df_ess, 0.5, interval) == b0_kde
    assert db.posterior_decision_boundary(df_non, df_ess, 0.5, interval, posterior_model="kde") == b0_kde

    # posterior + Gaussian model (the default): b0 is the analytic Gaussian crossing,
    # not the KDE one (close but model-specific -> coherent with the Gaussian band)
    b0_eq_gauss = db.calculate_boundaries(
        df_non, df_ess, method="posterior", posterior_prior="equal"
    )[0]
    gauss_ref = db._gaussian_density_crossing(df_non, df_ess, lo, hi)
    assert gauss_ref is not None
    assert b0_eq_gauss == gauss_ref
    assert b0_eq_gauss != b0_kde


@pytest.mark.parametrize("model", ["gaussian", "kde", "skewnorm", "t"])
def test_posterior_band_ordered_for_every_model(model):
    """Every density family yields a finite, ordered band bracketing b0 (equal prior)."""
    df_non, df_ess = _controls()
    b0, b1, b2 = db.calculate_boundaries(
        df_non, df_ess, method="posterior", posterior_model=model
    )
    assert np.isfinite([b0, b1, b2]).all()
    assert b2 < b0 < b1


@pytest.mark.parametrize("model", ["gaussian", "kde", "skewnorm", "t"])
def test_coherent_mixture_shifts_b0_toward_essential(model):
    """A coherent (posterior_model=M, prior='mixture') low prior shifts b0 toward the
    essential side vs the equal prior, and keeps an ordered band -- for every family.
    Uses overlapping controls so the bounded-support KDE has a real crossing region."""
    df_non, df_ess, pop = _overlapping_population(pi_true=0.3)
    b0_eq = db.calculate_boundaries(
        df_non, df_ess, method="posterior", posterior_model=model
    )[0]
    b0_mix, b1, b2 = db.calculate_boundaries(
        df_non, df_ess, method="posterior", posterior_model=model,
        posterior_prior="mixture", population=pop,
    )
    assert b2 < b0_mix < b1
    assert b0_mix < b0_eq            # pi_E ~ 0.3 < 0.5 -> boundary moves toward essential


def test_posterior_likelihood_is_alias_of_posterior_model():
    """The legacy posterior_likelihood knob maps onto posterior_model."""
    df_non, df_ess = _controls()
    for lk in ("gaussian", "kde"):
        via_lik = db.calculate_boundaries(
            df_non, df_ess, method="posterior", posterior_likelihood=lk
        )
        via_mod = db.calculate_boundaries(
            df_non, df_ess, method="posterior", posterior_model=lk
        )
        assert via_lik == via_mod


def test_b0_shifts_with_nonequal_prior_correct_direction():
    df_non, df_ess = _controls()
    interval = tuple(sorted((np.median(df_ess), np.median(df_non))))
    b0_eq = db.posterior_decision_boundary(df_non, df_ess, 0.5, interval)
    # pi_E < 0.5 (fewer essential) -> decision boundary moves toward essential (lower x)
    b0_lo = db.posterior_decision_boundary(df_non, df_ess, 0.2, interval)
    # pi_E > 0.5 (more essential) -> boundary moves toward non-essential (higher x)
    b0_hi = db.posterior_decision_boundary(df_non, df_ess, 0.8, interval)
    assert b0_lo < b0_eq < b0_hi


def test_posterior_band_rejects_absurd_roots():
    # near-equal control sigmas + tiny sets used to yield a spurious ~1e15 Gaussian
    # band root that survived all guards; the admissible-window filter must reject it.
    b0, b1, b2 = db.calculate_boundaries([0.0, 0.01], [-1.0, -0.99], method="posterior")
    for v in (b0, b1, b2):
        assert np.isfinite(v) and abs(v) < 10.0
    assert b2 < b0 < b1


def test_degenerate_controls_do_not_crash():
    # zero-variance control sets make gaussian_kde raise; must fall back, not crash.
    b0, b1, b2 = db.calculate_boundaries([0, 0, 0], [-1, -1, -1], method="midpoint")
    assert np.isfinite([b0, b1, b2]).all()
    assert b2 < b0 < b1


def test_band_posterior_uses_preresolved_pi_e():
    # passing pi_e explicitly must match resolving it from an equivalent float prior
    df_non, df_ess = _controls()
    b0 = db.posterior_decision_boundary(df_non, df_ess, 0.5,
                                        tuple(sorted((np.median(df_ess), np.median(df_non)))))
    mu_non, mu_ess = float(np.median(df_non)), float(np.median(df_ess))
    from_pi = db._band_posterior(df_non, df_ess, b0, mu_non, mu_ess, posterior_tail=0.1, pi_e=0.4)
    from_prior = db._band_posterior(df_non, df_ess, b0, mu_non, mu_ess, posterior_tail=0.1,
                                    posterior_prior=0.4)
    assert from_pi == from_prior
