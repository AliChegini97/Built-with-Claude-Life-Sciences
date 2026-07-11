"""
Sanity checks for the mixture-KDE posterior transform (``modules/mixture_kde_posterior.py``).

Synthetic Gaussians only (no real data, no GSEA): a non-essential class near 0 and an
essential class near -1, on a gene-effect scale where more negative = more essential.
The tests assert the transform's core contract — controls separate, the posterior is
oriented and saturating, NaN is preserved, and the whole-matrix apply is shape-faithful.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

# Mirror the README's `PYTHONPATH=.` convention so the app package imports work.
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from apps.DepMapVariablyEssential.modules.mixture_kde_posterior import (  # noqa: E402
    fit_posterior_transform,
    fit_posterior_transform_per_line,
    resolve_control_genes,
    transform_effect_matrix,
    PosteriorTransform,
    PerLinePosteriorTransform,
)


def _make_effect(seed=0, n_lines=80, n_ess=100, n_non=100, n_other=200):
    """Synthetic gene-effect matrix with labelled essential / non-essential controls."""
    rng = np.random.default_rng(seed)
    ess_cols = [f"E{i} (1{i:04d})" for i in range(n_ess)]
    non_cols = [f"N{i} (2{i:04d})" for i in range(n_non)]
    other_cols = [f"G{i} (3{i:04d})" for i in range(n_other)]
    cols = ess_cols + non_cols + other_cols
    idx = [f"ACH-{i:06d}" for i in range(n_lines)]
    df = pd.DataFrame(rng.normal(0.0, 0.2, size=(n_lines, len(cols))), index=idx, columns=cols)
    df[ess_cols] = rng.normal(-1.0, 0.25, size=(n_lines, n_ess))
    df[non_cols] = rng.normal(0.0, 0.2, size=(n_lines, n_non))
    # A genuinely variably-essential gene (half the lines lethal, half not).
    half = n_lines // 2
    df[other_cols[0]] = np.concatenate([rng.normal(-1.1, 0.2, half),
                                        rng.normal(0.0, 0.2, n_lines - half)])
    return df, ess_cols, non_cols, other_cols


def test_fit_returns_sane_prior_and_boundary():
    df, ess_cols, non_cols, _ = _make_effect()
    fit = fit_posterior_transform(df, ess_cols, non_cols)
    assert isinstance(fit, PosteriorTransform)
    assert 0.0 < fit.pi_e < 1.0
    # b0 (the P=0.5 crossover) sits between the two control medians.
    assert fit.meta["median_ess"] < fit.b0 < fit.meta["median_non"]
    assert fit.n_ess > 0 and fit.n_non > 0


def test_posterior_is_oriented_and_saturating():
    df, ess_cols, non_cols, _ = _make_effect()
    fit = fit_posterior_transform(df, ess_cols, non_cols)
    xs = np.array([-2.0, -1.0, -0.5, 0.0, 0.5])
    p = fit.posterior(xs)
    # Strongly negative -> essential (~1); non-negative -> non-essential (~0).
    assert p[0] > 0.95 and p[1] > 0.9
    assert p[3] < 0.05 and p[4] < 0.05
    # Monotone non-increasing across this coarse grid (more essential = higher P).
    assert np.all(np.diff(p) <= 1e-9)
    # Bounded in [0, 1].
    assert np.nanmin(p) >= 0.0 and np.nanmax(p) <= 1.0


def test_controls_separate():
    df, ess_cols, non_cols, _ = _make_effect()
    fit = fit_posterior_transform(df, ess_cols, non_cols)
    post = transform_effect_matrix(df, fit)
    mean_ess = float(np.nanmean(post[ess_cols].to_numpy()))
    mean_non = float(np.nanmean(post[non_cols].to_numpy()))
    assert mean_ess > 0.9
    assert mean_non < 0.1
    assert mean_ess - mean_non > 0.8


def test_nan_preserved_and_tail_fill():
    df, ess_cols, non_cols, _ = _make_effect()
    fit = fit_posterior_transform(df, ess_cols, non_cols)
    out = fit.posterior(np.array([np.nan, -50.0, 50.0]))
    assert np.isnan(out[0])                 # missing measurement stays NaN
    assert out[1] == pytest.approx(1.0)     # far-essential tail -> 1
    assert out[2] == pytest.approx(0.0)     # far-non-essential tail -> 0


def test_transform_matrix_shape_and_bounds():
    df, ess_cols, non_cols, _ = _make_effect()
    fit = fit_posterior_transform(df, ess_cols, non_cols)
    post = transform_effect_matrix(df, fit)
    assert list(post.index) == list(df.index)
    assert list(post.columns) == list(df.columns)
    vals = post.to_numpy()
    finite = vals[np.isfinite(vals)]
    assert finite.min() >= 0.0 and finite.max() <= 1.0
    # Block boundary must not change the result (block smaller than n_genes).
    post_blocked = transform_effect_matrix(df, fit, block_genes=17)
    assert np.allclose(post.to_numpy(), post_blocked.to_numpy(), equal_nan=True)


def test_resolve_control_genes():
    df, ess_cols, non_cols, _ = _make_effect()
    ess_ctrl = pd.DataFrame({"Gene": ess_cols + ["MISSING (99999)"]})
    non_ctrl = pd.DataFrame({"Gene": non_cols})
    ess, non = resolve_control_genes(df, ess_ctrl, non_ctrl)
    assert set(ess) == set(ess_cols)          # missing identifier dropped
    assert set(non) == set(non_cols)
    with pytest.raises(ValueError):
        resolve_control_genes(df, pd.DataFrame({"Gene": ["NOPE (1)"]}), non_ctrl)


def test_mixture_prior_recovers_class_balance():
    # Population is ~1/3 essential by construction; the mixture-KDE prior should land
    # in a sane low range (not pinned to the 0.5 fallback).
    df, ess_cols, non_cols, _ = _make_effect(n_ess=100, n_non=100, n_other=100)
    fit = fit_posterior_transform(df, ess_cols, non_cols,
                                  posterior_model="kde", posterior_prior="mixture")
    assert 0.05 < fit.pi_e < 0.6


# ---------------------------------------------------------------------------
# Per-cell-line variant
# ---------------------------------------------------------------------------
def test_per_line_fits_all_healthy_lines():
    df, ess_cols, non_cols, _ = _make_effect(n_lines=30, n_ess=120, n_non=100)
    plf = fit_posterior_transform_per_line(df, ess_cols, non_cols, min_controls=30)
    assert isinstance(plf, PerLinePosteriorTransform)
    assert plf.n_fit == df.shape[0]                    # every healthy line fit
    pt = plf.params_table()
    assert list(pt.columns) == ["pi_e", "b0", "n_ess", "n_non", "status"]
    assert (pt["status"] == "fit").all()
    assert pt["pi_e"].between(0.0, 1.0).all()


def test_per_line_reuses_single_fit_cohort_of_one():
    # A per-line fit must equal the global fit restricted to a cohort of that one line.
    df, ess_cols, non_cols, _ = _make_effect(n_lines=20)
    cl = df.index[7]
    plf = fit_posterior_transform_per_line(df, ess_cols, non_cols, min_controls=30)
    direct = fit_posterior_transform(df, ess_cols, non_cols, cohort=[cl])
    assert plf.fits[cl].pi_e == pytest.approx(direct.pi_e)
    assert plf.fits[cl].b0 == pytest.approx(direct.b0)
    # ...and the resulting posteriors match on a probe vector.
    x = np.array([-2.0, -1.0, -0.5, 0.0, 0.5])
    assert np.allclose(plf.fits[cl].posterior(x), direct.posterior(x), equal_nan=True)


def test_per_line_thin_line_policies():
    df, ess_cols, non_cols, _ = _make_effect(n_lines=25)
    thin = df.index[0]
    df.loc[thin, ess_cols[:-5]] = np.nan               # leave < 30 essential controls

    # Default "nan": thin line unfit and its posterior row is all-NaN.
    plf = fit_posterior_transform_per_line(df, ess_cols, non_cols, min_controls=30, thin_line="nan")
    assert plf.fits[thin] is None
    assert plf.n_fit == df.shape[0] - 1
    post = plf.transform(df)
    assert post.loc[thin].isna().all()
    assert post.drop(index=thin).notna().any(axis=1).all()   # other lines populated
    assert plf.params_table().loc[thin, "status"] == "thin"

    # "global": thin line falls back to the pooled global fit (row populated).
    plf_g = fit_posterior_transform_per_line(df, ess_cols, non_cols, min_controls=30, thin_line="global")
    assert plf_g.global_fit is not None
    assert plf_g.transform(df).loc[thin].notna().any()


def test_per_line_transform_shape_and_controls():
    df, ess_cols, non_cols, _ = _make_effect(n_lines=25)
    plf = fit_posterior_transform_per_line(df, ess_cols, non_cols, min_controls=30)
    post = plf.transform(df)
    assert list(post.index) == list(df.index)
    assert list(post.columns) == list(df.columns)
    assert float(np.nanmean(post[ess_cols].to_numpy())) > 0.9
    assert float(np.nanmean(post[non_cols].to_numpy())) < 0.1


def test_per_line_invalid_thin_line_raises():
    df, ess_cols, non_cols, _ = _make_effect(n_lines=10)
    with pytest.raises(ValueError):
        fit_posterior_transform_per_line(df, ess_cols, non_cols, thin_line="bogus")


def test_per_line_duplicate_index_fails_fast():
    # A duplicate cell-line label cannot be keyed unambiguously -> fail fast with a clear
    # message (regression: previously raised a cryptic TypeError that aborted the sweep).
    df, ess_cols, non_cols, _ = _make_effect(n_lines=10)
    dup = df.iloc[[0, 1, 1, 2]]                          # repeat the 2nd line's label
    with pytest.raises(ValueError, match="duplicate cell-line"):
        fit_posterior_transform_per_line(dup, ess_cols, non_cols, min_controls=30)
