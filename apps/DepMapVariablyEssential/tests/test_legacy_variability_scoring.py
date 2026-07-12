"""
Regression tests for the scoring core of ``modules/legacy_variability.py``
(Static / Dynamic variability), pinning the fixes from the 2026-07-12 review:

- **NaN never inflates the ranking.** ``rank_and_score`` uses NaN-safe averaged
  ranks (``na_option="top"``), so a gene with too few cell lines (whole-row NaN)
  or a NaN overlap from the KDE ``beta`` metric on a zero-variance gene gets the
  *smallest* (least-variable) rank, not the largest. Previously ``sort_values``
  put NaN last and handed it ``arange``'s max rank, floating degenerate genes to
  the top.
- **Clean-case parity.** With distinct values and no NaN the new averaged ranks
  reproduce the old sort/``arange`` fractional ranks byte-for-byte (hand-computed
  oracle below), so historical Static/Dynamic scores are unchanged.
- **Ties are averaged**, not split arbitrarily by input order.
- **No global-RNG mutation.** ``get_uniform_reference`` draws from a local
  ``RandomState`` and leaves the global ``np.random`` stream untouched, while
  reproducing the previous seeded draw.
- **Degenerate boundaries are safe.** ``overlap_metric_alpha`` no longer divides
  by ``abs(b1 - b2)`` when ``b1 == b2``.
- **``overlap_metric_beta`` is silent** on non-estimable input (returns NaN with
  no per-gene stdout).

Fast and data-free: everything runs on tiny synthetic frames.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

# Mirror the README's PYTHONPATH=. convention so the app package imports work.
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from apps.DepMapVariablyEssential.modules.legacy_variability import (  # noqa: E402
    calculate_variability,
    get_uniform_reference,
    overlap_metric_alpha,
    overlap_metric_beta,
    rank_and_score,
)


# --------------------------------------------------------------------------- helpers
def _metrics_frame(overlap, std, uniformity):
    """Build the DataFrame shape that ``calculate_variability_metrics`` emits."""
    n = len(overlap)
    return pd.DataFrame(
        {
            "gene_i": np.arange(1, n + 1),
            "SYMBOL": [chr(ord("A") + i) for i in range(n)],
            "NCell": 4,
            "Overlap": overlap,
            "Std": std,
            "Uniformity": uniformity,
        }
    )


# --------------------------------------------------------------------------- clean-case parity
def test_clean_case_matches_legacy_arange_oracle():
    """Distinct values, no NaN -> exactly the legacy sort/arange fractional ranks."""
    df = _metrics_frame(
        overlap=[0.5, 0.1, 0.9, 0.3, 0.7],
        std=[0.2, 0.4, 0.1, 0.5, 0.3],
        uniformity=[0.3, 0.9, 0.5, 0.1, 0.7],
    )
    out = rank_and_score(df).set_index("SYMBOL")

    # Hand-computed against the OLD algorithm (ascending arange for Overlap/Std,
    # descending for Uniformity), n = 5.
    expected_overlap = {"A": 0.6, "B": 0.2, "C": 1.0, "D": 0.4, "E": 0.8}
    expected_std = {"A": 0.4, "B": 0.8, "C": 0.2, "D": 1.0, "E": 0.6}
    expected_unif = {"A": 0.8, "B": 0.2, "C": 0.6, "D": 1.0, "E": 0.4}
    expected_score = {"A": 0.6, "B": 0.4, "C": 0.6, "D": 0.8, "E": 0.6}

    for sym in "ABCDE":
        assert out.loc[sym, "overlap_rank"] == pytest.approx(expected_overlap[sym])
        assert out.loc[sym, "std_rank"] == pytest.approx(expected_std[sym])
        assert out.loc[sym, "uniformity_rank"] == pytest.approx(expected_unif[sym])
        assert out.loc[sym, "score_"] == pytest.approx(expected_score[sym])


# --------------------------------------------------------------------------- NaN non-inflation
def test_all_nan_row_sinks_to_bottom():
    """A gene whose metrics are all NaN (n_cell < 2) must get the LOWEST score_."""
    df = _metrics_frame(
        overlap=[0.10, 0.50, np.nan],
        std=[0.20, 0.80, np.nan],
        uniformity=[0.9, 0.2, np.nan],
    )  # SYMBOL C is the degenerate all-NaN gene
    out = rank_and_score(df).set_index("SYMBOL")

    assert out["score_"].idxmin() == "C"
    assert out.loc["C", "score_"] < out.loc["A", "score_"]
    assert out.loc["C", "score_"] < out.loc["B", "score_"]


def test_nan_overlap_only_does_not_inflate_overlap_rank():
    """Beta-metric NaN overlap (valid Std/Uniformity) gets the SMALLEST overlap_rank."""
    df = _metrics_frame(
        overlap=[0.10, 0.50, np.nan],  # C: NaN overlap, but real Std/Uniformity
        std=[0.20, 0.80, 0.40],
        uniformity=[0.9, 0.2, 0.5],
    )
    out = rank_and_score(df).set_index("SYMBOL")

    assert out["overlap_rank"].idxmin() == "C"
    # It must NOT receive the max overlap rank (the old bug) ...
    assert out.loc["C", "overlap_rank"] < out.loc["A", "overlap_rank"]
    assert out.loc["C", "overlap_rank"] < out.loc["B", "overlap_rank"]
    # ... while its valid Std/Uniformity ranks are untouched by the NaN.
    assert 0.0 < out.loc["C", "std_rank"] <= 1.0


# --------------------------------------------------------------------------- ties
def test_ties_get_equal_averaged_rank():
    """Tied metric values share one averaged rank instead of input-order ranks."""
    df = _metrics_frame(
        overlap=[0.5, 0.5, 0.1],  # A and B tie
        std=[0.2, 0.4, 0.9],
        uniformity=[0.3, 0.8, 0.5],
    )
    out = rank_and_score(df).set_index("SYMBOL")
    assert out.loc["A", "overlap_rank"] == pytest.approx(out.loc["B", "overlap_rank"])
    # average of ranks 2 and 3 over n=3 -> 2.5/3
    assert out.loc["A", "overlap_rank"] == pytest.approx(2.5 / 3)


# --------------------------------------------------------------------------- end-to-end
def test_calculate_variability_degenerate_gene_ranks_last():
    """From the public entry point: a gene NaN in all but one cohort line sinks."""
    effect_df = pd.DataFrame(
        {
            "geneA": [-0.1, -0.5, -1.0, -0.2],   # crosses the band
            "geneB": [0.0, 0.05, -0.05, 0.02],   # flat non-essential
            "geneC": [-1.0, -1.1, -0.9, -1.05],  # pan-essential
            "geneNaN": [-0.5, np.nan, np.nan, np.nan],  # n_cell = 1 in cohort
        },
        index=["CL1", "CL2", "CL3", "CL4"],
    )
    out = calculate_variability(
        effect_df, ["CL1", "CL2", "CL3", "CL4"], b0=-0.6, b1=-0.2, b2=-1.0
    ).set_index("SYMBOL")

    assert out["score_"].idxmin() == "geneNaN"
    assert out.loc["geneNaN", "score_"] < out["score_"].drop("geneNaN").min()


# --------------------------------------------------------------------------- global RNG
def test_uniform_reference_does_not_touch_global_rng():
    np.random.seed(7)
    before = np.random.rand()
    np.random.seed(7)
    _ = get_uniform_reference()
    after = np.random.rand()
    assert before == after  # global stream not advanced / reseeded


def test_uniform_reference_is_deterministic_and_standardized():
    a = get_uniform_reference()
    b = get_uniform_reference()
    assert np.array_equal(a, b)
    # Reference is standardized: uniform on [-sqrt(3), sqrt(3)] -> mean 0, var 1.
    assert a.mean() == pytest.approx(0.0, abs=0.15)
    assert a.var() == pytest.approx(1.0, abs=0.15)


# --------------------------------------------------------------------------- degenerate boundary
def test_alpha_zero_width_band_is_finite():
    """b1 == b2 must not divide by zero / return +-inf."""
    val = np.array([-1.0, -0.5, 0.0, 0.3])
    out = overlap_metric_alpha(val, b1=-0.4, b2=-0.4)
    assert np.isfinite(out)


# --------------------------------------------------------------------------- silent beta
def test_beta_zero_variance_returns_nan_silently(capsys):
    out = overlap_metric_beta(np.full(8, -0.5), b1=-0.2, b2=-1.0)
    assert np.isnan(out)
    assert capsys.readouterr().out == ""
