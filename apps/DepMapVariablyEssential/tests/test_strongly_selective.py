"""Sanity checks for the NormLRT strongly-selective-dependency detection.

Uses small synthetic cohorts (no real data, no long fits) to validate that:
- a skewed/bimodal "selective" profile scores a large NormLRT with left skew,
- symmetric non-essential / pan-essential profiles score near zero,
- ``identify_strongly_selective`` recovers planted selective genes and applies the
  injected common-essential / non-essential exclusions,
- the scores are deterministic across repeated runs.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

# Mirror the README's `PYTHONPATH=.` convention so the app package imports work.
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from apps.DepMapVariablyEssential.modules.ground_truth import (  # noqa: E402
    compute_normlrt_scores,
    identify_strongly_selective,
    infer_common_essentials,
    infer_common_essentials_depmap,
    get_ground_truth_sets,
    _normlrt_for_column,
)

CONTROLS_ESS = [f"CE{i}" for i in range(5)]
CONTROLS_NON = [f"NE{i}" for i in range(5)]
SELECTIVE = [f"SEL{i}" for i in range(3)]


def _synthetic_effect(seed=0, n_lines=300, n_killed=40):
    """A gene-effect matrix with symmetric non-ess/ess genes and planted SSDs."""
    rng = np.random.default_rng(seed)
    data = {}
    for g in CONTROLS_NON:                     # non-essential: symmetric near 0
        data[g] = rng.normal(0.0, 0.15, n_lines)
    for g in CONTROLS_ESS:                      # pan-essential: symmetric near -1
        data[g] = rng.normal(-1.0, 0.2, n_lines)
    for g in SELECTIVE:                         # selective: mostly ~0, a killed tail
        killed = rng.normal(-1.6, 0.2, n_killed)
        rest = rng.normal(0.0, 0.1, n_lines - n_killed)
        data[g] = np.concatenate([rest, killed])
    return pd.DataFrame(data, index=[f"CL{j}" for j in range(n_lines)])


def test_normlrt_separates_selective_from_symmetric():
    scores = compute_normlrt_scores(_synthetic_effect(), n_jobs=1, min_lines=20, verbose=False)
    for g in SELECTIVE:
        assert scores.loc[g, "normlrt"] > 100          # clearly selective
        assert bool(scores.loc[g, "left_skew"])        # mean < median
    for g in CONTROLS_NON + CONTROLS_ESS:
        assert scores.loc[g, "normlrt"] < 50           # symmetric -> near null


def test_gaussian_gene_has_near_zero_normlrt():
    rng = np.random.default_rng(1)
    normlrt, mu, med, n = _normlrt_for_column(rng.normal(-0.1, 0.3, 500), 20)
    assert n == 500
    assert abs(normlrt) < 30


def test_identify_strongly_selective_recovers_planted_and_excludes_controls():
    df = _synthetic_effect()
    ssd = identify_strongly_selective(
        cell_lines=None, effect_df=df,
        threshold_mode="fixed", normlrt_threshold=100,
        common_essential=CONTROLS_ESS, non_essential=CONTROLS_NON,
        n_jobs=1, min_lines=20,
    )
    assert set(SELECTIVE).issubset(set(ssd))
    assert not (set(CONTROLS_ESS) & set(ssd))
    assert not (set(CONTROLS_NON) & set(ssd))


def test_empirical_threshold_mode_runs():
    # The empirical "mean + 2*SD" cutoff is only meaningful on a large gene
    # population (where SSDs are a small tail); here we just exercise the path.
    df = _synthetic_effect()
    ssd = identify_strongly_selective(
        cell_lines=None, effect_df=df, threshold_mode="empirical",
        common_essential=CONTROLS_ESS, non_essential=CONTROLS_NON,
        n_jobs=1, min_lines=20,
    )
    assert isinstance(ssd, list)
    # The selective genes still carry the largest NormLRT values.
    scores = compute_normlrt_scores(df, n_jobs=1, min_lines=20, verbose=False)
    top3 = set(scores["normlrt"].sort_values(ascending=False).head(3).index)
    assert top3 == set(SELECTIVE)


def test_top_n_returns_ranked_selective_subset():
    # Add extra weakly-selective genes so the candidate pool exceeds top_n.
    df = _synthetic_effect()
    ssd = identify_strongly_selective(
        cell_lines=None, effect_df=df, top_n=2,
        common_essential=CONTROLS_ESS, non_essential=CONTROLS_NON,
        n_jobs=1, min_lines=20,
    )
    assert isinstance(ssd, list) and len(ssd) == 2
    # The two highest-NormLRT genes are among the planted selective set,
    # controls are excluded, and the result is ranked (most-selective first).
    assert set(ssd).issubset(set(SELECTIVE))
    assert not (set(CONTROLS_ESS + CONTROLS_NON) & set(ssd))
    scores = compute_normlrt_scores(df, n_jobs=1, min_lines=20, verbose=False)
    assert scores.loc[ssd[0], "normlrt"] >= scores.loc[ssd[1], "normlrt"]


def test_compute_normlrt_is_deterministic():
    df = _synthetic_effect()
    s1 = compute_normlrt_scores(df, n_jobs=1, min_lines=20, verbose=False)
    s2 = compute_normlrt_scores(df, n_jobs=1, min_lines=20, verbose=False)
    pd.testing.assert_frame_equal(s1, s2)


def test_infer_common_essentials_essentiality_guard():
    """The essentiality guard keeps true essentials but drops the consistently-mild
    and thin-evidence genes that the scale-free rank cutoff would otherwise admit."""
    rng = np.random.default_rng(0)
    n_lines = 40
    ess = [f"ESS{i}" for i in range(300)]    # lethal in every line (~ -1.0)
    non = [f"NON{i}" for i in range(2000)]   # inert (~ 0.0)
    mild = [f"MILD{i}" for i in range(60)]   # consistently mild, never < -0.5
    thin = [f"THIN{i}" for i in range(20)]   # lethal but measured in only 4 lines
    cols = {}
    for g in ess:
        cols[g] = rng.normal(-1.0, 0.10, n_lines)
    for g in non:
        cols[g] = rng.normal(0.0, 0.12, n_lines)
    for g in mild:
        cols[g] = rng.normal(-0.32, 0.05, n_lines)
    for g in thin:
        v = np.full(n_lines, np.nan)
        v[:4] = rng.normal(-1.0, 0.1, 4)
        cols[g] = v
    df = pd.DataFrame(cols, index=[f"CL{j}" for j in range(n_lines)])

    ce = set(infer_common_essentials(cell_lines=None, effect_df=df, dataset_version="DEPMAP25Q3"))
    assert set(ess).issubset(ce)          # true common essentials retained
    assert not (set(mild) & ce)           # mildly-depleted removed (never < -0.5)
    assert not (set(thin) & ce)           # thin-evidence removed (measured in <50% of lines)
    assert not (set(non) & ce)

    # With the guard disabled, the rank cutoff DOES admit the mild/thin genes --
    # proving it is the guard, not the cutoff, that removes them.
    ce_unguarded = set(infer_common_essentials(
        cell_lines=None, effect_df=df, dataset_version="DEPMAP25Q3",
        min_dependent_fraction=0.0, min_valid_fraction=0.0))
    assert set(mild).issubset(ce_unguarded)
    assert set(thin).issubset(ce_unguarded)


def _bimodal_effect(seed=0, n_lines=15, n_ess=40, n_non=260):
    """Gene-effect matrix with a clean essential block (very negative) and an inert
    block (near 0), so the per-gene 90th-percentile-rank distribution is bimodal --
    the regime DepMap's KDE-antimode rule is designed for."""
    rng = np.random.default_rng(seed)
    ess = [f"ESS{i}" for i in range(n_ess)]
    non = [f"NON{i}" for i in range(n_non)]
    cols = {}
    for g in ess:
        cols[g] = rng.normal(-1.2, 0.10, n_lines)   # top-ranked in every line
    for g in non:
        cols[g] = rng.normal(0.05, 0.10, n_lines)   # bottom-ranked
    df = pd.DataFrame(cols, index=[f"CL{j}" for j in range(n_lines)])
    return df, set(ess), set(non)


def test_infer_common_essentials_depmap_recovers_essential_block():
    """The DepMap-faithful method calls the essential block and excludes the inert
    block, returns a sorted (deterministic) list, and is cohort-order invariant."""
    df, ess, non = _bimodal_effect()
    ce = infer_common_essentials_depmap(cell_lines=None, effect_df=df, dataset_version="DEPMAP25Q3")
    assert ce == sorted(ce)               # deterministic ordering
    assert ess.issubset(set(ce))          # all planted essentials recovered
    assert not (non & set(ce))            # inert genes excluded (no guard needed)

    # Order-invariance: reversing the cohort must not change the call.
    ce_rev = infer_common_essentials_depmap(
        cell_lines=list(reversed(df.index)), effect_df=df, dataset_version="DEPMAP25Q3")
    assert ce == ce_rev

    # bw_method is a real knob (looser bandwidth -> different antimode, still runs).
    ce_wide = infer_common_essentials_depmap(effect_df=df, bw_method=0.5)
    assert ess.issubset(set(ce_wide))


def test_infer_common_essentials_depmap_degenerate_returns_empty():
    """A single-gene / zero-variance percentile distribution can't be split -> []."""
    df = pd.DataFrame({"G0": np.linspace(-1, 0, 12)}, index=[f"CL{j}" for j in range(12)])
    assert infer_common_essentials_depmap(effect_df=df) == []


def _expr_frame(df, non_genes):
    """Minimal expression frame matching identify_common_non_essentials' contract:
    a 'ModelID' column plus gene columns, with `non_genes` unexpressed everywhere."""
    rng = np.random.default_rng(3)
    expr = pd.DataFrame(rng.normal(4.0, 0.5, size=(len(df.index), df.shape[1])),
                        columns=df.columns)
    expr.insert(0, "ModelID", list(df.index))
    for g in list(non_genes)[:20]:
        expr[g] = 0.0                     # below the low-expression threshold
    return expr


def test_get_ground_truth_sets_method_selection_and_default():
    df, ess, non = _bimodal_effect()
    expr = _expr_frame(df, non)
    lines = list(df.index)

    ess_dm, ne_dm, ov_dm = get_ground_truth_sets(df, expr, lines, release="DEPMAP25Q3",
                                                 essential_method="depmap")
    ess_g, ne_g, ov_g = get_ground_truth_sets(df, expr, lines, release="DEPMAP25Q3",
                                               essential_method="guarded")
    # Both methods recover the planted essential block.
    assert ess.issubset(set(ess_dm)) and ess.issubset(set(ess_g))
    # Overlap output is sorted (determinism contract).
    assert ov_dm == sorted(ov_dm) and ov_g == sorted(ov_g)

    # Default == depmap: omitting essential_method matches the explicit depmap call.
    ess_default, _, _ = get_ground_truth_sets(df, expr, lines, release="DEPMAP25Q3")
    assert set(ess_default) == set(ess_dm)


def test_get_ground_truth_sets_kwargs_and_validation():
    df, ess, non = _bimodal_effect()
    expr = _expr_frame(df, non)
    lines = list(df.index)

    # essential_kwargs forwarded to the chosen function (bw_method for depmap).
    ess_kw, _, _ = get_ground_truth_sets(df, expr, lines, essential_method="depmap",
                                         essential_kwargs={"bw_method": 0.5})
    assert ess.issubset(set(ess_kw))

    # Unknown method -> ValueError.
    with pytest.raises(ValueError):
        get_ground_truth_sets(df, expr, lines, essential_method="bogus")

    # Gene-only expr (no ModelID) -> guided KeyError, not a bare one.
    expr_bad = expr.drop(columns=["ModelID"])
    with pytest.raises(KeyError, match="ModelID"):
        get_ground_truth_sets(df, expr_bad, lines)


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
