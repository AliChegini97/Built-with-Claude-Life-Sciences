"""
Dry / blind-validation tests for ``posterior_variability.py``.

These are the plan's Step-0 **blind validation** turned into unit tests: no real
DepMap data and no target biology, only a synthetic **posterior** matrix
``P(essential | x)`` with control genes + planted genes of known structure (clean
crossing / rare crossing / death-vs-death / graded ramp / pure noise / pan-non-essential).
A correct method must separate the controls, flag the clean crossing, and reject the
death-vs-death and pan-* genes via the two-sided gate.

The module now takes the posterior matrix directly (no gene-effect scores, no control
gene sets, no internal transform), so the fixture builds the posterior by hand.

Run:  PYTHONPATH=. pytest apps/DepMapVariablyEssential/tests/test_posterior_variability.py -q
"""

import numpy as np
import pandas as pd
import pytest

from apps.DepMapVariablyEssential.modules.posterior_variability import (
    gate_thresholds,
    gate_counts,
    gate_mask,
    compute_posterior_variability,
    get_score_method,
    within_gene_modality,
    leave_lines_out_stability,
    beta_u_epsilon_stability,
    SCORE_METHODS,
    DEFAULT_METHOD,
    DEFAULT_TAIL,
)


N_LINES = 24
K = 3
TAIL = 0.1


def _clip01(a):
    return np.clip(a, 1e-3, 1 - 1e-3)


def _build_synthetic_posterior(seed=0):
    """A synthetic posterior matrix: 60 essential + 60 non-essential control genes
    (high / low ``P``), plus planted genes with known cross-line structure. Returns
    ``(post_df, ess, non, planted)``. ``P`` is calibrated so ``P = 0.5`` is the boundary."""
    rng = np.random.default_rng(seed)
    lines = [f"CL{i:02d}" for i in range(N_LINES)]
    data = {}

    ess = [f"ESS{i:02d}" for i in range(60)]
    non = [f"NON{i:02d}" for i in range(60)]
    for g in ess:
        data[g] = _clip01(rng.normal(0.95, 0.03, N_LINES))   # essential controls ~ 1
    for g in non:
        data[g] = _clip01(rng.normal(0.03, 0.02, N_LINES))   # non-essential controls ~ 0

    ess_lines = np.arange(0, 10)                               # 10 confidently-essential lines
    # clean crossing: essential (P~1) in ess_lines, non-essential (P~0) elsewhere
    v = _clip01(rng.normal(0.03, 0.03, N_LINES))
    v[ess_lines] = _clip01(rng.normal(0.97, 0.02, len(ess_lines)))
    data["PLANT_crossing"] = v
    # rare crossing: essential in only 4 lines
    v = _clip01(rng.normal(0.03, 0.03, N_LINES))
    v[:4] = _clip01(rng.normal(0.97, 0.02, 4))
    data["PLANT_rare"] = v
    # death-vs-death: essential (P~1) everywhere -> saturates, no non-essential lines
    data["PLANT_deathdeath"] = _clip01(rng.normal(0.96, 0.03, N_LINES))
    # graded ramp 0 -> 1
    data["PLANT_graded"] = _clip01(np.linspace(0.03, 0.97, N_LINES) + rng.normal(0, 0.02, N_LINES))
    # pure noise centered mid-band (rarely beyond either threshold)
    data["PLANT_noise"] = _clip01(rng.normal(0.5, 0.13, N_LINES))
    # pan non-essential
    data["PLANT_pannon"] = _clip01(rng.normal(0.03, 0.02, N_LINES))

    post_df = pd.DataFrame(data, index=lines)
    planted = ["PLANT_crossing", "PLANT_rare", "PLANT_deathdeath",
               "PLANT_graded", "PLANT_noise", "PLANT_pannon"]
    return post_df, ess, non, planted


@pytest.fixture(scope="module")
def synthetic():
    post_df, ess, non, planted = _build_synthetic_posterior()
    gate = gate_counts(post_df, tail=TAIL)
    return dict(post=post_df, ess=ess, non=non, planted=planted, gate=gate)


# --------------------------------------------------------------------------- #
# 1. Posterior matrix + thresholds
# --------------------------------------------------------------------------- #
def test_posterior_matrix_shape_and_range(synthetic):
    post = synthetic["post"]
    vals = post.to_numpy()
    vals = vals[np.isfinite(vals)]
    assert vals.min() >= 0.0 and vals.max() <= 1.0
    # essential controls get high posterior, non-essential controls get low
    assert np.nanmean(post[synthetic["ess"]].to_numpy()) > 0.8
    assert np.nanmean(post[synthetic["non"]].to_numpy()) < 0.2


def test_gate_thresholds_symmetric_and_validated():
    p_non, p_ess = gate_thresholds(TAIL)
    assert p_non == pytest.approx(0.1) and p_ess == pytest.approx(0.9)
    # symmetric around b0 = 0.5
    assert (p_non + p_ess) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        gate_thresholds(0.0)
    with pytest.raises(ValueError):
        gate_thresholds(0.5)


def test_default_tail_is_used(synthetic):
    """compute_posterior_variability with default tail matches an explicit gate_df."""
    s_default = compute_posterior_variability(synthetic["post"], method="bimodal", k=K)
    gate_df = gate_counts(synthetic["post"], tail=DEFAULT_TAIL)
    s_explicit = compute_posterior_variability(
        synthetic["post"], method="bimodal", k=K, gate_df=gate_df)
    pd.testing.assert_series_equal(s_default, s_explicit)


# --------------------------------------------------------------------------- #
# 2. Boundaries + gate (blind validation core)
# --------------------------------------------------------------------------- #
def test_controls_separate(synthetic):
    """On the posterior scale, essential controls sit above p_ess in most lines and
    non-essential controls below p_non in most lines."""
    post = synthetic["post"]
    p_non, p_ess = gate_thresholds(TAIL)
    ess_above = (post[synthetic["ess"]] >= p_ess).mean().mean()
    non_below = (post[synthetic["non"]] <= p_non).mean().mean()
    assert ess_above > 0.7
    assert non_below > 0.7


def test_negative_control_for_variability(synthetic):
    """Control genes must NOT be flagged as variable: essentials are pan-essential
    (n_non ~ 0), non-essentials are pan-non-essential (n_ess ~ 0), so both fail the
    two-sided gate."""
    passed = gate_mask(synthetic["gate"], k=K)
    assert passed.reindex(synthetic["ess"]).mean() == 0.0
    assert passed.reindex(synthetic["non"]).mean() == 0.0


def test_gate_planted_genes(synthetic):
    """The gate keeps clean crossings and rejects death-vs-death / pan-non-essential."""
    gate = synthetic["gate"]
    passed = gate_mask(gate, k=K)
    assert passed["PLANT_crossing"]                    # a real crossing survives
    assert passed["PLANT_rare"]                        # 4 essential lines >= k
    assert not passed["PLANT_deathdeath"]              # essential everywhere -> n_non~0
    assert not passed["PLANT_pannon"]                  # non-essential everywhere -> n_ess~0
    assert gate.loc["PLANT_deathdeath", "n_non"] < K
    assert gate.loc["PLANT_pannon", "n_ess"] < K


def test_gate_counts_direction(synthetic):
    """n_ess counts high-P lines, n_non counts low-P lines (posterior orientation)."""
    gate = synthetic["gate"]
    # crossing: 10 essential lines, 14 non-essential lines
    assert gate.loc["PLANT_crossing", "n_ess"] >= 9
    assert gate.loc["PLANT_crossing", "n_non"] >= 12
    # death-vs-death: essential in ~all lines
    assert gate.loc["PLANT_deathdeath", "n_ess"] >= N_LINES - 3


# --------------------------------------------------------------------------- #
# 3. Scoring registry
# --------------------------------------------------------------------------- #
def test_registry_resolves_and_errors():
    assert DEFAULT_METHOD in SCORE_METHODS
    assert callable(get_score_method(DEFAULT_METHOD))
    with pytest.raises(ValueError):
        get_score_method("does_not_exist")


def test_score_name(synthetic):
    s = compute_posterior_variability(synthetic["post"], method="bimodal", k=K)
    assert s.name == "Posterior_bimodal"
    assert s.loc["PLANT_crossing"] > 0


@pytest.mark.parametrize("method", list(SCORE_METHODS))
def test_every_scorer_runs_and_ranks_crossing_high(synthetic, method):
    """Every registry scorer returns a finite per-gene Series, and the clean crossing
    outranks the death-vs-death artifact (which the gate zeroes)."""
    s = compute_posterior_variability(
        synthetic["post"], method=method, gate_df=synthetic["gate"], k=K)
    assert np.isfinite(s.to_numpy()).all()
    assert s.loc["PLANT_deathdeath"] == 0.0             # gated out
    assert s.loc["PLANT_pannon"] == 0.0                 # gated out
    assert s.loc["PLANT_crossing"] > s.loc["PLANT_deathdeath"]


def test_default_ranks_crossing_near_top(synthetic):
    s = compute_posterior_variability(
        synthetic["post"], method=DEFAULT_METHOD, gate_df=synthetic["gate"], k=K)
    top = s.sort_values(ascending=False).head(3).index
    assert "PLANT_crossing" in top


def test_cross_line_entropy_discriminates_flat_from_crossing(synthetic):
    """cross_line_entropy (JS divergence / mutual information across lines) is the
    genuine cross-line entropy: a clean crossing scores high, while a flat/ambiguous
    gene (every line P~0.5) scores ~0 -- exactly the case the mean-based ``entropy``
    baseline gets wrong (it rates the flat gene maximal)."""
    assert "cross_line_entropy" in SCORE_METHODS
    ce = compute_posterior_variability(
        synthetic["post"], method="cross_line_entropy", gate_df=synthetic["gate"], k=K, gate=False)
    ent = compute_posterior_variability(
        synthetic["post"], method="entropy", gate_df=synthetic["gate"], k=K, gate=False)

    # crossing ranks above every non-crossing archetype
    assert ce["PLANT_crossing"] > ce["PLANT_rare"]          # balance-biased: 10/14 > 4/20
    assert ce["PLANT_crossing"] > ce["PLANT_noise"]
    assert ce["PLANT_crossing"] > ce["PLANT_graded"]
    # pan-essential / pan-non / flat all collapse toward 0
    assert ce["PLANT_deathdeath"] < 0.1
    assert ce["PLANT_pannon"] < 0.1
    assert ce["PLANT_noise"] < 0.3

    # the discriminating contrast: the mean-entropy baseline rates the flat gene maximal,
    # cross_line_entropy rates it low -- the whole reason for the new scorer.
    assert ent["PLANT_noise"] > 0.9
    assert ce["PLANT_noise"] < 0.3
    assert ent["PLANT_noise"] > ce["PLANT_noise"]

    # controls carry no cross-line information (pan-essential / pan-non-essential)
    assert ce[synthetic["ess"]].mean() < 0.1
    assert ce[synthetic["non"]].mean() < 0.1

    # JS is a bounded information: in [0, 1] bit
    assert (ce >= 0).all() and (ce <= 1.0 + 1e-9).all()


def test_gate_toggle(synthetic):
    """With gate=False, death-vs-death is no longer forced to zero (proving the gate,
    not the scorer, is what suppresses it)."""
    s_gated = compute_posterior_variability(
        synthetic["post"], method="posterior_std", gate_df=synthetic["gate"], k=K, gate=True)
    s_ungated = compute_posterior_variability(
        synthetic["post"], method="posterior_std", gate_df=synthetic["gate"], k=K, gate=False)
    assert s_gated.loc["PLANT_deathdeath"] == 0.0
    assert s_ungated.loc["PLANT_deathdeath"] > 0.0


# --------------------------------------------------------------------------- #
# 4. Significance / quality-flag helpers
# --------------------------------------------------------------------------- #
def test_within_gene_modality_bimodal_beats_unimodal(synthetic):
    """A clean two-lobe crossing is more bimodal on the posterior scale than a unimodal
    noise / pan-non gene."""
    post = synthetic["post"]
    m_cross = within_gene_modality(post["PLANT_crossing"].to_numpy())
    m_noise = within_gene_modality(post["PLANT_noise"].to_numpy())
    m_pannon = within_gene_modality(post["PLANT_pannon"].to_numpy())
    assert np.isfinite(m_cross)
    assert m_cross > m_noise
    assert m_cross > m_pannon


def test_leave_lines_out_stability(synthetic):
    """The clean (10-line) crossing is more robust to dropping lines than the rare
    (4-line) crossing that sits at the gate floor."""
    stab = leave_lines_out_stability(
        synthetic["post"], tail=TAIL,
        genes=["PLANT_crossing", "PLANT_rare"], k=K, drop=3, n_iter=200,
    )
    assert stab["PLANT_crossing"] > stab["PLANT_rare"]
    assert 0.0 <= stab["PLANT_rare"] <= 1.0


def test_beta_u_epsilon_flag_runs(synthetic):
    flag = beta_u_epsilon_stability(synthetic["post"], synthetic["gate"], k=K)
    assert np.isnan(flag) or (-1.0 <= flag <= 1.0)
