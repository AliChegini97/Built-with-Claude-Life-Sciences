"""Unit tests for the PCA-family variant machinery (data-free / synthetic).

Covers: baseline (rank_mean) equivalence with the original aggregation, the
communality formula and its rotation-invariance on a degenerate subspace,
parallel-analysis component selection, and the variant output contract +
determinism for PCA / RPCA / PPCA.
"""
import numpy as np
import pandas as pd
import pytest

from apps.DepMapVariablyEssential.modules import normalized_pca_variability as m

BND = dict(b0=-0.5, b1=-1.0, b2=0.0)


def _synth(seed=0, n_cl=40, n_genes=80):
    rng = np.random.default_rng(seed)
    cls = [f"ACH-{i:04d}" for i in range(n_cl)]
    genes = [f"G{i}" for i in range(n_genes)]
    df = pd.DataFrame(rng.normal(-0.3, 0.5, size=(n_cl, n_genes)), index=cls, columns=genes)
    return df, cls


def test_rank_mean_matches_original_aggregation():
    """The refactored rank_mean path reproduces the original explained-variance-weighted
    rank aggregation exactly (baseline variant is unchanged)."""
    rng = np.random.default_rng(3)
    genes = [f"G{i}" for i in range(60)]
    loadings = np.abs(rng.normal(size=(8, 60)))
    evr = np.sort(rng.uniform(0.01, 1.0, size=8))[::-1]

    # original inline formula
    ranks = pd.DataFrame(loadings, columns=genes).rank(axis=1, ascending=False, method="min")
    wr = np.zeros(len(genes))
    for i in range(8):
        wr += ranks.iloc[i].values * evr[i]
    wr /= evr.sum()
    ref = pd.DataFrame({"SYMBOL": genes, "wr": wr}).sort_values("wr")
    ref["final"] = np.arange(1, len(ref) + 1) / len(ref)
    ref = ref.set_index("SYMBOL")["final"]

    out = m._aggregate_variability(loadings, evr, genes, "pca", "rank_mean").set_index("SYMBOL")
    pd.testing.assert_series_equal(out["pca_final_rank"].sort_index(),
                                   ref.sort_index(), check_names=False)


def test_communality_formula():
    genes = [f"G{i}" for i in range(5)]
    loadings = np.array([[0.1, 0.9, 0.2, 0.0, 0.4],
                         [0.5, 0.0, 0.3, 0.7, 0.1]])
    evr = np.array([0.7, 0.3])
    expected = (evr[:, None] * loadings ** 2).sum(axis=0)
    out = m._aggregate_variability(loadings, evr, genes, "x", "communality").set_index("SYMBOL")
    got = out["x_score"].reindex(genes).values
    assert np.allclose(got, expected)
    # highest communality gene must get the smallest final_rank (most variable)
    top = out.sort_values("x_final_rank").index[0]
    assert top == genes[int(np.argmax(expected))]


def test_communality_rotation_invariant_on_degenerate_block():
    """Within an equal-explained-variance block, communality is invariant to the
    (arbitrary) rotation of the basis — the whole point of using it."""
    genes = [f"G{i}" for i in range(6)]
    V = np.array([[0.6, 0.0, 0.8, 0.1, 0.0, 0.3],
                  [0.0, 1.0, 0.0, 0.2, 0.5, 0.1]])
    evr = np.array([0.5, 0.5])  # degenerate block
    s1 = m._aggregate_variability(np.abs(V), evr, genes, "x", "communality").set_index("SYMBOL")["x_score"]
    theta = 0.7
    R = np.array([[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]])
    Vr = R @ V
    s2 = m._aggregate_variability(np.abs(Vr), evr, genes, "x", "communality").set_index("SYMBOL")["x_score"]
    pd.testing.assert_series_equal(s1.sort_index(), s2.sort_index(), check_names=False)


def test_unknown_aggregation_raises():
    with pytest.raises(ValueError):
        m._aggregate_variability(np.ones((2, 3)), np.array([0.5, 0.5]), ["a", "b", "c"], "x", "bogus")


def test_parallel_analysis_recovers_planted_rank_and_is_deterministic():
    rng = np.random.default_rng(1)
    n, p, r = 50, 200, 3
    signal = (rng.normal(size=(n, r)) @ rng.normal(size=(r, p))) * 5.0
    noise = rng.normal(size=(n, p)) * 0.5
    M = signal + noise
    k1 = m._parallel_analysis_k(M, max_k=10)
    k2 = m._parallel_analysis_k(M, max_k=10)
    assert k1 == k2                       # seeded -> deterministic
    assert 1 <= k1 <= 6                   # ~ planted rank 3 (with slack)


@pytest.mark.parametrize("fn,prefix", [
    (m.calculate_pca_variability, "pca"),
    (m.calculate_rpca_variability, "rpca"),
    (m.calculate_ppca_variability, "ppca"),
])
@pytest.mark.parametrize("params", [
    dict(aggregation="rank_mean", n_components=5),
    dict(aggregation="communality", n_components=5),
    dict(aggregation="communality", n_components="auto"),
])
def test_variant_contract_and_determinism(fn, prefix, params):
    df, cls = _synth(seed=2, n_cl=30, n_genes=60)
    out1 = fn(df, cls, **BND, **params)
    out2 = fn(df, cls, **BND, **params)
    # output contract
    assert list(out1.columns[:1]) == ["SYMBOL"]
    assert f"{prefix}_final_rank" in out1.columns
    fr = out1[f"{prefix}_final_rank"]
    assert fr.between(0, 1).all() and fr.min() > 0
    assert len(out1) == df.shape[1]       # one row per gene
    # determinism run-to-run
    a = out1.set_index("SYMBOL")[f"{prefix}_final_rank"].sort_index()
    b = out2.set_index("SYMBOL")[f"{prefix}_final_rank"].sort_index()
    pd.testing.assert_series_equal(a, b)
