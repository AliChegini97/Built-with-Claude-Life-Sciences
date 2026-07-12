"""Self-contained tests for the shared ssGSEA engine and helpers.

None of these need ``data/raw`` — they run on synthetic matrices, so the suite
passes in a fresh worktree. Run from the repo root:

    PYTHONPATH=. pytest shared_utils/python/tests/
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from shared_utils.python import ssgsea as S


# --------------------------------------------------------------------------- #
# Core ssGSEA2.0 numeric correctness
# --------------------------------------------------------------------------- #
def _random_case(rng, n_genes=300, weight=0.75):
    x = rng.normal(size=n_genes)
    v = S._rank_normalize(x, "rank")
    correl = S._correl_vector(v, "z.score")
    w = np.abs(correl) ** weight
    order = np.argsort(-v, kind="stable")
    pos = np.empty(n_genes)
    pos[order] = np.arange(1, n_genes + 1)
    return v, correl, w, pos


def test_vectorized_area_matches_reference():
    """The vectorized area.under.RES equals the line-by-line ssGSEA2.0.R mirror."""
    rng = np.random.default_rng(0)
    max_err = 0.0
    for _ in range(40):
        v, correl, w, pos = _random_case(rng)
        n = v.size
        chunks, sizes = [], []
        for _ in range(rng.integers(3, 7)):
            k = int(rng.integers(10, 50))
            chunks.append(np.sort(rng.choice(n, size=k, replace=False)).astype(np.int64))
            sizes.append(k)
        flat = np.concatenate(chunks)
        sizes = np.asarray(sizes)
        offs = np.empty(len(sizes), dtype=np.int64)
        offs[0] = 0
        np.cumsum(sizes[:-1], out=offs[1:])
        vec = S._area_under_res_all_sets(w, pos, flat, offs, sizes, n)
        ref = np.array([S._ssgsea2_es_reference(v, correl, c, 0.75) for c in chunks])
        max_err = max(max_err, float(np.max(np.abs(vec - ref))))
    assert max_err < 1e-8, f"vectorized vs reference max err {max_err:.2e}"


def test_numpy_backend_deterministic():
    rng = np.random.default_rng(1)
    genes = [f"G{i}" for i in range(250)]
    expr = pd.DataFrame(rng.normal(size=(250, 6)), index=genes,
                        columns=[f"S{j}" for j in range(6)])
    z = S.zscore(expr)
    gs = {f"set{k}": list(rng.choice(genes, size=20, replace=False)) for k in range(4)}
    a = S.ssgsea_numpy(z, gs, progress_every=0)
    b = S.ssgsea_numpy(z, gs, progress_every=0)
    pd.testing.assert_frame_equal(a, b)
    assert a.shape == (4, 6)


def test_numpy_matches_gseapy():
    """The two backends implement the same ssGSEA2.0 (z.score correl) → agree."""
    gp = pytest.importorskip("gseapy")
    rng = np.random.default_rng(2)
    genes = [f"G{i}" for i in range(500)]
    expr = pd.DataFrame(rng.normal(size=(500, 5)), index=genes,
                        columns=[f"S{j}" for j in range(5)])
    z = S.zscore(expr)
    gs = {f"set{k}": list(rng.choice(genes, size=int(rng.integers(15, 60)), replace=False))
          for k in range(8)}
    npr = S.ssgsea_numpy(z, gs, progress_every=0)
    gpr = S.ssgsea_gseapy(z, gs, correl_norm_type="zscore", threads=2)
    common = npr.index.intersection(gpr.index)
    a = npr.loc[common].to_numpy().ravel()
    b = gpr.loc[common].to_numpy().ravel()
    r = np.corrcoef(a, b)[0, 1]
    assert r > 0.999, f"numpy vs gseapy Pearson only {r:.4f}"


def test_nes_deterministic_and_finite():
    """score_type='NES' is deterministic for a fixed seed and stays finite."""
    rng = np.random.default_rng(5)
    genes = [f"G{i}" for i in range(600)]
    expr = pd.DataFrame(rng.normal(size=(600, 8)), index=genes,
                        columns=[f"S{j}" for j in range(8)])
    z = S.zscore(expr)
    gs = {f"set{k}": list(rng.choice(genes, size=int(rng.integers(12, 80)), replace=False))
          for k in range(15)}
    a = S.ssgsea_numpy(z, gs, score_type="NES", nperm=100, seed=7, progress_every=0)
    b = S.ssgsea_numpy(z, gs, score_type="NES", nperm=100, seed=7, progress_every=0)
    pd.testing.assert_frame_equal(a, b)
    assert np.isfinite(a.to_numpy()).all()
    # NES should differ from raw ES (it applies a per-size normalization)
    es = S.ssgsea_numpy(z, gs, score_type="ES", progress_every=0)
    assert not np.allclose(a.to_numpy(), es.to_numpy())
    # per-gene-set ranking across samples is largely preserved: NES divides ES by
    # a ~per-set (size-dependent) constant, so ES and NES stay highly correlated
    # within a set (Monte-Carlo noise in the null keeps it below a perfect 1.0).
    corrs = [np.corrcoef(a.loc[g], es.loc[g])[0, 1] for g in a.index]
    assert np.median(corrs) > 0.9


def test_weight_zero_is_uniform_walk():
    """weight=0 → all member weights equal (classic unweighted ES)."""
    rng = np.random.default_rng(3)
    genes = [f"G{i}" for i in range(200)]
    expr = pd.DataFrame(rng.normal(size=(200, 3)), index=genes, columns=list("abc"))
    z = S.zscore(expr)
    gs = {"s": list(rng.choice(genes, size=25, replace=False))}
    out = S.ssgsea_numpy(z, gs, weight=0.0, progress_every=0)
    assert np.isfinite(out.to_numpy()).all()


# --------------------------------------------------------------------------- #
# Preprocessing helpers
# --------------------------------------------------------------------------- #
def test_parse_expression_symbols_strips_ensembl_and_dedups():
    df = pd.DataFrame(
        [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]],
        index=["PR-1", "PR-2"],
        columns=["TSPAN6 (ENSG00000000003)", "DPM1 (ENSG00000000419)",
                 "TSPAN6 (ENSG00000999999)"],  # duplicate symbol
    )
    expr = S.parse_expression_symbols(df)
    assert list(expr.columns) == ["PR-1", "PR-2"]
    assert set(expr.index) == {"TSPAN6", "DPM1"}
    # TSPAN6 mean of cols 0 and 2 for sample PR-1 = mean(1, 3) = 2
    assert expr.loc["TSPAN6", "PR-1"] == pytest.approx(2.0)


def test_zscore_axis_and_zero_variance():
    expr = pd.DataFrame(
        {"s1": [1.0, 5.0, 2.0], "s2": [3.0, 5.0, 4.0], "s3": [5.0, 5.0, 6.0]},
        index=["g1", "g2", "g3"],
    )
    z = S.zscore(expr, axis="gene")          # g2 is constant -> dropped
    assert "g2" not in z.index and "g1" in z.index
    assert z.loc["g1"].mean() == pytest.approx(0.0, abs=1e-9)
    assert z.loc["g1"].std(ddof=1) == pytest.approx(1.0, abs=1e-9)
    zs = S.zscore(expr, axis="sample")
    assert zs.shape == (3, 3)


def test_prepare_sets_size_filters():
    gene_index = pd.Index([f"G{i}" for i in range(100)])
    sets = {
        "too_small": ["G0", "G1", "G2"],                     # < min_overlap
        "ok": [f"G{i}" for i in range(20)],
        "too_big_raw": [f"G{i}" for i in range(100)],        # raw size > max_size
    }
    names, flat, offs, sizes = S._prepare_sets(
        sets, gene_index, min_overlap=10, max_size=50)
    assert names == ["ok"]
    assert sizes.tolist() == [20]


# --------------------------------------------------------------------------- #
# GO name matching
# --------------------------------------------------------------------------- #
def test_msigdb_legacy_name():
    assert (S.msigdb_legacy_name("mitochondrial genome maintenance", prefix="GO_")
            == "GO_MITOCHONDRIAL_GENOME_MAINTENANCE")
    # punctuation / repeats collapse; case-insensitive
    assert (S.msigdb_legacy_name("T-cell  (alpha/beta) response", prefix="GO_")
            == "GO_T_CELL_ALPHA_BETA_RESPONSE")


def test_map_collection_to_columns_matching_and_collision():
    collection = {
        "mitochondrial genome maintenance": ["A", "B"],
        "single strand break repair": ["C", "D"],
        "nad binding": ["E"],           # collides with next after normalization
        "NAD  binding": ["F"],          # -> same GO_NAD_BINDING
        "not in targets": ["Z"],
    }
    targets = ["GO_MITOCHONDRIAL_GENOME_MAINTENANCE", "GO_SINGLE_STRAND_BREAK_REPAIR",
               "GO_NAD_BINDING", "GO_UNSEEN_TERM"]
    m = S.map_collection_to_columns(collection, targets, prefix="GO_", on_collision="union")
    assert set(m.gene_sets) == {"GO_MITOCHONDRIAL_GENOME_MAINTENANCE",
                                "GO_SINGLE_STRAND_BREAK_REPAIR", "GO_NAD_BINDING"}
    assert set(m.gene_sets["GO_NAD_BINDING"]) == {"E", "F"}   # union of collision
    assert m.unmatched_targets == ["GO_UNSEEN_TERM"]
    assert m.audit.shape[0] == 5


def test_run_ssgsea_dispatch():
    rng = np.random.default_rng(4)
    genes = [f"G{i}" for i in range(150)]
    expr = pd.DataFrame(rng.normal(size=(150, 3)), index=genes, columns=list("xyz"))
    z = S.zscore(expr)
    gs = {"s1": list(rng.choice(genes, 15, replace=False))}
    out = S.run_ssgsea(z, gs, method="numpy", progress_every=0)
    assert out.shape == (1, 3)
    with pytest.raises(ValueError):
        S.run_ssgsea(z, gs, method="bogus")
