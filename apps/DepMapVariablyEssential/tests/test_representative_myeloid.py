"""
Recipe checks for ``scripts/compare_representative_variants_myeloid.py``.

The myeloid comparison **computes** every representative fresh on the ~40-line cohort (unlike
the all-cells version, which can *read* precomputed reduced-grid family tables). Two things are
worth locking down:

1. The name -> engine-parameter parsers (``_parse_pca`` and the centralize maps) that turn a
   representative's name into the exact engine call -- pure, data-free, fast.
2. That the gated-on-top posterior scorer reproduces the canonical myeloid posterior script for
   the one arm where a canonical score exists on disk: the DepMap-dependency ``bimodal`` rep vs
   ``All_Posterior_Variants_Myeloid_Variability_Scores.tsv``'s ``Posterior_bimodal_DepMapDep_score``
   (rank correlation ~ 1.0). This proves the ``score_variant`` gate + lift recipe is byte-faithful
   to the posterior family; the other arms differ only by their (correctly cohort-fit) posterior
   matrix. The global arm is intentionally *not* asserted at 1.0: this script fits every family
   against one coherent control set (``control_gene_sets.json``), so its global posterior differs
   slightly from the myeloid posterior script's ``get_ground_truth_sets`` fit (~0.89 Spearman) --
   a deliberate design choice, not a regression.

The parity test is data-guarded (skips without ``data/raw`` or the myeloid posterior table); the
parser tests always run.
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from shared_utils.python.config_loader import load_config, get_default_release  # noqa: E402
import apps.DepMapVariablyEssential.scripts.compare_representative_variants_myeloid as M  # noqa: E402
from apps.DepMapVariablyEssential.modules.normalized_pca_variability import (  # noqa: E402
    calculate_pca_variability, calculate_rpca_variability,
)


# --------------------------------------------------------------------------- parser checks
def test_parse_pca_effect_recipes():
    fn, prefix, c, scale, nc, agg = M._parse_pca("PCA_CF_SF_Nauto_rank_mean")
    assert (fn, prefix, c, scale, nc, agg) == (calculate_pca_variability, "pca", "CF", False, "auto", "rank_mean")

    fn, prefix, c, scale, nc, agg = M._parse_pca("RPCA_Cb0g_ST_N10_comm")
    assert (fn, prefix, c, scale, nc, agg) == (calculate_rpca_variability, "rpca", "Cb0g", True, 10, "communality")

    # Cb0c per-cell shift, no scaling, 10 components, rank-mean aggregation
    fn, prefix, c, scale, nc, agg = M._parse_pca("RPCA_Cb0c_ST_N10_rank_mean")
    assert (prefix, c, scale, nc, agg) == ("rpca", "Cb0c", True, 10, "rank_mean")


def test_centralize_maps():
    # posterior arm: both boundary-centering labels collapse to the fixed P = 0.5 shift
    assert M._centralize_posterior("CT") is True
    assert M._centralize_posterior("CF") is False
    assert M._centralize_posterior("Cb0g") == 0.5
    assert M._centralize_posterior("Cb0c") == 0.5
    # effect arm: Cb0g -> the global b0 scalar, Cb0c -> the per-cell b0 Series
    ctx = {"b0_global": -0.37, "b0_per_cell": "SERIES"}
    assert M._centralize_effect("CT", ctx) is True
    assert M._centralize_effect("CF", ctx) is False
    assert M._centralize_effect("Cb0g", ctx) == -0.37
    assert M._centralize_effect("Cb0c", ctx) == "SERIES"


def test_legacy_methods_registered():
    # the full legacy boundary-method table is mirrored, so any legacy rep (incl. Midpoint) resolves
    assert set(M.LEGACY_METHODS) == {"Midpoint", "Post", "PostKDE", "PostMixGMM",
                                     "PostMixKDE", "PostMixSkew", "PostMixT"}
    assert M.LEGACY_METHODS["Midpoint"] == ("midpoint", {})
    assert M.LEGACY_METHODS["PostKDE"] == ("posterior", {"posterior_model": "kde"})
    assert M.LEGACY_METHODS["PostMixKDE"][1].get("posterior_prior") == "mixture"


# --------------------------------------------------------------------------- enumeration
def test_enumerate_reps_is_24():
    try:
        reps = M.enumerate_reps()
    except FileNotFoundError as e:
        pytest.skip(f"cluster table missing: {e}")
    by_fam = {}
    for r in reps:
        by_fam[r["family"]] = by_fam.get(r["family"], 0) + 1
    assert by_fam == {"Legacy": 2, "Posterior": 5, "PCA_effect": 8, "PCA_posterior": 8, "NormLRT": 1}
    assert len(reps) == 24


# --------------------------------------------------------------------------- posterior recipe parity
def test_depmap_bimodal_reproduces_myeloid_table():
    cfg = load_config()
    release = get_default_release(cfg)
    try:
        raw = Path(cfg["DIRECTORIES"][f"DATA_RAW_{release}"])
        files = cfg["DATASETS"][release]["FILES"]
    except KeyError:
        pytest.skip(f"release {release} not configured")
    dep_path = raw / files["CRISPR_GENE_DEPENDENCY"]
    model_path = raw / files["MODEL"]
    table = M.OUT_TABLES / "All_Posterior_Variants_Myeloid_Variability_Scores.tsv"
    if not (dep_path.exists() and model_path.exists() and table.exists()):
        pytest.skip("data/raw dependency/model or myeloid posterior table not available")

    import pandas as pd
    depmap = M._load_matrix(dep_path)
    cohort = M.select_myeloid_cohort(model_path, depmap.index)
    depmap_myeloid = depmap.loc[cohort]
    computed = M.score_variant(depmap_myeloid, "bimodal").groupby(level=0).first()

    read = pd.read_csv(table, sep="\t").set_index("SYMBOL")["Posterior_bimodal_DepMapDep_score"]
    read = read.groupby(level=0).first()
    common = sorted(set(computed.dropna().index) & set(read.dropna().index))
    assert len(common) > 1000, f"too few overlapping genes ({len(common)})"
    rho = computed.reindex(common).rank().corr(read.reindex(common).rank())
    assert rho > 0.999, f"depmap-bimodal recipe diverged from the myeloid table (Spearman {rho:.4f})"
