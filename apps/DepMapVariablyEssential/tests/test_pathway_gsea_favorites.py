"""Tests for the pathway-GSEA-of-favourites work.

Covers (a) the shared gene-set assembly module ``modules/pathway_genesets`` and
its invariants (GO/Reactome/MitoCarta, the inline ``MitoCarta`` all-genes set,
Reactome Entrez→symbol mapping), (b) that ``run_ssgsea_gene_effect.build_gene_sets``
still delegates to the module byte-identically, and (c) the wiring of
``run_pathway_gsea_favorites_myeloid`` (favourite columns, size filters, prerank).

Data-dependent cases skip cleanly when ``data/raw`` (gene sets / DepMap header)
is absent, matching the rest of the suite.

Run from the repo root:  PYTHONPATH=. pytest apps/DepMapVariablyEssential/tests/test_pathway_gsea_favorites.py
"""
import numpy as np
import pandas as pd
import pytest

from shared_utils.python.config_loader import load_config
from shared_utils.python.geneset_loader import geneset_path
from apps.DepMapVariablyEssential.modules.pathway_genesets import (
    entrez_symbol_map,
    load_depmap_entrez_symbol_map,
    build_gsea_gene_sets,
    MITOCARTA_ALL_SET,
)
import apps.DepMapVariablyEssential.scripts.run_pathway_gsea_favorites_myeloid as favs
import apps.DepMapVariablyEssential.scripts.run_ssgsea_gene_effect as ssge

CFG = load_config()


def _require_data():
    """Skip unless the gene-set files and the DepMap Entrez→symbol header exist."""
    try:
        ok = all(geneset_path(k, CFG).is_file()
                 for k in ["HUMAN_GO_TABLE", "HUMAN_REACTOME_TABLE", "MITOCARTA_HUMAN_TSV"])
    except Exception:  # pragma: no cover - config edge
        ok = False
    if not ok:
        pytest.skip("gene-set files not available under data/raw/genesets")
    try:
        return load_depmap_entrez_symbol_map(cfg=CFG)
    except Exception as exc:  # pragma: no cover - data edge
        pytest.skip(f"DepMap gene-effect header not available: {exc}")


# --------------------------------------------------------------------------- #
# Pure (no data) tests
# --------------------------------------------------------------------------- #
def test_entrez_symbol_map_parses():
    m = entrez_symbol_map(["TP53 (7157)", "RARS2 (57038)", "no_entrez", "BAD (9606) "])
    assert m == {"7157": "TP53", "57038": "RARS2", "9606": "BAD"}


def test_favorites_constants_well_formed():
    assert set(favs.COLLECTIONS) == {"GO", "Reactome", "MitoCarta"}
    assert set(favs.FAVORITES) == {
        "POS:perline_cross_line_entropy",
        "PCAp:RPCA_CT_SF_N10_rank_mean",
        "PCAp:PCA_Cb0c_SF_N10_rank_mean",
    }
    for col in favs.FAVORITES.values():
        assert col.endswith("_score")
    # every collection has a size window; MitoCarta's keeps the ~1,136-gene inline set
    assert set(favs.SIZE_FILTERS) == set(favs.COLLECTIONS)
    lo, hi = favs.SIZE_FILTERS["MitoCarta"]
    assert lo <= 5 and hi >= 1136


def test_run_prerank_columns_and_direction():
    s = pd.Series(np.linspace(1.0, 0.0, 400), index=[f"G{i}" for i in range(400)])
    gs = {"top": [f"G{i}" for i in range(0, 80, 2)], "bottom": [f"G{i}" for i in range(320, 400)]}
    r = favs.run_prerank(s, gs, permutations=50, min_size=1, max_size=1000, threads=2)
    assert {"Term", "NES", "FDR q-val", "Lead_genes"} <= set(r.columns)
    assert set(r["Term"]) == {"top", "bottom"}
    nes = r.set_index("Term")["NES"].astype(float)
    assert nes["top"] > 0 > nes["bottom"]   # 'top' set concentrates among high scores


# --------------------------------------------------------------------------- #
# Data-dependent tests
# --------------------------------------------------------------------------- #
def test_build_gene_sets_invariants():
    ent2sym = _require_data()
    gs, meta = build_gsea_gene_sets(ent2sym, cfg=CFG)
    counts = meta["collection"].value_counts().to_dict()
    assert counts["GO"] > 10_000
    assert counts["Reactome"] > 1_000
    assert counts["MitoCarta"] >= 100

    # inline all-genes set present, ~1,136 genes, tagged MitoCarta_all
    assert MITOCARTA_ALL_SET in gs
    assert 1_000 <= len(gs[MITOCARTA_ALL_SET]) <= 1_300
    assert meta.set_index("gene_set").loc[MITOCARTA_ALL_SET, "source"] == "MitoCarta_all"

    # Reactome mapped to symbols (mostly non-empty; symbols, not Entrez ids)
    reac = list(meta[meta.collection == "Reactome"]["gene_set"])
    nonempty = [k for k in reac if gs[k]]
    assert len(nonempty) > 0.8 * len(reac)
    assert not gs[nonempty[0]][0].isdigit()


def test_ssgsea_wrapper_delegates_identically():
    ent2sym = _require_data()
    gs_mod, _ = build_gsea_gene_sets(ent2sym, cfg=CFG)
    gs_script, meta_script = ssge.build_gene_sets(ent2sym)
    assert gs_mod.keys() == gs_script.keys()
    assert all(gs_mod[k] == gs_script[k] for k in gs_mod)
    # the ssGSEA wrapper preserves its historical 4-column meta (no 'collection')
    assert list(meta_script.columns) == ["gene_set", "source", "name", "n_genes"]
