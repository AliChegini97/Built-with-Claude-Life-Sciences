"""Tests for :mod:`shared_utils.python.geneset_loader`.

Two tiers:

* **Unit** tests build tiny synthetic files on disk and exercise the parsing
  logic — they have no dependency on ``data/raw`` and always run.
* **Integration** tests run the real registered files through the loaders and
  are ``skip``-ped when the (gitignored) ``data/raw/genesets`` files are absent,
  e.g. in a fresh git worktree.

Run from the repo root with ``PYTHONPATH=. pytest shared_utils/python/tests/``.
"""
from __future__ import annotations

import textwrap

import pytest

from shared_utils.python import geneset_loader as gl
from shared_utils.python.config_loader import load_config


# --------------------------------------------------------------------------- #
# Unit tests — synthetic fixtures, no data/raw dependency
# --------------------------------------------------------------------------- #
def test_split_genes_strips_dedupes_and_drops_blanks():
    assert gl._split_genes("A, B ,C,, A") == frozenset({"A", "B", "C"})
    assert gl._split_genes("") == frozenset()
    assert gl._split_genes(None) == frozenset()
    assert gl._split_genes("X;Y", sep=";") == frozenset({"X", "Y"})


def test_parse_gmt_id_baderlab_and_plain():
    # Bader/MSigDB 3-part NAME%SOURCE%NATIVE_ID
    assert gl._parse_gmt_id("HALLMARK_P53%MSIGDBHALLMARK%HALLMARK_P53", True) == (
        "HALLMARK_P53", "HALLMARK_P53", "MSIGDBHALLMARK")
    assert gl._parse_gmt_id("apoptosis%GOBP%GO:0006915", True) == (
        "apoptosis", "GO:0006915", "GOBP")
    # Not the 3-part shape -> whole string is the name
    assert gl._parse_gmt_id("LSCp", True) == ("LSCp", "LSCp", "")
    # Parsing disabled -> never split even if it looks like Bader
    assert gl._parse_gmt_id("a%b%c", False) == ("a%b%c", "a%b%c", "")


def test_load_geneset_table_three_columns(tmp_path):
    p = tmp_path / "go.tsv"
    p.write_text("ID\tgene_set\tDescription\n"
                 "GO:0000002\tPARP1, SLC25A4, DNA2\tmitochondrial genome maintenance\n"
                 "GO:0000009\tALG3\talpha-1,6-mannosyltransferase\n")
    coll = gl.load_geneset_table(p, id_type="symbol", source="GO", species="human",
                                 collection="HUMAN_GO_TABLE")
    assert len(coll) == 2
    gs = coll["GO:0000002"]
    assert gs.genes == frozenset({"PARP1", "SLC25A4", "DNA2"})
    assert gs.name == "mitochondrial genome maintenance"  # Description used as name
    assert gs.native_id == "GO:0000002"
    assert gs.source == "GO" and gs.id_type == "symbol" and gs.species == "human"
    assert gs.key == "HUMAN_GO_TABLE::GO:0000002"


def test_load_geneset_table_two_columns_uses_id_as_name(tmp_path):
    p = tmp_path / "custom.tsv"
    p.write_text("ID\tgene_set\nEPPERT_CE_HSC_LSC\tABCB1, ADGRG6, ALCAM\n")
    coll = gl.load_geneset_table(p, id_type="symbol", source="Custom")
    gs = coll[0]
    assert gs.name == "EPPERT_CE_HSC_LSC"        # no Description -> name == id
    assert gs.description == ""
    assert gs.genes == frozenset({"ABCB1", "ADGRG6", "ALCAM"})


def test_load_geneset_table_missing_columns_raises(tmp_path):
    p = tmp_path / "bad.tsv"
    p.write_text("foo\tbar\n1\t2\n")
    with pytest.raises(ValueError, match="gene_set"):
        gl.load_geneset_table(p)


def test_load_gmt_trailing_tab_and_empty_sets(tmp_path):
    # Line 1: Bader id + trailing tab (empty final field must be dropped).
    # Line 2: only name+desc, no genes -> a legitimate size-0 set.
    # Line 3: blank line -> skipped.
    p = tmp_path / "x.gmt"
    p.write_text("NAME_A%GOBP%GO:1\tdescription A\tG1\tG2\tG2\t\n"
                 "NAME_B%REACTOME%R-1\tdescription B\n"
                 "\n")
    coll = gl.load_gmt(p, id_type="symbol", collection="C")
    assert len(coll) == 2
    a = coll["NAME_A%GOBP%GO:1"]
    assert a.genes == frozenset({"G1", "G2"})     # trailing empty + dup dropped
    assert a.name == "NAME_A" and a.native_id == "GO:1" and a.source == "GOBP"
    assert coll["NAME_B%REACTOME%R-1"].size == 0  # empty set preserved


def test_load_gmt_plain_names_no_parsing(tmp_path):
    p = tmp_path / "lsc.gmt"
    p.write_text("LSCp\tLSCp\tCOL24A1\tBTBD3\n")
    coll = gl.load_gmt(p, id_type="symbol", source="AML_LSC",
                       parse_baderlab_ids=False)
    gs = coll[0]
    assert gs.name == "LSCp" and gs.source == "AML_LSC"
    assert gs.genes == frozenset({"COL24A1", "BTBD3"})


# A synthetic MitoCarta-shaped table (only the columns the loader needs).
_MITO_TSV = textwrap.dedent("""\
    Symbol\tMitoCarta3.0_SubMitoLocalization\tMitoCarta3.0_MitoPathways
    CYC1\tMIM\tOXPHOS > Complex III > CIII subunits | OXPHOS > OXPHOS subunits
    SDHB\tMIM\tOXPHOS > Complex II > CII subunits | OXPHOS > OXPHOS subunits
    ABCB7\tMatrix\t0
    """)


def test_load_mitocarta_tsv_rollup_and_groupings(tmp_path):
    p = tmp_path / "mito.tsv"
    p.write_text(_MITO_TSV)
    coll = gl.load_mitocarta_tsv(p, species="human", rollup=True,
                                 collection="MITOCARTA_HUMAN_TSV")
    d = {gs.id: gs.genes for gs in coll}

    # whole-list set: every Symbol, incl. the pathway-less ABCB7
    assert d["MitoCarta3.0"] == frozenset({"CYC1", "SDHB", "ABCB7"})
    # sub-localization sets
    assert d["SubMitoLocalization: MIM"] == frozenset({"CYC1", "SDHB"})
    assert d["SubMitoLocalization: Matrix"] == frozenset({"ABCB7"})
    # rollup: ancestor "OXPHOS" accumulates all descendants
    assert d["OXPHOS"] == frozenset({"CYC1", "SDHB"})
    assert d["OXPHOS > Complex III"] == frozenset({"CYC1"})
    assert d["OXPHOS > Complex III > CIII subunits"] == frozenset({"CYC1"})
    # "0" sentinel produced no pathway set
    assert not any("ABCB7" in gs.genes for gs in coll
                   if gs.metadata.get("grouping") == "mitopathways")


def test_load_mitocarta_tsv_leaf_only(tmp_path):
    p = tmp_path / "mito.tsv"
    p.write_text(_MITO_TSV)
    coll = gl.load_mitocarta_tsv(p, species="human", rollup=False,
                                 groupings=("mitopathways",))
    ids = {gs.id for gs in coll}
    # leaf-only: no bare ancestor "OXPHOS" node
    assert "OXPHOS" not in ids
    assert "OXPHOS > Complex III > CIII subunits" in ids


def test_collection_to_dict_keys_and_collision_warning(caplog):
    a = gl.GeneSet(id="P1", name="n", genes=frozenset({"A"}), collection="C1")
    b = gl.GeneSet(id="P1", name="n", genes=frozenset({"B"}), collection="C2")
    coll = gl.GeneSetCollection([a, b])
    # qualified keys never collide
    q = coll.to_dict(key="qualified")
    assert set(q) == {"C1::P1", "C2::P1"}
    assert q["C1::P1"] == ["A"]
    # raw-id keys collide -> later wins + a warning is logged
    import logging
    with caplog.at_level(logging.WARNING):
        d = coll.to_dict(key="id")
    assert d == {"P1": ["B"]}
    assert any("collision" in r.message.lower() for r in caplog.records)


def test_collection_subset_filter_dedupe_merge():
    g1 = gl.GeneSet(id="a", name="a", genes=frozenset({"X", "Y"}),
                    source="GO", species="human", id_type="symbol")
    g2 = gl.GeneSet(id="b", name="b", genes=frozenset({"Z"}),
                    source="KEGG", species="human", id_type="entrez")
    g3 = gl.GeneSet(id="c", name="c", genes=frozenset({"X", "Y"}),
                    source="GO", species="mouse", id_type="symbol")
    coll = gl.GeneSetCollection([g1, g2, g3])

    assert coll.sources == ["GO", "KEGG"]
    assert {gs.id for gs in coll.subset(source="GO")} == {"a", "c"}
    assert {gs.id for gs in coll.subset(species="human", id_type="symbol")} == {"a"}
    assert {gs.id for gs in coll.subset(source=["GO", "KEGG"], species="human")} == {"a", "b"}
    # size filter
    assert {gs.id for gs in coll.filter(min_size=2)} == {"a", "c"}
    assert {gs.id for gs in coll.filter(max_size=1)} == {"b"}
    # dedupe drops g3 (same id_type + identical genes as g1)
    assert len(coll.dedupe()) == 2
    # merge concatenates
    assert len(coll.merge(gl.GeneSetCollection([g1]))) == 4


def test_collection_to_frame_and_gmt_roundtrip(tmp_path):
    g = gl.GeneSet(id="a", name="Set A", genes=frozenset({"X", "Y"}),
                   description="desc", source="GO", id_type="symbol",
                   collection="C")
    coll = gl.GeneSetCollection([g])

    long = coll.to_frame(explode=True)
    assert list(long["gene"]) == ["X", "Y"] and len(long) == 2
    wide = coll.to_frame(explode=False)
    assert wide.loc[0, "genes"] == ["X", "Y"] and wide.loc[0, "size"] == 2

    out = coll.to_gmt(tmp_path / "out.gmt")
    reloaded = gl.load_gmt(out, id_type="symbol", parse_baderlab_ids=False)
    assert reloaded[0].id == "C::a"                      # first col is the key
    assert reloaded[0].genes == frozenset({"X", "Y"})


def test_empty_collection_to_frame_has_columns():
    df = gl.GeneSetCollection([]).to_frame(explode=True)
    assert "gene" in df.columns and len(df) == 0


def test_load_geneset_table_na_description_falls_back_to_id(tmp_path):
    # The tabular files use the literal token "NA" as a missing-description
    # sentinel; it must not become the set name (that would collapse name-keyed
    # dicts). See the regression this guards.
    p = tmp_path / "go.tsv"
    p.write_text("ID\tgene_set\tDescription\n"
                 "GO:0000003\tA, B\tNA\n"
                 "GO:0000009\tC\treproduction real name\n")
    coll = gl.load_geneset_table(p, id_type="symbol", source="GO")
    na_set = coll["GO:0000003"]
    assert na_set.name == "GO:0000003"     # NA sentinel -> fall back to accession id
    assert na_set.description == ""
    assert coll["GO:0000009"].name == "reproduction real name"
    # name-keyed dict must not collapse both rows under a single "NA" key
    assert set(coll.to_dict(key="name")) == {"GO:0000003", "reproduction real name"}


def test_to_frame_explode_preserves_empty_sets():
    coll = gl.GeneSetCollection([
        gl.GeneSet(id="E", name="E", genes=frozenset()),
        gl.GeneSet(id="F", name="F", genes=frozenset({"X"})),
    ])
    ex = coll.to_frame(explode=True)
    # empty set is preserved as one gene=None row; distinct set_id == len(collection)
    assert set(ex["set_id"]) == {"E", "F"}
    assert ex["set_id"].nunique() == len(coll)
    e_rows = ex[ex["set_id"] == "E"]
    assert len(e_rows) == 1 and e_rows["gene"].isna().all()


def test_summary_median_even_count_and_empty_collection():
    coll = gl.GeneSetCollection([
        gl.GeneSet(id=str(i), name=str(i),
                   genes=frozenset(f"g{j}" for j in range(n)),
                   source="S", species="human", id_type="symbol", collection="C")
        for i, n in enumerate((1, 2, 3, 4))
    ])
    s = coll.summary()
    assert s.loc[0, "median_size"] == 2.5   # true median of [1,2,3,4], not 3
    # empty collection -> well-formed empty frame, not a KeyError crash
    empty = gl.GeneSetCollection([]).summary()
    assert len(empty) == 0 and "median_size" in empty.columns


def test_load_all_rejects_unknown_override():
    # A misspelled/unknown override is a programming error and must raise rather
    # than silently warn-skipping every collection (needs only the registry).
    with pytest.raises(TypeError, match="not accepted by any"):
        gl.load_all(keys=list(gl.GENESET_REGISTRY), definitely_not_a_kwarg=1)


# --------------------------------------------------------------------------- #
# Integration tests — real registered files (skip if data/raw absent)
# --------------------------------------------------------------------------- #
def _has_genesets() -> bool:
    try:
        keys = gl.available_genesets()
    except KeyError:
        return False
    return bool(keys) and all(gl.geneset_path(k).is_file() for k in keys)


requires_data = pytest.mark.skipif(
    not _has_genesets(),
    reason="data/raw/genesets files absent (gitignored; empty in a fresh worktree)")


def test_registry_matches_config_files_exactly():
    """Every registry key is registered in config, and vice-versa (no drift)."""
    cfg = load_config()
    config_keys = set(cfg["DATASETS"]["GENESETS"]["FILES"])
    registry_keys = set(gl.GENESET_REGISTRY)
    assert registry_keys == config_keys, (
        f"registry-only={registry_keys - config_keys}, "
        f"config-only={config_keys - registry_keys}")


@requires_data
def test_available_genesets_lists_all():
    assert len(gl.available_genesets()) == len(gl.GENESET_REGISTRY)


@requires_data
@pytest.mark.parametrize("key", list(gl.GENESET_REGISTRY))
def test_each_registered_file_loads_with_expected_provenance(key):
    coll = gl.load_geneset(key)
    assert len(coll) > 0
    spec = gl.GENESET_REGISTRY[key]["kwargs"]
    for gs in coll:
        assert gs.collection == key
        assert gs.species == spec["species"]
        if "id_type" in spec:
            assert gs.id_type == spec["id_type"]


@requires_data
def test_mitocarta_tsv_rollup_reproduces_xls_ontology():
    """The TSV MitoPathways rollup must exactly equal the official .xls sheet C."""
    tsv = {gs.id: gs.genes for gs in
           gl.load_geneset("MITOCARTA_HUMAN_TSV", groupings=("mitopathways",))}
    xls = {gs.id: gs.genes for gs in gl.load_geneset("MITOCARTA_HUMAN_XLS")}
    assert set(tsv) == set(xls)
    mismatches = {h for h in xls if tsv[h] != xls[h]}
    assert not mismatches, f"{len(mismatches)} pathway gene-set mismatches"


@requires_data
def test_mitocarta_rollup_parent_superset_of_children():
    coll = gl.load_geneset("MITOCARTA_HUMAN_TSV", groupings=("mitopathways",))
    by_id = {gs.id: gs.genes for gs in coll}
    for hier, genes in by_id.items():
        if " > " in hier:
            parent = hier.rsplit(" > ", 1)[0]
            assert genes <= by_id[parent], f"{hier} not subset of {parent}"


@requires_data
def test_bader_gmt_has_no_blank_gene_tokens():
    """The trailing-tab quirk must not leak empty gene tokens into any set."""
    coll = gl.load_geneset("HUMAN_EM_GOBP_ALLPATHWAYS_NOIEA")
    assert len(coll) > 10000
    assert all("" not in gs.genes for gs in coll)


@requires_data
def test_load_all_unified_is_provenance_tagged():
    coll = gl.load_all()
    assert len(coll) > 100_000
    # both species and several sources present, all sets carry a collection tag
    assert set(coll.species) == {"human", "mouse"}
    assert {"GO", "KEGG", "Reactome", "MitoCarta3.0"} <= set(coll.sources)
    assert all(gs.collection for gs in coll)
    # subset round-trips
    human = coll.subset(species="human")
    assert 0 < len(human) < len(coll)
    assert human.species == ["human"]


@requires_data
def test_load_all_species_and_source_filters():
    mouse_go = gl.load_all(species="mouse", sources="GO")
    assert len(mouse_go) > 0
    assert all(gs.species == "mouse" and gs.source == "GO" for gs in mouse_go)


@requires_data
def test_load_all_override_routes_without_dropping_collections():
    # rollup= is only a MitoCarta-TSV kwarg; routing it must not warn-skip the
    # other 18 collections (the regression this guards silently dropped them).
    full = {gs.collection for gs in gl.load_all()}
    routed = {gs.collection for gs in gl.load_all(rollup=False)}
    assert routed == full
    assert len(routed) == len(gl.available_genesets())


@requires_data
def test_tabular_files_have_no_na_named_sets():
    """Regression: the real GO/Reactome tables must not surface 'NA'-named sets."""
    for key in ("HUMAN_GO_TABLE", "HUMAN_REACTOME_TABLE", "MOUSE_GO_TABLE"):
        coll = gl.load_geneset(key)
        assert not any(gs.name.upper() == "NA" for gs in coll)
        # and the name-keyed dict keeps (almost) every set distinct
        assert len(coll.to_dict(key="name")) >= 0.95 * len(coll)
