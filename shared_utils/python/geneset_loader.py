"""Unified loader for the project's gene-set collections (``DATASETS.GENESETS``).

The ``GeneSets`` dataset bundles several *structurally different* gene-set file
formats (GO/pathway tabular tables, Bader-Lab / MSigDB-style ``.gmt`` files, the
AML leukemic-stem-cell ``.gmt``, and the MitoCarta3.0 flat ``.tsv`` and
multi-sheet ``.xls``). Each format is parsed by its **own** structure-specific
function; every function returns the *same* unified representation so downstream
GSEA / enrichment code can treat all collections identically.

Unified representation
----------------------
* :class:`GeneSet`             – one gene set (id, name, genes, provenance).
* :class:`GeneSetCollection`   – an ordered bag of :class:`GeneSet` with
  conversion helpers (``to_dict`` for GSEA, ``to_frame`` for tidy analysis,
  ``to_gmt`` to re-export) and ``filter`` / ``subset`` / ``merge`` / ``dedupe``.

Structure-specific loaders
--------------------------
* :func:`load_geneset_table`   – 2-/3-column ``ID / gene_set[/Description]`` TSVs.
* :func:`load_gmt`             – GMT (``name<TAB>desc<TAB>gene<TAB>gene…``).
* :func:`load_mitocarta_tsv`   – MitoCarta3.0 flat inventory → pathway /
  sub-localization / whole-list gene sets.
* :func:`load_mitocarta_xls`   – MitoCarta3.0 "C MitoPathways" ontology sheet.

Config-driven entry points
---------------------------
* :data:`GENESET_REGISTRY`     – maps each ``DATASETS.GENESETS.FILES`` key to its
  loader + parameters (species, source, id-type).
* :func:`load_geneset`         – load one registered file by its config key.
* :func:`load_all`             – load every registered file and return one merged,
  provenance-tagged :class:`GeneSetCollection` (the "unified result").

All paths are resolved through :mod:`shared_utils.python.config_loader`; nothing
is hardcoded. Run from the repo root with ``PYTHONPATH=.``.
"""
from __future__ import annotations

import inspect
import logging
import statistics
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Iterable, Iterator, Sequence

from shared_utils.python.config_loader import load_config

if TYPE_CHECKING:  # avoid importing pandas at module import time for cheap callers
    import pandas as pd

logger = logging.getLogger(__name__)

#: Description-column tokens (case-insensitive) that mean "no description". The
#: tabular gene-set files use the literal string ``NA`` as their missing-value
#: sentinel; because gene lists are read with ``keep_default_na=False`` (so a
#: gene literally named ``NA`` would survive), these must be normalised by hand.
_MISSING_DESC_TOKENS = frozenset({"", "NA", "N/A", "NAN", "NULL", "NONE"})

__all__ = [
    "GeneSet",
    "GeneSetCollection",
    "load_geneset_table",
    "load_gmt",
    "load_mitocarta_tsv",
    "load_mitocarta_xls",
    "GENESET_REGISTRY",
    "available_genesets",
    "geneset_path",
    "load_geneset",
    "load_all",
]

# Recognised gene identifier namespaces (free-form; used only as provenance tags).
ID_TYPES = ("symbol", "entrez", "ensembl", "uniprot", "mixed", "unknown")


# --------------------------------------------------------------------------- #
# Unified representation
# --------------------------------------------------------------------------- #
@dataclass
class GeneSet:
    """A single gene set plus its provenance.

    ``genes`` is a :class:`frozenset` (deduplicated, unordered). The remaining
    fields are provenance so heterogeneous sets can coexist in one collection:
    ``source`` names the biological resource (GO, KEGG, Reactome, WikiPathways,
    BaderLab, MitoCarta3.0, AML_LSC, Custom…), ``collection`` is the config
    ``FILES`` key the set was loaded from, ``id_type`` the gene identifier
    namespace, and ``native_id`` the resource-native accession when available.
    """

    id: str
    name: str
    genes: frozenset[str]
    description: str = ""
    source: str = ""
    id_type: str = "unknown"
    species: str = ""
    collection: str = ""
    native_id: str = ""
    metadata: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not isinstance(self.genes, frozenset):
            self.genes = frozenset(self.genes)

    @property
    def size(self) -> int:
        return len(self.genes)

    def __len__(self) -> int:
        return len(self.genes)

    @property
    def key(self) -> str:
        """Collision-resistant identifier: ``"<collection>::<id>"``."""
        return f"{self.collection}::{self.id}" if self.collection else self.id


class GeneSetCollection:
    """An ordered collection of :class:`GeneSet` with conversion helpers.

    This is the unified result type returned by every loader and by
    :func:`load_all`. It is intentionally thin: iterate it, index it by set id,
    or convert it to the shape your GSEA / enrichment tool wants.
    """

    def __init__(self, sets: Iterable[GeneSet] = ()):
        self.sets: list[GeneSet] = list(sets)

    # -- container protocol -------------------------------------------------- #
    def __len__(self) -> int:
        return len(self.sets)

    def __iter__(self) -> Iterator[GeneSet]:
        return iter(self.sets)

    def __getitem__(self, item):
        if isinstance(item, int):
            return self.sets[item]
        for gs in self.sets:  # lookup by id (first match)
            if gs.id == item:
                return gs
        raise KeyError(item)

    def __add__(self, other: "GeneSetCollection") -> "GeneSetCollection":
        return GeneSetCollection([*self.sets, *other.sets])

    def __repr__(self) -> str:
        n_src = len({gs.source for gs in self.sets})
        return f"GeneSetCollection({len(self.sets)} sets, {n_src} source(s))"

    # -- provenance summaries ------------------------------------------------ #
    @property
    def sources(self) -> list[str]:
        return sorted({gs.source for gs in self.sets})

    @property
    def species(self) -> list[str]:
        return sorted({gs.species for gs in self.sets if gs.species})

    # -- selection ----------------------------------------------------------- #
    def subset(self, *, source=None, species=None, id_type=None,
               collection=None) -> "GeneSetCollection":
        """Return a new collection keeping only sets matching the given filters.

        Each filter accepts a single value or an iterable of accepted values;
        ``None`` means "don't filter on this field".
        """
        def _match(value, allowed):
            if allowed is None:
                return True
            if isinstance(allowed, (str, bytes)):
                return value == allowed
            return value in set(allowed)

        return GeneSetCollection(
            gs for gs in self.sets
            if _match(gs.source, source)
            and _match(gs.species, species)
            and _match(gs.id_type, id_type)
            and _match(gs.collection, collection)
        )

    def filter(self, *, min_size: int = 1, max_size: int | None = None) -> "GeneSetCollection":
        """Return a new collection keeping sets with ``min_size <= size <= max_size``."""
        return GeneSetCollection(
            gs for gs in self.sets
            if gs.size >= min_size and (max_size is None or gs.size <= max_size)
        )

    def dedupe(self) -> "GeneSetCollection":
        """Drop duplicate sets (same ``id_type`` **and** identical gene membership).

        Keeps the first occurrence; useful after :func:`load_all`, where the
        MitoCarta ``.tsv`` and ``.xls`` describe overlapping MitoPathways.
        """
        seen: set[tuple[str, frozenset[str]]] = set()
        kept: list[GeneSet] = []
        for gs in self.sets:
            sig = (gs.id_type, gs.genes)
            if sig in seen:
                continue
            seen.add(sig)
            kept.append(gs)
        return GeneSetCollection(kept)

    def merge(self, *others: "GeneSetCollection") -> "GeneSetCollection":
        out = list(self.sets)
        for o in others:
            out.extend(o.sets)
        return GeneSetCollection(out)

    # -- conversions --------------------------------------------------------- #
    def to_dict(self, *, key: str = "qualified") -> dict[str, list[str]]:
        """Return ``{set_key: sorted(genes)}`` — the classic GSEA input shape.

        ``key`` selects the dictionary key:
        ``"qualified"`` (default) → ``"<collection>::<id>"`` (collision-free),
        ``"id"`` → the raw set id, ``"name"`` → the human-readable name.
        On a key collision the later set wins and a warning is logged (use the
        default ``"qualified"`` to avoid this).
        """
        if key not in ("qualified", "id", "name"):
            raise ValueError(f"key must be 'qualified', 'id', or 'name'; got {key!r}")
        out: dict[str, list[str]] = {}
        collisions = 0
        for gs in self.sets:
            k = gs.key if key == "qualified" else (gs.id if key == "id" else gs.name)
            if k in out:
                collisions += 1
            out[k] = sorted(gs.genes)
        if collisions:
            logger.warning(
                "to_dict(key=%r): %d key collision(s); later sets overwrote earlier "
                "ones. Use key='qualified' for collision-free keys.", key, collisions)
        return out

    def to_frame(self, *, explode: bool = True) -> "pd.DataFrame":
        """Return a tidy :class:`pandas.DataFrame`.

        With ``explode=True`` (default) there is one row per (set, gene); with
        ``explode=False`` one row per set and ``genes`` holds a sorted list.
        Empty (size-0) sets are preserved in both modes: under ``explode=True``
        they contribute a single row with ``gene=None`` so the exploded frame's
        distinct ``set_id`` count still equals ``len(collection)``.
        """
        import pandas as pd

        records = []
        for gs in self.sets:
            base = dict(
                set_id=gs.id, set_name=gs.name, source=gs.source,
                id_type=gs.id_type, species=gs.species, collection=gs.collection,
                native_id=gs.native_id, size=gs.size,
            )
            if explode:
                if gs.genes:
                    for gene in sorted(gs.genes):
                        records.append({**base, "gene": gene})
                else:  # keep empty sets in the inventory rather than dropping them
                    records.append({**base, "gene": None})
            else:
                records.append({**base, "genes": sorted(gs.genes)})
        columns = list((records[0] if records else {}).keys()) or (
            ["set_id", "set_name", "source", "id_type", "species", "collection",
             "native_id", "size", "gene" if explode else "genes"])
        return pd.DataFrame.from_records(records, columns=columns)

    def to_gmt(self, path: str | Path, *, use_name: bool = False) -> Path:
        """Write the collection to a standard ``.gmt`` file and return its path.

        The first GMT column is the set ``key`` (``"<collection>::<id>"``) unless
        ``use_name`` is set; the second is the description (falling back to the
        set name).
        """
        path = Path(path)
        with path.open("w", encoding="utf-8") as fh:
            for gs in self.sets:
                first = gs.name if use_name else gs.key
                desc = gs.description or gs.name
                fh.write("\t".join([first, desc, *sorted(gs.genes)]) + "\n")
        return path

    def summary(self) -> "pd.DataFrame":
        """Per-(collection, source, species) counts of sets and unique genes."""
        import pandas as pd

        rows = []
        keyfn = lambda gs: (gs.collection, gs.source, gs.species, gs.id_type)
        buckets: dict[tuple, list[GeneSet]] = {}
        for gs in self.sets:
            buckets.setdefault(keyfn(gs), []).append(gs)
        for (coll, src, sp, idt), members in buckets.items():
            genes: set[str] = set()
            for gs in members:
                genes |= gs.genes
            sizes = [gs.size for gs in members]
            rows.append(dict(
                collection=coll, source=src, species=sp, id_type=idt,
                n_sets=len(members), n_unique_genes=len(genes),
                min_size=min(sizes), median_size=statistics.median(sizes),
                max_size=max(sizes),
            ))
        columns = ["collection", "source", "species", "id_type", "n_sets",
                   "n_unique_genes", "min_size", "median_size", "max_size"]
        if not rows:  # empty collection: keep a well-formed, empty frame
            return pd.DataFrame(columns=columns)
        return pd.DataFrame(rows, columns=columns).sort_values(
            ["species", "source", "collection"]).reset_index(drop=True)


# --------------------------------------------------------------------------- #
# Small parsing helpers
# --------------------------------------------------------------------------- #
def _split_genes(raw: str | None, sep: str = ",") -> frozenset[str]:
    """Split a delimited gene string, stripping whitespace and dropping blanks."""
    if raw is None:
        return frozenset()
    return frozenset(g.strip() for g in str(raw).split(sep) if g.strip())


def _parse_gmt_id(raw_id: str, parse_baderlab_ids: bool) -> tuple[str, str, str]:
    """Return ``(name, native_id, sub_source)`` for a GMT first-column value.

    Bader-Lab / MSigDB GMT names encode provenance as ``NAME%SOURCE%NATIVE_ID``
    (e.g. ``HALLMARK_P53_PATHWAY%MSIGDBHALLMARK%HALLMARK_P53_PATHWAY`` or
    ``… %GOBP%GO:0006915``). When the value is not that exact 3-part shape (or
    parsing is disabled) the whole string is treated as the name.
    """
    if parse_baderlab_ids:
        parts = raw_id.split("%")
        if len(parts) == 3:
            name, sub_source, native_id = (p.strip() for p in parts)
            return name, native_id, sub_source
    return raw_id, raw_id, ""


# --------------------------------------------------------------------------- #
# Structure-specific loaders
# --------------------------------------------------------------------------- #
def load_geneset_table(
    path: str | Path,
    *,
    id_type: str = "unknown",
    source: str | None = None,
    species: str | None = None,
    gene_sep: str = ",",
    collection: str = "",
) -> GeneSetCollection:
    """Load a tabular gene-set file (``ID<TAB>gene_set[<TAB>Description]``).

    ``gene_set`` is a ``gene_sep``-delimited (default comma) member list. If a
    ``Description`` column is present it becomes the set ``name`` (and the ``ID``
    column the ``native_id``); otherwise the ``ID`` is used for both. Everything
    is read as strings so Entrez IDs and gene symbols survive intact.
    """
    import pandas as pd

    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    lower = {c.lower(): c for c in df.columns}
    id_col = lower.get("id")
    gs_col = lower.get("gene_set")
    desc_col = lower.get("description")
    if id_col is None or gs_col is None:
        raise ValueError(
            f"{path}: expected 'ID' and 'gene_set' columns, found {list(df.columns)}")

    sets: list[GeneSet] = []
    for _, row in df.iterrows():
        raw_id = row[id_col].strip()
        if not raw_id:
            continue
        genes = _split_genes(row[gs_col], gene_sep)
        desc = row[desc_col].strip() if desc_col else ""
        if desc.upper() in _MISSING_DESC_TOKENS:  # treat "NA" sentinel as missing
            desc = ""
        sets.append(GeneSet(
            id=raw_id, name=desc or raw_id, genes=genes, description=desc,
            source=source or "", id_type=id_type, species=species or "",
            collection=collection, native_id=raw_id,
        ))
    return GeneSetCollection(sets)


def load_gmt(
    path: str | Path,
    *,
    id_type: str = "unknown",
    source: str | None = None,
    species: str | None = None,
    parse_baderlab_ids: bool = True,
    collection: str = "",
) -> GeneSetCollection:
    """Load a GMT file (``name<TAB>description<TAB>gene<TAB>gene…``).

    Robust to the trailing-tab quirk in the Bader-Lab files (each line ends with
    a tab, producing an empty final field) — blank gene tokens are dropped.
    ``parse_baderlab_ids`` extracts ``NAME%SOURCE%ID`` provenance from the first
    column (see :func:`_parse_gmt_id`); disable it for plain-named GMTs such as
    ``hematopoiesis_LSC.gmt``.
    """
    sets: list[GeneSet] = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            raw_id = parts[0].strip()
            if not raw_id:
                continue
            desc = parts[1].strip() if len(parts) > 1 else ""
            genes = frozenset(g.strip() for g in parts[2:] if g.strip())
            name, native_id, sub_source = _parse_gmt_id(raw_id, parse_baderlab_ids)
            meta = {"gmt_subsource": sub_source} if sub_source else {}
            sets.append(GeneSet(
                id=raw_id, name=name, genes=genes, description=desc,
                source=source or sub_source or "", id_type=id_type,
                species=species or "", collection=collection,
                native_id=native_id, metadata=meta,
            ))
    return GeneSetCollection(sets)


def load_mitocarta_tsv(
    path: str | Path,
    *,
    species: str = "",
    groupings: Sequence[str] = ("mitopathways", "sublocalization", "list"),
    rollup: bool = True,
    gene_col: str = "Symbol",
    pathway_col: str = "MitoCarta3.0_MitoPathways",
    localization_col: str = "MitoCarta3.0_SubMitoLocalization",
    collection: str = "",
) -> GeneSetCollection:
    """Derive gene sets from the flat MitoCarta3.0 inventory ``.tsv``.

    The inventory is one row per mitochondrial gene, not a gene-set file, so
    sets are *derived* from three groupings (any subset via ``groupings``):

    * ``"mitopathways"`` – the ``|``-separated, `` > ``-hierarchical
      ``MitoCarta3.0_MitoPathways`` annotations. With ``rollup=True`` (default)
      each ancestor node accumulates all descendant genes (so ``"OXPHOS"``
      contains every gene under it), matching the MitoPathways ontology; the
      unannotated sentinel ``"0"`` is ignored.
    * ``"sublocalization"`` – one set per ``MitoCarta3.0_SubMitoLocalization``
      value (MIM, Matrix, MOM, IMS…).
    * ``"list"`` – a single ``MitoCarta3.0`` set of every gene in the inventory.

    Genes are taken from ``gene_col`` (``Symbol``), so ``id_type='symbol'``.
    """
    import pandas as pd

    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    for col in (gene_col, pathway_col, localization_col):
        if col not in df.columns:
            raise ValueError(f"{path}: missing expected column {col!r}")

    sets: list[GeneSet] = []
    sp = species or ""

    def _mk(set_id, name, genes, sub):
        return GeneSet(
            id=set_id, name=name, genes=frozenset(genes), source="MitoCarta3.0",
            id_type="symbol", species=sp, collection=collection, native_id=set_id,
            metadata={"grouping": sub}, description=name,
        )

    if "list" in groupings:
        all_genes = {s.strip() for s in df[gene_col] if s.strip()}
        sets.append(_mk("MitoCarta3.0", "MitoCarta3.0 (all genes)", all_genes, "list"))

    if "sublocalization" in groupings:
        loc_map: dict[str, set[str]] = {}
        for _, row in df.iterrows():
            gene = row[gene_col].strip()
            if not gene:
                continue
            for loc in (x.strip() for x in row[localization_col].split("|")):
                if loc and loc != "0":
                    loc_map.setdefault(loc, set()).add(gene)
        for loc, genes in loc_map.items():
            sets.append(_mk(f"SubMitoLocalization: {loc}", loc, genes, "sublocalization"))

    if "mitopathways" in groupings:
        path_map: dict[str, set[str]] = {}
        for _, row in df.iterrows():
            gene = row[gene_col].strip()
            raw = row[pathway_col].strip()
            if not gene or not raw or raw == "0":
                continue
            for annot in (a.strip() for a in raw.split("|")):
                if not annot:
                    continue
                nodes = [n.strip() for n in annot.split(">") if n.strip()]
                # rollup: add gene to every ancestor prefix; else leaf only
                spans = range(1, len(nodes) + 1) if rollup else (len(nodes),)
                for depth in spans:
                    key = " > ".join(nodes[:depth])
                    path_map.setdefault(key, set()).add(gene)
        for hier, genes in path_map.items():
            leaf = hier.split(" > ")[-1]
            sets.append(_mk(hier, leaf, genes, "mitopathways"))

    return GeneSetCollection(sets)


def load_mitocarta_xls(
    path: str | Path,
    *,
    species: str = "",
    sheet: str = "C MitoPathways",
    gene_sep: str = ",",
    collection: str = "",
) -> GeneSetCollection:
    """Load MitoPathways gene sets from the MitoCarta3.0 ``.xls`` ontology sheet.

    Sheet ``"C MitoPathways"`` has columns ``MitoPathway`` (leaf name),
    ``MitoPathways Hierarchy`` (full `` > `` path, used as the set id), and
    ``Genes`` (comma-separated symbols, already rolled up to include
    descendants). Rows without genes are skipped. Requires ``xlrd`` (the files
    are legacy ``.xls``); a clear error is raised if it is missing.
    """
    import pandas as pd

    try:
        df = pd.read_excel(path, sheet_name=sheet, engine="xlrd", dtype=str)
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise ImportError(
            "Reading MitoCarta .xls requires the 'xlrd' package (legacy .xls). "
            "Install it (`pip install xlrd`) or use the MitoCarta .tsv via "
            "load_mitocarta_tsv()."
        ) from exc

    lower = {str(c).lower(): c for c in df.columns}
    name_col = lower.get("mitopathway")
    # Human sheets label this "MitoPathways Hierarchy" (plural); mouse sheets use
    # "MitoPathway Hierarchy" (singular) — match on the shared "hierarchy" token.
    hier_col = next((orig for low, orig in lower.items() if "hierarchy" in low), None)
    genes_col = lower.get("genes")
    if not (name_col and hier_col and genes_col):
        raise ValueError(
            f"{path} [{sheet}]: expected 'MitoPathway', a '… Hierarchy' "
            f"and 'Genes' column, found {list(df.columns)}")

    sets: list[GeneSet] = []
    for _, row in df.iterrows():
        raw_genes = row[genes_col]
        if raw_genes is None or (isinstance(raw_genes, float)) or not str(raw_genes).strip():
            continue
        genes = _split_genes(str(raw_genes), gene_sep)
        if not genes:
            continue
        hier = str(row[hier_col]).strip()
        name = str(row[name_col]).strip() or hier.split(" > ")[-1]
        sets.append(GeneSet(
            id=hier or name, name=name, genes=genes, description=name,
            source="MitoCarta3.0", id_type="symbol", species=species or "",
            collection=collection, native_id=hier or name,
            metadata={"grouping": "mitopathways"},
        ))
    return GeneSetCollection(sets)


# --------------------------------------------------------------------------- #
# Config-driven registry & entry points
# --------------------------------------------------------------------------- #
# Loader-structure tags.
_TABLE, _GMT, _MITO_TSV, _MITO_XLS = "table", "gmt", "mitocarta_tsv", "mitocarta_xls"

#: Maps each ``DATASETS.GENESETS.FILES`` config key to the loader that parses it
#: and the provenance parameters that structure alone cannot infer (species,
#: biological source, gene id-type). Keeping this beside the parsers means new
#: files only need one registry line. ``kwargs`` are passed to the loader.
GENESET_REGISTRY: dict[str, dict] = {
    # -- Human tabular tables (GO & Custom are symbol; KEGG/Reactome/WikiPath are Entrez) --
    "HUMAN_GO_TABLE":          {"loader": _TABLE, "kwargs": {"source": "GO",          "species": "human", "id_type": "symbol"}},
    "HUMAN_KEGG_TABLE":        {"loader": _TABLE, "kwargs": {"source": "KEGG",        "species": "human", "id_type": "entrez"}},
    "HUMAN_REACTOME_TABLE":    {"loader": _TABLE, "kwargs": {"source": "Reactome",    "species": "human", "id_type": "entrez"}},
    "HUMAN_WIKIPATHWAY_TABLE": {"loader": _TABLE, "kwargs": {"source": "WikiPathways","species": "human", "id_type": "entrez"}},
    "HUMAN_CUSTOM":            {"loader": _TABLE, "kwargs": {"source": "Custom",      "species": "human", "id_type": "symbol"}},
    # -- Human Bader-Lab EM_Genesets GMT (symbol) --
    "HUMAN_EM_GO_ALLPATHWAYS_IEA":          {"loader": _GMT, "kwargs": {"source": "BaderLab", "species": "human", "id_type": "symbol"}},
    "HUMAN_EM_GOBP_ALLPATHWAYS_NOIEA":      {"loader": _GMT, "kwargs": {"source": "BaderLab", "species": "human", "id_type": "symbol"}},
    "HUMAN_EM_GOBP_GOCC_ALLPATHWAYS_NOIEA": {"loader": _GMT, "kwargs": {"source": "BaderLab", "species": "human", "id_type": "symbol"}},
    # -- Human AML LSC signatures GMT (plain names, so no %source% parsing) --
    "HUMAN_HEMATOPOIESIS_LSC": {"loader": _GMT, "kwargs": {"source": "AML_LSC", "species": "human", "id_type": "symbol", "parse_baderlab_ids": False}},
    # -- Mouse tabular tables --
    "MOUSE_GO_TABLE":          {"loader": _TABLE, "kwargs": {"source": "GO",          "species": "mouse", "id_type": "symbol"}},
    "MOUSE_KEGG_TABLE":        {"loader": _TABLE, "kwargs": {"source": "KEGG",        "species": "mouse", "id_type": "entrez"}},
    "MOUSE_REACTOME_TABLE":    {"loader": _TABLE, "kwargs": {"source": "Reactome",    "species": "mouse", "id_type": "entrez"}},
    "MOUSE_WIKIPATHWAY_TABLE": {"loader": _TABLE, "kwargs": {"source": "WikiPathways","species": "mouse", "id_type": "entrez"}},
    # -- Mouse Bader-Lab EM_Genesets GMT (one file per identifier type) --
    "MOUSE_EM_GOBP_ALLPATHWAYS_IEA_SYMBOL":  {"loader": _GMT, "kwargs": {"source": "BaderLab", "species": "mouse", "id_type": "symbol"}},
    "MOUSE_EM_GOBP_ALLPATHWAYS_IEA_ENTREZ":  {"loader": _GMT, "kwargs": {"source": "BaderLab", "species": "mouse", "id_type": "entrez"}},
    "MOUSE_EM_GOBP_ALLPATHWAYS_IEA_ENSEMBL": {"loader": _GMT, "kwargs": {"source": "BaderLab", "species": "mouse", "id_type": "ensembl"}},
    # -- MitoCarta3.0 --
    "MITOCARTA_HUMAN_TSV": {"loader": _MITO_TSV, "kwargs": {"species": "human"}},
    "MITOCARTA_HUMAN_XLS": {"loader": _MITO_XLS, "kwargs": {"species": "human"}},
    "MITOCARTA_MOUSE_XLS": {"loader": _MITO_XLS, "kwargs": {"species": "mouse"}},
}

_LOADERS = {
    _TABLE: load_geneset_table,
    _GMT: load_gmt,
    _MITO_TSV: load_mitocarta_tsv,
    _MITO_XLS: load_mitocarta_xls,
}


def _loader_param_names(fn) -> set[str]:
    """Keyword parameter names a loader accepts (used for safe override routing)."""
    return {p.name for p in inspect.signature(fn).parameters.values()
            if p.kind in (inspect.Parameter.POSITIONAL_OR_KEYWORD,
                          inspect.Parameter.KEYWORD_ONLY)}


#: Precomputed accepted-kwarg names per loader tag, so :func:`load_all` can route
#: each override only to the loaders that accept it.
_LOADER_PARAMS = {tag: _loader_param_names(fn) for tag, fn in _LOADERS.items()}


def _genesets_files(cfg: dict | None = None) -> tuple[Path, dict]:
    """Return ``(raw_dir, files_map)`` for the GENESETS dataset from config."""
    cfg = cfg or load_config()
    try:
        raw_dir = Path(cfg["DIRECTORIES"]["DATA_RAW_GENESETS"])
        files = cfg["DATASETS"]["GENESETS"]["FILES"]
    except KeyError as exc:
        raise KeyError(
            "GENESETS is not registered in config/global_settings.yaml "
            f"(missing {exc}). Run `./manage.py add_dataset GeneSets` and fill in "
            "the DATASETS.GENESETS block."
        ) from exc
    return raw_dir, files


def available_genesets(cfg: dict | None = None) -> list[str]:
    """Registered GENESETS config keys that have both a registry entry and a path."""
    _, files = _genesets_files(cfg)
    return [k for k in GENESET_REGISTRY if k in files]


def geneset_path(key: str, cfg: dict | None = None) -> Path:
    """Absolute path of a registered gene-set file (its config ``FILES`` value).

    ``GENESETS.FILES`` values are subdirectory-relative (unlike other datasets),
    so this joins them onto ``DATA_RAW_GENESETS``.
    """
    raw_dir, files = _genesets_files(cfg)
    if key not in files:
        raise KeyError(f"{key!r} not in DATASETS.GENESETS.FILES; "
                       f"available: {sorted(files)}")
    return raw_dir / files[key]


def load_geneset(key: str, cfg: dict | None = None, **overrides) -> GeneSetCollection:
    """Load one registered gene-set file by its config ``FILES`` key.

    Dispatches to the structure-specific loader via :data:`GENESET_REGISTRY`.
    ``overrides`` are forwarded to that loader (e.g. ``rollup=False`` for a
    MitoCarta TSV, or ``groupings=("mitopathways",)``).
    """
    if key not in GENESET_REGISTRY:
        raise KeyError(f"{key!r} has no GENESET_REGISTRY entry; "
                       f"known: {sorted(GENESET_REGISTRY)}")
    spec = GENESET_REGISTRY[key]
    loader = _LOADERS[spec["loader"]]
    kwargs = {**spec.get("kwargs", {}), **overrides, "collection": key}
    path = geneset_path(key, cfg)
    if not path.is_file():
        raise FileNotFoundError(
            f"Gene-set file for {key!r} not found at {path}. data/ is gitignored, "
            f"so a fresh worktree starts empty — run `./manage.py link_worktree_data` "
            f"or place the GeneSets files under {path.parent.parent}."
        )
    logger.info("Loading gene set %s from %s (%s)", key, path.name, spec["loader"])
    return loader(path, **kwargs)


def load_all(
    cfg: dict | None = None,
    *,
    keys: Iterable[str] | None = None,
    species: str | Iterable[str] | None = None,
    sources: str | Iterable[str] | None = None,
    on_error: str = "warn",
    **overrides,
) -> GeneSetCollection:
    """Load every registered gene-set file and return one merged collection.

    This is the "unified result": one :class:`GeneSetCollection` in which every
    :class:`GeneSet` is tagged with its ``source`` / ``species`` / ``collection``
    provenance, so heterogeneous collections coexist and can be sliced with
    :meth:`GeneSetCollection.subset`.

    Filters: ``keys`` restricts to specific config keys; ``species`` /
    ``sources`` restrict which registry entries are loaded. ``on_error`` is
    ``"warn"`` (skip unreadable/absent files with a warning — the default, since
    ``data/`` may be absent in a worktree), ``"raise"``, or ``"ignore"``.
    """
    if on_error not in ("warn", "raise", "ignore"):
        raise ValueError("on_error must be 'warn', 'raise', or 'ignore'")

    def _as_set(v):
        if v is None:
            return None
        return {v} if isinstance(v, str) else set(v)

    want_species, want_sources = _as_set(species), _as_set(sources)
    selected = list(keys) if keys is not None else list(GENESET_REGISTRY)

    # Resolve the keys that pass the species/source filters up front.
    to_load: list[tuple[str, dict]] = []
    for key in selected:
        spec = GENESET_REGISTRY.get(key)
        if spec is None:
            if on_error == "raise":
                raise KeyError(f"{key!r} has no GENESET_REGISTRY entry")
            continue
        kw = spec.get("kwargs", {})
        if want_species is not None and kw.get("species") not in want_species:
            continue
        if want_sources is not None and kw.get("source") not in want_sources:
            continue
        to_load.append((key, spec))

    # Validate overrides once, then route each only to the loaders that accept it.
    # Without this, a loader-specific override (e.g. ``rollup`` / ``groupings`` on
    # the MitoCarta TSV loader) would make every other loader raise TypeError and
    # be silently warn-skipped, quietly dropping most collections. A truly unknown
    # override is a caller/programming error and raises regardless of ``on_error``.
    if overrides:
        accepted = set().union(
            *(_LOADER_PARAMS[spec["loader"]] for _, spec in to_load)) if to_load else set()
        unknown = set(overrides) - accepted
        if unknown:
            raise TypeError(
                f"load_all() got override(s) {sorted(unknown)} not accepted by any "
                f"selected loader (accepted: {sorted(accepted)}).")

    merged: list[GeneSet] = []
    for key, spec in to_load:
        applicable = {k: v for k, v in overrides.items()
                      if k in _LOADER_PARAMS[spec["loader"]]}
        try:
            merged.extend(load_geneset(key, cfg, **applicable).sets)
        except Exception as exc:  # noqa: BLE001 - broad by design; file errors -> on_error
            if on_error == "raise":
                raise
            if on_error == "warn":
                logger.warning("Skipping %s: %s", key, exc)
    return GeneSetCollection(merged)


if __name__ == "__main__":  # simple CLI smoke test: PYTHONPATH=. python …/geneset_loader.py
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    coll = load_all()
    print(coll)
    print(coll.summary().to_string(index=False))
