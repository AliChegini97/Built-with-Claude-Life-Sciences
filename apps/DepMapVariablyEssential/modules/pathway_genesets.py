"""Assemble the project's GSEA gene-set collections as ``{set_id: [symbols]}``.

Three collections, harmonised to **HGNC symbols** so any symbol-keyed ranking
(gene effect, variability scores) can be scored against all of them uniformly:

* **GO**        – ``HUMAN_GO_TABLE`` (already symbol-keyed).
* **Reactome**  – ``HUMAN_REACTOME_TABLE`` (Entrez-keyed upstream → mapped to
  symbols via a DepMap ``"SYMBOL (Entrez)"`` header map).
* **MitoCarta** – ``MITOCARTA_HUMAN_TSV`` MitoPathways (symbol-keyed) **plus one
  inline all-genes set named ``"MitoCarta"``** (~1,136 mitochondrial genes),
  built in code from the loaded inventory — the dataset file is never modified.

Each set is tagged with a coarse ``collection`` (``GO`` / ``Reactome`` /
``MitoCarta``) so callers that FDR-correct per collection can slice cleanly, and
a fine ``source`` (``GO`` / ``Reactome`` / ``MitoCarta_pathway`` /
``MitoCarta_all``).

Shared by the app's GSEA entry points:
  * ``scripts/run_ssgsea_gene_effect.py``            (pathway-level ssGSEA)
  * ``scripts/run_pathway_gsea_favorites_myeloid.py``(preranked GSEA of scores)

Run from the repo root with ``PYTHONPATH=.``.
"""
from __future__ import annotations

import logging
import re
from pathlib import Path

import pandas as pd

from shared_utils.python.config_loader import (
    load_config,
    require_release_data,
    get_default_release,
)
from shared_utils.python.geneset_loader import load_geneset

logger = logging.getLogger(__name__)

#: DepMap gene columns are labelled ``"SYMBOL (Entrez)"`` — parse both parts.
_COL_RE = re.compile(r"^(?P<sym>.*?)\s*\((?P<entrez>\d+)\)\s*$")

#: The name of the inline, all-genes mitochondrial set added in code.
MITOCARTA_ALL_SET = "MitoCarta"

__all__ = [
    "entrez_symbol_map",
    "load_depmap_entrez_symbol_map",
    "build_gsea_gene_sets",
    "MITOCARTA_ALL_SET",
]


def entrez_symbol_map(columns) -> dict[str, str]:
    """Map ``{entrez_id: symbol}`` from DepMap ``"SYMBOL (Entrez)"`` column labels."""
    out: dict[str, str] = {}
    for c in columns:
        m = _COL_RE.match(str(c))
        if m:
            out[m.group("entrez")] = m.group("sym").strip()
    return out


def load_depmap_entrez_symbol_map(release: str | None = None, cfg: dict | None = None) -> dict[str, str]:
    """Build the ``{entrez: symbol}`` map from a DepMap gene-effect matrix header.

    Reads **only the header row** of ``CRISPRGeneEffect.csv`` (cheap), whose gene
    columns are ``"SYMBOL (Entrez)"``. Used to convert Entrez-keyed Reactome sets
    to the symbol namespace the rest of the project works in.
    """
    cfg = cfg or load_config()
    release = release or get_default_release(cfg)
    raw_dir = require_release_data(release, cfg)
    ge_path = raw_dir / cfg["DATASETS"][release]["FILES"]["CRISPR_GENE_EFFECT"]
    columns = list(pd.read_csv(ge_path, index_col=0, nrows=0).columns)
    return entrez_symbol_map(columns)


def build_gsea_gene_sets(
    ent2sym: dict[str, str],
    *,
    cfg: dict | None = None,
) -> tuple[dict[str, list[str]], "pd.DataFrame"]:
    """Assemble the combined ``{set_id: [symbols]}`` gene sets + a provenance frame.

    ``ent2sym`` maps Entrez → symbol for the Reactome conversion (see
    :func:`load_depmap_entrez_symbol_map`). Returns ``(gene_sets, meta)`` where
    ``meta`` has columns ``gene_set, collection, source, name, n_genes``.
    """
    gene_sets: dict[str, list[str]] = {}
    meta: list[dict] = []

    def add(key: str, collection: str, source: str, name: str, genes) -> None:
        gene_sets[key] = sorted(genes)
        meta.append(dict(gene_set=key, collection=collection, source=source,
                         name=name, n_genes=len(set(genes))))

    # GO (symbol-keyed) -------------------------------------------------------
    for gs in load_geneset("HUMAN_GO_TABLE", cfg):
        add(gs.id, "GO", "GO", gs.name, gs.genes)

    # Reactome (Entrez-keyed -> map to the symbols the ranking uses) ----------
    n_reac_dropped = 0
    for gs in load_geneset("HUMAN_REACTOME_TABLE", cfg):
        syms = {ent2sym[e] for e in gs.genes if e in ent2sym}
        if not syms:
            n_reac_dropped += 1
        add(gs.id, "Reactome", "Reactome", gs.name, syms)
    if n_reac_dropped:
        logger.info("%d Reactome sets had no Entrez->symbol match", n_reac_dropped)

    # MitoCarta3.0: MitoPathways + the inline all-genes "MitoCarta" set --------
    mito_all: list[str] = []
    for gs in load_geneset("MITOCARTA_HUMAN_TSV", cfg):
        grouping = gs.metadata.get("grouping")
        if grouping == "mitopathways":
            add(gs.id, "MitoCarta", "MitoCarta_pathway", gs.name, gs.genes)
        elif grouping == "list":                      # full inventory (~1,136 genes)
            mito_all = sorted(gs.genes)
    if not mito_all:
        raise RuntimeError("MitoCarta 'list' grouping (all-genes set) not found")
    add(MITOCARTA_ALL_SET, "MitoCarta", "MitoCarta_all",
        "MitoCarta3.0 (all mitochondrial genes)", mito_all)
    logger.info("Inline %r set = %d mitochondrial genes", MITOCARTA_ALL_SET, len(mito_all))

    return gene_sets, pd.DataFrame.from_records(meta)
