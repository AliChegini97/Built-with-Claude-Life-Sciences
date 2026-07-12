#!/usr/bin/env python
"""Run ssGSEA over the DepMap CRISPR **gene-effect** matrix (pathway-level essentiality).

Scores every cell line's gene-effect profile against GO, Reactome, and MitoCarta
gene sets, yielding a **gene-sets × cell-lines** enrichment matrix — an
expression-independent, pathway-level view of essentiality to sit alongside the
per-gene variable-essentiality work.

Uses the shared ssGSEA2.0 engine (``shared_utils/python/ssgsea.py``); the same
Broad ssGSEA2.0 algorithm this project validated against DepMap's expression
ssGSEA (see ``apps/DepMapOmicsSSGSEA``).

Gene sets (human):
  * ``GO_geneSets_2024_Oct_16.tsv``        (``HUMAN_GO_TABLE``, symbol-keyed)
  * ``Reactome_geneSets_2024_Oct_16.tsv``  (``HUMAN_REACTOME_TABLE``, **Entrez**-keyed —
    converted to symbols via the matrix's own ``SYMBOL (Entrez)`` headers)
  * MitoCarta3.0 MitoPathways              (``MITOCARTA_HUMAN_TSV``, symbol-keyed)
  * an extra inline set **``MitoCarta``** = all ~1,136 MitoCarta3.0 genes (built in
    code from the loaded inventory; the dataset file is not modified)

Preprocessing: gene columns → bare HGNC symbols (Entrez suffix stripped, dup
symbols mean-collapsed); NaN gene-effect values imputed with the per-gene mean
(neutral, ~0 after z-scoring); then **gene-wise z-score across cell lines** by
default (``--z-axis``), which surfaces *selective* essentiality (a gene more
essential in a line than its cross-line average) — the signal this app cares
about. Use ``--z-axis none`` to score raw gene effect instead.

Score sign (ssGSEA ranks high→low; gene effect: negative = essential): a **more
negative ES** means the set concentrates in the line's *most essential* genes.

Run from the repo root with ``PYTHONPATH=.``:

    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/run_ssgsea_gene_effect.py
    # quick smoke on 20 cell lines:
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/run_ssgsea_gene_effect.py --n-samples 20
"""
from __future__ import annotations

import argparse
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd

from shared_utils.python.config_loader import load_config, require_release_data
from shared_utils.python import ssgsea as ss
from apps.DepMapVariablyEssential.modules.pathway_genesets import (
    entrez_symbol_map,
    build_gsea_gene_sets,
)

logger = logging.getLogger("ssgsea_gene_effect")
APP = "DepMapVariablyEssential"


def load_gene_effect(path: Path, z_axis: str):
    """Return ``(expr, raw_columns)``: cleaned **genes × models** matrix + raw headers.

    Parses to bare symbols, imputes NaN with each gene's mean (neutral), and
    z-scores per ``z_axis`` (``"gene"``/``"sample"``/``"none"``).
    """
    logger.info("Reading %s", path.name)
    raw = pd.read_csv(path, index_col=0)
    raw_columns = list(raw.columns)
    expr = ss.parse_expression_symbols(raw, orient="samples_by_genes", collapse="mean")
    # impute NaN with the per-gene (row) mean so no gene is dropped for sporadic gaps
    vals = np.array(expr.to_numpy(dtype=np.float64), copy=True)
    nan = np.isnan(vals)
    if nan.any():
        row_mean = np.nanmean(vals, axis=1)
        vals[nan] = np.take(row_mean, np.where(nan)[0])
        logger.info("Imputed %d NaN gene-effect values with per-gene means", int(nan.sum()))
        expr = pd.DataFrame(vals, index=expr.index, columns=expr.columns)
    if z_axis != "none":
        expr = ss.zscore(expr, axis=z_axis)
        logger.info("z-scored (%s) -> %s", z_axis, expr.shape)
    return expr, raw_columns


def build_gene_sets(ent2sym: dict[str, str]):
    """Assemble the combined ``{set_id: [symbols]}`` gene sets + a provenance frame.

    Delegates to the shared :func:`pathway_genesets.build_gsea_gene_sets` (the
    same GO + Reactome[Entrez→symbol] + MitoCarta-pathways + inline ``MitoCarta``
    all-genes assembly used by the preranked-GSEA entry point) and keeps this
    script's historical 4-column meta (``gene_set, source, name, n_genes``).
    """
    gene_sets, meta = build_gsea_gene_sets(ent2sym)
    return gene_sets, meta[["gene_set", "source", "name", "n_genes"]]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--release", default="DEPMAP25Q3")
    ap.add_argument("--z-axis", default="gene", choices=["gene", "sample", "none"],
                    help="Z-score axis before ssGSEA (gene-wise across lines = default).")
    ap.add_argument("--backend", default="numpy", choices=["numpy", "gseapy"])
    ap.add_argument("--score-type", default="ES", choices=["ES", "NES"],
                    help="numpy backend only; ES (default) or size-normalized NES.")
    ap.add_argument("--min-overlap", type=int, default=ss.DEFAULT_MIN_OVERLAP)
    ap.add_argument("--max-size", type=int, default=ss.DEFAULT_MAX_SIZE)
    ap.add_argument("--n-samples", type=int, default=None, help="Score only the first N cell lines.")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--out-format", default="tsv", choices=["tsv", "csv"])
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    t0 = time.time()
    cfg = load_config()
    raw_dir = require_release_data(args.release, cfg)
    ge_path = raw_dir / cfg["DATASETS"][args.release]["FILES"]["CRISPR_GENE_EFFECT"]
    tables = Path("outputs/tables") / APP
    tables.mkdir(parents=True, exist_ok=True)
    sep = "\t" if args.out_format == "tsv" else ","
    ext = args.out_format

    # 1. matrix ---------------------------------------------------------------
    expr, raw_columns = load_gene_effect(ge_path, args.z_axis)
    ent2sym = entrez_symbol_map(raw_columns)

    # 2. gene sets ------------------------------------------------------------
    gene_sets, meta = build_gene_sets(ent2sym)
    in_matrix = set(expr.index)
    meta["n_genes_in_matrix"] = meta["gene_set"].map(
        lambda k: len(set(gene_sets[k]) & in_matrix))
    logger.info("[%3ds] gene sets: %s (total %d)", time.time() - t0,
                dict(meta["source"].value_counts()), len(gene_sets))

    # 3. ssGSEA ---------------------------------------------------------------
    samples = list(expr.columns[:args.n_samples]) if args.n_samples else list(expr.columns)
    kw = dict(min_overlap=args.min_overlap, max_size=args.max_size)
    if args.backend == "numpy":
        kw["score_type"] = args.score_type
    else:
        kw["threads"] = args.threads
    logger.info("[%3ds] scoring %d cell lines x %d gene sets (backend=%s) ...",
                time.time() - t0, len(samples), len(gene_sets), args.backend)
    scores = ss.run_ssgsea(expr[samples], gene_sets, method=args.backend, **kw)
    logger.info("[%3ds] scored -> %s", time.time() - t0, scores.shape)

    # 4. save -----------------------------------------------------------------
    meta["scored"] = meta["gene_set"].isin(scores.index)
    # score-type in the scores filename so ES and NES runs coexist; the gene-set
    # provenance table is score-type-independent (same sets pass the size floor).
    score_tag = args.score_type if args.backend == "numpy" else "ES"
    scores_path = tables / f"ssgsea_gene_effect_scores_{score_tag}.{ext}"
    meta_path = tables / f"ssgsea_gene_effect_genesets.{ext}"
    scores.to_csv(scores_path, sep=sep)
    meta.to_csv(meta_path, sep=sep, index=False)

    # 5. summary --------------------------------------------------------------
    scored_by_src = meta[meta["scored"]]["source"].value_counts().to_dict()
    print("\n" + "=" * 70)
    print(f"ssGSEA over {args.release} gene effect  ({len(samples)} cell lines)")
    print(f"  z-axis={args.z_axis}  backend={args.backend}  score={args.score_type}")
    print(f"  gene sets scored (>= {args.min_overlap} genes in matrix): {scores.shape[0]}")
    print(f"    by source: {scored_by_src}")
    if "MitoCarta" in scores.index:
        m = scores.loc["MitoCarta"]
        print(f"  'MitoCarta' set ES across lines: median={m.median():.2f} "
              f"min={m.min():.2f} max={m.max():.2f}")
    print(f"  saved: {scores_path}")
    print(f"         {meta_path}")
    print("=" * 70)
    logger.info("[%3ds] done", time.time() - t0)


if __name__ == "__main__":
    main()
