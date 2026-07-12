#!/usr/bin/env python
"""Preranked GSEA of the three favourite variability scores vs GO / Reactome / MitoCarta.

Takes the per-gene **variability scores** of the three algorithms the project
settled on (myeloid cohort) and asks a pathway-enrichment question of each:
*which biological programs are concentrated among the most variably-essential
genes?* Each score is used as a preranked ``gseapy.prerank`` ranking (high score
= most variable, at the top of the list) and scored against three gene-set
collections **run and FDR-corrected separately** (three distinct multiple-testing
universes — never merged):

  * **GO**        (``HUMAN_GO_TABLE``, symbol-keyed)
  * **Reactome**  (``HUMAN_REACTOME_TABLE``, Entrez→symbol via a DepMap header map)
  * **MitoCarta** (``MITOCARTA_HUMAN_TSV`` MitoPathways **+** an inline all-genes
    ``MitoCarta`` set of ~1,136 mitochondrial genes, built in code)

The three favourites (read from ``Representative_Variants_Myeloid_Scores.tsv``,
produced by ``compare_representative_variants_myeloid.py``):

  * ``POS:perline_cross_line_entropy``   – posterior per-line cross-line-entropy
  * ``PCAp:RPCA_CT_SF_N10_rank_mean``    – posterior-transformed RPCA rep
  * ``PCAp:PCA_Cb0c_SF_N10_rank_mean``   – posterior-transformed PCA rep

So this is 3 algorithms × 3 collections = 9 preranked GSEA runs. Gene sets are
assembled by the shared ``modules/pathway_genesets.build_gsea_gene_sets`` (the
same GO/Reactome/MitoCarta + inline set the ssGSEA entry point uses).

Outputs (``outputs/tables/DepMapVariablyEssential/``):
  * ``Favorites_Pathway_GSEA_Results.tsv``  – long: one row per (algorithm,
    collection, gene set) with NES / ES / NOM p / FDR q / FWER p / leading edge.
  * ``Favorites_Pathway_GSEA_GeneSets.tsv`` – per gene-set provenance (collection,
    source, name, full size, genes-in-ranking, whether it was scored).
  * ``Favorites_Pathway_GSEA_GeneSets.gmt`` – exact membership of the *tested*
    sets (post size-filter), so the visualization notebook can rebuild
    running-enrichment curves, enrichment maps, and leading-edge heatmaps.

Sign convention: ``gp.prerank`` ranks high→low, so a **positive NES** means the
set concentrates in the highest-variability genes (the signal we care about).

Run from the repo root with ``PYTHONPATH=.``:

    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/run_pathway_gsea_favorites_myeloid.py
    # quick correctness/timing check (100 permutations, isolated _dry dir):
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/run_pathway_gsea_favorites_myeloid.py --dry-run
"""
from __future__ import annotations

import argparse
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd
import gseapy as gp

from shared_utils.python.config_loader import load_config
from apps.DepMapVariablyEssential.modules.pathway_genesets import (
    load_depmap_entrez_symbol_map,
    build_gsea_gene_sets,
)

logger = logging.getLogger("pathway_gsea_favorites")
APP = "DepMapVariablyEssential"

#: Upstream per-gene score table (from compare_representative_variants_myeloid.py).
SCORES_TABLE = "Representative_Variants_Myeloid_Scores.tsv"

#: The three favourites: display label -> column in the scores table.
FAVORITES: dict[str, str] = {
    "POS:perline_cross_line_entropy": "Posterior::Posterior_perline_cross_line_entropy_score",
    "PCAp:RPCA_CT_SF_N10_rank_mean":  "PCA_posterior::RPCA_CT_SF_N10_rank_mean_score",
    "PCAp:PCA_Cb0c_SF_N10_rank_mean": "PCA_posterior::PCA_Cb0c_SF_N10_rank_mean_score",
}

COLLECTIONS = ["GO", "Reactome", "MitoCarta"]

#: Per-collection gene-set size filters (genes present in the ranking).
#: GO/Reactome use the classic Broad GSEA bounds (15–500); MitoCarta uses a
#: wider window so its small curated pathways AND the ~1,136-gene inline
#: ``MitoCarta`` set both survive.
SIZE_FILTERS: dict[str, tuple[int, int]] = {
    "GO":        (15, 500),
    "Reactome":  (15, 500),
    "MitoCarta": (5, 2000),
}

RESULTS_FILE = "Favorites_Pathway_GSEA_Results.tsv"
GENESETS_FILE = "Favorites_Pathway_GSEA_GeneSets.tsv"
GMT_FILE = "Favorites_Pathway_GSEA_GeneSets.gmt"

# res2d columns kept (renamed set-id column 'Term' -> 'set_id').
_RES_COLS = ["ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val",
             "Tag %", "Gene %", "Lead_genes"]


def load_favorite_scores(tables_dir: Path) -> pd.DataFrame:
    """Return a ``genes × {favourite label}`` score frame (symbol index)."""
    path = tables_dir / SCORES_TABLE
    if not path.is_file():
        raise FileNotFoundError(
            f"{path} not found. Run the upstream comparison first:\n"
            f"  PYTHONPATH=. python apps/{APP}/scripts/compare_representative_variants_myeloid.py"
        )
    scores = pd.read_csv(path, sep="\t", index_col=0)
    missing = [c for c in FAVORITES.values() if c not in scores.columns]
    if missing:
        raise KeyError(f"{path} is missing favourite column(s): {missing}\n"
                       f"available: {list(scores.columns)}")
    out = scores[list(FAVORITES.values())].copy()
    out.columns = list(FAVORITES.keys())
    return out


def run_prerank(scores: pd.Series, gene_sets: dict[str, list[str]],
                *, permutations: int, min_size: int, max_size: int,
                threads: int, seed: int = 42) -> pd.DataFrame:
    """``gp.prerank`` of one score vector against one collection; returns res2d.

    A tiny seeded jitter breaks exact ties (GSEA dislikes them); the ranking is
    sorted high→low so a positive NES = concentration among high-variability genes.
    """
    ranked = scores.dropna().astype(float)
    rng = np.random.default_rng(seed)
    ranked = ranked + rng.normal(0, 1e-9, len(ranked))
    ranked = ranked.sort_values(ascending=False)
    res = gp.prerank(
        rnk=ranked, gene_sets=gene_sets, outdir=None,
        permutation_num=permutations, min_size=min_size, max_size=max_size,
        threads=threads, seed=seed, verbose=False,
    )
    return res.res2d


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--release", default=None,
                    help="DepMap release for the Entrez→symbol header map (default: config default).")
    ap.add_argument("--permutations", type=int, default=1000,
                    help="gene-set permutations per GSEA run (default 1000).")
    ap.add_argument("--threads", type=int, default=8, help="gseapy prerank threads.")
    ap.add_argument("--dry-run", action="store_true",
                    help="100 permutations + isolated 'favorites_pathway_gsea_dry' output dir.")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    t0 = time.time()
    cfg = load_config()

    tables_root = Path("outputs/tables") / APP
    out_dir = tables_root / "favorites_pathway_gsea_dry" if args.dry_run else tables_root
    out_dir.mkdir(parents=True, exist_ok=True)
    permutations = 100 if args.dry_run else args.permutations

    # 1. favourite score vectors (upstream table) -----------------------------
    fav = load_favorite_scores(tables_root)
    universe = set(fav.index)
    logger.info("[%3ds] favourites: %s  (%d genes)", time.time() - t0,
                list(fav.columns), len(universe))

    # 2. gene sets ------------------------------------------------------------
    ent2sym = load_depmap_entrez_symbol_map(args.release, cfg)
    gene_sets, meta = build_gsea_gene_sets(ent2sym, cfg=cfg)
    meta = meta.set_index("gene_set")
    meta["n_in_ranking"] = [len(set(gene_sets[k]) & universe) for k in meta.index]
    by_coll = {c: {k: gene_sets[k] for k in meta.index[meta["collection"] == c]}
               for c in COLLECTIONS}
    logger.info("[%3ds] gene sets by collection: %s", time.time() - t0,
                {c: len(d) for c, d in by_coll.items()})

    # 3. GSEA: 3 favourites × 3 collections (each collection = own FDR universe)
    results: list[pd.DataFrame] = []
    for algo, col in fav.items():
        for coll in COLLECTIONS:
            lo, hi = SIZE_FILTERS[coll]
            res2d = run_prerank(fav[algo], by_coll[coll], permutations=permutations,
                                min_size=lo, max_size=hi, threads=args.threads)
            res2d = res2d.rename(columns={"Term": "set_id"})
            keep = ["set_id"] + [c for c in _RES_COLS if c in res2d.columns]
            res2d = res2d[keep].copy()
            res2d.insert(0, "algorithm", algo)
            res2d.insert(1, "collection", coll)
            results.append(res2d)
            logger.info("[%3ds] %-32s %-9s -> %4d sets scored (min%d/max%d)",
                        time.time() - t0, algo, coll, len(res2d), lo, hi)

    res = pd.concat(results, ignore_index=True)
    # numeric coercion (gseapy returns strings for the stat columns)
    for c in ["ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val"]:
        if c in res.columns:
            res[c] = pd.to_numeric(res[c], errors="coerce")
    # attach provenance
    prov = meta.reset_index()[["gene_set", "collection", "source", "name",
                               "n_genes", "n_in_ranking"]].rename(
        columns={"gene_set": "set_id", "name": "set_name",
                 "n_genes": "set_size", "collection": "coll_meta"})
    res = res.merge(prov.drop(columns=["coll_meta"]), on="set_id", how="left")

    # 4. save -----------------------------------------------------------------
    tested_ids = sorted(set(res["set_id"]))
    meta_out = meta.reset_index()
    meta_out["scored"] = meta_out["gene_set"].isin(tested_ids)
    res_path = out_dir / RESULTS_FILE
    gs_path = out_dir / GENESETS_FILE
    gmt_path = out_dir / GMT_FILE
    res.to_csv(res_path, sep="\t", index=False)
    meta_out.to_csv(gs_path, sep="\t", index=False)
    with gmt_path.open("w", encoding="utf-8") as fh:               # tested sets only
        for sid in tested_ids:
            row = meta.loc[sid]
            desc = f"{row['collection']}|{row['source']}|{row['name']}"
            fh.write("\t".join([sid, desc, *gene_sets[sid]]) + "\n")

    # 5. summary --------------------------------------------------------------
    print("\n" + "=" * 74)
    print(f"Preranked GSEA of favourite variability scores  (perm={permutations})")
    print(f"  genes ranked: {len(universe)}   algorithms: {len(FAVORITES)}   "
          f"collections: {len(COLLECTIONS)}")
    print(f"  sets scored per collection: "
          f"{res.drop_duplicates('set_id').groupby('collection').size().to_dict()}")
    sig = res[res['FDR q-val'] < 0.05]
    print("\n  significant sets (FDR<0.05, positive NES = enriched among high-variability genes):")
    for algo in FAVORITES:
        s = sig[(sig['algorithm'] == algo) & (sig['NES'] > 0)]
        print(f"    {algo:<34} {len(s):4d}  by-collection "
              f"{s.groupby('collection').size().to_dict()}")
        top = s.sort_values('NES', ascending=False).head(3)
        for _, r in top.iterrows():
            nm = str(r['set_name'])[:48]
            print(f"        NES={r['NES']:5.2f} FDR={r['FDR q-val']:.1e} [{r['collection']}] {nm}")
    print(f"\n  saved: {res_path}")
    print(f"         {gs_path}")
    print(f"         {gmt_path}")
    print("=" * 74)
    logger.info("[%3ds] done", time.time() - t0)


if __name__ == "__main__":
    main()
