#!/usr/bin/env python
"""Compare ES vs NES normalization against DepMap, with the R ssGSEA2.0 oracle.

Answers two questions on a subset (default 30 cell lines × 300 matched GO sets,
so the slow R permutation-NES is tractable):

1. **Did DepMap output ES or NES?** Correlate our numpy ES, our numpy NES, the
   real R ssGSEA2.0 ES, and the real R NES (``nperm``) against DepMap's actual
   scores — per cell line and per gene set.
2. **Are the Python backends faithful?** Cross-check numpy ES vs R ES and numpy
   NES vs R NES.

The R oracle is optional (``--rscript-dir``); without it, only the Python ES/NES
comparison runs. Run from the repo root with ``PYTHONPATH=.``:

    PYTHONPATH=. python apps/DepMapOmicsSSGSEA/scripts/compare_normalization.py \
        --rscript-dir /path/to/ssGSEA2.0 --n-samples 30 --n-sets 300 --nperm 1000
"""
from __future__ import annotations

import argparse
import json
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from shared_utils.python.config_loader import load_config, require_release_data
from shared_utils.python.geneset_loader import load_geneset
from shared_utils.python import ssgsea as S
from shared_utils.python import ssgsea_r_oracle as RO

logger = logging.getLogger("compare_norm")
RELEASE, APP = "DEPMAP24Q4", "DepMapOmicsSSGSEA"


def _corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3 or np.std(a[ok]) == 0 or np.std(b[ok]) == 0:
        return np.nan, np.nan
    return float(spearmanr(a[ok], b[ok])[0]), float(pearsonr(a[ok], b[ok])[0])


def vs_truth(pred: pd.DataFrame, truth: pd.DataFrame, samples):
    sets = pred.index.intersection(truth.index)
    P, T = pred.loc[sets, samples], truth.loc[sets, samples]
    pl = np.array([_corr(P[s].to_numpy(), T[s].to_numpy()) for s in samples])
    ps = np.array([_corr(P.loc[g].to_numpy(), T.loc[g].to_numpy()) for g in sets])
    return {
        "per_cell_line_spearman": float(np.nanmedian(pl[:, 0])),
        "per_cell_line_pearson": float(np.nanmedian(pl[:, 1])),
        "per_gene_set_spearman": float(np.nanmedian(ps[:, 0])),
        "n_sets": int(len(sets)),
    }


def agree(a: pd.DataFrame, b: pd.DataFrame, samples):
    sets = a.index.intersection(b.index)
    x = a.loc[sets, samples].to_numpy().ravel()
    y = b.loc[sets, samples].to_numpy().ravel()
    return _corr(x, y)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rscript-dir", default=None,
                    help="Checked-out ssGSEA2.0 repo (enables the R oracle).")
    ap.add_argument("--n-samples", type=int, default=30)
    ap.add_argument("--n-sets", type=int, default=300)
    ap.add_argument("--nperm", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    t0 = time.time()
    cfg = load_config()
    raw = require_release_data(RELEASE, cfg)
    files = cfg["DATASETS"][RELEASE]["FILES"]
    interim = Path(cfg["DIRECTORIES"]["DATA_INTERIM"]) / APP
    tables = Path("outputs/tables") / APP
    tables.mkdir(parents=True, exist_ok=True)
    ssgsea_csv = raw / files["EXPRESSION_GENE_SET_ENRICHMENT_PROFILE"]

    # match GO -> DepMap columns
    go = load_geneset("HUMAN_GO_TABLE")
    depmap_go = [c for c in pd.read_csv(ssgsea_csv, nrows=0).columns[1:] if c.startswith("GO_")]
    match = S.map_collection_to_columns(go, depmap_go, prefix="GO_")

    # subset gene sets (seeded random) so the R permutation-NES is tractable
    rng = np.random.default_rng(args.seed)
    all_names = sorted(match.gene_sets)
    keep = sorted(rng.choice(all_names, size=min(args.n_sets, len(all_names)), replace=False))
    gene_sets = {k: match.gene_sets[k] for k in keep}

    # expression (interim cache) -> z-score
    zc = np.load(interim / "tpm_all_genes_by_symbol.npz", allow_pickle=True)
    expr = pd.DataFrame(zc["values"], index=zc["genes"].astype(str),
                        columns=zc["samples"].astype(str)).astype(np.float64)
    zexpr = S.zscore(expr, axis="gene")

    # ground truth
    gc = np.load(interim / "ssgsea_ground_truth_matched.npz", allow_pickle=True)
    gt = pd.DataFrame(gc["values"], index=gc["rows"].astype(str), columns=gc["cols"].astype(str))
    samples = list(gt.index[:args.n_samples])
    sub = zexpr[samples]
    truth = gt.loc[samples, [c for c in keep if c in gt.columns]].T
    logger.info("[%3ds] setup: %d cells x %d sets", time.time() - t0, len(samples), len(gene_sets))

    variants = {}
    variants["numpy_ES"] = S.ssgsea_numpy(sub, gene_sets, score_type="ES", progress_every=0)
    variants["numpy_NES"] = S.ssgsea_numpy(sub, gene_sets, score_type="NES",
                                           nperm=200, seed=args.seed, progress_every=0)
    logger.info("[%3ds] Python ES/NES done", time.time() - t0)

    if args.rscript_dir:
        ok, msg = RO.oracle_available(args.rscript_dir)
        if not ok:
            logger.warning("R oracle unavailable (%s); skipping R runs", msg)
        else:
            variants["R_ES"] = RO.run_ssgsea2_cli(
                sub, gene_sets, args.rscript_dir, interim / "oracle_es",
                score_type="ES", nperm=0, timeout=7200)
            logger.info("[%3ds] R ES done", time.time() - t0)
            variants["R_NES"] = RO.run_ssgsea2_cli(
                sub, gene_sets, args.rscript_dir, interim / "oracle_nes",
                score_type="NES", nperm=args.nperm, timeout=14400)
            logger.info("[%3ds] R NES (nperm=%d) done", time.time() - t0, args.nperm)

    # correlations vs DepMap
    result = {"n_cell_lines": len(samples), "n_gene_sets": len(gene_sets),
              "nperm_R": args.nperm, "vs_depmap": {}, "cross_check": {}}
    for name, df in variants.items():
        result["vs_depmap"][name] = vs_truth(df, truth, samples)
    if "R_ES" in variants:
        sp, pe = agree(variants["numpy_ES"], variants["R_ES"], samples)
        result["cross_check"]["numpy_ES_vs_R_ES"] = {"spearman": sp, "pearson": pe}
    if "R_NES" in variants:
        sp, pe = agree(variants["numpy_NES"], variants["R_NES"], samples)
        result["cross_check"]["numpy_NES_vs_R_NES"] = {"spearman": sp, "pearson": pe}

    (tables / "normalization_comparison.json").write_text(json.dumps(result, indent=2))

    # print
    print("\n" + "=" * 72)
    print(f"ES vs NES vs DepMap  ({result['n_cell_lines']} cells x {result['n_gene_sets']} "
          f"GO sets; R nperm={args.nperm})")
    print("=" * 72)
    print(f"{'variant':10s} {'per-cell-line ρ':>16s} {'(Pearson)':>10s} {'per-gene-set ρ':>16s}")
    for name, m in result["vs_depmap"].items():
        print(f"{name:10s} {m['per_cell_line_spearman']:>16.3f} "
              f"{m['per_cell_line_pearson']:>10.3f} {m['per_gene_set_spearman']:>16.3f}")
    if result["cross_check"]:
        print("\nBackend faithfulness (Python vs real R):")
        for k, v in result["cross_check"].items():
            print(f"  {k}: Spearman={v['spearman']:.4f} Pearson={v['pearson']:.4f}")
    print("=" * 72)
    logger.info("[%3ds] done -> %s", time.time() - t0, tables / "normalization_comparison.json")


if __name__ == "__main__":
    main()
