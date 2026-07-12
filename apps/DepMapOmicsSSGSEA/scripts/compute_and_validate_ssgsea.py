#!/usr/bin/env python
"""Reproduce DepMap's ssGSEA matrix and validate it by correlation.

Pipeline (DepMap 24Q4, ``DATASETS.DEPMAP24Q4``):

1. Load ``OmicsExpressionAllGenesTPMLogp1Profile.csv`` (log2(TPM+1), ProfileID ×
   ``SYMBOL (ENSG…)``); parse to genes × samples; **gene-wise z-score across all
   samples** (DepMap's "z-scores of log2(TPM+1)").
2. Load the human GO gene sets (``HUMAN_GO_TABLE``) and match them to DepMap's
   ``GO_*`` enrichment columns by MSigDB-legacy name (``GO_<UPPER_DESCRIPTION>``);
   write a match audit.
3. Compute ssGSEA over the matched GO sets with **both** backends
   (``numpy`` = faithful ssGSEA2.0 port, ``gseapy`` = gseapy.ssgsea configured to
   ssGSEA2.0 params). Save each sets × samples score matrix (TSV).
4. Load DepMap's actual ssGSEA scores for the matched columns and correlate the
   recomputed scores against them **per cell line** (across gene sets) and **per
   gene set** (across cell lines), Pearson + Spearman, for each backend.
5. Print a summary and save the per-cell-line / per-gene-set correlation tables
   plus the numpy↔gseapy backend-agreement table.

Run from the repo root with ``PYTHONPATH=.``:

    PYTHONPATH=. python apps/DepMapOmicsSSGSEA/scripts/compute_and_validate_ssgsea.py
    # quick smoke run on 60 cell lines:
    PYTHONPATH=. python apps/DepMapOmicsSSGSEA/scripts/compute_and_validate_ssgsea.py --n-samples 60

See ``apps/DepMapOmicsSSGSEA/docs/ssgsea_method.md`` for the method and the known
fidelity caveats (gene-set membership drift; ES vs permutation-NES).
"""
from __future__ import annotations

import argparse
import json
import logging
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from shared_utils.python.config_loader import load_config, require_release_data
from shared_utils.python.geneset_loader import load_geneset
from shared_utils.python import ssgsea as S

logger = logging.getLogger("ssgsea_reproduce")

RELEASE = "DEPMAP24Q4"
APP = "DepMapOmicsSSGSEA"
GENESET_KEY = "HUMAN_GO_TABLE"
GO_PREFIX = "GO_"


# --------------------------------------------------------------------------- #
# Loading (with an optional interim npz cache to speed reruns)
# --------------------------------------------------------------------------- #
def _paths(cfg):
    raw = require_release_data(RELEASE, cfg)
    files = cfg["DATASETS"][RELEASE]["FILES"]
    return {
        "tpm": raw / files["EXPRESSION_TPM_ALL_GENES_PROFILE"],
        "ssgsea": raw / files["EXPRESSION_GENE_SET_ENRICHMENT_PROFILE"],
        "interim": Path(cfg["DIRECTORIES"]["DATA_INTERIM"]) / APP,
        "tables": Path("outputs/tables") / APP,
        "figures": Path("outputs/figures") / APP,
    }


def load_expression(tpm_path: Path, interim: Path, use_cache: bool) -> pd.DataFrame:
    """Genes × samples log2(TPM+1), symbol index, dup symbols collapsed by mean."""
    cache = interim / "tpm_all_genes_by_symbol.npz"
    if use_cache and cache.is_file():
        logger.info("Loading expression from cache %s", cache)
        z = np.load(cache, allow_pickle=True)
        return pd.DataFrame(z["values"], index=z["genes"].astype(str),
                            columns=z["samples"].astype(str))
    logger.info("Reading %s (~1GB, ~25s)", tpm_path.name)
    raw = pd.read_csv(tpm_path, index_col=0)
    expr = S.parse_expression_symbols(raw, orient="samples_by_genes", collapse="mean")
    expr = expr.astype(np.float32)
    if use_cache:
        interim.mkdir(parents=True, exist_ok=True)
        np.savez(cache, values=expr.to_numpy(), genes=np.asarray(expr.index, object),
                 samples=np.asarray(expr.columns, object))
        logger.info("Cached expression -> %s", cache)
    return expr


def load_ground_truth(ssgsea_path: Path, matched_cols: list[str], interim: Path,
                      use_cache: bool) -> pd.DataFrame:
    """DepMap ssGSEA scores (samples × matched GO columns)."""
    cache = interim / "ssgsea_ground_truth_matched.npz"
    if use_cache and cache.is_file():
        z = np.load(cache, allow_pickle=True)
        gt = pd.DataFrame(z["values"], index=z["rows"].astype(str),
                          columns=z["cols"].astype(str))
        if set(matched_cols).issubset(gt.columns):
            return gt[matched_cols]
        logger.info("Cache columns differ from current match; re-reading ground truth")
    idx_col = pd.read_csv(ssgsea_path, nrows=0).columns[0]
    logger.info("Reading ground-truth ssGSEA (%d matched cols)", len(matched_cols))
    gt = pd.read_csv(ssgsea_path, index_col=0, usecols=[idx_col] + matched_cols)
    gt = gt.astype(np.float32)
    if use_cache:
        interim.mkdir(parents=True, exist_ok=True)
        np.savez(cache, values=gt.to_numpy(), rows=np.asarray(gt.index, object),
                 cols=np.asarray(gt.columns, object))
    return gt


# --------------------------------------------------------------------------- #
# Correlation helpers
# --------------------------------------------------------------------------- #
def _corr(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3 or np.std(a[ok]) == 0 or np.std(b[ok]) == 0:
        return (np.nan, np.nan)
    return (float(spearmanr(a[ok], b[ok])[0]), float(pearsonr(a[ok], b[ok])[0]))


def correlate(pred: pd.DataFrame, truth: pd.DataFrame):
    """Correlate two sets × samples frames per cell line and per gene set.

    Returns ``(per_line_df, per_set_df)`` with Spearman/Pearson columns.
    """
    sets = pred.index.intersection(truth.index)
    samples = pred.columns.intersection(truth.columns)
    P = pred.loc[sets, samples]
    T = truth.loc[sets, samples]

    per_line = pd.DataFrame(
        [(_corr(P[s].to_numpy(), T[s].to_numpy())) for s in samples],
        index=pd.Index(samples, name="ProfileID"), columns=["spearman", "pearson"])
    per_set = pd.DataFrame(
        [(_corr(P.loc[g].to_numpy(), T.loc[g].to_numpy())) for g in sets],
        index=pd.Index(sets, name="gene_set"), columns=["spearman", "pearson"])
    return per_line, per_set


def _describe(series: pd.Series) -> dict:
    s = series.dropna()
    return dict(n=int(s.size), median=float(s.median()), mean=float(s.mean()),
                min=float(s.min()), max=float(s.max()),
                frac_gt_0_5=float((s > 0.5).mean()), frac_lt_0=float((s < 0).mean()))


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--backends", nargs="+", default=["numpy", "gseapy"],
                    choices=["numpy", "gseapy"], help="ssGSEA backends to run.")
    ap.add_argument("--n-samples", type=int, default=None,
                    help="Score only the first N cell lines (default: all 1690).")
    ap.add_argument("--z-axis", default="gene", choices=["gene", "sample"],
                    help="Z-score axis (gene-wise across samples = DepMap; default).")
    ap.add_argument("--weight", type=float, default=S.DEFAULT_WEIGHT)
    ap.add_argument("--min-overlap", type=int, default=S.DEFAULT_MIN_OVERLAP)
    ap.add_argument("--max-size", type=int, default=S.DEFAULT_MAX_SIZE)
    ap.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 4))
    ap.add_argument("--no-cache", action="store_true",
                    help="Do not read/write the interim npz caches.")
    ap.add_argument("--no-save-scores", action="store_true",
                    help="Skip writing the (large) sets × samples score matrices.")
    ap.add_argument("--out-format", default="tsv", choices=["tsv", "csv"])
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    t0 = time.time()
    cfg = load_config()
    paths = _paths(cfg)
    for d in (paths["interim"], paths["tables"], paths["figures"]):
        d.mkdir(parents=True, exist_ok=True)
    sep = "\t" if args.out_format == "tsv" else ","
    ext = args.out_format
    use_cache = not args.no_cache

    def elapsed():
        return f"[{time.time() - t0:5.0f}s]"

    # 1. gene sets -> match to DepMap GO_ columns -----------------------------
    go = load_geneset(GENESET_KEY)
    depmap_go_cols = [c for c in pd.read_csv(paths["ssgsea"], nrows=0).columns[1:]
                      if c.startswith(GO_PREFIX)]
    match = S.map_collection_to_columns(go, depmap_go_cols, prefix=GO_PREFIX)
    logger.info("%s GO terms=%d  DepMap GO cols=%d  matched=%d",
                elapsed(), len(go), len(depmap_go_cols), match.n_matched)
    audit_path = paths["tables"] / f"geneset_match_audit.{ext}"
    match.audit.to_csv(audit_path, sep=sep, index=False)
    pd.Series(match.unmatched_targets, name="unmatched_depmap_go_column").to_csv(
        paths["tables"] / f"unmatched_depmap_go_columns.{ext}", sep=sep, index=False)

    # 2. expression -> z-score ------------------------------------------------
    expr = load_expression(paths["tpm"], paths["interim"], use_cache).astype(np.float64)
    zexpr = S.zscore(expr, axis=args.z_axis)
    logger.info("%s z-scored (%s) expression -> %s", elapsed(), args.z_axis, zexpr.shape)

    samples = list(zexpr.columns[:args.n_samples]) if args.n_samples else list(zexpr.columns)
    zsub = zexpr[samples]

    # 3. compute ssGSEA with each backend + save score matrices ---------------
    scores: dict[str, pd.DataFrame] = {}
    for backend in args.backends:
        logger.info("%s computing ssGSEA backend=%s ...", elapsed(), backend)
        kw = dict(weight=args.weight, min_overlap=args.min_overlap, max_size=args.max_size)
        if backend == "gseapy":
            kw["threads"] = args.threads
        scores[backend] = S.run_ssgsea(zsub, match.gene_sets, method=backend, **kw)
        logger.info("%s   backend=%s -> %s", elapsed(), backend, scores[backend].shape)
        if not args.no_save_scores:
            p = paths["tables"] / f"ssgsea_scores_{backend}.{ext}"
            scores[backend].to_csv(p, sep=sep)
            logger.info("%s   saved %s", elapsed(), p)

    # 4. ground truth ---------------------------------------------------------
    matched_cols = sorted(match.gene_sets)
    gt = load_ground_truth(paths["ssgsea"], matched_cols, paths["interim"], use_cache)
    gt = gt.loc[gt.index.intersection(samples)]
    truth = gt.T  # sets × samples
    assert set(samples).issuperset(set(truth.columns)), "sample/profile misalignment"

    # 5. correlate each backend against ground truth --------------------------
    summary = {"release": RELEASE, "n_cell_lines": len(samples),
               "n_matched_gene_sets": match.n_matched, "z_axis": args.z_axis,
               "weight": args.weight, "backends": {}}
    per_line_all, per_set_all = {}, {}
    for backend, sc in scores.items():
        per_line, per_set = correlate(sc, truth)
        per_line_all[backend] = per_line
        per_set_all[backend] = per_set
        summary["backends"][backend] = {
            "per_cell_line": {"spearman": _describe(per_line["spearman"]),
                              "pearson": _describe(per_line["pearson"])},
            "per_gene_set": {"spearman": _describe(per_set["spearman"]),
                             "pearson": _describe(per_set["pearson"])},
        }

    # backend agreement (numpy vs gseapy), if both present
    if len(scores) == 2:
        b1, b2 = args.backends[0], args.backends[1]
        common = scores[b1].index.intersection(scores[b2].index)
        a = scores[b1].loc[common, samples].to_numpy().ravel()
        b = scores[b2].loc[common, samples].to_numpy().ravel()
        summary["backend_agreement"] = {"pair": [b1, b2], **dict(zip(
            ["spearman", "pearson"], _corr(a, b)))}

    # 6. save correlation matrices + summary ----------------------------------
    per_line_wide = pd.concat({b: df for b, df in per_line_all.items()}, axis=1)
    per_set_wide = pd.concat({b: df for b, df in per_set_all.items()}, axis=1)
    per_line_wide.columns = [f"{b}_{m}" for b, m in per_line_wide.columns]
    per_set_wide.columns = [f"{b}_{m}" for b, m in per_set_wide.columns]
    per_line_wide.to_csv(paths["tables"] / f"correlation_per_cell_line.{ext}", sep=sep)
    # per-set: attach set size from the audit for drift interpretation
    matched_audit = match.audit[match.audit["matched"]].copy()
    matched_audit["col"] = matched_audit["term"].map(
        lambda n: S.msigdb_legacy_name(n, prefix=GO_PREFIX))
    sizes = matched_audit.groupby("col")["n_genes"].max()
    per_set_wide = per_set_wide.join(sizes.rename("n_genes_local"))
    per_set_wide.to_csv(paths["tables"] / f"correlation_per_gene_set.{ext}", sep=sep)

    with open(paths["tables"] / "correlation_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    # 7. print summary --------------------------------------------------------
    _print_summary(summary)
    logger.info("%s DONE. Tables in %s", elapsed(), paths["tables"])


def _print_summary(summary: dict):
    print("\n" + "=" * 74)
    print(f"ssGSEA reproduction — DepMap {summary['release']}  "
          f"({summary['n_cell_lines']} cell lines × {summary['n_matched_gene_sets']} "
          f"matched GO sets, z-axis={summary['z_axis']})")
    print("=" * 74)
    for backend, b in summary["backends"].items():
        print(f"\n[{backend}]")
        for level, label in (("per_cell_line", "PER CELL LINE (across gene sets)"),
                             ("per_gene_set", "PER GENE SET (across cell lines)")):
            sp, pe = b[level]["spearman"], b[level]["pearson"]
            print(f"  {label}")
            print(f"    Spearman  median={sp['median']:.3f}  mean={sp['mean']:.3f}  "
                  f"min={sp['min']:.3f}  max={sp['max']:.3f}  frac>0.5={sp['frac_gt_0_5']:.2f}")
            print(f"    Pearson   median={pe['median']:.3f}  mean={pe['mean']:.3f}  "
                  f"min={pe['min']:.3f}  max={pe['max']:.3f}")
    if "backend_agreement" in summary:
        ba = summary["backend_agreement"]
        print(f"\n[backend agreement] {ba['pair'][0]} vs {ba['pair'][1]}: "
              f"Spearman={ba['spearman']:.4f}  Pearson={ba['pearson']:.4f}")
    print("\nNote: per-gene-set >> per-cell-line correlation is the expected signature")
    print("of gene-set membership drift (2024 GO vs DepMap's legacy MSigDB C5) plus the")
    print("skipped per-set permutation-NES normalization. See docs/ssgsea_method.md.")
    print("=" * 74)


if __name__ == "__main__":
    main()
