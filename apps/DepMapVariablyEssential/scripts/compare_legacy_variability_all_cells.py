"""
Compare every **legacy** variable-essentiality variant across **all cell lines**.

This is the all-cells sibling of the boundary-band + overlap engine used by the
Static / Dynamic algorithms (``modules/legacy_variability.py``), and the legacy
counterpart of ``compare_posterior_variability_all_cells.py``. The legacy engine
scores each gene by the mean of three fractional ranks -- **Overlap** (mass of the
gene's across-line effect distribution inside the transition band ``[b2, b1]``),
**Std** (cross-line dispersion), and **Uniformity** (Wasserstein distance from a
uniform reference). Only the Overlap third depends on the decision boundaries, so
its two tunable knobs are:

  * **boundary method** -- how ``(b0, b1, b2)`` is estimated from the common-essential
    / non-essential controls (``midpoint`` equal-density crossing, or ``posterior`` with
    a density model and, optionally, a data-driven mixture prior), and
  * **overlap metric** -- ``alpha`` (in-band count with a centering penalty) or ``beta``
    (KDE density-mass ratio inside the band).

The variant set is ``{method} x {overlap}`` -> ``len(METHODS) x 2`` variants named
``Legacy_<method>_<overlap>``. Unlike the myeloid comparison there is no Static/Dynamic
split: on the full cohort both the boundary-estimation cohort and the scoring cohort are
the same (all cell lines), so the two collapse to one. Boundaries are computed once per
method (Std/Uniformity are boundary-independent) and reused across both overlap metrics.

All variants share one gene axis (the release's effect-matrix columns) and one set of
control gene sets (the exact cached sets from the PCA all-cells run, so GSEA is
comparable across the PCA / posterior / legacy families).

Outputs (consumed by ``compare_legacy_variability_all_cells.ipynb``):
    All_Legacy_Variants_AllCells_GSEA_Results.tsv       long: Algorithm, GeneSet, ES/NES/PValue/FDR
    All_Legacy_Variants_AllCells_Variability_Scores.tsv wide: SYMBOL + <variant>_score
    All_Legacy_Variants_AllCells_GSEA_Scores.tsv        wide: SYMBOL + <variant>_GSEAScore
    All_Legacy_Variants_AllCells_Boundaries.tsv         per method: b0, b1, b2, band width, n controls
Per-variant artifacts (resumable, atomic) under legacy_all_cells/{results,gsea_parts};
boundaries are cached in legacy_all_cells/boundaries.json.

Run from the repo root:
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_legacy_variability_all_cells.py
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_legacy_variability_all_cells.py --dry-run
"""

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import gseapy as gp

root_dir = Path(__file__).resolve().parent.parent.parent.parent
sys.path.append(str(root_dir))

from shared_utils.python.config_loader import load_config, get_default_release, require_release_data
from apps.DepMapVariablyEssential.modules.decision_boundaries import calculate_boundaries, _subsample
from apps.DepMapVariablyEssential.modules.legacy_variability import calculate_variability

# Per-class deterministic subsample of the pooled control effect scores used for the
# density fits (b0/b1/b2). Over the full cohort each control class pools ~1.4M points;
# a 1D density is vastly over-sampled there, so a seeded 150k-point subsample gives
# essentially identical crossings while making the KDE / skew-normal / Student-t fits
# tractable. The mixture-prior population is left full and capped internally by the
# estimator (``_subsample`` at 100k) so pi_E matches the other all-cells runs.
CONTROL_CAP = 150_000

# (label, boundary method, method params). Labels are underscore-free so the
# companion notebook can split ``Legacy_<method>_<overlap>`` on the last "_".
# Mirrors the boundary_variants curated in compare_all_algorithms_myeloid.py.
METHODS = [
    ("Midpoint",    "midpoint",  {}),
    ("Post",        "posterior", {}),
    ("PostKDE",     "posterior", {"posterior_model": "kde"}),
    ("PostMixGMM",  "posterior", {"posterior_model": "gaussian", "posterior_prior": "mixture"}),
    ("PostMixKDE",  "posterior", {"posterior_model": "kde",      "posterior_prior": "mixture"}),
    ("PostMixSkew", "posterior", {"posterior_model": "skewnorm", "posterior_prior": "mixture"}),
    ("PostMixT",    "posterior", {"posterior_model": "t",        "posterior_prior": "mixture"}),
]
OVERLAPS = ["alpha", "beta"]

SCORES_FILE = "All_Legacy_Variants_AllCells_Variability_Scores.tsv"
GSEA_RESULTS_FILE = "All_Legacy_Variants_AllCells_GSEA_Results.tsv"
GSEA_SCORES_FILE = "All_Legacy_Variants_AllCells_GSEA_Scores.tsv"
BOUNDARIES_FILE = "All_Legacy_Variants_AllCells_Boundaries.tsv"


def _atomic_save(final_path, write_fn):
    """Write ``final_path`` atomically (temp file + ``os.replace``)."""
    final_path = Path(final_path)
    tmp = final_path.with_name(f".{final_path.name}.partial")
    write_fn(tmp)
    os.replace(tmp, final_path)


# --------------------------------------------------------------------------- #
# Data
# --------------------------------------------------------------------------- #
def load_data(release, cfg, dry_run=False):
    """Load the effect matrix and the cached control gene sets.

    Returns ``(effect_df, gene_sets, ess, non_ess)`` where ``gene_sets`` is the
    GSEA dict (strongly_selective / essential / non_essential) and ``ess`` /
    ``non_ess`` are the control symbol lists that feed the boundary estimation.
    """
    raw_dir = Path(cfg["DIRECTORIES"][f"DATA_RAW_{release}"])
    files = cfg["DATASETS"][release]["FILES"]

    print("Loading CRISPRGeneEffect.csv...")
    effect_df = pd.read_csv(raw_dir / files["CRISPR_GENE_EFFECT"], index_col=0)
    effect_df.columns = [c.split()[0] for c in effect_df.columns]
    effect_df = effect_df.loc[:, ~effect_df.columns.duplicated()]
    print(f"  {effect_df.shape[0]} cell lines x {effect_df.shape[1]} genes")

    # Reuse the exact control gene sets cached by the PCA all-cells run so GSEA
    # backgrounds match across the PCA / posterior / legacy families.
    cg_path = Path("outputs/tables/DepMapVariablyEssential/pca_all_cells/control_gene_sets.json")
    if not cg_path.exists():
        raise FileNotFoundError(
            f"Expected cached control gene sets at {cg_path}. Run "
            "compare_pca_algorithms_all_cells.py first (it produces them)."
        )
    cg = json.load(open(cg_path))
    genes = set(effect_df.columns)
    gene_sets = {k: sorted(set(cg[k]) & genes)
                 for k in ("strongly_selective", "essential", "non_essential")}
    print(f"  control gene sets: ess={len(gene_sets['essential'])}, "
          f"non={len(gene_sets['non_essential'])}, ssd={len(gene_sets['strongly_selective'])}")

    if dry_run:
        rng = np.random.default_rng(42)
        keep = set().union(*gene_sets.values())
        pool = [g for g in effect_df.columns if g not in keep]
        keep |= set(rng.choice(pool, size=min(2000, len(pool)), replace=False))
        keep = [g for g in effect_df.columns if g in keep]
        effect_df = effect_df[keep]
        print(f"  [dry-run] restricted to {len(keep)} genes")

    return effect_df, gene_sets, gene_sets["essential"], gene_sets["non_essential"]


# --------------------------------------------------------------------------- #
# Boundaries (one (b0, b1, b2) per method, cached)
# --------------------------------------------------------------------------- #
def compute_boundaries(effect_df, cohort, ess, non_ess, cache_path, dry_run=False):
    """Estimate ``(b0, b1, b2)`` once per boundary method over the full cohort.

    Cached to ``cache_path`` keyed by (release gene count, cohort size, dry_run) so a
    rerun on the same data loads instantly; the cheap part is the scoring loop, not this.
    """
    key = {"n_genes": int(effect_df.shape[1]), "n_lines": len(cohort),
           "dry_run": bool(dry_run), "control_cap": CONTROL_CAP}
    if cache_path.exists():
        cache = json.load(open(cache_path))
        if cache.get("key") == key:
            print("Loaded cached boundaries.")
            return {lbl: tuple(v) for lbl, v in cache["boundaries"].items()}
        print("Cached boundary key differs; recomputing.")

    # Pool the control effect scores over the cohort (deterministic sorted axes,
    # mirroring compute_boundaries_from_sets), then subsample the density-fit arrays.
    valid_cohort = sorted(set(cohort) & set(effect_df.index))
    ess_cols = sorted(set(ess) & set(effect_df.columns))
    non_cols = sorted(set(non_ess) & set(effect_df.columns))

    def _pool(cols):
        v = effect_df.loc[valid_cohort, cols].values.flatten()
        return v[~np.isnan(v)]

    df_ess = _subsample(_pool(ess_cols), cap=CONTROL_CAP)
    df_non = _subsample(_pool(non_cols), cap=CONTROL_CAP)
    # Full pooled population for any mixture prior (the estimator caps it to 100k).
    population = _pool(list(effect_df.columns))
    print(f"  pooled controls: ess={len(df_ess)} (of >= {CONTROL_CAP}), non={len(df_non)}; "
          f"population={len(population)}")

    boundaries = {}
    print("Computing boundaries per method (all cell lines)...")
    for label, method, params in METHODS:
        pop = population if str(params.get("posterior_prior", "")).lower().startswith("mixture") else None
        b0, b1, b2 = calculate_boundaries(df_non, df_ess, method=method, population=pop, **params)
        boundaries[label] = (float(b0), float(b1), float(b2))
        print(f"  {label:11s} [{method}] -> b0={b0:.4f}  b1={b1:.4f}  b2={b2:.4f}  "
              f"band={abs(b1 - b2):.4f}")

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    json.dump({"key": key, "boundaries": boundaries}, open(cache_path, "w"))
    return boundaries


# --------------------------------------------------------------------------- #
# GSEA
# --------------------------------------------------------------------------- #
def run_gsea(scores: pd.Series, gene_sets: dict, permutations: int):
    """``gseapy.prerank`` of a (gene -> variability score) Series; high = more variable."""
    ranked = scores.dropna()
    rng = np.random.default_rng(42)
    ranked = ranked + rng.normal(0, 1e-9, len(ranked))
    res = gp.prerank(
        rnk=ranked.sort_values(ascending=False), gene_sets=gene_sets, outdir=None,
        permutation_num=permutations, min_size=1, max_size=100000,
        pheno_pos="Pos", seed=42, verbose=False,
    )
    return res.res2d


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(
        description="Compare legacy variability variants across all cell lines (boundary method x overlap metric).")
    ap.add_argument("--dry-run", action="store_true", help="Small gene subset + few permutations.")
    args = ap.parse_args()
    permutations = 100 if args.dry_run else 1000

    print("=" * 70)
    print("=== Legacy-variability variants across ALL cell lines (method x overlap) ===")

    cfg = load_config()
    release = get_default_release(cfg)
    require_release_data(release, cfg)

    out_dir = root_dir / "outputs/tables/DepMapVariablyEssential"
    base = out_dir / ("legacy_all_cells_dry" if args.dry_run else "legacy_all_cells")
    results_dir, gsea_dir = base / "results", base / "gsea_parts"
    for d in (results_dir, gsea_dir):
        d.mkdir(parents=True, exist_ok=True)

    effect_df, gene_sets, ess, non_ess = load_data(release, cfg, dry_run=args.dry_run)
    cohort = effect_df.index.tolist()
    gene_axis = list(effect_df.columns)

    boundaries = compute_boundaries(
        effect_df, cohort, ess, non_ess, base / "boundaries.json", dry_run=args.dry_run
    )

    variants = [(f"Legacy_{label}_{overlap}", label, overlap)
                for label, _, _ in METHODS for overlap in OVERLAPS]
    print(f"\nEnumerated {len(variants)} variants ({len(METHODS)} methods x {len(OVERLAPS)} overlaps).\n")

    for i, (name, label, overlap) in enumerate(variants, 1):
        rpath = results_dir / f"{name}_results.tsv"
        gpath = gsea_dir / f"{name}_gsea.tsv"
        if rpath.exists() and gpath.exists():
            print(f"[{i}/{len(variants)}] {name}: already complete, skipping")
            continue
        print(f"[{i}/{len(variants)}] {name} ...")
        b0, b1, b2 = boundaries[label]
        df_var = calculate_variability(effect_df, cohort, b0, b1, b2, overlap_metric=overlap)
        scores = df_var.set_index("SYMBOL")["score_"].reindex(gene_axis)
        _atomic_save(rpath, lambda p: scores.rename("score").rename_axis("SYMBOL")
                     .reset_index().to_csv(p, sep="\t", index=False))
        gsea = run_gsea(scores, gene_sets, permutations)
        gout = pd.DataFrame({
            "Algorithm": name, "GeneSet": gsea["Term"].values,
            "ES": gsea["ES"].values, "NES": gsea["NES"].values,
            "PValue": gsea["NOM p-val"].values, "FDR": gsea["FDR q-val"].values,
        })
        _atomic_save(gpath, lambda p: gout.to_csv(p, sep="\t", index=False))

    # ------------------------------------------------------------------ #
    # Assemble combined outputs. Dry-run stays in its own subdir.
    # ------------------------------------------------------------------ #
    combined_dir = base if args.dry_run else out_dir
    print("\nAssembling combined outputs...")

    scores_wide = pd.DataFrame({"SYMBOL": gene_axis})
    for name, *_ in variants:
        rp = results_dir / f"{name}_results.tsv"
        if not rp.exists():
            continue
        rdf = pd.read_csv(rp, sep="\t").set_index("SYMBOL")["score"]
        scores_wide[f"{name}_score"] = scores_wide["SYMBOL"].map(rdf)
    _atomic_save(combined_dir / SCORES_FILE, lambda p: scores_wide.to_csv(p, sep="\t", index=False))
    gsea_scores = scores_wide.rename(
        columns={c: c.replace("_score", "_GSEAScore") for c in scores_wide.columns if c.endswith("_score")})
    _atomic_save(combined_dir / GSEA_SCORES_FILE, lambda p: gsea_scores.to_csv(p, sep="\t", index=False))

    # Key the GSEA combine off the enumerated variants (not a glob) so it stays
    # symmetric with scores_wide: a stale part from a shrunk variant set can never
    # leak an orphan Algorithm row that has no matching score column.
    gparts = [pd.read_csv(gsea_dir / f"{name}_gsea.tsv", sep="\t")
              for name, *_ in variants if (gsea_dir / f"{name}_gsea.tsv").exists()]
    combined = pd.concat(gparts, ignore_index=True)
    _atomic_save(combined_dir / GSEA_RESULTS_FILE, lambda p: combined.to_csv(p, sep="\t", index=False))

    bnd_df = pd.DataFrame(
        [{"method": label, "boundary_method": method,
          "params": json.dumps(params, sort_keys=True),
          "b0": boundaries[label][0], "b1": boundaries[label][1], "b2": boundaries[label][2],
          "band_width": abs(boundaries[label][1] - boundaries[label][2]),
          "n_ess": len(ess), "n_non": len(non_ess), "n_cohort": len(cohort)}
         for label, method, params in METHODS])
    _atomic_save(combined_dir / BOUNDARIES_FILE, lambda p: bnd_df.to_csv(p, sep="\t", index=False))

    # ------------------------------------------------------------------ #
    # Console summary.
    # ------------------------------------------------------------------ #
    print("\nPipeline completed.")
    print(f"  Scores:      {combined_dir / SCORES_FILE}")
    print(f"  GSEA results:{combined_dir / GSEA_RESULTS_FILE}")
    print(f"  Boundaries:  {combined_dir / BOUNDARIES_FILE}")

    print("\n--- GSEA NES (strongly_selective = positive control for variable essentiality) ---")
    piv = combined.pivot_table(index="Algorithm", columns="GeneSet", values="NES")
    piv = piv.reindex([n for n, *_ in variants if n in piv.index])
    print(piv.round(3).to_string())


if __name__ == "__main__":
    main()
