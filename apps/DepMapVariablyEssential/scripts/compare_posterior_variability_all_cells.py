"""
Compare every posterior-transform variable-essentiality variant across **all cell lines**,
over **three posterior datasets at once**.

This is the all-cells sibling of ``compare_posterior_variability_myeloid.py``. The scoring
module (``modules/posterior_variability.py``) takes a posterior matrix and scores each
gene's cross-line variability; here we run **every registry scorer on three different
posteriors** and compare them head-to-head:

  * **global**  — the global mixture-KDE posterior (one fit over all cell lines),
  * **perline** — the per-cell-line mixture-KDE posterior (an independent fit per line),
  * **depmap**  — DepMap's released ``CRISPRGeneDependency.csv`` (their own probability).

All three are already-computed posterior matrices (the two mixture-KDE ones from
``transform_geneeffect_to_posterior.py``; the DepMap one is a raw release file), so this
script does not fit anything -- it loads, aligns, gates, scores, and evaluates. Each arm
gets its **own** gate (``b0 = 0.5`` by construction; fixed margin ``TAIL``). The variant
set is ``{arm} x {scorer}`` -> 3 x len(SCORE_METHODS) variants named
``Posterior_<arm>_<scorer>``.

Outputs (consumed by ``compare_posterior_variability_all_cells.ipynb``):
    All_Posterior_Variants_AllCells_GSEA_Results.tsv     long: Algorithm, GeneSet, ES/NES/PValue/FDR
    All_Posterior_Variants_AllCells_Variability_Scores.tsv  wide: SYMBOL + <variant>_score
    All_Posterior_Variants_AllCells_GateThresholds.tsv   per arm: b0, p_non, p_ess, tail, n_gated
Per-variant artifacts (resumable, atomic) under posterior_all_cells/{results,gsea_parts}.

Run from the repo root:
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_posterior_variability_all_cells.py
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_posterior_variability_all_cells.py --dry-run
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
from apps.DepMapVariablyEssential.modules.posterior_variability import (
    gate_thresholds,
    gate_counts,
    gate_mask,
    compute_posterior_variability,
    SCORE_METHODS,
)

K = 3
TAIL = 0.1
EPS = 1e-3
ARMS = ["global", "perline", "depmap"]

SCORES_FILE = "All_Posterior_Variants_AllCells_Variability_Scores.tsv"
GSEA_RESULTS_FILE = "All_Posterior_Variants_AllCells_GSEA_Results.tsv"
GSEA_SCORES_FILE = "All_Posterior_Variants_AllCells_GSEA_Scores.tsv"
THRESHOLDS_FILE = "All_Posterior_Variants_AllCells_GateThresholds.tsv"


def _atomic_save(final_path, write_fn):
    """Write ``final_path`` atomically (temp file + ``os.replace``)."""
    final_path = Path(final_path)
    tmp = final_path.with_name(f".{final_path.name}.partial")
    write_fn(tmp)
    os.replace(tmp, final_path)


def _load_matrix(path):
    """Load a posterior/dependency matrix; strip ``"SYMBOL (ENTREZ)"`` columns to ``SYMBOL``
    and drop duplicate gene columns (keep first)."""
    df = pd.read_csv(path, index_col=0)
    df.columns = [c.split()[0] for c in df.columns]
    df = df.loc[:, ~df.columns.duplicated()]
    return df


# --------------------------------------------------------------------------- #
# Data
# --------------------------------------------------------------------------- #
def load_arms(release, cfg, dry_run=False):
    """Load and align the three posterior matrices + the control gene sets.

    Returns ``(arms, gene_sets)`` where ``arms`` maps arm-name -> posterior DataFrame,
    all sharing the same (cell lines x genes) axes.
    """
    proc = Path("data/processed/DepMapVariablyEssential")
    raw_dir = Path(cfg["DIRECTORIES"][f"DATA_RAW_{release}"])
    files = cfg["DATASETS"][release]["FILES"]

    paths = {
        "global":  proc / f"posterior_essential_mixture_kde_{release}.csv",
        "perline": proc / f"posterior_essential_mixture_kde_perline_{release}.csv",
        "depmap":  raw_dir / files["CRISPR_GENE_DEPENDENCY"],
    }
    for arm, p in paths.items():
        if not p.exists():
            raise FileNotFoundError(
                f"Posterior matrix for arm {arm!r} not found: {p}. "
                f"{'Run transform_geneeffect_to_posterior.py (and --per-line).' if arm != 'depmap' else 'Fetch the DepMap release.'}"
            )

    print("Loading the three posterior matrices...")
    mats = {arm: _load_matrix(p) for arm, p in paths.items()}
    for arm, m in mats.items():
        print(f"  {arm:8s}: {m.shape[0]} lines x {m.shape[1]} genes "
              f"[{np.nanmin(m.values):.3f}, {np.nanmax(m.values):.3f}]")

    # Align to common cell lines and genes so every variant shares one gene axis.
    common_lines = sorted(set.intersection(*[set(m.index) for m in mats.values()]))
    common_genes = sorted(set.intersection(*[set(m.columns) for m in mats.values()]))
    mats = {arm: m.loc[common_lines, common_genes] for arm, m in mats.items()}
    print(f"  aligned: {len(common_lines)} common lines x {len(common_genes)} common genes")

    # Control gene sets (reuse the exact cached sets from the PCA all-cells run).
    cg_path = Path("outputs/tables/DepMapVariablyEssential/pca_all_cells/control_gene_sets.json")
    if not cg_path.exists():
        raise FileNotFoundError(
            f"Expected cached control gene sets at {cg_path}. Run "
            "compare_pca_algorithms_all_cells.py first (it produces them)."
        )
    cg = json.load(open(cg_path))
    gene_sets = {k: sorted(set(cg[k]) & set(common_genes))
                 for k in ("strongly_selective", "essential", "non_essential")}
    print(f"  control gene sets: ess={len(gene_sets['essential'])}, "
          f"non={len(gene_sets['non_essential'])}, ssd={len(gene_sets['strongly_selective'])}")

    if dry_run:
        rng = np.random.default_rng(42)
        keep = set().union(*gene_sets.values())
        pool = [g for g in common_genes if g not in keep]
        keep |= set(rng.choice(pool, size=min(2000, len(pool)), replace=False))
        keep = [g for g in common_genes if g in keep]
        mats = {arm: m[keep] for arm, m in mats.items()}
        print(f"  [dry-run] restricted to {len(keep)} genes")

    return mats, gene_sets


# --------------------------------------------------------------------------- #
# GSEA
# --------------------------------------------------------------------------- #
def run_gsea(scores: pd.Series, gene_sets: dict, permutations: int):
    ranked = scores.dropna().sort_values(ascending=False)
    rng = np.random.default_rng(42)
    ranked = ranked + rng.normal(0, 1e-9, len(ranked))
    res = gp.prerank(
        rnk=ranked.sort_values(ascending=False), gene_sets=gene_sets, outdir=None,
        permutation_num=permutations, min_size=1, max_size=100000,
        pheno_pos="Pos", seed=42, verbose=False,
    )
    return res.res2d


# --------------------------------------------------------------------------- #
# Scoring (gated-on-top, identical contract to the myeloid script)
# --------------------------------------------------------------------------- #
def score_variant(post, gate_df, scorer):
    """Continuous gated-on-top ranking: the raw scorer for every gene, with gated genes
    lifted above the whole non-gated block by a full span (keeps a continuous tail for
    GSEA while demoting the gate-failing pan-*/death-vs-death genes)."""
    raw = compute_posterior_variability(post, method=scorer, k=K, tail=TAIL, eps=EPS,
                                        gate=False, gate_df=gate_df)
    gate_pass = gate_mask(gate_df, k=K).reindex(post.columns).fillna(False)
    span = float(np.nanmax(raw.to_numpy()) - np.nanmin(raw.to_numpy())) + 1.0
    return raw + span * gate_pass.astype(float)


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="Compare posterior-variability variants across all cell lines (3 arms).")
    ap.add_argument("--dry-run", action="store_true", help="Small gene subset + few permutations.")
    args = ap.parse_args()
    permutations = 100 if args.dry_run else 1000

    print("=" * 70)
    print("=== Posterior-variability variants across ALL cell lines (3 posterior arms) ===")

    cfg = load_config()
    release = get_default_release(cfg)
    require_release_data(release, cfg)

    out_dir = root_dir / "outputs/tables/DepMapVariablyEssential"
    base = out_dir / ("posterior_all_cells_dry" if args.dry_run else "posterior_all_cells")
    results_dir, gsea_dir = base / "results", base / "gsea_parts"
    for d in (results_dir, gsea_dir):
        d.mkdir(parents=True, exist_ok=True)

    mats, gene_sets = load_arms(release, cfg, dry_run=args.dry_run)
    gene_axis = list(mats["global"].columns)

    # Per-arm gate (each posterior gets its own gate on the P = 0.5 boundary).
    p_non, p_ess = gate_thresholds(TAIL)
    gates, n_gated = {}, {}
    for arm in ARMS:
        gates[arm] = gate_counts(mats[arm], tail=TAIL)
        n_gated[arm] = int(gate_mask(gates[arm], k=K).sum())
        print(f"  [{arm}] genes passing the two-sided gate (n_ess>={K} AND n_non>={K}): {n_gated[arm]}")

    variants = [(f"Posterior_{arm}_{scorer}", arm, scorer)
                for arm in ARMS for scorer in SCORE_METHODS]
    print(f"\nEnumerated {len(variants)} variants ({len(ARMS)} arms x {len(SCORE_METHODS)} scorers).\n")

    for i, (name, arm, scorer) in enumerate(variants, 1):
        rpath = results_dir / f"{name}_results.tsv"
        gpath = gsea_dir / f"{name}_gsea.tsv"
        if rpath.exists() and gpath.exists():
            print(f"[{i}/{len(variants)}] {name}: already complete, skipping")
            continue
        print(f"[{i}/{len(variants)}] {name} ...")
        scores = score_variant(mats[arm], gates[arm], scorer).reindex(gene_axis)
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

    parts = sorted(gsea_dir.glob("*_gsea.tsv"))
    combined = pd.concat((pd.read_csv(p, sep="\t") for p in parts), ignore_index=True)
    _atomic_save(combined_dir / GSEA_RESULTS_FILE, lambda p: combined.to_csv(p, sep="\t", index=False))

    thresholds_df = pd.DataFrame(
        [{"arm": arm, "b0": 0.5, "p_non": p_non, "p_ess": p_ess, "tail": TAIL, "n_gated": n_gated[arm]}
         for arm in ARMS])
    _atomic_save(combined_dir / THRESHOLDS_FILE, lambda p: thresholds_df.to_csv(p, sep="\t", index=False))

    # ------------------------------------------------------------------ #
    # Console summary.
    # ------------------------------------------------------------------ #
    print("\nPipeline completed.")
    print(f"  Scores:      {combined_dir / SCORES_FILE}")
    print(f"  GSEA results:{combined_dir / GSEA_RESULTS_FILE}")
    print(f"  Thresholds:  {combined_dir / THRESHOLDS_FILE}")

    print("\n--- GSEA NES (strongly_selective = positive control for variable essentiality) ---")
    piv = combined.pivot_table(index="Algorithm", columns="GeneSet", values="NES")
    piv = piv.reindex([n for n, *_ in variants if n in piv.index])
    print(piv.round(3).to_string())


if __name__ == "__main__":
    main()
