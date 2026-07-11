"""
Compare the effect of the mixture-KDE **posterior transform** on the 8 selected
PCA-family variants, across **three arms**.

Background
----------
``compare_pca_algorithms_all_cells`` enumerates all 64 PCA-family variants and
(Part III of its notebook, section 15) clusters them into 8 groups, emitting one
representative per cluster to ``PCA_Variant_Clusters.tsv`` (``is_representative``)
and ``PCA_Reduced_Grid.tsv``. Running all 64 is slow, so downstream work uses those
8 representatives as the reduced grid.

This script asks: **does transforming the GeneEffect matrix into the posterior
essentiality probability ``P(essential | x)`` change what these 8 variants find,
and does per-cell-line calibration change it further?** For each representative we
compare three arms:

  * **effect**   — the variant on the raw ``CRISPRGeneEffect`` matrix (reused verbatim
    from the previous ``pca_all_cells`` run — PCA is NOT re-run on the gene-effect data),
  * **global**   — the same recipe on the *global* mixture-KDE posterior matrix (one
    fit over all cell lines), and
  * **perline**  — the same recipe on the *per-cell-line* posterior matrix (an
    independent fit per line).

The one recipe change on both posterior arms: the essentiality boundary ``b0`` is
**always 0.5** after the transform (that is what the posterior transform buys us —
``P = 0.5`` is exactly ``b0`` on every cell line, for both the global and the per-line
fit), so the two boundary-centering options ``Cb0g`` (global scalar ``b0``) and
``Cb0c`` (per-cell-line ``b0``) both collapse to a constant shift of ``0.5``. We never
recompute a boundary here. ``CT`` (mean-centre) and ``CF`` (no centre) are unchanged.

Outputs
-------
Per-variant transformed artifacts (resumable; skipped if already on disk):
    posterior_pca/results_dt/<algo>_results.tsv            (global arm)
    posterior_pca/gsea_parts/<algo>_gsea.tsv               (global arm)
    posterior_pca/perline_results_dt/<algo>_results.tsv    (per-line arm)
    posterior_pca/perline_gsea_parts/<algo>_gsea.tsv       (per-line arm)

Combined comparison tables (consumed by the companion notebook):
    Posterior_Transform_PCA_GSEA_Comparison.tsv
        long form, one row per (Algorithm, GeneSet): NES/ES/FDR for effect, global,
        perline + ΔNES (global-effect, perline-effect, perline-global).
    Posterior_Transform_PCA_Variability_Scores.tsv
        wide, SYMBOL + <algo>_{effect,global,perline}_GSEAScore for all 8.

Run from the repo root:
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_posterior_transform_on_pca.py
"""

import os
import sys
import json
from pathlib import Path

import numpy as np
import pandas as pd
import gseapy as gp

# Add project root to path so the module imports resolve when run from anywhere.
root_dir = Path(__file__).resolve().parent.parent.parent.parent
sys.path.append(str(root_dir))

from shared_utils.python.config_loader import load_config, get_default_release
from apps.DepMapVariablyEssential.modules.normalized_pca_variability import (
    calculate_pca_variability,
    calculate_rpca_variability,
)

# The posterior boundary is P = 0.5 by construction (both global and per-line fits);
# boundary-centering variants use this constant instead of recomputing b0.
POSTERIOR_B0 = 0.5

# Family label -> (variability function, result-column prefix).
FAMILY_FN = {
    "PCA": (calculate_pca_variability, "pca"),
    "RPCA": (calculate_rpca_variability, "rpca"),
}

# Reused effect-side artifacts (the previous all-cells run).
EFFECT_GSEA_RESULTS = "All_PCA_Variants_AllCells_GSEA_Results.tsv"
EFFECT_GSEA_SCORES = "All_PCA_Variants_AllCells_GSEA_Scores.tsv"
CLUSTERS_FILE = "PCA_Variant_Clusters.tsv"

# Output filenames.
COMPARISON_FILE = "Posterior_Transform_PCA_GSEA_Comparison.tsv"
SCORES_FILE = "Posterior_Transform_PCA_Variability_Scores.tsv"

# The two posterior arms (label -> matrix-file stem). The global arm keeps the legacy
# result directories so its (expensive) results from a prior run are reused as-is.
POSTERIOR_ARMS = ["global", "perline"]


# ---------------------------------------------------------------------------
# Crash-safe artifact writing (identical contract to the sibling all-cells script)
# ---------------------------------------------------------------------------
def _atomic_save(final_path, write_fn):
    """Write ``final_path`` atomically via a ``.partial`` sibling + ``os.replace``."""
    final_path = Path(final_path)
    tmp_path = final_path.with_name(f".{final_path.name}.partial")
    write_fn(tmp_path)
    os.replace(tmp_path, final_path)


# ---------------------------------------------------------------------------
# Variant recipe parsing (from the reduced-grid representatives)
# ---------------------------------------------------------------------------
def _centralize_posterior(cent_label):
    """Map a centralize label to the value used on a *posterior* matrix.

    ``CT`` -> mean-centre (True); ``CF`` -> no centre (False). Both boundary
    variants (``Cb0g`` global b0, ``Cb0c`` per-cell-line b0) collapse to a constant
    shift of ``POSTERIOR_B0`` (0.5), because the transform pins every cell line's
    boundary to ``P = 0.5`` — so there is no boundary left to recompute.
    """
    if cent_label == "CT":
        return True
    if cent_label == "CF":
        return False
    if cent_label in ("Cb0g", "Cb0c"):
        return POSTERIOR_B0
    raise ValueError(f"Unknown centralize label {cent_label!r}")


def load_representatives(out_dir):
    """The 8 reduced-grid representatives, parsed into runnable recipes.

    Reads ``PCA_Variant_Clusters.tsv`` (written by section 15 of the all-cells
    notebook) and keeps the ``is_representative`` rows, preserving the row's
    ``Algorithm`` index as the variant key so the transformed artifacts line up
    one-to-one with the effect-side ones.
    """
    clusters = pd.read_csv(out_dir / CLUSTERS_FILE, sep="\t", index_col=0)
    reps = clusters[clusters["is_representative"]].copy()
    variants = []
    for algo, row in reps.iterrows():
        family = row["family"]
        fam_fn, prefix = FAMILY_FN[family]
        agg = "communality" if row["aggregation"] == "comm" else row["aggregation"]
        nc = "auto" if row["ncomp"] == "Nauto" else int(str(row["ncomp"]).replace("N", ""))
        variants.append({
            "algo": algo,
            "cluster": row["cluster"],
            "family": family,
            "fam_fn": fam_fn,
            "prefix": prefix,
            "centralize_label": row["centralize"],
            "centralize_posterior": _centralize_posterior(row["centralize"]),
            "scale": row["scale"] == "ST",
            "aggregation": agg,
            "n_components": nc,
        })
    return variants


# ---------------------------------------------------------------------------
# GSEA (identical scoring/orientation to the all-cells script, so the arms are
# directly comparable)
# ---------------------------------------------------------------------------
def gsea_score(result_df, prefix):
    """Per-gene GSEA score ``1 - final_rank`` (high = most variable) + tiny seeded noise."""
    scores = 1.0 - result_df.set_index("SYMBOL")[f"{prefix}_final_rank"]
    np.random.seed(42)
    noise = np.random.normal(0, 1e-9, len(scores))
    return scores + noise


def run_gsea(ranked_genes, gene_sets):
    """``gseapy.prerank`` of a (gene -> score) Series against the control gene sets."""
    res = gp.prerank(
        rnk=ranked_genes.sort_values(ascending=False),
        gene_sets=gene_sets,
        outdir=None,
        permutation_num=1000,
        min_size=1,
        max_size=10000,
        pheno_pos="Pos",
        seed=42,
        verbose=False,
    )
    return res.res2d


def load_posterior_matrix(path):
    """Load a posterior matrix and strip ``"SYMBOL (ENTREZ)"`` columns to ``SYMBOL``.

    NaNs are preserved by the transform, so the surviving-gene universe (complete
    columns) matches the effect side and the other arm.
    """
    df = pd.read_csv(path, index_col=0)
    df.columns = [col.split()[0] for col in df.columns]
    return df


def run_arm(arm, matrix_path, variants, gene_sets, results_dir, gsea_dir):
    """Run all 8 variants on one posterior matrix (resumable), writing per-variant
    ``result_df`` and GSEA tables into ``results_dir`` / ``gsea_dir``."""
    results_dir.mkdir(parents=True, exist_ok=True)
    gsea_dir.mkdir(parents=True, exist_ok=True)

    todo = [v for v in variants
            if not ((results_dir / f"{v['algo']}_results.tsv").exists()
                    and (gsea_dir / f"{v['algo']}_gsea.tsv").exists())]
    if not todo:
        print(f"[{arm}] all {len(variants)} variants already transformed — skipping load.")
        return

    print(f"\n[{arm}] Loading posterior matrix {matrix_path} ...")
    post_df = load_posterior_matrix(matrix_path)
    print(f"[{arm}] matrix shape: {post_df.shape} (cell lines x genes), value range "
          f"[{np.nanmin(post_df.values):.4f}, {np.nanmax(post_df.values):.4f}]")

    for i, v in enumerate(variants, 1):
        algo = v["algo"]
        results_path = results_dir / f"{algo}_results.tsv"
        gsea_part_path = gsea_dir / f"{algo}_gsea.tsv"
        if results_path.exists() and gsea_part_path.exists():
            print(f"[{arm}] [{i}/{len(variants)}] Skipping {algo} (already transformed)")
            continue

        print(f"[{arm}] [{i}/{len(variants)}] Transformed run of {algo} "
              f"(centralize={v['centralize_posterior']}) ...")
        _loadings, result_df = v["fam_fn"](
            effect_df=post_df,
            centralize=v["centralize_posterior"],
            scale=v["scale"],
            aggregation=v["aggregation"],
            n_components=v["n_components"],
        )
        _atomic_save(results_path, lambda p: result_df.to_csv(p, sep="\t", index=False))

        ranked_genes = gsea_score(result_df, v["prefix"]).dropna()
        gsea_df = run_gsea(ranked_genes, gene_sets)
        gsea_out = pd.DataFrame({
            "Algorithm": algo,
            "Metric": "score",
            "GeneSet": gsea_df["Term"].values,
            "ES": gsea_df["ES"].values,
            "NES": gsea_df["NES"].values,
            "PValue": gsea_df["NOM p-val"].values,
            "FDR": gsea_df["FDR q-val"].values,
        })
        _atomic_save(gsea_part_path, lambda p: gsea_out.to_csv(p, sep="\t", index=False))


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    print("======================================================================")
    print("=== Posterior transform (global + per-line) vs raw GeneEffect ===")
    print("=== 8 reduced-grid PCA variants ===")

    cfg = load_config()
    release = get_default_release(cfg)

    out_dir = Path("outputs/tables/DepMapVariablyEssential")
    base_dir = out_dir / "posterior_pca"
    # Per-arm result directories. The global arm keeps the legacy (un-suffixed) dirs so
    # its already-computed results from the previous run are reused.
    arm_dirs = {
        "global":  (base_dir / "results_dt",         base_dir / "gsea_parts"),
        "perline": (base_dir / "perline_results_dt", base_dir / "perline_gsea_parts"),
    }
    arm_matrix = {
        "global":  Path(f"data/processed/DepMapVariablyEssential/"
                        f"posterior_essential_mixture_kde_{release}.csv"),
        "perline": Path(f"data/processed/DepMapVariablyEssential/"
                        f"posterior_essential_mixture_kde_perline_{release}.csv"),
    }

    # 1. The 8 representatives (recipes).
    variants = load_representatives(out_dir)
    print(f"\nLoaded {len(variants)} reduced-grid representatives:")
    for v in variants:
        print(f"  [{v['cluster']}] {v['algo']:32s} "
              f"cent={v['centralize_label']}->{v['centralize_posterior']}, "
              f"scale={v['scale']}, ncomp={v['n_components']}, agg={v['aggregation']}")

    # 2. Control gene sets — reuse the EXACT sets from the previous all-cells run so
    #    every arm's NES is computed against identical gene sets.
    cg_path = out_dir / "pca_all_cells" / "control_gene_sets.json"
    if not cg_path.exists():
        raise FileNotFoundError(
            f"Expected cached control gene sets at {cg_path}. Run "
            "compare_pca_algorithms_all_cells.py first (it produces them)."
        )
    cg = json.load(open(cg_path))
    gene_sets = {k: cg[k] for k in ("strongly_selective", "essential", "non_essential")}
    print(f"\nLoaded cached control gene sets ({cg.get('release')}): "
          f"ess={len(gene_sets['essential'])}, "
          f"non={len(gene_sets['non_essential'])}, "
          f"ssd={len(gene_sets['strongly_selective'])}")

    # 3. Run both posterior arms (resumable). NaNs are preserved by the transform, so
    #    the surviving-gene universe matches the effect side for both arms.
    for arm in POSTERIOR_ARMS:
        matrix_path = arm_matrix[arm]
        if not matrix_path.exists():
            raise FileNotFoundError(
                f"Posterior matrix for arm {arm!r} not found: {matrix_path}. Run "
                "transform_geneeffect_to_posterior.py "
                f"{'--per-line ' if arm == 'perline' else ''}first."
            )
        results_dir, gsea_dir = arm_dirs[arm]
        run_arm(arm, matrix_path, variants, gene_sets, results_dir, gsea_dir)

    # 4. Build the three-arm comparison table.
    print("\nAssembling effect / global / perline comparison...")
    rep_algos = [v["algo"] for v in variants]
    keep = ["Algorithm", "GeneSet", "ES", "NES", "PValue", "FDR"]

    def _arm_gsea(gsea_dir):
        return pd.concat(
            (pd.read_csv(gsea_dir / f"{a}_gsea.tsv", sep="\t") for a in rep_algos),
            ignore_index=True,
        )[keep]

    effect_gsea = pd.read_csv(out_dir / EFFECT_GSEA_RESULTS, sep="\t")
    effect_gsea = effect_gsea[effect_gsea["Algorithm"].isin(rep_algos)][keep]

    def _suffix(df, arm):
        return df.rename(columns={c: f"{c}_{arm}" for c in ["ES", "NES", "PValue", "FDR"]})

    merged = _suffix(effect_gsea, "effect")
    for arm in POSTERIOR_ARMS:
        merged = merged.merge(_suffix(_arm_gsea(arm_dirs[arm][1]), arm),
                              on=["Algorithm", "GeneSet"])

    merged["dNES_global"] = merged["NES_global"] - merged["NES_effect"]
    merged["dNES_perline"] = merged["NES_perline"] - merged["NES_effect"]
    merged["dNES_perline_vs_global"] = merged["NES_perline"] - merged["NES_global"]

    gs_order = {"essential": 0, "non_essential": 1, "strongly_selective": 2}
    algo_order = {a: i for i, a in enumerate(rep_algos)}
    merged = merged.sort_values(
        by=["Algorithm", "GeneSet"],
        key=lambda s: s.map(algo_order) if s.name == "Algorithm" else s.map(gs_order),
    ).reset_index(drop=True)
    comparison_path = out_dir / COMPARISON_FILE
    merged.to_csv(comparison_path, sep="\t", index=False)

    # 5. Wide per-gene variability scores: effect + global + perline column per variant,
    #    aligned on SYMBOL. Effect columns come from the previous run's combined scores;
    #    the posterior columns are recomputed from each arm's transformed result_df.
    effect_scores = pd.read_csv(out_dir / EFFECT_GSEA_SCORES, sep="\t")
    wide = effect_scores[["SYMBOL"]].copy()
    for v in variants:
        algo, prefix = v["algo"], v["prefix"]
        eff_col = f"{algo}_GSEAScore"
        if eff_col in effect_scores.columns:
            wide[f"{algo}_effect_GSEAScore"] = effect_scores[eff_col]
        for arm in POSTERIOR_ARMS:
            results_dir = arm_dirs[arm][0]
            rdf = pd.read_csv(results_dir / f"{algo}_results.tsv", sep="\t")
            wide[f"{algo}_{arm}_GSEAScore"] = wide["SYMBOL"].map(gsea_score(rdf, prefix))
    scores_path = out_dir / SCORES_FILE
    wide.to_csv(scores_path, sep="\t", index=False)

    # 6. Console summary of the NES shift, per arm.
    print("\nNES by control gene set (median across the 8 variants):")
    print(f"  {'gene set':20s} {'effect':>8s} {'global':>8s} {'perline':>8s}"
          f"  {'Δglob':>7s} {'Δperl':>7s} {'perl−glob':>9s}")
    for gs in ("essential", "non_essential", "strongly_selective"):
        sub = merged[merged["GeneSet"] == gs]
        print(f"  {gs:20s} {sub['NES_effect'].median():8.3f} "
              f"{sub['NES_global'].median():8.3f} {sub['NES_perline'].median():8.3f}"
              f"  {sub['dNES_global'].median():7.3f} {sub['dNES_perline'].median():7.3f}"
              f"  {sub['dNES_perline_vs_global'].median():9.3f}")

    print("\nDone.")
    print(f"  Global arm result_df:   {arm_dirs['global'][0]}")
    print(f"  Per-line arm result_df: {arm_dirs['perline'][0]}")
    print(f"  Comparison table:       {comparison_path}")
    print(f"  Wide variability scores:{scores_path}")


if __name__ == "__main__":
    main()
