"""
Compare every PCA-family variant on the full DepMap cohort (all cell lines).

Workflow
--------
1. Compute the essentiality crossover ``b0`` under one fixed boundary setting
   (posterior method, KDE density model, mixture-KDE prior) two ways: a single
   ``b0_global`` pooled over every cell line, and a per-cell-line ``b0`` (computed
   in parallel). Both feed the ``centralize`` options of the PCA family. The
   result is cached to disk so reruns skip the expensive per-cell-line pass.
2. Enumerate every PCA-family setting -- family (PCA/RPCA; PPCA excluded) x centralize
   (True / False / global-b0 / per-cell-b0) x scale (True/False) x aggregation
   (rank_mean / communality) x n_components (10 / "auto") -- and run them one by one.
3. Save each variant's loading matrix (deduplicated -- loadings are independent of
   the aggregation) to a dedicated folder, and its ``result_df`` to another.
4. Score each variant for GSEA against three control gene sets (common essentials,
   non-essentials, strongly-selective) via ``gseapy.prerank``.
5. Save the combined GSEA results, the per-gene GSEA scores, and the per-variant
   ``result_df`` tables.

The run is resumable: a variant is skipped when its ``result_df`` and GSEA
artifacts already exist on disk (disk is the source of truth -- no separate state
file), and ``b0`` is loaded from its cache, so an interrupted run continues where
it stopped. Every artifact is written atomically (temp file + ``os.replace``), so
a kill mid-write can never leave a truncated file that a later run mistakes for a
completed variant.

Run from the repo root:
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_pca_algorithms_all_cells.py
"""

import os
import sys
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import gseapy as gp

# Add project root to path to ensure imports work
root_dir = Path(__file__).resolve().parent.parent.parent.parent
sys.path.append(str(root_dir))

from shared_utils.python.config_loader import load_config, require_release_data
from apps.DepMapVariablyEssential.modules.decision_boundaries import (
    resolve_control_symbols,
    compute_boundaries_from_sets,
    calculate_boundaries,
)
from apps.DepMapVariablyEssential.modules.normalized_pca_variability import (
    calculate_pca_variability,
    calculate_rpca_variability,
    # calculate_ppca_variability,  # PPCA temporarily excluded (see PCA_FAMILY)
)

# The single boundary setting used for BOTH the global and per-cell-line b0.
# Kept identical to the previous version of this script.
B0_SETTING = dict(method="posterior", posterior_model="kde", posterior_prior="mixture_kde")

# (family label, variability function, result-column prefix). The result_df
# returned by each function has columns ['SYMBOL', f'{prefix}_score', f'{prefix}_final_rank'].
# PPCA is temporarily excluded (the ppca library is unstable on this data); re-add
# ("PPCA", calculate_ppca_variability, "ppca") here and uncomment its import to restore.
PCA_FAMILY = [
    ("PCA", calculate_pca_variability, "pca"),
    ("RPCA", calculate_rpca_variability, "rpca"),
]

# Output filenames (kept stable so the companion notebook keeps finding them).
GSEA_RESULTS_FILE = "All_PCA_Variants_AllCells_GSEA_Results.tsv"
GSEA_SCORES_FILE = "All_PCA_Variants_AllCells_GSEA_Scores.tsv"


# ---------------------------------------------------------------------------
# Crash-safe artifact writing
# ---------------------------------------------------------------------------
def _atomic_save(final_path, write_fn):
    """Write ``final_path`` atomically: ``write_fn`` fills a sibling temp file,
    which is then ``os.replace``-d into place (atomic on POSIX, same directory).

    This makes the resume contract sound under *any* interruption, not only kills
    that land between variants: if the process dies mid-write the partial bytes
    stay in the ``.partial`` temp (ignored by the resume check, which only looks
    for the final names) and ``final_path`` is never created, so the variant is
    recomputed cleanly next run. A stale ``.partial`` is harmless -- the retry
    reuses the same temp name and overwrites it before replacing.
    """
    final_path = Path(final_path)
    tmp_path = final_path.with_name(f".{final_path.name}.partial")
    write_fn(tmp_path)
    os.replace(tmp_path, final_path)


# ---------------------------------------------------------------------------
# b0 boundaries (global + per cell line)
# ---------------------------------------------------------------------------
def _compute_b0_worker(args):
    """Per-cell-line ``b0`` worker.

    Receives pre-extracted numpy arrays (not the full DataFrame) so the cheap
    per-line inputs pickle quickly across processes.
    """
    cl, ess_scores, noness_scores, population = args
    b0, _, _ = calculate_boundaries(noness_scores, ess_scores, population=population, **B0_SETTING)
    return cl, float(b0)


def compute_b0_boundaries(effect_df, cohort, ess_static, non_ess_static, cache_path):
    """Global and per-cell-line ``b0`` under ``B0_SETTING``, cached to ``cache_path``.

    Returns ``(b0_global, b0_per_cell)`` where ``b0_per_cell`` is a pandas Series
    indexed by cell line. The per-cell-line pass is the expensive part, so the
    whole result is cached; a rerun with the same setting loads it instantly.
    """
    if cache_path.exists():
        with open(cache_path) as f:
            cache = json.load(f)
        if cache.get("setting") == B0_SETTING:
            print("Loaded cached b0 boundaries.")
            return cache["b0_global"], pd.Series(cache["b0_per_cell"])
        print("Cached b0 setting differs from the current one; recomputing.")

    print("Computing global b0 (mixture KDE, all cell lines)...")
    b0_global, _, _ = compute_boundaries_from_sets(
        effect_df, cohort, ess_static, non_ess_static, **B0_SETTING
    )
    b0_global = float(b0_global)
    print(f"  b0_global = {b0_global:.6f}")

    print("Computing per-cell-line b0 (mixture KDE, parallel)...")
    ess_cols = sorted(set(ess_static) & set(effect_df.columns))
    noness_cols = sorted(set(non_ess_static) & set(effect_df.columns))
    worker_args = []
    for cl in cohort:
        row_ess = effect_df.loc[cl, ess_cols].values
        row_ess = row_ess[~np.isnan(row_ess)]
        row_noness = effect_df.loc[cl, noness_cols].values
        row_noness = row_noness[~np.isnan(row_noness)]
        row_pop = effect_df.loc[cl].values
        row_pop = row_pop[~np.isnan(row_pop)]
        worker_args.append((cl, row_ess, row_noness, row_pop))

    n_workers = max(1, os.cpu_count() - 1)
    print(f"  Using {n_workers} parallel workers for {len(cohort)} cell lines...")
    b0_per_cell = {}
    done = 0
    with ProcessPoolExecutor(max_workers=n_workers) as executor:
        for cl, b0 in executor.map(_compute_b0_worker, worker_args, chunksize=20):
            b0_per_cell[cl] = b0
            done += 1
            if done % 200 == 0:
                print(f"  ... computed b0 for {done}/{len(cohort)} cell lines")
    b0_per_cell = pd.Series(b0_per_cell)

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with open(cache_path, "w") as f:
        json.dump(
            {"setting": B0_SETTING, "b0_global": b0_global, "b0_per_cell": b0_per_cell.to_dict()},
            f,
        )
    return b0_global, b0_per_cell


# ---------------------------------------------------------------------------
# Variant enumeration
# ---------------------------------------------------------------------------
def build_variants(b0_global, b0_per_cell):
    """Every PCA-family setting as a list of plain dicts.

    ``centralize`` takes four forms: mean-centering (``True``), no centering
    (``False``), a global scalar shift (``b0_global``), or a per-cell-line shift
    (``b0_per_cell`` Series). ``loading_key`` deliberately omits the aggregation:
    the decomposition (and therefore the loadings) is identical for the two
    aggregations, so they share one saved loading matrix.
    """
    centralize_options = [
        (True, "CT"),
        (False, "CF"),
        (b0_global, "Cb0g"),
        (b0_per_cell, "Cb0c"),
    ]
    variants = []
    for fam_label, fam_fn, prefix in PCA_FAMILY:
        for c_val, c_label in centralize_options:
            for scale in (True, False):
                for agg in ("rank_mean", "communality"):
                    for nc in (10, "auto"):
                        s_str = "ST" if scale else "SF"
                        agg_str = "rank_mean" if agg == "rank_mean" else "comm"
                        loading_key = f"{fam_label}_{c_label}_{s_str}_N{nc}"
                        variants.append({
                            "algo": f"{loading_key}_{agg_str}",
                            "loading_key": loading_key,
                            "fam_fn": fam_fn,
                            "prefix": prefix,
                            "centralize": c_val,
                            "scale": scale,
                            "aggregation": agg,
                            "n_components": nc,
                        })
    return variants


# ---------------------------------------------------------------------------
# GSEA
# ---------------------------------------------------------------------------
def gsea_score(result_df, prefix):
    """The per-gene score fed to GSEA: ``1 - final_rank`` (high = most variable).

    ``final_rank`` is small for the most-variable genes under both aggregations,
    so ``1 - final_rank`` gives a single, aggregation-agnostic orientation. A tiny
    deterministic noise (seeded) breaks ties without perturbing the ranking.
    Returns a Series indexed by gene symbol.
    """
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


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    print("======================================================================")
    print("=== Evaluating PCA family algorithms on all cell lines ===")

    out_dir = Path("outputs/tables/DepMapVariablyEssential")
    base_dir = out_dir / "pca_all_cells"
    loadings_dir = base_dir / "loadings"
    results_dir = base_dir / "results_dt"
    gsea_parts_dir = base_dir / "gsea_parts"
    for d in (loadings_dir, results_dir, gsea_parts_dir):
        d.mkdir(parents=True, exist_ok=True)
    b0_cache_path = base_dir / "b0_boundaries.json"

    # 1. Load config and data
    cfg = load_config()
    require_release_data("DEPMAP25Q3", cfg)
    raw_dir = Path(cfg["DIRECTORIES"]["DATA_RAW_DEPMAP25Q3"])
    files_cfg = cfg["DATASETS"]["DEPMAP25Q3"]["FILES"]

    print("Loading datasets...")
    gene_df = pd.read_csv(raw_dir / files_cfg["GENE_METADATA"], low_memory=False)
    common_controls = pd.read_csv(raw_dir / files_cfg["COMMON_ESSENTIAL_CONTROLS"])
    noness_controls = pd.read_csv(raw_dir / files_cfg["NONESSENTIAL_CONTROLS"])

    print("Loading CRISPRGeneEffect.csv...")
    effect_df = pd.read_csv(raw_dir / files_cfg["CRISPR_GENE_EFFECT"], index_col=0)

    # 2. Clean gene columns ("SYMBOL (ENTREZ)" -> "SYMBOL")
    effect_df.columns = [col.split()[0] for col in effect_df.columns]

    # Target every cell line in the release.
    target_cell_lines = effect_df.index.tolist()
    print(f"Target cohort size: {len(target_cell_lines)} cell lines")

    # 3. Control gene sets (intersected with the effect matrix columns)
    ess_static = sorted(set(resolve_control_symbols(common_controls, gene_df)) & set(effect_df.columns))
    non_ess_static = sorted(set(resolve_control_symbols(noness_controls, gene_df)) & set(effect_df.columns))
    strongly_selective = gene_df[gene_df["selectivity"] == "strongly selective"]["symbol"].tolist()
    strongly_selective = sorted(set(strongly_selective) & set(effect_df.columns))
    print(f"  Common essential genes:  {len(ess_static)}")
    print(f"  Common non-essential:    {len(non_ess_static)}")
    print(f"  Strongly selective:      {len(strongly_selective)}")
    gene_sets = {
        "strongly_selective": strongly_selective,
        "essential": ess_static,
        "non_essential": non_ess_static,
    }

    # 4. b0 boundaries (global + per cell line), cached.
    b0_global, b0_per_cell = compute_b0_boundaries(
        effect_df, target_cell_lines, ess_static, non_ess_static, b0_cache_path
    )
    print(f"  b0_global = {b0_global:.6f}")
    print(f"  Per-cell b0 range: [{b0_per_cell.min():.6f}, {b0_per_cell.max():.6f}]")

    # 5. Enumerate and run every variant one by one.
    variants = build_variants(b0_global, b0_per_cell)
    print(f"\nEnumerated {len(variants)} PCA-family variants.\n")

    for i, v in enumerate(variants, 1):
        algo = v["algo"]
        results_path = results_dir / f"{algo}_results.tsv"
        gsea_part_path = gsea_parts_dir / f"{algo}_gsea.tsv"

        if results_path.exists() and gsea_part_path.exists():
            print(f"[{i}/{len(variants)}] Skipping {algo} (already complete)")
            continue

        print(f"[{i}/{len(variants)}] Running {algo} ...")
        loadings, result_df = v["fam_fn"](
            effect_df=effect_df,
            centralize=v["centralize"],
            scale=v["scale"],
            aggregation=v["aggregation"],
            n_components=v["n_components"],
        )

        # 5a. Save the result_df (the table returned by the PCA function).
        _atomic_save(results_path, lambda p: result_df.to_csv(p, sep="\t", index=False))

        # 5b. Save the loading matrix once per (family, centralize, scale, n_components)
        #     -- it does not depend on the aggregation. The loadings' columns follow the
        #     surviving-gene order, which is effect_df's column order restricted to the
        #     genes that survived (pandas .drop preserves column order). result_df is
        #     sorted by score, so it must NOT be used to label the columns.
        loading_path = loadings_dir / f"{v['loading_key']}.npz"
        if not loading_path.exists():
            surviving = set(result_df["SYMBOL"])
            gene_order = [g for g in effect_df.columns if g in surviving]
            # np.savez* appends ".npz" when handed a path, which would fight the
            # ".partial" temp name -- so write through an explicit file handle.
            def _write_npz(p, _loadings=loadings, _genes=gene_order):
                with open(p, "wb") as fh:
                    np.savez_compressed(fh, loadings=_loadings, genes=np.array(_genes))
            _atomic_save(loading_path, _write_npz)

        # 5c. Score and run GSEA against the three control gene sets.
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

    # 6. Assemble the combined outputs from the per-variant artifacts on disk.
    print("\nAssembling combined outputs...")

    parts = sorted(gsea_parts_dir.glob("*_gsea.tsv"))
    combined_gsea = pd.concat((pd.read_csv(p, sep="\t") for p in parts), ignore_index=True)
    gsea_results_path = out_dir / GSEA_RESULTS_FILE
    combined_gsea.to_csv(gsea_results_path, sep="\t", index=False)

    # Wide per-gene GSEA scores: one column per variant, aligned on SYMBOL. Rebuilt
    # deterministically from the saved result_df tables so it always reflects every
    # completed variant, even across resumed runs.
    scores_wide = pd.DataFrame({"SYMBOL": effect_df.columns})
    for v in variants:
        rp = results_dir / f"{v['algo']}_results.tsv"
        if not rp.exists():
            continue
        rdf = pd.read_csv(rp, sep="\t")
        s = gsea_score(rdf, v["prefix"])
        scores_wide[f"{v['algo']}_GSEAScore"] = scores_wide["SYMBOL"].map(s)
    gsea_scores_path = out_dir / GSEA_SCORES_FILE
    scores_wide.to_csv(gsea_scores_path, sep="\t", index=False)

    print("\nPipeline run completed successfully!")
    print(f"  Loading matrices:   {loadings_dir}")
    print(f"  Per-variant result_df: {results_dir}")
    print(f"  Combined GSEA results: {gsea_results_path}")
    print(f"  Combined GSEA scores:  {gsea_scores_path}")


if __name__ == "__main__":
    main()
