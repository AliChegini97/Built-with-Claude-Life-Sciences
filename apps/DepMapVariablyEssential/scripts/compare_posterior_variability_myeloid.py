"""
Compare every posterior-transform variable-essentiality variant on the Myeloid cohort.

This is the redesign of ``Likelihood1D`` (``modules/posterior_variability.py``) driven
through the same GSEA-evaluation harness as the other algorithm-comparison scripts. The
method is **cohort-agnostic**; myeloid is only the worked-example cohort resolved here.

Workflow (mirrors ``compare_pca_algorithms_all_cells.py``)
----------------------------------------------------------
1. Load config + DepMap data, restrict to the cancer-Myeloid cohort, and derive the
   dynamic common-essential / non-essential control sets (``get_ground_truth_sets``) and
   the strongly-selective (SSD) positive-control set.
2. Build the shared posterior ONCE on the cohort: the **mixture-KDE** posterior
   ``P(ess|x)`` (``mixture_kde_posterior``, global fit), then the gate counts
   ``n_ess`` / ``n_non`` on the posterior scale (``b0 = 0.5`` by construction; fixed
   symmetric margin ``TAIL``). ``posterior_variability`` no longer sees gene effects or
   controls -- it scores a posterior matrix.
3. Enumerate variants: every scorer in the registry (gated), a gate-off contrast, and an
   *injected*-posterior variant using DepMap's released ``CRISPRGeneDependency.csv``
   (scored by exactly the same code -- it is just a different posterior matrix).
4. Score each variant, run ``gseapy.prerank`` against the three control gene sets, and
   write per-variant artifacts (resumable + atomic).
5. Assemble the combined wide score table, GSEA results, and a diagnostics table for the
   default method (n_ess/n_non, within-gene modality, leave-lines-out stability), plus
   the Beta-U epsilon-stability quality flag.

Run from the repo root:
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_posterior_variability_myeloid.py
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_posterior_variability_myeloid.py --dry-run
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import gseapy as gp

root_dir = Path(__file__).resolve().parent.parent.parent.parent
sys.path.append(str(root_dir))

from shared_utils.python.config_loader import load_config, require_release_data
from apps.DepMapVariablyEssential.modules.ground_truth import get_ground_truth_sets
from apps.DepMapVariablyEssential.modules.mixture_kde_posterior import (
    fit_posterior_transform,
    transform_effect_matrix,
)
from apps.DepMapVariablyEssential.modules.posterior_variability import (
    gate_thresholds,
    gate_counts,
    gate_mask,
    compute_posterior_variability,
    within_gene_modality,
    leave_lines_out_stability,
    beta_u_epsilon_stability,
    SCORE_METHODS,
    DEFAULT_METHOD,
    DEFAULT_TAIL,
)

RELEASE = "DEPMAP25Q3"
K = 3
TAIL = DEFAULT_TAIL
EPS = 1e-3

SCORES_FILE = "All_Posterior_Variants_Myeloid_Variability_Scores.tsv"
GSEA_RESULTS_FILE = "All_Posterior_Variants_Myeloid_GSEA_Results.tsv"
GSEA_SCORES_FILE = "All_Posterior_Variants_Myeloid_GSEA_Scores.tsv"
DIAGNOSTICS_FILE = "All_Posterior_Variants_Myeloid_Diagnostics.tsv"
THRESHOLDS_FILE = "All_Posterior_Variants_Myeloid_GateThresholds.tsv"
POSTERIOR_MATRIX_FILE = "All_Posterior_Variants_Myeloid_PosteriorMatrix.tsv"


def _atomic_save(final_path, write_fn):
    """Write ``final_path`` atomically (temp file + ``os.replace``) so a kill mid-write
    never leaves a truncated artifact that the resume check mistakes for complete."""
    final_path = Path(final_path)
    tmp = final_path.with_name(f".{final_path.name}.partial")
    write_fn(tmp)
    os.replace(tmp, final_path)


# --------------------------------------------------------------------------- #
# Data
# --------------------------------------------------------------------------- #
def load_cohort(dry_run=False):
    """Load DepMap, restrict to cancer-Myeloid, derive control gene sets. Returns a dict."""
    cfg = load_config()
    require_release_data(RELEASE, cfg)
    raw_dir = Path(cfg["DIRECTORIES"][f"DATA_RAW_{RELEASE}"])
    files = cfg["DATASETS"][RELEASE]["FILES"]

    print("Loading datasets...")
    model_df = pd.read_csv(raw_dir / files["MODEL"])
    gene_df = pd.read_csv(raw_dir / files["GENE_METADATA"], low_memory=False)
    effect_df = pd.read_csv(raw_dir / files["CRISPR_GENE_EFFECT"], index_col=0)
    expr_df = pd.read_csv(raw_dir / files["EXPRESSION_TPM"])

    effect_df.columns = [c.split()[0] for c in effect_df.columns]
    metadata_cols = {"Unnamed: 0", "SequencingID", "ModelID", "IsDefaultEntryForModel",
                     "ModelConditionID", "IsDefaultEntryForMC"}
    expr_df.columns = [c.split()[0] if c not in metadata_cols else c for c in expr_df.columns]

    # Drop genes missing in > 300 lines (matches the other comparison scripts).
    na_counts = effect_df.isna().sum(axis=0)
    effect_df = effect_df.loc[:, ~effect_df.columns.duplicated()]
    effect_df = effect_df[na_counts[na_counts <= 300].index]

    myeloid_cl = model_df[
        (model_df["OncotreeLineage"] == "Myeloid")
        & (model_df["OncotreePrimaryDisease"] != "Non-Cancerous")
    ]["ModelID"].tolist()
    target = sorted(set(myeloid_cl) & set(effect_df.index))
    print(f"Target cohort: {len(target)} cancer-Myeloid cell lines")

    ess_clean, non_ess_clean, _ = get_ground_truth_sets(
        effect_subset=effect_df.loc[target],
        expr_subset=expr_df[expr_df["ModelID"].isin(target)],
        valid_cl=target,
    )
    strongly = sorted(
        set(gene_df.loc[gene_df["selectivity"] == "strongly selective", "symbol"])
        & set(effect_df.columns)
    )
    print(f"  common-essential: {len(ess_clean)} | non-essential: {len(non_ess_clean)} "
          f"| strongly-selective: {len(strongly)}")

    target_effect = effect_df.loc[target]

    if dry_run:
        # Keep a fast, representative gene subset: controls + SSD + a seeded random 2000.
        rng = np.random.default_rng(42)
        keep = set(ess_clean) | set(non_ess_clean) | set(strongly)
        pool = [g for g in target_effect.columns if g not in keep]
        keep |= set(rng.choice(pool, size=min(2000, len(pool)), replace=False))
        keep = [g for g in target_effect.columns if g in keep]
        target_effect = target_effect[keep]
        print(f"  [dry-run] restricted to {target_effect.shape[1]} genes")

    # DepMap released per-line dependency probability -- an alternative posterior matrix.
    dep_path = raw_dir / files["CRISPR_GENE_DEPENDENCY"]
    dep_df = None
    if dep_path.exists():
        dep_df = pd.read_csv(dep_path, index_col=0)
        dep_df.columns = [c.split()[0] for c in dep_df.columns]
        dep_df = dep_df.loc[:, ~dep_df.columns.duplicated()]
        dep_df = dep_df.reindex(index=target_effect.index, columns=target_effect.columns)

    return dict(
        effect=target_effect, ess=ess_clean, non=non_ess_clean, strongly=strongly,
        dep=dep_df, gene_sets={
            "essential": ess_clean, "non_essential": non_ess_clean,
            "strongly_selective": strongly,
        },
    )


# --------------------------------------------------------------------------- #
# GSEA
# --------------------------------------------------------------------------- #
def run_gsea(scores: pd.Series, gene_sets: dict, permutations: int):
    ranked = scores.dropna().sort_values(ascending=False)
    # tie-break with tiny seeded noise (GSEA dislikes exact ties)
    rng = np.random.default_rng(42)
    ranked = ranked + rng.normal(0, 1e-9, len(ranked))
    res = gp.prerank(
        rnk=ranked.sort_values(ascending=False), gene_sets=gene_sets, outdir=None,
        permutation_num=permutations, min_size=1, max_size=100000,
        pheno_pos="Pos", seed=42, verbose=False,
    )
    return res.res2d


# --------------------------------------------------------------------------- #
# Variants
# --------------------------------------------------------------------------- #
def build_variants():
    """(name, kind, method, kwargs). kind in {own, injected}."""
    variants = []
    for m in SCORE_METHODS:
        variants.append((f"Posterior_{m}", "own", m, {}))
    variants.append(("Posterior_bimodal_ungated", "own", "bimodal", {"gate": False}))
    variants.append(("Posterior_bimodal_DepMapDep", "injected", "bimodal", {}))
    return variants


def score_variant(kind, method, kwargs, data, shared):
    """Per-gene score Series for one variant, as a **continuous gated-on-top ranking**.

    The scorer is evaluated ungated (a continuous value for every gene); then genes that
    pass the two-sided gate are shifted above all non-gated genes by a full span. This
    keeps a real crossing on top while (a) leaving a continuous tail GSEA can read
    (hard-zeroing the ~16k non-crossing genes would tie the tail and blind GSEA) and
    (b) correctly demoting pan-essential / death-vs-death genes (which fail the gate)
    below the whole gated block. ``kwargs={'gate': False}`` returns the raw ungated
    scorer (the explicit no-gate contrast).

    The posterior matrix depends on ``kind``: the cohort mixture-KDE posterior for
    ``own``, DepMap's released dependency matrix for ``injected`` (scored by the same
    code -- it is just a different posterior). Each posterior gets its own gate.
    """
    if kind == "injected":
        posterior_matrix = data["dep"]
        if posterior_matrix is None:
            return None
        gate_df = gate_counts(posterior_matrix, tail=TAIL)
    else:
        posterior_matrix = shared["post"]
        gate_df = shared["gate"]

    raw = compute_posterior_variability(
        posterior_matrix, method=method, k=K, tail=TAIL, eps=EPS, gate=False, gate_df=gate_df,
    )
    if kwargs.get("gate", True) is False:
        return raw
    cols = posterior_matrix.columns
    gate_pass = gate_mask(gate_df, k=K).reindex(cols).fillna(False)
    span = float(np.nanmax(raw.to_numpy()) - np.nanmin(raw.to_numpy())) + 1.0
    return raw + span * gate_pass.astype(float)


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="Compare posterior-variability variants (Myeloid).")
    ap.add_argument("--dry-run", action="store_true", help="Small gene subset + few permutations.")
    args = ap.parse_args()
    permutations = 100 if args.dry_run else 1000

    print("=" * 70)
    print("=== Posterior-transform variable-essentiality variants (Myeloid) ===")

    out_dir = root_dir / "outputs/tables/DepMapVariablyEssential"
    base = out_dir / ("posterior_myeloid_dry" if args.dry_run else "posterior_myeloid")
    results_dir, gsea_dir = base / "results", base / "gsea_parts"
    for d in (results_dir, gsea_dir):
        d.mkdir(parents=True, exist_ok=True)

    data = load_cohort(dry_run=args.dry_run)
    effect = data["effect"]

    # Shared, once: the mixture-KDE posterior (global fit on this cohort) + gate counts.
    # The module no longer sees gene effects or controls -- it scores a posterior matrix
    # whose boundary is P = 0.5 by construction; the gate uses a fixed margin (TAIL).
    print("Fitting the mixture-KDE posterior on the cohort and computing gate counts...")
    fit = fit_posterior_transform(effect, data["ess"], data["non"])
    print(f"  posterior fit: pi_E={fit.pi_e:.4f}, b0(effect)={fit.b0:.4f} -> P=0.5 boundary")
    post = transform_effect_matrix(effect, fit)
    p_non, p_ess = gate_thresholds(TAIL)
    gate_df = gate_counts(post, tail=TAIL)
    n_gated = int(gate_mask(gate_df, k=K).sum())
    print(f"  gate: non-essential P<={p_non}, essential P>={p_ess} (b0=0.5)")
    print(f"  genes passing the two-sided gate (n_ess>={K} AND n_non>={K}): {n_gated}")
    shared = dict(post=post, gate=gate_df)

    variants = build_variants()
    print(f"Enumerated {len(variants)} variants.\n")

    for i, (name, kind, method, kwargs) in enumerate(variants, 1):
        rpath = results_dir / f"{name}_results.tsv"
        gpath = gsea_dir / f"{name}_gsea.tsv"
        if rpath.exists() and gpath.exists():
            print(f"[{i}/{len(variants)}] {name}: already complete, skipping")
            continue
        print(f"[{i}/{len(variants)}] {name} ({kind}/{method}) ...")
        scores = score_variant(kind, method, kwargs, data, shared)
        if scores is None:
            print(f"    (skipped: injected posterior matrix unavailable)")
            continue
        scores = scores.reindex(effect.columns)
        _atomic_save(rpath, lambda p: scores.rename("score").rename_axis("SYMBOL")
                     .reset_index().to_csv(p, sep="\t", index=False))

        gsea = run_gsea(scores, data["gene_sets"], permutations)
        gout = pd.DataFrame({
            "Algorithm": name, "GeneSet": gsea["Term"].values,
            "ES": gsea["ES"].values, "NES": gsea["NES"].values,
            "PValue": gsea["NOM p-val"].values, "FDR": gsea["FDR q-val"].values,
        })
        _atomic_save(gpath, lambda p: gout.to_csv(p, sep="\t", index=False))

    # ------------------------------------------------------------------ #
    # Assemble combined outputs from per-variant artifacts.
    # Dry-run keeps its combined outputs in the dry subdir so it never clobbers the
    # canonical files the companion notebook reads.
    # ------------------------------------------------------------------ #
    combined_dir = base if args.dry_run else out_dir
    print("\nAssembling combined outputs...")
    scores_wide = pd.DataFrame({"SYMBOL": effect.columns})
    for name, *_ in variants:
        rp = results_dir / f"{name}_results.tsv"
        if not rp.exists():
            continue
        rdf = pd.read_csv(rp, sep="\t").set_index("SYMBOL")["score"]
        scores_wide[f"{name}_score"] = scores_wide["SYMBOL"].map(rdf)
    _atomic_save(combined_dir / SCORES_FILE, lambda p: scores_wide.to_csv(p, sep="\t", index=False))
    # A GSEAScore alias table so the companion notebook mirrors the other pipelines.
    gsea_scores = scores_wide.rename(
        columns={c: c.replace("_score", "_GSEAScore") for c in scores_wide.columns if c.endswith("_score")})
    _atomic_save(combined_dir / GSEA_SCORES_FILE, lambda p: gsea_scores.to_csv(p, sep="\t", index=False))

    parts = sorted(gsea_dir.glob("*_gsea.tsv"))
    combined = pd.concat((pd.read_csv(p, sep="\t") for p in parts), ignore_index=True)
    _atomic_save(combined_dir / GSEA_RESULTS_FILE, lambda p: combined.to_csv(p, sep="\t", index=False))

    # ------------------------------------------------------------------ #
    # Diagnostics for the default method: gate counts + modality + stability (gated genes).
    # ------------------------------------------------------------------ #
    print("Computing diagnostics for the default method (gated genes)...")
    gated_genes = gate_mask(gate_df, k=K)
    gated_list = list(gated_genes[gated_genes].index)
    diag = gate_df.loc[gated_list, ["n_ess", "n_non", "n_valid"]].copy()
    diag["default_score"] = compute_posterior_variability(
        post, method=DEFAULT_METHOD, k=K, tail=TAIL, gate_df=gate_df,
    ).reindex(gated_list)
    diag["within_gene_modality_bic"] = [
        within_gene_modality(post[g].to_numpy()) for g in gated_list
    ]
    if gated_list:
        stab = leave_lines_out_stability(post, tail=TAIL, genes=gated_list, k=K, drop=K)
        diag["gate_stability"] = stab.reindex(gated_list)
    diag = diag.sort_values("default_score", ascending=False)
    _atomic_save(combined_dir / DIAGNOSTICS_FILE,
                 lambda p: diag.rename_axis("SYMBOL").reset_index().to_csv(p, sep="\t", index=False))

    # The boundary is now GLOBAL on the posterior scale (b0 = 0.5; fixed-margin gate),
    # so there is no per-line band. Emit the single global-threshold record instead.
    thresholds_df = pd.DataFrame([{"b0": 0.5, "p_non": p_non, "p_ess": p_ess, "tail": TAIL}])
    _atomic_save(combined_dir / THRESHOLDS_FILE, lambda p: thresholds_df.to_csv(p, sep="\t", index=False))

    # Persist the cohort posterior matrix (cell lines x genes) the module scored, so the
    # companion notebook can place the flagship panel on the posterior scale without
    # re-deriving anything (the P = 0.5 boundary + 0.1/0.9 gate margins are global).
    _atomic_save(combined_dir / POSTERIOR_MATRIX_FILE,
                 lambda p: post.rename_axis("cell_line").to_csv(p, sep="\t"))

    eps_flag = beta_u_epsilon_stability(post, gate_df, k=K)

    # ------------------------------------------------------------------ #
    # Console summary.
    # ------------------------------------------------------------------ #
    print("\nPipeline completed.")
    print(f"  Scores:      {combined_dir / SCORES_FILE}")
    print(f"  GSEA results:{combined_dir / GSEA_RESULTS_FILE}")
    print(f"  Diagnostics: {combined_dir / DIAGNOSTICS_FILE}")
    print(f"\nBeta-U epsilon-stability flag (min Spearman across eps): {eps_flag:.3f} "
          f"({'STABLE' if eps_flag >= 0.9 else 'UNSTABLE - do not ship beta_u as default'})")

    print("\n--- GSEA NES (strongly_selective = the positive control for variable essentiality) ---")
    piv = combined.pivot_table(index="Algorithm", columns="GeneSet", values="NES")
    piv = piv.reindex([n for n, *_ in variants if n in piv.index])
    print(piv.round(3).to_string())

    print("\n--- Spearman correlation of variant rankings (top-gene overlap) ---")
    score_cols = [c for c in scores_wide.columns if c.endswith("_score")]
    ranks = scores_wide[score_cols].rank(ascending=False)
    print(ranks.corr(method="spearman").round(2).to_string())


if __name__ == "__main__":
    main()
