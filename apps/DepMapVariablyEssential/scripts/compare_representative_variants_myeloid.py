"""
Cross-family comparison of the **cluster representatives of every algorithm family** on the
**cancer-Myeloid cohort**, on one common gene axis. Myeloid mirror of
``compare_representative_variants_all_cells.py``.

Each family's variant-grid notebook clusters its variants and picks a representative per
cluster (the ``is_representative`` rows of its ``*_Clusters.tsv``). The blind selection of
*which* variants are representative is a fixed property of each algorithm, so this script
reuses the **same 24 representatives** as the all-cells comparison and re-scores every one of
them **on the Myeloid cohort only**, alongside DepMap's **NormLRT** selectivity metric:

  * **Legacy**        (``Legacy_Variants_AllCells_Clusters.tsv``)     -- gene effect
  * **Posterior**     (``Posterior_Variants_AllCells_Clusters.tsv``)  -- global/per-line/DepMap posterior
  * **PCA (effect)**  (``PCA_Variant_Clusters.tsv``)                  -- gene effect
  * **PCA (posterior)** (same reps, global posterior arm)             -- global posterior
  * **NormLRT**       (per-gene normal-vs-skew-t LRT)                 -- gene effect

**Compute-on-cohort (not read-from-table).** The all-cells comparison could *read* each rep's
per-gene score from a precomputed reduced-grid family table. Those reduced-grid tables do not
exist for the Myeloid cohort (the myeloid family scripts use a different PCA parameterisation
and a global-only posterior arm), so this script **recomputes** every representative on the
Myeloid effect matrix / cohort posteriors via the same engines and the same recipes as the
all-cells family scripts. This is cheap here: the cohort is ~40 lines, so fitting the cohort
posteriors, the per-cell ``b0`` boundaries, and the PCA decompositions all run in seconds.
NormLRT is read from its cached myeloid table when present, else computed once and cached.

To keep the cross-method comparison coherent every family is fit against **one** control set
(``pca_all_cells/control_gene_sets.json`` -- the same Achilles common-essential / non-essential
lists the all-cells comparison uses). **No strongly-selective (SSD) control:** SSD is DepMap's
NormLRT annotation, so enriching against it is circular and biased for a cross-method compare.
We GSEA each method against **only the two confounder controls** (common-essential and
non-essential, both to keep low) and use the **flagship mt-aaRS panel** (RARS2 +
YARS2/FARS2/EARS2/NARS2 -- the project's actual targets) as the unbiased biological positive
readout: the percentile at which each method ranks those genes.

Outputs (consumed by ``compare_representative_variants_myeloid.ipynb``):
    Representative_Variants_Myeloid_Scores.tsv        wide: SYMBOL + <variant>_score
    Representative_Variants_Myeloid_GSEA_Results.tsv  long: Variant, GeneSet (ess/non only), ES/NES/PValue/FDR
    Representative_Variants_Myeloid_VariantTable.tsv  per variant: family, label, source, NES_ess/non, flagship_mean_pct
    Representative_Variants_Myeloid_FlagshipRanks.tsv the mt-aaRS panel percentile per variant

Run from the repo root:
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_representative_variants_myeloid.py
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_representative_variants_myeloid.py --dry-run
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
from apps.DepMapVariablyEssential.modules.ground_truth import compute_normlrt_scores
from apps.DepMapVariablyEssential.modules.legacy_variability import calculate_variability
from apps.DepMapVariablyEssential.modules.decision_boundaries import (
    calculate_boundaries, compute_boundaries_from_sets, _subsample,
)
from apps.DepMapVariablyEssential.modules.normalized_pca_variability import (
    calculate_pca_variability, calculate_rpca_variability,
)
from apps.DepMapVariablyEssential.modules.posterior_variability import (
    compute_posterior_variability, gate_counts, gate_mask,
)
from apps.DepMapVariablyEssential.modules.mixture_kde_posterior import (
    fit_posterior_transform, fit_posterior_transform_per_line, transform_effect_matrix,
)

TAIL = 0.1
K = 3
EPS = 1e-3
CONTROL_CAP = 150_000
CONTROL_SETS = ["essential", "non_essential"]                 # SSD deliberately dropped (see docstring)
FLAGSHIP = ["RARS2", "YARS2", "FARS2", "EARS2", "NARS2"]       # mt-aaRS panel (RARS2 = flagship)
# The single boundary setting for the PCA-family b0 (identical to compare_pca_algorithms_all_cells.py).
B0_SETTING = dict(method="posterior", posterior_model="kde", posterior_prior="mixture_kde")

OUT_TABLES = root_dir / "outputs/tables/DepMapVariablyEssential"
PROC = root_dir / "data/processed/DepMapVariablyEssential"

SCORES_FILE = "Representative_Variants_Myeloid_Scores.tsv"
GSEA_FILE = "Representative_Variants_Myeloid_GSEA_Results.tsv"
VARIANT_FILE = "Representative_Variants_Myeloid_VariantTable.tsv"
FLAGSHIP_FILE = "Representative_Variants_Myeloid_FlagshipRanks.tsv"

# PCA-family: name -> (variability function, result-column prefix).
PCA_FAMILY_FN = {"PCA": (calculate_pca_variability, "pca"),
                 "RPCA": (calculate_rpca_variability, "rpca")}
# Full legacy boundary-method table (mirrors METHODS in compare_legacy_variability_all_cells.py),
# so ANY legacy cluster representative resolves -- e.g. Midpoint, selected after the floor-clipped
# reselection retired the mixture-prior PostMixKDE rep. Non-mixture methods use an equal prior
# (no population); the PostMix* methods pass the data-driven mixture population (see compute_legacy_rep).
LEGACY_METHODS = {
    "Midpoint":    ("midpoint",  {}),
    "Post":        ("posterior", {}),
    "PostKDE":     ("posterior", {"posterior_model": "kde"}),
    "PostMixGMM":  ("posterior", {"posterior_model": "gaussian", "posterior_prior": "mixture"}),
    "PostMixKDE":  ("posterior", {"posterior_model": "kde",      "posterior_prior": "mixture"}),
    "PostMixSkew": ("posterior", {"posterior_model": "skewnorm", "posterior_prior": "mixture"}),
    "PostMixT":    ("posterior", {"posterior_model": "t",        "posterior_prior": "mixture"}),
}
NORMLRT_COLOR = "#666666"


# --------------------------------------------------------------------------- helpers
def _atomic_save(final_path, write_fn):
    final_path = Path(final_path)
    tmp = final_path.with_name(f".{final_path.name}.partial")
    write_fn(tmp)
    os.replace(tmp, final_path)


def _load_matrix(path):
    df = pd.read_csv(path, index_col=0)
    df.columns = [c.split()[0] for c in df.columns]
    df = df.loc[:, ~df.columns.duplicated()]
    return df


def run_gsea(scores: pd.Series, gene_sets: dict, permutations: int):
    ranked = scores.dropna()
    rng = np.random.default_rng(42)
    ranked = ranked + rng.normal(0, 1e-9, len(ranked))
    res = gp.prerank(
        rnk=ranked.sort_values(ascending=False), gene_sets=gene_sets, outdir=None,
        permutation_num=permutations, min_size=1, max_size=100000,
        pheno_pos="Pos", seed=42, verbose=False,
    )
    return res.res2d


# --------------------------------------------------------------------------- posterior scoring
def score_variant(post, scorer):
    """Continuous gated-on-top ranking (identical contract to the posterior family scripts):
    the raw scorer for every gene, with gate-passing genes lifted above the whole non-gated
    block by a full span (keeps a continuous tail for GSEA while demoting pan-*/death-vs-death
    genes that fail the gate). Each posterior arm gets its own gate on the P = 0.5 boundary."""
    gate = gate_counts(post, tail=TAIL)
    raw = compute_posterior_variability(post, method=scorer, k=K, tail=TAIL, eps=EPS,
                                        gate=False, gate_df=gate)
    gate_pass = gate_mask(gate, k=K).reindex(post.columns).fillna(False)
    span = float(np.nanmax(raw.to_numpy()) - np.nanmin(raw.to_numpy())) + 1.0
    return raw + span * gate_pass.astype(float)


# --------------------------------------------------------------------------- per-family computors
def compute_posterior_rep(variant, ctx):
    """``Posterior_<arm>_<scorer>`` -> score the cohort posterior for that arm with that scorer."""
    _, arm, scorer = variant.split("_", 2)
    post = {"global": ctx["global_post"], "perline": ctx["perline_post"],
            "depmap": ctx["depmap_post"]}[arm]
    return score_variant(post, scorer)


def _parse_pca(variant):
    """``PCA_Cb0g_ST_Nauto_comm`` -> (fam_fn, prefix, centralize_label, scale, n_components, aggregation)."""
    parts = variant.split("_")
    fam, c_label, s_label, n_label = parts[0], parts[1], parts[2], parts[3]
    agg_label = "_".join(parts[4:])
    fam_fn, prefix = PCA_FAMILY_FN[fam]
    scale = s_label == "ST"
    n_components = 10 if n_label == "N10" else "auto"
    aggregation = "rank_mean" if agg_label == "rank_mean" else "communality"
    return fam_fn, prefix, c_label, scale, n_components, aggregation


def _centralize_effect(c_label, ctx):
    return {"CT": True, "CF": False,
            "Cb0g": ctx["b0_global"], "Cb0c": ctx["b0_per_cell"]}[c_label]


def _centralize_posterior(c_label):
    # After the posterior transform P = 0.5 is b0 on every line, so both boundary-centering
    # options (Cb0g, Cb0c) collapse to a constant 0.5 shift.
    return {"CT": True, "CF": False, "Cb0g": 0.5, "Cb0c": 0.5}[c_label]


def compute_pca_effect_rep(variant, ctx):
    fam_fn, prefix, c_label, scale, n_components, aggregation = _parse_pca(variant)
    _, result_df = fam_fn(ctx["effect"], n_components=n_components,
                          centralize=_centralize_effect(c_label, ctx), scale=scale,
                          aggregation=aggregation)
    return 1.0 - result_df.set_index("SYMBOL")[f"{prefix}_final_rank"]


def compute_pca_posterior_rep(variant, ctx):
    fam_fn, prefix, c_label, scale, n_components, aggregation = _parse_pca(variant)
    _, result_df = fam_fn(ctx["global_post"], n_components=n_components,
                          centralize=_centralize_posterior(c_label), scale=scale,
                          aggregation=aggregation)
    return 1.0 - result_df.set_index("SYMBOL")[f"{prefix}_final_rank"]


def compute_legacy_rep(variant, ctx):
    """``Legacy_<method>_<overlap>`` -> boundaries from the cohort controls, then band overlap."""
    parts = variant.split("_")
    overlap = parts[-1]
    method_label = "_".join(parts[1:-1])
    method, params = LEGACY_METHODS[method_label]
    eff, cohort, ess, non = ctx["effect"], ctx["cohort"], ctx["ess"], ctx["non"]
    df_ess = _subsample(eff.loc[cohort, sorted(set(ess) & set(eff.columns))].values.flatten(), cap=CONTROL_CAP)
    df_ess = df_ess[np.isfinite(df_ess)]
    df_non = _subsample(eff.loc[cohort, sorted(set(non) & set(eff.columns))].values.flatten(), cap=CONTROL_CAP)
    df_non = df_non[np.isfinite(df_non)]
    pop = None
    if str(params.get("posterior_prior", "")).lower().startswith("mixture"):
        population = eff.loc[cohort].values.flatten()
        pop = population[np.isfinite(population)]
    b0, b1, b2 = calculate_boundaries(df_non, df_ess, method=method, population=pop, **params)
    return calculate_variability(eff, cohort, b0, b1, b2, overlap_metric=overlap).set_index("SYMBOL")["score_"]


def compute_normlrt(ctx):
    """NormLRT on the Myeloid cohort: prefer the cached myeloid table, else compute + cache."""
    myeloid_table = OUT_TABLES / "NormLRT_scores_myeloid.tsv"
    if not ctx["dry_run"] and myeloid_table.exists():
        print(f"    reading cached myeloid NormLRT: {myeloid_table}")
        df = pd.read_csv(myeloid_table, sep="\t")
        return df.set_index(df.columns[0])["normlrt"], "read"
    cache = ctx["normlrt_cache"]
    if cache.exists():
        print(f"    reading cached NormLRT: {cache}")
        return pd.read_csv(cache, sep="\t", index_col=0)["normlrt"], "computed"
    print("    computing NormLRT on the Myeloid cohort (skew-t LRT per gene; cached on completion)...")
    cache.parent.mkdir(parents=True, exist_ok=True)
    return compute_normlrt_scores(ctx["effect"], n_jobs=-1, cache_path=str(cache), verbose=True)["normlrt"], "computed"


# One family = one source of representatives + one computor (variant name -> per-gene Series).
FAMILIES = [
    dict(key="Legacy", abbr="LEG", color="#7570b3",
         clusters="Legacy_Variants_AllCells_Clusters.tsv", name_col="variant",
         short=lambda v: v.replace("Legacy_", ""), computor=compute_legacy_rep),
    dict(key="Posterior", abbr="POS", color="#1b9e77",
         clusters="Posterior_Variants_AllCells_Clusters.tsv", name_col="variant",
         short=lambda v: v.replace("Posterior_", ""), computor=compute_posterior_rep),
    dict(key="PCA_effect", abbr="PCAe", color="#d95f02",
         clusters="PCA_Variant_Clusters.tsv", name_col="Algorithm",
         short=lambda v: v, computor=compute_pca_effect_rep),
    dict(key="PCA_posterior", abbr="PCAp", color="#e7298a",
         clusters="PCA_Variant_Clusters.tsv", name_col="Algorithm",
         short=lambda v: v, computor=compute_pca_posterior_rep),
]


# --------------------------------------------------------------------------- enumeration
def enumerate_reps():
    """Every family's cluster representatives -> list of variant dicts (same 24 as all-cells)."""
    reps = []
    for fam in FAMILIES:
        cpath = OUT_TABLES / fam["clusters"]
        if not cpath.exists():
            raise FileNotFoundError(f"{cpath} missing -- run the family's all-cells comparison first.")
        cdf = pd.read_csv(cpath, sep="\t")
        sel = cdf[cdf["is_representative"] == True] if "is_representative" in cdf.columns else cdf
        for v in sel[fam["name_col"]]:
            reps.append(dict(key=f"{fam['key']}::{v}", family=fam["key"], variant=v,
                             label=f"{fam['abbr']}:{fam['short'](v)}", color=fam["color"], fam=fam))
    reps.append(dict(key="NormLRT", family="NormLRT", variant="NormLRT",
                     label="NormLRT", color=NORMLRT_COLOR, fam=None))
    return reps


def get_score(rep, ctx):
    if rep["family"] == "NormLRT":
        return compute_normlrt(ctx)
    return rep["fam"]["computor"](rep["variant"], ctx), "computed"


def load_control_sets(effect_cols):
    cg_path = OUT_TABLES / "pca_all_cells/control_gene_sets.json"
    if not cg_path.exists():
        raise FileNotFoundError(f"Expected cached control gene sets at {cg_path}.")
    cg = json.load(open(cg_path))
    genes = set(effect_cols)
    return {k: sorted(set(cg[k]) & genes) for k in CONTROL_SETS}


def select_myeloid_cohort(model_path, effect_index):
    """Cancer-Myeloid ModelIDs present in the effect matrix (identical filter to the other
    myeloid scripts: OncotreeLineage == 'Myeloid' and not Non-Cancerous)."""
    model_df = pd.read_csv(model_path)
    myeloid = model_df[
        (model_df["OncotreeLineage"] == "Myeloid")
        & (model_df["OncotreePrimaryDisease"] != "Non-Cancerous")
    ]["ModelID"].tolist()
    return sorted(set(myeloid) & set(effect_index))


def compute_b0_boundaries(effect, cohort, ess, non):
    """Global and per-cell-line b0 under B0_SETTING, on the Myeloid cohort (small -> serial)."""
    ess_cols = sorted(set(ess) & set(effect.columns))
    non_cols = sorted(set(non) & set(effect.columns))
    b0_global, _, _ = compute_boundaries_from_sets(effect, cohort, ess, non, **B0_SETTING)
    b0_global = float(b0_global)
    per_cell = {}
    for cl in cohort:
        row_ess = effect.loc[cl, ess_cols].values
        row_ess = row_ess[np.isfinite(row_ess)]
        row_non = effect.loc[cl, non_cols].values
        row_non = row_non[np.isfinite(row_non)]
        row_pop = effect.loc[cl].values
        row_pop = row_pop[np.isfinite(row_pop)]
        b0, _, _ = calculate_boundaries(row_non, row_ess, population=row_pop, **B0_SETTING)
        per_cell[cl] = float(b0)
    return b0_global, pd.Series(per_cell).reindex(effect.index)


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(
        description="Compare every family's cluster representatives on the Myeloid cohort (no SSD).")
    ap.add_argument("--dry-run", action="store_true", help="Small gene subset + few permutations + _dry NormLRT.")
    args = ap.parse_args()
    permutations = 100 if args.dry_run else 1000

    print("=" * 74)
    print("=== Cluster-representative cross-method comparison on the MYELOID cohort (no SSD) ===")

    cfg = load_config()
    release = get_default_release(cfg)
    require_release_data(release, cfg)
    raw_dir = Path(cfg["DIRECTORIES"][f"DATA_RAW_{release}"])
    files = cfg["DATASETS"][release]["FILES"]

    print("Loading CRISPRGeneEffect.csv...")
    effect_full = _load_matrix(raw_dir / files["CRISPR_GENE_EFFECT"])
    cohort = select_myeloid_cohort(raw_dir / files["MODEL"], effect_full.index)
    effect = effect_full.loc[cohort]
    print(f"  cancer-Myeloid cohort: {len(cohort)} lines x {effect.shape[1]} genes")

    gene_sets = load_control_sets(effect.columns)
    print("  control gene sets (confounders only): "
          + ", ".join(f"{k}={len(v)}" for k, v in gene_sets.items()) + "  [SSD dropped]")

    if args.dry_run:
        rng = np.random.default_rng(42)
        keep = set(FLAGSHIP) & set(effect.columns)   # force-include the flagship panel
        for v in gene_sets.values():
            keep |= set(v[:150])
        pool = [g for g in effect.columns if g not in keep]
        keep |= set(rng.choice(pool, size=min(600, len(pool)), replace=False))
        keep = [g for g in effect.columns if g in keep]
        effect = effect[keep]
        gene_sets = {k: sorted(set(v) & set(keep)) for k, v in gene_sets.items()}
        print(f"  [dry-run] restricted to {len(keep)} genes")

    ess, non = gene_sets["essential"], gene_sets["non_essential"]

    # ---- cohort posteriors (global + per-line) and b0 boundaries, computed once ----
    print("\nFitting cohort posteriors + b0 boundaries (once)...")
    n_jobs = max(1, (os.cpu_count() or 2) - 1)
    print("  global mixture-KDE posterior ...")
    global_post = transform_effect_matrix(effect, fit_posterior_transform(effect, ess, non))
    print("  per-cell-line mixture-KDE posterior ...")
    perline_fit = fit_posterior_transform_per_line(effect, ess, non, n_jobs=n_jobs, verbose=False)
    perline_post = perline_fit.transform(effect)
    print(f"    per-line fit: {perline_fit.n_fit}/{effect.shape[0]} lines")
    print("  DepMap CRISPRGeneDependency arm ...")
    depmap_full = _load_matrix(raw_dir / files["CRISPR_GENE_DEPENDENCY"])
    dep_lines = [cl for cl in cohort if cl in depmap_full.index]
    depmap_post = depmap_full.loc[dep_lines, [g for g in effect.columns if g in depmap_full.columns]]
    print(f"    depmap arm: {depmap_post.shape[0]} lines x {depmap_post.shape[1]} genes")
    print("  PCA-family b0 (global + per-cell) ...")
    b0_global, b0_per_cell = compute_b0_boundaries(effect, cohort, ess, non)
    print(f"    b0_global = {b0_global:.6f}; per-cell b0 range "
          f"[{b0_per_cell.min():.4f}, {b0_per_cell.max():.4f}]")

    normlrt_cache = PROC / (f"normlrt_scores_myeloid_{release}_dry.csv" if args.dry_run
                            else f"normlrt_scores_myeloid_{release}.csv")
    ctx = dict(effect=effect, cohort=cohort, release=release, dry_run=args.dry_run,
               ess=ess, non=non, global_post=global_post, perline_post=perline_post,
               depmap_post=depmap_post, b0_global=b0_global, b0_per_cell=b0_per_cell,
               normlrt_cache=normlrt_cache)

    reps = enumerate_reps()
    by_fam = {}
    for r in reps:
        by_fam[r["family"]] = by_fam.get(r["family"], 0) + 1
    print(f"\nEnumerated {len(reps)} representatives: "
          + ", ".join(f"{k}={n}" for k, n in by_fam.items()))

    # ---- obtain each score (compute on the cohort; NormLRT read-else-compute) ----
    scores, sources = {}, {}
    for r in reps:
        s, src = get_score(r, ctx)
        scores[r["key"]] = s.groupby(level=0).first()
        sources[r["key"]] = src
        print(f"[{r['key']:42s}] {src}")

    common = sorted(set.intersection(*[set(s.dropna().index) for s in scores.values()]))
    print(f"\nCommon gene axis across all {len(reps)} variants: N={len(common)}"
          + (" [dry-run subset]" if args.dry_run else ""))

    wide = pd.DataFrame({"SYMBOL": common})
    for r in reps:
        wide[f"{r['key']}_score"] = wide["SYMBOL"].map(scores[r["key"]])

    out_base = OUT_TABLES / "representative_myeloid_dry" if args.dry_run else OUT_TABLES
    out_base.mkdir(parents=True, exist_ok=True)
    _atomic_save(out_base / SCORES_FILE, lambda p: wide.to_csv(p, sep="\t", index=False))

    # ---- flagship mt-aaRS panel percentiles (100 = top) ----
    pct = wide.set_index("SYMBOL")[[f"{r['key']}_score" for r in reps]].rank(pct=True) * 100.0
    pct.columns = [r["key"] for r in reps]
    flag = pct.reindex(FLAGSHIP)
    _atomic_save(out_base / FLAGSHIP_FILE, lambda p: flag.round(2).to_csv(p, sep="\t"))
    flag_mean = flag.mean()

    # ---- uniform GSEA per variant vs the two confounder controls (no SSD) ----
    print("\nRunning uniform GSEA per variant (essential + non_essential only)...")
    gsea_rows, var_rows = [], []
    for r in reps:
        s = wide.set_index("SYMBOL")[f"{r['key']}_score"]
        res = run_gsea(s, gene_sets, permutations)
        nes = {}
        for _, row in res.iterrows():
            gsea_rows.append({"Variant": r["key"], "GeneSet": row["Term"], "ES": row["ES"],
                              "NES": row["NES"], "PValue": row["NOM p-val"], "FDR": row["FDR q-val"]})
            nes[row["Term"]] = row["NES"]
        var_rows.append({
            "Variant": r["key"], "family": r["family"], "label": r["label"],
            "variant": r["variant"], "source": sources[r["key"]],
            "NES_ess": nes.get("essential"), "NES_non": nes.get("non_essential"),
            "flagship_mean_pct": round(float(flag_mean[r["key"]]), 2),
        })

    _atomic_save(out_base / GSEA_FILE, lambda p: pd.DataFrame(gsea_rows).to_csv(p, sep="\t", index=False))
    var_df = pd.DataFrame(var_rows).set_index("Variant")
    _atomic_save(out_base / VARIANT_FILE, lambda p: var_df.to_csv(p, sep="\t"))

    # ---- console summary: ranked by the unbiased flagship readout ----
    print("\n--- Variants ranked by mt-aaRS flagship mean percentile (higher = surfaces the targets); "
          "confounders (want low) ---")
    show = var_df.sort_values("flagship_mean_pct", ascending=False)[
        ["family", "label", "NES_ess", "NES_non", "flagship_mean_pct"]]
    print(show.round(2).to_string())
    print("\nPipeline completed.")
    for lbl, f in [("Scores", SCORES_FILE), ("GSEA", GSEA_FILE),
                   ("Variants", VARIANT_FILE), ("Flagship", FLAGSHIP_FILE)]:
        print(f"  {lbl:9s} {out_base / f}")


if __name__ == "__main__":
    main()
