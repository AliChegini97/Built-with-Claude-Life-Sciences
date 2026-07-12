"""
Cross-family comparison of the **cluster representatives of every algorithm family** across
all DEPMAP25Q3 cell lines, on one common gene axis.

Each family's all-cells notebook clusters its variant grid and picks a representative per
cluster (the `is_representative` rows of its `*_Clusters.tsv`). This script gathers **every**
representative of every family — not just the single best — and compares them head to head,
alongside DepMap's **NormLRT** selectivity metric:

  * **Legacy**        (`Legacy_Variants_AllCells_Clusters.tsv`)     -- gene effect
  * **Posterior**     (`Posterior_Variants_AllCells_Clusters.tsv`)  -- global/per-line/DepMap posterior
  * **PCA (effect)**  (`PCA_Variant_Clusters.tsv`)                  -- gene effect
  * **PCA (posterior)** (same reps, global posterior arm)           -- global posterior
  * **NormLRT**       (per-gene normal-vs-skew-t LRT)               -- gene effect

**No strongly-selective (SSD) control.** The SSD gene set is DepMap's NormLRT annotation, so
enriching against it is circular (it rewards exactly the NormLRT-shaped genes) and biased for a
cross-method comparison. We therefore GSEA each method against **only the two confounder
controls** (common-essential and non-essential, both to keep low) and use the **flagship
mt-aaRS panel** (RARS2 + YARS2/FARS2/EARS2/NARS2 — the project's actual targets) as the
unbiased biological positive readout: the percentile at which each method ranks those genes.

**Read-else-compute:** each representative's per-gene score is first read from its family
output table; only if that is missing is it recomputed from the underlying engine (a fallback
is registered for one representative per family; the rest are read-only and error with the
producing script's name). NormLRT has no precomputed table, so it is always computed once via
`ground_truth.compute_normlrt_scores` and cached (tab-separated) to `data/processed`.

Outputs (consumed by `compare_representative_variants_all_cells.ipynb`):
    Representative_Variants_AllCells_Scores.tsv        wide: SYMBOL + <variant>_score
    Representative_Variants_AllCells_GSEA_Results.tsv  long: Variant, GeneSet (ess/non only), ES/NES/PValue/FDR
    Representative_Variants_AllCells_VariantTable.tsv  per variant: family, label, source, NES_ess/non, flagship_mean_pct
    Representative_Variants_AllCells_FlagshipRanks.tsv the mt-aaRS panel percentile per variant

Run from the repo root:
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_representative_variants_all_cells.py
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_representative_variants_all_cells.py --dry-run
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
from apps.DepMapVariablyEssential.modules.decision_boundaries import calculate_boundaries, _subsample
from apps.DepMapVariablyEssential.modules.normalized_pca_variability import (
    calculate_pca_variability, calculate_rpca_variability,
)
from apps.DepMapVariablyEssential.modules.posterior_variability import (
    compute_posterior_variability, gate_counts, gate_mask,
)

TAIL = 0.1
K = 3
CONTROL_CAP = 150_000
CONTROL_SETS = ["essential", "non_essential"]                 # SSD deliberately dropped (see docstring)
FLAGSHIP = ["RARS2", "YARS2", "FARS2", "EARS2", "NARS2"]       # mt-aaRS panel (RARS2 = flagship)
OUT_TABLES = root_dir / "outputs/tables/DepMapVariablyEssential"
PROC = root_dir / "data/processed/DepMapVariablyEssential"

SCORES_FILE = "Representative_Variants_AllCells_Scores.tsv"
GSEA_FILE = "Representative_Variants_AllCells_GSEA_Results.tsv"
VARIANT_FILE = "Representative_Variants_AllCells_VariantTable.tsv"
FLAGSHIP_FILE = "Representative_Variants_AllCells_FlagshipRanks.tsv"

# One family = one source of representatives. ``col`` maps a rep's variant name to the score
# column in ``table``; ``short`` trims the display label. ``PCA_posterior`` reuses the PCA
# reduced-grid reps but reads their score from the posterior-transform table's global arm.
FAMILIES = [
    dict(key="Legacy", abbr="LEG", color="#7570b3",
         clusters="Legacy_Variants_AllCells_Clusters.tsv", name_col="variant",
         table="All_Legacy_Variants_AllCells_Variability_Scores.tsv",
         col=lambda v: f"{v}_score", short=lambda v: v.replace("Legacy_", ""),
         producer="compare_legacy_variability_all_cells.py"),
    dict(key="Posterior", abbr="POS", color="#1b9e77",
         clusters="Posterior_Variants_AllCells_Clusters.tsv", name_col="variant",
         table="All_Posterior_Variants_AllCells_Variability_Scores.tsv",
         col=lambda v: f"{v}_score", short=lambda v: v.replace("Posterior_", ""),
         producer="compare_posterior_variability_all_cells.py"),
    dict(key="PCA_effect", abbr="PCAe", color="#d95f02",
         clusters="PCA_Variant_Clusters.tsv", name_col="Algorithm",
         table="All_PCA_Variants_AllCells_GSEA_Scores.tsv",
         col=lambda v: f"{v}_GSEAScore", short=lambda v: v,
         producer="compare_pca_algorithms_all_cells.py"),
    dict(key="PCA_posterior", abbr="PCAp", color="#e7298a",
         clusters="PCA_Variant_Clusters.tsv", name_col="Algorithm",
         table="Posterior_Transform_PCA_Variability_Scores.tsv",
         col=lambda v: f"{v}_global_GSEAScore", short=lambda v: v,
         producer="compare_posterior_transform_on_pca.py"),
]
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


def _read_column(table_name, column):
    path = OUT_TABLES / table_name
    if not path.exists():
        return None
    df = pd.read_csv(path, sep="\t")
    if "SYMBOL" not in df.columns or column not in df.columns:
        return None
    return df.set_index("SYMBOL")[column]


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


# --------------------------------------------------------------------------- compute fallbacks
# One registered fallback per family (a current cluster representative). Other reps are
# read-only. Kept in sync with the reduced grids: the floor-clipped selection objective
# (max(NES_ess,0)+max(NES_non,0)) retired the old floored death-vs-death reps, so the Legacy
# and Posterior fallbacks now target the current PostKDE / beta_u reps and PCA_effect targets
# the RPCA_CT rep that replaced PCA_CF in cluster c1.
def compute_legacy_postkde_alpha(ctx):
    eff, cohort, ess, non = ctx["effect"], ctx["cohort"], ctx["ess"], ctx["non"]
    df_ess = _subsample(eff.loc[cohort, sorted(set(ess) & set(eff.columns))].values.flatten(), cap=CONTROL_CAP)
    df_ess = df_ess[np.isfinite(df_ess)]
    df_non = _subsample(eff.loc[cohort, sorted(set(non) & set(eff.columns))].values.flatten(), cap=CONTROL_CAP)
    df_non = df_non[np.isfinite(df_non)]
    # PostKDE = KDE class densities with the default (equal) prior -- no mixture population.
    b0, b1, b2 = calculate_boundaries(df_non, df_ess, method="posterior", posterior_model="kde")
    return calculate_variability(eff, cohort, b0, b1, b2, overlap_metric="alpha").set_index("SYMBOL")["score_"]


def compute_posterior_global_beta_u(ctx):
    post = _load_matrix(ctx["global_posterior_path"])
    gate = gate_counts(post, tail=TAIL)
    raw = compute_posterior_variability(post, method="beta_u", k=K, tail=TAIL, gate=False, gate_df=gate)
    gate_pass = gate_mask(gate, k=K).reindex(post.columns).fillna(False)
    span = float(np.nanmax(raw.to_numpy()) - np.nanmin(raw.to_numpy())) + 1.0
    return raw + span * gate_pass.astype(float)


def compute_rpca_ct_sf_n10_rank_mean(ctx):
    _, result_df = calculate_rpca_variability(
        ctx["effect"], n_components=10, centralize=True, scale=False, aggregation="rank_mean")
    return 1.0 - result_df.set_index("SYMBOL")["rpca_final_rank"]


def compute_pca_cb0c_sf_n10_rank_mean_global(ctx):
    post = _load_matrix(ctx["global_posterior_path"])
    _, result_df = calculate_pca_variability(
        post, n_components=10, centralize=0.5, scale=False, aggregation="rank_mean")
    return 1.0 - result_df.set_index("SYMBOL")["pca_final_rank"]


FALLBACKS = {
    ("Legacy", "Legacy_PostKDE_alpha"): compute_legacy_postkde_alpha,
    ("Posterior", "Posterior_global_beta_u"): compute_posterior_global_beta_u,
    ("PCA_effect", "RPCA_CT_SF_N10_rank_mean"): compute_rpca_ct_sf_n10_rank_mean,
    ("PCA_posterior", "PCA_Cb0c_SF_N10_rank_mean"): compute_pca_cb0c_sf_n10_rank_mean_global,
}


def compute_normlrt(ctx):
    cache = ctx["normlrt_cache"]
    if cache.exists():
        print(f"    reading cached NormLRT: {cache}")
        return pd.read_csv(cache, sep="\t", index_col=0)["normlrt"]   # compute_normlrt_scores writes TAB-separated
    print("    computing NormLRT (skew-t LRT per gene; slow, cached on completion)...")
    cache.parent.mkdir(parents=True, exist_ok=True)
    return compute_normlrt_scores(ctx["effect"], n_jobs=-1, cache_path=str(cache), verbose=True)["normlrt"]


# --------------------------------------------------------------------------- enumeration
def enumerate_reps():
    """Every family's cluster representatives -> list of variant dicts."""
    reps = []
    for fam in FAMILIES:
        cpath = OUT_TABLES / fam["clusters"]
        if not cpath.exists():
            raise FileNotFoundError(f"{cpath} missing -- run {fam['producer']} first.")
        cdf = pd.read_csv(cpath, sep="\t")
        sel = cdf[cdf["is_representative"] == True] if "is_representative" in cdf.columns else cdf
        for v in sel[fam["name_col"]]:
            reps.append(dict(key=f"{fam['key']}::{v}", family=fam["key"], variant=v,
                             label=f"{fam['abbr']}:{fam['short'](v)}", color=fam["color"], fam=fam))
    reps.append(dict(key="NormLRT", family="NormLRT", variant="NormLRT",
                     label="NormLRT", color=NORMLRT_COLOR, fam=None))
    return reps


def get_score(rep, ctx):
    """Read the rep's per-gene score from its family table; else compute (fallback); else error."""
    if rep["family"] == "NormLRT":
        return compute_normlrt(ctx), "computed"
    fam = rep["fam"]
    s = _read_column(fam["table"], fam["col"](rep["variant"]))
    if s is not None:
        return s, "read"
    fn = FALLBACKS.get((rep["family"], rep["variant"]))
    if fn is not None:
        print(f"    {fam['table']} missing -> computing {rep['variant']} from engine ...")
        return fn(ctx), "computed"
    raise FileNotFoundError(
        f"Score for {rep['key']} unavailable ({fam['table']} absent and no compute-fallback "
        f"registered). Run {fam['producer']} to produce it.")


def load_control_sets(effect_cols):
    cg_path = OUT_TABLES / "pca_all_cells/control_gene_sets.json"
    if not cg_path.exists():
        raise FileNotFoundError(f"Expected cached control gene sets at {cg_path}.")
    cg = json.load(open(cg_path))
    genes = set(effect_cols)
    return {k: sorted(set(cg[k]) & genes) for k in CONTROL_SETS}


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description="Compare every family's cluster representatives across all cell lines (no SSD).")
    ap.add_argument("--dry-run", action="store_true", help="Small gene subset + few permutations + capped/_dry NormLRT.")
    args = ap.parse_args()
    permutations = 100 if args.dry_run else 1000

    print("=" * 70)
    print("=== Cluster-representative cross-method comparison across ALL cell lines (no SSD) ===")

    cfg = load_config()
    release = get_default_release(cfg)
    require_release_data(release, cfg)
    raw_dir = Path(cfg["DIRECTORIES"][f"DATA_RAW_{release}"])
    files = cfg["DATASETS"][release]["FILES"]

    print("Loading CRISPRGeneEffect.csv...")
    effect = _load_matrix(raw_dir / files["CRISPR_GENE_EFFECT"])
    print(f"  {effect.shape[0]} lines x {effect.shape[1]} genes")

    gene_sets = load_control_sets(effect.columns)
    print("  control gene sets (confounders only): "
          + ", ".join(f"{k}={len(v)}" for k, v in gene_sets.items()) + "  [SSD dropped]")

    if args.dry_run:
        rng = np.random.default_rng(42)
        keep = set(FLAGSHIP) & set(effect.columns)   # force-include the flagship panel so the dry readout is exercised
        for v in gene_sets.values():
            keep |= set(v[:150])
        pool = [g for g in effect.columns if g not in keep]
        keep |= set(rng.choice(pool, size=min(600, len(pool)), replace=False))
        keep = [g for g in effect.columns if g in keep]
        effect = effect[keep]
        gene_sets = {k: sorted(set(v) & set(keep)) for k, v in gene_sets.items()}
        print(f"  [dry-run] restricted to {len(keep)} genes")

    normlrt_cache = PROC / (f"normlrt_scores_{release}_dry.csv" if args.dry_run
                            else f"normlrt_scores_{release}.csv")
    ctx = dict(effect=effect, cohort=effect.index.tolist(), release=release,
               ess=gene_sets["essential"], non=gene_sets["non_essential"],
               global_posterior_path=PROC / f"posterior_essential_mixture_kde_{release}.csv",
               normlrt_cache=normlrt_cache)

    reps = enumerate_reps()
    by_fam = {}
    for r in reps:
        by_fam[r["family"]] = by_fam.get(r["family"], 0) + 1
    print(f"\nEnumerated {len(reps)} representatives: "
          + ", ".join(f"{k}={n}" for k, n in by_fam.items()))

    # ---- obtain each score (read-else-compute) ----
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

    out_base = OUT_TABLES / "representative_all_cells_dry" if args.dry_run else OUT_TABLES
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
