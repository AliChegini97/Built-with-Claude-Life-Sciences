"""
Relate DepMap essentiality tiers to human population-constraint metrics and
dosage / inheritance categories.

Pipeline
--------
1. Assign every screened gene to a tier: common-essential (DepMap inferred),
   variably-essential (NormLRT strongly-selective, cached), non-essential
   (Achilles controls), or 'other'.
2. Join gnomAD LOEUF/pLI/mis_z, GeneBayes s_het, ClinGen haploinsufficiency, and
   Gene2Phenotype allelic requirement onto the gene universe.
3. Contrast constraint across tiers; build the biallelic-vs-heterozygous
   DISCORDANCE quadrants; stratify the key contrast by AD/AR to expose the
   zygosity confound; check the positive (common-essential) and negative
   (olfactory) controls.

The point is NOT to rediscover "essential genes are constrained" (a positive
control baked into the constraint metrics) but to characterize the DISCORDANCE
and the variably-essential middle tier. See docs/essentiality_vs_constraint.md.

Run:  PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/essentiality_vs_constraint.py
"""

import csv
import os

import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu

from shared_utils.python.config_loader import load_config, get_default_release, require_release_data
from apps.DepMapVariablyEssential.modules.constraint_integration import (
    build_master_table, _strip_symbol,
)

RELEASE = get_default_release()
GNOMAD_VERSION = "v2"          # 'v2' (default, most-cited) or 'v4'
NORMLRT_THRESHOLD = 100.0      # DepMap SSD cutoff (Dharia 2021 / McDonald 2017)
CONSTRAINED_LOEUF = 0.35       # conservative gnomAD "constrained" cutoff
TIER_ORDER = ["common_essential", "variably_essential", "non_essential", "other"]


# --------------------------------------------------------------------------- #
def _project_root(cfg):
    # DIRECTORIES are absolutized to <root>/<rel> by config_loader; peel one level.
    return os.path.dirname(cfg["DIRECTORIES"]["DATA_BASE"])


def _out_dir(cfg):
    d = os.path.join(_project_root(cfg), "outputs", "tables", "DepMapVariablyEssential")
    os.makedirs(d, exist_ok=True)
    return d


def _read_symbol_list(path, col):
    return {_strip_symbol(x) for x in pd.read_csv(path)[col].dropna()}


def cliffs_delta(a, b):
    """Cliff's delta via the Mann-Whitney U (a vs b). +1: a>b, -1: a<b."""
    a = np.asarray(a, float); a = a[~np.isnan(a)]
    b = np.asarray(b, float); b = b[~np.isnan(b)]
    if len(a) == 0 or len(b) == 0:
        return np.nan, np.nan
    u, p = mannwhitneyu(a, b, alternative="two-sided")
    return 2.0 * u / (len(a) * len(b)) - 1.0, p


# --------------------------------------------------------------------------- #
def assign_tiers(cfg, gene_universe):
    """Return a Series (index=symbol) mapping each gene to its essentiality tier."""
    rel = RELEASE.upper()
    raw = cfg["DIRECTORIES"][f"DATA_RAW_{rel}"]
    files = cfg["DATASETS"][rel]["FILES"]

    common = _read_symbol_list(os.path.join(raw, files["CRISPR_INFERRED_COMMON_ESSENTIALS"]), "Essentials")
    noness = _read_symbol_list(os.path.join(raw, files["NONESSENTIAL_CONTROLS"]), "Gene")

    # Variably-essential = NormLRT strongly-selective (cached pan-cancer scores).
    normlrt_path = os.path.join(_out_dir(cfg), "NormLRT_scores_all.tsv")
    variably = set()
    if os.path.exists(normlrt_path):
        nl = pd.read_csv(normlrt_path, sep="\t", index_col=0)
        nl.index = [_strip_symbol(g) for g in nl.index]
        ssd = nl[(nl["normlrt"] >= NORMLRT_THRESHOLD) & (nl["left_skew"] == True)]  # noqa: E712
        variably = set(ssd.index) - common - noness
    else:
        print(f"  [warn] NormLRT cache not found at {normlrt_path}; variably_essential tier empty.")

    tier = pd.Series("other", index=pd.Index(sorted(gene_universe), name="symbol"), dtype=object)
    tier[tier.index.isin(variably)] = "variably_essential"
    tier[tier.index.isin(noness)] = "non_essential"
    tier[tier.index.isin(common)] = "common_essential"      # highest priority
    return tier


# --------------------------------------------------------------------------- #
def summarize_tiers(df):
    rows = []
    for t in TIER_ORDER:
        s = df[df.tier == t]
        loeuf, shet, pli = s["LOEUF"].dropna(), s["s_het"].dropna(), s["pLI"].dropna()
        rows.append({
            "tier": t, "n_genes": len(s),
            "n_LOEUF": len(loeuf), "LOEUF_median": loeuf.median(),
            "LOEUF_q25": loeuf.quantile(.25), "LOEUF_q75": loeuf.quantile(.75),
            "pct_constrained_LOEUF<0.35": 100 * (loeuf < CONSTRAINED_LOEUF).mean() if len(loeuf) else np.nan,
            "n_shet": len(shet), "shet_median": shet.median(),
            "pLI_median": pli.median(),
            "pct_haploinsuff_HI3": 100 * (s["HI_class"] == "dominant_HI").mean(),
            "pct_olfactory": 100 * s["is_olfactory"].mean(),
        })
    return pd.DataFrame(rows)


def pairwise_tests(df):
    rows = []
    pairs = [("common_essential", "variably_essential"),
             ("variably_essential", "non_essential"),
             ("common_essential", "non_essential")]
    for metric in ["LOEUF", "s_het"]:
        for g1, g2 in pairs:
            a = df.loc[df.tier == g1, metric]
            b = df.loc[df.tier == g2, metric]
            d, p = cliffs_delta(a, b)
            rows.append({"metric": metric, "group1": g1, "group2": g2,
                         "n1": a.notna().sum(), "n2": b.notna().sum(),
                         "median1": a.median(), "median2": b.median(),
                         "cliffs_delta": d, "mwu_p": p})
    # Omnibus across the three defined tiers.
    for metric in ["LOEUF", "s_het"]:
        groups = [df.loc[df.tier == t, metric].dropna() for t in TIER_ORDER[:3]]
        H, p = kruskal(*groups)
        rows.append({"metric": metric, "group1": "KRUSKAL(3 tiers)", "group2": "-",
                     "n1": sum(len(g) for g in groups), "n2": np.nan,
                     "median1": np.nan, "median2": np.nan, "cliffs_delta": H, "mwu_p": p})
    return pd.DataFrame(rows)


def discordance_table(df):
    """3x2 tier x constrained(LOEUF), with off-diagonal quadrant sizes."""
    d = df[df.tier.isin(TIER_ORDER[:3])].copy()
    d = d[d["LOEUF"].notna()]
    d["constrained"] = np.where(d["LOEUF"] < CONSTRAINED_LOEUF, "constrained", "unconstrained")
    ct = pd.crosstab(d.tier, d.constrained)
    ct = ct.reindex(index=[t for t in TIER_ORDER[:3] if t in ct.index])
    # Discordant quadrants of interest:
    ce_unc = d[(d.tier == "common_essential") & (d.constrained == "unconstrained")]
    ne_con = d[(d.tier == "non_essential") & (d.constrained == "constrained")]
    return ct, ce_unc, ne_con


def dominance_stratified(df):
    """Constraint by tier x allelic_class, plus the AD-vs-AR-within-common test."""
    rows = []
    for t in TIER_ORDER[:3]:
        for ac in ["AD", "AR", "AD_and_AR"]:
            s = df[(df.tier == t) & (df.allelic_class == ac)]
            rows.append({"tier": t, "allelic_class": ac, "n": len(s),
                         "LOEUF_median": s["LOEUF"].median(),
                         "shet_median": s["s_het"].median()})
    strat = pd.DataFrame(rows)

    # Confound test: within common-essential genes, are AR genes less constrained
    # (higher LOEUF) than AD genes? Population metrics should fail to flag recessive
    # cell-essential genes (Balick 2022).
    ce = df[df.tier == "common_essential"]
    ad_loeuf = ce.loc[ce.allelic_class == "AD", "LOEUF"]
    ar_loeuf = ce.loc[ce.allelic_class == "AR", "LOEUF"]
    d, p = cliffs_delta(ar_loeuf, ad_loeuf)
    confound = {"test": "common_essential: AR vs AD LOEUF",
                "n_AR": ar_loeuf.notna().sum(), "n_AD": ad_loeuf.notna().sum(),
                "median_AR": ar_loeuf.median(), "median_AD": ad_loeuf.median(),
                "cliffs_delta_AR_vs_AD": d, "mwu_p": p}
    return strat, confound


def category_constraint(df):
    rows = []
    for label, mask in [
        ("ClinGen_dominant_HI", df.HI_class == "dominant_HI"),
        ("ClinGen_recessive", df.HI_class == "recessive"),
        ("ClinGen_dosage_insensitive", df.HI_class == "dosage_insensitive"),
        ("G2P_AD", df.allelic_class == "AD"),
        ("G2P_AR", df.allelic_class == "AR"),
        ("olfactory_receptor", df.is_olfactory),
        ("background_all", pd.Series(True, index=df.index)),
    ]:
        s = df[mask]
        rows.append({"category": label, "n": len(s),
                     "LOEUF_median": s["LOEUF"].median(),
                     "shet_median": s["s_het"].median(),
                     "pLI_median": s["pLI"].median()})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
def main():
    cfg = load_config()
    out = _out_dir(cfg)

    # Gene universe = DepMap CRISPR-screened genes (header only; fast).
    rel = RELEASE.upper()
    require_release_data(rel, cfg)
    effect_path = os.path.join(cfg["DIRECTORIES"][f"DATA_RAW_{rel}"],
                               cfg["DATASETS"][rel]["FILES"]["CRISPR_GENE_EFFECT"])
    with open(effect_path) as fh:
        header = next(csv.reader(fh))
    universe = [_strip_symbol(c) for c in header[1:]]
    print(f"Gene universe: {len(universe)} DepMap-screened genes ({RELEASE}).")

    print("Building master constraint/category table...")
    master = build_master_table(universe, release=RELEASE, gnomad=GNOMAD_VERSION, cfg=cfg)

    tier = assign_tiers(cfg, set(universe))
    master["tier"] = tier.reindex(master.index).fillna("other")

    counts = master["tier"].value_counts().reindex(TIER_ORDER).fillna(0).astype(int)
    print("Tier sizes:", counts.to_dict())
    cov = 100 * master["LOEUF"].notna().mean()
    print(f"gnomAD LOEUF coverage: {cov:.1f}% | s_het coverage: {100*master['s_het'].notna().mean():.1f}%")

    # --- analyses ---
    tier_summary = summarize_tiers(master)
    tests = pairwise_tests(master)
    ct, ce_unc, ne_con = discordance_table(master)
    strat, confound = dominance_stratified(master)
    catc = category_constraint(master)

    # --- write ---
    master.reset_index().to_csv(os.path.join(out, "EssentialityConstraint_gene_table.tsv"),
                                sep="\t", index=False)
    tier_summary.to_csv(os.path.join(out, "EssentialityConstraint_tier_summary.tsv"), sep="\t", index=False)
    tests.to_csv(os.path.join(out, "EssentialityConstraint_pairwise_tests.tsv"), sep="\t", index=False)
    ct.to_csv(os.path.join(out, "EssentialityConstraint_discordance.tsv"), sep="\t")
    strat.to_csv(os.path.join(out, "EssentialityConstraint_dominance_stratified.tsv"), sep="\t", index=False)
    catc.to_csv(os.path.join(out, "EssentialityConstraint_category_constraint.tsv"), sep="\t", index=False)
    ce_unc.reset_index()[["symbol", "LOEUF", "s_het", "HI_class", "allelic_class"]].to_csv(
        os.path.join(out, "EssentialityConstraint_commonEssential_unconstrained.tsv"), sep="\t", index=False)

    # --- console summary ---
    print("\n================  HEADLINE RESULTS  ================")
    print("\n[Tier constraint summary]")
    print(tier_summary[["tier", "n_genes", "LOEUF_median", "shet_median",
                        "pct_constrained_LOEUF<0.35", "pct_haploinsuff_HI3"]].to_string(index=False))
    print("\n[Positive/negative controls]  common-essential should be LOW LOEUF; olfactory should be HIGH")
    print(catc[catc.category.isin(["olfactory_receptor", "ClinGen_dominant_HI",
                                   "ClinGen_recessive", "background_all"])].to_string(index=False))
    print("\n[Discordance: tier x constrained(LOEUF<0.35)]")
    print(ct.to_string())
    print(f"  -> common-essential BUT unconstrained (candidate recessive/paralog-buffered): {len(ce_unc)} genes")
    print(f"  -> non-essential BUT constrained (candidate developmental-lethal / dominant): {len(ne_con)} genes")
    print("\n[Zygosity confound test] within common-essential, AR vs AD LOEUF")
    print(f"  n_AR={confound['n_AR']} (median LOEUF {confound['median_AR']:.3f}) vs "
          f"n_AD={confound['n_AD']} (median LOEUF {confound['median_AD']:.3f})")
    print(f"  Cliff's delta (AR vs AD) = {confound['cliffs_delta_AR_vs_AD']:.3f}, MWU p = {confound['mwu_p']:.2e}")
    print("  (positive delta => AR common-essentials are LESS constrained => the confound is real)")
    print(f"\nWrote 7 tables to {out}")


if __name__ == "__main__":
    main()
