"""
Integrate DepMap essentiality tiers with human population-constraint metrics and
gene-dosage / inheritance categories.

This module only *loads and joins* external resources onto a gene universe; the
scientific analysis (tier contrasts, discordance quadrants, dominance-stratified
tests) lives in ``scripts/essentiality_vs_constraint.py``. See
``docs/essentiality_vs_constraint.md`` for the rationale, the biallelic-vs-
heterozygous confound, and the reference summary.

Join strategy (validated at ~96-99% coverage on the DepMap gene universe):
    DepMap gene SYMBOL --(Gene.csv HGNC map)--> Ensembl gene id --> gnomAD / s_het
with a gene-symbol fallback for the residual that Ensembl misses. gnomAD LOEUF and
GeneBayes s_het are the continuous constraint axes; ClinGen haploinsufficiency and
Gene2Phenotype allelic requirement are the discrete dosage/inheritance axes;
olfactory receptors (HGNC ``horde_id`` / gene family) are the unconstrained control.

All external files are registered under ``DATASETS.GENE_CONSTRAINT`` in
``config/global_settings.yaml`` and live in ``data/raw/gene_constraint/``.
"""

import os
import warnings
from typing import Optional

import numpy as np
import pandas as pd

from shared_utils.python.config_loader import load_config, get_default_release


# --------------------------------------------------------------------------- #
# Paths
# --------------------------------------------------------------------------- #
def _constraint_dir(cfg: dict) -> str:
    return cfg["DIRECTORIES"]["DATA_RAW_GENE_CONSTRAINT"]


def _constraint_file(cfg: dict, key: str) -> str:
    return os.path.join(_constraint_dir(cfg), cfg["DATASETS"]["GENE_CONSTRAINT"]["FILES"][key])


def _depmap_file(cfg: dict, release: str, key: str) -> str:
    rel = release.upper()
    raw = cfg["DIRECTORIES"][f"DATA_RAW_{rel}"]
    return os.path.join(raw, cfg["DATASETS"][rel]["FILES"][key])


def _strip_symbol(col) -> str:
    """'A1BG (1)' -> 'A1BG'; leaves plain symbols untouched."""
    return str(col).split(" (")[0].strip()


# --------------------------------------------------------------------------- #
# HGNC gene annotations (symbol -> Ensembl, olfactory flag, OMIM) from Gene.csv
# --------------------------------------------------------------------------- #
def load_gene_annotations(release: str = None, cfg: Optional[dict] = None) -> pd.DataFrame:
    """
    Return a per-symbol annotation frame from the DepMap HGNC dump (Gene.csv).

    Columns: ``ensembl_gene_id, is_olfactory, gene_group, omim_id``.
    Olfactory receptors are flagged by an HGNC ``horde_id`` or an
    'Olfactory receptor' gene family (the canonical unconstrained control set).
    """
    cfg = cfg or load_config()
    if release is None:
        release = get_default_release(cfg)
    path = _depmap_file(cfg, release, "GENE_METADATA")
    g = pd.read_csv(path, low_memory=False)

    is_or = g["horde_id"].notna() | g["gene_group"].fillna("").str.contains(
        "Olfactory receptor", case=False, regex=False
    )
    out = pd.DataFrame(
        {
            "symbol": g["symbol"],
            "ensembl_gene_id": g["ensembl_gene_id"],
            "is_olfactory": is_or.values,
            "gene_group": g["gene_group"],
            "omim_id": g["omim_id"],
        }
    ).dropna(subset=["symbol"])
    # One row per symbol (HGNC symbols are unique in this dump; guard anyway).
    return out.drop_duplicates(subset="symbol").set_index("symbol")


# --------------------------------------------------------------------------- #
# gnomAD LoF constraint
# --------------------------------------------------------------------------- #
def load_gnomad(version: str = "v2", cfg: Optional[dict] = None) -> pd.DataFrame:
    """
    Load gnomAD gene constraint, normalized to columns:
        ``gene, ensembl_gene_id, pLI, LOEUF, LOEUF_bin, mis_z`` (+ ``cds_length`` for v4).

    ``version`` is 'v2' (v2.1.1 by-gene) or 'v4' (v4.1 constraint_metrics). v2 is
    the most-cited default; v4 adds ~6x samples and a native ``cds_length`` column.
    Rows are reduced to one per Ensembl gene id (v4: prefer MANE-select / canonical).
    """
    cfg = cfg or load_config()
    if version == "v2":
        path = _constraint_file(cfg, "GNOMAD_V2_LOF_BY_GENE")
        df = pd.read_csv(
            path, sep="\t", compression="gzip", low_memory=False,
            usecols=["gene", "gene_id", "pLI", "oe_lof_upper", "oe_lof_upper_bin", "mis_z"],
        ).rename(columns={"gene_id": "ensembl_gene_id", "oe_lof_upper": "LOEUF",
                          "oe_lof_upper_bin": "LOEUF_bin"})
        df["cds_length"] = np.nan
    elif version == "v4":
        path = _constraint_file(cfg, "GNOMAD_V4_CONSTRAINT")
        df = pd.read_csv(
            path, sep="\t", low_memory=False,
            usecols=["gene", "gene_id", "canonical", "mane_select", "lof.pLI",
                     "lof.oe_ci.upper", "lof.oe_ci.upper_bin_decile", "mis.z_score", "cds_length"],
        )
        # Prefer MANE-select, then canonical, so each gene keeps one constraint row.
        df["_rank"] = (df["mane_select"].fillna(False).astype(bool).astype(int) * 2
                       + df["canonical"].fillna(False).astype(bool).astype(int))
        df = (df.sort_values("_rank", ascending=False)
                .drop_duplicates("gene_id")
                .rename(columns={"gene_id": "ensembl_gene_id", "lof.pLI": "pLI",
                                 "lof.oe_ci.upper": "LOEUF",
                                 "lof.oe_ci.upper_bin_decile": "LOEUF_bin",
                                 "mis.z_score": "mis_z"}))
        df = df[["gene", "ensembl_gene_id", "pLI", "LOEUF", "LOEUF_bin", "mis_z", "cds_length"]]
    else:
        raise ValueError(f"Unknown gnomAD version '{version}' (use 'v2' or 'v4').")

    return df.drop_duplicates("ensembl_gene_id")


# --------------------------------------------------------------------------- #
# GeneBayes posterior s_het (Zeng et al. 2024) — best metric for the middle tier
# --------------------------------------------------------------------------- #
def load_shet(cfg: Optional[dict] = None) -> pd.DataFrame:
    """Return ``ensembl_gene_id, s_het`` (posterior mean) from GeneBayes."""
    cfg = cfg or load_config()
    sh = pd.read_csv(_constraint_file(cfg, "SHET_GENEBAYES"), sep="\t")
    out = sh[["ensg", "post_mean"]].rename(
        columns={"ensg": "ensembl_gene_id", "post_mean": "s_het"}
    )
    return out.dropna(subset=["ensembl_gene_id"]).drop_duplicates("ensembl_gene_id")


# --------------------------------------------------------------------------- #
# ClinGen dosage sensitivity (haploinsufficiency)
# --------------------------------------------------------------------------- #
# HI-score legend (ClinGen): 3 = sufficient evidence for dosage pathogenicity
# (dominant / haploinsufficient); 2 = emerging; 1 = little; 0 = no evidence;
# 30 = gene associated with an autosomal-recessive phenotype; 40 = dosage
# insensitive (LoF tolerated).
_HI_CLASS = {3: "dominant_HI", 2: "dominant_HI_emerging", 1: "little_evidence",
             0: "no_evidence", 30: "recessive", 40: "dosage_insensitive"}


def load_clingen(cfg: Optional[dict] = None) -> pd.DataFrame:
    """Return ``symbol, HI_score, TS_score, HI_class`` from ClinGen dosage curation."""
    cfg = cfg or load_config()
    path = _constraint_file(cfg, "CLINGEN_DOSAGE")
    cg = pd.read_csv(path, sep="\t", skiprows=5)
    cg = cg.rename(columns={cg.columns[0]: cg.columns[0].lstrip("#")})
    hi = pd.to_numeric(cg["Haploinsufficiency Score"], errors="coerce")
    ts = pd.to_numeric(cg["Triplosensitivity Score"], errors="coerce")
    out = pd.DataFrame({
        "symbol": cg["Gene Symbol"],
        "HI_score": hi.values,
        "TS_score": ts.values,
        "HI_class": hi.map(_HI_CLASS).values,
    }).dropna(subset=["symbol"])
    return out.drop_duplicates("symbol").set_index("symbol")


# --------------------------------------------------------------------------- #
# Gene2Phenotype allelic requirement (dominant vs recessive)
# --------------------------------------------------------------------------- #
def load_g2p_allelic_requirement(cfg: Optional[dict] = None) -> pd.DataFrame:
    """
    Collapse G2P allelic-requirement records to one row per gene symbol.

    Returns ``symbol, allelic_class`` where allelic_class in
    {AD, AR, AD_and_AR, X_linked, other} derived from monoallelic/biallelic tags.
    A gene with both mono- and bi-allelic disease records is 'AD_and_AR'.
    """
    cfg = cfg or load_config()
    gp = pd.read_csv(_constraint_file(cfg, "G2P_ALLELIC_REQUIREMENT"), low_memory=False)
    gp = gp[["gene symbol", "allelic requirement"]].dropna()
    ar = gp["allelic requirement"].astype(str).str.lower()
    gp = gp.assign(
        _mono=ar.str.contains("monoallelic_autosomal"),
        _bi=ar.str.contains("biallelic_autosomal"),
        _x=ar.str.contains("_x"),
    )
    agg = gp.groupby("gene symbol").agg(mono=("_mono", "any"), bi=("_bi", "any"), x=("_x", "any"))

    def _cls(r):
        if r["mono"] and r["bi"]:
            return "AD_and_AR"
        if r["mono"]:
            return "AD"
        if r["bi"]:
            return "AR"
        if r["x"]:
            return "X_linked"
        return "other"

    out = agg.apply(_cls, axis=1).rename("allelic_class").reset_index()
    return out.rename(columns={"gene symbol": "symbol"}).set_index("symbol")


# --------------------------------------------------------------------------- #
# Master join
# --------------------------------------------------------------------------- #
def build_master_table(gene_list, release: str = None, gnomad: str = "v2",
                       cfg: Optional[dict] = None) -> pd.DataFrame:
    """
    Join every constraint/category resource onto ``gene_list`` (DepMap symbols).

    Returns a frame indexed by gene symbol with the constraint axes
    (``LOEUF, pLI, mis_z, s_het``, ``cds_length`` for v4), the category axes
    (``HI_score, HI_class, TS_score, allelic_class, is_olfactory``), the join key
    (``ensembl_gene_id``), and a ``constraint_source`` flag ('ensembl' | 'symbol' |
    'none') recording how gnomAD was matched. Genes with no external record keep a
    row with NaN metrics so coverage is auditable.
    """
    cfg = cfg or load_config()
    if release is None:
        release = get_default_release(cfg)
    genes = pd.Index([_strip_symbol(g) for g in gene_list], name="symbol").unique()
    master = pd.DataFrame(index=genes)

    ann = load_gene_annotations(release, cfg)
    master = master.join(ann[["ensembl_gene_id", "is_olfactory", "gene_group", "omim_id"]])
    master["is_olfactory"] = master["is_olfactory"].fillna(False)

    # gnomAD: join by Ensembl first, then recover residual by gene symbol.
    gn = load_gnomad(gnomad, cfg)
    metric_cols = ["pLI", "LOEUF", "LOEUF_bin", "mis_z", "cds_length"]
    by_ens = gn.set_index("ensembl_gene_id")[metric_cols]
    master = master.join(by_ens, on="ensembl_gene_id")
    master["constraint_source"] = np.where(master["LOEUF"].notna(), "ensembl", "none")

    missing = master["LOEUF"].isna()
    if missing.any():
        by_sym = gn.dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")[metric_cols]
        recovered = master.index[missing].intersection(by_sym.index)
        if len(recovered):
            master.loc[recovered, metric_cols] = by_sym.loc[recovered, metric_cols].values
            master.loc[recovered, "constraint_source"] = "symbol"

    # s_het by Ensembl.
    sh = load_shet(cfg).set_index("ensembl_gene_id")["s_het"]
    master = master.join(sh, on="ensembl_gene_id")

    # Categories by symbol.
    master = master.join(load_clingen(cfg)[["HI_score", "TS_score", "HI_class"]])
    master = master.join(load_g2p_allelic_requirement(cfg)[["allelic_class"]])

    return master
