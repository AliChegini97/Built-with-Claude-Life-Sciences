# External CRISPR Screening Datasets — Availability, Redundancy & Integration Feasibility

**Scope.** Project-wide (not limited to the DepMapVariablyEssential app). This catalog surveys publicly available CRISPR-screening datasets — bulk and single-cell — as candidates for expanding the variably-essential-gene analysis beyond the Broad DepMap release the pipeline already loads. Any adapters/loaders it motivates may live in a new module or app, which is why this doc sits at the repository root rather than under `apps/DepMapVariablyEssential/`.

**Dates.** Original inventory compiled 2026-07-01/02. **Revised 2026-07-02** to apply a *redundancy lens* (see below) after establishing that the DepMap `CRISPRGeneEffect.csv` this project loads is **already the integrated Broad+Sanger matrix**. Verify release versions and links before use — DepMap and Sanger re-release on quarterly/semi-annual cadences.

---

## The decisive fact (read this first)

**The `CRISPRGeneEffect.csv` this project already loads is not "Broad only" — it is the integrated Broad + Sanger matrix.** Modern DepMap (≈22Q2 onward) runs **Chronos jointly** over all its libraries — Avana (Broad), Humagne-CD (Broad), and **KY (Sanger Project Score)** — producing one model-level gene-effect value per (cell line, gene) with Chronos's innate batch correction. The 25Q3 release notes list the Chronos batches as `Avana-2D`, `Humagne-CD-2D`, and `KY-2D`, and explicitly added "7 new Sanger KY screens." Sources: [DepMap 25Q3 notes](https://forum.depmap.org/t/announcing-the-25q3-release/4476), [DepMap forum: integrated Broad+Sanger file](https://forum.depmap.org/t/crisprgenedependency-file-integrated-both-broad-and-sanger-datasets/4560).

This is confirmed **in-repo**: the cleaning code already special-cases Sanger lines because they are physically present in the file it loads — `shared_utils/python/depmap_cleaner.py` excludes "Sanger cell lines with >10 NaNs" and drops "the 582 Sanger-specific genes"; `apps/DepMapVariablyEssential/scripts/clean_depmap_data.py` has explicit "exclude Sanger lines" / "drop Sanger-specific genes" options. Those artifacts (Sanger-specific NaN pattern; 582 KY-only genes) only exist because Sanger KY screens sit inside `CRISPRGeneEffect.csv`.

**Consequence for this whole catalog:** the old test — *"is this dataset the same modality and can it be downloaded?"* — is necessary but no longer sufficient. Because Broad **and** Sanger are already integrated, the real question for every external bulk dataset is:

> **How many of its cell lines are NET-NEW — screened by *neither* the Broad *nor* the Sanger CRISPR pipeline — and therefore *not* already present in the integrated `CRISPRGeneEffect` the pipeline loads?**

A dataset that merely re-packages Broad Avana and/or Sanger Project Score screens is **redundant** with data already in memory, however easy it is to download. Current DepMap integrated cohort ≈ **1,150–1,180 cell lines × ~18,000 genes** (26Q1); the local `data/raw/depmap26q1/CRISPRGeneEffect.csv` carries 1,208 screened models.

---

## Redundancy audit — net-new cell lines vs the integrated DepMap cohort

Every bulk dataset in this catalog was re-investigated under the net-new question and adversarially verified (July 2026). Result: **there is essentially no bulk cohort expansion available that is not already inside the DepMap matrix the pipeline loads.**

| Dataset | Published scale | **Net-new lines** vs DepMap integrated | Verdict | Residual value (if any) |
|---|---|---|---|---|
| **Sanger Project Score** (CERES / native) | ~323 lines × 18,009 genes | **~0** (0–10 QC/lag) | Already loaded — it *is* the `KY-2D` Chronos batch | Standalone Sanger-only view for a Broad-vs-Sanger replicate check |
| **Integrated Broad+Sanger — Pacini 2021** | 908 lines × 17,486 genes | **~0** | Already loaded — superseded by native Chronos integration | Its explicit binary Sanger-only / Broad-only matrices (method comparison only) |
| **DepMap `CRISPRGeneDependency.csv`** | same models as GeneEffect | **0** | Already in your download (registered in config) | Dependency probabilities [0,1] of the same integrated cohort |
| **CERES legacy** (pre-21Q1) | 342 lines (2017) | **0** | Historical Broad subset, Chronos-superseded | None |
| **Tzelepis 2016 AML** | 5 AML lines + 2 controls | **0** | All 5 AML lines are already DepMap models | Raw FASTQ = an independent AML replicate (only 5 lines) |
| **GenomeCRISPR** | 48 lines, 553k sgRNAs | **~0 usable** | Re-aggregation of published screens; sgRNA-level | None reconcilable to Chronos gene-effect |
| **PICKLES v3** | 1,162 screens × 18,959 genes | **~5–15** engineered/specialty (RPE1-hTERT p53⁻/⁻, HAP1, HEK293A) — *none myeloid* | Mostly redundant (Avana 957 + Score 306 + Chronos mirror) | Uniform BAGEL2 BF reprocessing across sources |
| **iCSDB** | 1,375 screens, 976 lines | **≤55** (construction ceiling; frozen at 20Q2, fewer now) | Mostly redundant (94% of lines from DepMap 20Q2) | Already batch-corrected; heterogeneous, non-myeloid |
| **BioGRID ORCS** | 2,217 screens, 825 lines, 5 organisms | **~100** (measured vs 2020 cohort; fewer now; many non-human) | Mostly redundant | Only its bespoke non-Broad/non-Sanger screens; heavy per-screen re-curation |
| **Single-cell / scPerturb** (all) | 1 line × many cells each | **n/a (wrong axis)** | Different modality — never a cohort input | Orthogonal validation of hits (see Group 3) |

**Bottom line of the audit:** every "net-new" count that isn't ~0 is (a) small, (b) inferred rather than published, and (c) dominated by non-myeloid, heterogeneous, or engineered lines that are unusable for a cross-cohort *myeloid* variability method. For this project's axis, the **effective additive value of every bulk source is ≈ 0**.

---

## The data contract (unchanged)

Every algorithm in the pipeline (boundary overlap/SD/Wasserstein, PCA/RPCA/PPCA, 1D likelihood entropy, ML classifiers) consumes one shape:

> `effect_df` = a **cell-lines (rows) × genes (columns)** matrix of **continuous Chronos/CERES-style gene-effect scores** (~0 = non-essential, ~−1 = essential), measured across **many samples (>~20)** so a gene's dependency *varies across the cohort*. Companions: `Model.csv` lineage metadata + `OmicsExpression…TPMLogp1.csv`.

This contract still splits the landscape into "bulk cross-cell-line panel" vs "single-cell (wrong axis)". The redundancy lens adds a second cut *within* the bulk panels: same modality is not enough — the lines must not already be in the integrated cohort.

---

## Group 1 — Already inside the data you load (net-new ≈ 0)

These are genuine bulk gene-effect resources, but the Broad and/or Sanger screens they contain are **already** in the integrated `CRISPRGeneEffect`. Downloading them re-acquires data the pipeline already has.

| Dataset | Download | Why it's redundant | Note |
|---|---|---|---|
| **Sanger Project Score — CERES (Broad-hosted)** | DepMap portal file *"Sanger CRISPR (Project Score, CERES) gene_effect.csv"* | These KY-library screens are the `KY-2D` Chronos batch already merged into `CRISPRGeneEffect`. Net-new ≈ 0. | The **one legitimate use**: the *standalone* Sanger file (or DepMap's screen-level files) gives the **separable Sanger-only measurement** for an independent Broad-vs-Sanger replicate comparison — see Group 5. |
| **Sanger Project Score — native** | [score.depmap.sanger.ac.uk](https://score.depmap.sanger.ac.uk/); [Cell Model Passports](https://cellmodelpassports.sanger.ac.uk/downloads) | Same KY screens, on the BAGEL/CRISPRcleanR BF scale (sign-inverted vs Chronos). Would need rescale + re-anchoring only to reproduce something already integrated. | Current Sanger cohort (~930 screens) is a *superset* of the historical 317 that DepMap ingests. |
| **Integrated Broad+Sanger — Pacini 2021** | [figshare 10.6084/m9.figshare.c.5289226](https://doi.org/10.6084/m9.figshare.c.5289226.v1); [depmap.org/broad-sanger](https://depmap.org/broad-sanger/) | 908 lines = Broad 20Q2 (759) + Sanger Score1 (317), 168 screened by both, ComBat+QN+PC1. Its entire contribution (merge Broad+Sanger) is done **natively and better** by DepMap's Chronos joint model, on a newer/larger cohort. Net-new ≈ 0. | Frozen 2020 snapshot. Retains niche value only as explicit **binary Sanger-only / Broad-only matrices** for methods comparisons. Verified: [PMC7955067](https://pmc.ncbi.nlm.nih.gov/articles/PMC7955067/). |
| **DepMap `CRISPRGeneDependency.csv`** | DepMap portal (**already registered** in `config/global_settings.yaml` under both 25Q3 and 26Q1) | Dependency **probabilities [0,1]** derived value-for-value from the same integrated Broad+Sanger gene-effect matrix. Same lines, same genes. Net-new = 0 — you already downloaded it. | Not a silent drop-in for the variability method (inverted, nonlinear) — but it adds no lines. |
| **CERES legacy gene-effect** (pre-21Q1) | [Meyers et al. 2017, Nat Genet](https://doi.org/10.1038/ng.3984) | Historical Broad Achilles (342 lines; the flagship also reanalyzed 33 GeCKOv2 + 14 Wang-2017 AML lines to show CERES generalizes). Superseded by Chronos, which re-models these Broad screens in the current integrated matrix. Net-new = 0. | Same orientation/semantics; of historical interest only. |
| **Tzelepis et al. 2016 — AML CRISPR dropout** ⭐AML | ENA `ERP008475` (raw FASTQ) | All 5 AML lines are already DepMap models: MOLM-13 (`ACH-000362`), MV4-11 (`ACH-000045`), HL-60 (`ACH-000002`), OCI-AML2 (`ACH-000113`), OCI-AML3 (`ACH-000336`); controls HT-1080/HT-29 too. Its KY/Yusa library *is* the Project Score library. Net-new = 0. | Only 5 lines anyway — can't drive cross-cohort variability. The raw data could serve as an independent AML replicate (see Group 5). |
| **GenomeCRISPR** | [genomecrispr.dkfz.de](http://genomecrispr.dkfz.de); [JSON API](http://genomecrispr.dkfz.de/api/documentation/) | "All CRISPR screens published to date" as of 2017 — a re-curation of already-published Broad/GeCKO- and Sanger/KY-lineage screens across 48 lines, sgRNA-level. iCSDB calls its contents "obsolete." Net-new usable ≈ 0. | KBM-7 is a genuine non-DepMap *model*, but its only data are non-Chronos-reconcilable haploid gene-trap screens (wrong axis). |

---

## Group 2 — Marginally-additive bulk aggregators (mostly redundant; tiny, non-myeloid net-new)

Real gene × cell-line aggregators, but once you subtract the Broad Avana + Sanger Project Score screens they re-host (already in your matrix), the genuinely new lines are few, heterogeneous, and not myeloid. Each also needs score harmonization *and* the boundary/control logic (`b0/b1/b2`) re-derived on the new scale.

| Dataset | Published scale | Net-new (verified) | Download | Why it doesn't help this project |
|---|---|---|---|---|
| **PICKLES v3** | 1,162 screens, 18,959 genes (Avana 957 + Score 306 + TKOv3 74; also mirrors DepMap Chronos for 1,086) | **~5–15** distinct engineered/specialty lines (RPE1-hTERT p53⁻/⁻ family, HAP1, HEK293A) — *inferred, not published; none myeloid* | [pickles.hart-lab.org](https://pickles.hart-lab.org); [github hart-lab/PicklesV3](https://github.com/hart-lab/PicklesV3) | ~93% of screens are Broad+Sanger lines already loaded. The TKOv3 extras are mostly many *condition arms* of a few engineered lines (e.g. ~31 Olivieri-2020 screens are all one RPE1 line). |
| **iCSDB** | 1,375 screens, 976 lines, 70 cancer types | **≤55** (exact construction ceiling: 106 BioGRID-ORCS lines − 51 overlapping DepMap; frozen at DepMap **20Q2**, so fewer survive today) | [kobic.re.kr/icsdb](https://www.kobic.re.kr/icsdb/) | 94% of its lines / 82% of its screens are DepMap 20Q2 (Broad Avana + Sanger KY + GeCKO) — a strict subset of your newer matrix. The ≤55 literature-tier lines are heterogeneous (some non-fitness phenotypes), not myeloid, no per-line crosswalk. |
| **BioGRID ORCS** | 2,217 screens, 825 lines, 145 cell types, **5 organisms** | **~100** human net-new measured vs the 2020 cohort (fewer now; many of the 825 are non-human) | [downloads.thebiogrid.org/BioGRID-ORCS](https://downloads.thebiogrid.org/BioGRID-ORCS); [REST](https://orcs.thebiogrid.org/webservice) | Per-screen, author-provided, **heterogeneous** scores with **no Broad/Sanger provenance flag** in the 37-column index — exact net-new counting requires manual re-curation. Includes the Sanger Project Score screens as frozen 2019 snapshots (older than 25Q3/26Q1). |

> *Score formats (not datasets):* **MAGeCK-MLE beta**, **BAGEL2 Bayes Factor** — the score *types* you'd produce if reprocessing raw screens (e.g. Tzelepis FASTQ). [MAGeCK](https://sourceforge.net/p/mageck/wiki/output/); [hart-lab/bagel](https://github.com/hart-lab/bagel). Included so an adapter targets a known scale.

---

## Group 3 — Single-cell CRISPR (orthogonal validation layer, never a cohort input)

Unchanged by the redundancy lens, and for a structural reason: single-cell CRISPR is a **different modality** (per-cell expression, one perturbation per cell in a single cell line), so it can neither be "already in `CRISPRGeneEffect`" nor be a net-new *bulk* cohort input. Even after deriving a per-gene effect proxy you get **one sample per cell line**, not a cohort — the wrong axis for a cross-line variability method. Its role is **orthogonal validation**: does a gene flagged as variably-essential show a strong single-cell knockout phenotype in a myeloid line?

This is the **scPerturb** universe (Peidli et al., *Nat Methods* 2024) — [Zenodo RNA+protein v1.4 (50 h5ad, 43 GB)](https://doi.org/10.5281/zenodo.13350497); portal [projects.sanderlab.org/scperturb](http://projects.sanderlab.org/scperturb/); loaders via `pertpy.data`. 44 harmonized datasets (32 CRISPR). Key members for this project (K562 = CML/myeloid; THP-1 = AML; verified in-repo that K562 `ACH-000551` and THP-1 `ACH-000146` are *already* DepMap bulk-screened models):

| Dataset | Cell line / system | Perturbation | Accession | Relevance |
|---|---|---|---|---|
| **Replogle et al. 2022** genome-scale Perturb-seq | K562 (gwps), RPE1 | CRISPRi | [figshare+ 20029387](https://doi.org/10.25452/figshare.plus.20029387); [gwps.wi.mit.edu](https://gwps.wi.mit.edu/) | Largest single-cell essentiality resource; has a pseudobulk gene × perturbation matrix — best single-cell bridge. |
| **Papalexi et al. 2021** ECCITE-seq ⭐AML | **THP-1** | CRISPR-KO + RNA/protein | GEO `GSE153056` | Bona fide AML line. |
| **Cao et al. 2026** (*Mol Cell*) — Perturb-seq of **primary AML** ⭐AML | 6 primary/PDX AML samples | CRISPR-KO (39-gene library) | GEO `GSE221578` | Most disease-relevant single-cell set; primary material is net-new *for validation*, not for cohort integration (39 genes, single-cell). |
| **Lara-Astiaso / Huntly 2023** ⭐AML | AML/myeloid | Perturb-seq | scPerturb Zenodo (`LaraAstiasoHuntly2023`) | Most on-target single-cell set for this project. |
| Norman 2019 / Dixit 2016 / Adamson 2016 | K562 | CRISPRa / KO / CRISPRi | GEO `GSE133344` / `GSE90063` / `GSE90546` | K562 = myeloid; combinatorial-GI and UPR benchmarks. |

**Beyond scPerturb:** Broad Single Cell Portal ([singlecell.broadinstitute.org](https://singlecell.broadinstitute.org), registration); PERISCOPE/MorphMap optical pooled screens (`s3://cellpainting-gallery/cpg0021-periscope/`, morphology not expression); CRISPRbrain ([crisprbrain.org](https://crisprbrain.org), neurons, non-myeloid).

---

## Group 4 — Not applicable

- **Tools / methods:** Chronos, MAGeCK, BAGEL2, `pertpy`, `scanpy`, AnnData/h5ad — machinery, not datasets. (`pertpy` is what you'd use to derive single-cell effect proxies for Group 3.)
- **Companions (already used):** `Model(s).csv`, `OmicsExpression…TPMLogp1.csv` — metadata/expression, not scoreable dependency matrices.
- **Beat AML** (Tyner 2018 / Bottomly 2022) — dbGaP `phs001657`, GDC `BEATAML1-0-COHORT` (controlled). Primary-AML *drug + omics*, **not a CRISPR screen** — good for annotating/validating hits, not for the dependency pipeline.
- **Base/prime-editing screens** — Sanchez-Rivera sensors; Coelho et al. 2024 (ENA/EGA, controlled). Variant-function, wrong assay.
- **Lin et al. 2022** in-vivo AML screen — only a curated hit list is public (PMC8831447); per-sample scores restricted.
- **Weissman/Horlbeck CRISPRi-a libraries** (Addgene) — reagents, not data.
- **scPerturb ATAC** — epigenomic, not expression/effect.

---

## What actually expands (or strengthens) the analysis

The redundancy audit changes the recommendation completely. The 2026-07-01 version of this doc named **Integrated Broad+Sanger (Pacini 2021) as the #1 expansion target**; that is now **withdrawn** — Pacini's content is already in the matrix the pipeline loads. Ordered by real value:

1. **Independent-replicate reproducibility, using files you already have (no download).** Because the model-level `CRISPRGeneEffect.csv` *pools* co-screened lines into one Chronos value, the Broad-vs-Sanger independent measurements are collapsed in the file you analyze. To recover them, use the **screen-level** files already registered in `config/global_settings.yaml`: `ScreenGeneEffect.csv` (per-screen, pre-pooling) + `CRISPRScreenMap.csv` / `ScreenSequenceMap.csv` (which carry the `Avana` / `KY` / `Humagne` library label). This lets you ask whether a variably-essential call (e.g. **RARS2**) reproduces across the Broad-Avana and Sanger-KY screens of the same line — the strongest reproducibility check available, and it needs **no external dataset**. (See [Dempster et al. 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6925302/) for the canonical Broad↔Sanger concordance: raw Pearson r ≈ 0.78–0.82, driven more by library than by cell line.)

2. **Single-cell (Group 3) as functional validation, not integration.** Take the top variably-essential myeloid hits and check their knockout/knockdown phenotype in **Papalexi 2021 (THP-1)**, **Cao 2026 (primary AML)**, and **Replogle 2022 (K562)** via `pertpy` (E-distance / pseudobulk). This confirms hits without forcing single-cell data into a cohort method it can't support.

3. **Bulk cohort expansion is effectively exhausted.** No public bulk panel adds a meaningful number of net-new *myeloid* lines beyond DepMap's integrated Broad+Sanger cohort. The only genuinely new lines (PICKLES engineered lines ~5–15; iCSDB/BioGRID literature lines, tens, decaying as DepMap grows) are non-myeloid, heterogeneous, and not worth a harmonization adapter for this project. Track them only if a future question needs specific non-Broad/non-Sanger lines.

**Adapter design (only if a future non-DepMap bulk source is ever justified).** Add a per-source loader returning the triple the pipeline expects — `(effect_df: lines×genes continuous, model_df: lineage metadata, expr_df: optional)` — plus a documented score transform to the Chronos 0/−1 scale (or a re-anchored `b0/b1/b2` computed from that source's own essential/non-essential controls). The variability modules need no change since gene sets and boundaries are injected inputs. But note: for anything re-hosting Broad or Sanger screens, this only re-derives data already in `CRISPRGeneEffect`.
