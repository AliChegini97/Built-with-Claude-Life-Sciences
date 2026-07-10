# What is the IMPC? A Complete Review

A reference review of the **International Mouse Phenotyping Consortium (IMPC)**:
what it is, how it makes and phenotypes knockout mice, how it analyses the data,
how the data is released and accessed, and the landmark findings that make it a
gene-essentiality resource. Written for this project's context (human gene
essentiality / the mitochondrial proteome in AML); the *strategic* case for using
IMPC here — which datasets to use and how to integrate them — is kept separate in
[`impc_for_this_project_assessment.md`](impc_for_this_project_assessment.md).
Download/provenance is in [`impc_download.md`](impc_download.md); a file-by-file
tour is [`../notebooks/impc_datasets_overview.ipynb`](../notebooks/impc_datasets_overview.ipynb).

Facts below are drawn from IMPC/EMBL-EBI primary documentation and the
peer-reviewed literature; key claims carry citations collected in
[§10 References](#10-references).

---

## 1. TL;DR

The IMPC is a global consortium building a **functional catalogue of the mammalian
genome** by knocking out **every protein-coding gene in the mouse, one gene at a
time**, and running each knockout line through a **standardized battery of
phenotyping assays** (the IMPReSS pipelines). For each gene it reports whether the
homozygous knockout is **viable, subviable, or lethal**, whether it is
**fertile**, and which of ~28 organ/physiology domains are abnormal — every
significant call annotated to the **Mammalian Phenotype (MP) ontology**. As of
**Data Release 24.0 (March 2026)** it had phenotyped **≈9,600 genes** (~10,300
mutant lines) with **≈111,000 significant phenotype associations** — roughly half
the genome, still growing. The foundational quantitative result is that **about
one-third of mammalian genes are essential** for organismal survival (Dickinson et
al. 2016), and IMPC essentiality has become a standard resource for **human
disease-gene discovery** (Cacheiro et al. 2020).

For this project, IMPC is valuable as an **orthogonal, in-vivo mammalian
essentiality axis** to set against the in-vitro human CRISPR cell-line
essentiality (DepMap) that the rest of the project uses.

---

## 2. What the IMPC is

**Mission.** Generate and characterise a knockout mouse line for **every one of
the ~20,000 protein-coding genes** in the mouse genome, phenotype each line with a
broad, standardized set of assays, and release all data openly — producing an
encyclopaedic, systematic map of mammalian gene function *in vivo*.

**Origins.** IMPC (launched **2011**) is the phenotyping successor to the
**International Knockout Mouse Consortium (IKMC)**, which built the mutant-ES-cell
and allele resources: **KOMP** (Knockout Mouse Project, NIH, USA), **EUCOMM**
(European Conditional Mouse Mutagenesis, EU), **NorCOMM** (Canada), and **TIGM**
(Texas). The NIH Common Fund's **KOMP2** program funds the US phenotyping arm.
IMPC industrialised the downstream step: turning that library of targeted alleles
into live mice and standardized phenotype data.

**Scale & coverage (Data Release 24.0, March 2026).**
- **≈9,605** genes phenotyped; **≈10,341** mutant lines.
- **≈111,664** statistically significant phenotype calls.
- **>90 million** individual data points (categorical, time-series,
  unidimensional, ontological, image, text).
- Coverage is **partial and still growing** — ~half of the ~20,000
  protein-coding genes have IMPC data; mouse-orthologue essentiality data exist
  for only ~2/3 of human protein-coding genes across IMPC + MGI combined.

(For historical context: DR17 in 2022 reported 8,267 genes / 97,294 phenotypes /
1,321 disease associations; DR23 in 2025 reported 9,277 genes.)

---

## 3. Governance & centers

- **Coordination & informatics:** **EMBL-EBI** (Hinxton, UK) hosts the data
  coordination centre, the web portal, the API, and the FTP releases. **MRC
  Harwell** has historically anchored UK coordination.
- **Phenotyping centers (mouse clinics):** roughly **~20 institutes across ~15
  countries**, including the Wellcome Sanger Institute (UK), MRC Harwell (UK), the
  Jackson Laboratory / JAX (USA), Baylor College of Medicine / BCM (USA), UC Davis
  (USA), The Centre for Phenogenomics / TCP (Canada), Helmholtz/German Mouse
  Clinic (Germany), Institut Clinique de la Souris / ICS (France), Monterotondo
  (Italy), RIKEN (Japan), and others.
- **Funding:** a mix of national agencies — NIH Common Fund (KOMP2) in the US, MRC
  and Wellcome in the UK, plus European, Canadian, and Asian national funders.
- **Standardization** across this international network is what distinguishes IMPC
  from the scattered historical knockout literature: every center runs the same
  SOPs (IMPReSS), so data are comparable and poolable.

---

## 4. How the knockout mice are made

Two production routes, both maintained on the **inbred C57BL/6N** background:

1. **Targeted ES cells (IKMC/EUCOMM/KOMP-CSD route).** Knockout alleles are made
   by **homologous recombination in C57BL/6N embryonic stem cells**, which are
   injected into blastocysts to make chimeras. This underlies the versatile
   **"knockout-first" (tm1a)** design.
2. **CRISPR/Cas9 (increasingly the default since ~2016).** Guide RNA(s) + Cas9 are
   delivered into C57BL/6N zygotes; a critical exon (common to all transcripts) is
   deleted to make a frameshift null. Alleles carry the **`em1(IMPC)`** designation
   ("**e**ndonuclease-**m**ediated, allele 1").

**The "knockout-first" allele series** (targeted route) is a widely used feature of
the resource:

| Allele | What it is |
|---|---|
| **tm1a** | Knockout-first, **reporter-tagged**: a *lacZ* trapping cassette + a floxed *neo* selection cassette are inserted in an intron, disrupting a critical exon. The *lacZ* reports the gene's expression. |
| **tm1b** | Post-**Cre**: deletes the *neo* cassette **and** the critical exon → a *lacZ*-tagged null. |
| **tm1c** | Post-**Flp**: removes the cassette, **restoring gene function**, leaving loxP sites around the critical exon → a **conditional-ready** (floxed) allele. |
| **tm1d** | Post-Flp then **Cre**: deletes the critical exon from tm1c → a null **without** the reporter. |

This design gives, from one targeting event, both a **constitutive null** and a
**conditional allele** — the latter is essential for studying genes whose
constitutive knockout is embryonic-lethal (as is true for essentially all
mitochondrial aminoacyl-tRNA synthetases; see §9 and the assessment doc).

---

## 5. IMPReSS — standardized screens

**IMPReSS** (International Mouse Phenotyping Resource of Standardised Screens,
successor to EMPReSS) is the centralized catalogue of IMPC-agreed SOPs. It defines
a strict hierarchy:

> **Pipeline → Procedure → Parameter**

- A **pipeline** is an ordered schedule of procedures (the core **IMPC Early-Adult
  pipeline** is run on all lines; there are also embryonic and late-adult
  pipelines, and center-specific variants).
- A **procedure** is a standardized assay (e.g. `IMPC_VIA` viability,
  `IMPC_FER` fertility, `IMPC_ALZ` adult LacZ, `IMPC_DXA` body composition,
  `IMPC_IPG` glucose tolerance, `IMPC_CAL` indirect calorimetry).
- A **parameter** is a single measured readout within a procedure, each with a
  stable ID (e.g. `IMPC_VIA_001_001`) and a **pre-defined mapping to MP ontology
  terms** for when it comes up significant.

IMPReSS currently spans on the order of **~24 adult SOPs and >1,000 parameters**
(the count grows with each release). Standardization at the parameter level is why
a "hit" means the same thing whether it was measured in Toronto or Munich.

---

## 6. The phenotyping pipelines

### 6.1 Adult pipeline
All lines enter the **Early-Adult pipeline**: homozygotes where viable,
heterozygotes where the line is lethal/subviable. It is a broad, multi-system
battery run mostly at **9–16 weeks** of age, including:

- **Body weight** (time series) and **body composition** (DEXA/DXA: fat/lean mass,
  bone mineral density).
- **Metabolism:** intraperitoneal **glucose tolerance test (IPGTT)**, **indirect
  calorimetry** (O₂ consumption, energy expenditure, RER, activity, food intake).
  *This layer is the closest IMPC readout to OXPHOS/mitochondrial physiology.*
- **Hematology** and **clinical blood chemistry**.
- **Cardiovascular:** echocardiography, ECG.
- **Sensory/neuro:** auditory brainstem response (ABR) hearing, eye morphology,
  grip strength, open-field behaviour.
- **Imaging/pathology:** X-ray, adult **LacZ** expression, terminal pathology.

### 6.2 Viability primary screen — the essentiality readout ⭐
Procedure **`IMPC_VIA_001`** (manual) / **`IMPC_VIA_002`** (computational). A
**heterozygous × heterozygous intercross** is set up and the proportion of
homozygous-null pups is scored at weaning (P1–P28), genotyping **≥28 live pups**:

- **Viable** — homozygous nulls at ~expected Mendelian ratio (25%).
- **Subviable** — **< 12.5%** homozygous nulls (half the expected; binomial
  *P* < 0.05) → *partial preweaning lethality* (**MP:0011110**).
- **Lethal** — **no** homozygous nulls → *complete preweaning lethality*
  (**MP:0011100**).

This binary/ternary organismal-essentiality call is the IMPC analog of DepMap's
"common essential" call — but *in an intact developing mammal*.

### 6.3 Embryonic-lethal follow-up
When a line is called lethal/subviable, it enters the **embryonic pipeline** to
localize the **window of lethality** by scoring live homozygous embryos (heartbeat)
at **E9.5, E12.5, E14.5–E15.5, and E18.5**, with 3D imaging (OPT at E9.5; micro-CT
and HREM at later stages). Dickinson et al. found ~61% of lethal lines die before
E12.5. There is **no standalone `embryo-viability.csv.gz`** in the current
`results/` release — embryo data are inside the standard reports, keyed by a **Life
Stage** column.

### 6.4 Fertility & LacZ expression
- **Fertility** (`IMPC_FER_001`): homozygous × homozygous matings; lines scored
  fertile/infertile, with a secondary screen resolving male- vs female-specific
  sterility. A second essentiality-adjacent phenotype.
- **Adult LacZ** (`IMPC_ALZ_001`): X-gal staining of the *lacZ* reporter reports
  **endogenous gene expression** across ~50 tissues (scored specific / none /
  non-specific / NA).

---

## 7. Statistical analysis & phenotype annotation

**Pipeline software.** The IMPC statistical engine was **PhenStat** (Kurbatova/Karp
et al. 2015) for the first ~11 releases, replaced from **Data Release 12** by
**OpenStats** (Haselimashhadi et al. 2020) — a faster (~13×), reproducible rewrite
validated at ~99% agreement on 2.5M+ datasets.

**Models by data type.**
- **Continuous** → **linear mixed model**, with the starting model
  `Variable = Genotype + Sex + Genotype×Sex + [Weight] + (1|Batch)` — **assay date
  (batch) as a random effect**; OpenStats does AICc-based stepwise model selection.
  The **genotype-effect p-value** comes from a **likelihood-ratio test** of the
  full vs genotype-dropped model.
- **Categorical** → **Fisher's exact test** on mutant-vs-control proportions.
- **Fallback** → **Reference Range Plus (RR+)**: classify Low/Normal/High against
  the wildtype reference distribution (default 95% range), then Fisher's test.

**Controls.** Every mutant is compared to **wildtype controls processed at the same
center** on the same protocols; IMPC pools a line's concurrent controls with a
large continuously-collected wildtype baseline (up to thousands of animals). Since
**DR15.1**, a **soft-windowing** procedure weights controls by temporal proximity
to the mutant cohort, trading local matching against the power of the big pool.

**Significance.** The operative production cutoff for a **phenotype call is
p < 1×10⁻⁴** (much stricter than the package default 0.05), which substitutes for
explicit FDR given the enormous number of tests. Sex-specific effects are detected
via the **sex×genotype interaction** (Karp et al. 2017 found a large fraction of
quantitative traits are sexually dimorphic).

**MP annotation.** A significant parameter is annotated with a **Mammalian
Phenotype (MP) ontology** term via the parameter→MP mapping pre-defined in
IMPReSS, choosing the **direction-appropriate** term (increased / decreased /
abnormal). MP is a structured OBO-Foundry vocabulary (maintained at MGI). This is
what makes IMPC phenotypes machine-comparable and enrichable — analogous to how
this project uses GO / MitoCarta gene sets.

---

## 8. Data releases & access

**Releases.** Labeled **"Data Release X.Y"** (major.minor), ~**2–3 per year**, on
the EBI FTP under `.../impc/all-data-releases/release-XX.Y/`, with a moving
**`latest/`** pointer. Current: **DR24.0 (March 2026)**. License: **CC-BY 4.0**.

**Three access modes:**
1. **Web portal** — [mousephenotype.org](https://www.mousephenotype.org): per-gene
   pages (viability/fertility calls, significant phenotypes, charts, associated
   human diseases via PhenoDigm, images), phenotype pages, embryo portal.
2. **Programmatic API** — the API *is* an **Apache Solr** REST interface
   (`https://www.ebi.ac.uk/mi/impc/solr/<core>/select?...`). Documented cores:
   **experiment** (raw QC-passed data), **statistical-result** (all stats),
   **genotype-phenotype** (significant calls), **phenodigm** (gene→disease),
   **impc_images**. An official Python client, **`impc-api`** (`pip install
   impc_api`), wraps it.
3. **Bulk FTP CSV reports** — the `.../latest/results/` directory this project
   downloads (statistical-results, genotype-phenotype-assertions, viability,
   fertility, etc.; see [`impc_download.md`](impc_download.md)).

**Integrations.** IMPC data feed **MGI** (Mouse Genome Informatics; the
`marker_accession_id` is an MGI ID), **Ensembl** (gene models, human orthologs),
**Open Targets** (target–disease evidence), the **Monarch Initiative** (cross-species
phenotypes), **UniProt**, and the in-development **IMPC Knowledge Graph** (Neo4j).

---

## 9. Landmark scientific findings

- **Dickinson et al. 2016, *Nature*** — "High-throughput discovery of novel
  developmental phenotypes." From the first **1,751** knockouts: **410 lethal**
  genes and the foundational estimate that **~1/3 of mammalian genes are
  essential** (lethal + subviable). Also showed **incomplete penetrance/variable
  expressivity even on an isogenic background**, and that **human disease genes
  are enriched among essential genes**.

- **Cacheiro et al. 2020, *Nature Communications*** — "Human and mouse essentiality
  screens as a resource for disease gene discovery." *The* paper linking IMPC to
  human cell-line essentiality. It integrates IMPC viability with human CRISPR
  essentiality (Project Achilles/DepMap Avana; essential = mean gene-effect ≤
  **−0.45**) into the **FUSIL** framework (Full Spectrum of Intolerance to
  Loss-of-function), binning 4,446 one-to-one orthologs into:
  **Cellular Lethal (CL, ~413)** — mouse-lethal *and* human-cell-essential;
  **Developmental Lethal (DL, ~764)** — mouse-lethal but **cell-non-essential**;
  **Subviable (~421)**; **Viable-with-Phenotype (~1,867)**; **Viable-Normal
  (~318)**. Key result: **only ~35% of mouse-lethal genes are essential in human
  cell lines** — the other **~65% are organism-essential yet cell-dispensable**
  (DL), a fraction cell-line screens *cannot see*. **Mendelian / developmental-
  disorder genes are most enriched in DL**, and FUSIL nominated new disease genes
  in undiagnosed cases.

- **Muñoz-Fuentes et al. 2018, *Conservation Genetics*** — "The IMPC: a functional
  catalogue of the mammalian genome that informs conservation." Consortium
  overview; ~1/3 of lines non-viable; >300 new mouse disease models; shows
  mouse-essentiality can flag deleterious variants in other species.

- **Cacheiro & Smedley 2023, *Mammalian Genome*** (cross-species essentiality
  review) and **Cacheiro et al. 2024, *Genetics in Medicine*** ("Lethal phenotypes
  in Mendelian disorders") extend the essentiality↔disease framework across DepMap,
  IMPC, and **gnomAD constraint (pLI / LOEUF; Karczewski et al. 2020)** — the same
  human-constraint metrics this project's `DepMapVariablyEssential` app already
  uses.

**The load-bearing concept** for this project is the **cellular vs. organismal
essentiality distinction** (CL vs DL): DepMap sees cell-autonomous, proliferation
essentiality; IMPC sees organism-level developmental essentiality; the two only
partially overlap, which is exactly why IMPC is *orthogonal* rather than redundant.

---

## 10. Relevance to this project (brief)

IMPC gives an **independent, in-vivo mammalian essentiality/phenotype axis** to set
against DepMap's in-vitro human CRISPR axis. Its **viability** call is a natural
orthogonal check on whether a DepMap hit is genuinely fitness-relevant *and*
whether it is trivially pan-essential; its **metabolic** assays are the phenotype
layer closest to the mitochondrial/OXPHOS biology; and its data plug into the same
**gnomAD constraint** framework already in the repo.

Two caveats matter up front and are treated in depth in the assessment doc:
1. **Germline KO can't express *selective* essentiality.** IMPC gives a single
   viable/lethal call per gene; it cannot represent "essential in a *subset* of AML
   lines," which is the core of the project's variably-essential thesis. Use IMPC
   as orthogonal in-vivo confirmation + a pan-essential filter, **not** a
   selectivity metric.
2. **The mito panel is largely germline-lethal.** mt-aaRS knockouts (and OXPHOS
   genes generally) tend to be embryonic-lethal in mouse; **no mouse *Rars2*
   knockout exists** in the literature (only zebrafish). So for the flagship gene
   IMPC likely offers, at most, a "lethal" call — informative that the gene is
   essential in a mammal, but not about the selectivity DepMap measures. Conditional
   models (DARS2, FARS2, HARS2) are where the in-vivo mito-disease biology lives.

The full strategic evaluation — which IMPC datasets are most useful, how to
integrate them, and a review of comparable high-impact work — is in
[`impc_for_this_project_assessment.md`](impc_for_this_project_assessment.md).

---

## 11. References

1. **Dickinson ME, et al.** High-throughput discovery of novel developmental
   phenotypes. *Nature* 537:508–514 (2016). PMID 27626380; DOI 10.1038/nature19356.
2. **Cacheiro P, et al.** Human and mouse essentiality screens as a resource for
   disease gene discovery. *Nat Commun* 11:655 (2020). PMID 32005800; DOI
   10.1038/s41467-020-14284-2.
3. **Muñoz-Fuentes V, et al.** The IMPC: a functional catalogue of the mammalian
   genome that informs conservation. *Conserv Genet* 19:995–1005 (2018). PMID
   30100824; DOI 10.1007/s10592-018-1072-9.
4. **Koscielny G, et al.** The IMPC Web Portal… *Nucleic Acids Res* 42:D802–D809
   (2014). PMID 24194600; DOI 10.1093/nar/gkt977.
5. **Groza T, et al.** The IMPC (2023 update). *Nucleic Acids Res* 51:D1038–D1045
   (2023). DOI 10.1093/nar/gkac972.
6. **Kurbatova N, Mason JC, Morgan H, Meehan TF, Karp NA.** PhenStat: a tool kit
   for standardized analysis of high-throughput phenotypic data. *PLoS ONE*
   10(7):e0131274 (2015). PMID 26147094.
7. **Haselimashhadi H, et al.** OpenStats: a robust and scalable software package
   for reproducible analysis of high-throughput phenotypic data. *PLoS ONE*
   15(12):e0242933 (2020). PMID 33378393.
8. **Karp NA, et al.** Prevalence of sexual dimorphism in mammalian phenotypic
   traits. *Nat Commun* 8:15475 (2017). DOI 10.1038/ncomms15475.
9. **Cacheiro P, Smedley D.** Essential genes: a cross-species perspective.
   *Mamm Genome* 34:357–363 (2023). PMID 36897351.
10. **Cacheiro P, et al.** Lethal phenotypes in Mendelian disorders. *Genet Med*
    26:101141 (2024). PMID 38629401.
11. **Karczewski KJ, et al.** The mutational constraint spectrum quantified from
    variation in 141,456 humans. *Nature* 581:434–443 (2020). PMID 32461654.
12. IMPC portal, API, and bulk data: <https://www.mousephenotype.org> ·
    <https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/> ·
    OpenStats (Bioconductor); `impc-api` (<https://github.com/mpi2/impc-api>).

*Data snapshot: IMPC Data Release 24.0 (March 2026). Compiled 2026-07-09.*
