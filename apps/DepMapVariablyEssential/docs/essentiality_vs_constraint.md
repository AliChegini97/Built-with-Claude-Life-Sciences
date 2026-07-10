# Essentiality × population constraint — assessment, design, and references

**Question posed:** does human population mutation intolerance (gnomAD constraint, s_het) track
DepMap essentiality tiers (common-essential / NormLRT variably-essential / non-essential), and do
gene categories (haploinsufficient, autosomal-recessive, olfactory) map onto those tiers?

**Reviewer stance:** adversarial. This note records what the literature already settles (so we do
not re-derive it), the one conceptual error in the original framing, and the redesign that turns
the idea into something publishable. Citations below carry a **[verified]** tag when the specific
quantitative claim was vote-confirmed by the research harness, **[sourced]** when extracted from the
primary source but not independently re-verified (the verification pass was cut off by a session
limit; treat magnitudes as provisional until spot-checked against the paper).

---

## 1. Verdict

The instinct is correct but, **as originally stated, ~70% of it is a positive control for a metric
that was trained to reproduce that very result, and one of its central predictions is false.**

- "Common-essential ⇒ depleted for population LoF" is one of the most replicated facts in human
  genetics and is *built into* the metrics you proposed to use. Re-finding it is a pipeline sanity
  check, not a discovery.
- "Common-essential ⇒ no/low mutation" is **wrong for a large, well-defined subclass** — recessive
  cell-essential genes — because CRISPR measures **biallelic** loss while gnomAD pLI/LOEUF measure
  **heterozygous** selection. These are different notions of essentiality at different zygosities.
- "Variably-essential ⇒ observed germline mutations" is mechanistically unjustified: cross-cell-line
  essentiality variance is driven by **somatic** context (chiefly paralog buffering), which does not
  predict germline tolerance.
- Olfactory receptors are a fine negative control, but a trivial one (gnomAD already uses ORs as its
  unconstrained reference).

**The salvage:** stop measuring the concordance and start measuring the **discordance**. The
off-diagonal of {biallelic cell-essential} × {heterozygous population-constrained}, localized on the
**dominance axis** (AD vs AR / haploinsufficiency), is the real, under-explored biology — and it is
exactly where your NormLRT "variably-essential" set lives.

---

## 2. What is already SETTLED (do not re-derive)

**S1. Cell-essential genes are strongly LoF-depleted; the relationship holds at both tails.**
Karczewski et al. 2020 (gnomAD flagship): 678 CRISPR-essential genes have mean LOEUF 0.63 vs 0.964
background (t-test P = 9×10⁻⁷¹); 777 non-essential genes mean LOEUF 1.34 vs 0.936 (P = 3×10⁻⁹²).
The essential-gene sets (Hart, Blomen, Wang) and mouse-lethal genes are the **benchmark** used to
validate LOEUF/pLI in the first place. **[verified]** *Implication: a "common-essential are
constrained" result reproduces Fig. 3 of the metric's own paper. Use it only as a positive control.*

**S2. LOEUF is the continuous successor to pLI and is the right default for ranking**, but it is
noisy for short genes. LOEUF = 90% upper bound of the observed/expected pLoF ratio; deciles over
~19,197 genes, versus pLI's binary ~3,230 genes at pLI>0.9. **[verified]**

**S3. The population-constraint spectrum already separates dominant from recessive genes.**
Known haploinsufficient genes sit at the most-constrained extreme; autosomal-recessive genes fall
in the **middle** of the LOEUF distribution because selection against heterozygous disruption is
weak. **[verified]** *This is the zygosity confound, already visible inside gnomAD.*

## 3. The conceptual error, made precise (the confound to design around)

CRISPR/DepMap essentiality = **biallelic** loss, cell-autonomous fitness in a proliferating cancer
cell *in vitro*. gnomAD pLI/LOEUF/s_het = depletion of **heterozygous** LoF in the living
population = a measure of **dominant / haploinsufficient** organismal selection integrated over
development and reproduction. They diverge systematically:

**C1. Population metrics are structurally blind to recessive selection.** Balick, Jordan, Sunyaev &
Do 2022 (AJHG): pLI and related metrics are sensitive to heterozygous/additive selection but
**systematically insensitive to recessively-selected genes**; recessive purifying selection is
nearly undetectable from allele-frequency data because deleterious recessive alleles are held at low
frequency where homozygotes almost never form. **[sourced]** *So a recessive cell-essential gene can
be genuinely essential yet look LoF-tolerant in gnomAD — your predicted "no mutation" fails here.*

**C2. The discordance is real, sizeable, and functionally structured.** Caldú-Primo et al. 2021 (NAR
Genomics & Bioinformatics, lqab063) contrast "cellular viability" (CV, CRISPR) vs "organismal
fitness" (OF, constraint incl. pLI, missense-z, RVIS, s_het) and conclude they capture **functionally
contrasting** constraints. 567 genes are LoF-intolerant in the population but dispensable in cells,
preferentially CNS-expressed. OF-intolerant genes enrich for development/transcriptional
regulation/kinases/synapse (dominant/developmental); CV-intolerant genes enrich for housekeeping
(energetics, replication, transcription, translation). **[verified]** A companion partition:
714 intolerant in both, 771 tolerant in both, 918 context-dependent. **[sourced]**

**C3. The cross-species view says the same thing.** Cacheiro et al. 2020 (Nat Commun) FUSIL bins
integrate human cell essentiality with IMPC mouse viability: **Cellular-Lethal** (CL, essential in
cells *and* organism) vs **Developmental-Lethal** (DL, organism-essential but **not** cell-essential).
Only ~35% of mouse-lethal genes are cell-essential (CL); the DL bin is **more haploinsufficient /
more constrained** than CL. CL≈413, DL≈764 genes. **[sourced]** *The strongest population constraint
sits in the heterozygous-lethal DL tier, not the biallelic CL tier — the confound, quantified.*

**Design handle:** the **G2P allelic-requirement** field (monoallelic vs biallelic) and **ClinGen HI
score** let you split every analysis by dominance. Any essentiality↔constraint claim must be made
*within* AD and *within* AR strata, never pooled.

## 4. Confounders that drive BOTH axes (must be conditioned on)

**F1. Paralogs / gene duplication — the dominant confounder.** De Kegel & Ryan 2019 (PLOS Genetics):
genes with ≥1 paralog are enriched among **never-essential** genes (OR≈1.7, P<2×10⁻¹⁶); broadly-
essential genes are enriched for **singletons** (OR≈6.1, P<2×10⁻¹⁶). ~13% of variably-essential
paralogs show synthetic-lethal buffering by their closest paralog (238/1,819 pairs). **[sourced]**
Duplication lowers *both* cell-essentiality *and* population constraint simultaneously, so an
unconditioned correlation is partly just gene-family redundancy. **Condition on paralog status.**

**F2. Gene/CDS length.** Never use raw variant counts — they are length-dominated. Use
observed/expected (LOEUF) or model-based s_het. gnomAD v4.1 ships `cds_length` / `num_coding_exons`;
regress/stratify on it.

**F3. Expression level & mutation-rate heterogeneity.** Expressed genes are more constrained; the
constraint model already accounts for local mutation rate, but stratify checks by expression decile.

**F4. Benchmark leakage.** DepMap common-essentials overlap the gene sets used to tune constraint
metrics. Keep the "concordance" result labelled as a positive control; make novel claims only on the
**discordant** and **variably-essential** cells.

## 5. Selective dependencies — the genuinely open cell

Your NormLRT set implements McDonald et al. 2017 (Cell, Project DRIVE): NormLRT = likelihood-ratio of
a skew-t vs normal fit to a gene's dependency profile; high = strongly-selective. **[sourced]**
Whether these selective dependencies occupy a **distinct germline-constraint regime** is **OPEN** —
the literature relates common-essential and non-essential to constraint, and relates *variable*
essentiality to **paralogs** (De Kegel), but a systematic germline-constraint characterization of
NormLRT-selective dependencies is not established. **This is the paper.** Concretely testable
sub-questions:
1. Do NormLRT-selective genes have **intermediate** s_het between common-essential and non-essential,
   or are they bimodal (a dominant-TF mode vs a paralog-buffered mode)?
2. Within selective genes, does **AD vs AR** (G2P) or **paralog status** (F1) split the constraint
   distribution? Prediction: paralog-buffered selective genes → low constraint; lineage-TF selective
   dependencies → high constraint.
3. Are lineage-selective dependencies (e.g., your AML/myeloid set) enriched for haploinsufficient TFs
   relative to pan-cancer selective dependencies?

## 6. Recommended design (what the pipeline actually computes)

- **Tiers (rows):** common-essential, NormLRT variably-essential, non-essential — from `ground_truth.py`.
- **Constraint axis (continuous):** LOEUF (gnomAD) **and** posterior **s_het** (GeneBayes, Zeng 2024).
  Prefer **s_het for the middle/variably-essential tier and for short genes**, where LOEUF is
  underpowered (Zeng 2024: GeneBayes beats LOEUF at classifying essential genes, largest gain for the
  shortest ~25% of genes). **[sourced]** Report both; they should agree at the tails and can diverge
  in the middle — which is the point.
- **Category axis (discrete):** ClinGen haploinsufficiency (HI=3 dominant/dosage-sensitive; HI=30
  recessive-associated; HI=40 dosage-insensitive), G2P allelic requirement (mono- vs bi-allelic),
  olfactory receptors (negative control), optional IMPC/FUSIL bins.
- **Core analyses:**
  1. Constraint distribution per tier (Mann–Whitney / Kruskal–Wallis; report effect sizes, not just P
     — everything is significant at n≈18k).
  2. **2×2 / 3×2 discordance table** {essential-tier} × {constrained vs not}, and characterize the
     off-diagonal quadrants by dominance and paralog status.
  3. **Stratified** repeats **within AD** and **within AR** (the confound control), and **within
     singletons vs paralogs** (F1).
  4. NormLRT-selective deep-dive (§5).
  5. Positive/negative controls: common-essential should be constrained (expected); ORs should be
     unconstrained (expected). If these fail, the join is broken.

---

## 7. Reference summary

| # | Citation | What it establishes | Status |
|---|---|---|---|
| R1 | **Karczewski et al. 2020**, *Nature* 581:434 — gnomAD flagship (LOEUF) | Cell-essential↔LoF-depletion (0.63 vs 0.964); non-essential unconstrained (1.34); LOEUF definition; AR genes mid-distribution. Essential sets benchmark the metric. | SETTLED **[verified]** |
| R2 | **Lek et al. 2016**, *Nature* 536:285 — ExAC (pLI) | Introduced pLI; essential/mouse-lethal genes used to validate constraint. | SETTLED |
| R3 | **Caldú-Primo, Verduzco-Martínez, Álvarez-Buylla & Dávila-Velderrain 2021**, *NAR Genom. Bioinform.* 3(3):lqab063 | CV (CRISPR) vs OF (constraint) are **functionally contrasting**; 567 OF-intolerant/CV-tolerant (CNS); distinct GO enrichments. | SETTLED **[verified]** |
| R4 | **Balick, Jordan, Sunyaev & Do 2022**, *Am. J. Hum. Genet.* 109(1):33 | pLI/LOEUF **insensitive to recessive selection**; recessive selection near-undetectable from AF data. **The confound anchor.** | SETTLED **[sourced]** |
| R5 | **De Kegel & Ryan 2019**, *PLOS Genet.* 15(10):e1008466 | Paralogs enriched among never-essential (OR≈1.7); singletons among broadly-essential (OR≈6.1); paralog buffering drives ~13% of variable essentiality. **Paralog confounder + variable-essentiality mechanism.** | SETTLED **[sourced]** |
| R6 | **McDonald et al. 2017**, *Cell* 170(3):577 — Project DRIVE | NormLRT (skew-t vs normal) defines strongly-selective dependencies. | SETTLED **[sourced]** |
| R7 | **Cacheiro et al. 2020**, *Nat. Commun.* 11:655 — FUSIL | CL vs DL bins; DL (organism- not cell-essential) is more haploinsufficient; ~35% mouse-lethal are cell-essential. **Cross-species confound evidence.** | SETTLED **[sourced]** |
| R8 | **Zeng, Agarwal et al. 2024**, *Nat. Genet.* (GeneBayes s_het) | Posterior s_het beats LOEUF at classifying essential genes, esp. short genes; s_het is a **heterozygous per-copy** coefficient (recessive genes still show weak–strong s_het). **Best metric for the middle tier.** | SETTLED **[sourced]** |
| R9 | **Cassa et al. 2017**, *Nat. Genet.* 49:806; **Weghorn et al. 2019**, *MBE* 36:1701 | Earlier s_het estimators (drift-aware). Superseded by R8 for coverage/power but standard references. | SETTLED |
| R10 | **Bartha, di Iulio, Venter & Telenti 2018**, *Nat. Rev. Genet.* 19:51 — "Human gene essentiality" | Canonical synthesis across cell/mouse/population levels. **Frame the paper against this.** | Review |
| R11 | **Gong et al. 2021**, *Nucleic Acids Res.* 49:D998 — OGEE v3 | 581 human lines, essential/non-essential + gene properties; independent cross-check. | Resource |
| R12 | **Hart et al. 2015** *Cell* 163:1515 / **2017** *G3* 7:2719 (CEGv2); **Blomen 2015**, **Wang 2015** *Science* | Foundational human cell-essential gene sets. | SETTLED |

**Note on attribution:** the original idea cited "Cacheiro et al." for the CV/OF discordance — the
research flagged that the primary CV-vs-OF comparison is **Caldú-Primo et al. 2021** (R3); Cacheiro
(R7) is the mouse/FUSIL cross-species work. Both matter, for different reasons.

---

## 8. Data resources (as staged in this repo)

All under `data/raw/gene_constraint/`, registered as `DATASETS.GENE_CONSTRAINT` in
`config/global_settings.yaml`. Downloaded 2026-07-02.

| File | Source | Key columns | Join key |
|---|---|---|---|
| `gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz` | gnomAD GCS bucket | `pLI, oe_lof, oe_lof_upper` (LOEUF), `oe_lof_upper_bin`, `mis_z` | `gene_id` (Ensembl) → symbol fallback |
| `gnomad.v4.1.constraint_metrics.tsv` | gnomAD GCS bucket | `lof.pLI, lof.oe_ci.upper` (LOEUF), `mis.z_score`, `cds_length` | `gene_id`; filter `mane_select`/`canonical` |
| `s_het_estimates.genebayes.tsv` | Zenodo 7939768 (Zeng 2024) | `post_mean` (s_het), `post_lower/upper_95` | `ensg` |
| `ClinGen_gene_curation_list_GRCh38.tsv` | ClinGen FTP (`skiprows=5`) | `Haploinsufficiency Score` (3/30/40), `Triplosensitivity Score` | `Gene Symbol` |
| `G2P_all.csv` | EBI Gene2Phenotype API | `allelic requirement` (mono-/bi-allelic) | `gene symbol` / `hgnc id` |
| *(in-repo)* `Gene.csv` | HGNC (DepMap 25Q3) | `ensembl_gene_id`, `horde_id`, `gene_group`, `omim_id` | symbol → Ensembl; OR set |

**Coverage measured on 18,435 DepMap genes:** 100% → Ensembl (Gene.csv); 98.6% join gnomAD v2;
95.9% join s_het; 329 olfactory receptors; 3,122 with a G2P record.

---

## 9. Next moves (prioritized plan)

Three moves take this from a working analysis to a defensible, thesis-ready result. **Move 1** is the
scientific priority (it converts "confound noted" into "confound controlled"); **Move 2** is the AML
payload; **Move 3** is presentation. Moves 1 and 2 are independent and can proceed in parallel; the
full figure set (Move 3) depends on both, though the tier / discordance / AD–AR panels can be drawn
from the current outputs immediately.

### Move 1 — Paralog conditioning (the load-bearing confounder control)

**Why.** Paralogy drives *both* axes (De Kegel & Ryan 2019, §F1): a gene with a redundant paralog is
less cell-essential (the paralog buffers the knockout) *and* less population-constrained (the paralog
buffers germline LoF). Until we condition on it, part of the tier↔constraint signal — and most of the
1,067-gene "common-essential-but-unconstrained" quadrant — may be duplication, not biology. This is the
single change that makes the discordance claim survive review.

**Data.** Ensembl paralogs via BioMart (`hsapiens_gene_ensembl`): fields `ensembl_gene_id`,
`hsapiens_paralog_associated_gene_name`, `hsapiens_paralog_perc_id` (sequence identity),
`hsapiens_paralog_subtype` (duplication node → WGD vs SSD proxy). Pull once to
`data/raw/gene_constraint/ensembl_paralogs.tsv` and register alongside `GENE_CONSTRAINT`. For exact
reproducibility of the De Kegel numbers, their supplementary paralog table (curated pairs +
sequence-identity + WGD/SSD labels) is the alternative source.

**Derive per gene:** `has_paralog`, `n_paralogs`, `max_paralog_identity`, `closest_paralog`,
`duplication_type` (WGD/SSD). Operationalize "has a paralog" at a sequence-identity threshold and
**report sensitivity to that cutoff** (De Kegel used family/identity thresholds).

**Integrate.** Add `load_paralogs()` to `modules/constraint_integration.py`; join by Ensembl into the
master table (one more annotation column block, same pattern as the existing loaders).

**Analyse.**
1. Re-run every tier contrast and the 3×2 discordance **stratified by singleton vs paralog**.
2. Fisher's exact on the key prediction: is the *common-essential-but-unconstrained* quadrant
   **paralog-enriched** relative to common-essential-but-constrained? (Expected OR > 1.)
3. One multivariable model partials out F1–F3 together —
   `constrained ~ tier + has_paralog + log(cds_length) + expression_decile` (logistic), plus the
   continuous analogue `s_het ~ tier + paralog + length + expression` — and reports the **tier effect
   after adjustment**. The defensible statement is expected to be: the tier effect largely survives in
   the *dominant* stratum but collapses in the paralog stratum.

**Expected outcome.** Paralog-buffered common-essentials populate the unconstrained quadrant; the raw
tier↔constraint effect shrinks after adjustment, but the **AD-vs-AR confound (the headline) is
independent of paralogy and should persist** — which is exactly why it is the robust result.

### Move 2 — Myeloid / lineage-specific run (the AML payload)

**Why.** The pan-cancer run answers the general question; the thesis question is AML-specific. AML
master transcription factors are textbook dosage-sensitive haploinsufficient genes (RUNX1, GATA2,
CEBPA), so the prediction is sharp: **myeloid-selective dependencies are enriched for
haploinsufficient / dominant TFs relative to pan-cancer selective dependencies** (§5.3).

**Change.** Parameterize the script with a cohort switch (`COHORT ∈ {pancancer, myeloid}`) selecting
(a) the cohort for `infer_common_essentials` / `identify_common_non_essentials` (myeloid = `Model.csv`
`OncotreeLineage == "Myeloid"`, or the AML subset), and (b) the NormLRT cache for the variably-essential
tier (`NormLRT_scores_myeloid.tsv`, already on disk). Everything downstream (join, contrasts,
discordance, AD/AR strata) is cohort-agnostic and reused unchanged.

**Analyse.**
1. Compare the constraint / HI / s_het distribution of **myeloid SSDs vs pan-cancer SSDs**
   (Mann–Whitney + effect size). Prediction: myeloid SSDs shifted toward higher constraint / more HI-3.
2. Label the known AML dependencies (SPI1/PU.1, GATA2, RUNX1, CEBPA, MYB, IRF8, …) on the s_het axis;
   confirm they sit in the constrained-dominant quadrant, and surface any *unconstrained/paralogous*
   myeloid SSDs as the paralog-buffered class.
3. Cross-tabulate myeloid SSDs against the mito-tRNA-synthetase set (`MT_AARS_GENES` in the global
   config — the project's mechanistic interest) by constraint and dominance.

**Expected outcome.** A two-mode picture of AML selective dependencies — constrained haploinsufficient
lineage TFs vs unconstrained paralog-buffered dependencies — directly usable as a thesis figure and
narrative.

### Move 3 — Figures (thesis-ready, R / ggplot2 per repo convention)

**Why & how.** Per `GEMINI.md`, Python writes plot-ready tables (done — the `EssentialityConstraint_*.tsv`)
and R reads them to render final figures into `outputs/figures/DepMapVariablyEssential/` with `ggplot2`
(and `ComplexHeatmap` for the mosaic). Register each figure in `outputs/figure_manifest.yaml`
(figure ID, owning app, generating script, input files, output files, caption).

**Figure set.**
- **F1 — Tier × constraint:** violins for LOEUF and s_het (tiers on x, monotone trend, n + median
  annotations). The positive-control panel.
- **F2 — Discordance mosaic:** 3×2 tier × constrained(LOEUF<0.35) with cell counts; off-diagonal
  quadrants highlighted.
- **F3 — AD/AR-stratified (the money plot):** within each tier, AD vs AR LOEUF/s_het (grouped violins
  or a dumbbell of medians), annotating the common-essential AR-vs-AD δ ≈ 0.75.
- **F4 — Paralog split** (after Move 1): the discordance re-drawn for singletons vs paralogs.
- **F5 — Myeloid SSDs** (after Move 2): myeloid vs pan-cancer SSD constraint, with AML TFs labelled.

Panels **F1–F3 can be produced from the current outputs now**; F4/F5 follow Moves 1–2.
