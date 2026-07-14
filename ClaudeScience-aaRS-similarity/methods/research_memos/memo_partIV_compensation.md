# Part IV — Compensation-relevant tests: mito-import prediction + DepMap buffering

**Method memo (implementable as-is).** Scope: dry-lab/computational only. Two components:
- **(A)** Mitochondrial-import / localization prediction on the **cytosolic** enzymes — does any cytosolic aaRS (esp. RARS1) carry a latent mitochondrial-targeting signal or a dual-localization isoform that could physically deliver it to the matrix?
- **(B)** DepMap **buffering test** — the more direct compensation test: does the dependency on a mitochondrial aaRS anticorrelate with its cytosolic partner's expression across cell lines?

---

## Framing and interpretive guardrails (read first)

This Part is where compensation *evidence* can actually live — as opposed to the sequence/structure Parts, which establish only that the pairs are homologs. Two constraints govern every recommendation below:

1. **Similarity is scaffolding, not support.** Same-specificity cyto/mito pairs (RARS1/RARS2, etc.) share a conserved catalytic core *by descent*. High catalytic similarity is expected and is **not** evidence of compensation. Nothing in Part IV should test "is the pair more similar than proteome-random" — homologs are trivially detectable and the E-value is not the scientific quantity.
2. **Two independent physical prerequisites for compensation, tested separately here.**
   - **(A) Localization** answers *can the cytosolic enzyme even be present in the matrix?* If RARS1 has no mitochondrial-targeting capacity and no dual-localization isoform, then direct compensation-by-relocalization is physically implausible, and any buffering seen in (B) must operate by a *different* mechanism (reduced mito-translation demand, metabolic rewiring, mt-tRNA import changes) rather than RARS1 substituting for RARS2 in the matrix.
   - **(B) Buffering genetics** answers *is loss of the mito gene actually tolerated where the cyto partner is abundant?* This is a necessary-not-sufficient population-genetic signal; even a clean positive does not by itself prove matrix substitution.

The actual barrier to compensation is **cross-recognition of the substrate tRNA**: mt-tRNAs are structurally non-canonical (truncated/absent arms, non-Watson–Crick pairs), so the tRNA-binding/anticodon-recognition interface is where divergence matters. (A) and (B) are the two orthogonal, non-similarity tests that bear on whether compensation is real.

---

## Component (A): mitochondrial-import / localization prediction on cytosolic enzymes

### What we already know from annotation (tailors the recommendation; not a substitute for prediction)

Pulled from UniProt/GO for the primary pair and two in-family dual-localization positive controls:

| Gene | UniProt | Subcellular (UniProt) | Transit peptide | Alternative products | GO cellular_component (mito?) |
|---|---|---|---|---|---|
| **RARS1** (cyto) | P54136 | Cytoplasm; cytosol | **none** | Alt. **initiation**, 2 isoforms = *"Complexed"* / *"Monomeric"* (**both cytosolic**: MSC-bound vs free) | nucleus, cytoplasm, cytosol, membrane, aaRS-MSC, exosome — **no GO:0005739** |
| **RARS2** (mito) | Q5T160 | Mitochondrion membrane | **TRANSIT 1–16 "Mitochondrion"** | — | (mitochondrial) |
| **GARS1** (dual, +ctrl) | P41250 | Cytoplasm; axon; secreted | **TRANSIT 1–36 "Mitochondrion"** | Alt. **initiation**, 2 isoforms (long form carries the MTS) | — |
| **KARS1** (dual, +ctrl) | Q15046 | Cyto isoform: cytosol/nucleus; Mito isoform | — (splice-defined) | Alt. **splicing**, isoforms named *Cytoplasmic* / *Mitochondrial* | — |

**Key reads:**
- **RARS1 is a negative for mito-targeting by every annotation axis**: cytosol-only localization, **no transit peptide**, and its alternative-initiation isoforms are *Complexed* vs *Monomeric* (both cytosolic; this is the MSC-association switch, **not** a mitochondrial form). This is the single most important prior for the whole hypothesis and must be stated explicitly.
- The two genuine human dual-localized aaRS show the **two mechanisms** to look for: **alternative translation initiation** (GARS1 — a longer N-terminal form carries the MTS) and **alternative splicing** (KARS1 — a distinct Mitochondrial isoform). These are the validated true-positive templates against which any RARS1 "escape hatch" must be judged.

### Recommended tools (primary + fallback, with obtain/licensing)

| Tool | Role | What it predicts | Obtain / license | Runnable? |
|---|---|---|---|---|
| **DeepLoc-2.0** (Thumuluri et al. 2022, *NAR*, doi:10.1093/nar/gkac278) | **PRIMARY** — whole-protein localization | Multi-label subcellular localization incl. **Mitochondrion** & **Cytoplasm** (per-compartment probabilities) + **sorting-signal attention** (which residues drive a mito call). Backbones: **Fast=ESM1b**, **Accurate=ProtT5-XL-U50**. | GitHub (`services.healthtech.dtu.dk/services/DeepLoc-2.0/` links a downloadable standalone; mirrored on GitHub, `pip install` from the repo tarball). CPU-runnable; GPU optional. **No per-user license form** for the standalone. | **Yes — pip/conda, no gate** |
| **MitoFates** (Fukasawa et al. 2015, *MCP*, PMID 25670805, doi:10.1074/mcp.M114.043083) | **PRIMARY N-terminal MTS scan** | Cleavable **presequence (mTP) probability**, **cleavage site**, TOM20-recognition motif, presequence amphiphilicity. Default positive cutoff **0.385**. | GitHub `ken1roimai/MitoFates` (**Perl + LIBSVM**, standalone; also a web server). No license form. | **Yes — GitHub, no gate** |
| **TargetP-2.0** (Almagro Armenteros et al. 2019, *Life Sci Alliance*, doi:10.26508/lsa.201900429) | **CONFIRMATORY** N-terminal classifier | N-terminus → {SP, **mTP**, cTP, noTP} + cleavage site (bLSTM + attention). | **DTU Health Tech academic download form** (`services.healthtech.dtu.dk/cgi-bin/sw_request?software=targetp&version=2.0`). **Academic-only, non-redistributable** (email/institution required). | Partly — license-gated download, then standalone |
| **DeepLoc-2.1** (Ødum et al. 2024, *NAR*, PMC11223819) | Optional | Adds membrane-type labels; same install path as 2.0 | Same as DeepLoc-2.0 | Yes |

### Runnable primary + fallback stack (decisive recommendation)

1. **PRIMARY — DeepLoc-2.0 (Accurate/ProtT5)** on the **full-length mature cytosolic sequences** of all cytosolic aaRS (17 partners + exceptions QARS1, FARSB, GARS1, KARS1). Report per-protein P(Mitochondrion), P(Cytoplasm), the top label, and the sorting-signal attention profile. Expectation set by annotation: RARS1 → Cytoplasm, low P(Mito).
2. **PRIMARY N-terminal scan — MitoFates** on:
   - the canonical cytosolic sequence, **and**
   - **every N-terminal variant that alternative initiation / alternative transcription could produce** (this is the mechanistic escape hatch and the reason MitoFates is preferred here — the tool was explicitly validated across alternative translation-initiation isoforms). For RARS1: enumerate in-frame **upstream start codons** (AUG and near-cognate **CUG**) and 5′-extended Ensembl transcript models, translate each 5′ extension, and score its N-terminus. A mito presequence, if it exists at all, would appear only on an N-terminally extended proteoform.
3. **CONFIRMATORY — TargetP-2.0** (once the academic download is obtained) on the same N-terminal set; agreement with MitoFates hardens any mTP call.
4. **FALLBACK (no installs / license unavailable) — evidence + heuristics:**
   - **Annotation evidence integration** (already runnable via UniProt/GO connectors): UniProt `cc_subcellular_location`, `ft_transit`, `cc_alternative_products`; GO cellular_component (presence/absence of **GO:0005739 mitochondrion**); MitoCarta3.0 membership; and a targeted literature check for experimentally reported dual localization. Positive controls **GARS1/KARS1** must score positive; **RARS1** currently scores negative on all axes.
   - **N-terminal MTS heuristic** (compute directly from sequence): mTPs are the first ~15–50 residues, **Arg-enriched** (esp. R at −2/−3 relative to the cleavage site), Ala/Ser-rich, **depleted in acidic residues (Asp/Glu)**, and form an **amphipathic α-helix**. Score with a sliding-window **hydrophobic moment** (Eisenberg µH) + net-charge + Arg-position rule over the first 50 aa; calibrate the threshold on the mito aaRS presequences (RARS2 1–16, etc.) as positives and mature cytosolic N-termini as negatives.
   - **Alternative-transcript / alt-initiation enumeration for RARS1** specifically: Ensembl transcript models (5′-UTR-extended transcripts), TIS/ribosome-profiling databases (e.g., TISdb) for non-AUG initiation, and literature — to establish whether any RARS1 proteoform *could* carry an N-terminal extension at all.

**Controls (A):** GARS1 and KARS1 as **positive controls** (must be predicted mito-capable / dual); a panel of unambiguously cytosolic, single-localized proteins as **negative controls**; the mito aaRS presequences (RARS2, etc.) as **MTS-positive calibrators** for the heuristic.

**Metrics (A):** per cytosolic enzyme — DeepLoc P(Mitochondrion) & P(Cytoplasm) + top label; MitoFates mTP probability (vs 0.385 cutoff) + predicted cleavage site for canonical **and** each alt-N-terminal variant; TargetP class + likelihood; heuristic µH / net-charge / Arg-motif flags; and a **binary "mito-targeting-capable? yes/no"** call per enzyme with the supporting evidence line. Explicitly report RARS1's call and the fact that its alt-initiation isoforms are both cytosolic.

**Caveats (A):** AlphaFold models in the roster are **apo monomers with no bound tRNA** — localization prediction is sequence-based and does not use them, so this is not a limitation here, but do not conflate structural similarity with targeting. Predictors are trained largely on N-terminal cleavable presequences and under-detect **internal/non-cleavable** targeting signals and piggy-back/co-import — a negative MTS call reduces but does not eliminate the possibility of matrix presence. Bulk mRNA/annotation cannot exclude a rare mislocalized proteoform.

---

## Component (B): DepMap buffering test (the direct compensation test)

### Hypothesis and explicit sign convention (stated, not defaulted)

Buffering hypothesis: cell lines that **tolerate loss of the mitochondrial aaRS** carry **high expression of the cytosolic partner**.

DepMap **Chronos gene effect** is **negative when a gene is essential** (≈ −1 at pan-essential median; ≈ 0 = no fitness effect). Therefore:
- "Tolerant to RARS2 loss" = RARS2 gene effect **near 0** (high/less-negative).
- Buffering ⇒ across lines, **raw RARS2 Chronos gene effect is POSITIVELY correlated with RARS1 log2(TPM+1) expression** (tolerant lines: gene effect ≈ 0 *and* high RARS1; sensitive lines: gene effect ≪ 0 *and* low RARS1).
- **Equivalently**, defining a dependency score **D = −(Chronos gene effect)** (higher D = more dependent), **D anticorrelates with partner expression** — this is the "anticorrelation" framing in the brief. We will report the **raw-Chronos positive-correlation** convention as primary and state the transform explicitly on every figure/table to remove sign ambiguity.

Directional (one-sided) hypothesis, but we report the two-sided permutation p as primary and note the one-sided p.

### Datasets, release, and how to obtain

**Release: DepMap Public 24Q4** (primary). Rationale, stated explicitly:
- Uses **Chronos** gene effect (project convention: prefer Chronos over CERES). **Chronos2** was introduced only from **25Q3**; 24Q4 is Chronos, avoiding a mid-analysis model change.
- **24Q4 is the last release mirrored on figshare** (the brief asks for figshare URLs). **25Q2 onward were deliberately not posted to figshare** — bulk download moved to the DepMap portal / cloud. Pinning 24Q4 keeps the download fully reproducible.

| File (24Q4) | Content | Axis convention |
|---|---|---|
| `CRISPRGeneEffect.csv` | **Chronos** gene effect | rows = ModelID (ACH-######), cols = `HGNC (Entrez)` |
| `OmicsExpressionProteinCodingGenesTPMLogp1.csv` | mRNA expression, **log2(TPM+1)** | rows = ModelID, cols = `HGNC (Entrez)` |
| `Model.csv` | Cell-line metadata | ModelID, StrippedCellLineName, OncotreeLineage, OncotreePrimaryDisease, GrowthPattern, … |
| `OmicsCNGene.csv` (optional) | Gene-level copy number | confounder covariate |

**Obtain (reproducible):**
- **figshare article:** `https://figshare.com/articles/dataset/DepMap_24Q4_Public/27993966` (Broad DepMap author page `figshare.com/authors/Broad_DepMap/5514062`). **Do not hardcode `ndownloader/files/<id>` URLs** — resolve per-file download URLs programmatically: `GET https://api.figshare.com/v2/articles/27993966` → each entry in `files[]` gives `name` + `download_url`. This avoids fabricating file IDs and survives figshare re-versioning.
- **Alternatives:** DepMap portal `https://depmap.org/portal/download/all/` (24Q4); Bioconductor **`depmap`** R package (ExperimentHub, figshare-backed, versioned) for a scripted pull.
- If the team later wants the **latest** data: pull from the portal/cloud and **explicitly flag** (i) figshare bulk download is unavailable ≥25Q2 and (ii) Chronos→Chronos2 model change ≥25Q3; never silently mix releases.

**Independent replication (project convention — Sanger = genuine biological replicate, per Pacini et al. 2021):** repeat the entire test in **Sanger Project Score** gene-effect (KY library, Chronos-processed) and require sign/rank concordance. Treat as replication, not a technical repeat.

### Panel definition and cell-line → DepMap-ID mapping

**AML/myeloid panel.** Define from `Model.csv`:
- Primary: `OncotreePrimaryDisease` contains "Acute Myeloid Leukemia" (AML).
- Broader myeloid contrast: `OncotreeLineage == "Myeloid"` (adds CML/MDS/other myeloid).
- Anchor lines with their expected phenotype: **NB4, U937 = sensitive** (RARS2 loss lethal); **THP1, KU812 = resistant** (tolerate RARS2 loss). Under the hypothesis, THP1/KU812 should sit in the **high-RARS1 / near-zero-RARS2-gene-effect** corner and NB4/U937 in the **low-RARS1 / very-negative** corner.

**Name → ModelID mapping (concrete procedure; do not hardcode ACH IDs — resolve at implementation):**
1. Normalize both sides: uppercase, strip spaces/hyphens/dots (`THP-1`→`THP1`, `U-937`→`U937`, `KU-812`→`KU812`, `NB-4`→`NB4`).
2. Join normalized query names to a normalized `Model.csv` `StrippedCellLineName`; fall back to `CellLineName`; use `ModelIDAlias` (added in 25Q2) to catch merged/renamed models if on a later release.
3. **Sanity check:** every mapped line must have `OncotreeLineage == "Myeloid"`; report any name that fails to map or maps to a non-myeloid lineage. Confirm each anchor line is present in **both** `CRISPRGeneEffect.csv` and the expression matrix (intersection defines the usable n).

### Statistic and explicit permutation scheme

**Primary statistic: Spearman rank correlation ρ** between mito-gene Chronos gene effect (x) and cyto-partner log2(TPM+1) (y) across the panel.
- **Assumptions stated:** we do **not** assume bivariate normality. Chronos gene effect for a selective gene is heavy-tailed/near-bimodal; log2(TPM+1) is right-skewed even after log. The buffering relationship is expected monotonic but possibly nonlinear ⇒ **nonparametric (rank) correlation is the primary choice.**
- **Secondary:** Pearson r (for effect-size interpretability; flag its normality/linearity assumption) and **biweight midcorrelation (bicor)** as an outlier-robust cross-check.

**Permutation scheme (explicit — the inferential backbone, not a p-value default):**
- **Null hypothesis:** no association between mito-gene dependency and cyto-partner expression, **holding both marginal distributions fixed.**
- **Procedure:** permute the cyto-partner expression vector across cell lines (shuffle y relative to x), **B = 10,000** permutations (scale to 40,000 for final reporting; the Chronos paper used a 40,000-permutation two-tailed test for exactly this expression–dependency correlation family). Recompute ρ each permutation. Two-sided p = (#{|ρ_perm| ≥ |ρ_obs|} + 1)/(B + 1); report the one-sided p for the directional hypothesis alongside.
- **Confounder-aware null — stratified/restricted permutation:** permute **within lineage blocks** (and, for the pan-cancer sensitivity run, within growth-rate strata) so the null preserves lineage/growth structure; otherwise a lineage- or proliferation-driven association can masquerade as buffering.
- **Model-based alternative:** **partial Spearman/robust regression** of gene effect on partner expression **controlling** for (i) mean growth rate/doubling, (ii) a global mito-dependency covariate, (iii) lineage indicator; permute residuals for the null. Report the partial correlation alongside the marginal one.
- **95% CI:** BCa bootstrap over cell lines (report to show whether the interval excludes 0, complementing the permutation p).

### Confounders to control (each stated, with the handle)

1. **Lineage restriction (primary).** Restrict to myeloid/AML to avoid Simpson's-paradox mixing of cross-lineage expression and dependency structure. Run pan-cancer only as a labeled contrast; interpret within-lineage as primary.
2. **Growth rate / doubling time.** Fast-growing lines are globally more sensitive to essential-gene KO (Chronos effects track proliferation). Include doubling/growth as a covariate (partial correlation) or as permutation strata.
3. **Overall mitochondrial dependency.** OXPHOS-reliant lines have more-negative gene effects for *all* mito-aaRS. Control with a per-line **mean mito-aaRS gene effect** (or a mito-translation gene-set mean, e.g. MitoCarta mito-translation module) as a covariate, so the test isolates the **partner-specific** effect beyond generic mito-dependence.
4. **Multiple testing across pairs.** When extended to all 17 same-specificity pairs, apply **Benjamini–Hochberg FDR** (or permutation-based FDR) across the pair family; report **q-values**. RARS2/RARS1 is the pre-registered primary pair (tested at α without the family penalty; the other 16 are the discovery family).
5. **Sequence-similar-paralog sgRNA cross-targeting (De Kegel).** Because RARS1/RARS2 (and other cognate pairs) are sequence-similar, guides can cross-target; De Kegel et al. reprocessed DepMap to remove multi-targeting guides for exactly this reason. Chronos gene effect is already guide-aggregated, but **flag the residual risk**; if any pair looks anomalous, drop to guide-level (Achilles logfold-change) and remove multi-targeting guides before re-scoring.
6. **Dynamic-range / power floor.** If the mito gene's gene effect has near-zero variance across the panel (uniformly essential or uniformly neutral), the correlation is undefined/underpowered — report the spread of RARS2 gene effect and flag low-variance pairs as untestable. Myeloid n in DepMap is modest (~30–40 AML lines); report n and note power limits; use the broader leukemia/heme panel and pan-cancer as sensitivity analyses.
7. **Expression floor / near-zero TPM.** Note lines with partner expression at the detection floor.

### Controls (B)

- **Positive control (pipeline sensitivity):** an **expression-addiction** self-correlation — a gene whose dependency tracks its **own** expression (lineage oncogenes; the Chronos-paper expression-addiction set). Confirms the pipeline recovers a known expression–dependency correlation of the expected sign.
- **Negative control (specificity):** correlate the mito-gene effect against expression of (i) **random unrelated genes** (build the empirical null ρ distribution) and (ii) a **non-cognate cytosolic aaRS** (e.g., RARS2 effect vs CARS1 expression). Buffering must be **specific to the cognate partner** — cognate ρ should exceed non-cognate ρ.
- **Reverse/symmetry check:** cyto-gene effect vs mito-partner expression should be **weak** (cytosolic aaRS are broadly pan-essential with little dependency dynamic range) — a strong reverse signal would indicate a confound.
- **Replication:** concordant sign/rank in **Sanger Project Score** (independent biological replicate).
- **Anchor-line placement:** verify NB4/U937 vs THP1/KU812 occupy the hypothesized quadrants on the RARS2-effect × RARS1-expression scatter.

### Metrics to report (B)

- Per pair (RARS2/RARS1 primary; all 17 in the extension): **Spearman ρ**, Pearson r, bicor; **n** usable cell lines; **permutation p** (two-sided primary + one-sided), **BH q** across the pair family; **BCa bootstrap 95% CI**; sign relative to the buffering direction.
- **Partial correlation** controlling growth + global mito-dependency (+ lineage), with its permutation p.
- **Dynamic-range diagnostics:** spread (min/median/max, variance) of the mito-gene Chronos effect across the panel; count of lines classifiable as sensitive vs tolerant.
- **RARS2/RARS1 scatter** with NB4/U937/THP1/KU812 labelled; report where the four anchors fall.
- **Replication ρ/p** in Sanger Project Score.
- **Negative-control ρ distribution** and the cognate-vs-non-cognate ρ contrast.

### Key caveats (B)

- **Correlation ≠ mechanism.** A positive buffering correlation is a necessary population-genetic signal, not proof that RARS1 substitutes for RARS2 in the matrix. It is consistent with several mechanisms; **cross-reference Component (A)** — if RARS1 has no mito-targeting capacity, a buffering signal implies a non-relocalization mechanism.
- **This test — not sequence/structure similarity — is where compensation evidence lives.** Do not import similarity results as support.
- **Release/model hygiene:** 24Q4 = Chronos + figshare; do not mix with Chronos2 (≥25Q3) or non-figshare releases (≥25Q2) without explicit annotation.
- **Bulk mRNA only.** log2(TPM+1) is not protein and not localization; a high-RARS1-mRNA line need not have mitochondrial RARS1 protein.
- **Small myeloid n** limits power; report it rather than over-interpreting a null.
- **Guide cross-targeting** for sequence-similar paralogs (De Kegel) is a residual risk even after Chronos aggregation.

---

## Citations (grounding)

- Dempster et al. 2021, *Genome Biology* 22:343 — **Chronos** (PMID 34930405; doi:10.1186/s13059-021-02540-7; PMC8686573); validates the expression–dependency correlation + permutation approach used here.
- De Kegel et al. 2021, *Cell Systems* 12(12):1144–1159 — comprehensive paralog synthetic-lethality prediction; multi-targeting-guide reprocessing (code: github.com/DeKegel/paralog_SL_prediction). De Kegel & Ryan 2019, *PLoS Genetics* — paralog essentiality/buffering features.
- Selective/incomplete paralog compensation exemplars: *PLoS Genetics* 2025 (PMID 40367120, TRA2A); *Cell Reports* 2022 (PMID 35417719).
- Thumuluri et al. 2022, *NAR* — **DeepLoc-2.0** (doi:10.1093/nar/gkac278; PMC9252801); Ødum et al. 2024 — DeepLoc-2.1 (PMC11223819).
- Almagro Armenteros et al. 2019, *Life Sci Alliance* — **TargetP-2.0** (PMID 31570514; doi:10.26508/lsa.201900429; PMC6769257).
- Fukasawa et al. 2015, *Mol Cell Proteomics* 14(4):1113–26 — **MitoFates** (PMID 25670805; doi:10.1074/mcp.M114.043083).
- Dual-targeting aaRS mechanisms: PMID 23038770 (*J Cell Sci* 2012); PMID 12578378 (*Biochemistry* 2003, leader-sequence manipulation).
- RARS2 disease/essentiality context: PMID 33120460; PMID 38438854.
- UniProt: RARS1 P54136, RARS2 Q5T160, GARS1 P41250, KARS1 Q15046 (localization/transit/alt-products retrieved via UniProtKB).

*Data via DepMap (Broad Institute) and Sanger Project Score. Literature via PubMed and OpenAlex; tool availability via developer repositories/DTU Health Tech.*
