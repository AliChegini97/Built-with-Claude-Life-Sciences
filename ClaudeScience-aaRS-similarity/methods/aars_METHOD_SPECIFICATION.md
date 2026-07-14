# aaRS Cytosolic–Mitochondrial Similarity — LOCKED METHOD SPECIFICATION (Moderator synthesis)

**Role of this document.** Four research agents produced method memos (Parts I–II sequence/structure; III(a) active site; III(b) tRNA interface; IV compensation). This is the moderator's synthesis: **one concrete, locked method per Part** that the implementation step executes verbatim. Where a memo offered options, the choice is made here and justified. Every statistical assumption is stated (project convention: never default silently). All interpretive guardrails are binding.

**Binding interpretive frame (applies to every Part).**
1. **Similarity ≠ compensation.** Same-specificity cyto/mito pairs are homologs; a conserved catalytic core is expected *by descent* and is **never** reported as support for compensation. Similarity is *scaffolding*.
2. **The informative signal is the CONTRAST** — divergence at the tRNA-binding/anticodon interface **relative to** the conserved catalytic core, within each pair. Report Δ = (core similarity) − (interface similarity), not raw interface similarity.
3. **Class-blocked.** Class I (Rossmann) and Class II (antiparallel-β) folds are unrelated. Never align, rank, cluster, or superpose across classes. EPRS1 splits: Glu unit → Class I, Pro unit → Class II.
4. **Separate catalytic-core signal from appended-domain signal** (run all metrics full-length AND catalytic-only).
5. **Flag AlphaFold low-confidence regions** (pLDDT < 70) and gate/down-weight them.
6. **No proteome-random homology-detection test** on the catalytic core (homologs are trivially detectable; the E-value is not the scientific quantity). A proteome null is admissible *only* for a borderline appended domain.

**Roster (locked in Phase 1).** 37 human aaRS; 17 same-specificity cyto/mito pairs (RARS1/RARS2 primary). Exceptions handled explicitly, never forced into pairs: GARS1/KARS1 (single dual-localized gene → cyto=mito, identity trivially 1.0), QARS1 (no mt partner; mt-Gln-tRNA via GatCAB transamidation), FARSB (cyto β-subunit, no mt counterpart; anticodon-binding not catalytic), EPRS1 (Glu-Pro fusion → two units). Comparable pairs for functional analysis: 15 clean pairs + EPRS1-Glu/EARS2 + EPRS1-Pro/PARS2. All 37 have AlphaFold DB v6 apo-monomer models (global pLDDT 82.9–94.6); **no bound tRNA/ligand** — a binding governing caveat throughout.

---

## PART I — Sequence similarity (LOCKED)

**MSA.** MAFFT v7 **E-INS-i** (`mafft --genafpair --ep 0 --maxiterate 1000 --thread -1 --reorder`), run separately on the **Class I set** and the **Class II set** (class-blocked). Rationale: multidomain family, 360–1512 aa range, conserved core in long paralog-specific inserts → generalized affine gap cost leaves unalignable inserts ungapped. EPRS1 split on InterPro boundaries before alignment (Glu unit into Class I, Pro unit into Class II); the intact fusion is never fed to either MSA. GARS1/KARS1/QARS1 present for family context only (no pairwise cyto/mito comparison). FARSB excluded from pairing (flagged cyto-only).

**Per-pair %ID.** For each same-specificity pair compute a global pairwise alignment (Biopython `PairwiseAligner`, BLOSUM62, global mode) for a clean pair %ID, cross-checked against family-MSA columns. **%ID convention (uniform):** identical aligned positions ÷ columns where BOTH sequences have a residue (gap–gap and gap–residue excluded). Report coverage = aligned columns ÷ shorter sequence length alongside.

**Per-domain resolution.** Partition each sequence by InterPro span into **catalytic** (`catalytic_span`), **anticodon-binding**, **appended/editing**. Compute %ID per block. Build TWO pairwise %-ID matrices: (1) full-length, (2) catalytic-domain-only (MSA columns spanning `catalytic_span`).

**The readout = relative divergence.** Per pair report catalytic %ID, anticodon %ID, appended %ID; compute **relative divergence Δ = catalytic %ID − anticodon %ID** (SIGN CONVENTION, binding, matches guardrail #2 and Part III: **positive Δ = core conserved but recognition surface remodeled = the interesting case**). Rank all 17 pairs on this axis; report RARS1/RARS2's rank. Contextualize each pair against (i) same-compartment same-class background %ID distribution (percentile), (ii) family catalytic-core baseline (the expected-by-descent reference).

**Proteome null:** skip by default; admissible only for a specifically flagged borderline appended domain.

**Deliverables:** %ID matrices (full-length + catalytic-only) CSV; per-domain identity table per pair; MSA files (Class I, Class II); sequence-identity heatmap.

---

## PART II — Structural similarity (LOCKED)

**Engine.** TM-align via the `tmtools` Python package (verified working in-kernel; identical TM-score math to US-align). **Symmetrization:** report the mean of the two chain-length-normalized TM-scores (tm_norm_chain1, tm_norm_chain2) as the symmetric pair TM-score; state this convention on every matrix. Foldseek (installed) as an optional cross-check only; TM-align TM-score is the primary quantitative value. **TM-score ≥ 0.5 ⇒ same fold.**

**pLDDT gating.** Parse per-residue pLDDT from the CIF B-factor column. Mask residues with **pLDDT < 70** before comparison. Report both raw and gated TM-scores; report fraction masked per model/domain. If masking fragments a domain, down-weight rather than delete.

**Run THREE times** (all-vs-all within class): (a) full-length pLDDT-gated, (b) catalytic-domain-only (slice to `catalytic_span`), (c) anticodon-domain-only (InterPro anticodon span). Catalytic-only is the **primary** comparison — isolates by-descent core from appended-domain confound (IARS1 1262 aa, EPRS1 1512 aa etc. otherwise dominate global metrics). Anticodon-only is the structural analogue of Part I's relative-divergence axis.

**Interpretation & clustering.** Class-blocked matrices/dendrograms (Class I block, Class II block); cross-class cells sit at the ~0.2–0.3 fold-floor and are never ranked/clustered on the same scale. Distance = 1 − symmetric TM-score; hierarchical clustering **average linkage (UPGMA)**, stated as heuristic clustering (not a phylogeny). One dendrogram per class × {full-length, catalytic-only}.

**Deliverables:** TM-score matrices (full-length + catalytic-only + anticodon-only) CSV; class-blocked heatmap; structural dendrogram; per-pair superposition figures for the 17 same-specificity pairs; RMSD + aligned-length + coverage per pair per domain.

---

## PART III(a) — Catalytic active-site conservation (LOCKED)

**Define catalytic residues per class.** Class I: **HIGH** motif (2 His, transition-state stabilization; PROSITE PS00178 / InterPro class-I conserved-site landmark), **KMSKS** loop (2nd Lys catalytically critical; mobile), Rossmann ATP/adenylate site + amino-acid-specificity pocket. Class II: **motif 2** (catalytic Arg + acidic), **motif 3** (2nd conserved Arg; PROSITE PS00339 landmark), Mg²⁺-coordination; motif 1 (dimer interface) kept for context, de-prioritized for the catalytic score.

**Locate & map.** Anchor motifs via (1) InterPro conserved-site features already retrieved (e.g. IPR001412 class-I site), (2) PROSITE pattern scan, (3) motif regex within the class family MSA. A residue enters the catalytic set only if it is at a conserved-site/motif column AND is the expected residue type after mapping; **type mismatches are reported as candidate divergences, never discarded.** Map catalytic MSA columns → residue number in each paralog → atoms in its AlphaFold model (biotite selection). **Report both precursor and mature numbering** for mito enzymes (AlphaFold models include the cleaved MTS presequence) and annotate the MTS span.

**Score per pair.** (i) **Catalytic-residue identity fraction** (cyto↔mito, direct) with residue numbers in both; (ii) **local constellation RMSD** from a catalytic-domain-restricted TM-align superposition — backbone (N,Cα,C,O) primary + functional-atom RMSD (His Nε2/Nδ1, Arg guanidinium N), per-residue deviation reported; (iii) **conservation reference band** = within-class family-MSA per-column Shannon entropy (see stats); JSD-based ortholog conservation flagged as a documented enhancement (requires ortholog fetch, not run in the core analysis). Report pLDDT at each catalytic residue; **for mobile-loop residues (KMSKS, motif-2 loop) prefer identity + column conservation over apo RMSD** (apo backbone unreliable — loops close on substrate).

**Scaffolding framing & controls.** Draw the expected high-conservation level as a reference band; foreground deviations. **Key control:** within-class different-specificity comparison (e.g. RARS1 vs IARS1, both Class I) — class motifs conserved, specificity pocket differs → demonstrates motif conservation is fold-level scaffolding, not pair-specific signal. Negative control: Class I vs Class II superposition (TM < 0.3). Column-label permutation null for the RMSD/identity statistics. Divergence flags: non-conservative substitution at a catalytic residue; high family JSD at a catalytic column; constellation RMSD above the different-specificity band; motif degeneration/indel.

**Deliverables:** per-pair catalytic-residue conservation report (table + figures); catalytic-residue mapping table (precursor+mature numbering, pLDDT).

---

## PART III(b) — tRNA-binding / anticodon-recognition interface (LOCKED; highest-value)

**Localize the tRNA-binding face (template transfer).** Per enzyme: select a class- and specificity-matched aaRS·tRNA co-crystal (Arg → **1F7V/1F7U** *S. cerevisiae* ArgRS·tRNA; Asp → 1ASY/1ASZ; Ser → 1SER; Thr → 1QF6; Gln → 1GTR; Glu → 1N78; etc. — implementer records exact PDB + resolution). TM-align superpose the apo AF monomer onto the complex's **protein chain**; record superposition TM-score/RMSD as **transferability** (TM < 0.5 → interface unreliable, flag). Define complex protein residues with any heavy atom within **4.0 Å** (core) and **5.0 Å** (shell) of tRNA; **split** into anticodon (nt 34–36), acceptor/3′-CCA, and body subsets. Transfer labels to apo coordinates via the alignment. Cross-check anticodon contacts fall within the InterPro anticodon-binding-domain span (discordance flagged).

**Three comparison axes, each paired with the catalytic-core control (Δ = core − interface):**
1. **Identity-element / anticodon recognition (documentary table).** For the primary pair: Arg identity elements A20 + C35 (+ discriminator); list cyto (RARS1) vs mt (RARS2) reading-residue conservation. tRNA side: canonical human cytosolic tRNA identity elements vs **mitochondrial** tRNA (mt-tRNA non-canonical: truncated/absent arms). Build a compatibility table (does mt-tRNA present the nucleotide the cyto enzyme's residues expect?).
2. **Interface-restricted structure.** Anticodon-domain TM-score (domain-split); interface-Cα RMSD (anticodon subset, acceptor subset separately); per-residue displacement map. Repeat on catalytic core → **Δ(core−interface)**.
3. **Electrostatics of the polyanion-binding face.** PDB2PQR (`--ff=PARSE --with-ph=7.4 --titration-state-method=propka`; also pH 8.0 for mito-matrix sensitivity) → APBS (nonlinear PB, ε_solute=2, ε_solvent=78.5, T=310 K, 150 mM 1:1 ions, `mg-auto`, grid ≤0.5 Å, **identical grid geometry for both partners**) → **Hodgkin similarity index computed in-kernel from the .dx potential grids** over an interface-masked skin (no webPIPSA dependency). Report SI (1=identical, 0=orthogonal, <0=anticorrelated), difference map Δφ=φ_cyto−φ_mito, net face charge, positive-coverage fraction.

**Co-folding (§5, OPTIONAL/corroborating only).** If time permits: Boltz-2/Chai-1 co-fold cyto-enzyme + cognate-cyto-tRNA (positive), cyto-enzyme + mt-tRNA (the test), mt-enzyme + mt-tRNA (reference); read ipTM/interface-PAE. **Ranked below** template-transfer + electrostatics; mt-tRNA is the hard case for protein–RNA prediction — never the sole basis for a verdict.

**Per-pair verdict (plain language, on the contrast).** Classify: "recognition surface conserved — compensation not excluded at the interface" / "recognition surface remodeled — cross-charging structurally implausible" / "indeterminate" (low transfer TM, low-pLDDT interface, or exception). Verdict sentence must state that similarity is scaffolding and hand adjudication to the Part IV buffering test.

**Deliverables:** interface residue lists per enzyme; identity-element compatibility table; interface structural comparison (TM/RMSD/displacement) + Δ; electrostatic SI + difference maps; per-pair plain-language verdict.

---

## PART IV — Compensation-relevant tests (LOCKED)

**(A) Mitochondrial-import prediction on cytosolic enzymes.** Primary: **DeepLoc-2.0** (Accurate/ProtT5; pip/GitHub, no license gate) on full-length cytosolic sequences → P(Mitochondrion), P(Cytoplasm), top label, sorting-signal attention. N-terminal scan: **MitoFates** (cutoff 0.385) on canonical + any alternative-initiation/5′-extended N-terminal variant (the mechanistic escape hatch). Confirmatory: TargetP-2.0 if the academic download is obtained. **Fallback (if installs fail): UniProt/GO annotation integration + sequence-based MTS heuristic** (first 50 aa: hydrophobic-moment µH, net charge, Arg-enrichment/acidic-depletion; calibrated on mito-aaRS presequences as positives). **Positive controls GARS1/KARS1** (must score mito-capable); negative controls = unambiguous cytosolic proteins; RARS2-type presequences as MTS calibrators. Key prior from annotation: **RARS1 is mito-targeting-negative on every axis** (cytosol-only, no transit peptide; alt-initiation isoforms both cytosolic) — state explicitly.

**(B) DepMap buffering test (the direct compensation test).**
- **Data: DepMap Public 24Q4** (Chronos gene effect — project convention prefers Chronos over CERES; Chronos2 only ≥25Q3; 24Q4 is the last figshare-mirrored release). Files: `CRISPRGeneEffect.csv` (Chronos), `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (log2(TPM+1)), `Model.csv`. Resolve per-file download URLs via figshare API (`GET api.figshare.com/v2/articles/<id>`), never hardcode file IDs. **Independent replication in Sanger Project Score** (genuine biological replicate per Pacini 2021, project convention).
- **Panel:** AML (`OncotreePrimaryDisease` ~ "Acute Myeloid Leukemia") + broader Myeloid lineage contrast. Anchors: **NB4, U937 = sensitive**; **THP1, KU812 = resistant**. Map names → ModelID by normalized StrippedCellLineName (never hardcode ACH IDs); sanity-check lineage.
- **Sign convention (explicit):** Chronos negative = essential. Buffering ⇒ **raw RARS2 Chronos gene effect POSITIVELY correlates with RARS1 log2(TPM+1)** (tolerant lines: effect≈0 + high RARS1). State on every figure.
- **Statistic:** Spearman ρ primary (no normality assumed — Chronos heavy-tailed, TPM right-skewed, relationship monotonic-possibly-nonlinear). Pearson r + biweight midcorrelation as cross-checks. Extended to all 17 pairs.
- **Inference:** permutation null fixing both marginals, **B=10,000** (40,000 for final), permute partner-expression across lines; two-sided p primary + one-sided reported. **Within-lineage stratified permutation** (preserve lineage/growth structure). **Partial Spearman** controlling (i) growth/doubling, (ii) global mito-dependency (per-line mean mito-aaRS effect), (iii) lineage. **BH-FDR across the 17-pair family** (q-values); RARS2/RARS1 pre-registered primary. **BCa bootstrap 95% CI.**
- **Controls:** positive = expression-addiction self-correlation; negative = random-gene ρ null + non-cognate aaRS (cognate ρ must exceed); reverse-symmetry check; anchor-line quadrant placement; Sanger replication concordance.
- **Confounders:** lineage restriction (primary), growth rate, global mito-dependency, multiple testing, paralog sgRNA cross-targeting (De Kegel — flag; drop to guide-level if a pair is anomalous), dynamic-range/power floor (report RARS2 effect spread + n), expression floor.

**Deliverables:** localization-prediction table (per cytosolic enzyme, mito-capable yes/no + evidence); DepMap dependency-vs-expression correlation table (all 17 pairs) + RARS2/RARS1 scatter with 4 anchors labeled + Sanger replication.

---

## Statistical assumptions — explicit register (project convention: never default silently)

| Part | Quantity | Assumption / scheme | Notes |
|---|---|---|---|
| I | %ID | Descriptive; denominator = columns where both have residue | No distributional assumption; coverage reported |
| I | Contextualization percentiles | Empirical (rank-based) | No normality |
| I | Proteome null (appended only) | Length-matched shuffle / random-protein sample, N≈1000 | Only for a flagged borderline appended domain; never catalytic core |
| II | TM-score | Descriptive; symmetric = mean of both chain-normalizations; TM≥0.5=same fold | No significance test on TM-scores |
| II | Dendrogram | UPGMA (average linkage) on 1−TM; heuristic clustering, **not** phylogeny | Class-blocked |
| III(a) | Constellation RMSD | Descriptive; MSA-based residue equivalence (not sequence-independent) | Mobile loops: identity>RMSD |
| III(a) | Column conservation | Shannon entropy, log2, +1 pseudocount, per-class family MSA | JSD ortholog-based = flagged enhancement |
| III(a) | Catalytic-vs-random | Column-label permutation (matched count), B=10,000 | Not a proteome null |
| III(b) | Electrostatic Hodgkin SI | Descriptive; PARSE charges, PROPKA pH 7.4 (+8.0 sensitivity), ε=2, 150 mM, 310 K | Interpret relative differences, not absolute φ |
| III(b) | SI null | Random equal-area surface patches | Establishes "identical" noise floor via self-comparison |
| IV(A) | Localization | DeepLoc argmax; MitoFates cutoff 0.385; heuristic calibrated on mito presequences | Under-detects internal/non-cleavable signals |
| IV(B) | Correlation | **Spearman ρ** (nonparametric; no bivariate normality) | Pearson/bicor as cross-checks |
| IV(B) | Null | Permutation fixing marginals, within-lineage strata, B=10,000→40,000; two-sided primary | Frequentist; **no Bayesian prior** |
| IV(B) | Confounders | Partial correlation: growth + global-mito-dependency + lineage; permute residuals | Stated covariates |
| IV(B) | Multiple testing | Benjamini–Hochberg FDR across 17 pairs; primary pair pre-registered | q-values reported |
| IV(B) | CI | BCa bootstrap over cell lines | Complements permutation p |
