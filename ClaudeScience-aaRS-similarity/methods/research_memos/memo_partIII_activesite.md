# Method memo — Part III(a): Catalytic active-site conservation between cytosolic and mitochondrial aaRS partners

**Scope.** Concrete, implementable methods to decide, per same-specificity cyto/mito pair, whether the **catalytic active site** is conserved: how to define the catalytic residue set per aaRS class, how to locate those residues in each human enzyme, how to map them onto the AlphaFold monomer models and onto MSA columns, how to score conservation both structurally (local RMSD of the catalytic constellation) and by sequence (per-position rates), and how to package a defensible per-pair score. Dry-lab only; no analysis is run here and no data is fetched.

**Roster this Part operates on.** 15 comparable same-specificity pairs plus the documented exceptions, read **class-blocked** because the two aaRS classes are unrelated folds ([Eriani et al. 1990](https://doi.org/10.1038/347203a0)):

- **Class I (Rossmann fold), 8 pairs + 1 fusion unit:** Arg (RARS1/RARS2, **primary**), Cys (CARS1/CARS2), Ile (IARS1/IARS2), Leu (LARS1/LARS2), Met (MARS1/MARS2), Trp (WARS1/WARS2), Tyr (YARS1/YARS2), Val (VARS1/VARS2), and the **Glu catalytic unit of EPRS1 vs EARS2**.
- **Class II (antiparallel β fold), 7 pairs + 1 fusion unit:** Ala (AARS1/AARS2), Asn (NARS1/NARS2), Asp (DARS1/DARS2), His (HARS1/HARS2), Phe (**FARSA α-catalytic** vs monomeric FARS2), Ser (SARS1/SARS2), Thr (TARS1/TARS2), and the **Pro catalytic unit of EPRS1 vs PARS2**.
- **Not analysable as pairs (report explicitly, do not force):** GARS1 and KARS1 are single dual-localized genes, so the cyto and mito enzymes are the *same* protein: catalytic identity is trivially 1.0 and no divergence is possible. QARS1 has no mito partner (mt Gln-tRNA is made by GatCAB transamidation). FARSB is the cytosolic β-subunit with no mito counterpart (anticodon-binding/structural, not catalytic) and is excluded from the catalytic comparison.

## One-line recommendation

Define catalytic residues per class from **M-CSA** curated sites plus **PROSITE/InterPro** class signatures, anchor them to columns of a per-specificity **MAFFT L-INS-i** alignment, map those columns onto the **AlphaFold DB v6** monomer models, then score each pair with (i) a **local catalytic-constellation RMSD** from a catalytic-domain-restricted **US-align** superposition and (ii) **per-column identity plus ConSurf/Rate4Site conservation grade plus Jensen–Shannon family divergence**. Report the conserved core as the *expected homologous scaffold*, never as compensation evidence, and foreground the deviations.

---

# A. Defining and locating catalytic residues

## Catalytic residue set per class

The catalytic machinery of an aaRS is class-specific and small: a handful of residues that bind ATP, position the amino acid, and stabilise the aminoacyl-adenylate transition state. Both classes are ancient and their active-site residues are conserved by descent ([Rubio Gomez & Ibba 2020](https://doi.org/10.1261/rna.071720.119); [Wolf et al. 1999](https://doi.org/10.1101/gr.9.8.689)), which is exactly why high conservation here is uninformative about compensation (Part C).

**Class I, Rossmann-fold catalytic residues:**
- **HIGH motif** (consensus His-Ile-Gly-His, first half of the Rossmann fold): the two histidines stabilise the transition state of amino-acid activation, and mutating them collapses catalysis ([Schmitt et al. 1995](https://doi.org/10.1093/nar/23.23.4793)). PROSITE class-I signature **PS00178** anchors this region.
- **KMSKS motif** (Lys-Met-Ser-Lys-Ser, a mobile loop on the second half): closes over the active site during catalysis, and the second lysine is catalytically critical ([Austin & First 2002](https://doi.org/10.1074/jbc.M204404200)). The loop is conformationally mobile and rearranges on substrate binding ([Kobayashi et al. 2005](https://doi.org/10.1016/j.jmb.2004.11.034)), a fact that constrains structural scoring (Part B).
- **Rossmann ATP/adenylate site plus amino-acid-specificity pocket**: the dinucleotide-binding cleft and the residues lining the amino-acid pocket (specificity determinants, e.g. the yeast ArgRS L-Arg-recognition residues, [Cavarelli et al. 1998](https://doi.org/10.1093/emboj/17.18.5438)). These *specificity* residues are conserved **within** a specificity family and are the informative set: they should match cyto↔mito if the chemistry is preserved.

**Class II, antiparallel-β catalytic residues** ([Eriani et al. 1990](https://doi.org/10.1038/347203a0); [Eriani et al. 1995](https://doi.org/10.1007/BF00166618)):
- **Motif 1**: dimer interface (structural, least catalytic; de-prioritise for the catalytic score, keep for context).
- **Motif 2**: a conserved arginine plus acidic residue that bind the ATP α-phosphate and the amino acid.
- **Motif 3**: a second conserved arginine (Gly-rich region) contacting ATP. PROSITE class-II signature **PS00339** anchors the motif-2/3 region.
- **Divalent-metal (Mg²⁺) coordination residues**: the class-II catalytic Mg site is conserved and mutable with measurable catalytic cost ([Ador et al. 2004](https://doi.org/10.1021/bi049617+)).

> Treat the PROSITE accessions (PS00178, PS00339) as landmarks and confirm them against the live release. Use **InterProScan** as the authoritative, residue-level source of "conserved site" features rather than hard-coding motif coordinates.

## Locating residues in each enzyme

Use three orthogonal sources and require agreement; disagreements are flagged, not silently averaged.

1. **M-CSA (Mechanism and Catalytic Site Atlas)** ([Ribeiro et al. 2017](https://doi.org/10.1093/nar/gkx1012)), the ground-truth anchor. Pull literature-curated catalytic residues for the reference ortholog of each specificity (bacterial/yeast/human entries exist for several aaRS). M-CSA residues transfer to the human paralogs through the MSA (next section). This is the same catalytic-residue framework used in genome-scale conservation analyses ([Ribeiro et al. 2020](https://doi.org/10.1074/jbc.REV119.006289); [Riziotis et al. 2023](https://doi.org/10.1016/j.jmb.2023.168254)).
2. **PROSITE patterns via ScanProsite / ps_scan** ([Sigrist et al. 2012](https://doi.org/10.1093/nar/gks1067); [de Castro et al. 2006](https://doi.org/10.1093/nar/gkl124)): PS00178 (class I HIGH region) and PS00339 (class II motif region) give a fast, sequence-based motif hit per enzyme.
3. **InterPro conserved-site entries via InterProScan** ([Blum et al. 2024](https://doi.org/10.1093/nar/gkae1082)): residue-level "site" features cross-referenced across member databases; reconcile with the roster's existing InterPro catalytic/anticodon/editing domain spans.

**Reconciliation rule.** A residue enters the catalytic set only if it is (a) an M-CSA catalytic residue *or* inside a PROSITE/InterPro conserved-site feature, **and** (b) of the expected amino-acid type after mapping (a His where HIGH is expected, an Arg where a class-II catalytic Arg is expected). Type mismatches are reported as candidate divergences (Part C), never discarded.

## Alignment and column-to-structure mapping

Two alignments per specificity, with different jobs.

- **Structural anchoring alignment (narrow):** cyto-human plus mito-human plus 3–6 well-characterised orthologs/structural templates for that specificity, aligned with **MAFFT L-INS-i** (`mafft --localpair --maxiterate 1000`) ([Katoh & Standley 2013](https://doi.org/10.1093/molbev/mst010)). Its job is to place the M-CSA/PROSITE catalytic residues into exact MSA columns and to give a residue-residue cyto↔mito correspondence for the equivalent atoms in Part B.
- **Conservation alignment (broad, per paralog):** for each human paralog separately, an ortholog set of ≥50 (target 100–300) non-redundant sequences (cluster at ≤95 % identity) for ConSurf/Rate4Site (Part B). Report the effective depth per paralog and flag shallow mito alignments.

**Column → residue → coordinate mapping.** For each catalytic column, read the residue number in each human paralog, then map to the atom(s) in that paralog's AlphaFold model. **Numbering caveat:** the AlphaFold DB models cover the full UniProt precursor, so mito catalytic-residue numbers are in **precursor** coordinates that include the cleaved N-terminal mitochondrial targeting sequence. Report both precursor and mature numbering and annotate the MTS span. Use **biotite** ([Kunzmann & Hamacher 2018](https://doi.org/10.1186/s12859-018-2367-z); [Kunzmann et al. 2023](https://doi.org/10.1186/s12859-023-05345-6)) for programmatic residue/atom selection and coordinate handling, and **PyMOL** for visual QC of each mapped constellation.

---

# B. Scoring conservation

## Structural superposition (local RMSD)

Class-blocked throughout: never superpose a Class I onto a Class II model (unrelated folds; the negative control confirms this gives no meaningful alignment).

1. **Global reference superposition:** **US-align** ([Zhang et al. 2022](https://doi.org/10.1038/s41592-022-01585-1)) on the cyto vs mito AlphaFold monomer. Report TM-score normalised by *both* chain lengths, since the two paralogs differ substantially in length (RARS1 660 aa vs RARS2 578 aa). US-align is the recommended default; **TM-align** ([Zhang 2005](https://doi.org/10.1093/nar/gki524)) is an acceptable monomer-only fallback, **FATCAT 2.0** ([Li et al. 2020](https://doi.org/10.1093/nar/gkaa443)) when a flexible hinged superposition is needed, and **Foldseek/DALI** ([van Kempen et al. 2023](https://doi.org/10.1038/s41587-023-01773-0); [Holm et al. 2022](https://doi.org/10.1002/pro.4519)) for sanity-checking fold assignment.
2. **Catalytic-domain-restricted superposition:** global RMSD is dominated by appended editing/anticodon domains and length differences, so re-superpose using **only the catalytic-domain residues** (the roster's `catalytic_span` column gives the range per enzyme). Report this domain-restricted TM-score and RMSD.
3. **Local catalytic-constellation RMSD:** superpose **only the defined catalytic residues** (from Part A), on the equivalence established by the MSA, not by a sequence-independent structural match (which can mis-pair residues). Compute RMSD over the constellation: backbone (N, Cα, C, O) as the primary metric, plus a functional-atom RMSD over the side-chain atoms that do the chemistry (His Nε2/Nδ1, Arg guanidinium N). Do this with `biotite.structure.superimpose` on the selected atom set, or PyMOL `pair_fit` on explicit atom pairs. Report per-residue deviation so a single displaced residue is visible rather than averaged away.

## Per-position sequence conservation

- **ConSurf / Rate4Site** ([Ashkenazy et al. 2016](https://doi.org/10.1093/nar/gkw408); [Landau et al. 2005](https://doi.org/10.1093/nar/gki370); [Yariv et al. 2023](https://doi.org/10.1002/pro.4582)): compute empirical-Bayesian site-specific evolutionary rates for **each paralog separately** on its own ortholog alignment (Part A). Read off the conservation grade (1–9) at each catalytic column. The expectation is grade 9 in *both* cyto and mito, which is the scaffolding. Precomputed profiles in ConSurf-DB ([Goldenberg et al. 2008](https://doi.org/10.1093/nar/gkn822)) can seed the analysis. **State the model explicitly** in the report: substitution model, empirical-Bayesian rate inference, tree used, MSA depth, per the project convention of never defaulting a statistical assumption silently.
- **Direct cyto↔mito identity at catalytic columns:** fraction of defined catalytic residues identical between the two paralogs, tabulated with residue numbers in both.
- **Family-level Jensen–Shannon divergence (JSD):** at each catalytic column, compute JSD between the amino-acid distribution of the *cyto ortholog set* and the *mito ortholog set*. This is the informative divergence signal: it asks whether the mito lineage has *reassigned* a catalytic column to a different residue, not whether two single sequences happen to differ.

---

# C. Scoring, interpretation, and reporting

## Per-pair score and the scaffolding framing

**Report components, never a single opaque number.** Per pair, emit a row with: catalytic-residue identity fraction; local constellation backbone RMSD (Å); functional-atom RMSD (Å); domain-restricted TM-score; ConSurf grade at each catalytic column (cyto and mito); JSD per catalytic column; and pLDDT at each catalytic residue. A composite **catalytic-core conservation index** (e.g. mean of normalised identity, inverse-RMSD, and grade concordance) may be added *on top*, with all components visible.

**Presenting conservation as scaffolding, not compensation evidence** is the central interpretive discipline of this Part.

- Same-specificity cyto/mito enzymes are **homologs**, and a conserved catalytic core is the null expectation of common descent ([Eriani et al. 1990](https://doi.org/10.1038/347203a0); [Rubio Gomez & Ibba 2020](https://doi.org/10.1261/rna.071720.119)). Draw the expected high-conservation level as a **reference band** on every plot and foreground *deviations from it*, not the band itself.
- Do **not** run a "does within-family similarity beat proteome-random" test. Homologs trivially beat random and the E-value is not the scientific quantity; that comparison is explicitly excluded.
- State in the report that catalytic-site conservation is **necessary but not sufficient** for compensation. Preserved activation chemistry is a precondition, but the actual barrier is **substrate/tRNA recognition**: mt-tRNAs are structurally non-canonical (truncated/absent arms; [Kuhle et al. 2022](https://doi.org/10.1038/s41467-022-32544-1); [Peña et al. 2025](https://doi.org/10.1038/s41467-025-59435-5)) while cyto enzymes recognise canonical tRNAs, so cross-charging is the constraint that Part III(b) and the downstream buffering tests address. Catalytic-core conservation is therefore reported as *"the chemistry is structurally plausible"* and **never** as *"compensation occurs."*

**What would make a catalytic site notably DIVERGENT** (the informative outcomes):
1. A defined catalytic residue substituted to a **non-conservative, chemistry-altering** type (His→non-His in HIGH; catalytic Arg→non-Arg in class-II motif 2/3; loss of a Mg-coordinating residue).
2. A catalytic column with **high family-level JSD**, where the mito lineage's consensus residue differs from the cyto lineage's at a functional position (lineage reassignment, not a single-sequence quirk).
3. Constellation RMSD **above the within-class, different-specificity control band** (see Controls), i.e. the catalytic geometry has moved more than fold-level noise.
4. **Motif degeneration**: a mito enzyme with a degenerate/shortened KMSKS or a compromised editing insertion, or an indel inside the catalytic domain that repositions the constellation.

## Controls

- **Positive (pipeline detects conservation):** cyto human vs a well-characterised bacterial/yeast ortholog of the *same* specificity, which must reproduce the high catalytic conservation, confirming the pipeline can see a conserved core.
- **Scaffolding-vs-pair control (the key one):** a **within-class, different-specificity** comparison (e.g. Class I RARS1 vs Class I IARS1). Class motifs (HIGH/KMSKS, or motifs 1–3) should still be conserved across *different* class-I (or class-II) enzymes, while the amino-acid-specificity pocket differs. This demonstrates that motif conservation is **fold-level scaffolding**, not pair-specific signal, and establishes the reference band against which a real pair is read.
- **Negative / class-blocking control:** Class I vs Class II superposition, which must give TM-score < ~0.3 (no meaningful alignment), confirming class-blocking is mandatory.
- **Column-label permutation null:** for the RMSD/JSD statistics, permute which columns are labelled "catalytic" (matched count, non-catalytic columns) to build the null distribution and place the observed catalytic values against it.
- **AlphaFold confidence control:** report pLDDT at every catalytic residue and flag/exclude residues with pLDDT < 70. Several mito models carry elevated low-confidence fractions (CARS2, FARS2, MARS2); do not over-interpret their local RMSD.
- **Explicitly NOT used:** proteome-random homology-detection / E-value control (homologs are trivially detectable; not the scientific question).

## Metrics to report (per pair)

1. Global TM-score (both-length-normalised) and catalytic-domain-restricted TM-score plus RMSD.
2. Local catalytic-constellation RMSD (Å): backbone and functional-atom, with per-residue deviation.
3. Catalytic-residue identity fraction (cyto↔mito), tabulated with residue numbers in both (precursor **and** mature numbering).
4. ConSurf/Rate4Site conservation grade (1–9) at each catalytic column, cyto and mito, with the substitution model and MSA depth stated.
5. Jensen–Shannon divergence per catalytic column (cyto-family vs mito-family distributions).
6. pLDDT at each catalytic residue.
7. Composite catalytic-core conservation index (components kept visible), plotted against the within-class different-specificity reference band.

## Key caveats and assumption flags

- **Apo monomer models.** AlphaFold DB models are unliganded monomers with no tRNA, ATP, Mg²⁺, or aminoacyl-adenylate. Catalytic side chains sit in apo rotamers, and the **KMSKS loop (class I) and motif-2 loop are mobile and close on substrate** ([Kobayashi et al. 2005](https://doi.org/10.1016/j.jmb.2004.11.034); [Austin & First 2002](https://doi.org/10.1074/jbc.M204404200)); their apo backbone RMSD is unreliable. For mobile-loop residues prefer identity plus column conservation over local RMSD, and say so.
- **Class-blocking is mandatory.** Class I (Rossmann) and Class II (antiparallel β) are unrelated folds: no cross-class structural comparison, and all structural metrics are interpreted within class.
- **EPRS1 fusion.** Excise the two catalytic units on InterPro boundaries: Glu unit (Class I) vs EARS2, Pro unit (Class II) vs PARS2. Analyse separately, never as a single chain.
- **FARSA vs FARS2.** Compare the catalytic α-subunit (FARSA) to monomeric FARS2 only; FARSB (β) has no mito counterpart and is excluded from the catalytic comparison.
- **Non-pairs.** GARS1/KARS1 (single dual-localized gene, so identity 1.0 and no divergence possible) and QARS1 (no mito partner, GatCAB route) are reported as such, not forced into the pair analysis.
- **Precursor vs mature numbering.** Mito enzymes carry cleaved MTS presequences included in the AlphaFold model; report both coordinate systems and annotate the MTS.
- **Conservation-alignment depth.** ConSurf/Rate4Site need ≥50 (ideally 100–300) non-redundant orthologs; mito paralogs may be shallow, so report effective depth and flag under-powered pairs.
- **Curated-residue transfer risk.** M-CSA/PROSITE catalytic definitions are curated on model orthologs, and indels near a motif can misplace a transferred residue; require the mapped residue to be the expected amino-acid type and flag every mismatch.
- **Conservation ≠ compensation.** The entire catalytic-core result is *scaffolding*: it establishes that the aminoacylation chemistry is structurally plausible in both compartments, and is not, on its own, evidence that RARS1 compensates for RARS2 loss. The compensation question lives at the tRNA-recognition interface (Part III(b)) and in the downstream buffering tests.
