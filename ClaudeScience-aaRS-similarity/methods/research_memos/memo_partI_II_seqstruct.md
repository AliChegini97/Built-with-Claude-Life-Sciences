# Method Memo — Parts I & II: Sequence & Structural Similarity of Cytosolic/Mitochondrial aaRS

**Scope:** methods only. A moderator locks the final method; a separate step executes it. Roster = 37 human aaRS, 17 same-specificity cyto/mito pairs (RARS1/RARS2 primary). Inputs available: master roster CSV (UniProt IDs, AlphaFold DB v6 IDs, `length_aa`, `global_plddt`, per-band pLDDT %, `catalytic_span`, `class`, `compartment`, exception flags) and specificity-pairings JSON. Structures are AlphaFold DB v6 **apo monomers** — no bound tRNA/ligand.

---

## 0. Interpretive frame (binding — read before any number is computed)

- **What this measures:** sequence/structural similarity between cyto and mito paralogs, per domain. **What it does NOT establish:** compensation. Same-specificity cyto/mito pairs are homologs; they share a conserved catalytic core **by descent**. High catalytic similarity is *expected* and is **not** evidence of compensation. Similarity is scaffolding, never support for the compensation hypothesis.
- **The informative signals are two:** (1) the **degree and DOMAIN-LOCATION of divergence** — above all at the **anticodon-recognition / tRNA-binding interface**, because mt-tRNAs are structurally non-canonical and cross-recognition is the actual barrier to a cytosolic enzyme charging a mitochondrial tRNA; and (2) downstream buffering tests (out of scope here). Report divergence localization, not homology detection.
- **Do NOT** run or report any test of "does within-family similarity beat proteome-random?" Homologs are trivially detectable; the E-value is not the scientific quantity. A proteome null is admissible **only** for a borderline *appended* domain whose orthology is genuinely uncertain (§I.3), never for the catalytic core.
- **Class-blocking is mandatory.** Class I (Rossmann fold: R,C,Q,E,I,L,M,W,Y,V) and Class II (antiparallel β fold: A,N,D,G,H,K,F,P,S,T) folds are **evolutionarily unrelated**. Cross-class comparisons are meaningless and must never be aligned, ranked, or clustered together. EPRS1 straddles both (Class I Glu unit + Class II Pro unit) and is split accordingly.

---

## PART I — Sequence similarity

### I.1 Multiple sequence alignment

**Tool: MAFFT v7** (`conda install -c bioconda mafft`). **Primary mode: E-INS-i.**

```
mafft --genafpair --ep 0 --maxiterate 1000 --thread -1 --reorder classI.fasta > classI.einsi.aln
mafft --genafpair --ep 0 --maxiterate 1000 --thread -1 --reorder classII.fasta > classII.einsi.aln
```

**Why E-INS-i (not L-INS-i / G-INS-i / MUSCLE default):** the family is multidomain with a 360–1512 aa length range (WARS2 360 → EPRS1 1512), i.e. a conserved catalytic core embedded in long, paralog-specific appended/editing/linker insertions. E-INS-i's generalized affine gap cost leaves unalignable inserts ungapped instead of forcing spurious homology — the design case for "several conserved motifs embedded in long unalignable regions," and the lowest-assumption of the three iterative modes. `--ep 0` permits large internal gaps (needed for the appended-domain size differences); all-vs-all here is ≪200 sequences so full iterative refinement is affordable. G-INS-i (global) is wrong — it assumes near-equal lengths; L-INS-i (single alignable domain) under-fits the multidomain architecture.

**Class-blocked family alignments:** build **two separate** family MSAs (Class I set, Class II set). Never align across classes.

**Special-case handling before alignment:**
- **EPRS1 (P07814, 1512 aa, Glu-Pro fusion + WHEP linkers):** split into its Glu catalytic unit and Pro catalytic unit. Align the Glu unit into the Class I set; align the Pro unit into the Class II set. Do not feed the intact fusion to either MSA.
- **FARSA (Q9Y285, α catalytic) vs FARS2 (O95363, monomeric mt PheRS):** FARSA is the cyto catalytic subunit paired with FARS2. **FARSB (Q9NSD9, β subunit, no mt counterpart)** is excluded from the pair analysis and flagged as cyto-only structural/anticodon-binding subunit.
- **Dual-localized singles GARS1, KARS1** and **QARS1 (no mt partner)**: present in the family Class-blocked MSA for context, but have **no pairwise cyto/mito comparison** — report as roster context only.

**Alignment-uncertainty cross-check: MUSCLE5** (`conda install -c bioconda muscle`; Edgar 2022, Nat Commun). Generate a replicate ensemble and keep only columns reproduced across replicates when localizing divergence — divergent anticodon-region columns are exactly where aligners disagree, so point estimates there are unreliable.

```
muscle -align classI.fasta -stratified -output classI.efa      # ensemble of alternative MSAs
muscle -disperse classI.efa                                    # per-column dispersion / confidence
```

**Per-pair alignment for the pairwise %ID number:** for each same-specificity pair, also compute a global pairwise alignment (EMBOSS `needle`, or MAFFT G-INS-i on the two-sequence set) — within a pair the sequences are homologous over the core, so global pairwise is appropriate and gives a clean pair %ID that is cross-checked against the value read off the family MSA columns.

### I.2 Per-DOMAIN percent identity (not one global number)

Partition every sequence by **InterPro domain span** into three blocks: **catalytic** (`catalytic_span` in roster), **anticodon-binding**, **appended/editing**. Compute identity **per block**, never a single global %ID.

Build **two** pairwise %-identity matrices, each per-domain:
1. **Full-length** matrix (all domains).
2. **Catalytic-domain-only** matrix (slice MSA columns spanning `catalytic_span`).

**%ID convention (state explicitly, apply uniformly):** identity = identical aligned positions ÷ number of alignment columns in which **both** sequences have a residue (gap–gap and gap–residue columns excluded from the denominator). Report alongside coverage (aligned columns ÷ shorter sequence length) so a high %ID over a short overlap is not mistaken for global similarity.

**Contextualization (the actual readout).** For each same-specificity pair report catalytic %ID, anticodon %ID, and appended %ID separately, then place each against:
- (i) the **same-compartment, same-class background** — the cyto-vs-cyto and mito-vs-mito %ID distributions within the class (percentile / z-score). Answers: is RARS1/RARS2 a typical pair or an outlier?
- (ii) the **catalytic-core baseline** — the family catalytic-core %ID distribution, the "expected by descent" reference.

The scientific quantity is **relative divergence**: (anticodon %ID − catalytic %ID) per pair. A pair whose anticodon/tRNA-binding domain is far more diverged than its catalytic core is where the cross-recognition barrier lives; a pair whose divergence is uniform is less interesting. Report RARS1/RARS2's rank on this axis among all 17 pairs.

### I.3 Proteome null — appended domains ONLY, and only when borderline

Admissible **exclusively** for an appended/editing domain whose cyto/mito orthology is genuinely in question (e.g. is an appended module shared by descent or independently acquired). Method: sample N≈1000 random human proteins (or length-matched shuffles), build the domain-level alignment-score null, report an E-value for that appended block. **Never** apply to the catalytic core (homologs → trivially significant → not the question). Default: skip unless a specific appended domain is flagged borderline.

---

## PART II — Structural similarity (3D)

### II.1 All-vs-all comparison

**Primary tool: US-align** (current maintained TM-align implementation; Zhang lab, Nat Methods 2022). Obtain: `conda install -c bioconda usalign`, or compile `g++ -O3 -ffast-math -o USalign USalign.cpp` from github.com/pylelab/USalign. **Primary metric: TM-score** — length-normalized (size-independent, unlike RMSD), range 0–1, **TM-score ≥ 0.5 ⇒ same fold**.

**Symmetrization (required for a distance matrix).** TM-score is asymmetric — normalized by one chain's length. Use **average-length normalization** for a single symmetric value:

```
USalign modelA.pdb modelB.pdb -a T      # TM-score normalized by average of the two lengths (symmetric)
```

State this choice. (Equivalent alternative: run both directions and average the two directional TM-scores.) Length-mismatch between paralogs with different appended domains is exactly why the choice is material — and why the catalytic-only run below is the primary comparison.

**Cross-check / local signal: Foldseek** (`conda install -c bioconda foldseek`; van Kempen et al. 2023, Nat Biotechnol) in TM-align mode:

```
foldseek easy-search models/ models/ aln.m8 tmp --alignment-type 1   # 1 = TMalign; reports TM-score
```

For 37 structures an all-vs-all TM-align is trivially cheap, so Foldseek is **not** needed for speed — it is a cross-check that adds 3Di-based **LDDT** (local per-residue agreement) complementary to global TM-score. Prefer US-align TM-score as the primary quantitative value.

### II.2 pLDDT gating

AlphaFold pLDDT bands: **>90 very high, 70–90 confident, 50–70 low, <50 very low.** Before structural comparison, **mask residues with pLDDT < 70** (predominantly disordered linkers, termini, and low-confidence appended regions — e.g. EPRS1 global pLDDT 82.9 with 10.6% very-low; FARS2 10.0% very-low). Report **both raw and pLDDT-gated** TM-scores. If masking would fragment a domain, **down-weight** rather than delete. Report the fraction of each model masked (derivable from the per-band pLDDT % already in the roster).

### II.3 Run TWICE — full-length AND catalytic-only

- **(a) Full-length**, pLDDT-gated models.
- **(b) Catalytic-domain-only:** slice each model to `catalytic_span` (roster), save the sub-PDB, re-run US-align.

**Why catalytic-only is the primary comparison — the central pitfall:** global metrics are dominated by large appended-domain insertions. IARS1 (1262 aa), VARS1 (1264 aa), IARS2 (1012 aa), VARS2 (1063 aa), EPRS1 (1512 aa) carry big appended modules that either **drag down** full-length TM-score when the catalytic cores are actually superimposable, or **inflate** it when two proteins happen to share a large appended module. Catalytic-only extraction isolates the by-descent core from the appended-domain confound, so the numbers reflect the structural quantity of interest.

**Interface run (informative signal):** additionally extract the **anticodon-binding domain** (InterPro span) and compare it separately — this is where divergence is diagnostic of the mt-tRNA cross-recognition barrier. Report anticodon-domain TM-score and RMSD per pair alongside catalytic-domain values; the structural analogue of the I.2 relative-divergence axis.

### II.4 Class-blocked interpretation & dendrogram

- Build and read matrices/dendrograms **class-blocked**: a Class I block and a Class II block. Cross-class TM-scores sit near the random-fold baseline (~0.2–0.3) and must **never** be interpreted as similarity, ranked, or clustered together. EPRS1's Glu unit → Class I block; Pro unit → Class II block.
- **Distance = 1 − TM-score** (symmetrized, average-length-normalized). Hierarchical clustering, **average linkage (UPGMA)** — appropriate for a similarity-derived distance; state the linkage. One dendrogram per class block, for full-length and for catalytic-only.
- Same-specificity cyto/mito pairs are **expected** to be nearest neighbours within class (scaffolding). The informative outputs are the **branch lengths** (degree of divergence) and any pair whose cyto/mito distance deviates from the pack — read at the anticodon-domain level, not the catalytic level.

---

## Controls (explicit)

1. **Cross-class baseline (fold floor):** the Class I↔II TM-score distribution documents the "unrelated fold" floor (~0.2). Used **only** to justify class-blocking — never as a per-pair significance test.
2. **Same-compartment background:** cyto-vs-cyto and mito-vs-mito %ID and TM-score distributions within each class, to place each same-specificity pair (typical vs outlier).
3. **Catalytic-core baseline:** family catalytic-core %ID / TM-score distribution = the "expected by descent" reference against which anticodon/appended divergence is measured.
4. **Pipeline sanity (positive/negative):** self-vs-self (TM = 1.0, %ID = 100%) and a Class I vs Class II pair (near baseline) confirm the toolchain end-to-end.
5. **pLDDT gated vs ungated:** both reported; controls for low-confidence-region artifacts.
6. **MSA-method concordance:** MAFFT E-INS-i vs MUSCLE5 ensemble; localize divergence only on columns robust across both.

---

## Metrics to report (per gene / per pair, with cell-line-agnostic structural context)

- Pairwise **%ID matrices** — full-length AND catalytic-only, split per domain (catalytic / anticodon / appended-editing), with coverage.
- Per same-specificity pair: catalytic %ID, anticodon %ID, appended %ID; **relative divergence = anticodon %ID − catalytic %ID**; percentile vs same-compartment background; RARS1/RARS2 rank among the 17 pairs.
- **TM-score matrices** — full-length (pLDDT-gated) AND catalytic-only AND anticodon-domain-only; symmetrized (average-length-normalized).
- **RMSD** over aligned core, aligned length, and coverage — per domain.
- **Class-blocked dendrograms** (Class I, Class II) from 1 − TM distance, full-length and catalytic-only.
- **pLDDT summary** per model + fraction masked per domain.
- **Column-confidence** (MUSCLE5 dispersion) for anticodon-region columns.

---

## Method-assumption flags (where this family violates a method's assumptions)

- **MAFFT E-INS-i assumes conserved-motif ORDER is shared by all sequences.** EPRS1 (fusion; WHEP-linker reordering) and any appended domain present in only one paralog violate this → EPRS1 must be split before alignment; appended-domain MSA columns are non-orthologous and must not be over-interpreted.
- **Apo monomer models — no bound tRNA/ligand.** "Interface" here = structural proximity of the annotated anticodon-binding domain, not an experimentally defined tRNA contact. Anticodon-domain divergence is a **proxy** for the cross-recognition barrier, not a measurement of it. Domain boundaries and any induced-fit rearrangement on tRNA binding are not captured.
- **TM-score asymmetry** → must symmetrize; the choice of normalization is material precisely for the different-length paralogs (appended domains), which is a second reason the catalytic-only run is primary.
- **Cross-class TM-scores are not zero but ~random baseline** → never rank or cluster across Class I/II.
- **%ID is alignment-dependent**, and divergent anticodon regions are where aligners are least certain → report anticodon %ID with column confidence, not as a bare point estimate.
- **Foldseek 3Di is tuned for fast/sensitive search**, not for the most accurate pairwise superposition of a 37-structure set → use it as a cross-check (LDDT, 3Di), keep US-align TM-score as the primary quantitative metric.
- **Interpretive floor (restate):** none of these similarity numbers, however high, supports compensation. They establish structural plausibility and localize divergence; buffering must be tested downstream.

---

## Referenced sources (verified via PubMed, DOIs confirmed)

Primary method papers grounding the tool choices above. Retrieved and DOI-verified through the PubMed connector; complementary web-search hits (MAFFT algorithm manual pages, MUSCLE5/Foldseek/US-align homepages and Nature records) corroborate parameters and availability.

- **MAFFT v7** — Katoh K, Standley DM. "MAFFT multiple sequence alignment software version 7: improvements in performance and usability." *Mol Biol Evol* 2013. doi:10.1093/molbev/mst010 (PMID 23329690). *E-INS-i strategy (`--genafpair`), generalized affine gap cost for conserved motifs embedded in long unalignable regions; MAFFT ver.7 algorithm manual (mafft.cbrc.jp) documents the E-INS-i vs L-INS-i vs G-INS-i decision.*
- **MUSCLE5** — Edgar RC. "Muscle5: High-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny." *Nat Commun* 2022. doi:10.1038/s41467-022-34630-w (PMID 36379955). *Stratified alignment ensembles + column dispersion for alignment-uncertainty cross-check.*
- **TM-align / TM-score** — Zhang Y, Skolnick J. "TM-align: a protein structure alignment algorithm based on the TM-score." *Nucleic Acids Res* 2005. doi:10.1093/nar/gki524 (PMID 15849316). *Length-normalized TM-score, size-independent, TM≥0.5 ⇒ same fold.*
- **US-align** — Zhang C, Shine M, Pyle AM, Zhang Y. "US-align: universal structure alignments of proteins, nucleic acids, and macromolecular complexes." *Nat Methods* 2022. doi:10.1038/s41592-022-01585-1 (PMID 36038728). *Maintained TM-align implementation; `-a T` average-length symmetrization.*
- **Foldseek** — van Kempen M, Kim SS, Tumescheit C, Mirdita M, Lee J, Gilchrist CLM, Söding J, Steinegger M. "Fast and accurate protein structure search with Foldseek." *Nat Biotechnol* 2023. doi:10.1038/s41587-023-01773-0 (PMID 37156916). *3Di structural alphabet; `--alignment-type 1` TM-align mode with local LDDT.*

*Domain / structure input provenance:* InterPro (domain spans), AlphaFold Protein Structure Database v6 (apo monomer models, `AF-<UniProt>-F1`), UniProt (sequences) — identifiers already resolved in the project roster CSV.
