# Method Memo — Part III(b): tRNA-binding / anticodon-recognition INTERFACE comparison

**Scope:** cyto/mito aaRS pairs (17 same-specificity pairs; primary RARS1/RARS2). Inputs: apo AlphaFold DB v6 monomers only (no bound tRNA), InterPro domain ranges, master roster. Dry-lab/computational only.

**One-line recommendation:** Localize each enzyme's tRNA-binding face by **structurally transferring contact residues from a class- and specificity-matched aaRS·tRNA co-crystal onto the apo monomer** (TM-align superposition → 4–5 Å contact set, cross-checked against the InterPro anticodon-binding-domain annotation), then compare cyto vs mito partner across three axes — **(i) identity-element/anticodon recognition** (which enzyme residues read which tRNA nucleotides, cyto vs mt), **(ii) interface-restricted structural similarity** (domain-split US-align/TM-align + interface-Cα RMSD), and **(iii) electrostatic-surface complementarity** of the binding face (PDB2PQR→APBS→PIPSA Hodgkin index) — always **interpreting the interface metric RELATIVE to the catalytic-core metric for the same pair**, because high core similarity is expected by descent and is not evidence of compensation.

---

## 0. Interpretive frame (READ FIRST — governs every metric below)

Same-specificity cyto/mito enzymes are homologs; their **catalytic cores are conserved by descent regardless of whether compensation occurs**. Therefore:

- **Never report "interface is similar" as standalone support for compensation.** The scientific quantity is the **CONTRAST**: divergence at the tRNA-binding/anticodon interface *relative to* the (baseline-conserved) catalytic core, within the same pair. Every interface number is reported paired with the core number for that pair (Δ = core_similarity − interface_similarity). A pair with conserved core **and** conserved interface is "not obviously blocked at the recognition surface"; a pair with conserved core **but** divergent interface is "recognition-remodeled → cross-charging less plausible."
- **The actual barrier to compensation is cross-recognition of a non-canonical substrate.** mt-tRNAs are structurally aberrant — shortened or absent D-/T-arms, unusual anticodon-loop context, minimal or bizarre secondary structure — so the real question is whether the **cytosolic** enzyme's recognition surface (evolved for a canonical tRNA) is compatible with the **mitochondrial** tRNA. This is why the interface, not the core, is the highest-value target.
- Do **not** test "does within-family similarity beat proteome-random." Homologs are trivially detectable; that E-value is not the scientific quantity and must not appear as a result.

---

## 1. Localizing the tRNA-binding face on an apo monomer (template transfer)

No human cytosolic ArgRS·tRNA or human mt-aaRS·tRNA co-crystal exists for most specificities, so the binding face is inferred by transferring contacts from the closest available aaRS·tRNA complex.

**Procedure (per enzyme, cyto and mito independently):**

1. **Select a representative co-crystal template** for the enzyme's specificity, preferring (in order): same specificity + eukaryotic → same specificity + bacterial/archaeal → nearest same-*class* enzyme with a tRNA complex. Match must be same class (Class I Rossmann vs Class II antiparallel-β folds are **unrelated** — never transfer across class). Confirmed starter templates (verified present in PDB via live search; the implementer selects the final template by structural homology to the human enzyme):

   | Specificity | Class | Representative aaRS·tRNA complex (PDB) | Note |
   |---|---|---|---|
   | **Arg (RARS1/RARS2)** | I | **1F7V, 1F7U** (*S. cerevisiae* ArgRS·tRNA^Arg) | primary pair; also 5YYN/5YYM (*E. coli* ArgRS·tRNA) |
   | Gln | I | 1GTR / 1EUQ (*E. coli* GlnRS·tRNA^Gln) | |
   | Glu | I | 1N78 / 1N77 (*T. thermophilus* GluRS·tRNA^Glu) | |
   | Val / Ile / Leu | I | 1GAX/1IVS (Val), 1FFY (Ile), 2BYT (Leu) | class Ia editing enzymes |
   | Tyr | I(c) | 1H3E / 2DLC | |
   | Asp | II | 1ASY, 1ASZ (yeast AspRS·tRNA^Asp) | canonical class II reference |
   | Thr | II | 1QF6 (*E. coli* ThrRS·tRNA^Thr) | |
   | Ser | II | 1SER (*T. thermophilus* SerRS·tRNA^Ser) | anticodon-independent recognition |
   | Phe | II | 1EIY / 3L4G (PheRS·tRNA^Phe) | cyto is (αβ)₂; see §6 |
   | His / Gly / Lys / Ala / Asn / Pro | II | 4RDX (His), 2ZXF (region), 3A32 (Ala-domain) — select by homology | some human co-crystals partial |

   *(Template IDs are starting points; the implementer records the exact PDB chosen per enzyme and its resolution.)*

2. **Superpose** the apo AF monomer onto the **protein chain** of the complex with **TM-align** (sequence-independent Cα alignment). Record the global **TM-score and RMSD** of this superposition — this quantifies **template transferability**; a low TM-score (< ~0.5) flags that the transferred interface is unreliable for that enzyme.

3. **Define contact residues in the complex:** any protein residue with a heavy atom within **4.0 Å** (core contacts) and, separately, **5.0 Å** (extended shell) of any tRNA heavy atom. **Split the contact set** into: **anticodon contacts** (within cutoff of anticodon nucleotides 34–36), **acceptor-stem / 3′-CCA contacts**, and **body/backbone contacts** — the anticodon subset is the recognition-specificity signal, the acceptor subset is largely catalytic-proximal.

4. **Transfer contact labels** to the apo monomer through the structural-alignment correspondence (complex residue → aligned apo residue). This yields a per-enzyme **interface residue set** (with subsets) on the apo coordinates.

5. **Cross-check against the InterPro anticodon-binding-domain range** already in the roster: transferred anticodon-contact residues should fall predominantly inside the annotated anticodon-binding domain. Discordance flags either a mis-transfer or a genuinely relocated domain (report it, don't silently drop).

**Deliverable of §1:** per enzyme, an interface residue list (anticodon / acceptor / body subsets) on apo coordinates, the template used, and the transfer TM-score/RMSD.

---

## 2. Identity-element / anticodon-recognition analysis

**Goal:** tabulate which tRNA identity nucleotides each enzyme reads and whether cyto vs mt substrates present the same elements — the direct read-out of the cross-recognition barrier.

- **Enzyme side (which residues read the identity elements):** from the transferred anticodon/discriminator contacts (§1), list the enzyme residues contacting each known identity position. For **Arg**, the major identity elements are **A20** (outside corner of the L) and **C35** (middle anticodon base), with the discriminator A73/C35 hierarchy; the A20-reading residues are in the class-I-appended N-terminal domain (invariant Tyr/Asn in A20-recognizing ArgRSs). Report cyto (RARS1) vs mt (RARS2) conservation at these reading positions specifically.
- **tRNA side (what the substrate presents):** obtain **cytosolic** human tRNA identity elements from the literature / gtRNAdb, and **mitochondrial** tRNA sequences + secondary structures from **Mamit-tRNA** (mammalian mt-tRNA primary/secondary structure DB) and MODOMICS/gtRNAdb-mito. For each pair, build an **identity-element compatibility table**: does the mt-tRNA carry the nucleotide the cyto enzyme's reading residues expect at each identity position? Note where mt-tRNA structural aberrations (e.g. missing D-arm removing a tertiary contact) delete an identity determinant entirely.
- Metazoan **mt-tRNA^Arg identity elements are known to be relaxed/shifted relative to canonical tRNA^Arg** (literature) — capture this as a per-position mismatch count.

**This is a documentary/annotation analysis, not a folding calculation** — its output is a table, not a score, and it is the plain-language backbone of the per-pair verdict.

---

## 3. Interface-restricted structural comparison (cyto vs mito)

Global fold similarity is uninformative (homologs). Restrict to the recognition apparatus.

- **Domain-split alignment:** extract the **anticodon-binding domain** (InterPro range) from each apo monomer and align cyto-domain vs mito-domain with **US-align** (or TM-align) in monomer mode. Report **domain TM-score** (normalized by the shorter domain) and domain RMSD. US-align is preferred because it handles the split-domain/complex cases uniformly and reports consistent TM-scores.
- **Interface-Cα RMSD:** after superposing the full catalytic domains of the pair, compute Cα RMSD **restricted to the transferred interface residue set** (anticodon subset separately from acceptor subset). This localizes divergence to the recognition surface.
- **Per-residue displacement map:** report Cα displacement at each interface position (cyto vs mito) to pinpoint *where* the surface diverges (loop insertions/deletions, repositioned recognition helices). mt-aaRS frequently carry truncated/altered appended domains — flag interface positions absent in one partner.
- **Always paired with the catalytic-core control:** repeat TM-score/RMSD on the **catalytic domain core** (InterPro catalytic range, excluding interface residues) for the same pair. Report **Δ(core − interface)**; the sign and magnitude of Δ is the interpretable signal (§0).

---

## 4. Electrostatic-surface comparison of the tRNA-binding face

The tRNA backbone is **polyanionic**, so the biophysically relevant property is the **positive electrostatic potential** presented across the binding face. Compare cyto vs mito surfaces quantitatively.

**Pipeline (open-source, scriptable, no web dependency):**

1. **Protonation & parameterization — PDB2PQR** (Jurrus et al. 2018; server upgrade Wang et al. NAR 2024): convert each apo monomer to a PQR, assign the **PARSE** charge/radius set (standard for continuum electrostatics; AMBER/CHARMM as sensitivity check), add hydrogens and optimize the H-bond network, and assign titration states with **PROPKA at pH 7.4** (mitochondrial matrix pH ≈ 7.8–8.0 — run **pH 7.4 and pH 8.0** as a sensitivity pair, since matrix is more alkaline than cytosol and this can shift surface charge). Use identical settings for both partners.
2. **Solve Poisson-Boltzmann — APBS** (Baker et al. 2001; Jurrus et al. 2018): **nonlinear** PB; solute dielectric **ε = 2–4** (report which; 2 is conventional, 4 softens buried-charge artifacts on predicted models), solvent **ε = 78.5**, temperature **310 K**, **150 mM** 1:1 mobile ion (Na⁺/Cl⁻, radius 2.0 Å) for physiological ionic strength; `mg-auto` focusing, grid spacing ≤ 0.5 Å over the interface, coarse/fine dimensions sized to the molecule. Both partners on the **same grid geometry** so potentials are directly comparable.
3. **Quantitative surface comparison — PIPSA / webPIPSA** (Wade group; Richter et al. NAR 2008): compute the **Hodgkin similarity index (SI)** and the electrostatic similarity distance between the two APBS potentials over a **skin region restricted to the tRNA-binding face** (mask by the §1 interface residues + a solvent shell), after aligning the two structures. Report SI (1 = identical, 0 = orthogonal, <0 = anticorrelated) and generate a **difference map** (Δφ = φ_cyto − φ_mito) to localize where positive potential is gained/lost.
4. **Summary scalars per enzyme:** net charge of the binding face, fraction of the interface skin with φ > +1 kT/e (positive-coverage), and dipole orientation of the binding cleft. The compensation-relevant read-out is whether **both** partners present a **complementary basic surface** over the anticodon/backbone-contacting region.

**Alternative / cross-check:** AESOP (Python, wraps PDB2PQR+APBS) for scripted ESI matrices if webPIPSA throughput is limiting.

---

## 5. Orthogonal test (HIGH VALUE) — co-fold the cross-pairing directly

Because the core question is whether a **cytosolic enzyme can engage a non-canonical mt-tRNA**, the most direct in-silico probe is to **generate the complex de novo** rather than only compare apo surfaces. This is complementary to §1–4 (it does not use the provided apo monomers; it builds new models) and is explicitly flagged lower-confidence.

- **Tools:** **Boltz-2** (open, Apache-2.0; `boltz` skill available here) or **Chai-1** (`chai1` skill available) for protein+RNA co-folding; **AlphaFold 3** (Abramson et al., *Nature* 2024, 630:493–500) via its server where license permits. All predict protein–nucleic-acid complexes with substantially higher accuracy than earlier specialized predictors.
- **Design:** for each pair, co-fold (a) cyto enzyme + **cognate cytosolic** tRNA [positive control], (b) cyto enzyme + **cognate mt-tRNA** [the compensation test], (c) mt enzyme + cognate mt-tRNA [reference], (d) mt enzyme + cytosolic tRNA. Read **ipTM / interface-PAE over the anticodon and acceptor contacts** and tRNA pLDDT.
- **Interpretation:** a cyto enzyme that models the mt-tRNA complex with interface-PAE comparable to its own cognate complex → recognition plausibly compatible; sharply worse → recognition barrier. **Caveat (state prominently):** protein–RNA complex prediction remains the least reliable modality, and **non-canonical mt-tRNAs are exactly the hard case** — the PDB holds very few, mostly canonical, tRNA structures, so predicted mt-tRNA geometry and its interface are low-confidence. Use co-folding as **corroborating evidence, ranked below** the template-transfer + electrostatics core, never as the sole basis for a verdict.

---

## 6. Family exceptions (apply explicitly)

- **GARS1 / KARS1 — dual-localized single genes:** no separate mt paralog → **no cyto/mito interface comparison; mark N/A.** (Their compensation question is intrinsic, not cross-paralog.)
- **QARS1 — no mt partner:** mitochondria charge Gln-tRNA by **GatCAB transamidation**, not a mt-GlnRS → no pair to compare; note the transamidation route as the biological answer to "how mt-Gln-tRNA is made."
- **EPRS1 — cytosolic Glu-Pro fusion (two catalytic units):** compare the **ERS unit vs EARS2** and the **PRS unit vs PARS2** as two separate interface comparisons; do not treat the fusion as one enzyme.
- **FARSA(α,cat)+FARSB(β) vs monomeric FARS2:** cytosolic PheRS is an (αβ)₂ heterotetramer; the **anticodon-binding function sits on the β-subunit (FARSB)**, while catalysis is on FARSA. Compare the **subunit that bears the anticodon-binding domain** to FARS2, and caveat that oligomeric-assembly context (absent in the apo monomer) shapes the real cyto interface.
- Any enzyme whose transfer TM-score (§1.2) is low, or whose interface residues fall largely in **low-pLDDT** regions, is reported as **"interface not confidently localizable"** rather than given a spurious number.

---

## 7. Controls (required)

1. **Catalytic-core paired reference (primary control):** every interface metric reported alongside the same metric on the catalytic core of the same pair (Δ core−interface). Operationalizes §0 — the core is the "expected-conserved" internal baseline.
2. **Different-specificity, same-class negative reference:** compute the interface metrics between RARS1 and a **non-Arg Class I** enzyme (e.g. a Class I enzyme with a genuinely different anticodon-binding domain) to calibrate what a *bona fide* divergent recognition surface looks like on these scales.
3. **Self-similarity ceiling (noise floor):** two independent AF models / two PDB co-crystals of the **same** enzyme through the full pipeline → establishes the TM-score, interface-RMSD, and electrostatic-SI values that mean "identical," so real cyto–mito differences are read against instrument noise.
4. **Electrostatic null:** SI of randomly chosen equal-area surface patches (not the binding face) → null distribution for the Hodgkin index.
5. **Co-folding controls:** cognate positive (§5a) and a known non-charging cross-pair negative.

---

## 8. Metrics to report (per pair)

- Template transferability: TM-score + RMSD of apo→complex superposition, per enzyme; template PDB ID + resolution.
- Interface residue-set size and anticodon/acceptor/body split; % overlap with InterPro anticodon-binding-domain range.
- **Sequence:** % identity and % similarity over the interface set vs over the catalytic core (paired; Δ).
- **Structure:** anticodon-domain TM-score (domain-split); interface-Cα RMSD (anticodon subset, acceptor subset); catalytic-core TM-score/RMSD; **Δ(core−interface)**; per-residue displacement map.
- **Identity elements:** compatibility table (per identity position: nucleotide expected by cyto enzyme vs presented by mt-tRNA; enzyme reading-residue conservation cyto vs mt; mismatch count).
- **Electrostatics:** PIPSA Hodgkin SI over the binding-face skin; net face charge and positive-coverage fraction per enzyme; difference-map summary (where positive potential is lost/gained); pH 7.4 vs 8.0 sensitivity.
- **AF confidence at the measured surface:** mean/min pLDDT over interface residues per enzyme (comparisons down-weighted where low).
- **Co-folding (if run):** ipTM, interface-PAE, tRNA pLDDT for cross vs cognate complexes.
- **Per-pair plain-language verdict** (§9).

---

## 9. Synthesis into a per-pair verdict

For each pair, classify on the **contrast** (not raw similarity):

- **"Recognition surface conserved — compensation not excluded at the interface"** — core conserved (expected) AND interface similarity high (small Δ), identity-element reading residues conserved, complementary basic electrostatic face in both, interface in confident pLDDT. *Still not proof of compensation — states only that the structural barrier is low; hand off to downstream buffering tests.*
- **"Recognition surface remodeled — cross-charging structurally implausible"** — core conserved but interface diverged (large Δ), identity-reading residues substituted, electrostatic face differs (low/negative SI, positive potential lost), and/or mt-tRNA deletes the identity element the cyto enzyme reads.
- **"Indeterminate"** — low transfer TM-score, low-pLDDT interface, or an exception (§6) that precludes a clean comparison.

The verdict sentence must explicitly say **similarity is scaffolding, not support** — e.g. *"RARS1 and RARS2 share the expected conserved Class-I catalytic core; the informative finding is [conserved / remodeled] anticodon recognition, and mt-tRNA^Arg [does / does not] retain the A20/C35 elements RARS1 reads — so cytosolic compensation for RARS2 loss is [structurally plausible but unproven / structurally unlikely] and must be adjudicated by the downstream buffering analysis."*

---

## 10. Caveats (state in the write-up)

- **Apo-monomer inference:** interface is transferred from a template, not observed; induced-fit conformational change on tRNA binding is not captured; mobile appended/editing domains may be mispositioned in the apo model.
- **AlphaFold confidence:** recognition loops and appended domains are often the lowest-pLDDT regions; electrostatics and RMSD on low-confidence side chains are unreliable — weight by per-residue pLDDT and report it.
- **mt-tRNA divergence (central caveat):** co-crystal templates carry **canonical** tRNAs, so the transferred interface reflects canonical-substrate contacts. mt-tRNAs are non-canonical (truncated/absent arms, aberrant anticodon-loop context); the mt-enzyme's true interface with its real substrate may be **remodeled in ways template transfer cannot see.** State that §1–4 localize the *canonical* binding face and that §2 (identity-element table) and §5 (co-folding) are what probe the non-canonical reality.
- **Class-blocked reading:** Class I and II folds are unrelated — all structural comparison is within-pair (same specificity) or within-class (controls); never cross-class.
- **Electrostatics on predicted models:** protonation and rotamer assignment are model-dependent; use one protocol for both partners and interpret **relative** differences (SI, difference maps), not absolute potentials.
- **Co-folding reliability:** protein–RNA is the least-reliable prediction modality and mt-tRNA is the hard case — corroborating only.

---

## Tool inventory (obtain / install)

| Tool | Purpose | Obtain | Key parameters |
|---|---|---|---|
| **US-align** | domain-split & interface structural alignment (proteins + NA + complexes) | binary from zhanggroup.org/US-align (C++, compile once) | monomer mode for domain-split; TM-score normalized by shorter chain |
| **TM-align** | pairwise apo→complex superposition, core vs interface RMSD | zhanggroup.org/TM-align | `-a` avg-length norm; record rotation matrix for contact transfer |
| **PDB2PQR** | protonation, charge/radius assignment | `pip install pdb2pqr` (v3.x) | `--ff=PARSE --with-ph=7.4 --titration-state-method=propka`; repeat pH 8.0 |
| **APBS** | Poisson-Boltzmann electrostatics | github.com/Electrostatics/apbs releases (binary) | nonlinear PB (`npbe`), `mg-auto`, ε_solute 2(–4), ε_solvent 78.5, 310 K, 150 mM 1:1 ions, grid ≤0.5 Å |
| **PIPSA / webPIPSA** | quantitative electrostatic-surface similarity (Hodgkin SI, difference maps) | pipsa.h-its.org (local PIPSA) or webPIPSA server | skin masked to interface residues; both structures pre-aligned |
| **AESOP** (optional) | scripted ESI matrices wrapping PDB2PQR+APBS | `pip install aesop` | cross-check to PIPSA |
| **Boltz-2** / **Chai-1** (optional §5) | protein–tRNA co-folding (orthogonal cross-recognition test) | `boltz` / `chai1` skills (GPU) | read ipTM + interface-PAE; treat as corroborating only |
| **Biotite / Biopython + freesasa** | contact detection (4/5 Å), interface masking, per-residue displacement | `pip install biotite biopython freesasa` | heavy-atom distance cutoffs; anticodon 34–36 subset |
| **Mamit-tRNA / gtRNAdb / MODOMICS** | mt-tRNA sequences & secondary structures for identity-element table | web DBs (§2) | mammalian mt-tRNA structures |

## Key references (grounding)

- ArgRS identity elements A20 + C35, structural/mutational — Shimada/Yokoyama, *PNAS* 2001 (DOI 10.1073/pnas.231267998; PMID 11698642).
- Metazoan mt-tRNA^Arg relaxed identity elements — PMID 25603118.
- mt-LeuRS suppresses **non-cognate** pathogenic mt-tRNA mutations (cross-recognition/buffering precedent) — *EMBO Mol Med* 2014, DOI 10.1002/emmm.201303202 (PMID 24413189); companion C-terminal-domain rescue DOI 10.1002/emmm.201303198.
- mt-HisRS overexpression rescues a deafness mt-tRNA mutation — *JBC* 2019, DOI 10.1074/jbc.RA119.010998 (PMID 31819004).
- Mamit-tRNA database — Pütz et al., *RNA* 2007 (DOI 10.1261/rna.588407; PMID 17585048).
- US-align — Zhang C. et al., *Nature Methods* 2022 (PMID 36038728).
- PDB2PQR — Dolinsky et al. *NAR* 2007; Jurrus et al. *Protein Sci* 2018; server upgrade *NAR* 2024 (W294–W298).
- APBS — Baker et al. *PNAS* 2001; Jurrus et al. *Protein Sci* 2018.
- webPIPSA (Hodgkin similarity index) — Richter et al., *NAR* 2008 (W276; PMID 18420653).
- AlphaFold 3 protein–nucleic-acid complexes — Abramson et al., *Nature* 2024, 630:493–500 (DOI 10.1038/s41586-024-07487-w); post-AF3 protein–RNA structure-prediction context — Hennig, *ChemBioChem* 2025, "Structural Biology of RNA and Protein-RNA Complexes after AlphaFold3" (DOI 10.1002/cbic.202401047). The mt-tRNA-specific low-confidence point is our own reasoning (few, mostly canonical, tRNA structures in the PDB), not a claim sourced from that review's text.

*Sources: PubMed and PDB via connectors; tool specifics via web search. Cite PubMed with article DOIs (listed above).*
