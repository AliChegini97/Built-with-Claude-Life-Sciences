# Cytosolic vs mitochondrial aminoacyl-tRNA synthetases — a similarity analysis

Computational structural-genomics investigation of whether human **cytosolic** aminoacyl-tRNA synthetases (aaRS) could scaffold the function of their **mitochondrial** paralogs. Primary case: **RARS1** (cytosolic) / **RARS2** (mitochondrial), motivated by RARS2-related disease in AML cell lines. Dry-lab / in-silico only.

> **Interpretive frame — similarity is not compensation.** Every cytosolic/mitochondrial same-specificity pair is a pair of **homologs**: they descend from a common ancestral synthetase and share a catalytic core *by descent*. A conserved active site is therefore the **expected baseline** — it is scaffolding, never evidence that one enzyme can cover for the other. High similarity establishes only that a cytosolic enzyme *retains the machinery* to do the chemistry; it is a necessary precondition, not a demonstration. The two genuinely informative signals are (1) **where and how much** a pair diverges — especially at the tRNA-recognition surface relative to its conserved core — and (2) the **direct functional buffering test** (Part IV).

## Headline result

**The hypothesis that cytosolic RARS1 buffers loss of mitochondrial RARS2 is not supported at the population level.**

| Evidence | RARS1 / RARS2 | Reading |
|---|---|---|
| Catalytic-residue identity (III-a) | **100%** (constellation RMSD 1.0 Å) | Conserved core — expected scaffolding, *not* compensation |
| Catalytic-domain TM (II) | **0.85** | Same fold, high conservation — scaffolding |
| Interface remodeling Δ = core−interface (III-b) | 0.21 (4th-lowest of 16) | Recognition surface *more* conserved than most pairs |
| Predicted localization (IV-a) | Cytosolic (mito-prob 0.12) | No import route evidenced |
| **DepMap buffering, myeloid (IV-b)** | **ρ = +0.10, p = 0.53** | **No buffering** in the biologically relevant lines |
| DepMap buffering, AML | ρ = +0.06, p = 0.76 | No buffering |
| Pairs FDR-significant (myeloid/AML) | **0 of 17** | Family-wide null |

The molecular similarity is real and high, but because these are homologs it is expected scaffolding. The one analysis that tests compensation directly — the DepMap buffering test — is negative. A small positive pan-cancer correlation exists but collapses to null once global mitochondrial-dependency structure and RARS2's own expression are controlled (confounding, not buffering). Caveats: a population-level null does not exclude line-specific or conditional compensation, and a correlation would have been correlational rather than causal. The direct wet-lab test is out of scope.

## Start here
- **[`aars_similarity_report.html`](report/aars_similarity_report.html)** — the full self-contained report (all four Parts synthesized, figures embedded). Open in a browser.
- **[`aars_AUDIT_TRAIL.md`](aars_AUDIT_TRAIL.md)** — full provenance chain + artifact manifest.
- **[`data/aars_master_results.csv`](data/aars_master_results.csv)** — every metric, every pair (21 pairs × 39 columns).

## The study, by Part
| Part | Question | Directory |
|---|---|---|
| **I** | Sequence similarity — how much do pairs diverge, and where? | [`parts/part1_sequence/`](parts/part1_sequence/) |
| **II** | Structural similarity (TM-align, class-blocked) | [`parts/part2_structure/`](parts/part2_structure/) |
| **III(a)** | Catalytic active-site conservation | [`parts/part3a_active_site/`](parts/part3a_active_site/) |
| **III(b)** | tRNA-binding interface (template-transfer, electrostatics) | [`parts/part3b_interface/`](parts/part3b_interface/) |
| **IV** | Compensation: localization + DepMap buffering test | [`parts/part4_compensation/`](parts/part4_compensation/) |

## Method provenance (design separated from execution)
The analytical choices were fixed **before** results were seen: four independent research memos → one locked method specification with an explicit statistical-assumptions register → per-Part implementation → synthesis. This makes every method choice auditable independently of its result.
- [`methods/aars_METHOD_SPECIFICATION.md`](methods/aars_METHOD_SPECIFICATION.md) — one locked method per Part + assumptions register.
- [`methods/aars_method_params.json`](methods/aars_method_params.json) — machine-readable locked parameters.
- [`methods/research_memos/`](methods/research_memos/) — the four Phase-2 method-research memos.

## Repository layout
```
aars_similarity_report.html          ← primary deliverable (in report/)
aars_AUDIT_TRAIL.md                  ← provenance manifest
data/            master roster, master results, per-domain identity, %ID matrices
sequences/       canonical FASTA (all / cytosolic / mitochondrial)
methods/         locked method spec + params + research memos
parts/           per-Part tables, figures, and results memos (I, II, IIIa, IIIb, IV)
depmap_inputs/   provenance + replication-constraint notes (large data subsets git-ignored; see its README)
build_report.py  ← reproduces the HTML report from the artifacts
```

## Guardrails applied throughout
1. **Similarity ≠ compensation** — conserved machinery reported as scaffolding, never as compensation evidence.
2. **Contrast is the signal** — Δ = (core similarity) − (interface similarity); positive Δ = core conserved, recognition surface remodeled.
3. **Class-blocked** — Class I (Rossmann) and Class II (antiparallel-β) never compared/ranked across their unrelated folds.
4. **AlphaFold confidence flagged** — pLDDT < 70 masked/flagged; the apo-monomer / template-transfer limitation is stated for the interface analysis.

An independent guardrail-compliance audit passed on all four.

## Data & tools
- **Sequences/annotation:** UniProt (reviewed, human), InterPro/Pfam; GRCh38; HGNC-approved symbols.
- **Structures:** AlphaFold DB v6 monomer models + per-residue pLDDT.
- **Dependency/expression:** DepMap Public 24Q4 (Chronos gene-effect); expression from a later DepMap release (documented). Sanger Project Score (2018/2019 freeze) for a qualitative concordance note only.
- **tRNA-complex templates:** PDB aaRS·tRNA co-crystals (Arg: 1F7V).
- **Tools:** MAFFT, Biopython, tmtools (TM-align), biotite, PDB2PQR + APBS, scipy.

## License & data use
Code and analysis text in this repository: **MIT** (see `LICENSE`). Derived DepMap/Sanger data subsets are **not committed**; regenerate from the public releases per [`depmap_inputs/README.md`](depmap_inputs/README.md). DepMap and Sanger Project Score are released under CC BY 4.0 by the Broad and Wellcome Sanger Institutes respectively — cite the original releases.

## Not clinical guidance
This is a research analysis of cell-line dependency data. It does not describe patient outcomes and is not a basis for any clinical or therapeutic decision.

_Generated 2026-07-13._
