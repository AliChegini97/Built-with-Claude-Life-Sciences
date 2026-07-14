# aaRS Cytosolic/Mitochondrial Similarity Study — Audit Trail & Artifact Manifest

_Computational structural-genomics investigation of whether cytosolic aminoacyl-tRNA synthetases could scaffold the function of their mitochondrial paralogs. Primary pair: RARS1 (cytosolic) / RARS2 (mitochondrial). Dry-lab / in-silico only. Generated 2026-07-13._

## Provenance chain (how the study was built)

This study was executed in six phases with a deliberate **separation of method design from method execution**, so that analytical choices are auditable independently of their results:

1. **Foundation** — roster of 37 human aaRS assembled and verified against UniProt; 17 same-specificity cyto/mito pairs identified (4 exceptions handled explicitly); AlphaFold v6 models + pLDDT retrieved; InterPro domain architecture mapped.
2. **Research (4 parallel tracks)** — independent literature/method research produced a method memo per analytical Part. These memos are the *reasoning* behind every method choice and are preserved verbatim below.
3. **Moderator method specification** — one locked method per Part was synthesized from the memos into `aars_METHOD_SPECIFICATION.md` + machine-readable `aars_method_params.json`, with an explicit statistical-assumptions register. (v2 corrected a Δ-sign inconsistency uniformly to Δ = core − interface.)
4. **Implementation — Parts I, II, IV** and **5. Part III(a)/(b)** — each Part executed the locked method exactly (real computation, no placeholders), producing tables + figures + a per-Part results memo.
6. **Synthesis** — all four Parts joined into `aars_master_results.csv` and the self-contained `aars_similarity_report.html`; an independent guardrail-compliance audit was run (PASS on all four guardrails).

## Interpretive guardrails (binding throughout)

1. **Similarity ≠ compensation.** Same-specificity cyto/mito pairs are homologs; a conserved catalytic core is expected by descent and reported as *scaffolding*, never as compensation evidence.
2. **Contrast is the signal.** Δ = (core similarity) − (interface similarity); positive Δ = core conserved but recognition surface remodeled (the informative case).
3. **Class-blocked.** Class I (Rossmann) and Class II (antiparallel-β) have unrelated folds and are never compared/ranked across classes.
4. **Flag AlphaFold low-confidence** (pLDDT < 70), and state the apo-monomer / template-transfer limitation for the interface analysis.

## Headline result

RARS1 retains the full machinery to charge tRNA^Arg (catalytic-domain TM 0.85; 100% active-site-residue identity — scaffolding, expected by descent). Its tRNA-recognition surface is *more* conserved than most pairs (4th-lowest interface remodeling of 16). RARS1 is predicted firmly cytosolic. The **direct functional test — DepMap 24Q4 buffering — is NULL** in myeloid (ρ = +0.10, p = 0.53) and AML (ρ = +0.06, p = 0.76) lines; the only positive signal (pan-cancer ρ = +0.16) is confounded and collapses to null under control. **No pair shows FDR-significant buffering in myeloid/AML.** → The hypothesis that cytosolic RARS1 buffers loss of mitochondrial RARS2 is **not supported at the population level** (caveats: line-specific compensation not excluded; a correlation would have been correlational not causal).

## Artifact manifest (version IDs)

### Primary deliverables
| File | Version ID | Description |
|---|---|---|
| `aars_similarity_report.html` | `94acb85b-c9b0-4065-bf4c-b40c07864cc9` | Self-contained HTML report (all 4 Parts synthesized, figures embedded) |
| `aars_master_results.csv` | `70fee28e-d871-4ce7-9af4-ceb9e56687a3` | Unified per-pair results table joining all 4 Parts (21 pairs × 39 cols) |
| `aars_master_roster.csv` | `2df08f4a-9f5e-4b32-a331-ce370551b6fa` | 37-enzyme roster: HGNC, UniProt, AlphaFold ID, class, pLDDT, catalytic span, specificity partner, exception flags |

### Method audit trail (design layer)
| File | Version ID | Description |
|---|---|---|
| `aars_METHOD_SPECIFICATION.md` | `f5b088c2-fb47-4dd9-be5a-8355776905dc` | Locked method spec, one per Part + assumptions register (v2) |
| `aars_method_params.json` | `5369de03-2ba5-4894-b6bf-cb11b9f541f7` | Machine-readable locked parameters (v2) |
| `memo_partI_II_seqstruct.md` | `092ac592-132e-4d6e-a247-d68b879316e1` | Research memo: sequence + structure methods |
| `memo_partIII_activesite.md` | `b138c036-c2f5-4bef-9be9-283db932d038` | Research memo: active-site conservation methods |
| `memo_partIII_interface.md` | `1880c962-dfc8-4219-b131-9ac0baf0abe9` | Research memo: tRNA-interface methods |
| `memo_partIV_compensation.md` | `ec489758-e748-4133-8ca7-c565957e8f82` | Research memo: compensation (localization + buffering) methods |

### Part I — Sequence similarity
| File | Version ID |
|---|---|
| `aars_perdomain_identity.csv` | `bb36477c-2a22-4a2a-b166-7cfde92eec8c` |
| `aars_pident_matrix_fulllength.csv` | `cc2827a3-b73a-49fd-803e-de910ed1dad3` |
| `aars_pident_matrix_catalytic.csv` | `36408ad8-2907-4f7d-9cc1-000d501e77da` |
| `aars_msa_classI.fasta` | `664c85a6-0db6-4266-bafa-0e200fee531a` |
| `aars_msa_classII.fasta` | `78a12e1a-c334-4cf4-953d-351eb4ee81a9` |
| `aars_sequence_identity_heatmap.png` | `8d0dc05e-75c3-4766-8b9d-b829a1306edc` |
| `aars_partI_results.md` | `822bf71d-4d3b-4094-9c7d-6ec52902fca1` |

### Part II — Structural similarity
| File | Version ID |
|---|---|
| `aars_partII_perpair_structural.csv` | `c069c415-718c-4c0a-825b-fa220b73c13d` |
| `aars_tmscore_catalytic.csv` | `e7e7d251-0b0c-4235-b6c9-94f31769337e` |
| `aars_tmscore_fulllength.csv` | `51d38eae-f1ee-48bb-b095-b949c4bf0895` |
| `aars_tmscore_anticodon.csv` | `4f51aece-4b1f-4e26-97a4-04d6e90f9bf0` |
| `aars_tmscore_heatmap.png` | `3785fad0-01a1-43a8-866d-7dc81a411531` |
| `aars_structural_dendrogram.png` | `5d3f1e71-cdaf-4394-bd99-1af0bdd989cf` |
| `aars_superposition_RARS.png` | `8e979adb-7e89-4c87-a56d-8b5ac888e028` |
| `aars_superpositions.png` | `afd5e1bd-4b39-47fa-9c32-3a8ff40c1803` |
| `aars_partII_results.md` | `7af3f4f7-1e27-4856-ae91-b87249d8357c` |

### Part III(a) — Catalytic active-site conservation
| File | Version ID |
|---|---|
| `catalytic_conservation_summary.csv` | `2a889e8f-09bf-4be3-8915-aca30cd333ff` |
| `catalytic_residue_conservation.csv` | `666baa7a-72f5-4948-b6c7-c75054b94054` |
| `catalytic_reference_band.csv` | `959c6bb3-571d-4caf-bcb4-243b332df5d6` |
| `catalytic_conservation.png` | `3676ecf7-d7ac-44e6-92bf-5bbb35118e16` |
| `rars_active_site.png` | `f5a542cb-afdc-41ee-af17-d5e8b63ec772` |
| `aars_partIIIa_results.md` | `0849f064-cc56-49a2-a8ff-66d29a8a470c` |

### Part III(b) — tRNA-binding interface
| File | Version ID |
|---|---|
| `interface_comparison.csv` | `597371e9-5fde-485b-963d-d77ccaaaa96e` |
| `trna_identity_elements.csv` | `605269b9-754e-4a85-8c4e-b092284e408d` |
| `interface_overview.png` | `ea5c7c8f-9e1b-4e41-9960-4c615d68b9a2` |
| `rars_interface.png` | `8bdd405f-524e-4325-b341-c3f606f3776c` |
| `aars_partIIIb_results.md` | `7056be03-612f-4c91-a9db-1b1958c424c9` |

### Part IV — Compensation (localization + DepMap buffering)
| File | Version ID |
|---|---|
| `buffering_correlations.csv` | `b7473398-ae78-414b-8af1-c08da19ed3cc` |
| `cyto_localization_prediction.csv` | `5182befc-f9a0-4ec4-bd5a-033ddc4eb5e1` |
| `rars_buffering_scatter.png` | `58f6e7e7-a747-4417-a0f5-08689ca61489` |
| `buffering_overview.png` | `741d52be-026e-4081-a59a-5c7e3a99c0c3` |
| `cyto_localization_mts.png` | `2834f00c-3793-4d7c-a968-cc080d74ef8a` |
| `aars_partIV_results.md` | `324a3b9b-ee97-4b2d-8d11-6128fdfb1dfd` |

### DepMap / Sanger inputs & provenance
| File | Version ID | Note |
|---|---|---|
| `aars_geneeffect_24q4.csv` | `8f15b26c-233a-4ccf-8fc1-30167c6b7bf6` | DepMap 24Q4 Chronos gene-effect, subset to 37 aaRS (exact 24Q4) |
| `aars_expression.csv` | `439ba916-f39d-471d-9560-e58a49b91a30` | Expression subset (later release than 24Q4 — documented) |
| `depmap_provenance.json` | `5318cbdf-34b3-4a15-9a03-902ed8d682e5` | Release provenance + anchor-line details |
| `sanger_scaledBF_aars.csv` | `cbb15bf7-2e65-443c-b313-aa6c3414972d` | Sanger Project Score 2018/2019 scaled Bayesian factors (constrained) |
| `replication_constraint.json` | `8b061d99-798f-406e-8f89-89b597d22668` | Why Sanger can't be the buffering replicate + the within-DepMap substitute |

## Data & tool provenance
- **Sequences/annotation:** UniProt (reviewed, human), InterPro/Pfam; GRCh38; HGNC-approved symbols.
- **Structures:** AlphaFold DB v6 monomer models + per-residue pLDDT.
- **Dependency:** DepMap Public 24Q4 (Chronos gene-effect). Expression matrix was a later release than 24Q4 (joined on ModelID; disclosed). Sourced from the user's local files (figshare S3 redirect unavailable in-run).
- **tRNA-complex templates:** PDB aaRS·tRNA co-crystals (Arg: 1F7V); nearest-class templates flagged where no cognate co-crystal exists.
- **Tools:** MAFFT (E-INS-i MSAs), Biopython PairwiseAligner (BLOSUM62), tmtools (TM-align), biotite (structure parsing), PDB2PQR + APBS (electrostatics), scipy (statistics). conda env `aars`.

## Key deviations from the original plan (all documented)
1. **Sanger biological replicate** — the intended Pacini-2021 integrated Project Score was not reachable; the directly-available 2018/2019 freeze lacks all 4 anchor lines and all cytosolic aaRS. Replaced with a within-DepMap myeloid-vs-AML robustness contrast; Sanger used only for a qualitative n=2 concordance note.
2. **Localization tools** — DeepLoc-2.0 / TargetP-2.0 not installable; used the locked spec's documented N-terminal MTS heuristic fallback (validated AUC 0.99).
3. **Δ-sign convention** — a reciprocal-sign typo in the v1 method spec's Part I readout line was corrected uniformly to Δ = core − interface in v2.
