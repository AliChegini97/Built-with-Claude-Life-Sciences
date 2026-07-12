# Pathway enrichment of the favourite variability scores

Method notes for `scripts/run_pathway_gsea_favorites_myeloid.py` and
`notebooks/pathway_gsea_favorites_myeloid.ipynb`. This documents *decisions*, not
generated results.

## Question

We settled on three variability scores (myeloid cohort). This analysis asks the
biological follow-up: **which pathways are concentrated among the most
variably-essential genes?** Each score is used as a preranked ranking and scored
by GSEA against three gene-set collections.

The three favourites (columns of `Representative_Variants_Myeloid_Scores.tsv`):

| label | scores-table column |
|---|---|
| `POS:perline_cross_line_entropy` | `Posterior::Posterior_perline_cross_line_entropy_score` |
| `PCAp:RPCA_CT_SF_N10_rank_mean`  | `PCA_posterior::RPCA_CT_SF_N10_rank_mean_score` |
| `PCAp:PCA_Cb0c_SF_N10_rank_mean` | `PCA_posterior::PCA_Cb0c_SF_N10_rank_mean_score` |

## Gene sets

Assembled by `modules/pathway_genesets.build_gsea_gene_sets` (shared with
`run_ssgsea_gene_effect.py`), harmonised to HGNC **symbols**:

- **GO** — `HUMAN_GO_TABLE` (symbol-keyed).
- **Reactome** — `HUMAN_REACTOME_TABLE` (Entrez upstream → symbol via a DepMap
  `SYMBOL (Entrez)` header map).
- **MitoCarta** — MitoCarta3.0 MitoPathways **plus one inline `MitoCarta` set of
  ~1,136 mitochondrial genes**, built in code from the loaded inventory. *The
  dataset file is never modified* (the extra set is code-only, as requested).

## GSEA design decisions

- **Three separate runs, three FDR universes.** Each collection is `gp.prerank`ed
  and FDR-corrected on its own — never merged into one library — because GO,
  Reactome and MitoCarta have different sizes, redundancy structures and
  multiple-testing burdens. This is the field-standard rule and the unanimous
  recommendation of the round table below.
- **Sign convention.** The ranking is sorted high→low, so a **positive NES** means
  the set concentrates among the *highest-variability* genes (the signal of
  interest). No sign flip.
- **Per-collection size filters** (genes present in the ranking): GO / Reactome
  `15–500` (classic Broad GSEA bounds); MitoCarta `5–2000` so its small curated
  pathways *and* the ~1,136-gene inline set both survive.
- **1000 permutations**, seeded (`seed=42`) with a tiny tie-breaking jitter.

Outputs (`outputs/tables/DepMapVariablyEssential/`): `Favorites_Pathway_GSEA_Results.tsv`
(long: algorithm × collection × set, with NES/ES/NOM p/FDR q/FWER p/leading edge),
`Favorites_Pathway_GSEA_GeneSets.tsv` (provenance), and
`Favorites_Pathway_GSEA_GeneSets.gmt` (membership of the *tested* sets, so the
notebook can rebuild running-enrichment curves, enrichment maps and leading-edge
heatmaps without re-running the heavy sweep).

## Visualization plan (expert round table)

The notebook implements a plan produced by a 5-agent round table of molecular &
computational biologists (4 lenses + moderator). The experts were told only that
we have three GSEA result sets from a generic expression-derived ranking (they
were *not* told about variable essentiality, to keep the recommendations
unbiased). The full plan is archived alongside the run; the executed repertoire:

| § | figure | priority |
|---|---|---|
| 0 | leading-edge redundancy reduction (per collection) → representatives | essential (pre-step) |
| 1 | per-collection NES dot plots (GO \| Reactome \| MitoCarta) | essential |
| 2 | running-enrichment "mountain" plots + dedicated inline-`MitoCarta` panel | essential |
| 3 | pooled cross-collection enrichment-map network | essential |
| 4 | cross-collection NES concordance heatmap (themes × collections) | recommended |
| 5 | leading-edge driver heatmap (genes × sets) | recommended |
| 6 | gene-concept (cnetplot) network for the top mitochondrial theme | recommended |
| 7 | per-collection gene-set volcano (NES vs −log₁₀FDR) | optional/QC |
| 8 | cross-algorithm NES bar on flagship mitochondrial sets | summary |

**Guardrails followed throughout** (round-table consensus): rank by NES, filter by
FDR (never by nominal *p*); per-collection FDR; shared symmetric diverging NES
scales; colour-blind-safe palettes (RdBu diverging, Okabe-Ito categorical);
`−log₁₀FDR` capped (q floors at permutation resolution); the ~1,136-gene
`MitoCarta` set special-cased (own marker / running-ES panel, excluded from
dot-size scaling and network edges, because it dwarfs everything and edge-connects
to nearly every mito term). The enrichment map and cnetplot use a small
self-contained seeded Fruchterman-Reingold layout (no external network dependency);
isolated singleton nodes are placed on an outer ring.

**Key references** the round table cited: Subramanian 2005 (GSEA/mountain plot),
Fang 2023 (GSEApy), Merico 2010 (Enrichment Map), Reimand 2019 (Nat. Protocols
pathway-enrichment pipeline), Wu 2021 / Yu (clusterProfiler/enrichplot),
Korotkevich 2021 (fgsea), Supek 2011 (REVIGO).

## Headline finding

The two `PCAp` scorers strongly enrich the **mitochondrial-translation /
mitoribosome / OXPHOS-assembly / mt-tRNA-aminoacylation** programme (top NES ≈
2.7–2.9, FDR ≈ 0; inline `MitoCarta` NES ≈ 1.7, FDR < 0.01), recovering the
project's flagship biology directly from a blind variability ranking. The
posterior cross-line-entropy scorer is by contrast sparse (6 significant Reactome
sets, no mitochondrial signal; inline `MitoCarta` NES ≈ 1.2, not significant).
