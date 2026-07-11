# DepMapOmicsSSGSEA

## Purpose
Work with DepMap Omics **single-sample gene-set enrichment (ssGSEA)** scores and
the supporting RNA-seq expression matrices from the **DepMap 24Q4** release
(`DATASETS.DEPMAP24Q4`). ssGSEA converts per-gene `log2(TPM+1)` expression into
per-sample, pathway-level activity scores, providing an expression-based pathway
axis to sit alongside the CRISPR essentiality signal from the variable-
essentiality work (`apps/DepMapVariablyEssential`).

Intended uses: relate pathway activity (mitochondrial translation / mitoribosome,
OXPHOS, mt-aaRSs, and AML leukemic-stem-cell signatures) to the variably-essential
hits, and provide expression context for the flagship candidates (RARS2 and the
YARS2 / FARS2 / EARS2 / NARS2 validation panel).

> Scope note: this is the starting scope inferred from the registered data — refine
> the biological question here as the analysis takes shape.

## What this app does now

Reproduces DepMap's `OmicsExpressionGeneSetEnrichmentProfile.csv` (ssGSEA pathway
scores) from `OmicsExpressionAllGenesTPMLogp1Profile.csv` (log2(TPM+1)) **in
Python**, and validates the reproduction by correlation against DepMap's actual
scores. DepMap computes these scores with the Broad **ssGSEA2.0** R script on the
**z-scores of log2(TPM+1)**; this app matches that pipeline with two
independent Python backends and settles the ambiguous choices empirically against
the ground-truth matrix.

### The ssGSEA engine — shared & reusable (`shared_utils/python/ssgsea.py`)

The engine is **dataset-agnostic** and lives in `shared_utils/`, so any app can
reuse it — e.g. scoring gene sets on the CRISPR **gene-effect** matrix for
pathway-level essentiality (`parse_expression_symbols` handles the
`SYMBOL (Entrez)` columns too), not just expression. Import it directly:

```python
from shared_utils.python import ssgsea, geneset_loader
scores = ssgsea.run_ssgsea(genes_by_samples_df, gene_sets, method="numpy")
```

`run_ssgsea(matrix, gene_sets, method=...)` scores a genes×samples matrix against
any gene-set collection loaded by `shared_utils/python/geneset_loader.py` (a
`GeneSetCollection`, a `{name: [genes]}` dict, or `GeneSet` iterable) and returns
a **gene-sets × samples** score frame. Two interchangeable backends:

- **`numpy`** (recommended) — a faithful, fully-vectorized port of Broad
  ssGSEA2.0's non-directional `gsea.score` (`sample.norm=rank`, `weight=0.75`,
  `correl.type=z.score`, `area.under.RES`). Deterministic and fast (~1–2 min for
  the full 1690 × ~6.5k matrix). `score_type="ES"` (default — the score DepMap
  ships) or `score_type="NES"` (ssGSEA2.0's size-normalized score, computed as a
  fast size-binned stand-in for the R `nperm=1000` NES, which it matches to
  Pearson 0.997). Verified **equal to the real Broad R to Pearson 1.0000** — this
  backend *is* ssGSEA2.0.
- **`gseapy`** — `gseapy.ssgsea` at the same ssGSEA2.0 parameters (raw `ES`).
  Agrees with `numpy` to Pearson ≈ 1.0 but ~24× slower (dense marshalling); keep
  it as an independent cross-check, not the workhorse.

A third, **validation-only** backend (`shared_utils/python/ssgsea_r_oracle.py`)
runs the *real* Broad `ssgsea-cli.R` via subprocess (GCT/GMT in, `-scores.gct`
out). It is
R-gated (`oracle_available()`) and never in the default pipeline (GEMINI.md keeps
core numerics Python-first); use it to certify the Python backends or to score
gene sets that have no DepMap ground truth.

See `docs/ssgsea_method.md` for the exact algorithm, the ES-vs-NES resolution,
the gene-set-drift caveat, and why GSVA / decoupler / blitzGSEA were rejected.

## Inputs
Raw datasets are registered in `config/global_settings.yaml`; load them via
`shared_utils/python/config_loader.py` and join each `FILES` value to
`DIRECTORIES.DATA_RAW_DEPMAP24Q4` (do not hardcode paths):

- `DEPMAP24Q4.EXPRESSION_GENE_SET_ENRICHMENT` — ssGSEA pathway scores, **ModelID-indexed**.
- `DEPMAP24Q4.EXPRESSION_GENE_SET_ENRICHMENT_PROFILE` — ssGSEA pathway scores, **ProfileID-indexed**.
- `DEPMAP24Q4.EXPRESSION_TPM_ALL_GENES_PROFILE` — all-genes `log2(TPM+1)`, ProfileID-indexed (source matrix if ssGSEA is recomputed).
- `DEPMAP24Q4.EXPRESSION_TPM_PROTEIN_CODING_BATCH_CORRECTED` — protein-coding `log2(TPM+1)`, ComBat strandedness batch-correction.
- `DEPMAP24Q4.OMICS_PROFILES` — `ProfileID → ModelID` / condition map; **required** to reconcile the ProfileID-indexed and ModelID-indexed files.

Gene-set collections for any recomputation live in `DATASETS.GENESETS` (load via
`shared_utils/python/geneset_loader.py`).

> ID gotcha: the all-genes TPM and the `…EnrichmentProfile.csv` are indexed by
> **ProfileID**, while `OmicsExpressionGeneSetEnrichment.csv` is indexed by
> **ModelID**. Reconcile via `OMICS_PROFILES` before joining across files.

## Outputs
- `data/interim/DepMapOmicsSSGSEA/`: npz caches of the parsed genes×samples TPM
  matrix and the matched-column ground-truth ssGSEA matrix (speed reruns; safe to
  delete — regenerated from `data/raw`).
- `outputs/tables/DepMapOmicsSSGSEA/`:
  - `ssgsea_scores_{numpy,gseapy}.tsv` — recomputed pathway scores (gene-sets × cell lines).
  - `geneset_match_audit.tsv` — every GO term, its normalized name, and whether it matched a DepMap column.
  - `unmatched_depmap_go_columns.tsv` — DepMap `GO_*` columns with no 2024-GO name match.
  - `correlation_per_cell_line.tsv` / `correlation_per_gene_set.tsv` — Spearman + Pearson vs DepMap, per backend.
  - `correlation_summary.json` — headline statistics + backend agreement.
  - `normalization_comparison.json` — ES vs NES vs DepMap + Python↔R faithfulness (from `compare_normalization.py`).
- `outputs/figures/DepMapOmicsSSGSEA/`: figures written by the notebook.

## How to Run
Run from the project root with `PYTHONPATH=.` set.

1. **Compute + validate** (reproduces the ssGSEA matrix with both backends, saves
   the score and correlation tables, prints a summary):

   ```bash
   PYTHONPATH=. python apps/DepMapOmicsSSGSEA/scripts/compute_and_validate_ssgsea.py
   # fast smoke run on 60 cell lines:
   PYTHONPATH=. python apps/DepMapOmicsSSGSEA/scripts/compute_and_validate_ssgsea.py --n-samples 60
   # one backend / sample-wise z-score / csv output, etc.:
   PYTHONPATH=. python apps/DepMapOmicsSSGSEA/scripts/compute_and_validate_ssgsea.py \
       --backends numpy --z-axis gene --out-format csv
   ```

2. **Visualize** — open `notebooks/visualize_ssgsea_reproduction.ipynb` (reads the
   tables from step 1 and writes figures to `outputs/figures/DepMapOmicsSSGSEA/`).

3. **(Optional) ES-vs-NES study with the real R oracle** — needs `Rscript`, the
   ssGSEA2.0 repo, and `cmapR` + friends (see `docs/ssgsea_method.md`):

   ```bash
   PYTHONPATH=. python apps/DepMapOmicsSSGSEA/scripts/compare_normalization.py \
       --rscript-dir /path/to/ssGSEA2.0 --n-samples 30 --n-sets 300 --nperm 1000
   ```

Tests (pytest, from the repo root; self-contained — no `data/raw` needed). The
engine + R-oracle unit tests live with the shared module:

```bash
PYTHONPATH=. pytest shared_utils/python/tests/test_ssgsea.py \
                    shared_utils/python/tests/test_ssgsea_r_oracle.py
```

## Reproduction quality (all 1690 cell lines × ~6,517 matched GO sets)

| Level | Spearman (median) | Pearson (median) |
|-------|-------------------|------------------|
| **Per cell line** (across gene sets) | ~0.83 | ~0.84 |
| **Per gene set** (across cell lines)  | ~0.92 | ~0.93 |

Backend agreement (`numpy` vs `gseapy`): Pearson ≈ 0.999999999. The per-gene-set
≫ per-cell-line gap is the fingerprint of **gene-set membership drift** (our 2024
GO snapshot vs DepMap's legacy MSigDB C5) plus gene-universe/ranking effects —
*not* an algorithm error. Several flagship mitochondrial terms (mt-aaRS
multienzyme complex, mitochondrial crista) are among the DepMap `GO_*` columns
with no 2024-GO name match, so they are absent from the matched set by
construction — see `docs/ssgsea_method.md`.

### Normalization: ES vs NES — settled with the real R (validation)

DepMap's config default is `NES, nperm=1000`, but its published file is actually
the **ES** output. Proven with the real Broad `ssgsea-cli.R`
(`shared_utils/python/ssgsea_r_oracle.py`, run by `scripts/compare_normalization.py`), on 30
cells × 300 sets: the real ssGSEA2.0 **NES correlates *worse* with DepMap
(per-cell-line ρ 0.765) than ES (0.819)**. Cross-checks from the same run: our
numpy ES **= real R ES to Pearson 1.0000** (the port *is* ssGSEA2.0), and our
fast size-binned `ssgsea_numpy(score_type="NES")` **= the real nperm=1000 R NES
to Pearson 0.997**. The R oracle is optional and R-gated (needs `Rscript`, the
ssGSEA2.0 repo, and `cmapR` + friends); it is a validation tool, never the
default pipeline.

```bash
# ES-vs-NES comparison with the R oracle (optional):
PYTHONPATH=. python apps/DepMapOmicsSSGSEA/scripts/compare_normalization.py \
    --rscript-dir /path/to/ssGSEA2.0 --n-samples 30 --n-sets 300 --nperm 1000
```

## Conclusions & recommended usage for downstream experiments

**What the study established**

- The `numpy` backend is genuinely Broad ssGSEA2.0 — Pearson **1.0000** against the
  real `ssgsea-cli.R`; `gseapy` and the R oracle all agree.
- DepMap's `OmicsExpressionGeneSetEnrichment*.csv` is the **ES** output, *not* NES:
  the real `nperm=1000` NES fits DepMap *worse* (per-cell-line ρ 0.765) than ES
  (0.819). So **ES is the convention to match.**
- The reproduction is faithful; the ~0.84 per-cell-line ceiling is **gene-set
  membership drift** (our 2024 GO vs DepMap's legacy MSigDB C5) + gene-universe
  effects — not an algorithm or normalization error. The per-gene-set ~0.94 (the
  drift-robust, scale-invariant view) shows the biology is reproduced well.

**Recommended method: `ssgsea_numpy(..., score_type="ES")`** on gene-wise z-scored
`log2(TPM+1)` (all-genes universe). It is the genuine ssGSEA2.0, fast,
deterministic, pure-Python, and ES keeps recomputed scores on the **same footing
as DepMap's published file**. Apply this rule:

- **Pathways DepMap already scored** (standard GO / MSigDB) → **use DepMap's
  `OmicsExpressionGeneSetEnrichment.csv` directly.** Our study confirms it is
  trustworthy ES; recomputing only reintroduces the drift gap.
- **Pathways DepMap did *not* score** — MitoCarta3.0 MitoPathways, AML-LSC
  signatures, RARS2 / mt-aaRS custom sets (this project's focus) → **recompute
  with `ssgsea_numpy` (ES).** No DepMap ground truth and no drift (you define the
  membership), so the scores are exact and directly comparable to DepMap's ES
  columns. Certify a subset with the R oracle for gold-standard assurance.

**ES vs NES.** Use **ES** for the main use case — correlating a pathway's activity
*across cell lines* against essentiality (RARS2 et al.). Prefer `score_type="NES"`
only when ranking *different pathways against each other within one cell line*
(NES's size-normalization makes cross-pathway magnitudes comparable).

**Supporting roles.** `gseapy` = occasional independent cross-check (agrees to
~1e-9, but slower); the R oracle = validation / gold-standard on a subset, never
the production loop.
