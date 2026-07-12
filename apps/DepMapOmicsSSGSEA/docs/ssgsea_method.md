# Reproducing DepMap ssGSEA — method notes

DepMap's `OmicsExpressionGeneSetEnrichment*.csv` are computed by the Broad
**ssGSEA2.0** R script (https://github.com/broadinstitute/ssGSEA2.0) on the
**z-scores of `log2(TPM+1)`** gene-level expression (README §`OmicsExpressionGeneSetEnrichment`).
This app reproduces those scores in Python and validates by correlation.

## The exact ssGSEA2.0 configuration DepMap used

From `ssgsea-cli.R` (CLI defaults) and `src/ssGSEA2.0.R` (the engine):

| Parameter            | Value              | Where in `ssGSEA2.0.R`                     |
|----------------------|--------------------|--------------------------------------------|
| `sample.norm.type`   | `rank`             | L237–244: avg-rank, then `10000*rank/Ng`   |
| `weight`             | `0.75`             | L396–420 weighting `|correl|^weight`       |
| `correl.type`        | `z.score`          | L415–418: `(x-mean(x))/sd(x)` of the *rank-normalized* ordered vector |
| `statistic`          | `area.under.RES`   | L379–388 trapezoidal area under the walk   |
| `output.score.type`  | `NES`              | but see below                              |
| `nperm`              | `1000`             | L733–761                                   |
| `min.overlap`        | `10`               | L297; DB read also caps set size at `2000` (L211) |

### The non-directional enrichment (GO sets have no `;u/;d` direction) — L550–589

For sample `j`, let `v = 10000 * avg_rank(x_j) / Ng` (rank-normalize the sample
column; `Ng` = number of genes). Order genes by `v` **descending**. Let
`zc = (v - mean(v)) / sd(v)` (`sd` uses `n-1`). For a gene set with member
positions `p_1<…<p_Nh` in that ordered list (`Nm = N - Nh`):

```
w_i      = |zc(at p_i)|^weight
up_i     = w_i / Σ w                    # peak increments
gaps     = [p_1-1, p_2-p_1-1, …, N-p_Nh]   # length Nh+1, run-lengths of misses
down     = gaps / Nm
RES      = cumsum([up, up_Nh] - down)   # length Nh+1
valleys  = RES[1:Nh] - up
# area.under.RES (L385-387):
gaps    += 1
area     = [valleys,0]*gaps + 0.5*([0,RES[1:Nh]] - [valleys,0])*gaps
ES       = sum(area)
```

This app derives the algebraically-equivalent closed form
`ES = 0.5 · Σ_k (gaps_k+1)·(vext_k + RESprev_k)` and vectorizes it across all
gene sets of a sample at once (see `shared_utils/python/ssgsea.py::ssgsea_numpy`). A slow,
line-by-line reference (`_ssgsea2_es_reference`) mirrors the R and guards the
vectorized version in the tests.

### ES vs NES — settled empirically: **DepMap output ES, not NES**

`output.score.type='NES'` with `nperm>0` normalizes `ES` by the mean of the
**sign-matched permutation-ES** null (L746–761); `nperm==0 ⇒ NES=ES` (L733–734).
The config *default* is `NES, nperm=1000`, so a priori DepMap's file could be
either. We settled it against the ground truth with the real Broad R CLI
(`shared_utils/python/ssgsea_r_oracle.py`, `scripts/compare_normalization.py`), on 30 cell
lines × 300 matched GO sets:

| variant | per-cell-line ρ | per-gene-set ρ |
|---|---|---|
| numpy **ES** / R **ES**    | **0.819** | 0.914 |
| numpy **NES** / R **NES** (nperm=1000) | 0.765 | 0.913 |

The real ssGSEA2.0 **NES correlates *worse* with DepMap than ES** — so DepMap's
`OmicsExpressionGeneSetEnrichment*` is the **ES** output (equivalently
`nperm=0`), despite the config default. Corroborating: R NES at `nperm=1000` took
**35 min for 300 sets × 30 cells**, i.e. ~30 days for the full 6.5k sets × 1.7k
lines — DepMap could not have run it at scale. So the residual gap vs DepMap is
**not** a normalization difference; it is dominated by **gene-set membership
drift** (2024 GO vs DepMap's legacy MSigDB C5) plus gene-universe/ranking effects.

Cross-validation from the same run: numpy ES **= R ES to Pearson 1.0000** (our
port *is* ssGSEA2.0), and our fast size-binned NES **= the real nperm=1000 R NES
to Pearson 0.997** (the NES stand-in is faithful — it is simply not what DepMap
shipped). `ssgsea_numpy(..., score_type="NES")` remains available for gene sets
scored with the NES convention.

## Two backends (round-table decision)

1. **`numpy`** — faithful, vectorized ssGSEA2.0 port. Deterministic; matches the
   R parameter-for-parameter; the reference implementation.
2. **`gseapy`** — `gseapy.ssgsea` configured to the ssGSEA2.0 params
   (`sample_norm_method='rank'`, `weight=0.75`, `correl_norm_type='zscore'`,
   `min_size=10`, `max_size=2000`), using its raw `ES` column. Fast Rust core.

Rejected as *production* backends: GSVA-in-Python (`inmoose`, `gsva`, `pyGSVA`)
computes a *different* estimator (kernel-CDF, not ssGSEA); `decoupler` 2.x
dropped its ssGSEA method; `blitzgsea` emits a hypothesis test, not a per-sample
score matrix.

A third, **validation-only** backend is implemented in
`shared_utils/python/ssgsea_r_oracle.py`: a subprocess wrapper around the real Broad
`ssgsea-cli.R`. Subprocess (file-in/file-out GCT+GMT) is the clean form of the
"call the real R" idea — process isolation, no rpy2 build/ABI pain. It is
R-gated (`oracle_available()`), never in the default pipeline (GEMINI.md §3
keeps core numerics Python-first), and exists to certify the Python backends and
to score gene sets that have no DepMap ground truth. It confirmed both Python
backends above (ES to 1.0000, NES to 0.997) and settled the ES-vs-NES question.

## Gene-set matching (GO file ↔ DepMap columns)

DepMap columns are MSigDB **legacy** names (`GO_MITOCHONDRIAL_GENOME_MAINTENANCE`),
carrying no GO ID. Our `GO_geneSets_2024_Oct_16.tsv` has `ID` (GO:#######),
`gene_set`, and `Description`. We match by normalizing each Description to the
legacy name: `GO_` + uppercase, non-alphanumeric→`_`, collapse repeats. Measured
match rate: **6,518 GO terms → DepMap `GO_*` columns** (only 1 name collision;
covers 6,517/10,268 GO columns). Unmatched terms are audited and written out.

## Known fidelity caveats (see the red-team analysis in the round table)

- **Gene-set membership drift**: DepMap's `GO_*` sets are an old MSigDB C5
  snapshot; our GO file is 2024-10. Same term, different member lists over the
  years → an intrinsic cap on correlation we **cannot** measure (we lack
  DepMap's input sets). This is the dominant reason per-set correlation has a
  long left tail. Flagship terms (mt-aaRS complex, mitochondrial crista) are
  among the *unmatched* columns — state this explicitly in any biology readout.
- **z-score direction** (gene-wise across samples vs sample-wise) and **gene
  universe** (all-genes vs protein-coding) are resolved empirically — the script
  can test both and keep the better.
- Report **signed** Pearson **and** Spearman, **per cell line** and **per gene
  set**; Spearman is the fairer fidelity metric (backends can differ by a
  monotone transform).
