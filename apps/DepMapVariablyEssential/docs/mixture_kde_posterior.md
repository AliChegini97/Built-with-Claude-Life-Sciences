# Mixture-KDE Posterior Transform — `GeneEffect → P(essential | x)`

Method note for the control-calibrated posterior essentiality transform and its
comparison against DepMap's released `CRISPRGeneDependency`.

- **Code:** [`modules/mixture_kde_posterior.py`](../modules/mixture_kde_posterior.py)
- **Script:** [`scripts/transform_geneeffect_to_posterior.py`](../scripts/transform_geneeffect_to_posterior.py)
- **Notebook:** [`notebooks/compare_dependency_vs_posterior.ipynb`](../notebooks/compare_dependency_vs_posterior.ipynb)
- **Boundary math it reuses:** [`docs/boundary_methods.md`](boundary_methods.md)
- **Release used throughout:** `DEPMAP25Q3` (1186 cell lines × 18435 genes)

> Diagrams below are [Mermaid](https://mermaid.js.org/) — they render inline on GitHub,
> GitLab, and VS Code.

---

## 1. Goal

DepMap CRISPR screens report a **gene-effect** score for every (gene, cell line): more
negative = knocking out the gene is more lethal (≈ −1 for a strong dependency, ≈ 0 for a
neutral gene). That raw effect is a continuous, unbounded number on an arbitrary scale.

For the project's central question — *which genes are **variably essential** (essential in
a subset of AML myeloid lines, not pan-essential)?* — it is far more useful to work with a
**probability of essentiality** than with the raw effect. A probability:

- is bounded in `[0, 1]` and directly interpretable ("this line is 90 % likely to depend
  on this gene"),
- collapses the *"death vs. more death"* artifact (a gene lethal in every line saturates to
  `P ≈ 1` regardless of how negative the effect is, so it no longer looks "variable"), and
- makes a gene's **crossing of the essential/non-essential boundary** across lines explicit.

DepMap already ships such a probability — `CRISPRGeneDependency.csv` — computed inside its
Chronos model. **The goal of this work is to derive that probability *independently*, from
first principles, using only (a) the gene-effect scores and (b) the project's gold-standard
control gene sets, and then to check how faithfully our version reproduces DepMap's.** A
faithful, transparent re-derivation gives us a probability we fully control (we choose the
controls, the prior, the density family, and the cohort), which we can then re-run for any
custom cohort or recalibrate per cell line.

The transform is the same posterior whose decision boundaries (`b0`/`b1`/`b2`) drive the
variability engine, so it is coherent with the rest of the pipeline — see
[`docs/boundary_methods.md`](boundary_methods.md).

---

## 2. Inputs

All from the registered `DEPMAP25Q3` raw data (`data/raw/depmap25q3/`):

| Input | File | Role |
|---|---|---|
| Gene-effect matrix | `CRISPRGeneEffect.csv` | the `x` we transform (cell lines × genes; more negative = more essential) |
| Essential controls | `AchillesCommonEssentialControls.csv` | gold-standard **essential** class → fits `f_E` |
| Non-essential controls | `AchillesNonessentialControls.csv` | gold-standard **non-essential** class → fits `f_N` |
| DepMap dependency | `CRISPRGeneDependency.csv` | the released probability we **compare against** |

The control tables and the effect/dependency matrices all use the same `"SYMBOL (ENTREZ)"`
column identifiers, so the controls intersect the matrix columns directly (no `Gene.csv`
metadata join). On the 25Q3 grid this matches **1245 essential** and **733 non-essential**
control genes.

---

## 3. Method — the posterior

### 3.1 Bayes' rule

Treat each gene-effect score `x` as a draw from one of two classes, **essential (E)** or
**non-essential (N)**. The posterior probability of essentiality is Bayes' rule:

```
                  π_E · f_E(x)
P(essential | x) = ──────────────────────────────
                  π_E · f_E(x) + (1 − π_E) · f_N(x)
```

Three ingredients, all learned from the data:

| Symbol | Meaning | How it is estimated |
|---|---|---|
| `f_E(x)` | likelihood of score `x` **if the gene is essential** | Silverman-bandwidth Gaussian **KDE** of the pooled essential-control scores |
| `f_N(x)` | likelihood **if non-essential** | Gaussian **KDE** of the pooled non-essential-control scores |
| `π_E` | prior P(essential) — the overall essential base rate | data-driven **mixture** weight fit under `f_E`/`f_N` |

This is exactly the `posterior_model="kde"`, `posterior_prior="mixture"` configuration of
the boundary engine — hence **"mixture-KDE"**. The transform imports
`decision_boundaries`' fitted objects verbatim (`_class_densities`, `_estimate_prior`,
`posterior_decision_boundary`) rather than re-implementing them, so `P(essential | x)` is
the same coherent field whose `P = 0.5` contour is `b0` and whose `P = p` / `P = 1 − p`
contours are `b1` / `b2`.

### 3.2 Stage 1 — Fit (`fit_posterior_transform`)

Calibrate the three ingredients once, from the controls:

1. **Pool the controls.** Flatten the essential- and non-essential-control scores across the
   calibration cohort into two 1-D arrays (`df_ess`, `df_noness`).
2. **Fit `f_E`, `f_N`** as Silverman-bandwidth Gaussian KDEs of those arrays.
3. **Fit `π_E`** by a fixed-component EM (concave → global MLE): with `f_E`/`f_N` held
   fixed, find the single mixing weight that best explains the *whole* effect matrix (the
   "population") as a 2-component mixture.
4. **Locate `b0`** = the `P(essential | x) = 0.5` crossover, over the interval between the
   control medians. It is used only for the far-tail fill below.

On 25Q3 (all 1186 lines) this yields:

| Quantity | Value |
|---|---|
| `π_E` (essential base rate) | **0.1205** |
| `b0` (crossover) | **−0.4964** |
| essential-control median | −0.995 |
| non-essential-control median | 0.000 |
| pooled control scores | 1,464,879 essential · 850,993 non-essential |

The recovered `π_E ≈ 0.12` matches the biologically-correct essential base rate found
elsewhere in the project — a strong sanity check that the mixture prior is well-posed.

### 3.3 Stage 2 — Transform (`transform_effect_matrix`)

Apply the formula elementwise to the full matrix (column-blocked to bound memory). For each
score `x`:

- Evaluate `f_E(x)`, `f_N(x)` and combine via Bayes' rule.
- **Out-of-support → 0.** The KDEs return `NaN` outside the control grid; a `NaN` density is
  treated as `0` (the module's own convention). So a value inside only the essential support
  → `P ≈ 1`; inside only the non-essential support → `P ≈ 0`.
- **Far tail (both densities 0)** is resolved by the crossover: `x < b0 → 1`, `x > b0 → 0`.
- A **missing** effect score stays `NaN`, so downstream comparisons drop it.

Output: a cell-lines × genes matrix of `P(essential | x)` in `[0, 1]`, aligned
cell-for-cell / gene-for-gene with `CRISPRGeneDependency` (fraction of measured entries with
`P ≥ 0.5` = **0.103**, consistent with `π_E ≈ 0.12`).

### 3.4 Workflow at a glance

```mermaid
flowchart TD
    C1["Essential controls<br/>(Achilles)"]
    C2["Non-essential controls<br/>(Achilles)"]
    POP["Full effect matrix<br/>(population)"]

    subgraph FIT["Stage 1 — FIT (once, from controls)"]
        FE["f_E &nbsp;— KDE"]
        FN["f_N &nbsp;— KDE"]
        PI["π_E = 0.1205<br/>(mixture EM)"]
        B0["b0 = −0.496<br/>(P = 0.5 crossover)"]
    end

    C1 --> FE
    C2 --> FN
    FE --> PI
    FN --> PI
    POP --> PI
    FE --> B0
    FN --> B0
    PI --> B0

    subgraph XF["Stage 2 — TRANSFORM (all ~22M entries)"]
        X["gene-effect x"]
        BAYES["Bayes rule<br/>π_E·f_E / (π_E·f_E + (1−π_E)·f_N)"]
        OUT["Posterior essentiality<br/>P(essential &#124; x)<br/>1186 × 18435"]
        X --> BAYES --> OUT
    end

    FE -.-> BAYES
    FN -.-> BAYES
    PI -.-> BAYES
    B0 -.->|tail fill| BAYES
```

---

## 4. Two calibration modes

The same math is offered two ways:

| | **Global** (default) | **Per-cell-line** (`--per-line`) |
|---|---|---|
| `f_E`, `f_N` | one KDE, pooled over all lines | one KDE per line, from that line's controls |
| `π_E`, `b0` | one value each | one per line (see `params.tsv`) |
| Same score `x` → | same `P` everywhere | **line-relative** `P` (differs per line) |
| Absorbs per-screen scale | no | yes — closer to how DepMap derives dependency |
| Thin/degenerate lines | n/a | guarded (`thin_line="nan"` → NaN row, or `"global"` fallback) |

```mermaid
flowchart LR
    E["Effect matrix<br/>1186 × 18435"]

    E --> G["GLOBAL<br/>fit once on ALL lines<br/>→ one (π_E, b0)"]
    E --> L["PER-LINE<br/>for each line ℓ:<br/>fit on cohort = one line ℓ<br/>→ (π_E_ℓ, b0_ℓ)"]

    G --> GP["Global posterior<br/>(comparable across lines)"]
    L --> LP["Per-line posterior<br/>(line-relative)"]
```

**Key design of the per-line mode:** a per-line fit *is* the global fit restricted to a
cohort of one line. `fit_posterior_transform_per_line` simply calls
`fit_posterior_transform(effect_df, ess, non, cohort=[cl])` for each cell line — so it reuses
the validated global code path instead of duplicating the math. Lines with fewer than
`min_controls` (default 30) finite controls on either side are "thin" and skipped/guarded. A
duplicate cell-line index fails fast (it cannot be keyed unambiguously). Result object:
`PerLinePosteriorTransform` (`.transform()` builds the matrix; `.params_table()` exposes the
per-line `π_E`/`b0`).

---

## 5. Code & entry points

`modules/mixture_kde_posterior.py`:

- `resolve_control_genes(effect_df, ess_control_df, non_control_df)` → control gene lists.
- `fit_posterior_transform(effect_df, ess, non, cohort=None, posterior_model="kde", posterior_prior="mixture")` → `PosteriorTransform` (`.posterior(x)` vectorized transform).
- `transform_effect_matrix(effect_df, fit)` → global posterior matrix.
- `fit_posterior_transform_per_line(effect_df, ess, non, min_controls=30, thin_line="nan", n_jobs=1)` → `PerLinePosteriorTransform` (`.transform()`, `.params_table()`).

`scripts/transform_geneeffect_to_posterior.py` — CLI entry point (loads config/data,
calibrates, transforms, writes). Flags: `--release`, `--fit-cohort {all,myeloid}`,
`--posterior-model`, `--posterior-prior`, `--control-cap`, `--dry-run`, and for the per-line
mode `--per-line`, `--min-controls`, `--thin-line {nan,global}`, `--n-jobs`.

---

## 6. Outputs

Written to `data/processed/DepMapVariablyEssential/` (gitignored data products):

| File | Contents |
|---|---|
| `posterior_essential_mixture_kde_<release>.csv` | global posterior matrix (162 MB) |
| `posterior_essential_mixture_kde_<release>.meta.json` | global fit diagnostics (`π_E`, `b0`, sizes) |
| `posterior_essential_mixture_kde_perline_<release>.csv` | per-line posterior matrix (162 MB) |
| `posterior_essential_mixture_kde_perline_<release>.params.tsv` | per-line `π_E` / `b0` / control counts / status |
| `posterior_essential_mixture_kde_perline_<release>.meta.json` | per-line run metadata |

Figures (`outputs/figures/DepMapVariablyEssential/`) and comparison tables
(`outputs/tables/DepMapVariablyEssential/`) are produced by the notebook (§7–§8).

---

## 7. Results — global posterior vs DepMap dependency

Both live in `[0, 1]`, same orientation (higher = more essential), so a faithful transform
should track the released dependency closely. The notebook compares them on the shared
1186 × 18435 grid.

### 7.1 Overall agreement — **the posterior reproduces DepMap dependency**

| Metric | Value |
|---|---|
| Pooled Pearson (all measured entries) | **0.988** |
| Pooled Spearman | 0.950 |
| Per-gene correlation (across cell lines), median | 0.904 (95.6 % of genes > 0.8) |
| Per-cell-line correlation (across genes), median | **0.993** (100 % of lines > 0.8) |

*(`outputs/tables/DepMapVariablyEssential/dependency_vs_posterior_summary.tsv`)*

### 7.2 Control calibration — both datasets separate the classes cleanly

| Pooled control mean | dependency | posterior |
|---|---|---|
| essential controls | 0.789 | 0.768 |
| non-essential controls | 0.055 | 0.032 |

Both place essential controls near 1 and non-essential near 0; the posterior's non-essential
peak is even sharper (more confident).

### 7.3 Figures

| Figure | Shows |
|---|---|
| `cmp_1a_gene_rank_curves.png` | per-gene rank curves (4 genes), both datasets |
| `cmp_1b_gene_scatter.png` | dependency vs posterior per gene (dots = cell lines), r = 0.92–0.96 |
| `cmp_2a_cellline_rank_curves.png` | per-cell-line rank curves (4 lines) |
| `cmp_2b_cellline_hexbin.png` | dependency vs posterior per cell line (dots = genes) |
| `cmp_3_control_distributions.png` | pooled control distributions, per dataset |
| `cmp_4_gene_correlation_matrices.png` | gene-gene Spearman matrices (mt-aaRS + control panel) |
| `cmp_5a_correlation_distributions.png` | per-gene / per-cell-line correlation histograms |
| `cmp_5b_pooled_hexbin.png` | pooled dependency-vs-posterior density |

**Conclusion:** the control-calibrated mixture-KDE posterior is an accurate, independent
re-derivation of DepMap's dependency probability. Divergences concentrate in the transition
band (`P ≈ 0.5`), where the two calibration philosophies (Chronos EM vs. control-anchored
KDE mixture) weigh the ambiguous middle differently.

---

## 8. Results — per-cell-line vs global calibration

The per-line transform fits an independent posterior for each of the 1186 lines (0 thin at
`min_controls = 30`). Two questions.

### 8.1 How heterogeneous is the per-line calibration?

The global fit collapses each parameter to a single number; per-line reveals the spread:

| Parameter | Global | Per-line median | Per-line range |
|---|---|---|---|
| `π_E` | 0.1205 | 0.1209 | 0.084 – 0.152 |
| `b0` | −0.4964 | −0.5016 | −0.862 – −0.337 |

Both distributions are bell-shaped and centered on the global value
(`cmp_6a_perline_params.png`) — real screen-to-screen variation the global fit averages away.

### 8.2 Does per-line calibration track dependency better? — **No, not overall**

| vs dependency | global | per-line |
|---|---|---|
| pooled Pearson | 0.9885 | 0.9851 |
| pooled Spearman | 0.9499 | **0.8705** |
| per-gene median r | 0.9037 | **0.9113** |
| per-cell-line median r | 0.9929 | 0.9867 |

*(`outputs/tables/DepMapVariablyEssential/dependency_vs_posterior_global_vs_perline.tsv`)*

Per cell line, the per-line posterior is closer to dependency on only **17.4 %** of lines
(median Δr = **−0.005**; `cmp_6c_did_perline_help.png`).

**Interpretation.** Per-line calibration slightly *improves* per-gene profile agreement
(each gene's cross-line shape is better preserved: 0.904 → 0.911) but *degrades* pooled rank
agreement (Spearman 0.950 → 0.870). The reason is exactly the design tradeoff: with a global
fit the same score maps to the same probability everywhere, so a global ranking is coherent;
per-line, `P` becomes **line-relative** (the same `x` means different things in different
lines), which disrupts the global rank ordering. **The global fit remains the better proxy
for DepMap's globally-consistent dependency**; the per-line track is valuable mainly for
exposing per-screen heterogeneity, not as a drop-in replacement.

---

## 9. Reproduce

From the repo root, with `PYTHONPATH=.`:

```bash
# 1. Global posterior  (~80 s; writes the global CSV + meta.json)
PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/transform_geneeffect_to_posterior.py

# 2. Per-cell-line posterior  (~5 min; writes the per-line CSV + params.tsv + meta.json)
PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/transform_geneeffect_to_posterior.py --per-line

# 3. Comparison notebook  (produces all cmp_*.png figures and the summary tables)
jupyter nbconvert --to notebook --execute --inplace \
  apps/DepMapVariablyEssential/notebooks/compare_dependency_vs_posterior.ipynb

# Tests
PYTHONPATH=. pytest apps/DepMapVariablyEssential/tests/test_mixture_kde_posterior.py
```

Useful flags: `--dry-run` (fit + report, no write), `--fit-cohort myeloid` (calibrate the
global fit on the myeloid cohort), `--thin-line global` (per-line fallback for thin lines).

---

## 10. Design decisions & caveats

- **Reuse over reimplementation.** `f_E`/`f_N`/`π_E`/`b0` come from `decision_boundaries.py`
  verbatim, so the posterior is coherent with the boundary engine and byte-faithful to the
  validated `"mixture_kde"` configuration.
- **Serialization.** Outputs are CSV (mirrors `CRISPRGeneDependency.csv`, loadable
  everywhere) because `pyarrow`/`fastparquet` are not installed in this environment.
- **Global vs per-line `P` are different quantities.** Global `P` is comparable across lines;
  per-line `P` is line-relative. Compare like with like.
- **Thin lines.** Per-line fitting needs enough controls per line (`min_controls`, default
  30 — a KDE wants more than a Gaussian's two moments). On 25Q3 every line clears this (0
  thin); sparser screens would be guarded to a NaN row or the pooled global fallback.
- **Robustness.** A duplicate cell-line index fails fast; the coverage guard is positional
  (index-label-agnostic). One bad line never aborts the sweep (fits are caught per line).
- **Cost.** Global fit ≈ 80 s; per-line ≈ 5 min for 1186 independent fits (serial;
  `--n-jobs` enables joblib parallelism).

---

## 11. References

- Code: [`modules/mixture_kde_posterior.py`](../modules/mixture_kde_posterior.py),
  [`scripts/transform_geneeffect_to_posterior.py`](../scripts/transform_geneeffect_to_posterior.py)
- Notebook: [`notebooks/compare_dependency_vs_posterior.ipynb`](../notebooks/compare_dependency_vs_posterior.ipynb)
- Tests: [`tests/test_mixture_kde_posterior.py`](../tests/test_mixture_kde_posterior.py)
- Boundary math reused: [`docs/boundary_methods.md`](boundary_methods.md)
- Downstream consumer: `modules/posterior_variability.py` scores a posterior matrix
  (e.g. the output of `transform_effect_matrix`) for variable essentiality — it takes
  the posterior as its only input and gates on the built-in `P = 0.5` boundary.
