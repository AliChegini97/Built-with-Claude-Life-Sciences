# Variability Engine — Module Schema and Workflow

This document is a complete reference for the shared engine that turns raw CRISPR
gene-effect scores into the **boundaries**, **overlap scores**, and **final variability
ranking** consumed by the boundary-based (Static, Dynamic) and PCA-family (PCA, RPCA,
PPCA) algorithms. It documents every public and private feature, the formulas behind
them, the end-to-end data flow, and recommended use cases.

The engine spans **two modules**: the **decision-boundary** functions (§3–§5) live in
[`modules/decision_boundaries.py`](../modules/decision_boundaries.py); the **scoring**
functions (§6–§9: the uniform reference, overlap metrics, per-gene metrics, ranking)
live in [`modules/legacy_variability.py`](../modules/legacy_variability.py), which also
re-exports the boundary functions for backward compatibility.

For the complete reference on how `b0`/`b1`/`b2` are computed — every setting
(the `b0` crossing strategies, the `midpoint` and `posterior` bands, and the
posterior priors and density families) with its formula — see the companion doc
[`boundary_methods.md`](boundary_methods.md).

---

## 1. What this module does

A *variably essential* gene is non-essential in some cell lines (effect score
near `0`) and essential in others (near `-1`). To score that behavior the module
provides three capabilities:

1. **Boundary calibration** — from gold-standard control genes, locate the
   essentiality crossover `b0` and the transition band `[b2, b1]` on the effect
   axis.
2. **Per-gene metric computation** — for every gene, measure how its
   across-cell-line distribution straddles the band (Overlap), how dispersed it
   is (Std), and how uniform it is (Uniformity).
3. **Ensemble ranking** — combine the three metrics into a single `score_`.

The module is deliberately *pluggable*: boundary placement and overlap scoring
are each chosen from a named registry, so algorithms select behavior by string.

```mermaid
flowchart TD
    Controls["Control effect scores<br/>df_noness, df_ess"] --> CB["calculate_boundaries()"]
    Population["Gene-effect population<br/>(optional, mixture prior)"] -.-> CB
    CB --> B0["b0 (crossover)"]
    CB --> Band["b1 (upper), b2 (lower)"]
    Matrix["Gene-effect matrix<br/>(cell lines x genes)"] --> CVM["calculate_variability_metrics()"]
    Band --> CVM
    Ref["get_uniform_reference()<br/>uniform reference vector"] --> CVM
    CVM --> Metrics["Per-gene: Mean, Std, Overlap, Uniformity"]
    Metrics --> RS["rank_and_score()"]
    RS --> Score["score_ (final variability rank)"]
```

---

## 2. End-to-end workflow

A typical algorithm (e.g. Static/Dynamic) calls the module in three steps:

```python
from apps.DepMapVariablyEssential.modules.decision_boundaries import calculate_boundaries
from apps.DepMapVariablyEssential.modules.legacy_variability import (
    get_uniform_reference, calculate_variability_metrics, rank_and_score,
)

# 1. Calibrate boundaries from control gene effect scores.
b0, b1, b2 = calculate_boundaries(df_noness, df_ess, method="midpoint")

# 2. Score every gene against the band over the target cell lines.
s_vector = get_uniform_reference()
metrics_df = calculate_variability_metrics(
    gene_effect_df, cell_line_ids, b1, b2, s_vector, overlap_metric="alpha"
)

# 3. Rank and combine into the final score_.
ranked_df = rank_and_score(metrics_df)
```

The PCA family (PCA/RPCA/PPCA) uses only step 1, then centers its matrix on the
band midpoint `(b1 + b2) / 2` before dimensionality reduction.

```mermaid
flowchart LR
    subgraph step1 [Step 1: Boundaries]
        direction TB
        median["medians anchor the<br/>search interval"] --> cdi["b0 = posterior decision<br/>boundary (P=0.5)"]
        cdi --> band["band method -> b1, b2"]
    end
    subgraph step2 [Step 2: Per-gene metrics]
        direction TB
        overlap["Overlap (alpha/beta)"]
        std["Std"]
        unif["Uniformity (Wasserstein)"]
    end
    subgraph step3 [Step 3: Ranking]
        direction TB
        ranks["fractional ranks"] --> ens["mean -> score_"]
    end
    step1 --> step2 --> step3
```

---

## 3. Density estimation primitives

### 3.1 `approxfun_density(x)` — KDE as a callable

Evaluates a Gaussian KDE on a `GRID_POINTS`-point grid
spanning `[min(x) - 3·bw, max(x) + 3·bw]` and returns a linear-interpolation
function (`GRID_POINTS` is read from `local_config.yaml` → `VARIABILITY.GRID_POINTS`,
default 1024, via `_grid_points()`; it is the single knob for every density/crossing
grid). Uses SciPy's `'silverman'` bandwidth selector (Silverman's Rule). Out-of-range queries return `NaN`.

**Use case.** The density backbone for the KDE family (`posterior_model="kde"`) —
the `b0` crossing, the band, and the mixture prior. Returns a vectorized callable
`f(x)`; query it on any grid.

---

## 4. The crossover `b0`

### 4.1 `kde_density_crossing(df_noness, df_ess, interval)`

Finds where the non-essential and essential densities **genuinely cross** inside
`interval` — a true sign change of `f_noness(x) − f_ess(x)`, not a least-squares
minimum (which can settle in a shared tail or pin to an edge). The search:

1. Build both KDEs via `approxfun_density`.
2. Scan a `GRID_POINTS`-point grid (default 1024); record every sign change,
   linearly interpolated.
3. Among crossings, return the one where the **smaller** of the two densities is
   largest (the real overlap region, not a tail brush).
4. Fallbacks: if no KDE crossing, use the analytic Gaussian crossing
   (`_gaussian_density_crossing`); if that also fails, return the interval
   midpoint.

**Use case.** The **KDE family's** equal-density crossing — the `b0` anchor for the
KDE family and for the `midpoint` method. `calculate_boundaries` reaches it through
`posterior_decision_boundary` (§4.3), which returns it unchanged at the equal prior
and shifts it under a non-equal prior. Robust default; no tuning needed.

### 4.2 `_gaussian_density_crossing(df_noness, df_ess, lo, hi)` (private)

Closed-form fallback: equates two Gaussian log-densities, giving a quadratic
`a x² + b x + c = 0`. Returns the in-range root nearest the mean midpoint, or
`None`. Degenerate `sigma ≤ 0` returns `None`.

**Use case.** Internal robustness net for `kde_density_crossing`. It is
also the mathematical sibling of the posterior cutoff: with equal priors at
`q = 0.5`, the posterior quadratic has identical roots.

### 4.3 `posterior_decision_boundary(df_noness, df_ess, pi_e, interval, posterior_model="kde")`

The actual `b0`: the posterior **decision boundary** `P(essential | x) = 0.5` of the
chosen density family, equivalent to `LLR(x) = -ln(pi_E / pi_N)`. It is the `q = 0.5`
contour of the *same* posterior the band uses (`_model_posterior_roots`). It takes the
family's equal-density crossing (`_equal_density_crossing`) as the anchor and:

- with `pi_e == 0.5` returns that crossing **unchanged**, and
- with a non-equal `pi_e` returns the family's `P = 0.5` root nearest the anchor — the
  crossing shifted by the prior (lower essential prior → `b0` toward the essential
  side, higher → toward the non-essential side).

`posterior_model` defaults to `"kde"`, so a direct caller gets the legacy KDE
crossing; `calculate_boundaries` passes the posterior method's own family (default
`"gaussian"`). So `b0` depends on the **prior** and the **family**, not on the band
method. `calculate_boundaries` resolves `pi_e` and the family once and reuses them for
both `b0` and the band, so `b0`, `b1`, `b2` are a coherent set of posterior contours
at `0.5`, `1 - p`, and `p`. Byte-identity **under the equal prior**: the KDE family —
and the midpoint method — reproduce the legacy `b0`. See
[`boundary_methods.md`](boundary_methods.md) §3.4.

**Use case.** Called by `calculate_boundaries`; you normally do not call it directly.

---

## 5. Transition-band boundaries `b1`, `b2`

`b0` is the decision point; `b1 > b0` (toward non-essential) and `b2 < b0`
(toward essential) bracket the **ambiguous band** `[b2, b1]` a variably essential
gene must straddle across cell lines. The band is produced by a **named method**
from the `BOUNDARY_METHODS` registry.

### 5.1 `calculate_boundaries(df_noness, df_ess, method="midpoint", **method_params)`

The public entry point. It:

1. Anchors the search interval at the control **medians**
   `mu_non = median(df_noness)`, `mu_ess = median(df_ess)`.
2. Resolves the **density family** (`posterior_model`, or the `posterior_likelihood`
   alias; default `"gaussian"`) and the prior `pi_e = _estimate_prior(..., posterior_model)`
   **once**, then computes `b0 = posterior_decision_boundary(..., pi_e, interval, posterior_model)`
   (§4.3) — the family's `P(essential | x) = 0.5` contour. The **posterior** method
   uses its own family for `b0`; the **midpoint** method forces `posterior_model="kde"`,
   so under its default equal prior its `b0` is the legacy KDE crossing.
3. Dispatches to the chosen band function, reusing the same `pi_e`:
   `b1, b2 = get_boundary_method(method)(df_noness, df_ess, b0, mu_non, mu_ess, pi_e=pi_e, **method_params)`.

Returns `(b0, b1, b2)`. Extra `method_params` (e.g. `posterior_tail`,
`posterior_model`/`posterior_likelihood`, `posterior_prior`, `population`) are
forwarded verbatim.

### 5.2 `BOUNDARY_METHODS` / `get_boundary_method(method)`

The registry mapping `"midpoint"` and `"posterior"` to their band functions.
`get_boundary_method` raises `ValueError` listing valid names on an unknown key.

**Use case.** The extension point: register a new band strategy by adding it to
`BOUNDARY_METHODS`; every algorithm can then select it by string.

### 5.3 `_band_midpoint(...)` — method `"midpoint"` (default)

Geometric halving between `b0` and each median anchor:

\[
b_1 = \frac{\mu_{\text{non}} + b_0}{2}, \qquad
b_2 = \frac{\mu_{\text{ess}} + b_0}{2}.
\]

Simple, robust, variance-agnostic. Ignores extra kwargs so callers can forward
posterior parameters uniformly.

**Use case — recommended default.** Use when you want the legacy, fully
reproducible behavior, or when control sets are small/noisy and you do not want
the band to depend on fitted dispersion.

### 5.4 `_band_posterior(...)` — method `"posterior"`

Places boundaries where the **posterior probability of essentiality** reaches a
tail level `p = posterior_tail`:

- `b1` = root of `P(ess | x) = p` on the side `x > b0`,
- `b2` = root of `P(ess | x) = 1 − p` on the side `x < b0`,

choosing the root nearest `b0` when several exist. The posterior is

\[
P(\text{ess}\mid x) = \frac{\pi_E\, f_E(x)}{\pi_E\, f_E(x) + \pi_N\, f_N(x)},
\]

with prior `pi_E` from `posterior_prior` and class likelihoods `f_E`/`f_N` from the
density family `posterior_model`. Parameters:

| Parameter | Default | Meaning |
| --------- | ------- | ------- |
| `posterior_tail` | `0.1` | Tail level `p` in `(0, 0.5)`; smaller → wider, stricter band. |
| `posterior_model` | `"gaussian"` | Density family: `"gaussian"` (closed-form), `"kde"`, `"skewnorm"`, `"t"` (grid roots). Drives `b0`, the band, and the `"mixture"` prior. |
| `posterior_likelihood` | — | Back-compat alias for `posterior_model` (`"gaussian"`/`"kde"`). |
| `posterior_prior` | `"equal"` | `pi_E` source: `"equal"`, `"controls"`, `"mixture"` (weight fit under `posterior_model`), the pinned `"mixture_gaussian"`/`"mixture_kde"`/`"mixture_skewnorm"`/`"mixture_t"`, or a float in `(0,1)`. |
| `population` | `None` | Flattened gene-effect scores for any `"mixture*"` prior. |

**Fallbacks** (always yield a valid `b2 < b1`): degenerate `sigma` or invalid
`posterior_tail` → full midpoint band; KDE build failure → midpoint band; a side
with no admissible root → that side's midpoint value; final `b2 ≥ b1` →
midpoint band.

**Use case.** Use `"posterior"` when controls are well-sampled and you want a
**variance-calibrated** band (the band tightens when controls are clean and
well-separated). Defaults (`equal` prior + Gaussian family) reproduce the original posterior
exactly. See [`boundary_methods.md`](boundary_methods.md) for prior/family
guidance.

### 5.5 Posterior internals (private)

- `_class_densities(model, df_noness, df_ess)` → `(f_N, f_E)`: fit each control class
  with the chosen family — `"gaussian"` `N(μ,σ)`, `"kde"` (`approxfun_density`),
  `"skewnorm"` (skew-normal MLE), `"t"` (Student-t, `df=4`). A degenerate/failed
  per-class fit falls back to a Gaussian for that class. This one family feeds `b0`,
  the band, and the mixture prior.
- `_estimate_prior(posterior_prior, df_noness, df_ess, population, posterior_model="gaussian")`
  → `pi_E`: `"equal"`→`0.5`; `"controls"`→`n_E/(n_E+n_N)`; float→itself; and the
  mixture strategies, which share **one** estimator — `"mixture"` fits the family from
  `posterior_model`, while `"mixture_gaussian"`/`"mixture_kde"`/`"mixture_skewnorm"`/
  `"mixture_t"` pin the family. Any failure (or missing `population` for a `"mixture*"`
  prior) → `0.5`.
- `_fit_mixing_weight(f_noness, f_ess, population)` → `pi_E`: fixed-component EM MLE
  for the essential mixing weight under given class densities (concave → global MLE;
  deterministic; subsamples `population` to 100k, seed 42). `_prior_mixture(model, ...)`
  wraps it with `_class_densities`.
- `_posterior_crossing_gaussian(mu_n, sigma_n, mu_e, sigma_e, q, prior_logodds=0.0)`:
  Gaussian quadratic `A x² + B x + C(q) = 0` with

\[
A=\tfrac{1}{2\sigma_N^2}-\tfrac{1}{2\sigma_E^2},\;
B=\tfrac{\mu_E}{\sigma_E^2}-\tfrac{\mu_N}{\sigma_N^2},\;
C(q)=\tfrac{\mu_N^2}{2\sigma_N^2}-\tfrac{\mu_E^2}{2\sigma_E^2}+\ln\tfrac{\sigma_N}{\sigma_E}-\operatorname{logit}(q)+L,
\]

  where `L = prior_logodds = ln(pi_E/pi_N)`. Default `L = 0` is byte-identical to
  the equal-prior form.
- `_posterior_crossing_density(f_noness, f_ess, pi_e, q, lo, hi)`: generic grid
  sign-change roots of `g_q(x) = pi_E f_E(x)(1−q) − pi_N f_N(x) q` for **any** density
  callables (KDE / skew-normal / Student-t). `_posterior_crossing_kde(...)` is the KDE
  wrapper around it.
- `_model_posterior_roots(model, df_noness, df_ess, pi_e, q, lo, hi)`: one dispatch —
  Gaussian quadratic / KDE / generic solver by family — used by both `b0` (`q=0.5`)
  and the band (`q=p`, `1−p`), so they always share a model.
- `_equal_density_crossing(model, ...)` and `_admissible_window(df_noness, df_ess)`:
  the family's equal-prior `b0` anchor, and the shared (control range ± 1σ) search
  window.

---

## 6. The uniform reference

### `get_uniform_reference()`

Returns a vector of uniformly distributed random numbers in the range `[-sqrt(3), sqrt(3)]` for the Uniformity metric. The size of the vector is read from `local_config.yaml` (`VARIABILITY.UNIFORM_REFERENCE_SIZE`), defaulting to 1000. It uses `numpy.random.uniform` with a fixed seed (`123`) for reproducibility. The interval `[−√3, √3]` is the support of a
zero-mean, unit-variance uniform, matching the standardized gene-effect vectors.

**Use case.** Provides the `s_vector` argument for
`calculate_variability_metrics`. Call once and reuse across genes/algorithms.

---

## 7. Overlap metrics

The Overlap metric quantifies how much of a gene's across-cell-line distribution
falls inside the band `[b2, b1]`. Pluggable via the `OVERLAP_METRICS` registry.

### 7.1 `overlap_metric_alpha(value, b1, b2)` — method `"alpha"` (default)

Fraction inside the band, with a centering penalty when occupancy is low:

\[
s_1 = \frac{\#\{b_2 < v < b_1\}}{n}, \qquad
\text{score} =
\begin{cases}
s_1 & s_1 > 0.25 \\[4pt]
s_1 - \dfrac{\big|\bar v - \tfrac{b_1+b_2}{2}\big|}{|b_1 - b_2|} & \text{otherwise.}
\end{cases}
\]

The penalty `s2` down-weights genes whose mean sits far from the band center
(i.e. consistently essential or consistently non-essential), even if a few points
land in the band.

**Use case — recommended default.** Cheap, interpretable, and the metric used in
the validated pipeline. Good general-purpose choice.

### 7.2 `overlap_metric_beta(value, b1, b2)` — method `"beta"`

KDE density-mass ratio inside the band:

\[
\text{score} = \frac{\int_{b_2}^{b_1} \hat f(v)\,dv}{\int_{-\infty}^{\infty}\hat f(v)\,dv},
\]

clipped to `[0, 1]`, using a Silverman-bandwidth `gaussian_kde`. Invalid inputs
(`< 2` points, non-finite boundaries, zero variance, KDE failure) return `NaN`.

**Use case.** A smoother, density-based alternative less sensitive to exact point
counts. Prefer when per-gene sample sizes are moderate-to-large and you want a
continuous occupancy measure; note it returns `NaN` for degenerate genes (which
then rank last).

### 7.3 `OVERLAP_METRICS` / `get_overlap_metric(overlap_metric)`

Registry mapping `"alpha"`/`"beta"` to functions; unknown names raise
`ValueError`. Same extension pattern as `BOUNDARY_METHODS`.

---

## 8. Per-gene metrics

### `calculate_variability_metrics(gene_effect_df, cell_line_ids, b1, b2, s_vector, overlap_metric="alpha")`

For each gene column, over the selected `cell_line_ids` (NaNs dropped per gene):

| Metric | Definition | Intuition |
| ------ | ---------- | --------- |
| `Mean` | mean effect | central essentiality |
| `Std`  | sample std (`ddof=1`) | dispersion across cell lines |
| `Overlap` | selected overlap metric on `[b2, b1]` | band occupancy / boundary crossing |
| `Uniformity` | `wasserstein_distance(z, s_vector)` | distance of the standardized gene from a uniform; lower = more uniform/spread |

where `z = (gene_effects − mean) / std` (zeros if `std == 0`). Genes with `< 2`
non-NaN observations get all-`NaN` metrics. Output columns: `gene_i` (1-indexed,
R-compatible), `SYMBOL`, `NCell`, `Mean`, `Std`, `Overlap`, `Uniformity`.

**Use case.** Step 2 of the boundary-based algorithms (Static/Dynamic). `b1`/`b2` come
from `calculate_boundaries`; `s_vector` from `get_uniform_reference`.

---

## 9. Final ranking

### `rank_and_score(df)`

Converts the raw metrics into a single score via three **fractional ranks**
(each `rank / N`):

- `overlap_rank` — Overlap ascending (less overlap → lower rank value),
- `std_rank` — Std ascending,
- `uniformity_rank` — Uniformity **descending**,

then

\[
\texttt{score\_} = \frac{\text{overlap\_rank} + \text{std\_rank} + \text{uniformity\_rank}}{3}.
\]

Stable sorts (seeded by `gene_i`) keep ties reproducible.

**Interpretation & use case.** `score_` is the final ensemble variability score
used downstream (lower vs higher orientation depends on the consuming script,
which applies sign/inversion before GSEA). This is the terminal step for Static/Dynamic.

---

## 10. Feature catalogue (quick reference)

| Symbol | Kind | Role |
| ------ | ---- | ---- |
| `approxfun_density` | helper | KDE callable |
| `_class_densities` | private | fit `(f_N, f_E)` per class for a family (gaussian/kde/skewnorm/t) |
| `_gaussian_density_crossing` | private | analytic Gaussian equal-density crossing |
| `kde_density_crossing` | public | KDE-family equal-density crossing (`b0` anchor; midpoint `b0`) |
| `_equal_density_crossing` | private | family's equal-prior `b0` anchor (dispatch) |
| `_admissible_window` | private | shared (control range ± 1σ) search window |
| `posterior_decision_boundary` | public | `b0` = family's `P(essential\|x)=0.5` contour (prior-shifted) |
| `_estimate_prior` | private | resolve `pi_E` (equal / controls / mixture[_family] / float) |
| `_fit_mixing_weight` / `_prior_mixture` | private | fixed-component mixing-weight MLE under a family |
| `_posterior_crossing_gaussian` | private | Gaussian posterior quadratic roots |
| `_posterior_crossing_density` | private | generic grid posterior roots (any density) |
| `_posterior_crossing_kde` | private | KDE posterior roots (wrapper) |
| `_model_posterior_roots` | private | per-family root dispatch (shared by `b0` + band) |
| `_band_midpoint` | private | `"midpoint"` band |
| `_band_posterior` | private | `"posterior"` band |
| `BOUNDARY_METHODS` / `get_boundary_method` | registry | select band method |
| `calculate_boundaries` | public | `(b0, b1, b2)` entry point |
| `get_uniform_reference` | public | uniform reference vector |
| `overlap_metric_alpha` | public | `"alpha"` overlap (count + penalty) |
| `overlap_metric_beta` | public | `"beta"` overlap (density ratio) |
| `OVERLAP_METRICS` / `get_overlap_metric` | registry | select overlap metric |
| `calculate_variability_metrics` | public | per-gene Mean/Std/Overlap/Uniformity |
| `rank_and_score` | public | ensemble `score_` |

---

## 11. Recommended configurations

| Goal | Recommended call |
| ---- | ---------------- |
| Reproduce the validated baseline | `calculate_boundaries(...)` (midpoint) + `overlap_metric="alpha"` |
| Variance-calibrated band, well-sampled controls | `method="posterior", posterior_tail=0.1` (Gaussian family, equal prior) |
| Controls suspected non-Gaussian (skew/heavy tail) | `method="posterior", posterior_model="kde"` (or `"skewnorm"`/`"t"`) |
| Encode a known essential base rate | `method="posterior", posterior_prior=<float>` (externally justified) |
| Coherent data-driven prior from a two-class population | `method="posterior", posterior_model="kde", posterior_prior="mixture", population=<scores>` (recommended; KDE = non-parametric) |
| Smooth, density-based overlap on larger cohorts | `overlap_metric="beta"` |

**Cautions.**

- A `"mixture*"` prior estimates `pi_E` from the population, so it **shifts `b0`**
  (and `b1`/`b2`) toward the essential side when `pi_E < 0.5`. On DepMap this is a
  coherent, controlled shift (the band stays tight; the gene ranking moves only
  slightly), not a distortion — see §4.5.5 of
  [`boundary_methods.md`](boundary_methods.md). Validate that the population is
  genuinely two-class, or pass an explicit float for a pinned base rate.
- `b0` is **independent of the band method** but depends on the **density family** and
  the **prior**: it is the family's `P(essential|x)=0.5` contour, which **shifts with a
  non-equal `posterior_prior`**. The KDE family (and the `midpoint` method) reproduce
  the legacy KDE crossing; the default Gaussian family's `b0` is the Gaussian crossing.
  See §4.3 and `boundary_methods.md` §3.4.
- `overlap_metric_beta` returns `NaN` for degenerate genes, which then sort to
  the bottom in `rank_and_score`.

---

## 12. Reproducibility notes

- Standard deviations use `ddof=1` throughout (sample std), matching the R
  pipeline.
- The uniform reference vector is generated in-memory on each call with NumPy
  (`np.random.seed(123)`, drawn over `[-sqrt(3), sqrt(3)]`); it is not persisted.
- The `"mixture*"` priors are deterministic — the fixed-component mixing-weight EM
  uses no RNG; its only stochastic step, subsampling the population to 100k, is seeded
  (`np.random.default_rng(42)`). Callers should pool the cohort in a stable (`sorted`)
  order so that subsample is reproducible.
- The default boundary (`"midpoint"`) and default overlap (`"alpha"`) paths are
  byte-identical to the original implementation.
