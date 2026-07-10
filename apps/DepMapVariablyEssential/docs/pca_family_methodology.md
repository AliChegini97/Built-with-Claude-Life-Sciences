# The Dimensionality-Reduction (PCA) Family for Variably Essential Genes

This document is the complete method reference for **Group 2** of the variability
engine — the PCA family in
[`modules/normalized_pca_variability.py`](../modules/normalized_pca_variability.py):
**PCA**, **Robust PCA (RPCA)**, and **Probabilistic PCA (PPCA)**. All three share the
same pipeline shape (normalize → decompose → score genes from the loadings) and
differ only in the decomposition. On top of that shared shape the module exposes two
orthogonal *scoring* knobs — an **aggregation** method and a **component-selection**
method — from which we build a small set of comparable **variants**.

Notation: the target sub-matrix is $X \in \mathbb{R}^{n \times p}$ with $n$ cell lines
(rows / samples) and $p$ genes (columns / features).

---

## 1. Why dimensionality reduction (and its central trap)

A variably essential gene must **cross the essentiality boundary** — non-essential
(effect $\approx 0$) in some lines and essential (effect $\approx -1$) in others —
rather than merely having a wide distribution. Unsupervised variance methods happily
reward pan-essential genes that swing between "lethal" and "hyper-lethal" ("death vs.
more death"), which is *not* selective vulnerability. The PCA family is therefore run
on data **normalized around the biological boundary** (Section 2), so the structure it
captures is variance *relative to the essential/non-essential transition*, and the
scoring rewards genes that load strongly on that structure.

---

## 2. Normalization (shared by all three)

Two independent flags control normalization; together they define the "input" axis of
the variants.

**Centering/Shifting** (`centralize`):

$$
\tilde{X}_{ig} =
\begin{cases}
X_{ig} - \overline{X_{\cdot g}} & \text{standard mean-centered (}\texttt{centralize=True}\text{)}\\[4pt]
X_{ig} - v & \text{constant shift (}\texttt{centralize=} v \text{, where } v \text{ is numeric)}\\[4pt]
X_{ig} - c_i & \text{per-cell-line shift (}\texttt{centralize=} \mathbf{c} \text{, where } \mathbf{c} \text{ is a vector of length } n\text{)}
\end{cases}
$$

The `centralize` parameter dictates how the data is zero-centered before decomposition. A vector shift (per cell line) allows for flexible, biologically-motivated normalization (like subtracting cell-line specific essentiality midpoints computed by the caller) rather than fixing it to each gene's mean.

**Scaling** (`scale`, default `True`): divide each gene by its sample standard
deviation $\hat{\sigma}_g$ (unbiased, `ddof=1`), i.e. work in $z$-scores. With
`scale=False` the decomposition is on the covariance scale. Genes with zero variance
(or, for PPCA, all-NaN) are dropped.

> **Why not `sklearn.decomposition.PCA`?** `PCA.fit()` subtracts the *feature means*
> internally, which algebraically **cancels** any custom offset we applied via `centralize`.
> We therefore decompose with an **uncentered** SVD (Section 3.1), which preserves the
> custom offset. This is the reason the module never calls `sklearn` PCA.

---

## 3. The three decompositions

### 3.1 PCA — exact truncated SVD

We compute a truncated SVD of the normalized matrix **without re-centering**:

$$
\tilde{X} = U \Sigma V^{\top}, \qquad
\Sigma = \operatorname{diag}(\sigma_1 \ge \sigma_2 \ge \dots), \qquad
V \in \mathbb{R}^{p \times K}.
$$

The right singular vectors $V$ are the gene **loadings**; the per-component explained
variance ratio is

$$
\omega_k \;=\; \frac{\operatorname{Var}\big[(U\Sigma)_{\cdot k}\big]}{\sum_j \operatorname{Var}\big[X_{\cdot j}\big]} .
$$

This matches `sklearn.decomposition.TruncatedSVD` semantics (no mean-centering) but is
computed with an **exact** solver (`numpy.linalg.svd`, LAPACK), implemented in
`_svd_loadings`.

> **Why exact and not the randomized solver.** `TruncatedSVD`'s default
> `algorithm="randomized"` is an *approximation* whose error depends on the **row
> (sample) order** of the input. On DepMap-scale data the trailing singular values are
> nearly tied (a near-degenerate subspace), and the randomized basis for that subspace
> rotated with row order — measured at $\sim 9\times10^{-2}$ swings in the loadings,
> enough to reorder genes run-to-run. Exact SVD is invariant to sample order to
> floating-point precision ($\sim 10^{-14}$) and needs no seed. (Sorting the cohort
> only *masked* this by pinning one arbitrary approximation; the solver was the real
> fix.)

### 3.2 RPCA — Principal Component Pursuit (robust to outliers)

Standard PCA minimizes the squared Frobenius error and is easily "pulled" by a few
gross outliers (copy-number amplifications, off-target CRISPR effects). RPCA instead
models the matrix as a low-rank signal plus a **sparse** outlier matrix,

$$
M = L + S,
$$

and recovers them by **Principal Component Pursuit (PCP)**, the convex program

$$
\min_{L,S}\; \lVert L \rVert_{*} + \lambda \lVert S \rVert_{1}
\quad\text{s.t.}\quad L + S = M,
\qquad \lambda = \frac{1}{\sqrt{\max(n_1,n_2)}},
$$

where $\lVert L \rVert_{*}$ (nuclear norm) promotes low rank and $\lVert S \rVert_{1}$
promotes sparsity. We solve it with **ADMM**, iterating until $\lVert M-L-S\rVert_F /
\lVert M \rVert_F < \text{tol}$:

1. **Update $L$** (singular-value thresholding): $\;L_{k+1} = \mathcal{D}_{1/\mu}\!\left(M - S_k + \tfrac{1}{\mu} Y_k\right)$, where $\mathcal{D}_\tau$ SVD-shrinks singular values by $\tau$.
2. **Update $S$** (soft-thresholding): $\;S_{k+1} = \mathcal{S}_{\lambda/\mu}\!\left(M - L_{k+1} + \tfrac{1}{\mu} Y_k\right)$, where $\mathcal{S}_\tau$ shrinks each entry toward 0 by $\tau$.
3. **Update dual $Y$ and penalty $\mu$**: $\;Y_{k+1} = Y_k + \mu\,(M - L_{k+1} - S_{k+1})$, with $\mu$ increased geometrically.

The outliers are trapped in $S$; we then take the **exact truncated SVD of the clean
low-rank $L$** (Section 3.1) to get loadings and $\omega_k$. So the rankings reflect
systemic biological signal rather than isolated CRISPR artefacts.

### 3.3 PPCA — probabilistic PCA (native missing data)

PPCA models each observation as a latent linear-Gaussian generative process,

$$
x = W z + \mu + \varepsilon,\qquad z \sim \mathcal{N}(0, I),\quad \varepsilon \sim \mathcal{N}(0, \sigma^2 I),
$$

and fits $W$ (the loading matrix, `model.C`), $\mu$, $\sigma^2$ by **Expectation–
Maximization**. Its advantage: EM marginalizes over missing entries, so PPCA scores
**every** gene without dropping those with `NaN`s in the target cohort (PCA/RPCA drop
them). We use $|W|$ as loadings. **Note:** this `ppca` build reports `var_exp` as the
*cumulative* explained-variance curve (monotonic, can exceed 1), so we take first
differences to recover the per-component weights $\omega_k$ — matching the
per-component evr used by PCA/RPCA, and avoiding up-weighting the weaker components.

Because the `ppca` package initializes EM from NumPy's global RNG and exposes no
`random_state`, we seed (`np.random.seed(42)`) before the fit so `ppca_final_rank` is
reproducible. Note EM is non-convex, so the seed pins *one* local optimum (see
Section 9).

> **Note on warnings:** The `ppca` EM fit may occasionally throw `RuntimeWarning: divide by zero encountered in log` and `ComplexWarning: Casting complex values to real discards the imaginary part`. These are safe numerical precision artifacts (covariance matrix determinants nearing zero, and explained variances acquiring negligible imaginary components) and do not affect the successful completion or validity of the pipeline.

---

## 4. Aggregation: from loadings to a gene score

Given absolute loadings $v_k(g) = |V_{kg}|$ (for PPCA, $|W|$) and weights $\omega_k$ over
the retained components, two aggregations turn them into a per-gene variability score.
Both are implemented in `_aggregate_variability`.

### 4.1 `rank_mean` (default — original scoring)

Rank genes by loading within each component ($r_k(g) = 1$ for the largest $|v_k(g)|$),
then take the explained-variance-weighted mean rank:

$$
\text{score}_{\text{rank}}(g) \;=\; \frac{\sum_{k} \omega_k\, r_k(g)}{\sum_{k} \omega_k},
\qquad \text{smaller} \Rightarrow \text{more variable.}
$$

### 4.2 `communality` (new)

The explained-variance-weighted sum of **squared** loadings — the gene's projected
energy onto the retained subspace:

$$
\text{score}_{\text{comm}}(g) \;=\; \sum_{k} \omega_k\, v_k(g)^2,
\qquad \text{larger} \Rightarrow \text{more variable.}
$$

**Why communality is the more defensible aggregation.** Two failure modes of
`rank_mean` on trailing/near-degenerate components disappear:

1. **Basis (rotation) invariance.** When a set of components $B$ shares (near-)equal
   singular values, only their *span* is defined — the individual directions are an
   arbitrary rotation $Q$. Communality depends only on the span:

   $$
   \sum_{k\in B} (QV)_{kg}^2 \;=\; \sum_{k\in B} V_{kg}^2 \quad\text{for any orthogonal } Q,
   $$

   so it is unchanged by the arbitrary basis, whereas per-component ranks are not.
2. **Magnitude awareness.** `rank_mean` gives rank 1 to whichever gene *tops* a
   component — even a near-zero-variance noise component — modulated only by $\omega_k$.
   Communality weights by the squared *magnitude*, so a gene that merely leads a dead
   component contributes $\approx 0$ instead of a strong rank.

(The exact-SVD fix of Section 3.1 makes the ranking *deterministic*; communality makes
it *stable/meaningful* on the near-degenerate part.)

---

## 5. Component selection: how many components

The weights $\omega_k$ down-weight trailing components, but including pure-noise
components still injects basis-dependent wobble. `n_components` therefore accepts:

- **an integer** — a fixed $K$ (default 10), capped at $\min(n,p)-1$; or
- **`"auto"`** — **parallel analysis (Horn's method)**. Each gene column is permuted
  independently across cell lines to destroy cross-gene structure while preserving each
  gene's marginal distribution; we recompute the singular-value spectrum over
  `n_perm` permutations and retain components whose observed $\sigma_k$ beats the null:

  $$
  K_{\text{auto}} \;=\; \#\Big\{ k : \sigma_k \;>\; Q_{0.95}\big(\{\sigma_k^{(\text{perm})}\}\big) \Big\}.
  $$

  The permutations are seeded, so $K_{\text{auto}}$ is deterministic. For PPCA the null
  is run on a mean-imputed copy (`np.linalg.svd` needs a complete matrix) while the EM
  fit itself keeps the `NaN`s.

Parallel analysis does **not** assume the signal lives in PC1 — important here, since
PC1 often captures global screen depletion rather than selective essentiality.

---

## 6. Output contract

Every function returns, sorted most-variable-first,

```
['SYMBOL', '<family>_score', '<family>_final_rank']
```

where `<family>` ∈ {`pca`, `rpca`, `ppca`}, `_score` is the raw aggregate (Section 4),
and `_final_rank` is the fractional rank

$$
\text{final\_rank}(g) = \frac{\text{position}(g)}{p} \in (0, 1],\qquad \textbf{small = most variable.}
$$

The comparison pipeline consumes `<family>_final_rank` and feeds GSEA the inverted
score $1 - \text{final\_rank}$ (so the most-variable genes rank highest). Because the
contract is identical across aggregations and component-selection modes, **every
variant is plug-compatible** with `process_and_run_gsea`.

---

## 7. Variants & naming scheme

A variant label is `<FAMILY>[_<norm>][_<agg>][_<sel>]`, with modifier tags appended in a
**fixed canonical order** so labels are unique and sortable. An omitted tag = the
default, so a bare family name reproduces the previous production output exactly.

| Slot | Tag | Meaning | Param |
|---|---|---|---|
| family | `PCA` / `RPCA` / `PPCA` | decomposition | (the three functions) |
| norm-center | `mid` | custom offset | e.g. `centralize=midpoint_array` |
| norm-scale | `cov` | unscaled / covariance | `scale=False` |
| aggregation | `comm` | communality (Section 4.2) | `aggregation="communality"` |
| selection | `pa` | parallel-analysis $K$ (Section 5) | `n_components="auto"` |

Canonical order: **norm-center → norm-scale → aggregation → selection** → e.g.
`PCA_mid_comm_pa`.

### Core variant set (enumerated inline in `scripts/compare_all_algorithms_myeloid.py`)

Three unchanged baselines + six new columns, isolating the robustness axes:

| Label | center | scale | aggregation | $K$ | note |
|---|---|---|---|---|---|
| `PCA` / `RPCA` / `PPCA` | mean | z | rank-mean | 10 | baseline (= previous output) |
| `PCA_comm` / `RPCA_comm` / `PPCA_comm` | mean | z | **communality** | 10 | new |
| `PCA_comm_pa` / `RPCA_comm_pa` / `PPCA_comm_pa` | mean | z | **communality** | **PA** | new |

The variant list lives inline as a `pca_variants` list — add a row (label suffix +
kwargs) to compare more. Optional ablations (`_pa`, `_mid`, `_cov`, `_mid_comm_pa`) use
the same tags and are available by adding rows.

> **A second labeling scheme.** The all-cells sweep
> (`scripts/compare_pca_algorithms_all_cells.py`) and the posterior-transform comparison
> (Section 8) enumerate the *full grid* with a more explicit tag scheme
> `<FAMILY>_<CENT>_<SCALE>_N<K>_<AGG>`, where `CENT ∈ {CT, CF, Cb0g, Cb0c}` (mean-centre /
> no-centre / global-`b0` scalar / per-cell-line-`b0` vector — the four `centralize`
> forms of Section 2), `SCALE ∈ {ST, SF}` (`scale` True/False), `N10`/`Nauto` (fixed
> `K=10` / parallel analysis), and `AGG ∈ {rank_mean, comm}`. It denotes the same
> functions and knobs as the table above, just spelled out per-axis.

---

## 8. Posterior-transform variants and reduced-grid selection

The family can be run on a **probability** matrix in place of raw GeneEffect: the
mixture-KDE posterior $P(\text{essential}\mid x)$ (see
[`mixture_kde_posterior.md`](mixture_kde_posterior.md)), where the essential/non-essential
transition is at $P = 0.5$ rather than at a computed effect-scale boundary $b_0$. This has
one clean consequence for the normalization axis of Section 2.

**The boundary-centering options collapse.** On the posterior, $P = 0.5$ **is** the
boundary on every cell line — by construction, for both the global fit and an independent
per-cell-line fit. So the two `centralize` forms that on GeneEffect require a *computed*
boundary — the global scalar $b_0$ (`Cb0g`) and the per-cell-line vector $\mathbf{b_0}$
(`Cb0c`) — both reduce to the **same constant shift** $\texttt{centralize} = 0.5$. No
boundary is estimated on the transformed matrix; `Cb0g ≡ Cb0c ≡` (constant-0.5 shift),
while `CT` (mean-centre) and `CF` (no-centre) are unchanged. This is why the
posterior-transform comparison never recomputes a boundary.

**Reduced grid, effect side reused.** Running all 64 grid variants twice is wasteful, so
the comparison uses the **8 cluster representatives** (the `is_representative` rows of
`PCA_Variant_Clusters.tsv`, one per cluster from Part III / §15 of the all-cells notebook)
and **reuses their effect-side results verbatim** — PCA is *not* re-run on gene effects.
Each representative is then re-run on the global *and* per-cell-line posterior matrices.

**Selecting the least control-confounded variant.** A selective method should not be
driven by the two *control* gene sets we can name in advance — common-essential and
non-essential. We therefore rank a variant by their summed enrichment,

$$
\text{ctrl\_NES} \;=\; \text{NES}_{\text{essential}} + \text{NES}_{\text{non-essential}},
\qquad \text{lower} \Rightarrow \text{cleaner},
$$

and take the three lowest (**SSD is deliberately excluded** — this scores a variant only
by how little control signal it carries, the same control-NES-minimising rule as §15 of
the all-cells notebook; §15 additionally **clips each NES at the null** — `max(NES,0)` — so a
control pinned to the `NES = −1.0` floor cannot *buy down* the other, whereas here the
**global-posterior arm is already floor-free** by construction, see below). The ranking is done on the **global posterior** arm: it is the
more robust transform (below) *and* the only arm whose two control NES are free of the
`NES = −1.0` floor degeneracy, so a *degenerate* anti-enriched fit cannot win the race (on
the effect / per-line arms several variants sit at that floor for a control set). The three
survivors are all **global-`b0`-centred, standardized PCA**:

| Rank | Variant | ctrl_NES (global) |
|---|---|---|
| 1 | `PCA_Cb0g_ST_Nauto_rank_mean` | ≈ 1.76 |
| 2 | `PCA_Cb0g_ST_Nauto_comm` | ≈ 1.95 |
| 3 | `PCA_Cb0g_ST_N10_rank_mean` | ≈ 2.30 |

They share the *input* axis (centre at the boundary, standardize) and differ only in
aggregation / component count — i.e. the **normalization**, not the aggregation, is what
buys the low control confounding.

**Caveat — per-cell-line calibration is not a free upgrade.** At the marginal-variance
level the global and per-line posteriors reshape identically (pan-essential
"death-vs-more-death" genes demoted, boundary-crossing genes promoted), but combined with
per-gene **scaling** the per-line transform *degenerates* the standardized (`ST`) variants:
`PCA_Cb0g_ST_N10_rank_mean`, `RPCA_Cb0g_ST_N10_comm` and `RPCA_Cb0c_ST_N10_rank_mean` push
their SSD set to the `NES = −1.0` floor under per-line. On this objective the **global
posterior is the more robust transform**, consistent with the per-line fit being more
line-relative.

Produced by [`scripts/compare_posterior_transform_on_pca.py`](../scripts/compare_posterior_transform_on_pca.py)
and visualized in
[`notebooks/compare_posterior_transform_on_pca.ipynb`](../notebooks/compare_posterior_transform_on_pca.ipynb)
(§8 emits `Posterior_Transform_PCA_TopVariants.tsv`).

---

## 9. Determinism & caveats

**Deterministic by construction.** Cohort/gene intersections are `sorted(...)`, the SVD
is exact, PPCA's EM is seeded, and parallel-analysis permutations are seeded. A diff in
any PCA-family column across runs is a regression, not noise.

**Open caveats (tracked in [`.claude/notes/gmm-ppca-em-robustness.md`](../../../.claude/notes/gmm-ppca-em-robustness.md)):**

- **PPCA is a non-convex EM fit.** Seeding pins one local optimum reproducibly, but not
  robustly; multiple restarts (best marginal likelihood) would be the robustness fix.
- **PPCA + parallel analysis** selects $K$ from a mean-imputed null, an approximation of
  the incomplete-data spectrum. `PPCA_comm` (fixed $K$) avoids this if it matters.
- Communality + parallel analysis together are the intended robust variant, but the
  final word is empirical — the comparison table (with an added top-$N$ stability
  metric) is what decides which variant to trust for the biology (RARS2 / mt-aaRS /
  mitoribosome enrichment).
