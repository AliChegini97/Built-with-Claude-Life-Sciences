# Posterior-Transform Variable-Essentiality Scoring

Method reference for [`modules/posterior_variability.py`](../modules/posterior_variability.py)
— the redesign of the 1-D likelihood method ([`likelihood_1d_variability.py`](../modules/likelihood_1d_variability.py),
kept as the legacy baseline in the main pipeline). Instead of hard-thresholding each
cell line's log-likelihood ratio and taking the Shannon entropy of the binary states,
this module keeps the **continuous per-line posterior** `P(essential | x)` and scores
each gene's cross-line variability with a **pluggable registry** of statistics.

Notation: the input is a posterior matrix $P \in [0,1]^{\,n \times p}$ with $n$ cell
lines (rows) and $p$ genes (columns); $P_{ig} = P(\text{essential}\mid x_{ig})$ is the
probability that gene $g$ is essential in line $i$. Write a gene's column as the vector
$\mathbf{P}_g = (P_{1g},\dots,P_{ng})$; `NaN` entries (unmeasured line/gene pairs) are
skipped everywhere.

---

## 1. The central idea: two orthogonal axes

A **variably essential** gene must *cross the essentiality boundary* — essential
(`P ≈ 1`) in some lines and non-essential (`P ≈ 0`) in others — rather than merely
having a wide or ambiguous distribution. Two failure modes must be rejected:

- **"death vs. more death"** — a gene lethal in *every* line. On the raw gene-effect
  scale its magnitude still varies, but the posterior transform *saturates* it to
  `P ≈ 1` in every line, so it has (correctly) near-zero cross-line structure.
- **pan-non-essential** — a gene inert in every line (`P ≈ 0`).

The module keeps these two concerns on **separate axes**:

1. a **gate** — a hard "must cross the boundary" filter (Section 3), and
2. a **score** — a continuous ranking statistic chosen from a registry (Section 4).

Keeping them separate means the gate guarantees the biology (a real crossing) while the
score is free to rank *how interesting* the crossing is, and the two can be studied and
swapped independently.

**Single input.** This module takes an already-computed posterior matrix as its only
data input — it does **not** see gene-effect scores or control gene sets and does not fit
the transform. Build the posterior upstream (e.g.
[`mixture_kde_posterior.transform_effect_matrix`](../modules/mixture_kde_posterior.py),
or inject DepMap's released `CRISPRGeneDependency.csv`) and hand it in. Whatever the
source, the posterior is calibrated so that **`P = 0.5` is the essentiality boundary
`b0`** on every cell line — which is why no boundary is estimated here.

---

## 2. Workflow

```mermaid
flowchart TD
    P["Posterior matrix P(essential&#124;x)<br/>cell lines x genes, values 0 to 1"]

    P --> GC["<b>gate_counts</b>(P, tail)<br/>n_ess, n_non, n_valid"]
    P --> SC["<b>scorer</b> = SCORE_METHODS[method]<br/>raw per-gene score s_g"]

    GC --> GM{"<b>gate_mask</b><br/>n_ess &ge; k AND n_non &ge; k"}

    SC --> COMB["combine (compute_posterior_variability):<br/>final_g = s_g if gate passes, else 0"]
    GM --> COMB

    COMB --> OUT["<b>Posterior_&lt;method&gt;</b> per-gene ranking<br/>higher = more variably essential"]

    P -.-> DIAG["quality flags (separate axis):<br/>within_gene_modality<br/>leave_lines_out_stability<br/>beta_u_epsilon_stability"]
```

The gate counts and the scorer are both derived from the same posterior matrix; the gate
mask filters the scorer's output; the diagnostics (Section 6) are computed independently
and are never folded into the score.

---

## 3. The gate — "must cross the boundary"

### 3.1 Thresholds (`gate_thresholds`)

Because the posterior is calibrated, `b0 = 0.5` by construction. The gate places a
**symmetric fixed margin** around it, controlled by a single knob `tail` $\in (0, 0.5)$
(default `0.1`):

$$
p_{\text{non}} = \texttt{tail}, \qquad p_{\text{ess}} = 1 - \texttt{tail}
\qquad (\text{default } 0.1 \text{ and } 0.9).
$$

A line is **confidently non-essential** for gene $g$ when $P_{ig} \le p_{\text{non}}$ and
**confidently essential** when $P_{ig} \ge p_{\text{ess}}$; the open interval
$(p_{\text{non}}, p_{\text{ess}})$ is an undecided dead-band that counts toward neither
side.

### 3.2 Counts (`gate_counts`)

Per gene, over the *finite* lines:

$$
n^{\text{ess}}_g = \sum_i \mathbf{1}\!\left[P_{ig} \ge p_{\text{ess}}\right],\qquad
n^{\text{non}}_g = \sum_i \mathbf{1}\!\left[P_{ig} \le p_{\text{non}}\right],\qquad
n^{\text{valid}}_g = \sum_i \mathbf{1}\!\left[P_{ig}\ \text{finite}\right].
$$

`NaN` posteriors fail both comparisons and are not counted as valid.

### 3.3 Mask (`gate_mask`)

The two-sided gate at strictness $k$ (default `3`):

$$
G_g \;=\; \big(n^{\text{ess}}_g \ge k\big)\ \wedge\ \big(n^{\text{non}}_g \ge k\big).
$$

Requiring **both** sides is what enforces a genuine crossing: a death-vs-death gene has
$n^{\text{non}}_g \approx 0$ and a pan-non-essential gene has $n^{\text{ess}}_g \approx 0$,
so both fail regardless of how variable they look. $k$ sets how many lines each side must
have to count as a real subtype.

---

## 4. The scoring registry

Every scorer has the uniform signature `scorer(post_df, gate_df, eps) -> pd.Series`
(one value per gene, **higher = more variably essential**) and is resolved by name from
`SCORE_METHODS` via `get_score_method`. The committed default is `"bimodal"`. The eight
scorers fall into three families — **shape** (reads the whole cross-line distribution),
**spread** (a single dispersion number), and **count** (functions of the gate counts).

### 4.1 `bimodal` — bimodality coefficient *(default)*

Sarle's bimodality coefficient of the per-line posterior:

$$
\text{BC}_g \;=\; \frac{\gamma_g^{2} + 1}{\kappa_g},
$$

where $\gamma_g$ is the sample **skewness** and $\kappa_g$ the sample **kurtosis**
(non-excess; the code adds $3$ to pandas' excess kurtosis). $\text{BC}$ rises as mass
concentrates at *both* extremes: a Bernoulli two-point split $\to 1$, the uniform $\to
5/9 \approx 0.555$ (the classical bimodality cutoff), a Gaussian $\to 1/3$. It is
**moment-based and epsilon-free** (no rail clip). Genes with fewer than 3 finite lines or
zero variance score $0$. This is the default because it reads the two-subtype *shape*
directly rather than a summary.

### 4.2 `beta_u` — Beta method-of-moments U-ness

Fit a Beta$(\alpha,\beta)$ to the clipped posterior $\tilde P_{ig} = \operatorname{clip}(P_{ig}, \epsilon, 1-\epsilon)$
by method of moments — with mean $m_g$ and population variance $v_g$,

$$
c_g = \frac{m_g(1-m_g)}{v_g} - 1,\qquad
\alpha_g = m_g\, c_g,\qquad
\beta_g = (1-m_g)\, c_g,
$$

then score **U-ness** (mass pushed to both rails):

$$
u_g \;=\; -\big(\ln \alpha_g + \ln \beta_g\big).
$$

$u_g$ is large when both shape parameters are small, i.e. a U-shaped (bimodal-at-the-rails)
distribution. It is **epsilon-sensitive by construction** — the clip $\epsilon$ and the
posterior floor move the rails — so it should always be paired with the
`beta_u_epsilon_stability` quality flag (Section 6.3), and is *not* the shipped default.

### 4.3 `posterior_std` — standard deviation

A plain symmetric-spread baseline:

$$
\sigma_g \;=\; \sqrt{\tfrac{1}{n}\textstyle\sum_i (P_{ig} - \bar P_g)^2}\qquad(\text{ddof}=0).
$$

Interpretable but it *buries rare hits* (a 4-line crossing has small $\sigma$) and does
not distinguish a bimodal split from a graded ramp of equal variance. Kept for comparison.

### 4.4 `entropy` — Shannon entropy of the **mean**

The soft analog of the legacy Likelihood1D entropy. With $\bar P_g$ the per-gene mean
posterior and $H(p) = -p\log_2 p - (1-p)\log_2(1-p)$ the binary entropy,

$$
H^{\text{mean}}_g \;=\; H(\bar P_g).
$$

⚠️ **Known limitation.** This is the entropy *of the mean*, so it peaks whenever the
average posterior is $\approx 0.5$ and **cannot tell a genuine crossing from a
uniformly-ambiguous gene**: a clean split (half `P≈1`, half `P≈0`) and a flat gene (every
line `P≈0.5`) both have $\bar P_g \approx 0.5$ and both score $\approx 1$. Section 4.5 is
the cross-line fix.

### 4.5 `cross_line_entropy` — Jensen–Shannon divergence / mutual information

The **genuine cross-line entropy**: the Jensen–Shannon divergence of the per-line
Bernoulli posteriors (uniform line weights), equivalently the **mutual information**
between essentiality and cell-line identity, in bits:

$$
\text{JS}_g \;=\; \underbrace{H\!\big(\bar P_g\big)}_{\text{marginal uncertainty}}
\;-\; \underbrace{\frac{1}{n}\sum_i H\!\big(P_{ig}\big)}_{\text{avg.\ within-line uncertainty}}
\;=\; I(\text{essential};\,\text{line}).
$$

It is the entropy *decomposition* across lines: how many bits knowing the line tells you
about essentiality. High $\iff$ essentiality is strongly line-dependent (a real crossing).
Crucially it fixes the Section 4.4 flaw — subtracting the within-line entropy sends the
flat/ambiguous gene to $\approx 0$ (its within-line entropy is already $\approx 1$ bit)
while leaving a clean crossing at $\approx 1$ bit; pan-essential and pan-non genes also
score $\approx 0$ (their marginal entropy is $\approx 0$). Bounded in $[0,1]$ bit; genes
with fewer than 3 finite lines score $0$.

> **Balance bias.** Binary entropy peaks at $\bar P_g = 0.5$, so `cross_line_entropy`
> (like the whole entropy family and `count_min`/`count_product`) is maximized by a
> *balanced* 50/50 split — a 20/20 crossing outranks a 4/37 rare crossing. Pair it with
> the gate and the `count_ess` effect-size axis to keep rare subtypes visible.

Observed on the synthetic archetypes (see the tests), contrasting the two entropies:

| archetype | `entropy` (mean) | `cross_line_entropy` |
|---|---|---|
| clean crossing (10/14) | 0.98 | **0.78** |
| rare crossing (4/20) | 0.68 | 0.53 |
| graded ramp | **1.00** | 0.25 |
| **flat / ambiguous** | **1.00** | **0.07** |
| death-vs-death | 0.22 | 0.01 |
| pan-non-essential | 0.22 | 0.01 |

### 4.6 `count_min`, `count_product`, `count_ess` — functions of the gate counts

Ranking statistics built directly from the Section 3.2 counts:

$$
\text{count\_min}_g = \min\!\big(n^{\text{ess}}_g, n^{\text{non}}_g\big),\qquad
\text{count\_product}_g = n^{\text{ess}}_g \cdot n^{\text{non}}_g,\qquad
\text{count\_ess}_g = n^{\text{ess}}_g.
$$

`count_min` and `count_product` are **balance-biased** (maximized at a 50/50 split) — kept
as honest comparison competitors. `count_ess` is the **effect-size axis**: how many lines
are confidently essential, interpretable and epsilon-free, and *not* balance-biased — it
is the natural partner to the balance-biased scorers for surfacing rare-but-strong subtypes.

### 4.7 Choosing a scorer

| scorer | family | reads | balance-biased | epsilon-free | note |
|---|---|---|---|---|---|
| `bimodal` | shape | full distribution | no | ✅ | **default** |
| `beta_u` | shape | full distribution | no | ❌ (flag it) | pair with §6.3 |
| `cross_line_entropy` | shape (info) | full distribution | **yes** | ✅ | JS / mutual information |
| `entropy` | spread | mean only | yes | ✅ | legacy analog; §4.4 caveat |
| `posterior_std` | spread | dispersion | no | ✅ | buries rare hits |
| `count_min` | count | gate counts | **yes** | ✅ | competitor |
| `count_product` | count | gate counts | **yes** | ✅ | competitor |
| `count_ess` | count | gate counts | no | ✅ | effect-size axis |

---

## 5. Top-level entry point (`compute_posterior_variability`)

```
compute_posterior_variability(posterior_matrix, method="bimodal", k=3,
                              tail=0.1, eps=1e-3, gate=True, gate_df=None)
```

The composition of Sections 3–4:

$$
\text{final}_g \;=\;
\begin{cases}
s_g & \text{if } \texttt{gate} \text{ and } G_g \ \ (\text{gate passes})\\[2pt]
s_g & \text{if not } \texttt{gate}\\[2pt]
0   & \text{otherwise},
\end{cases}
\qquad s_g = \text{scorer}_{\texttt{method}}(P)_g .
$$

It forms `gate_df = gate_counts(P, tail)` (unless a precomputed one is passed — do this to
sweep many `method` variants over one posterior), applies the named scorer, reindexes to
the gene axis filling missing with $0$, and — when `gate=True` — zeroes genes that fail
$G_g$. Returns a per-gene `pd.Series` named `Posterior_<method>`, higher = more variably
essential.

### 5.1 Gated-on-top ranking (the caller's pattern)

Hard-zeroing every non-crossing gene ties the tail and blinds a downstream GSEA. The
comparison script therefore evaluates the scorer **ungated** (a continuous value for every
gene) and then lifts the gated genes above the whole non-gated block by a full span:

$$
\text{rank}_g \;=\; s_g \;+\; \big(\max_h s_h - \min_h s_h + 1\big)\cdot \mathbf{1}[G_g].
$$

This keeps a real crossing on top, preserves a continuous tail for GSEA to read, and
correctly demotes the gate-failing (death-vs-death / pan-\*) genes below the entire gated
block. It lives in the script, not the module, so the module's contract stays a clean
per-gene score.

---

## 6. Quality-flag helpers (separate from the score, by design)

These report honestly on a gene's *robustness*; at small cohort sizes formal significance
for a rare (<~ $k$-line) subtype is underpowered regardless of the null, so they are
diagnostics to calibrate empirically, not calibrated p-values.

### 6.1 `within_gene_modality` — 1-vs-2-component BIC

A within-gene test of whether the per-line **posterior** values are better explained by
one Gaussian or two, using a fast 1-D two-component fit (best threshold split over the
sorted values) as a stand-in for a full GMM:

$$
\text{BIC}(1) = -2\,\hat\ell_1 + 2\ln n,\qquad
\text{BIC}(2) = -2\,\hat\ell_2 + 5\ln n,\qquad
\text{score} = \text{BIC}(1) - \text{BIC}(2),
$$

with $2$ parameters for one Gaussian ($\mu,\sigma$) and $5$ for two ($\mu_{1,2},
\sigma_{1,2}$, one weight). The two-component log-likelihood maximizes over split points
$j$:

$$
\hat\ell_2 = \max_{j}\ \Big[\, \ell_{\mathcal N}(x_{1:j}) + \ell_{\mathcal N}(x_{j+1:n})
 + j\ln\tfrac{j}{n} + (n-j)\ln\tfrac{n-j}{n} \,\Big],
$$

where the last two terms are the mixture-weight contribution. Higher score $\Rightarrow$
two components (bimodal) favored. Returns `NaN` for fewer than `min_lines` (default 6)
values.

### 6.2 `leave_lines_out_stability` — fragility flag

The fraction of leave-`drop`-lines-out resamples in which a gene **still passes the gate**
(recomputed on the retained lines, on the posterior scale):

$$
\text{stability}_g \;=\; \frac{1}{T}\sum_{t=1}^{T} \mathbf{1}\!\left[\, n^{\text{ess}}_g(S_t)\ge k \ \wedge\ n^{\text{non}}_g(S_t)\ge k \,\right],
$$

with each $S_t$ a uniform subset of $n-\texttt{drop}$ lines. Low $\Rightarrow$ the crossing
rests on a handful of lines. It is a *stability* diagnostic, not a significance test
(resampling the observed data cannot separate real from noise). The leave-out design is
preferred over the with-replacement bootstrap at small cohort sizes (no duplicate-line
distortion of the integer counts).

### 6.3 `beta_u_epsilon_stability` — clip-robustness flag for `beta_u`

The minimum pairwise Spearman correlation of the gated Beta-U ranking across the clip
values in `eps_list` (on the top-`top_n` genes at the middle $\epsilon$). Near $1.0$ = the
ranking is robust to the clip; well below $1.0$ = the Beta-U ordering is driven by the
nuisance clip and `beta_u` should not be shipped as the default.

---

## 7. Output contract & determinism

- Every scorer and `compute_posterior_variability` return a per-gene `pd.Series` indexed
  by `posterior_matrix.columns`, oriented **higher = more variably essential**; the
  top-level output is named `Posterior_<method>`.
- Genes with fewer than 3 finite lines (or zero variance, for the shape scorers) score
  $0$; `NaN` is never leaked (final `fillna(0)`).
- All statistics are deterministic given the posterior matrix; the only randomness is in
  `leave_lines_out_stability`, which is seeded (`seed=42`).

---

## 8. Design notes

- **The posterior is built upstream.** The module is deliberately agnostic to how `P` is
  produced; the myeloid script builds it with the mixture-KDE transform
  ([`docs/mixture_kde_posterior.md`](mixture_kde_posterior.md)). The transform's **prior**
  matters: the biologically-correct **mixture prior** ($\pi_E$ the data-driven essential
  base rate) systematically lowers `P` versus an equal prior, which tightens the essential
  side of the gate — an intended calibration, not a bug.
- **Balance bias vs effect size.** The entropy family and `count_min`/`count_product`
  reward 50/50 splits; the gate plus `count_ess` are the counterweights that keep rare
  strong subtypes visible. No single scorer is both balance-fair and rare-sensitive, which
  is why the registry exists and the variants are compared downstream.
- **Nothing here mutates `likelihood_1d_variability.py`**, which remains a first-class
  algorithm in the main comparison pipeline.

---

## 9. References

- Code: [`modules/posterior_variability.py`](../modules/posterior_variability.py)
- Driver + variant sweep: [`scripts/compare_posterior_variability_myeloid.py`](../scripts/compare_posterior_variability_myeloid.py)
- Notebook: [`notebooks/compare_posterior_variability_myeloid.ipynb`](../notebooks/compare_posterior_variability_myeloid.ipynb)
- Tests (synthetic-archetype blind validation): [`tests/test_posterior_variability.py`](../tests/test_posterior_variability.py)
- Upstream posterior: [`docs/mixture_kde_posterior.md`](mixture_kde_posterior.md)
- Legacy baseline it redesigns: [`docs/likelihood_1d_variability.md`](likelihood_1d_variability.md)
