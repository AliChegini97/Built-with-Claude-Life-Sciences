# Boundary Methods: `b0`, `b1`, `b2`

This document is the complete reference for how the three essentiality
boundaries on the CRISPR gene-effect axis are computed:

- **`b0`** — the crossover between the two control densities.
- **`b1`** — the upper transition boundary (toward non-essential).
- **`b2`** — the lower transition boundary (toward essential).

All of it is implemented in
[`modules/decision_boundaries.py`](../modules/decision_boundaries.py) (re-exported
from `legacy_variability.py` for backward compatibility) and reached through a single
entry point, `calculate_boundaries(df_noness, df_ess, method=..., **method_params)`. `b0` is the **posterior decision boundary**
`P(essential | x) = 0.5` (§3.4). The band method places `b1`/`b2` around it,
selected by `method` (`"midpoint"` default or `"posterior"`).

For the `"posterior"` method one **density family** governs everything. A single
knob, `posterior_model` (`"gaussian"` default, `"kde"`, `"skewnorm"`, `"t"`; the
legacy `posterior_likelihood` is an accepted alias, §4.6), fits the two class
likelihoods `f_E`/`f_N` to the controls and feeds them to **all three** boundaries
*and* the data-driven prior — so `b0`/`b1`/`b2` are one coherent posterior. The
method is further tuned by a **prior** (`posterior_prior`, §4.5 — the source of
π_E: `"equal"`, `"controls"`, a `"mixture"` weight-fit under the model, or a float)
and a **tail level** (`posterior_tail`, §4.3). The prior is resolved **once** and
reused for both `b0` and the band; `b0` is the model's own `P = 0.5` contour, so it
shifts with a non-equal prior. The default `"midpoint"` method is untouched — its
`b0` uses the KDE family and, under its default equal prior, is the legacy KDE
density crossing (§3.1–3.3), byte-identical to the legacy behaviour.

The rest of this doc walks through every setting and its formula: §1 the model,
§2 the search interval, §3 the `b0` strategies, §4 the two `b1`/`b2`
methods with all their sub-settings, §5 fallbacks, §6 the code map, §7 usage,
§8 tests.

---

## 1. Background: what `b0`, `b1`, `b2` are

Each variability algorithm fits the two control populations on the CRISPR gene
effect axis (more negative = more essential):

- **Non-essential controls** — genes expected to be inert when knocked out;
  effect scores cluster near `0`.
- **Essential controls** — common essential genes; effect scores cluster
  near `-1`.

From these we derive three scalars on the effect axis:

| Symbol | Meaning |
| ------ | ------- |
| `b0`   | **Crossover.** The point where the two control densities cross — the natural decision boundary between "looks non-essential" and "looks essential". |
| `b1`   | **Upper boundary** (toward non-essential, `b1 > b0`). Genes above `b1` are confidently non-essential. |
| `b2`   | **Lower boundary** (toward essential, `b2 < b0`). Genes below `b2` are confidently essential. |

They are always ordered `b2 < b0 < b1`. The open interval `(b2, b1)` is the
**transition band** — the ambiguous zone a variably essential gene must straddle
across cell lines. The band width `b1 - b2` directly controls how strict the
"must cross the boundary" criterion is (see the "Death vs. More Death" artifact
in the app README).

The control score arrays fed to `calculate_boundaries` are pooled once by
`compute_boundaries_from_sets(effect_df, cohort_cell_lines, ess_genes,
non_ess_genes, ...)`, which flattens `effect_df.loc[cohort, ess_genes]` (and the
non-essential set), drops `NaN`s, and — for any `"mixture*"` prior — also pools the
full cohort matrix as the `population` array whose class balance the prior
estimates (§4.5).

---

## 2. The `b0` search interval

Both control sets are first summarized by their **robust centers** (medians):

$$
\mu_N^{\text{med}} = \operatorname{median}(X_N), \qquad
\mu_E^{\text{med}} = \operatorname{median}(X_E).
$$

`b0` is searched **only inside the interval between these two medians**,
`[lo, hi] = sorted(μ_E^med, μ_N^med)`. Restricting the search here is what keeps
the crossover in the genuine overlap region instead of wandering into a shared
low-density tail. If `hi <= lo` (degenerate, equal medians) the interval
midpoint `(lo + hi) / 2` is returned directly.

---

## 3. Computing `b0` (the crossover)

`b0` is the **posterior decision boundary** `P(essential | x) = 0.5` of the chosen
density family — the `q = 0.5` contour of the *same* posterior the band uses (§3.4).
Every family first needs an **equal-density crossing** as its anchor (the `q = 0.5`
contour at the equal prior, where `f_E = f_N`). For the **KDE** family — and for the
**midpoint** method's `b0` — that anchor is `kde_density_crossing(df_noness, df_ess,
interval)`, which tries three strategies **in order** (§3.1–3.3) and returns the
first that succeeds; the strategy actually used is printed at runtime. The **Gaussian**
family uses the analytic crossing (§3.2); the **skew-normal** / **Student-t** families
use the densest-overlap crossing of their fitted class densities
(`_equal_density_crossing`). §3.4 then shifts that anchor by the prior.

### 3.1 Empirical KDE sign-change crossing (primary)

Both control sets are turned into smooth densities with a Silverman-bandwidth
Gaussian KDE (`approxfun_density`), evaluated on a `GRID_POINTS`-point grid across
`[lo, hi]` (`GRID_POINTS` is read from `local_config.yaml` → `VARIABILITY.GRID_POINTS`,
default 1024; it is the single knob for every density/crossing grid). Let

$$
d(x) = f_N(x) - f_E(x)
$$

be the difference of the non-essential and essential densities. A **crossing**
is any grid interval where `d` changes sign (`d(x_i)·d(x_{i+1}) < 0`), located
precisely by linear interpolation:

$$
x_c = x_i + \frac{d(x_i)}{d(x_i) - d(x_{i+1})}\,(x_{i+1} - x_i).
$$

When several crossings exist, the one in the **densest overlap** is chosen —
i.e. the crossing maximizing `min(f_N(x_c), f_E(x_c))` — because a true decision
boundary sits where *both* populations still have real mass, not in a sparse
tail. This is the crossing used in the overwhelming majority of cohorts.

### 3.2 Analytic Gaussian crossing (fallback)

If the empirical KDEs never cross inside `[lo, hi]`, each control set is modeled
as a Gaussian — $\mathcal{N}(m_N, s_N^2)$ and $\mathcal{N}(m_E, s_E^2)$ with
sample mean/std (`ddof=1`) — and `b0` is the analytic equal-density crossing,
i.e. the root of $f_N(x) = f_E(x)$. Equating the two Gaussian log-densities
gives a quadratic $a x^2 + b x + c = 0$ with

$$
a = \frac{1}{2 s_E^2} - \frac{1}{2 s_N^2}, \quad
b = \frac{m_N}{s_N^2} - \frac{m_E}{s_E^2}, \quad
c = \frac{m_E^2}{2 s_E^2} - \frac{m_N^2}{2 s_N^2} - \ln s_N + \ln s_E .
$$

Of the in-range roots, the one nearest the mean of the two means
$(m_N + m_E)/2$ is returned (`_gaussian_density_crossing`). Returns nothing if
either $s \le 0$, the discriminant is negative, or no root lands in `[lo, hi]`.

### 3.3 Interval midpoint (last resort)

If neither a KDE crossing nor an in-range Gaussian root exists, `b0` falls back
to the plain interval midpoint `(lo + hi) / 2`.

### 3.4 Posterior shift: `b0` as the decision boundary `P(essential | x) = 0.5`

The anchor above is the **equal-density crossing** — where `f_N(x) = f_E(x)`, i.e.
where the log-likelihood ratio `LLR(x) = log f_E − log f_N` is zero. That is exactly
the posterior decision boundary **under an equal prior**. With a non-equal prior
$\pi_E$, `P(essential | x) = 0.5` moves to where $\pi_E f_E(x) = (1-\pi_E) f_N(x)$:

$$ \mathrm{LLR}(x) \;=\; \log\frac{1-\pi_E}{\pi_E} \;=\; -L, \qquad L=\log\frac{\pi_E}{1-\pi_E}. $$

`posterior_decision_boundary(df_noness, df_ess, pi_e, interval, posterior_model)`
implements this **for the chosen family**: it takes that family's equal-density
crossing as the anchor and, when $\pi_E \neq 0.5$, returns the $P = 0.5$ root nearest
it — computed by the *same* solver the band uses (`_model_posterior_roots`), so `b0`
and the band share one model. A lower essential prior pushes `b0` toward the essential
side, a higher one toward the non-essential side.

`b0` therefore depends on the **prior** and the **model**, not on the `b1`/`b2` band
method. `b0`, `b1`, `b2` are a coherent set of posterior contours at $0.5$, $1-p$, and
$p$ under one family. Two byte-identity guarantees hold **under the equal prior** (the
default): the **midpoint** method uses the KDE crossing for `b0` (a non-equal prior
would shift it too, via the same mechanism), and the **KDE family** reproduces the
legacy `b0` exactly. (The default Gaussian family's equal-prior `b0` is the *Gaussian*
crossing — a small, deliberate shift from the old KDE-only `b0`.)

---

## 4. Computing `b1` / `b2` (the transition band)

The band method is chosen by `method` and resolved through the
`BOUNDARY_METHODS` registry (`get_boundary_method`). Both methods receive `b0`,
the two control arrays, and the two **median anchors** `mu_non = μ_N^med`,
`mu_ess = μ_E^med`.

### 4.1 Method `"midpoint"` (geometric halving — default)

The legacy/default band places each boundary at the geometric midpoint between
the crossover and that side's median anchor:

$$
b_1 = \frac{\mu_N^{\text{med}} + b_0}{2}, \qquad
b_2 = \frac{\mu_E^{\text{med}} + b_0}{2}.
$$

Simple and robust, but **purely geometric**: it ignores the *spread* (variance)
of each control population. Two cohorts with the same medians but very different
control dispersions get the same band, even though the statistical confidence of
a call at a given effect score is very different. The band width is a fixed
fraction of the median separation rather than a reflection of how separable the
two populations actually are. This is the default and is preserved
byte-for-byte.

### 4.2 Method `"posterior"` — probabilistic model

Model each control population with a class likelihood $f_N$ (non-essential) and
$f_E$ (essential), fit to the labeled controls by the chosen density family
`posterior_model` (§4.6). The default family is **Gaussian**:

- Non-essential: $X \mid \text{non-ess} \sim \mathcal{N}(\mu_N,\ \sigma_N^2)$
- Essential: $X \mid \text{ess} \sim \mathcal{N}(\mu_E,\ \sigma_E^2)$

with $\mu$ = sample mean and $\sigma$ = sample standard deviation (`ddof=1`) of
the controls. (KDE, skew-normal, and Student-t families are also available — see
§4.6.) With priors
$\pi_E = P(\text{ess})$ and $\pi_N = P(\text{non-ess}) = 1-\pi_E$, the posterior
probability that a gene with effect score $x$ is essential is, by Bayes' rule,

$$
P(\text{ess} \mid x)
= \frac{\pi_E\, f_E(x)}{\pi_E\, f_E(x) + \pi_N\, f_N(x)}
= \sigma\big(\mathrm{LLR}(x) + L\big),
\qquad
\sigma(z) = \frac{1}{1 + e^{-z}},
$$

where the **log-likelihood ratio** and the **prior log-odds** are

$$
\mathrm{LLR}(x) = \ln \frac{f_E(x)}{f_N(x)},
\qquad
L = \ln \frac{\pi_E}{\pi_N}.
$$

The equal-prior case $\pi_E = \tfrac12$ gives $L = 0$ and recovers
$P(\text{ess}\mid x) = \sigma(\mathrm{LLR}(x))$. The prior is configurable
(§4.5).

### 4.3 Solving for a target posterior (Gaussian likelihood)

We place each boundary where the posterior reaches a chosen level
$P(\text{ess}\mid x) = q$. Inverting the sigmoid gives
$\mathrm{LLR}(x) = \operatorname{logit}(q) - L$ where
$\operatorname{logit}(q) = \ln\frac{q}{1-q}$. Expanding the Gaussian LLR turns
this into a **quadratic** in $x$:

$$
A\,x^2 + B\,x + C(q) = 0
$$

with coefficients

$$
\begin{aligned}
A &= \frac{1}{2\sigma_N^2} - \frac{1}{2\sigma_E^2}, \\[4pt]
B &= \frac{\mu_E}{\sigma_E^2} - \frac{\mu_N}{\sigma_N^2}, \\[4pt]
C(q) &= \frac{\mu_N^2}{2\sigma_N^2} - \frac{\mu_E^2}{2\sigma_E^2}
       + \ln\!\frac{\sigma_N}{\sigma_E} - \operatorname{logit}(q) + L.
\end{aligned}
$$

Only $C$ depends on the target $q$ and the prior $L$; $A$ and $B$ are fixed by
the fitted Gaussians. The prior simply shifts the constant term by $L$
(`prior_logodds` in the code); with equal priors $L=0$ and the formula is
identical to the original equal-prior version.

**Boundary assignment.** With tail level $p = $ `posterior_tail` (default
`0.1`):

- **`b1`** (upper, toward non-essential): the root of the $q = p$ equation lying
  on the side $x > b_0$. This is the point where a gene is only $p$ (10%) likely
  to be essential — i.e. confidently non-essential.
- **`b2`** (lower, toward essential): the root of the $q = 1 - p$ equation lying
  on the side $x < b_0$. This is the point where a gene is $1-p$ (90%) likely to
  be essential — i.e. confidently essential.

When more than one admissible root exists on a side, the one **nearest `b0`** is
chosen — this is the boundary continuously connected to the density crossing as
$p \to 0.5$, avoiding the spurious second root the quadratic can produce in a
distant tail. Shrinking `posterior_tail` toward `0` widens the band (stricter
crossing requirement); enlarging it toward `0.5` narrows the band toward `b0`.

### 4.4 Relationship to `b0` (the `q = 0.5` identity)

With **equal priors** ($L=0$) at $q = 0.5$, $\operatorname{logit}(0.5) = 0$, so
$C(0.5)$ is exactly the constant of the analytic equal-density crossing of the
two Gaussians. The posterior quadratic at $q=0.5$ therefore has the **same
roots** as the §3.2 Gaussian crossing (it is its negation). In other words, the
posterior boundary at $p = 0.5$ collapses onto the density crossing — the method
smoothly generalizes `b0` outward to confidence levels $p$ and $1-p$. This
identity is asserted in the test suite. (A non-equal prior shifts this crossing
by $L$, so it no longer coincides with `b0` — by design, since the prior
expresses that the two classes are not equally likely.)

### 4.5 Configurable prior ($\pi_E$)

The equal-prior assumption ($\pi_E = \tfrac12$) is convenient but rarely true:
essentiality is a *minority* outcome — most gene knockouts are tolerated.
`posterior_prior` selects the **source** of $\pi_E$; it enters the math only through
the single offset $L = \ln(\pi_E/\pi_N)$. It is resolved by
`_estimate_prior(posterior_prior, df_noness, df_ess, population, posterior_model)`,
which returns a scalar $\pi_E \in (0,1)$:

| `posterior_prior` | $\pi_E$ | detailed in |
| ----------------- | ------- | ----------- |
| `"equal"` (default) | $0.5$ | §4.5.1 |
| `"mixture"` | mixing-weight fit under the `posterior_model` family | §4.5.2 |
| `"mixture_gaussian"` / `"mixture_kde"` / `"mixture_skewnorm"` / `"mixture_t"` | the same weight fit, pinning the family regardless of `posterior_model` | §4.5.2 |
| `"controls"` | $n_E/(n_E+n_N)$ from control measurement counts | §4.5.3 |
| explicit `float` | the value itself | §4.5.4 |

The mixture strategies share **one** estimator (§4.5.2); they differ only in which
density family they fit. Any invalid or failed case falls back to $\pi_E = 0.5$; the
fallbacks and the (non-trivial) effect of the prior on the boundaries are in §4.5.5.

#### 4.5.1 `"equal"` — the neutral prior (default)

Returns $\pi_E = 0.5$ unconditionally, so $L = \ln(0.5/0.5) = 0$ and the prior
term drops out of every formula in §4.3 and §4.6. The posterior collapses to
$P(\text{ess}\mid x) = \sigma(\mathrm{LLR}(x))$, and the $q = 0.5$ boundary
coincides with `b0` (§4.4). This is the byte-identical original posterior path.

**Use it** when you have no external information about the class balance, or when
you want the band anchored symmetrically on the density crossing. It is the
default precisely because it makes the fewest assumptions.

#### 4.5.2 `"mixture"` — data-driven weight fit (coherent with the model)

A **data-driven** prior: estimate $\pi_E$ from the whole gene-effect population
instead of assuming it — using the **same class densities** the band and `b0` use.
`_estimate_prior` computes it as a fixed-component mixture weight:

1. Fit the class densities $f_E$, $f_N$ of the chosen family (`posterior_model`, or
   the family pinned by a `"mixture_<family>"` name) to the **labeled controls**
   `df_ess` / `df_noness` (`_class_densities`).
2. Take the `population` array — in the pipeline `compute_boundaries_from_sets`
   pools the **entire cohort effect matrix**, `effect_df.loc[cohort].values.flatten()`
   (~21M values for the full cohort). Drop non-finite values; if more than
   $100{,}000$ remain, subsample to $100{,}000$ with `np.random.default_rng(42)`.
3. Fit the single mixing weight $\pi$ maximizing the population likelihood
   $\prod_i [\pi f_E(x_i) + (1-\pi) f_N(x_i)]$. With the component densities fixed
   this is **concave in $\pi$**, so the fixed-component EM (E-step responsibilities
   $r_i = \pi f_E/(\pi f_E + (1-\pi) f_N)$; M-step $\pi \leftarrow \overline{r}$)
   converges to the global MLE (`_fit_mixing_weight`). Deterministic.
4. Guard: if $\pi \notin (0,1)$, `population` is `None`, or the fit raises, fall
   back to $\pi_E = 0.5$ (§4.5.5).

Because the density family is the one the boundaries use, $\pi_E$, `b0`, `b1`, `b2`
are all built from a **single generative model** — the coherence the old two-knob
design (a separate free population fit for the prior, a separate likelihood for the
band) lacked.

**The family variants.** `"mixture"` uses `posterior_model` (default Gaussian);
`"mixture_gaussian"` / `"mixture_kde"` / `"mixture_skewnorm"` / `"mixture_t"` pin the
family explicitly. The families differ only in how each control class is modeled:
Gaussian $N(\mu,\sigma)$; a KDE of the controls (non-parametric); a skew-normal fit
(captures asymmetry); or a Student-t fit ($\nu = 4$, heavy-tailed / robust to
outliers / CRISPR artefacts). The recommended data-driven default is
**`"mixture_kde"`** (non-parametric, no shape assumption). A degenerate per-class
fit falls back to a Gaussian for that class.

**On DepMap 25Q3** all four families return a *sensible, low* prior,
$\pi_E \approx 0.12$ (0.119–0.124 across gaussian / kde / skewnorm / t on the
all-lines cohort) — essentiality is rare, consistent with only ~10–14 % of
knockouts being lethal, and far below the equal prior's $0.5$. For the recommended
KDE default, $L = \ln(0.12/0.88) \approx -2.0$ (strongly **negative**). §4.5.5 shows how that
low prior slides the whole `b0`/`b1`/`b2` set toward the essential side (a coherent
shift, not a distortion). The pipeline exposes the families as the
`…_Posterior_MixPrior_{GMM,KDE,Skew,T}` comparison variants, and the
[`visualize_boundary_methods.ipynb`](../notebooks/visualize_boundary_methods.ipynb)
notebook walks through the mechanism visually.

#### 4.5.3 `"controls"` — control-set-size prior

Sets $\pi_E$ to the fraction of pooled control **measurements** that are
essential:

$$
\pi_E = \frac{n_E}{n_E + n_N}, \qquad
n_E = \lvert \text{df\_ess}\rvert,\ \ n_N = \lvert \text{df\_noness}\rvert,
$$

where $n_E$/$n_N$ are the counts of finite essential/non-essential control effect
values pooled over the cohort (genes × cell lines). If $n_E + n_N = 0$ or the
result leaves $(0,1)$, it falls back to $0.5$.

It is trivial to compute but reflects only the **relative sizes of the curated
control sets** (and their measurement coverage), not the true population balance.
On DepMap 25Q3 there are more essential than non-essential control measurements,
so $\pi_E \approx 0.63$ — i.e. it claims essentiality is the *majority* class, the
opposite of the mixture estimate. Use it only when the control sets are
deliberately sized to reflect the prior; otherwise it is a weak proxy.

#### 4.5.4 explicit `float` — user-specified prior

Passing a number uses it directly as $\pi_E$ after a strict check: it is cast with
`float(...)` and must be finite and strictly inside $(0,1)$. An out-of-range or
non-numeric float **falls back to $\pi_E = 0.5$** (with a warning), consistent with the
string strategies and the §4.5.5 fallback table.

**Use it** to inject an externally justified prior (e.g. a literature estimate of
the essential fraction, or a value transferred from a larger cohort) — pinning
$\pi_E$ to a known base rate rather than estimating it from the population. At the
same $\pi_E$ it places the boundaries identically to the `"mixture"` estimate
(§4.5.5).

#### 4.5.5 Fallbacks and the effect on the band

**Fallbacks.** Every strategy — including an explicit float — degrades to $\pi_E = 0.5$
on any failure (non-finite, outside $(0,1)$, a mixture-fit exception or non-convergence,
or a missing `population` for a `"mixture*"` prior), with a warning. A misconfigured
prior therefore never crashes the boundary computation — it quietly reverts to the
neutral prior.

**Effect on the boundaries.** The prior enters only through $L$. Because `b0`,
`b1`, and `b2` are the $P = 0.5$, $P = 1-p$, and $P = p$ contours of the **same**
posterior (§3.4, §4.3), changing the prior shifts all three **together**: lowering
$\pi_E$ (more negative $L$) slides the whole `[b2, b0, b1]` set toward the essential
side — with essentiality *a priori* rarer, a gene needs a more negative effect score
before each posterior level is reached — and raising $\pi_E$ slides it toward the
non-essential side. The shift is **smooth and monotonic** in $\pi_E$; the band
width `b1 - b2` stays in a narrow range (on DepMap, $\approx 0.25$–$0.39$ across
$\pi_E \in [0.05, 0.9]$).

For the DepMap `"mixture"` estimate $\pi_E \approx 0.12$, this moves `b0` from
$\approx -0.29$ to $\approx -0.48$ (all-cell-lines cohort, **Gaussian** family) while
keeping `b1` on the **near** posterior root ($\approx -0.33$, still negative); the
Gaussian band is $\approx 0.27$, *tighter* than its equal-prior band ($\approx 0.38$).
For the recommended **KDE** default the same shift instead moves `b0` $\approx -0.29
\to -0.50$ with a band $\approx 0.55$, slightly *wider* than the KDE equal band
($\approx 0.43$) — the density family, not the prior, decides whether the band
tightens or widens. The
resulting gene ranking is nearly unchanged from the equal prior (Spearman
$\approx 0.98$ on the Myeloid cohort), and the four mixture estimators
(GMM / KDE / skew-normal / Student-t) agree with one another to $\approx 0.9998$.
So a data-driven low prior is a **controlled, coherent** refinement — not an outlier.

> **Why this used to blow up.** Before `b0` became a posterior contour (§3.4) it was
> pinned to the prior-independent equal-density crossing. The control Gaussians have
> very asymmetric spreads (on DepMap, $\sigma_E \approx 0.72 \gg \sigma_N \approx 0.17$),
> so $A = \tfrac{1}{2\sigma_N^2} - \tfrac{1}{2\sigma_E^2} > 0$ (§4.3) and the posterior
> has a second, far root out in the tail where the broad essential Gaussian overtakes
> the vanished narrow non-essential one. With `b0` fixed, a low prior pushed the near
> `b1` root to the essential side of `b0`, where the `x > b0` filter rejected it,
> forcing `b1` onto the far root ($\approx +0.43$) and inflating the band
> $\approx 2.7\times$. Tying `b0` to the same prior moves the `x > b0` window left in
> lock-step, so the near root stays admissible and the blow-up no longer occurs. An
> explicit float prior (§4.5.4) now behaves the same as the mixture estimate at the
> same $\pi_E$.

### 4.6 Density families (`posterior_model`)

The Gaussian fit is cheap but only approximate — the essential control distribution
in particular is often skewed/heavy-tailed. `posterior_model` chooses how the two
class likelihoods $f_E$/$f_N$ are fit to the controls (`_class_densities`):

- **`"gaussian"`** (default) — $N(\mu,\sigma)$ per class; roots from the closed-form
  quadratic (§4.3).
- **`"kde"`** — Silverman-bandwidth KDEs of the controls (via the same
  `approxfun_density` used for `b0`).
- **`"skewnorm"`** — a skew-normal MLE per class (captures asymmetry).
- **`"t"`** — a Student-t ($\nu = 4$) MLE per class (heavy tails / robust).

For the three non-Gaussian families there is no closed form, so
$P(\text{ess}\mid x) = q$ is solved numerically. Rearranging

$$
\frac{\pi_E\, f_E(x)}{\pi_E\, f_E(x) + \pi_N\, f_N(x)} = q
$$

gives the equivalent root condition

$$
g_q(x) \;=\; \pi_E\, f_E(x)\,(1 - q) \;-\; \pi_N\, f_N(x)\,q \;=\; 0,
$$

whose sign-change roots are located on a `GRID_POINTS`-point grid spanning the
combined control range (plus a one-standard-deviation margin so the tail roots are
captured) and linearly interpolated — one generic solver
(`_posterior_crossing_density`) for every non-Gaussian family, mirroring the `b0`
KDE crossing. With equal priors and $q = 0.5$, $g_{0.5}(x) \propto f_E(x) - f_N(x)$,
so the posterior again reduces to the family's density crossing, consistent with
`b0`. The **same family** supplies $f_E$/$f_N$ to `b0`, the band, and the `"mixture"`
prior, so the three boundaries are one coherent posterior. `posterior_likelihood`
is a back-compat alias for `posterior_model` (accepting `"gaussian"` / `"kde"`).

### 4.7 Why the posterior band is better

- **Variance-aware.** The band reflects the actual separability of the control
  populations. Tight, well-separated controls yield a narrow band (small
  ambiguous zone); wide or overlapping controls yield a wider band. Geometric
  halving cannot express this because it never looks at $\sigma$.
- **Interpretable knob.** `posterior_tail` has a direct probabilistic meaning:
  "call a gene confidently non-essential / essential at the $p$ / $1-p$
  posterior level."
- **Backward compatible.** It is opt-in. The default `"midpoint"` path is
  unchanged and byte-identical, so all existing results reproduce exactly.

---

## 5. Robustness and fallbacks

Every strategy degrades gracefully rather than emitting a malformed boundary.

**`b0`** (§3) is the family's equal-density crossing (for the KDE family and the
midpoint method this chains empirical KDE crossing → analytic Gaussian crossing →
interval midpoint), shifted by the prior when $\pi_E \neq 0.5$; it always returns a
finite value. A degenerate per-class fit (skew-normal / Student-t) falls back to a
Gaussian for that class.

**`b1`/`b2` posterior band** degrades to the midpoint band per-side and overall:

| Condition | Behavior |
| --------- | -------- |
| `sigma_N <= 0` or `sigma_E <= 0` (degenerate control) | Return the full midpoint band. |
| `posterior_tail` not in `(0, 0.5)` | Return the full midpoint band. |
| Invalid prior (non-finite, outside `(0,1)`, mixture-fit failure, missing `population`) | Fall back to equal prior `pi_E = 0.5`. |
| Root solver raises, or `< 2` finite control points | Fall back to the full midpoint band. |
| Degenerate per-class fit (`skewnorm`/`t`) | Gaussian fallback for that class. |
| Linear-degenerate Gaussian quadratic (`|A| < 1e-12`) or negative discriminant | Treated as "no real root"; affected side falls back to its midpoint value. |
| A side has no admissible root (correct sign relative to `b0`) | That side falls back to its midpoint value `(mu_· + b0)/2`. |
| Final result not finite, or `b2 >= b1` | Return the full midpoint band. |

This per-side and final-guard structure guarantees a valid, ordered band
(`b2 < b1`) in all cases.

### 5.1 Empirical stability: resampling and per-cell-line spread

[`scripts/bootstrap_boundaries.py`](../scripts/bootstrap_boundaries.py) characterizes
how stable the pooled `Posterior (mixture, KDE)` boundary is, and — separately — how
much it varies from one cell line to the next. It runs four **resampling** schemes
(gene subsampling, a degenerate null whose two random gene halves are non-separable, so
`b0` collapses toward 0 and the band blows out — a live exercise of the fallbacks above;
a gene bootstrap over the control sets; a 40-of-~1186 cell-line subsampling; and a
full-cohort cell-line bootstrap) plus a **non-resampling** pass — run in every invocation,
or in isolation with `--per-cell-line-only` (which skips the four expensive schemes) — that
computes a separate `b0`/`b1`/`b2` for **each** cell line from that line's own controls and
its own gene-effect population.

The two spreads answer different questions and should not be conflated:

- The three *valid* resampling schemes give the **sampling variability** of the pooled
  boundary. On DepMap 25Q3 they are tight and centered on the pooled point estimate
  (full-cohort bootstrap `b0` SD ≈ 0.003).
- The per-cell-line pass gives the **biological heterogeneity** of the boundary across
  lines, which is far larger (`b0` SD ≈ 0.07, ~25× the bootstrap; median ≈ −0.50, on the
  pooled estimate). Every per-line boundary is a clean empirical-KDE crossing with a
  two-sided posterior band (0 fallbacks, 0 `b1 > 0`), so this spread is **biology, not
  numerical instability** — the pooled crossover is a *precise* estimate of a quantity
  that genuinely *differs* between lines. It is the per-line heterogeneity the PCA
  family's `Cb0c` per-cell-line centering
  ([`compare_pca_algorithms_all_cells.py`](../scripts/compare_pca_algorithms_all_cells.py))
  absorbs — that script computes its per-line `b0` under the same setting on the full gene
  matrix (it omits the >300-NaN filter this script applies), so the two match to ≈0.003.

The [`visualize_boundary_methods.ipynb`](../notebooks/visualize_boundary_methods.ipynb)
notebook §6 visualizes both distributions, and its §4 confirms (via a balanced-factorial
η²) that the mover of `b0` is the **prior set to the data-driven ~0.12 base rate** — the
quantitative counterpart to §4.5.5's "coherent refinement, not an outlier".

---

## 6. Implementation map

All in [`modules/decision_boundaries.py`](../modules/decision_boundaries.py)
(re-exported from `legacy_variability.py`), mirroring the `OVERLAP_METRICS` /
`get_overlap_metric` registry pattern (which lives in `legacy_variability.py`).

**Density family (shared by prior, `b0`, and band):**
- `approxfun_density(x)` — Silverman-bandwidth Gaussian KDE as a linear interpolant
  (the KDE family, and the `b0` KDE crossing).
- `_class_densities(model, df_noness, df_ess)` — fit `(f_N, f_E)` per class for
  `model ∈ {gaussian, kde, skewnorm, t}` (Gaussian fallback per class on failure).
- `_admissible_window(df_noness, df_ess)` — the search window (control range ± 1σ)
  shared by the `b0` prior shift and the band root filter.
- `_model_posterior_roots(model, df_noness, df_ess, pi_e, q, lo, hi)` — one dispatch
  used by both `b0` and the band: Gaussian quadratic / KDE / generic solver by family.

**`b0`:**
- `_gaussian_density_crossing(df_noness, df_ess, lo, hi)` — analytic Gaussian
  crossing (§3.2).
- `kde_density_crossing(df_noness, df_ess, interval)` — the KDE-family equal-density
  crossing: empirical KDE crossing → Gaussian fallback → midpoint (§3.1–3.3).
- `_equal_density_crossing(model, df_noness, df_ess, lo, hi)` — the equal-prior
  anchor for any family (`kde_density_crossing` for KDE; analytic for Gaussian;
  densest-overlap crossing for skew-normal / t).
- `posterior_decision_boundary(df_noness, df_ess, pi_e, interval, posterior_model="kde")`
  — the `b0` driver: the family's equal-density crossing at `pi_e = 0.5`, otherwise
  the prior-shifted `P = 0.5` root via `_model_posterior_roots` (§3.4).

**`b1`/`b2`:**
- `_estimate_prior(posterior_prior, df_noness, df_ess, population, posterior_model="gaussian")`
  — resolves `pi_E` for "equal" / "controls" / the "mixture[_family]" weight fits /
  float (§4.5), fallback `0.5`.
- `_fit_mixing_weight(f_noness, f_ess, population)` and `_prior_mixture(model, ...)` —
  the fixed-component EM mixing-weight MLE under a family's control densities (§4.5.2).
- `_posterior_crossing_gaussian(mu_n, sigma_n, mu_e, sigma_e, q, prior_logodds=0.0)` —
  real roots of the Gaussian posterior quadratic (§4.3; the prior enters via
  `prior_logodds = L`).
- `_posterior_crossing_density(f_noness, f_ess, pi_e, q, lo, hi)` — generic grid
  sign-change roots of `g_q` for any density callables (§4.6).
- `_posterior_crossing_kde(df_noness, df_ess, pi_e, q, lo, hi)` — KDE wrapper around
  `_posterior_crossing_density`.
- `_band_midpoint(df_noness, df_ess, b0, mu_non, mu_ess, **_)` — the geometric
  band (§4.1).
- `_band_posterior(df_noness, df_ess, b0, mu_non, mu_ess, posterior_tail=0.1, posterior_prior="equal", posterior_likelihood="gaussian", posterior_model=None, population=None, pi_e=None, **_)`
  — the posterior band with the fallbacks in §5.
- `BOUNDARY_METHODS = {"midpoint": ..., "posterior": ...}` and
  `get_boundary_method(method)`.

**Entry points:**
- `calculate_boundaries(df_noness, df_ess, method="midpoint", **method_params)`
  — resolves the density family and prior once, computes `b0`, then dispatches to
  the chosen band method (extra `method_params` such as `posterior_tail`,
  `posterior_model`/`posterior_likelihood`, `posterior_prior`, and `population` are
  forwarded through). Returns `(b0, b1, b2)`.
- `compute_boundaries_from_sets(effect_df, cohort_cell_lines, ess_genes, non_ess_genes, method="midpoint", **method_params)`
  — pools the control effect scores over a cohort (and builds the mixture-prior
  `population` when requested), then calls `calculate_boundaries`.

### Threading through algorithms

The boundary-based algorithm (`calculate_variability` in
[`legacy_variability.py`](../modules/legacy_variability.py)) and the PCA family
([`normalized_pca_variability.py`](../modules/normalized_pca_variability.py) —
PCA, RPCA, and PPCA all live in this single module)
all consume **injected** `(b0, b1, b2)`. The orchestrating script
[`compare_all_algorithms_myeloid.py`](../scripts/compare_all_algorithms_myeloid.py)
computes them once per variant via `compute_boundaries_from_sets` — choosing
`method`, `posterior_model`, and `posterior_prior` per variant — and passes
the result in. Defaults (`method="midpoint"`) keep every algorithm
byte-identical.

---

## 7. Usage

```python
from apps.DepMapVariablyEssential.modules.decision_boundaries import (
    calculate_boundaries,
    compute_boundaries_from_sets,
)

# --- Directly from two control score arrays -------------------------------

# Default geometric band (unchanged legacy behavior)
b0, b1, b2 = calculate_boundaries(df_noness, df_ess)

# Posterior-cutoff band at the 10% / 90% posterior levels (equal prior, Gaussian)
b0, b1, b2 = calculate_boundaries(
    df_noness, df_ess, method="posterior", posterior_tail=0.1
)

# Posterior band under the KDE density family (non-Gaussian controls).
# posterior_model="kde"; posterior_likelihood="kde" is an accepted alias.
b0, b1, b2 = calculate_boundaries(
    df_noness, df_ess, method="posterior", posterior_model="kde"
)

# Posterior band under the skew-normal family (or posterior_model="t")
b0, b1, b2 = calculate_boundaries(
    df_noness, df_ess, method="posterior", posterior_model="skewnorm"
)

# Coherent data-driven prior: one family drives b0, the band, AND the mixture prior
b0, b1, b2 = calculate_boundaries(
    df_noness, df_ess, method="posterior",
    posterior_model="kde", posterior_prior="mixture", population=all_effect_scores,
)

# Posterior band with an explicit prior (e.g. 30% essential)
b0, b1, b2 = calculate_boundaries(
    df_noness, df_ess, method="posterior", posterior_prior=0.3,
)

# --- Pooled from a cohort + gene sets (the pipeline path) ------------------

# Coherent KDE posterior pooled over a cohort (the mixture population is built for
# you for any "mixture*" prior).
b0, b1, b2 = compute_boundaries_from_sets(
    effect_df, cohort_cell_lines, ess_genes, non_ess_genes,
    method="posterior", posterior_model="kde", posterior_prior="mixture",
)

# --- One boundary per cell line (biological heterogeneity, not resampling) -
# Each cell line's own controls + its own gene-effect vector as the population.
# This is what `bootstrap_boundaries.py --per-cell-line-only` writes per row.
for cl in effect_df.index:
    row = effect_df.loc[cl]
    de = row[ess_genes].dropna().values
    dn = row[non_ess_genes].dropna().values
    b0, b1, b2 = calculate_boundaries(
        dn, de, method="posterior", posterior_model="kde",
        posterior_prior="mixture", population=row.dropna().values,
    )
```

---

## 8. Tests

[`tests/test_posterior_boundaries.py`](../tests/test_posterior_boundaries.py)
covers, on synthetic Gaussians:

1. `_posterior_crossing_gaussian` at `q = 0.5` (equal prior) equals the analytic
   density crossing.
2. The posterior band is ordered (`b2 < b1`) and brackets `b0`.
3. A sensible, ordered band on well-separated equal-variance Gaussians, with a
   smaller `posterior_tail` widening the band.
4. `sigma = 0` falls back to exactly the midpoint band.
5. `posterior_tail` outside `(0, 0.5)` falls back to exactly the midpoint band.
6. The default `"midpoint"` path is unaffected by forwarding `posterior_tail`.
7. Prior + likelihood: `equal`+`gaussian` reproduces the original posterior band
   exactly; an explicit float prior is accepted while out-of-range floats and a
   missing `population` for `"mixture"` fall back to `pi_E = 0.5`.
8. The `"mixture"` prior recovers a sane `pi_E` in `(0, 1)` on a synthetic
   two-cluster population.
9. Increasing `pi_E` shifts `b1`/`b2` monotonically toward the non-essential
   side.
10. KDE family: at equal prior and `q = 0.5` the crossing approximately
    equals `b0`, and the KDE band is ordered (`b2 < b1`).

[`tests/test_prior_and_boundary.py`](../tests/test_prior_and_boundary.py) adds the
unified-model coverage: the four mixture estimators recover a known `pi_E` and are
deterministic; `b0` is the chosen family's own crossing (KDE and midpoint stay
byte-identical, Gaussian uses its analytic crossing); every `posterior_model`
(`gaussian`/`kde`/`skewnorm`/`t`) yields an ordered band; a coherent `"mixture"`
prior shifts `b0` toward the essential side for every family; and
`posterior_likelihood` is an alias of `posterior_model`.
