# Redesigning `Likelihood1D`: Posterior-Transform + Beta-U / Count Variability

**Status:** design agreed, not yet implemented. **Date:** 2026-07-07.
**Scope:** `apps/DepMapVariablyEssential/modules/likelihood_1d_variability.py`, building on
`apps/DepMapVariablyEssential/modules/decision_boundaries.py`.
**Nature:** brainstorming + strict-review session. This document is the summary,
the rationale (the *why*, not just the conclusions), the locked decisions, the
open questions, and the ordered action plan.

**Design principle: cohort-agnostic.** Throughout this document, "myeloid" (the ~40-line
cohort, the RARS2 / mt-aaRS panel) is the **worked example**, not a hardcoded assumption.
The method must accept **any given set of cell lines** as an injected parameter — the
boundaries, the per-line posterior, the scoring, and the null all take an arbitrary
*target cohort*, exactly as the repo's existing methods already do
(`calculate_variability(effect_df, target_cell_lines, …)`,
`compute_boundaries_from_sets(effect_df, cohort_cell_lines, …)`). Read every "~40 lines"
below as **`|cohort|`** and every "`k/40`" as **`k / |cohort|`**; the power / prevalence
floor scales with the given cohort size.

**Note on later revisions.** Sections 6–11 record the *original* design. Several specifics
were subsequently revised by an adversarial-review adjudication — see
[`likelihood1d_posterior_redesign_adversarial_review.md`](likelihood1d_posterior_redesign_adversarial_review.md):
the scoring is now a **pluggable registry** (not a fixed Beta-U + `min()` count), the
default significance null is a **within-gene modality test** (not the depletion-matched
null in §8), and CN/artifact screening is downgraded. This doc is retained as the design
rationale; the review carries the current decisions.

---

## 1. The question

`Likelihood1D` scores genes for **variable essentiality** — essential in a
*subset* of AML myeloid cell lines, not pan-essential. The project's definition
(app `README.md`): a true hit must **cross the boundary** — non-essential (~0) in
some lines and essential (~ −1) in others. Raw variance is not enough: a
pan-essential gene swinging between "lethal" (−1.0) and "hyper-lethal" (−2.5) —
the **"death vs. more death"** artifact (copy-number amplification / Cas9
toxicity / growth-rate differences) — is highly variable but *not* a selective
vulnerability.

The session asked: should we replace the current method's internals with the
`decision_boundaries.py` machinery, and if so, how?

---

## 2. The current method, and the one fact that reframes everything

`compute_likelihood_1d_variability(effect_df, comm_ess, comm_non)`:

1. **Per cell line**, fit Gaussians to the essential and non-essential control
   genes (`mu_e, std_e`, `mu_ne, std_ne`).
2. Compute the **log-likelihood ratio** `LLR(x) = log f_E(x) − log f_N(x)` for
   every gene.
3. **Hard-discretize:** `state = 1` if `LLR > 0` (more likely essential), else `0`.
4. `p_ess(g)` = fraction of lines where the gene is essential.
5. Score = **Shannon entropy** of `p_ess`. High entropy = variably essential.

**The reframing fact:** `state = 1 iff LLR > 0` is *already a per-line `b0`*. It is
exactly thresholding at the Gaussian equal-density crossing (the point where
`f_E = f_N`), which is `b0` under an equal prior. So the current method already
computes an implicit per-line `b0` and classifies against it.

**Consequence for the original proposal.** "Use `decision_boundaries.py` to
compute `b0` per line so we can go non-Gaussian" is therefore **not a new
algorithm** — it is a *generalization of the density family of an already-implicit
per-line `b0`*. With `posterior_model="gaussian"`, equal prior, it reproduces the
current numbers (bar a trivial `ddof` difference). The only genuinely new content
is `kde` / `skewnorm` / `t`.

---

## 3. Why the original "non-Gaussian `b0`" lever was rejected

- **It aims away from the real weakness.** Hard-threshold-then-entropy's true
  failure mode is a gene whose effect *hovers near `b0`*: screen **noise** flips
  its state across lines → inflated entropy → false "variably essential." Swapping
  the density family just slides the threshold; it adds no dead-zone and does
  nothing for boundary-noise flipping.
- **Per-line flexible densities are *less* stable, not more.** The crossing lives
  in the sparse overlap between the two control clouds — exactly where a per-line
  KDE is highest-variance and can be multi-root. `decision_boundaries.py`'s
  crossing heuristics and fallbacks (analytic-Gaussian, midpoint) were designed
  for a **pooled, well-sampled cohort**; run per line, many lines silently fall
  back, giving a *mixture* of density models across the ~40 lines — state
  differences that are modeling artifacts, not biology.
- **The reformulation itself is a subtlety.** The current rule is *density
  dominance* (`f_E > f_N`); "classify by `x < b0`" is a single-threshold
  simplification. Equivalent for Gaussians in the data range, but for KDE/skew-t
  multi-root crossings are real and "pick nearest root" can jump between lines.
- **Resolution reality check.** the target cohort (~40 myeloid lines here) → `p_ess` only takes values
  `k/|cohort|`. Moving a handful of genes across the threshold via a fancier `b0` is
  polishing a digit the cohort size already dominates.

**What the current method gets *right* (do not trade away):** the hard threshold
is what **kills the death-vs-death artifact** — any degree of essential (−1.0 or
−2.5) is on the essential side of `b0` in every line → `p_ess = 1` → entropy 0.
Any monotone threshold gives this scale-free property for free. This is a genuine
strength and any redesign must preserve it.

---

## 4. The pivot that was accepted: the posterior transform

Instead of a hard state, **transform each gene-effect score to
`P(essential | x)` per cell line** (via the `decision_boundaries.py` posterior,
`boundary_methods.md` §4.2), forming a matrix `(cell lines × genes)` whose entries
are essentiality probabilities. Then score each gene's variability from its vector
of posteriors across lines.

**Why this is a real improvement over both the current method and the
b0-hard-threshold.** `P(ess|x) = σ(LLR(x) + L)` is a **monotone, saturating
squashing function**, and that single property does three things at once:

1. **Kills death-vs-death *smoothly*.** −1.0 and −2.5 both map to `P ≈ 1`, so a
   pan-essential gene's cross-line spread collapses — the scale-free win, but
   continuous, with no discontinuity to flip on.
2. **Keeps the sub-band gradation we want.** −0.4 → `P ≈ 0.4`, −0.2 → `P ≈ 0.25`.
   A gene living *inside* the `(b2, b1)` band that differs across lines is exactly
   the kind of variability the project targets. Hard 3-state discretization throws
   that away; the soft posterior keeps it. **(This point corrected an earlier
   reviewer suggestion to use a hard 3-state essential/ambiguous/non-essential
   scheme — the posterior is the better choice for this objective.)**
3. **Uses more information than the current method,** which collapses each line to
   one bit *before* aggregating. A gene marginally essential in every line is
   today mislabeled "pan-essential, entropy 0, invisible"; the posterior records
   "weakly essential everywhere, low spread" — same ranking, right reason,
   recoverable.

---

## 5. The catch that shapes the rest of the design

**The sigmoid is steepest exactly at `b0`.** `dP/dx = σ'(·)·LLR'(x)`, and `σ'`
peaks at `P = 0.5`, i.e. at `x = b0`. So the transform **compresses** noise in the
tails (the death-vs-death fix) but **amplifies** noise at the boundary. A gene
sitting at `b0` with screen noise still swings between `P ≈ 0` and `P ≈ 1` when the
controls are well separated (steep sigmoid). Net: the posterior suppresses the
boundary-noise false positive **only when controls overlap**; when they are tight,
it is about as fooled as the hard threshold. → You cannot rank on raw spread; you
need a null (Section 8).

Two structural facts about a plain spread statistic (`std`):

- **It buries rare hits.** Essential in 3/40 lines → `std ≈ 0.15`, drowned under
  the 20/20 splits. Symmetric-spread measures (std, Shannon entropy, Beta
  *variance*) all peak at a balanced split and penalize *minority* subsets — which
  is precisely where a rare selective vulnerability lives.
- **It cannot tell a clean two-subtype split from a graded continuum** with the
  same spread. Those are different biology.

### 5.1 "Is there a better function than the sigmoid?" — No.

The sigmoid is *derived* from the class densities, and its steepness is an
**honest report of how separable the controls are**. Swapping the squashing
function is the wrong move. The three principled ways to make the transition less
overconfident:

1. **Heavier-tailed class densities** (Student-t) → gentler, more honest
   transition. **This is the deferred density-family choice (Decision 3).** So
   "better function?" and "which density family?" are the *same* question.
2. **Marginalize over measurement error** — replace `P(ess|x_obs)` with
   `E_ε[P(ess|x_true+ε)]` (convolve the sigmoid with the noise kernel); flattens
   it exactly at `b0`. **Caveat:** control σ already folds in measurement noise, so
   doing this naively double-counts; only valid with an explicit per-line standard
   error that separates biological spread from readout noise.
3. **Temperature-scale** `σ(z/T)`, `T` fit on held-out controls. Cheapest, most
   ad hoc.

**Decision: don't chase this now.** The null (Section 8) makes steepness moot *for
ranking*; revisit shape via Decision 3 (heavier tails) later.

---

## 6. The statistic: Beta-U and the count (chosen), with entropy / Beta-variance deferred

Let `p_g = (P(ess|x_{g,ℓ}))_ℓ` be a gene's posterior vector over the ~40 lines.
**Two complementary statistics — compute both; their agreement is the confidence
signal.**

### 6.1 Count (robust — ignores the ambiguous middle)

Defined on the **effect axis via the per-line band**, *not* absolute posterior
thresholds:

- `n_ess(g)` = #{ lines ℓ : `x_{g,ℓ} < b2^(ℓ)` }  (confidently essential)
- `n_non(g)` = #{ lines ℓ : `x_{g,ℓ} > b1^(ℓ)` }  (confidently non-essential)
- `count_score(g) = min(n_ess, n_non)`  (or `n_ess · n_non`)

**This finally uses `b1`/`b2`** — the transition band that motivated adopting
`decision_boundaries.py` in the first place, applied *per line* and *counted across
lines*. Full circle: the band we started the conversation with is the right tool,
used as a per-line cross-line counting device instead of a global filter.

**Why define it via `b1`/`b2` and not absolute `P>0.9` / `P<0.1`:** the doc
records σ_E ≈ 0.72 ≫ σ_N ≈ 0.17 — the essential control cloud is *wide*, so `f_E`
retains real density near 0 and a truly non-essential gene's posterior may floor at
~0.15–0.3, **not** ~0. An absolute `P<0.1` cut would then make `n_non ≈ 0` for
everyone. `x > b1` sidesteps this: `b1` is by construction the `P = p` contour, so
it is self-consistent regardless of the realized posterior range.

### 6.2 Beta-U (sensitive — reads the whole shape)

Fit a **Beta(α, β)** to `p_g` and score its **U-shape**, not its variance.

- **Why Beta helps with rare hits (unlike std):** the U-shape criterion (α<1 **and**
  β<1) keys on *mass at both extremes*, which **decouples detection from balance**.
  A rare split (35 lines at `P≈0`, 5 at `P≈1`) has, by method-of-moments, mean
  ≈ 0.125 and near-maximal-for-that-mean variance → **both α, β ≪ 1 → strongly
  U-shaped → detected**, even though its `std` is small. A "consistently ambiguous"
  gene (all lines `P≈0.5`) gives α, β ≫ 1 (a sharp peak at 0.5, *not* U-shaped) and
  is correctly rejected.
- **Score shape, not spread.** Ranking by Beta *variance* silently reintroduces the
  symmetric-spread bias (variance peaks near mean 0.5). Rank by U-ness — e.g. the
  α,β<1 quadrant depth, or the mass Beta places in the two ends
  `P(p<0.1) + P(p>0.9)`.
- **Fit with method-of-moments, not MLE, and clip posteriors to `(ε, 1−ε)`.**
  Saturated posteriors (steep sigmoid → `P` at 0/1) blow up Beta MLE; MoM is stable.
- Same σ_E ≫ σ_N caveat: the non-essential lobe may pile at ~0.2 rather than 0; the
  U is lopsided but still detectable — just don't assume lobes at exactly 0 and 1.

### 6.3 Division of labor

| Statistic | Reads | Strength | Blind spot |
| --- | --- | --- | --- |
| **Count** (`min(n_ess,n_non)`) | confident lines only (past `b2`/`b1`) | robust; natural rare-hit floor; interpretable to wet-lab | ignores sub-band gradation |
| **Beta-U** | full continuous posterior | sensitive; captures sub-band variability | needs null + count floor or single flukes create fake U |

A gene high on **both** is a confident hit. High on Beta-U only = a weak/graded
candidate to eyeball. High on count only ≈ a bug.

**Deferred:** Shannon entropy of `p_ess` (the legacy functional) and Beta-variance —
both symmetric-spread, both bury rare hits; add later as comparison variants only.

---

## 7. NormLRT — benchmark, not ground truth

The repo already implements DepMap's NormLRT / strongly-selective-dependency (SSD)
call (`ground_truth.py`: `compute_normlrt_scores`, `identify_strongly_selective`).

- **Observed weakness (confirmed against the literature):** NormLRT rewards
  left-skew, so a mostly-inert gene with a few incidentally-depleted lines scores
  high — it over-calls near-zero genes. That is why DepMap bolts on the
  left-skew + not-common-essential + not-non-essential filters, and it is still
  noisy.
- **Use it as a benchmark.** Where the posterior-spread ranking and NormLRT
  *disagree* on specific genes is diagnostic and publishable.
- **The posterior transform is a cleaner pre-conditioner** than raw-score NormLRT:
  the sigmoid saturates both the death-vs-death tail and the near-zero inert region
  — the two regions that fool NormLRT — so a bimodality read on `p_g` should be less
  contaminated. *Demonstrate this* (show the top hits are not the NormLRT
  false-positive profile of near-zero, few-line depletors).
- **Internal tension to fix (later):**
  `apps/DepMapVariablyEssential/scripts/essentiality_vs_constraint.py` currently
  uses NormLRT SSDs as the "variably-essential" *reference tier*. If NormLRT
  over-calls non-essentials, that reference is contaminated. (User: ongoing, will
  fix later.)

---

## 8. Null calibration — the corrected design

**Correction to an earlier reviewer claim.** A *within-gene permutation* null
(shuffle a gene's effect vector across lines) is the **wrong** null here: it
preserves the gene's value multiset, so a spread/shape statistic is nearly
unchanged under permutation → the null is near-degenerate and cannot separate a
real 3/37 split from an artifactual one (the extreme lines survive every shuffle).
Within-gene permutation answers a *different* question — association with a known
covariate/subtype — worth doing later, but not a noise calibration.

**The right null: depletion-matched empirical null.** For each test gene, take
background genes (or the non-essential controls) with a **similar median effect**,
run them through the *identical* per-line pipeline, and read off the distribution
of the statistic. Match on depletion because screen noise is heteroscedastic (a
gene near 0 and a gene near −1 have different noise regimes). This is the literal
answer to "how much cross-line spread does a gene at *this depletion level* produce
from noise alone?" A test gene must beat its depletion-matched null.

**The null does *not* remove the floor `k`** (three reasons):

1. **Significance ≠ relevance.** With 40 lines a clean 2/38 split can be wildly
   significant yet unactionable. The floor encodes a minimum *biologically
   meaningful* subset size; no p-value sets it.
2. **The scariest rare false positives are structured artifacts, not noise.**
   CN amplification / Cas9 toxicity give genuine, large depletion in *specific*
   lines. A noise null treats that as strong, non-random → "significant" signal,
   because it *is* real — just not biological. The null is structurally blind to
   it; a minority-count floor (plus screening those lines for CN amplification)
   guards it.
3. **Multiple testing loads the rare tail.** ~18k genes → the "significant rare
   split" tail is populated mostly by junk; the floor thins it before FDR.

**Framing — the volcano plot:** the depletion-matched null is the significance
axis; the floor `k` is the effect-size axis. Keep genes that clear *both*.

---

## 9. Locked decisions

| # | Decision | Note |
| --- | --- | --- |
| D1 | Adopt the **posterior transform** `P(ess|x)` (not the b0-hard-threshold) | Section 4 |
| D2 | **Per-line refit** of controls | user's call; compute the null through the same refit so it absorbs refit noise |
| D3 | **Density family deferred** → Gaussian for now, **equal prior** (so `b0` stays put) | = question "better than sigmoid?"; revisit with heavier tails / skew-normal (monotone) later |
| D4 | Statistic = **Beta-U + count first**; defer entropy / Beta-variance | Section 6 |
| D5 | Null = **depletion-matched empirical null** | Section 8 |
| D6 | Floor **`k` = soft placeholder (3)** | robustness insurance, not the main gate |
| D7 | Shared knob **`posterior_tail p = 0.1`** | defines `b1`/`b2` and the count thresholds — one coherent setting everywhere |

Implementation notes: seed `bootstrap_boundaries.py` (currently unseeded — violates
the repo determinism convention); Beta by MoM + clip to `(ε, 1−ε)`; if `skewnorm`/`t`
are used later for the transform, prefer them over KDE because their posterior is
**monotone** in `x` (a KDE posterior is not guaranteed monotone and can invert the
essentiality ordering).

---

## 10. Open questions (decide before / during build)

- **Floor `k` value** — tied to the expected prevalence of the dependent subtype:
  *what fraction of the target cohort (the ~40 myeloid lines in the worked example) do we
  expect to depend on the panel — RARS2 / the mt-aaRSs?* If ~20–30% (8–12 lines), even `std` would find them and `k` is loose. If a
  rare subtype (2–4 lines), the statistic choice is decisive and `k` sits at that
  number.
- **Resolution floor** — is a 2–5-line dependency *signal to keep* (→ Beta-U/count +
  null + minority floor, the chosen path) or *noise to suppress* (→ std/entropy
  already do that)? This choice, not Gaussian-vs-skew-normal, determines what the
  method finds.
- **NormLRT contamination** of `essentiality_vs_constraint.py`'s variably-essential
  tier (user will fix later).

---

## 11. Action plan (ordered)

### Step 0 — Blind validation (make-or-break; do this FIRST)

Cheapest way to kill the idea if it will die. An afternoon, not a module. Validate on
**general ground truth — controls and synthetic planted genes — not on recovering any
target biology**: the method's correctness must not depend on knowing the answer, and
case-studying it on the flagship panel would build a target-detector, not a general
method.

1. Per-line refit → `(b1^(ℓ), b2^(ℓ))` per line and `P(ess|x)` for every gene.
2. **Control separation:** common-essentials should sit below `b2` in most
   lines; non-essentials above `b1` in most lines. If not, the boundaries are
   miscalibrated and nothing downstream matters.
3. **Negative control for variability:** the control genes must *not* be flagged as
   variable — common-essentials are pan-essential (`n_non ≈ 0`), non-essentials are
   pan-non-essential (`n_ess ≈ 0`), so a correct method scores both near zero. Any
   control ranked high is a bug.
4. **Synthetic planted genes (the real correctness check):** inject genes with known
   structure into the matrix — a clean crossing (m essential lines, the rest
   non-essential), a death-vs-death gene (essential everywhere, magnitude varying), a
   graded ramp, and pure noise — and confirm the method flags the crossing, rejects
   death-vs-death and noise, and treats the ramp per the chosen scorer. Known ground
   truth, no biology.
5. **Post-build observation (never a gate):** once validated, run the finished method on
   any cohort/panel of interest and *observe* what it flags or misses. That is a result
   to interpret (graded? pan-lethal? truly variable?), never evidence the method is right
   or wrong. Do **not** validate the method by whether it recovers a target gene set.

### Step 1 — Function contract (review before coding)

Sketch:

```
compute_beta_u_variability(
    effect_df,            # cell lines × genes
    per_line_b1,          # dict/array: b1 per line
    per_line_b2,          # dict/array: b2 per line
    posterior_matrix,     # cell lines × genes, P(ess|x)
    k=3,                  # soft minority-count floor
    tail_p=0.1,
) -> DataFrame[gene, n_ess, n_non, count_score, beta_u_score]
```

Plus a thin loop that produces `per_line_(b1,b2)` and `posterior_matrix` by calling
`calculate_boundaries` per line (per-line refit, Gaussian family, equal prior).

### Step 2 — Implement the two statistics

Count (via `b1`/`b2`, Section 6.1) and Beta-U (MoM + clip + U-score, Section 6.2).
Emit both, plus `n_ess`/`n_non`, so agreement/disagreement is inspectable.

### Step 3 — Depletion-matched empirical null

Background/non-essential controls through the identical per-line pipeline, matched
on median effect → per-gene z / empirical p on the chosen sort statistic. Run the
null *through the same per-line refit* (D2).

### Step 4 — Benchmark vs NormLRT

Compare rankings; characterize disagreements; show top hits are not NormLRT's
near-zero/few-line false-positive profile.

### Later (deferred)

- Density family (Decision 3): skew-normal / Student-t transform (monotone), which
  also answers "better than the sigmoid?".
- Entropy and Beta-variance as comparison variants.
- Per-line-SE measurement-error marginalization (if SE becomes available).
- Within-gene permutation against a *known subtype covariate* (the legitimate use
  of permutation).

---

## 12. One-paragraph summary

Replace `Likelihood1D`'s hard per-line Gaussian threshold with a **per-line
posterior transform** `P(ess|x)` (a monotone saturating squash that kills the
death-vs-death artifact smoothly while preserving sub-band gradation), then score
each gene with **two complementary statistics**: a robust **count** of confidently
essential vs confidently non-essential lines defined via the per-line `b1`/`b2`
band, and a sensitive **Beta-U** shape score on the posterior vector that keys on
mass-at-both-extremes (so it surfaces rare, unbalanced splits that `std`/entropy
bury). Calibrate significance with a **depletion-matched empirical null**, keep a
**soft minority-count floor** for the structured-artifact failure mode the null is
blind to, and keep NormLRT as a benchmark, not ground truth. The density family and
the entropy/Beta-variance variants are deferred. **Before any of it, verify the
transform actually separates the validation panel (Step 0).**
