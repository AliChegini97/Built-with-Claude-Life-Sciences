# Second Adversarial Review — Meta-Review of the Adjudications

**Companion to:** [`likelihood1d_posterior_redesign_adversarial_review.md`](likelihood1d_posterior_redesign_adversarial_review.md) (review #1) and [`likelihood1d_posterior_redesign_plan.md`](likelihood1d_posterior_redesign_plan.md)
**Date:** 2026-07-07
**Verdict:** **ADJUDICATIONS LARGELY HOLD — one over-correction to reverse, and a "no committed default" gap to close before build.**

**What this is.** Review #1 found a critical (C1) + four majors (M1–M4) + minors, and the project then wrote domain-expert responses that downgraded / deferred / resolved / dismissed them. This second review does **not** re-review the plan — it adversarially scrutinizes *those responses*: did they genuinely resolve each finding, or rationalize it away?

**How it was produced.** Multi-agent meta-review (32 agents): five independent lenses (statistical-adjudication soundness; CRISPR/biology-adjudication soundness; a motivated-reasoning/confirmation-bias auditor; buildability/consistency; a red-team steelmanning the original reviewer), each reading the plan and review #1 cold, with no knowledge of the session that produced the adjudications. Every meta-finding was then handed to a separate verifier told to *refute* it; only survivors are reported.

**Tally:** 27 meta-findings raised → 25 survived verification (12 "the rebuttal over-reached", 9 "new issue neither side caught", 4 "the rebuttal is sound"), 2 refuted. After the verifiers' severity correction: **0 critical, 1 major**, the rest minor, plus **2 confirmed strengths**. The refute-first verification was strict — most "over-reach/major" meta-findings collapsed to minor because the documents already handle the concern. What remains is concentrated and actionable.

**Caveat.** Agent-generated; verify specific line/citation claims before relying on them. The adjudications under review were authored in a live design session, so this document is, in part, a review of the reviewer's own work — treat it non-defensively.

---

## 1. The one major — Step 0 de-biasing conflated *method validation* with *premise falsification* (RE-ELEVATE)

**This is the single finding that survived as major (verdict: confirmed), and it is a genuine over-correction.**

When the domain-expert insisted (rightly) on *blind design* — "don't validate the method by whether it recovers RARS2, or you build a target-detector" — the adjudication removed the flagship-panel check from Step 0 entirely and demoted it to a "post-build observation." That correctly kills a **confirmation-bias circularity** (validating the method on its desired output). The synthetic-planted-gene Step 0 is a real improvement; credit it fully.

But the panel check was doing **two** jobs, and only one of them is circular:

1. *"Is the method correct?"* — must **not** be answered by recovering RARS2. Correctly removed. ✓
2. *"Is the project's premise true — does the target biology actually cross the essentiality boundary in CRISPR at all, or is it pan-lethal-in-CRISPR with the selective signal **lost** (Krill-Burger 2023)?"* — this is a **project-level falsification**, not a method-correctness check. It was swept away under the same "downstream interpretation" label.

Review #1 was explicit that this premise risk *"would invalidate the premise, not just delay it"* and *"the whole ranking machinery is unfunded"* if the signal isn't there. By folding it into "post-build observation," the adjudication **inverted the ordering**: the cheapest premise-killing test now runs only *after* the entire stack (posterior, registry, null, gate) is built.

**Fix (re-elevate to a design-time step).** Keep the de-biased synthetic/control Step 0 for method correctness. **Add back a separate, clearly-labeled *premise check*, run before building the stack:** observe whether the target panel crosses the per-line band, *and* sanity-check it against a partial-suppression / cross-screen source (RNAi / DEMETER2 / Pacini 2021) — with a numeric pass/fail. Label it explicitly as a *project go/no-go on the biology*, not method validation. It costs an afternoon and can save building an unfunded stack. (This does not reintroduce the circularity: a premise check that *may fail and stop the project* is the opposite of tuning the method to succeed on RARS2.)

---

## 2. "Resolved by design" (M2) overstates — the design has **no committed default**, so it is not yet buildable *or* falsifiable

Several minor findings across three lenses converge on one real gap, and it is the most important thing after §1. The verifiers refuted the strong form ("unfalsifiable-before-trust", "ranks on nothing") but confirmed the kernel: **after all the deferrals, no concrete method that emits a committed ranking exists in the two documents.** Specifically, the adjudications leave unpinned, simultaneously:

- the **default ranking scorer** (count was demoted to a gate; Beta-U is flagged ε-unstable and "likely to trip"; the statistic choice is "deferred to a benchmark");
- the **benchmark itself** (M3: "you cannot benchmark a method that does not exist"; "no clean ground truth for variably essential yet");
- the **`k`** value, and the **density family** (D3, deferred).

A registry is legitimate plumbing (see §7), but "resolved by making it pluggable" is not a resolution if nothing concrete is committed to run. **The escape is already in hand and the adjudications missed it:** the de-biased Step 0's **synthetic planted genes are a now-available internal evaluation target** (clean crossing / death-vs-death / graded / noise, with known ground truth). That is enough to *down-select a default scorer today*, without waiting on external benchmarking.

**Fix.** Commit a concrete **default configuration now** — the buildable baseline that a candidate must *beat* to replace — for example:
- **rank** = an ε-free shape statistic (see §4/§ε below) — *not* a scorer the team already predicts will trip its own flag;
- **gate** = `n_ess ≥ k AND n_non ≥ k`, `k = 3` (a fraction of `|cohort|`);
- **significance** = within-gene 1-vs-2-component BIC, *empirically calibrated on a true-negative set* (see §4);
- **density** = Gaussian, equal prior.

Let the registry hold alternatives; but the plan must **name the default and the one runnable test (synthetic Step 0) that would falsify it.** Until then, "deferred to benchmark" reads as "shipped untested."

### ε-instability: flagged, not fixed (sub-point, minor)

Three lenses flagged that Beta-U's ε-instability was converted to a *quality flag the team predicts will trip*, rather than eliminated. Verifiers softened this — the flag was one of review #1's own sanctioned options, and count is ε-free by construction, so the registry is not left with *zero* ε-free rankers. But the residual is sound: **the default shape scorer should be ε-free by construction** (fit the shape on the pre-sigmoid `z = LLR(x)+L`, which has no rail and no clip), with the ε-clipped Beta-on-posterior demoted to a flagged variant. Don't ship a default that is expected to fail its own diagnostic.

---

## 3. The plan **body** still contradicts the adjudications (buildability)

Multiple concrete, code/line-verified contradictions survive — the plan's top "Note on later revisions" pointer is too coarse to resolve them, and the plan is the artifact an implementer would code against:

- **Plan §6.3 "A gene high on both [count and Beta-U] is a confident hit"** directly contradicts the M2 adjudication's "count is a **gate**, not the ranking score." §6.3 also still calls count a "natural rare-hit floor," which the adjudication overturned (`min()` is maximized at a balanced split).
- **The Step 1 function contract** — `compute_beta_u_variability(...) -> DataFrame[..., count_score, beta_u_score]` — is stale: it is a Beta-U-specific function (not the registry dispatcher), it emits `count_score` as a ranked output (count is now a gate), it carries no within-gene-BIC significance, and **no repo routine yet evaluates `P(ess|x)=σ(LLR+L)` over genes** (only root-solvers exist in `decision_boundaries.py`).
- **Role taxonomy is ambiguous:** the within-gene 1-vs-2-component fit is referred to as the significance p-value (C1), as a "third gate" and as the "graded-vs-discrete modality gate" (M2 area). A continuous significance statistic and a hard filter are different objects; the docs never say which it is.

**Fix — the full plan reconciliation already offered, now confirmed necessary.** Fold the adjudicated decisions into the plan *body* (§6/§8/§9 and the Step 1 contract), and add **one resolved-pipeline paragraph** that names each object exactly once by role: **one gate** (count, two-sided), **one significance axis** (within-gene BIC p, calibrated), **one rank axis** (the committed default scorer), and an explicit **in/out decision on the Axis-2 lineage null** rather than leaving it a "candidate."

---

## 4. The significance engine is unnamed prior art *and* a single point of failure

A self-consistency issue neither review #1 nor the adjudications flagged (raised independently by three lenses; verifiers confirmed the factual core):

- **The C1 default significance test — "does a 1-vs-2-component fit on the gene's own vector beat a 1-component fit (BIC/LRT)" — *is* SuperDendrix's core method** (M3 describes SuperDendrix as a per-gene 1-vs-2-component t-mixture by BIC), and is the **same within-gene-LRT family as NormLRT** (`ground_truth.py` fits a within-gene skew-t-vs-normal LRT). Yet the adjudications **defer** benchmarking SuperDendrix ("downstream") and **demote** NormLRT (§7, "over-calls near-zero genes, still noisy"). You cannot make an uncharacterized method your load-bearing default significance engine while classifying the same family as deferred/untrustworthy prior art.
- **It is also a single point of failure:** the *same* within-gene fit is asked to certify significance (C1) *and* discriminate graded-vs-switch biology (M2 fix #4). At n≈40 these are both near the estimator's power floor and are **not independent** — a graded ramp and an underpowered true crossing both fail the 2-component preference for the same reason (insufficient separation to beat the BIC penalty). One underpowered fit silently underwrites both guarantees.
- **Boundary irregularity (statistics):** a 1-vs-2-component Gaussian-mixture LRT with a ~5-point minority component at n≈40 is a boundary problem — the 1-component null sits on the edge of the parameter space, so the naive LRT/BIC is *not* a calibrated p-value. (The verifiers correctly note the docs already prescribe the cure — **empirical calibration against a true-negative set**, no per-line SE required — so this is a "do it, and say you did" item, not an unsolved bug.)

**Fix.** (a) **Name the significance default as what it is** — a SuperDendrix/NormLRT-family within-gene mixture test — and **pull the SuperDendrix comparison forward** from "deferred competitor" to "validation of your own engine." (b) **Calibrate it empirically** on the Step-0 true-negative / death-vs-death / pure-noise genes before adoption, and confirm it does not inherit NormLRT's near-zero-few-depleted over-call. (c) **Decouple significance from the modality gate** — add an *orthogonal* graded-vs-switch discriminator (e.g. a monotone-slope / selectivity score against ordered lines, which a mixture BIC cannot provide), so one underpowered fit does not void both guarantees at once. This also resolves the tension that adopting modality-as-significance **forecloses** the graded case M4(b) claims to "leave open."

---

## 5. M1 residual — the downgrade is substantially sound, but keep a *standing genome-wide* QC, and note one missed channel

The M1 downgrade is confirmed **substantially sound** (DepMap's released scores are genuinely CN-corrected; Chronos models guide efficacy; the "build a first-class CN filter" fix was over-strong). But three residuals survive:

- **Keep a standing QC, not a one-time glance.** "Any residual is small" is *asserted, not measured* — and CERES/Chronos regress out the **mean** CN trend, whereas this method hunts the **subset** residual (focal amplification in a minority of lines), the exact signature a crossing method is most vulnerable to. Make it an **unconditional, always-reported number for any cohort** (O(one join) against the already-registered `OmicsCNGeneWGS.csv`): the fraction of top crossings whose essential-side lines are CN-enriched, plus the fraction that are known common-essentials with escaper `n_non` lines. Two lenses also noted the downgrade leaned partly on a **panel-specific** clause ("mt-aaRSs are not in amplified AML loci"), which sits in tension with the cohort-agnostic principle — a genome-wide QC removes that tension.
- **New channel neither side noticed:** residual CN enters through the **control-fitting** step, not just the candidate genes. σ_E is `std` over essential controls per line; residual CN/quality dispersion inflates the `σ_E ≈ 0.72 ≫ σ_N ≈ 0.17` asymmetry that the *entire posterior geometry* rests on (it floors the posterior at `P ≈ 0.08` and drives the `b1`-no-root/midpoint-fallback pathology). **Fix:** in Step 0, decompose σ_E by CN-neutral vs amplified controls; if it shrinks materially on CN-neutral controls, the P_min pathology (D3+D7) is partly a residual-CN artifact and should be revisited, not assumed clean.
- **Synthetic coverage gap:** the de-biased Step 0 plants clean-crossing / death-vs-death / graded / noise — but **not** a structured-artifact (subset-CN) crossing, which is precisely the case M1 removed the filter for. **Fix:** add a fifth synthetic gene (inert, depleting to ~−1 only in a subset of lines carrying real per-line CN) and require the pipeline to reject *or* flag it. If it can't be separated from a true crossing without the CN join, that empirically re-establishes the join as load-bearing.

---

## 6. Axis-2 feasibility (minor, new)

The "candidate Axis-2 lineage-enrichment null" prescribes **structure-matched single-lineage cohorts of size `|cohort|`** as the background. But few DepMap lineages contain ≥40 lines, so the effective pool of independent matched draws may be too thin to calibrate a stable reference (raw combinatorics are huge, but effective independence is bounded by the number of distinct lines). **Fix:** before adopting Axis-2, report how many lineages actually supply ≥`|cohort|` lines; if too few, use size-matched-but-lineage-blocked resampling with an explicit heterogeneity-inflation correction, or treat Axis-2 as *descriptive* (effect direction) rather than a calibrated null.

---

## 7. Confirmed strengths — preserve verbatim

The verifiers confirmed these as genuinely sound (do not re-open):

- **The injection-point + scoring-registry architecture** is buildable and matches the repo's house style — `compute_boundaries_from_sets(effect_df, cohort_cell_lines, …)` and `calculate_variability(…, target_cell_lines, …)` already inject cohorts with deterministic `sorted(set(...))` intersections, and two working registries (`BOUNDARY_METHODS`, `OVERLAP_METRICS`) already exist. This is the load-bearing correct part; remediate the *deferred defaults* (§2), not the architecture.
- **The bootstrap-vs-permutation and stability-vs-significance taxonomy** is statistically correct and unusually careful: permutation-invariance of shape/count statistics (within-gene shuffle is degenerate); "a bootstrap CI excluding 0 is not significance"; prefer leave-k-out / m-of-n over with-replacement bootstrap at small n for integer counts; and Axis-2 correctly fenced as a preference test that **cannot** do significance work. Keep this verbatim in the implemented spec.
- **The M1 downgrade core** (CN-corrected scores) and **the M3 deferral core** (you cannot benchmark a nonexistent method; the two-injection-point contract is a real design win) are both sound.

---

## 8. Refuted meta-criticisms (for the record — do not re-litigate)

- **"M4 graded-biology deferral leaves the method unable to ever detect what it misses" — REFUTED.** The response keeps PRODE/Cantore 2025 and Kim 2022 dPCC as explicit *post-run investigation* references; it does not remove the reference, so the miss is investigable later.
- **"The default significance path secretly requires per-line SE the project lacks" — REFUTED.** The docs say per-line SE is *"best,"* not *required*; an SE-free true-negative empirical calibration path is explicitly prescribed, and it is exactly the cure for the boundary-irregularity in §4.

---

## 9. Verdict on the adjudication *process*, and prioritized actions

**Was this motivated reasoning?** The confirmation-bias auditor's strong charge — that the accumulated deferrals made the design "unfalsifiable-before-trust" — was **refuted** in its strong form: the synthetic Step 0 is a real, now-available falsification target, and the two unconditional M2 fixes (count-as-gate; require a non-balance-biased scorer) are honest, provable fixes, not dodges. So the deferrals are largely *legitimate*, not rationalization. **But** they share one real failure mode: taken together they left **no committed default** (§2) and let the **plan body drift from the adjudications** (§3). That is the true residual risk — not bias, but *under-commitment*.

**Prioritized actions:**

1. **(Major — reverse the over-correction.)** Split Step 0 into method-validation (blind synthetic/control) **and** a separately-labeled **premise check** (panel crossing + cross-screen/RNAi, numeric pass/fail) run *before* building the stack. (§1)
2. **(High.)** Commit a concrete **default scorer configuration** now, and use the synthetic Step-0 genes as the immediate down-select target. Make the default ε-free by construction. (§2)
3. **(High.)** **Reconcile the plan body** with the adjudications (§6.3, Step 1 contract, D4/§12) and add a one-paragraph resolved-pipeline spec naming gate / significance / rank once each. (§3)
4. **(Medium.)** **Name the significance engine** as SuperDendrix/NormLRT-family; pull its comparison forward; **calibrate empirically** on true-negatives; **decouple** significance from the modality gate with an orthogonal graded-vs-switch discriminator. (§4)
5. **(Medium/cheap.)** Standing genome-wide CN/escaper QC number; decompose σ_E by CN in Step 0; add a fifth (subset-CN) synthetic gene. (§5)
6. **(Low.)** Price Axis-2's structure-matched pool before adopting it. (§6)
7. **Preserve** the injection/registry architecture and the resampling taxonomy unchanged. (§7)

**Bottom line:** the adjudications survived a strict, refute-first meta-review with **no critical and one major**, plus two confirmed strengths and two refuted criticisms — they were, on the whole, sound rather than motivated. The work left to do is not to re-argue the findings but to **commit** (a default scorer, a reconciled plan) and to **un-defer one thing** (the biological premise check), so the design becomes buildable and falsifiable before a line of it is trusted.
