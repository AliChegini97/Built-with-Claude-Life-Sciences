# Follow-up: GMM mixture-prior & PPCA are non-convex EM fits (robustness, not just reproducibility)

Status: **open / deferred.** Reproducibility is already handled (pinned via seeds +
`sorted()` input ordering, July 2026). This note is about *robustness* — the estimates
still depend on initialization / an arbitrary subsample; we've only fixed *which* local
optimum we land on, not the fact that a different (equally valid) seed or ordering could
give a materially different answer.

## What / where

Two estimators in the variability pipeline are non-convex EM fits, so their result
depends on initialization and (for GMM) on which data subset is fit.

- **GMM mixture prior** — `apps/DepMapVariablyEssential/modules/legacy_variability.py`,
  `_estimate_prior`, the `"mixture"` branch (~L217–241):
  - `GaussianMixture(n_components=2, random_state=42)` runs with `n_init=1` → a single
    k-means-initialised fit → one local optimum.
  - For populations > 100k it subsamples with a *seeded, positional* `rng.choice`
    (~L231–232): a different array order means a different subset means a different
    `pi_e`. Sorting the population (already done) makes it deterministic, but it is
    still an arbitrary subset, not a representative one.
  - Feeds the posterior-boundary prior `pi_E` → the `*_MixPrior_*` variability columns.

- **PPCA** — `apps/DepMapVariablyEssential/modules/normalized_pca_variability.py`,
  `calculate_ppca_variability` (~L311): `np.random.seed(42)` before `model.fit` pins the
  `ppca` package's EM initialisation to one local optimum; single run. Feeds
  `ppca_final_rank`.

## Suggested robustness fixes (when picked up)

- **GMM**: set `n_init` > 1 (e.g. 5–10) and keep the best-likelihood fit; drop the
  positional subsample (a 1-D 2-component GMM is cheap even at >100k points) or replace
  `rng.choice`-by-position with a representative/stratified sample. Optionally report the
  spread of `pi_E` across restarts as a stability diagnostic.
- **PPCA**: run several EM restarts from different seeds and select the highest marginal
  likelihood, or explicitly document the local-optimum caveat; sanity-check that
  `ppca_final_rank` is stable across seeds on real data.

## Why deferred

Current behaviour is reproducible and the seeds/sorting make runs comparable. These are
quality/robustness improvements, not correctness bugs, and they *change output values* —
so they should be done deliberately, with a before/after biology check (RARS2 /
mito-aaRS / mitoribosome enrichment should be unchanged or improved).

Related: the PCA/RPCA order-sensitivity was a *solver* bug (randomized `TruncatedSVD` on a
near-degenerate spectrum), already fixed by switching to an exact SVD (commit `1e67f36`).
The trailing-component-weighting fragility in the PCA family is a separate open item.
