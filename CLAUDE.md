# CLAUDE.md

Working guidance for Claude Code in this repository. The full, tool-agnostic
architecture rules live in `GEMINI.md` and are imported below — treat them as
binding. This file adds the scientific context and the Claude-specific
conventions that `GEMINI.md` does not cover.

@GEMINI.md

## What this project is

PhD project (Schimmer lab, Medical Biophysics, University of Toronto):
**"Identifying Variable Dependencies in the Mitochondrial Proteome in Acute
Myeloid Leukemia (AML)."** The computational goal is to find genes that are
**variably essential** — essential in a *subset* of AML myeloid cell lines
rather than pan-essential — from DepMap CRISPR gene-effect screens, then follow
the biology. The leading hits are mitochondrial translation, the mitoribosome,
and mitochondrial aminoacyl-tRNA synthetases (mt-aaRSs); the flagship gene is
**RARS2**, with YARS2 / FARS2 / EARS2 / NARS2 as the validation panel.
Enrichment is run over GO and MitoCarta3 gene sets.

This repository is the **computational side only**. The wet-lab validation
(knockouts, Seahorse/OCR, Western blots, acid-urea Northern blots, MSR-seq of
mitochondrial fractions) lives outside the repo. There is a two-paper plan: one
bioinformatics-oriented, one biology/experiments.

**Why "variably essential" is subtle:** raw variance is not selective
essentiality. Pan-essential genes that swing between "lethal" and "hyper-lethal"
("death vs. more death") look highly variable but are not selective
vulnerabilities. A true hit must *cross the boundary* — non-essential (~0) in
some lines and essential (~ -1) in others. Keep this distinction in mind for any
variability, ranking, or enrichment work. See
`apps/DepMapVariablyEssential/README.md` for the full treatment.

## Where things live

- `apps/DepMapVariablyEssential/` — the one real app (the variability engine).
  Its `README.md` is the detailed method reference; `docs/` holds the math.
- `config/global_settings.yaml` — single source of truth for global paths,
  thresholds, and registered datasets. `apps/<app>/local_config.yaml` holds
  app-only parameters.
- `data/raw` (immutable, gitignored), `data/interim`, `data/processed`.
- `outputs/` (gitignored): figures/tables under `outputs/{figures,tables}/<app>/`;
  thesis figures are tracked in `outputs/figure_manifest.yaml`.

## Working conventions for Claude

- **Run scripts from the repo root with `PYTHONPATH=.`**, e.g.
  `PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/compare_all_algorithms_myeloid.py`.
- **Never modify `data/raw/`.** It is read-only and not committed — the raw
  DepMap / gnomAD files are fetched locally, so an empty `data/raw` is normal.
- **Load config through the loaders** (`shared_utils/python/config_loader.py`,
  `shared_utils/R/config_loader.R`); do not hardcode paths. Note: `local_config.yaml`
  is opened directly by app modules (e.g. `ground_truth.py`, `legacy_variability.py`),
  not through those loaders.
- **No per-app `results/` folders.** Write artifacts to `outputs/`.
- **Tests** live in `apps/<app>/tests/` and run under pytest from the repo root
  with `PYTHONPATH=.`.
- **Scaffold** new apps/datasets with `./manage.py startapp <name>` /
  `./manage.py add_dataset <name>` (note: `startapp` does not create a `tests/`
  directory — add one by hand).

## Gotchas / non-obvious facts

- **Three DepMapVariablyEssential tests are still pre-existing broken** (don't
  treat as regressions): `test_adversarial_and_boundary.py` and
  `test_gsea_stress.py` fail at *collection* because they import a removed
  classifier API (`train_and_optimize_classifiers`, `compute_cv_metrics`, module
  `myeloid_classifiers`) — left as-is pending a rewrite; `test_myeloid_pipeline.py`
  is stale (renamed script, nonexistent notebook, old output filenames) and needs
  `data/raw`. `test_reproduce_ml_variability.py` only fails for missing `data/raw`.
  Everything else in the suite passes.
- **Variability outputs are deterministic run-to-run** (previously they were not):
  `list(set(...))` cohort/gene intersections are now `sorted(set(...))`, the `ppca`
  fit is seeded, and the PCA/RPCA family uses an *exact* SVD (`_svd_loadings`,
  LAPACK) instead of the default randomized `TruncatedSVD`. The randomized solver
  was the real source of PCA/RPCA order-sensitivity (it approximates, and its error
  depended on sample order on the near-degenerate trailing components — `sorted()`
  alone only masked it); PCA/RPCA are now order-invariant at the algorithm level.
  Keep new intersections sorted.
- **DepMap release default is single-sourced**: `GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE`
  in `config/global_settings.yaml` (currently `DEPMAP25Q3`), read via
  `config_loader.get_default_release()`. The ground-truth / data-loading /
  constraint entry points all default to it; pass `release=` / `dataset_version=`
  to override.
- **Algorithms are named by method, not number**: Static, Dynamic, PCA, RPCA,
  PPCA, Likelihood1D (+ ML_LR/GDA/SVM). The old `AlgN_` / `algN_score` identifiers
  are gone — don't reintroduce them.
- **The PCA family has scoring variants**: each of PCA/RPCA/PPCA runs as `<FAMILY>`,
  `<FAMILY>_comm` (communality aggregation), and `<FAMILY>_comm_pa` (+ parallel-analysis
  component count), enumerated inline in `compare_all_algorithms_myeloid.py` (`pca_variants`).
  `aggregation` and `n_components` (int or `"auto"`) are params on the functions; the
  decomposition is an exact SVD (`_svd_loadings`), not randomized. Full spec:
  `docs/pca_family_methodology.md`. NB: `ppca.PPCA.var_exp` is *cumulative*, so the code
  takes first differences to get per-component weights (a fix that changed PPCA's baseline
  numbers; PCA/RPCA baselines are unchanged).
- **`b0` is the posterior decision boundary now** (`legacy_variability.py`): it's
  `P(essential|x)=0.5`, so it *shifts with `posterior_prior`* — but the equal-prior and
  `midpoint` paths stay byte-identical to the old equal-density crossing. The prior is
  resolved once and reused for `b0` and the band. `posterior_prior` gained non-Gaussian
  estimators: `mixture_kde` (non-parametric MLE), `mixture_skewnorm`, `mixture_t` (beside
  the GMM `mixture`); the pipeline compares them as `…_Posterior_MixPrior_{GMM,KDE,Skew,T}`.
  Density/crossing grids are one config knob: `VARIABILITY.GRID_POINTS` (default 1024).
  Full spec: `docs/boundary_methods.md`.
- **`IMPC` is now registered and downloaded** (Data Release 24.0, `data/raw/impc`,
  `DATASETS.IMPC` in the config) with its own app `apps/MousePhenotypeAnalysis`
  (in-vivo mouse-knockout essentiality/phenotype axis; `viability.csv.gz` is the
  key essentiality file). See that app's `docs/` for the review, download notes,
  and the adversarial fit-for-purpose assessment. **Human pathogenic-mutation
  datasets are still planned, not yet wired**; the registered datasets today are
  DepMap (25Q3 / 26Q1), gnomAD (GENE_CONSTRAINT), and IMPC.
