# AML Mitochondrial Proteome Dependencies - Project Guidelines

This document is the source of truth for architectural conventions, data management, and coding standards for this PhD project. All scripts, pipelines, and AI agents must follow these rules so the repository stays reproducible, readable, and ready for thesis figure generation.

## 1. Architectural Philosophy
- **Datasets are registered inputs:** A dataset belongs in `data/raw/<dataset_name>` and is registered in `config/global_settings.yaml`. Do not create an app only because a new dataset exists.
- **Apps are reproducible workflows:** An app represents a biological question, thesis analysis, reusable data product, or final figure assembly workflow. Before creating an app, identify the scientific output or reusable data product it will produce.
- **Self-contained apps:** Each app must contain its own `README.md`, exploratory notebooks (`notebooks/`), executable scripts (`scripts/`), app-specific functions (`modules/`), and local parameters (`local_config.yaml`).
- **Shared utilities:** If a function, statistical test, plotting helper, or parser is required by more than one app, move it to `shared_utils/python/` or `shared_utils/R/`. Apps must never import code directly from other apps.

## 2. Data Management
- **Immutable raw data:** Data in `data/raw/` is read-only. Scripts must never overwrite or modify files in raw data directories.
- **Stage-based outputs:**
  - Cleaning, parsing, and merging scripts write to `data/interim/`.
  - Final matrices or tables ready for modeling, statistical analysis, or plotting write to `data/processed/`.
- **File-based app handoff:** If one app depends on another, it must read a saved `.csv`, `.tsv`, `.parquet`, `.feather`, or `.rds` file from `data/interim/` or `data/processed/`. Tight code coupling between apps is forbidden.

## 3. Python and R Workflow
- **Python-first analysis:** Use Python as the default language for ingestion, cleaning, joins, statistics, modeling, and pipeline orchestration.
- **R for visualization when useful:** Use R intentionally for visualization-heavy work when packages such as `ggplot2`, `ComplexHeatmap`, or other R plotting tools are the best fit.
- **Clean language handoff:** Python scripts should write stable intermediate or processed files. R scripts should read those files and write final figures or plot-ready tables to centralized outputs.
- **Scripts over notebook state:** Notebooks are for exploration and drafts. Final results and thesis figures must be reproducible from scripts.

## 4. Configuration Management
- **Single source of truth:** `config/global_settings.yaml` is the sole authority for global parameters, thresholds, and raw data directory paths. Do not maintain separate Python (`.py`) or R (`.R`) files for global variables.
- **Dynamic loading:** Always use `shared_utils/python/config_loader.py` or `shared_utils/R/config_loader.R` to import settings. These loaders resolve relative paths into absolute paths to avoid execution-directory errors.
- **Local settings:** App-specific parameters belong in `apps/<app_name>/local_config.yaml`, not in the global config unless they affect multiple apps.

## 5. Automation (`manage.py`)
To maintain structural integrity, scaffolding must be done via the CLI:
- **New app:** Run `./manage.py startapp <app_name>` to create a reproducible workflow module.
- **New dataset:** Run `./manage.py add_dataset <dataset_name>` to create the raw data folder and register the dataset in `global_settings.yaml`.

## 6. Standard App Layout
Each app should follow this structure:
- `README.md`: purpose, inputs, outputs, and run instructions
- `local_config.yaml`: app-specific parameters only
- `notebooks/`: exploratory work, drafts, and sanity checks
- `scripts/`: reproducible entry points with clear, workflow-specific names
- `modules/`: app-specific helper code
- `docs/`: optional short notes explaining decisions, not generated results
- `tests/`: automated tests and regression suites (pytest)

Document the intended script order in the app `README.md` when a workflow requires multiple steps.

**Running scripts and tests:** run from the project root with `PYTHONPATH=.` set — e.g. `PYTHONPATH=. python apps/<app>/scripts/<script>.py` and `PYTHONPATH=. pytest apps/<app>/tests/`. Note that `manage.py startapp` does not currently scaffold a `tests/` directory; add one when an app needs a suite.

## 7. Centralized Outputs and Figure Tracking
- **No local results folders:** Apps must not have their own internal `results/` folders.
- **Centralized artifacts:** Save generated artifacts under the app namespace, such as `outputs/figures/<app_name>/` and `outputs/tables/<app_name>/`.
- **Figure manifest:** Track thesis and publication figures in `outputs/figure_manifest.yaml`, including the figure ID, owning app, generating script, input files, output files, and caption notes.
