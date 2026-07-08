# AML Mitochondrial Proteome Dependencies

This repository contains the computational pipeline and analysis for identifying variable dependencies in the mitochondrial proteome in acute myeloid leukemia (AML). 

This project aims to establish a novel approach to identify biological vulnerabilities by integrating publicly available datasets. DepMap CRISPR knockout screens and gnomAD population-constraint data are wired in today; knockout mouse models (IMPC) and human pathogenic-mutation datasets are planned extensions (see [Registered datasets](#registered-datasets)).

## Scientific Aim

Rather than the pan-essential genes shared by most cancers, this project looks for **variably essential** genes — genes essential in only a *subset* of AML myeloid cell lines — from DepMap CRISPR gene-effect screens, on the rationale that subgroup-specific dependencies expose targetable vulnerabilities. The strongest signals fall in mitochondrial translation, the mitoribosome, and mitochondrial aminoacyl-tRNA synthetases (mt-aaRSs); the flagship dependency is **RARS2**, with YARS2/FARS2/EARS2/NARS2 as a validation panel. Candidate rankings are assessed by Gene Set Enrichment Analysis over GO and MitoCarta3 gene sets. This repository is the computational side of the project; wet-lab validation is maintained separately.

## Project Architecture

To manage the complexity of a PhD-scale project using many datasets, Python, and R, this repository uses a hybrid dataset-and-app workflow.

*   **`apps/`**: Reproducible workflows for biological questions, thesis analyses, reusable data products, or final figure assembly. Apps are not created only because a dataset exists.
*   **`config/`**: Centralized configuration management. The single source of truth is `global_settings.yaml`.
*   **`data/`**: Data is separated by stage:
    *   `raw/`: Immutable original datasets. **Read-only.**
    *   `interim/`: Cleaned, parsed, or merged intermediates.
    *   `processed/`: Final analysis-ready datasets for modeling, statistics, or plotting.
*   **`outputs/`**: Centralized display case for generated figures, tables, and the thesis figure manifest.
*   **`shared_utils/`**: Shared Python and R functions, plotting helpers, parsers, and configuration loaders.

## Apps vs. Datasets

Datasets are registered inputs under `data/raw/<dataset_name>` and in `config/global_settings.yaml`. Apps should answer a question or produce a reusable data product.

### Registered datasets

Registered today: **DepMap** CRISPR gene-effect and expression data (releases `DEPMAP25Q3` and `DEPMAP26Q1`) and **gnomAD** population-constraint data (under the `GENE_CONSTRAINT` dataset: LOEUF/pLI and GeneBayes s_het). Raw files are fetched locally and are not committed, so `data/raw/` holds only `.gitkeep` placeholders. Planned but not yet wired: **IMPC** knockout-mouse phenotypes and **human pathogenic-mutation** datasets.

Before creating an app, ask: "What scientific output or reusable data product will this app produce?" If the answer is only "this is where dataset X lives," register a dataset instead.

Each app should contain:

*   `README.md`: purpose, inputs, outputs, and how to run the workflow.
*   `local_config.yaml`: app-specific parameters only.
*   `notebooks/`: exploratory work, drafts, and sanity checks.
*   `scripts/`: reproducible entry points with clear, workflow-specific names.
*   `modules/`: app-specific helper code.
*   `docs/`: optional short notes explaining decisions.

Generated results should not be stored inside app-local `results/` folders. Use `outputs/figures/<app_name>/` and `outputs/tables/<app_name>/`.

## Python and R Workflow

Python is the default language for ingestion, cleaning, joins, statistics, modeling, and pipeline orchestration. R is used when it is the better tool for visualization-heavy work, such as `ggplot2` or heatmap-focused figure generation.

The handoff between languages should be file-based:

*   Python writes stable `.csv`, `.tsv`, `.parquet`, `.feather`, or `.rds` files to `data/interim/` or `data/processed/`.
*   R reads those files and writes final figures or plot-ready tables to centralized outputs.
*   Notebooks are for exploration; thesis figures and final results should be reproducible from scripts.
*   When a workflow has multiple steps, document the intended run order in the app `README.md`.

## Thesis Figure Tracking

Thesis and publication figures should be tracked in `outputs/figure_manifest.yaml`. The manifest maps figure IDs to the owning app, generating script, input files, output files, and caption notes so figures can be regenerated later.

## Getting Started

### Managing the Project
A custom CLI tool (`manage.py`) is provided at the root of the project to maintain structural integrity.

**To initialize a new analysis app:**
```bash
./manage.py startapp <app_name>
```

**To register a new dataset:**
```bash
./manage.py add_dataset <dataset_name>
```

### Configuration Loaders
Do not hardcode paths. Use the provided loaders to import global settings:

**Python:**
```python
from shared_utils.python.config_loader import load_config
config = load_config()
print(config['DIRECTORIES']['DATA_RAW'])
```

**R:**
```R
source("shared_utils/R/config_loader.R")
config <- load_config()
print(config$DIRECTORIES$DATA_RAW)
```

## Guidelines
Please refer to **`GEMINI.md`** for the strict rules regarding data immutability, script isolation, and architectural conventions.
