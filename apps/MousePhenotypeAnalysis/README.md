# App: MousePhenotypeAnalysis

This app brings the **International Mouse Phenotyping Consortium (IMPC)** into the
project as an orthogonal, **in-vivo mammalian gene-essentiality and phenotype
axis**, to complement the in-vitro human CRISPR cell-line essentiality axis that
`DepMapVariablyEssential` is built on.

> **Status: initiated.** This README describes the app's purpose, the IMPC
> datasets it owns, and the *intended* analysis workflow. The dataset is
> downloaded and registered, and the introductory notebook + method docs are in
> place; the analysis scripts/modules are the next build-out step. Sections
> describing analyses are marked **(planned)** until their scripts land.

## Scientific Context

The project's central question is which genes are **variably / selectively
essential** in AML myeloid cells — with the mitochondrial translation apparatus
(mitoribosome, mt-aaRSs; flagship **RARS2**) as the leading biology. DepMap
answers this *in vitro*, one cancer-cell-line panel at a time. IMPC answers a
different but deeply related question *in vivo*: when you knock out a gene in the
**whole mouse**, what happens — is the animal even viable, is it fertile, and
which of ~28 organ/physiology domains break?

IMPC is the natural **orthogonal essentiality resource**:

- **Organismal essentiality.** The IMPC viability primary screen classifies each
  single-gene knockout line as **homozygous lethal, subviable, or viable** — a
  developmental/organismal analog of the cell-autonomous "common essential" call
  DepMap makes. Human/mouse essentiality concordance is an established,
  high-impact way to prioritise disease genes (see `docs/what_is_IMPC.md` and the
  literature review).
- **Phenotype breadth.** For viable knockouts, the standardized IMPReSS pipeline
  scores hundreds of parameters, annotated to the **Mammalian Phenotype (MP)
  ontology** — giving a syndrome-level readout (metabolism, hematopoiesis,
  hearing, vision, behaviour, …) that can be cross-referenced with the mito /
  mt-aaRS gene panel.
- **A validation lens for the flagship genes.** RARS2 and the YARS2 / FARS2 /
  EARS2 / NARS2 / mitoribosome panel have mouse orthologs; IMPC (plus its
  embryonic-lethal follow-up) gives an independent, in-vivo essentiality/phenotype
  readout for them where a line exists.

The value proposition, the caveats (mouse↔human ortholog mapping,
organismal-vs-cell-autonomous essentiality, incomplete genome coverage,
germline-KO-vs-cancer-dependency), and the recommended integration are assessed
adversarially in [`docs/impc_for_this_project_assessment.md`](docs/impc_for_this_project_assessment.md).

## Inputs — the IMPC datasets

Downloaded from the IMPC bulk data release `results/` directory (Release 24.0,
2026-03-16) into `data/raw/impc/`, and registered under `DATASETS.IMPC` in
[`config/global_settings.yaml`](../../config/global_settings.yaml). How they were
obtained: [`docs/impc_download.md`](docs/impc_download.md). A file-by-file tour
with example rows and columns: [`notebooks/impc_datasets_overview.ipynb`](notebooks/impc_datasets_overview.ipynb).

The most relevant files for this project's essentiality axis:

- **`viability.csv.gz`** — homozygous lethal / subviable / viable call per KO
  line (the mouse essentiality screen). **Primary interest.**
- **`fertility-*.csv.gz`** — male/female fertility outcomes (a second
  essentiality-adjacent, reproduction-level phenotype).
- **`statistical-results-ALL.csv.gz`** — the full (gene × parameter × zygosity ×
  centre) statistical table (significant *and* non-significant), 538 MB.
- **`genotype-phenotype-assertions-*.csv.gz`** — the statistically significant
  gene→MP associations (the analysis-ready "hit" table).
- **`phenotypeHitsPerGene.csv.gz`**, `gene-mp-association-*.csv.gz`,
  `laczExpression.csv.gz`, and the completeness/overview rollups (see the
  notebook and config for the full 24-file manifest).

## Intended Workflow (planned)

Documented run order will be added here as scripts land. The anticipated
pipeline:

1. **`clean_impc_data.py` (planned)** — parse the raw `results/` CSVs into tidy,
   analysis-ready tables in `data/interim/` (viability per gene; a gene × MP-term
   significance matrix; the mito/mt-aaRS gene panel slice).
2. **`map_orthologs.py` (planned)** — resolve mouse marker symbols / MGI IDs ↔
   human gene symbols (the join key to DepMap), writing a stable ortholog map to
   `data/interim/`.
3. **`essentiality_concordance.py` (planned)** — join IMPC organismal
   essentiality (viability) to DepMap cell-line essentiality tiers (common /
   variably / non-essential) and human population constraint (gnomAD LOEUF/pLI,
   GeneBayes s_het), reusing the `DepMapVariablyEssential` outputs via
   file-based hand-off in `data/processed/`. Produces the cross-resource
   essentiality table + figures.

Apps hand off through files (`data/interim/`, `data/processed/`), never by
importing each other's code (see `GEMINI.md`).

## Documentation

Method and background notes live in [`docs/`](docs):

- [`what_is_IMPC.md`](docs/what_is_IMPC.md) — a complete review of what the IMPC
  is: consortium, pipeline (IMPReSS), knockout production, statistical analysis
  (PhenStat/OpenStats), the MP ontology, data releases/access, and the landmark
  essentiality/disease-gene findings.
- [`impc_download.md`](docs/impc_download.md) — exactly how the dataset was
  downloaded, what was and wasn't pulled, and how to reproduce it.
- [`impc_for_this_project_assessment.md`](docs/impc_for_this_project_assessment.md)
  — the adversarial assessment of using IMPC for this project: which datasets are
  most useful, how to integrate them, and a review of similar high-impact
  peer-reviewed work. **(generated by the multi-agent review; see below)**

## Standard Folders

- `local_config.yaml`: app-specific parameters (release selection, the
  mito/mt-aaRS gene panel, viability-category mappings).
- `notebooks/`: exploratory Jupyter notebooks. `impc_datasets_overview.ipynb`
  introduces every IMPC dataset with example rows/columns and provenance.
- `scripts/`: reproducible entry points. `download_impc.sh` fetches the release.
- `modules/`: app-specific helper code (data loaders, ortholog mapping) — planned.
- `tests/`: automated tests and regression suites (pytest) — planned.

## Execution

Run from the project root with `PYTHONPATH=.` set.

### 1. Register + download the IMPC data
```bash
./manage.py add_dataset impc        # once; creates data/raw/impc + config stub
bash apps/MousePhenotypeAnalysis/scripts/download_impc.sh
```

### 2. Explore the datasets
```bash
jupyter nbconvert --to notebook --execute --inplace \
  apps/MousePhenotypeAnalysis/notebooks/impc_datasets_overview.ipynb
```

### 3. Analysis pipeline
Documented here once the cleaning / ortholog / concordance scripts land.
