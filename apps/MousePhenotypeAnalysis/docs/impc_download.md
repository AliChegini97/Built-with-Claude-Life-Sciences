# Downloading the IMPC Dataset

How the International Mouse Phenotyping Consortium (IMPC) data used by the
`MousePhenotypeAnalysis` app was obtained, what was and was not downloaded, and
how to reproduce the download. For *what the data is scientifically*, see
[`what_is_IMPC.md`](what_is_IMPC.md); for a file-by-file walkthrough with example
rows, see [`../notebooks/impc_datasets_overview.ipynb`](../notebooks/impc_datasets_overview.ipynb).

---

## 1. What we downloaded

| Field | Value |
|---|---|
| **Resource** | IMPC bulk data release, `results/` directory (analysis-ready CSV reports) |
| **Release** | **Data Release 24.0** (files dated **2026-03-16**) |
| **Source** | EMBL-EBI public FTP (served over HTTPS) |
| **Base URL** | `https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/latest/results/` |
| **Downloaded on** | 2026-07-09 |
| **Destination** | `data/raw/impc/` (immutable raw stage; gitignored) |
| **Files** | 24 gzipped CSV reports + the upstream `README.md` (saved as `IMPC_results_README_upstream.md`) |
| **Total size** | ≈ 570 MB compressed (dominated by the 538 MB `statistical-results-ALL.csv.gz`) |
| **Config entry** | `DATASETS.IMPC` in [`config/global_settings.yaml`](../../../config/global_settings.yaml) |

The IMPC publishes each release under
`.../all-data-releases/release-XX.X/`, and `latest/` is a symlink to the current
one (24.0 at time of download). We pinned the **content** by recording the
release number and file dates here and in the config, but pulled from `latest/`
for convenience — re-running the download after a new release would fetch newer
files, so treat the version recorded in the config (`VERSION: "24.0"`) as the
source of truth for what is on disk.

### Files pulled (all from `results/`)

Grouped as registered under `DATASETS.IMPC.FILES` in the global config:

- **Full statistical dump:** `statistical-results-ALL.csv.gz` (538 MB) — every
  (gene × parameter × zygosity × centre) statistical test, significant *and*
  non-significant.
- **Genotype→phenotype assertions (significant calls only):**
  `genotype-phenotype-assertions-{ALL,IMPC,3I,EUROPHENOME,MGP}.csv.gz`.
- **Essentiality-adjacent screens:** `viability.csv.gz`,
  `fertility-{1-summary,2-conflicting,3-detailed}.csv.gz`.
- **Gene ↔ MP-term summaries:** `gene-mp-association-{1,2}.csv.gz`.
- **Phenotype-hit rollups:** `phenotypeHitsPer{Gene,Line,Parameter,Procedure}.csv.gz`,
  `procedureCompletenessAndPhenotypeHits.csv.gz`.
- **Expression & overview:** `laczExpression.csv.gz`,
  `data-overview-{1-summary,2-top-level-mp,3-mp}.csv.gz`,
  `hits-per-top-mp-{1-annotations,2-lines,3-genes}.csv.gz`.

> **Note on split reports.** Several logical tables (`fertility`,
> `gene-mp-association`, `data-overview`, `hits-per-top-mp`) are shipped as
> numbered fragments that the upstream README recombines with a `cat` +
> `'""'`-separator recipe. We keep the fragments as-is on disk; the notebook and
> loaders read the fragment that matters (usually the first/summary section)
> rather than reconstructing the multi-table original.

---

## 2. What we deliberately did **not** download

The release also ships several sibling directories that are **backend/rebuild
artifacts, redundant with `results/` for analysis**, and much larger:

| Directory | What it is | Why skipped |
|---|---|---|
| `cores/` | Per-core Apache-Solr index exports as `.tar` (experiment, gene, genotype-phenotype, statistical-result, images, mp, pipeline, product, phenodigm, mgi-phenotype) | Raw search-backend dumps for standing up a local IMPC Solr; multi-GB; the same content is already summarised in the `results/` CSVs |
| `mongo/` | Gzipped MongoDB database dump | DB rebuild artifact |
| `impc-kg/` | IMPC Knowledge Graph entities/relationships as JSON | Graph-DB rebuild artifact |
| `impc-bulk-api/` | JSON payloads backing the bulk REST API | API cache, redundant with CSVs |
| `spa/`, `genome-browser/`, `mongo/`, `input/` | Web single-page-app assets, genome-browser tracks, ETL inputs | Not analysis data |

If a future analysis needs specimen-level measurements or images that the CSV
reports don't expose, the `cores/experiment_*.tar` and
`cores/statistical-result_*.tar` exports (each with a matching `.md5`) are the
place to look — but that is a separate, deliberate pull, not part of this
baseline.

---

## 3. How to reproduce

The dataset was registered and fetched in two steps.

### Step 1 — register the dataset

```bash
./manage.py add_dataset impc
```

This creates `data/raw/impc/` and adds `DATA_RAW_IMPC` + a `DATASETS.IMPC`
stub to `config/global_settings.yaml`. The stub was then filled in with the
release metadata and the `FILES` / `SOURCES` maps (24 files) by hand.

### Step 2 — download the `results/` directory

The download is driven by a small, idempotent shell script that curls each file
with resume (`-C -`) and retry, then verifies gzip integrity:

```bash
BASE="https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/latest/results"
DEST="data/raw/impc"
mkdir -p "$DEST"
# one entry per file registered in DATASETS.IMPC.FILES, e.g.:
curl -fSL --retry 5 --retry-delay 5 --retry-all-errors -C - \
     -o "$DEST/statistical-results-ALL.csv.gz" \
     "$BASE/statistical-results-ALL.csv.gz"
# ... repeated for all 24 files ...
# integrity:
for gz in "$DEST"/*.csv.gz; do gzip -t "$gz" || echo "CORRUPT: $gz"; done
```

The exact script used lives in the app under
[`scripts/download_impc.sh`](../scripts/download_impc.sh).

### Verification

After download, every `.csv.gz` was checked with `gzip -t` (integrity) and
spot-checked by reading headers and row counts. The IMPC does **not** publish
MD5 checksums for the `results/` CSVs (only for the `cores/` tarballs), so
integrity relies on the gzip CRC and HTTP transfer checks. Re-running the script
is safe: existing complete files are skipped/resumed rather than re-fetched.

---

## 4. Provenance summary

- **Consortium:** International Mouse Phenotyping Consortium — <https://www.mousephenotype.org>
- **Release notes / README:** saved locally as
  `data/raw/impc/IMPC_results_README_upstream.md`; upstream at
  `.../latest/results/README.md`.
- **License:** IMPC data are released openly for research use; cite the IMPC and
  the relevant data release (DR24.0). See the portal's data-access / citation
  guidance.
- **Update policy:** IMPC re-releases on a roughly semi-annual cadence with
  incremental genome coverage. To move to a newer release, bump
  `DATASETS.IMPC.VERSION` / `RELEASE_DATE` and re-run the download script.
