#!/usr/bin/env bash
# Download the IMPC data release `results/` directory (analysis-ready CSVs) into
# data/raw/impc/. Idempotent (curl -C - resumes partial files), retries on
# transient failure, and verifies gzip integrity at the end.
#
# Run from the project root:   bash apps/MousePhenotypeAnalysis/scripts/download_impc.sh
# Registers nothing — run `./manage.py add_dataset impc` first (see docs/impc_download.md).
set -uo pipefail

# Resolve repo root from this script's location (scripts/ -> app -> apps -> root).
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../../.." && pwd)"

BASE="https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/latest/results"
DEST="$ROOT/data/raw/impc"
mkdir -p "$DEST"

FILES=(
  "README.md"
  "data-overview-1-summary.csv.gz"
  "data-overview-2-top-level-mp.csv.gz"
  "data-overview-3-mp.csv.gz"
  "fertility-1-summary.csv.gz"
  "fertility-2-conflicting.csv.gz"
  "fertility-3-detailed.csv.gz"
  "gene-mp-association-1.csv.gz"
  "gene-mp-association-2.csv.gz"
  "genotype-phenotype-assertions-3I.csv.gz"
  "genotype-phenotype-assertions-ALL.csv.gz"
  "genotype-phenotype-assertions-EUROPHENOME.csv.gz"
  "genotype-phenotype-assertions-IMPC.csv.gz"
  "genotype-phenotype-assertions-MGP.csv.gz"
  "hits-per-top-mp-1-annotations.csv.gz"
  "hits-per-top-mp-2-lines.csv.gz"
  "hits-per-top-mp-3-genes.csv.gz"
  "laczExpression.csv.gz"
  "phenotypeHitsPerGene.csv.gz"
  "phenotypeHitsPerLine.csv.gz"
  "phenotypeHitsPerParameter.csv.gz"
  "phenotypeHitsPerProcedure.csv.gz"
  "procedureCompletenessAndPhenotypeHits.csv.gz"
  "statistical-results-ALL.csv.gz"
  "viability.csv.gz"
)

echo "=== IMPC results/ download: ${#FILES[@]} files -> $DEST ==="
for f in "${FILES[@]}"; do
  out="$DEST/$f"
  # keep the upstream results README under a distinct name so it doesn't
  # collide with the app's own docs when browsing data/raw/impc/.
  if [ "$f" = "README.md" ]; then out="$DEST/IMPC_results_README_upstream.md"; fi
  echo "--- $f ---"
  curl -fSL --retry 5 --retry-delay 5 --retry-all-errors -C - -o "$out" "$BASE/$f" \
    && echo "OK   $f ($(du -h "$out" | cut -f1))" \
    || echo "FAIL $f"
done

echo ""
echo "=== gzip integrity check ==="
ok=0; bad=0
for gz in "$DEST"/*.csv.gz; do
  if gzip -t "$gz" 2>/dev/null; then ok=$((ok+1)); else echo "CORRUPT: $gz"; bad=$((bad+1)); fi
done
echo "gzip OK=$ok BAD=$bad"
du -sh "$DEST"
echo "=== IMPC download complete ==="
