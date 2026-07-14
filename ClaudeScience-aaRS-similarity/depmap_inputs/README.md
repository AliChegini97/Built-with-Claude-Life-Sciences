# DepMap / Sanger inputs

The large derived-data CSVs used by Part IV are **not committed** (kept out of the repo to avoid large dataset files). They are small subsets of public releases and are fully regenerable.

## Files kept here
- `depmap_provenance.json` — release provenance, anchor-line ModelIDs, and subset construction details.
- `replication_constraint.json` — why the reachable Sanger Project Score freeze cannot serve as the cross-dataset buffering replicate, and the within-DepMap substitute used instead.

## Files NOT committed (regenerate as below)
| File | What it is | Source |
|---|---|---|
| `aars_geneeffect_24q4.csv` | CRISPR gene-effect (Chronos), 37 aaRS × cell lines | DepMap Public **24Q4** `CRISPRGeneEffect.csv` |
| `aars_expression.csv` | Expression log2(TPM+1), 37 aaRS × cell lines | DepMap `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (a release **later** than 24Q4 — join on ModelID; documented in provenance) |
| `sanger_scaledBF_aars.csv` | Sanger Project Score scaled Bayesian factors, aaRS subset | Sanger 2018/2019 `essentiality_matrices.zip` (Cell Model Passports) |

### Regenerate
1. Download the DepMap 24Q4 matrices from the DepMap portal (figshare article for 24Q4) and the Sanger `essentiality_matrices.zip` from Cell Model Passports.
2. Subset each matrix to the 37 aaRS in `data/aars_master_roster.csv` (gene columns are `SYMBOL (Entrez)` in DepMap; strip to symbol).
3. Anchor ModelIDs and the exact subsetting logic are in `depmap_provenance.json`.

**Data use:** DepMap is released under CC BY 4.0 (Broad Institute); Sanger Project Score under CC BY 4.0 (Wellcome Sanger Institute). Cite the original releases if you use these subsets.
