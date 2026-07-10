# How DepMap Identifies "Common Essential" Genes: Algorithm, Formulas, and How Our Implementation Compares

## TL;DR
- DepMap's **`CRISPRInferredCommonEssentials.csv`** is produced by a **data-driven "90th-percentile rank + KDE-minimum" algorithm** run **once, on the full pan-cancer Chronos gene-effect matrix** (not per-lineage, and *not* part of the Chronos model itself).
- Procedure: within each cell line, **rank** every gene by its gene-effect score; **normalize** each rank to `[0, 1]` by dividing by the number of scored genes in that line; for each gene take the **90th-percentile normalized rank across cell lines** (its rank in "the most-dependent of the 10 % least-dependent lines" — i.e. "essential in ≥ 90 % of lines"); estimate the **density of those per-gene values with a Gaussian KDE**; and call **common-essential** every gene whose 90th-percentile ranking falls **below the point of minimum density between the two modes** of the (bimodal) distribution.
- Canonical smoothing: Gaussian kernel **width 0.1**, threshold rounded to `0.001` (Dempster et al. 2019). The live portal pipeline uses **`bw_method=0.3`** and searches the density minimum on `[0.1, 0.9]` — same algorithm, release-dependent bandwidth.
- Typical output: **~1,500–2,000 genes** (25Q3 local: **1,526**, byte-identical to `Gene.csv essentiality == "common essential"`).
- This **inferred** (per-release, data-driven) set is *distinct* from the curated **gold-standard `AchillesCommonEssentialControls.csv`** — the fixed **intersection of Hart 2014 and Blomen 2015** essential-gene lists, which is what actually **scales Chronos scores** (median essential → −1).
- **The faithful reproduction is `infer_common_essentials_depmap` (the default in `get_ground_truth_sets`); `infer_common_essentials` is the same *family* but does NOT match DepMap exactly and is retained as the "guarded" variant.** The material divergence of the guarded variant is the **cutoff-selection rule**: it picks the smoothed-histogram minimum *closest to the rank-range midpoint*, which lands too leniently (rank ≈ 6,175 / top 33 %; precision 0.75 vs DepMap). DepMap's true **KDE antimode** on normalized ranks (as implemented in `infer_common_essentials_depmap`) reproduces DepMap's released set at **Jaccard ≈ 0.95** (`bw_method=0.1`). See §6.

---

## 1. What "common essential" means at DepMap

A gene is **common (pan-) essential** if knocking it out is lethal across essentially the whole cell-line panel. The DepMap portal glossary (staff-authored) defines it operationally:

> "A gene which, in a large, pan-cancer screen, ranks in the top *X* most depleting genes in at least 90 % of cell lines. *X* is chosen empirically using the minimum of the distribution of gene ranks in their 90th-percentile least-depleting lines."
> — DepMap portal glossary (forum.depmap.org/t/definition-of-common-essential-genes/3171)

The emphasis is on **consistency of ranking**, not raw effect size: a gene can have a very negative mean and still fail to be common-essential if a subset of lines is non-dependent.

---

## 2. The exact algorithm (with formulas)

Let $g_{c,i}$ be the Chronos gene-effect score of gene $i$ in cell line $c$ (more negative = more depleting), over cell lines $c = 1..M$ and genes $i = 1..G$.

**Step 1 — Within-line rank.** In each cell line $c$, rank all genes by ascending gene effect (most-depleting = rank 1):

$$ R_{c,i} = \operatorname{rank}_{\text{asc}}\big(g_{c,i} \mid \{g_{c,j}\}_{j=1..G}\big). $$

**Step 2 — Normalize ranks to $[0,1]$.** Divide by the number of *scored* (non-missing) genes in that line, $N_c = \#\{j : g_{c,j}\text{ is measured}\}$:

$$ r_{c,i} = \frac{R_{c,i}}{N_c} \in [0, 1]. $$

**Step 3 — Per-gene 90th-percentile rank across lines.** For each gene $i$, take the 90th percentile of its normalized ranks over cell lines:

$$ p_i = Q_{0.9}\big(\{ r_{c,i} \}_{c=1..M}\big). $$

Interpretation: $p_i$ is the normalized rank gene $i$ achieves in its **90th-percentile least-dependent line** — the most-dependent line among the 10 % of lines *least* affected by its knockout. A **small** $p_i$ means the gene is top-ranked (essential) in **≥ 90 %** of lines.

**Step 4 — Density of the $p_i$ (Gaussian KDE).** The distribution of $\{p_i\}$ across genes is **bimodal** (a low-$p$ common-essential mode, a high-$p$ non-essential mode). Estimate its density:

$$ \hat f(p) = \frac{1}{G\,h}\sum_{i=1}^{G} K\!\left(\frac{p - p_i}{h}\right),\quad K = \text{Gaussian},\ h = \text{bandwidth}. $$

Canonical $h = 0.1$ (Dempster 2019); live portal $h$ via `bw_method=0.3`.

**Step 5 — Threshold at the antimode, and classify.** Let $t$ be the point of **minimum density between the two modes** (searched on $[0.1, 0.9]$ of normalized rank in the portal code):

$$ t = \arg\min_{p \in (\text{mode}_\text{ess},\ \text{mode}_\text{non})} \hat f(p),\qquad
\text{CommonEssential} = \{\, i : p_i \le t \,\}. $$

Genes below the antimode are common-essential. That's the whole method — **no absolute effect-size threshold** is applied.

### The actual pipeline code
`broadinstitute/depmap-portal` → `pipeline/preprocessing-pipeline/scripts/tda/CE_percentile_rank_analysis.py`, function `calculate_common_essential_genes` (paraphrased from the verified source):

```python
rank_data  = data.rank(axis=1, method='min', na_option='bottom')  # rank genes within each line
rank_data  = rank_data.div(data.notna().sum(axis=1), axis=0)      # normalize to [0,1] per line
percentile = rank_data.quantile(q=0.9)                            # per-gene 90th-percentile rank
density    = percentile.plot.density(bw_method=0.3)               # Gaussian KDE
threshold  = <x of minimum density between 0.1 and 0.9>           # antimode
common_essential = percentile <= threshold
```

The **Sanger `CoRe` R package** (`DepMap-Analytics/CoRe`, `CoRe.FiPer` / `CoRe.PercentileCF`, the "Fitness Percentile" method) is an independent implementation of the same rank + KDE-minimum cutoff, sharing the width-0.1 kernel — a useful cross-check for a Python port.

---

## 3. Scope and output size
- **Full pan-cancer cohort**, computed **once per release** — there is no per-lineage variant of this file.
- Result: **~1,500–2,000 genes** (23Q2: 1,552; 25Q3 local: 1,526). The released `CRISPRInferredCommonEssentials.csv` is **byte-identical** to the `Gene.csv` `essentiality == "common essential"` label.

---

## 4. Inferred vs. gold-standard controls (do not conflate)
| | `CRISPRInferredCommonEssentials.csv` | `AchillesCommonEssentialControls.csv` |
|---|---|---|
| Origin | **Data-driven**, from the screens themselves (this §2 algorithm) | **Curated gold standard**, fixed |
| Definition | 90th-percentile rank + KDE antimode | **Intersection of Hart 2014 ∩ Blomen 2015** essential lists |
| Changes per release? | Yes (recomputed each release) | No (fixed reference) |
| Used for | Downstream annotation / "common essential" label | **Scaling Chronos scores** (median essential → −1) |
| Size (25Q3 local) | 1,526 | 1,245 |

DepMap's Chronos first author (J. Dempster) states it directly: *"It's the `AchillesCommonEssentialControls` [used for scaling]. `CRISPRInferredCommonEssentials` are the genes determined to be common essential from the screens themselves."* (forum.depmap.org/t/…/2512). The gold-standard negative controls are the **Hart reference nonessentials** (`AchillesNonessentialControls.csv`).

## 4a. What the method is NOT
- **NOT part of Chronos.** The Chronos paper/repo (Dempster et al. 2021) only *consumes* a predefined common-essential set as benchmark/scaling controls; it produces gene effects and a separate per-line **probability of dependency** (`CRISPRGeneDependency`, a 2-class `gaussian_kde` mixture in `hit_calling.py`), not this rank-based list.
- **NOT from Hart et al. 2014.** That paper introduced **BAGEL** (a supervised per-gene Bayes Factor vs. reference essential/non-essential distributions) and the ancestral ~291-gene core-essential set — a different, supervised approach. Some secondary literature traces the percentile method to **Hart et al. 2015 (Cell 163:1515)**; neither Hart paper contains the 90th-percentile + KDE method, which originates in the **Dempster/Achilles 2019** pipeline.

---

## 5. References
- **Dempster, J.M., et al. (2019).** "Agreement between two large pan-cancer CRISPR-Cas9 gene dependency data sets." *Nat Commun* **10**:5817. doi:10.1038/s41467-019-13805-y (preprints bioRxiv 720243 / 604447). — **The method paper**; verbatim: *"the density of 90th percentile rankings was … estimated using a Gaussian kernel with width 0.1 and the central point of minimum density identified."*
- **Krill-Burger / Dempster, J.M., et al. (2023).** "Partial gene suppression improves identification of cancer vulnerabilities…" *Genome Biol* **24**:192. PMC10464129. — confirms the **rank-normalization-to-[0,1]** and 90th-percentile definition.
- **Dharia, N.V., et al. (2021).** "A First-Generation Pediatric Cancer Dependency Map." *Nat Genet* **53**:529. PMC8049517. — restates the definition ("central minimum in the histogram of gene ranks in their 90th-percentile least-dependent line").
- **Dempster, J.M., et al. (2021).** "Chronos: a cell population dynamics model…" *Genome Biol* **22**:343. doi:10.1186/s13059-021-02540-7. — Chronos model; *consumes* (does not define) common essentials.
- **Hart, T., et al. (2014).** "Measuring error rates in genomic perturbation screens: gold standards for human functional genomics." *Mol Syst Biol* **10**:733. doi:10.15252/msb.20145216. — BAGEL / core-essential reference (gold-standard origin, *not* the percentile method).
- **Blomen, V.A., et al. (2015).** "Gene essentiality and synthetic lethality in haploid human cells." *Science* **350**:1092. — the second half of the curated gold-standard intersection.
- **DepMap portal glossary / forum** (staff): forum.depmap.org/t/definition-of-common-essential-genes/3171; …/reference-essential-genes-for-chronos-score-scaling/2512.
- **Pipeline code:** `broadinstitute/depmap-portal` → `pipeline/preprocessing-pipeline/scripts/tda/CE_percentile_rank_analysis.py` (`calculate_common_essential_genes`). **Cross-check:** `DepMap-Analytics/CoRe` (`CoRe.FiPer`).

### Caveats
- **Bandwidth version drift:** primary papers use kernel width **0.1** (round 0.001); the live portal code uses **`bw_method=0.3`** on `[0.1, 0.9]`. Same algorithm — pin the value to the release you replicate.
- **Normalization nuance:** the 2019 prose says "score rank among all gene scores" without explicitly stating the ÷gene-count step, but the `[0,1]` normalization **is** explicit in the portal code and in PMC10464129 — treat it as canonical.
- Method reported **stable across 20Q1–25Q3**; the file was historically renamed from an `Achilles*` prefix.

---

## 6. Does THIS app's `infer_common_essentials` match DepMap? (No — here's why)

App implementation: `apps/DepMapVariablyEssential/modules/ground_truth.py::infer_common_essentials`. It is the **same method family** (within-line rank → per-gene 90th-percentile rank → density-minimum cutoff) but diverges on several points:

| # | Step | DepMap | This app | Impact |
|---|------|--------|----------|--------|
| A | Rank normalization | `rank / N_c` → `[0,1]` per line (`na_option='bottom'`) | **Raw ranks** `1..N`, NaN kept | Equivalent on a full, uniformly-scored cohort; **diverges on subsets / uneven NaN** |
| B | Density estimate | **Gaussian KDE** (`bw` 0.1 / 0.3) | **100-bin histogram** + `gaussian_filter1d(σ=2)` | Coarser; minor if bimodality is clear |
| C | **Cutoff selection** | **Antimode** = min density **between the two modes** (search `[0.1,0.9]`) | Local min **closest to the rank-*range* midpoint** | **Material** — see below |
| D | Missing values | `na_option='bottom'` (NaN ranked worst) | `np.nanpercentile` ignores NaN | Minor |
| E | Essentiality guard | **None** | **effect `< -0.5` in ≥50 % of measured lines + measured in ≥50 % of cohort** | Intentional app-only addition |
| F | Cohort | Full pan-cancer, one output | **Any subset** (e.g. Myeloid) via `cell_lines=` | Feature extension; "common essential" is inherently pan-cancer |

**The material divergence is (C).** DepMap thresholds at the **density antimode**; our code instead selects the smoothed-histogram minimum **nearest the midpoint of the rank range**, which overshoots into the non-essential shoulder. Empirically, on the full 25Q3 cohort vs DepMap's 1,526 inferred essentials (before the app's guard):

| Cutoff rule | cutoff rank | n genes | precision vs DepMap | Jaccard |
|---|--:|--:|--:|--:|
| App "closest to range-midpoint" (current) | 6,175 (top 33 %) | 2,023 | 0.75 | 0.75 |
| **DepMap KDE antimode** (min density between modes) | 4,122 (top 22 %) | 1,596 | **0.96** | **0.96** |

So the guarded variant's cutoff heuristic is the reason it historically **over-called** common essentials by ~500 genes. Two independent remedies exist, and **both are now implemented as separate functions**:
1. **Match DepMap** — replace (C) with the KDE antimode on **normalized** ranks (A), pinning bandwidth to the release. This reproduces DepMap's set at Jaccard ≈ 0.95 and needs **no** effect-size guard. **Implemented as `infer_common_essentials_depmap`** (the default `essential_method="depmap"` in `get_ground_truth_sets`).
2. **The app's guard (E)** — an *orthogonal* fix: instead of correcting the cutoff, it post-filters candidates to those that actually deplete (`effect < -0.5` in ≥50 % of measured lines). This also removes the over-calls (to precision ≈ 0.92) and additionally guards small-cohort / thin-evidence cases that DepMap never faces (DepMap only runs pan-cancer). **Retained as `infer_common_essentials`** (`essential_method="guarded"`).

**Bottom line:** the app now ships **both** — a faithful reproduction (`infer_common_essentials_depmap`, the default: normalized ranks + KDE + antimode, remedy 1) and a stricter, cohort-flexible guarded alternative (`infer_common_essentials`, remedy 2) that trades exact-DepMap-parity for robustness on lineage subsets. `get_ground_truth_sets(..., essential_method=...)` selects between them (default `"depmap"`). See the memory note `depmap-strongly-selective-normlrt` for the over-calling history and the fix.
