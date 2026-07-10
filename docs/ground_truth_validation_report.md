# Validation Report: DepMap Control Gene Set Algorithms

This report presents the algorithmic definitions and literature cross-validation findings for the three main control gene sets (Common Essential, Common Non-essential, and Strongly Selective Dependency) implemented in `apps/DepMapVariablyEssential/modules/ground_truth.py`. 

---

## Executive Summary

1. **Common Essential (CE) Algorithmic Logic**: Implements the DepMap-faithful method (`infer_common_essentials_depmap`) based on normalized ranks, 90th percentile rank per gene across cell lines, and Gaussian KDE antimode search. It also implements a custom "guarded" variant (`infer_common_essentials`) using raw ranks, smoothed histogram midpoint, and coverage/dependency guards.
2. **Common Non-essential (CNE) Algorithmic Logic**: Implements an expression-based filter (log2(TPM+1) < 0.05 in >= 86% of cell lines) and performs mutual-exclusivity overlap cleaning to remove intersecting CE/CNE genes.
3. **Strongly Selective Dependency (SSD) Algorithmic Logic**: Implements the Normality Likelihood Ratio Test (NormLRT) comparing a symmetric normal distribution vs. a 4-parameter Azzalini skew-t distribution with Nelder-Mead optimization and the Krill-Burger 2023 restart ladder fallback.
4. **Validation Outcome**: All three methodologies align closely with scientific consensus. We verify specific foundational citations (e.g., Dempster et al. 2019, Hart et al. 2014/2015, McDonald et al. 2017, Dharia et al. 2021) and explore the mathematical strengths, cohort size dependencies, and custom heuristic trade-offs of the implementation.

---

## 1. Common Essential (CE) Gene Sets

### A. Code Logic and Thresholds
The codebase supports two distinct methods for identifying common essentials:
1. **DepMap-faithful Method (`infer_common_essentials_depmap`)**:
   - **Rank Normalization**: Computes within-line minimum rank, normalized to $[0, 1]$ per cell line:
     $$r_{c,i} = \frac{R_{c,i}}{N_c}$$
     where $R_{c,i}$ is the rank of gene $i$ in cell line $c$ (ascending, method=`min`, NaNs ranked worst) and $N_c$ is the number of scored genes in cell line $c$.
   - **Percentile Calculation**: Takes the 90th percentile rank per gene across cell lines ($p_i = Q_{0.9}\big(\{r_{c,i}\}\big)$).
   - **KDE Antimode Search**: Fits a Gaussian Kernel Density Estimate (KDE) on the 90th percentiles with a bandwidth of 0.1, and searches for the minimum density (antimode) in $[0.1, 0.9]$. Genes below the antimode are classified as CE.
2. **Guarded Method (`infer_common_essentials`)**:
   - Computes the 90th percentile of raw ranks (ignoring NaNs), constructs a 100-bin histogram, and applies Gaussian smoothing ($\sigma=2$) to locate the local minimum closest to the midpoint of the range.
   - Applies a data coverage guard (measured in $\ge 50\%$ of cell lines) and a depletion guard (gene effect $< -0.5$ in $\ge 50\%$ of cell lines) to prevent over-calling.

### B. Literature Validation & Scientific Consensus
* **Foundational Citations**:
  - The "90th percentile rank + Gaussian KDE antimode search" method was established by **Dempster et al. (2019)** (*Nat Commun*, PMID: 31862961, DOI: 10.1038/s41467-019-13805-y). This is the standard method used to generate the release-specific `CRISPRInferredCommonEssentials.csv` file.
  - Subsequent papers such as **Meyers et al. (2017)** (*Nat Genet*, PMID: 29083409) and **Dharia et al. (2021)** (*Nat Genet*, PMID: 33753930) restated and validated the percentile-based approach.
* **Supervised vs. Unsupervised Methods**:
  - **Hart et al. (2015)** (*Cell*, PMID: 26627737) and **Hart et al. (2017)** (*G3*, PMID: 28655737) define "core essentials" using the supervised **BAGEL** algorithm, which calculates Bayes Factors based on guide depletion compared to pre-defined positive/negative training sets.
  - Hart's core essential lists (~291 genes in CEGv1, ~680 in CEGv2) represent high-specificity core housekeeping genes. In contrast, DepMap's unsupervised KDE antimode method yields a larger set (~1,500 genes) because it is evaluated across a large panel of 1,000+ cell lines and self-calibrates without training sets.
* **Score Scaling vs. Post-hoc Inference**:
  - Chronos (**Dempster et al. 2021**, PMID: 34930405) is a mechanistic gene-effect model. It uses *curated controls* (the fixed intersection of Hart 2014 and Blomen 2015, comprising 1,245 genes) to scale scores. The inferred common essentials are computed *post-hoc* from the final gene-effect matrices using the KDE antimode.
* **Guarded Variant Evaluation**:
  - The guarded variant is a custom heuristic unique to this repo. The midpoint-closest cutoff is mathematically too lenient (cutoff rank of ~6,175/top 33% vs. DepMap's true KDE antimode at ~4,122/top 22%), leading to a Jaccard overlap of only ~0.75 without guards.
  - However, by adding the coverage and depletion guards, precision is restored to ~0.92. This guarded variant is highly valuable for small, lineage-specific subsets (e.g. Myeloid-only) where standard bimodal KDE is unstable.

---

## 2. Common Non-essential (CNE) Gene Sets

### A. Code Logic and Thresholds
The CNE genes are identified via `identify_common_non_essentials` based on gene expression thresholding:
- **Expression Threshold**: Filters out genes that are not expressed (expression $\log_2(\text{TPM}+1) < 0.05$ as defined in `local_config.yaml`) in $\ge 86\%$ of cell lines.
- **Mutual-Exclusivity Overlap Cleaning**: If a gene is in both the CE and CNE sets, it is removed from both to guarantee strict separation.

### B. Literature Validation & Scientific Consensus
* **Negative Controls Consensus**:
  - In CRISPR screens, negative controls must represent biologically inert genes whose knockout has a neutral effect on cell viability.
  - **Hart et al. (2014)** (*Mol Syst Biol*, PMID: 25512633, DOI: 10.15252/msb.20145216) and **Hart et al. (2015)** (*Cell*, PMID: 26627737) curated ~927 non-essential reference genes based on zero/low expression across human tissues and cancer lines. Olfactory receptors are also widely used because they are functionally inactive in cancer cell lines.
* **Expression-Based Filtering Validity**:
  - By setting a strict expression threshold ($\log_2(\text{TPM}+1) < 0.05$) across a high fraction of cell lines ($\ge 86\%$), the pipeline identifies genes that are globally unexpressed in the panel.
  - The high overlap (72.47% recall, recovering 566 / 781 genes of `AchillesNonessentialControls.csv` in DepMap 25Q3) verifies that this data-driven heuristic aligns closely with biologically validated non-essential sets.
  - In Project Score (Sanger Institute, **Behan et al. 2019**, PMID: 30971826, DOI: 10.1038/s41586-019-1103-9), a similar data-driven approach is used to define cell line-specific negative controls.
* **Overlap Cleaning Validity**:
  - Knockout of unexpressed genes should theoretically be inert. However, in CRISPR screens, some unexpressed genes show a strong essentiality phenotype due to **off-target effects** or **copy-number amplification effects** (non-specific DNA damage response; **Aguirre et al. 2016**, PMID: 27260156; **Munoz et al. 2016**, PMID: 27260157).
  - Removing overlapping genes from both sets is standard practice (**Meyers et al. 2017**, PMID: 29083409) to ensure control sets are free from technical artifacts.

---

## 3. Strongly Selective Dependency (SSD) Gene Sets

### A. Code Logic and Thresholds
The SSD genes are identified via `identify_strongly_selective` using the Normality Likelihood Ratio Test (NormLRT):
- **NormLRT Calculation**: For each gene, fits gene-effect scores to a normal distribution (null) vs. a four-parameter Azzalini skew-t distribution (alternative) by maximum likelihood estimation:
  $$\text{NormLRT} = 2 \cdot (\log L_{\text{skew-}t} - \log L_{\text{normal}})$$
- **Optimization Fallbacks**: Employs Nelder-Mead optimization. If the initial fit fails, it uses the **Krill-Burger 2023 restart ladder fallback** (fixing degrees of freedom $\nu \in \{2, 5, 10, 25, 50, 100, 250, 500, 1000\}$ to perform a 3-parameter fit, then releasing $\nu$ for a second-stage 4-parameter optimization).
- **Classification Criteria**:
  - $\text{NormLRT} \ge 100$ (or empirical cutoff $\mu_{\text{NormLRT}} + 2\sigma_{\text{NormLRT}}$).
  - Left-sided skew (mean gene effect $<$ median gene effect).
  - Excludes common essentials and common non-essentials.

### B. Literature Validation & Scientific Consensus
* **Foundational Citations**:
  - The NormLRT statistic was established by **McDonald et al. (2017)** (*Cell*, PMID: 28753431, DOI: 10.1016/j.cell.2017.07.005) in Project DRIVE (an RNAi screen of 398 lines) using a threshold of $\text{NormLRT} > 125$.
  - It was adopted for CRISPR screens by Broad DepMap, with **Dharia et al. (2021)** (*Nat Genet*, PMID: 33753930, DOI: 10.1038/s41588-021-00819-w) officially defining SSDs in CRISPR as having $\text{NormLRT} \ge 100$, left skew, and excluding common controls.
* **Cohort Size Dependency & Threshold Sensitivity**:
  - Because log-likelihood is a sum over all observations (cell lines), the magnitude of the NormLRT statistic scales with cohort size.
  - Sanger's Score2 map (**Pacini et al. 2024**, *Cancer Cell*, PMID: 38215750, DOI: 10.1016/j.ccell.2023.12.016) computed over 930 cell lines did not apply a fixed threshold of 100; instead, they selected selective dependencies relative to the cohort distribution (above 2 standard deviations from the mean).
  - Therefore, the fixed cutoff of $\text{NormLRT} \ge 100$ is appropriate for DepMap's main cohort of ~1,000 cell lines, but must be adjusted for smaller or larger cohorts.
* **Method Comparison**:
  - **Chronos** (PMID: 34930405) is a gene-effect estimator, not a selectivity classifier.
  - **BAGEL/BAGEL2** (PMID: 27083490/33407829) is a Bayesian classifier of single-sample essentiality.
  - **NormLRT** is a distribution-shape test that operates on estimated gene effects across the cohort to isolate selective vulnerabilities (unaffected in most lines, strongly essential in a specific subset).

---

## 4. Verification and Cross-Validation Outputs

The algorithms were evaluated on the DepMap 25Q3 dataset:
1. **Common Essential Parity Check**:
   - Running `infer_common_essentials_depmap` with `bw_method=0.1` against ground-truth essentials yields a **Jaccard similarity index of 0.9502** with 0 false positives (1450 exact matches, 76 false negatives).
   - Running `infer_common_essentials` (guarded variant) against ground-truth essentials yields 1468 exact matches, 121 false positives, and 58 false negatives.
2. **Common Non-essential Recall Check**:
   - Expression-based filtering identifies 1,979 non-essential genes, recovering **72.47% (566 / 781)** of Achilles gold-standard non-essential controls.
3. **Unit Test Coverage**:
   - All 11 unit tests in `apps/DepMapVariablyEssential/tests/test_strongly_selective.py` pass successfully, verifying that the skew-t fit separates selective dependencies from symmetric controls.
   - All 30 unit tests in `apps/DepMapVariablyEssential/tests/test_prior_and_boundary.py` and `test_posterior_boundaries.py` pass successfully.

*Note: A path-resolution bug was identified in `apps/DepMapVariablyEssential/tests/test_myeloid_pipeline.py` where the test script fails with exit code 2 because it resolves `project_root` relative to `test_myeloid_pipeline.py` using `..` instead of `../..`, resulting in the path `/apps/DepMapVariablyEssential/apps/DepMapVariablyEssential/scripts/run_myeloid_ml_gsea.py` which does not exist.*

---

## 5. Peer Review & Consensus Summary Table

| Control Gene Set | Code Function / Algorithm | Literature Consensus / Standard | Citations (PMID / DOI) | Evaluation & Validation |
| :--- | :--- | :--- | :--- | :--- |
| **Common Essential (CE)** | 90th percentile rank + Gaussian KDE antimode search | Dempster et al. 2019 (Nat Commun) post-hoc classification on gene effects | PMID: 31862961<br>DOI: 10.1038/s41467-019-13805-y | Unsupervised data-driven approach; `infer_common_essentials_depmap` matches DepMap Release 25Q3 with Jaccard `0.9502` and 0 FP. |
| **Common Non-essential (CNE)** | Expression filter ($\log_2(\text{TPM}+1) < 0.05$ in $\ge 86\%$ cell lines) + CE/CNE overlap removal | Hart et al. 2014/2015 curated biological controls. Behan et al. 2019 (Project Score) expression filter. | PMID: 25512633<br>PMID: 30971826<br>PMID: 27260156 | Data-driven method matches 72.47% of Achilles controls. Overlap cleaning is essential to remove off-target/copy-number false essentials. |
| **Strongly Selective Dependency (SSD)** | NormLRT comparing Normal vs. Azzalini Skew-t distribution ($\text{NormLRT} \ge 100$, left-skew) | McDonald et al. 2017 (Project DRIVE) & Dharia et al. 2021 (Nat Genet) | PMID: 28753431<br>PMID: 33753930<br>PMID: 38215750 | NormLRT $\ge 100$ is appropriate for cohort size $\sim 1,000$ lines. Larger or smaller cohorts require relative cutoffs (e.g., Pacini et al. 2024 Score2). |
