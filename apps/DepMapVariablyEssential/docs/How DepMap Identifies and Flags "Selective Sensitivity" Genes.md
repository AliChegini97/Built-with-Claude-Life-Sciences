# How DepMap Identifies and Flags "Selective Sensitivity" Genes: Algorithms, Formulas, and Thresholds

## TL;DR
- DepMap flags a gene as a **selective (or "strongly selective") dependency** using the **Normality Likelihood Ratio Test (NormLRT)**: it fits each gene's gene-effect profile across all cell lines to both a normal and a four-parameter skew-t distribution and computes $\text{NormLRT} = 2 \cdot (\log L_{\text{skew-}t} - \log L_{\text{normal}})$; a gene is called a **strongly selective dependency (SSD)** when **NormLRT ≥ 100** (originally >125 in Project DRIVE), the skew is left-sided (mean gene effect < median), and the gene is not already common-essential or non-essential.
- The continuous **gene effect** scores that NormLRT operates on come from **CERES** (Meyers 2017, now deprecated) and its successor **Chronos** (Dempster 2021, the current default since 21Q3), both scaled so common/pan-essential genes center at −1 and non-essential genes at 0; a separate **two-component mixture / EM model** converts each gene effect into a **probability of dependency**, and a cell line is called "dependent" when that probability **> 0.5**.
- These are three distinct layers you must not conflate: **gene-effect estimation** (CERES → Chronos), **binary dependency calling per cell line** (dependency probability > 0.5), and **selectivity classification across the cohort** (NormLRT/skew-t vs normal). Selectivity is a per-gene property; dependency probability is a per-gene-per-cell-line property.

## Key Findings

**1. Selectivity is defined by a likelihood-ratio test of distributional shape, not by effect size alone.** The core idea, introduced in McDonald et al. 2017 (Cell, Project DRIVE) and adopted by DepMap, is that a *common-essential* gene kills nearly all cell lines (a roughly normal, symmetric distribution of effects), a *non-essential* gene affects none (a normal distribution centered at 0), but a *selective* dependency produces a distribution with a heavy skewed tail — most cell lines unaffected, a subset strongly killed. The NormLRT quantifies how much better a skewed Student's-t distribution fits the gene's profile than a normal distribution does.

**2. The exact statistic is** $\text{NormLRT} = 2 \cdot (\log L_{\text{skew-}t} - \log L_{\text{normal}})$. The skew-t is fit with the `selm`/`st.mple` functions of Azzalini's `sn` R package (version 1.6–1, skew-t family), and the normal with `MASS::fitdistr` (version 7.3–51.5). This is stated verbatim in Dharia et al. 2021 ("A First-Generation Pediatric Cancer Dependency Map," Nature Genetics, PMC8049517): "The normLRT score is twice the difference of the log of the likelihood ratio of fitting to a skewed distribution and the log of the likelihood ratio of fitting to a normal distribution."

**3. Thresholds differ by dataset generation.** Original Project DRIVE (RNAi/ATARiS): NormLRT > 125. Modern DepMap CRISPR (CERES/Chronos): NormLRT ≥ 100 combined with negative (left-sided) skew, excluding common-essential and non-essential genes.

**4. Gene effect estimation evolved from CERES to Chronos.** CERES is an alternating-least-squares model treating each sgRNA log-fold-change as (gene effect + copy-number effect) × guide activity. Chronos is a mechanistic negative-binomial cell-population-dynamics model that supersedes CERES as the default from DepMap 21Q3 onward.

**5. Dependency probability is a per-cell-line two-component mixture with EM.** Each cell line's gene-effect distribution is decomposed into a null (non-expressed genes) density and a positive (common-essential) density, both fit nonparametrically by Gaussian kernel smoothing (bandwidth 0.05); a single EM free parameter (the null fraction, initialized at 0.85) yields a posterior probability that each gene effect represents true depletion. Dependency called at probability > 0.5.

## Details

### A. Gene-effect scores: CERES (deprecated) then Chronos (current)

**CERES (Meyers et al. 2017, Nature Genetics, doi:10.1038/ng.3984).** CERES models the observed sgRNA depletion (log-fold change) as the product of a guide-activity score and the sum of a gene-knockout effect and a copy-number effect. In schematic form, the predicted depletion of guide *i* in cell line *j* is:

$$ \hat{D}_{ij} = a_i \cdot ( g_{G(i),j} + h_j(n_{ij}) ) + o_i $$

where:
- **$g_{G(i),j}$** = gene-knockout effect (the "gene effect" score) of the gene G(i) targeted by guide i, in cell line j — this is the quantity of interest;
- **$h_j(n_{ij})$** = copy-number effect, a monotonically decreasing function of the number of cut sites $n_{ij}$ (accounting for multiple genome alignments and the copy number at each locus) fit per cell line j;
- **$a_i$** = guide activity score, constrained to [0,1], capturing how efficaciously guide i produces the expected depletion;
- **$o_i$** = a guide-specific offset.

CERES minimizes the squared error between $\hat{D}_{ij}$ and observed depletion, plus a regularization term $\lambda_g$ penalizing each cell line's gene score deviation from the shared mean gene effect. Two constraints: guide activity in [0,1], and copy-number effect functions monotonically decreasing. Because the objective is not jointly convex, CERES uses **alternating least squares** (solve gene + CN effects with guide activities fixed, then solve guide activities/offsets). DepMap set the critical hyperparameter **$\lambda_g = 0.4$** — a deliberate compromise: higher values give cleaner common-essential/non-essential separation but "compress the scores of selective essential genes," which would harm exactly the selective-dependency detection that NormLRT depends on.

**Normalization (both CERES and Chronos):** Scores are shifted and scaled per cell line so that the **median of non-essential (negative-control) genes = 0** and the **median of common-essential (positive-control) genes = −1**. This makes gene effects interpretable on an absolute scale (0 = no effect, −1 = typical pan-essential killing) and reduces technical confounding.

**Reference gene sets (controls):** Negative controls = Hart et al. non-essential gene list (nonessentials.txt). Positive controls = common-essential genes, taken (from 19Q3 onward) as an intersection of orthogonal gene-trap (Blomen et al., KBM7/HAP1 overlap) and CRISPR-KO (Hart et al. "daisy" method, BF > 0 in >half of samples) studies — 1,248 genes in common_essentials.txt. For dependency-probability nulls, per-cell-line unexpressed genes (CCLE TPM < 0.02) are used, falling back to Hart non-essentials when expression is unavailable.

**Screen-quality control (Dempster 2019, doi:10.1101/720243).** Replicates/cell lines are dropped using **NNMD (null-normalized mean difference)** = (mean essential LFC − mean non-essential LFC) / (SD of non-essential LFC); threshold −1.0 (more negative = better). Replicate reproducibility requires Pearson r ≥ 0.61 on high-variance genes. Fingerprinting requires SNP-call correlation ≥ 0.9 and z-score ≥ 3.0. Experimental confounders (pDNA batch, Cas9 activity, NNMD, replicate correlation) explain ~11.9% of variance; **Removal of Confounding Principal Components (RCPC)** removes the first 6 PCs, then rescales so median negative control = 0 and median positive control = −1.

**Chronos (Dempster et al. 2021, Genome Biology 22:343, doi:10.1186/s13059-021-02540-7).** Chronos is a mechanistic model of cell population dynamics. For an sgRNA i targeting gene g in cell line c, the number of cells carrying that guide at time t is modeled as a mixture of a successfully-edited subpopulation (growing at the perturbed rate) and an unedited subpopulation (growing at the unperturbed rate R_c):

$$ N_{cj}(t) \propto p_{cj} \cdot \exp(R_c \cdot (1+r_{cg}) \cdot (t-d_g)) + (1-p_{cj}) \cdot \exp(R_c \cdot t) $$

where:
- **$r_{cg}$** = gene fitness effect = $R^*_{cg}/R_c - 1$ (fractional change in growth rate from knockout) — the primary output, analogous to the CERES gene effect;
- **$R_c$** = unperturbed growth rate of cell line c (constrained positive, mean 1);
- **$p_{cj} = p_c \cdot p_i$** = probability guide j achieves functional knockout, factored into a per-cell-line efficacy $p_c$ and a per-sgRNA efficacy $p_i$ (both in [0,1]);
- **$d_g$** = gene-specific delay between infection and phenotype onset (default 3 days).

Readcounts are modeled directly with a **negative binomial (NB2) noise model** with overdispersion parameter a, rather than Gaussian log-fold-changes. The negative log-likelihood (retaining only $\mu$-dependent terms) is minimized; parameters are fit by AdamOptimizer in TensorFlow. Regularization includes: gene mean strongly regularized toward 0 ($\chi_{r1} = 0.1$); a smoothed hierarchical kernel prior over genes with similar mean effect (Gaussian kernel width $\sigma = 5$ in rank space); a guide-efficacy penalty forcing $\geq 2$ guides toward efficacy 1 ($\chi_p = 0.5$). **Copy-number correction** is post-hoc: a 2D spline in (mean gene effect, copy number) is fit to explain as much CN-driven variance as possible, and the residuals are the corrected gene effects — correcting both cutting toxicity and the incomplete-knockout bias in essential genes that CERES worsened.

Chronos exhibits the lowest copy-number and screen-quality bias of the methods evaluated and out-performed CERES on control separation: per the published paper, "Chronos outperformed CERES by 38% (ratio of cell line means) in Achilles (paired Student's t test p = 5.9 × 10⁻²⁷⁵, N = 767) and 39% in Project Score (p = 1.6 × 10⁻¹¹⁰, N = 317)" by NNMD. It can also exploit multiple time points, unlike CERES.

**Current vs deprecated:** CERES was the DepMap CRISPR default through 21Q2. **Chronos replaced CERES beginning 21Q3, and Chronos is the default in all subsequent releases.** For RNAi data, **DEMETER2** (McFarland et al. 2018, Nature Communications, doi:10.1038/s41467-018-06916-5) is the gene-effect model — a hierarchical Bayesian model separating on-target gene effects from seed-based off-target effects (two 7-mer seed sequences per shRNA), on a similar (but noisier) −1/0 absolute scale, applied to combined Achilles + DRIVE + Marcotte RNAi datasets. Its predecessor DEMETER (D1) and the earlier ATARiS/RSA gene scores (Project DRIVE) are historical.

### B. NormLRT / Skewed-LRT: the selectivity metric

**Statistical model.** For a given gene, take the vector of its gene-effect scores across all N cell lines. Fit two models by maximum likelihood:
- **Normal (null):** N(μ, σ²), 2 parameters, via `MASS::fitdistr`.
- **Skew-t (alternative):** the four-parameter Azzalini–Capitanio skew-t, via `sn::selm`/`st.mple` (family "ST"). With z = (x − ξ)/ω its density is

$$ f(x) = \frac{2}{\omega} \cdot t_\nu(z) \cdot T_{\nu+1}\left( \alpha \cdot z \cdot \sqrt{\frac{\nu+1}{\nu+z^2}} \right) $$

where **$\xi$** = location, **$\omega$** = scale ($>0$), **$\alpha$** = slant/skewness (sign gives skew direction; $\alpha=0 \rightarrow$ ordinary t), **$\nu$** = degrees of freedom (tail heaviness; $\nu \rightarrow \infty \rightarrow$ skew-normal); **$t_\nu$** is the standard Student-t density and **$T_{\nu+1}$** the Student-t CDF with $\nu+1$ df. (Note: DepMap papers do not print this PDF; they specify it operationally via the `sn` package. This is the operative density.)

**The statistic:**

$$ \text{NormLRT} = 2 \cdot ( \log L_{\text{skew-}t,\max} - \log L_{\text{normal},\max} ) $$

Larger NormLRT ⇒ the skew-t fits materially better ⇒ the profile is skewed/heavy-tailed/outlier-driven ⇒ selective. The test is agnostic to skew direction and sensitive even to a single outlier cell line, and it "incorporates the magnitude of the phenotypic effect" (McDonald 2017).

**Implementation robustness (Krill-Burger et al. 2023, Genome Biology 24:192, doi:10.1186/s13059-023-03020-w).** "In the event that the default fit to the skew-t distribution fails, a two-step fitting process is invoked. This involves keeping the degrees of freedom parameter (nu) fixed during an initial fit and then using the parameter estimates as starting values for a second fit without any fixed values. This process repeats up to 9 times using nu values in the list (2, 5, 10, 25, 50, 100, 250, 500, 1000)." Numerical optimization does not guarantee reaching the global maximum.

**Thresholds and the "call":**
- **Project DRIVE (McDonald et al. 2017, Cell 170:577–592, RNAi/ATARiS, 398 cell lines): NormLRT > 125.** Top outliers fell into four classes — genetic drivers, expression-based dependence, metabolic, synthetic-lethal (88% classifiable).
- **Modern DepMap CRISPR (CERES/Chronos):** a gene is a **strongly selective dependency (SSD)** if it meets the criteria stated verbatim in Dharia et al. 2021 (Nature Genetics, PMC8049517): "Selective gene dependencies were defined as those with normLRT score greater than or equal to 100, left-sided skew as indicated by mean gene effect score less than the median gene effect score, and not defined as common essential or non-essential genes in the CRISPR screen."
- Larger integrated analyses re-derive the threshold empirically rather than as an absolute constant. In the Score2 map (Pacini et al. 2024, Cancer Cell, doi:10.1016/j.ccell.2023.12.016), computed over 930 cell lines: "Among the top 500 genes (normLRT score above 2 standard deviations from the mean), selective dependencies included therapeutic targets such as KRAS, FGFR2, and BRAF." Other integrated work has used NormLRT > 200 for cancer-functional-event association testing.

**Multiple-hypothesis handling.** NormLRT is used as a ranking/threshold score rather than a per-gene p-value with formal FDR correction; the ≥100 (or >125, or ">2 SD from the mean") cutoff is an empirical outlier threshold. Downstream methods that do produce p-values (e.g. the ATLANTIS biomarker models, or the two-component SuperDendrix model) apply Benjamini–Hochberg FDR.

### C. Dependency probability: continuous score → binary call

**Model (Dempster 2019, doi:10.1101/720243).** For each cell line, decompose the distribution of gene-effect scores into two nonparametric densities:
- **f₀ (null / no viability effect):** distribution of scores of unexpressed genes (CCLE TPM < 0.02), Gaussian-kernel-smoothed with bandwidth 0.05 (Hart non-essentials used when no expression data).
- **f₁ (positive / real depletion):** distribution of common-essential (positive-control) gene scores (from 19Q3 onward), similarly smoothed.

The posterior probability that gene g's score x in cell line c represents true depletion is the standard two-component mixture posterior:

$$ P(\text{dependency} \mid x) = \frac{\pi_1 \cdot f_1(x)}{\pi_1 \cdot f_1(x) + \pi_0 \cdot f_0(x)} $$

where **$\pi_0$** is the mixing weight (prior fraction) of the null component and **$\pi_1 = 1 - \pi_0$** the positive fraction. The **single free parameter $\pi_0$ is estimated by EM per cell line, initialized at 0.85** (i.e. positive prior $\approx 0.15$). In an illustrative figure (Fig. 11a), the unexpressed distribution is scaled by 0.84 and the common-essential distribution by 0.12. Densities are precomputed on a 0.01 grid, tail-floored at $10^{-16}$, resmoothed with a 0.15-width kernel, and interpolated. The result is released as `Achilles_gene_dependency.csv` / CRISPRGeneDependency.

**Why probability rather than a fixed gene-effect cutoff?** The probability "takes into account the screening quality, which varies from line to line" (DepMap FAQ, J. Dempster). In a low-quality screen probabilities flatten toward the prior (~0.15).

**The call:** A cell line is **dependent** on a gene when **probability of dependency > 0.5**. For gene effect directly, DepMap guidance: < −0.5 = depletion in most cell lines, < −1 = strong killing. These gene-effect thresholds remain valid for Chronos ("the overall scale of the data remains the same") and roughly for RNAi/DEMETER2 (but use a more stringent cutoff there because it is noisier).

### D. Related / adjacent selectivity definitions

- **Common essential (portal definition):** "A gene which, in a large, pan-cancer screen, ranks in the top X most depleting genes in at least 90% of cell lines," where X is set empirically from the minimum of the distribution of gene ranks in each gene's 90th-percentile *least* dependent line. Emphasis is on *consistency*, not strength — a gene with a very negative mean can still fail to be common-essential if a subpopulation is non-dependent (the METTL14 example discussed by DepMap staff).
- **Tsherniak et al. 2017 (Cell, "Defining a Cancer Dependency Map," doi:10.1016/j.cell.2017.06.010):** the original RNAi map used the **6σ rule** — a gene is a **differential ("6σ") dependency** in a cell line if its score is more than **six standard deviations below the gene's mean** across cell lines. 769 genes qualified; predictive biomarker models (ATLANTIS, conditional-inference-tree/random-forest over 66,646 CCLE features) were built for 426 (55%), with expression-based markers dominant (82%).
- **SuperDendrix / two-component (2C) mixture** and **shinyDepMap** (efficacy + selectivity clustering) are third-party refinements, not core DepMap pipeline outputs.

### E. What the portal exposes

On each Gene page, the portal reports for the CRISPR (Chronos) and RNAi (DEMETER2) datasets: the number of cell lines called dependent (e.g. "n/N dependent"), and a classification label — **"Common Essential"** or **"Strongly Selective"** (the latter driven by the skewed-LRT > 100 designation) or no label. It exposes gene effect (Chronos), probability of dependency, and the LRT/"Cell Line Selectivity" value. Downloadable files include CRISPRGeneEffect, CRISPRGeneDependency, common_essentials.txt, and gene-dependency summary tables carrying the LRT score.

## Recommendations

1. **To find selectively essential genes, use NormLRT ≥ 100 with negative skew (mean < median), excluding common-essential and non-essential genes** — this is DepMap's operative SSD definition on current Chronos data (Dharia et al. 2021). If you replicate the historical DRIVE analysis on RNAi/ATARiS data, use > 125.
2. **Compute NormLRT with `sn::selm` (skew-t) vs `MASS::fitdistr` (normal)** and take 2·(logL difference); implement the ν-cycling fallback list (2, 5, 10, 25, 50, 100, 250, 500, 1000) for fit failures.
3. **Use Chronos gene effect, not CERES**, for any new analysis (CERES deprecated after 21Q2). Keep the −1/0 scaling. Treat gene effect < −0.5 as depletion and < −1 as strong killing.
4. **For binary "is this cell line dependent" questions, use probability of dependency > 0.5** (CRISPRGeneDependency) rather than a raw gene-effect cutoff, because it corrects for per-screen quality. Use the continuous gene effect for co-dependency/correlation analyses.
5. **Benchmarks that would change the call:** raising the NormLRT threshold (e.g. to 200, or ">2 SD from the mean" as in Score2) narrows to the most extreme selective genes; if a gene tips into "common essential" (ranks in top-X in ≥90% of lines) it should be excluded from SSD lists even with high NormLRT. Reassess after each biannual release since the cohort size (now >1,000 lines) changes NormLRT magnitudes.

## Caveats
- **NormLRT is a ranking score, not a calibrated p-value;** the ≥100 / >125 / ">2 SD" cutoffs are empirical outlier thresholds, and no formal genome-wide FDR is applied to the selectivity call itself. Numerical optimization of the skew-t fit is not guaranteed to reach the global maximum.
- **Cohort-size dependence:** NormLRT values scale with the number of cell lines; scores are not directly comparable between releases or between the RNAi (~500 lines) and CRISPR (>1,000 lines) datasets without rescaling. Genes selective in RNAi can appear pan-essential in larger CRISPR datasets (and vice versa).
- **The four-parameter skew-t PDF is not written out in any DepMap primary paper;** it is specified operationally through Azzalini's `sn` package. The exact posterior form $P = \pi_1 f_1 / (\pi_1 f_1 + \pi_0 f_0)$ for dependency probability is the standard mixture posterior implied by the prose description; the 0.84/0.12 values are figure display scalings approximating the mixing proportions.
- **CRISPR pan-lethality bias:** per Krill-Burger et al. 2023, "the majority of each cell line's dependencies are part of a set of 1867 genes that are shared dependencies across the entire collection (pan-lethals)… While RNAi knockdown of about 30% of these genes is also pan-lethal, approximately 50% have selective dependency patterns across cell lines" (across >400 shared cell lines). CRISPR NormLRT alone can therefore miss selective vulnerabilities buried among strong common essentials — integrating RNAi (DEMETER2) partial-suppression data can recover them.
- **Deprecated methods still appear in older literature:** CERES, DEMETER (D1), ATARiS/RSA, and SSMD-based QC are historical; the current pipeline uses Chronos, DEMETER2, NNMD, and RCPC.

### Primary references
- Tsherniak A, et al. "Defining a Cancer Dependency Map." *Cell* 170:564–576 (2017). doi:10.1016/j.cell.2017.06.010 — 6σ differential dependency; ATLANTIS.
- McDonald ER 3rd, et al. "Project DRIVE…" *Cell* 170:577–592 (2017). doi:10.1016/j.cell.2017.07.005 — origin of NormLRT; threshold >125.
- Meyers RM, et al. "Computational correction of copy number effect… (CERES)." *Nat Genet* 49:1779–1784 (2017). doi:10.1038/ng.3984.
- McFarland JM, et al. "Improved estimation… (DEMETER2)." *Nat Commun* 9:4610 (2018). doi:10.1038/s41467-018-06916-5.
- Dempster JM, et al. "Extracting Biological Insights from the Project Achilles… CRISPR Screens." *bioRxiv* 720243 (2019). doi:10.1101/720243 — dependency-probability EM model; RCPC; NNMD.
- Dempster JM, et al. "Agreement between two large pan-cancer CRISPR-Cas9 gene dependency data sets." *Nat Commun* 10:5817 (2019). doi:10.1038/s41467-019-13805-y — verbatim NormLRT statistic; SSDs.
- Dharia NV, et al. "A First-Generation Pediatric Cancer Dependency Map." *Nat Genet* 53:529–538 (2021). PMC8049517 — verbatim SSD definition (NormLRT ≥ 100 + left skew).
- Dempster JM, et al. "Chronos: a cell population dynamics model…" *Genome Biol* 22:343 (2021). doi:10.1186/s13059-021-02540-7.
- Krill-Burger JM, et al. "Partial gene suppression improves identification of cancer vulnerabilities when CRISPR-Cas9 knockout is pan-lethal." *Genome Biol* 24:192 (2023). doi:10.1186/s13059-023-03020-w — ν-cycling fit detail; pan-lethal analysis.
- Pacini C, et al. Score2 integrated map. *Cancer Cell* (2024). doi:10.1016/j.ccell.2023.12.016 — ">2 SD" NormLRT threshold over 930 lines.
- Behan FM, et al. "Prioritization of cancer therapeutic targets using CRISPR–Cas9 screens." *Nature* 568:511–516 (2019) — Sanger Project Score priority scoring (ADaM/core-fitness).