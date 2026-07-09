# Literature Summary: Heterogeneity and Variability of Gene Essentiality in Human Cells

## Executive Summary
This report compiles findings from three recent key publications/preprints that investigate the heterogeneity and context-dependence of gene essentiality in human cells. Using computational frameworks, CRISPR/shRNA screens, and single-cell transcriptomics, these studies map how genetic contexts, cell lineages, protein networks, and microenvironments shape whether a gene is essential for cell survival.

---

## Detailed Summaries

### Study 1: Dynamic rewiring of biological activity across genotype and lineage revealed by context-dependent functional interactions
* **Title**: Dynamic rewiring of biological activity across genotype and lineage revealed by context-dependent functional interactions
* **Authors**: E. Kim, L. C. Novak, C. Lin, M. Colic, L. L. Bertolet, V. Gheorghe, C. A. Bristow, and T. Hart.
* **Publication Date / Journal**: June 29, 2022 | *Genome Biology*
* **Identifiers**:
  - **DOI**: [10.1186/s13059-022-02712-z](https://doi.org/10.1186/s13059-022-02712-z)
  - **PMID**: [35768873](https://pubmed.ncbi.nlm.nih.gov/35768873/)
  - **PMCID**: [PMC9241233](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9241233/)
* **Methodology**:
  - The authors developed a leave-one-out differential Pearson correlation coefficient (dPCC) analysis combined with bootstrap resampling to systematically measure network rewiring.
  - Defined 2,918 binary cellular contexts utilizing mutation calls and cell line metadata from the Cancer Cell Line Encyclopedia (CCLE), including gain-of-function (GOF) or loss-of-function (LOF) mutations, lineage/tissue type, cell culture conditions, patient sex, and EMT (epithelial-to-mesenchymal transition) expression ratio.
  - Formulated elastic net logistic regression models to identify which cellular features are predictive of gene essentiality vectors (binarized at Bayes Factor $\ge 10$) across 808 cancer cell lines.
* **Findings on Gene Essentiality Heterogeneity / Variability**:
  - Identified 393 genomic features strongly predictive of variation in gene essentiality (e.g., *SMARCA4* LOF predicting *SMARCA2* essentiality).
  - Uncovered 30 features associated with gain of interaction (with 97% associated with *TP53* GOF mutations) and 133 features associated with loss of functional interaction.
  - Showed that oncogenic mutations rewire pathways (e.g., *BRAF* mutations cause loss of interaction between *BRAF* and its dimerization partner *RAF1*).
  - Validated that carboxypeptidase D (*CPD*) is specifically required for the post-translational maturation of hepatocyte growth factor receptor *MET* proreceptor in glioblastoma cell lines.
* **Datasets Extracted**:
  - **CRISPR Screens**: DepMap 20Q4 Avana CRISPR knock-out screen (read counts and guide maps). URL: [https://depmap.org/portal/](https://depmap.org/portal/)
  - **Cell Line Profiles**: CCLE mutation, expression (logTPM), and metadata tables. URL: [https://portals.broadinstitute.org/ccle](https://portals.broadinstitute.org/ccle)
  - **Drug Sensitivity**: PRISM drug response profiles release 19Q3 (log fold change).
  - **Web Portal/Database**: [diffnet.hart-lab.org](http://diffnet.hart-lab.org)

---

### Study 2: PRODE recovers essential and context-essential genes through neighborhood-informed scores
* **Title**: PRODE recovers essential and context-essential genes through neighborhood-informed scores
* **Authors**: T. Cantore, P. Gasperini, R. Bevilacqua, Y. Ciani, S. Sinha, E. Ruppin, and F. Demichelis.
* **Publication Date / Journal**: February 28, 2025 | *Genome Biology*
* **Identifiers**:
  - **DOI**: [10.1186/s13059-025-03501-0](https://doi.org/10.1186/s13059-025-03501-0)
  - **PMID**: [40022167](https://pubmed.ncbi.nlm.nih.gov/40022167/)
  - **PMCID**: [PMC11869679](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11869679/)
* **Methodology**:
  - Developed a computational framework, PRODE, integrating gene knock-out (sgRNA) or knock-down (shRNA) effects with protein-protein interaction (PPI) networks.
  - Neighborhood-informed essential (NIE) scores are calculated using the Robust Rank Aggregation (RRA) algorithm to test if the percentiles of genes in a local neighborhood are skewed towards higher essentiality.
  - Neighborhood-informed context essential (NICE) scores are calculated by comparing case/control cell line groups using linear models to test for differential gene effects in neighborhoods.
* **Findings on Gene Essentiality Heterogeneity / Variability**:
  - PRODE outperforms other network-informed heuristics in classifying essential genes across cell lines and screening technologies.
  - NIE/NICE scores show greater consistency and robustness to noise, and correlate more strongly with sequence conservation and low gene expression variability.
  - In the context of HER2+ breast cancer, PRODE prioritizes oxidative phosphorylation (OXPHOS) genes as context-dependent vulnerabilities.
  - Validated clinically that low expression of OXPHOS genes is linked to better overall survival in HER2+ breast cancer patients, and acts as a biomarker for response to trastuzumab (HER2 inhibitor).
* **Datasets Extracted**:
  - **CRISPR & shRNA Screens**: DepMap release 22Q1 (Chronos-processed sgRNA and DEMETER-processed shRNA screens). URL: [https://depmap.org/portal/](https://depmap.org/portal/)
  - **Additional Libraries**: DEPMAP, SCORE (Sanger Project Score), ACHILLES, and DRIVE datasets.
  - **PPI Networks**: STRING v11 (score $\ge 400$) (URL: [https://string-db.org/](https://string-db.org/)), HumanNet, and BioGrid databases.
  - **Paralog double knock-out datasets**: Parrish et al. (2021) and Anvar et al. (2020).
  - **Clinical cohorts**: TCGA-BRCA gene expression data from recount3; GEO datasets of trastuzumab-treated breast cancer patients downloaded from Dinstag et al., 2023 (PMID: 36513065).

---

### Study 3: Assessing tissue-specific gene expression of essential genes from human and mouse
* **Title**: Assessing tissue-specific gene expression of essential genes from human and mouse
* **Authors**: H. Zheng, A. Taherian Fard, and J. C. Mar.
* **Publication Date / Journal**: August 2025 (online publication August 1, 2025) | *Briefings in Bioinformatics*
* **Identifiers**:
  - **DOI**: [10.1093/bib/bbaf487](https://doi.org/10.1093/bib/bbaf487)
  - **PMID**: [40991328](https://pubmed.ncbi.nlm.nih.gov/40991328/)
  - **PMCID**: [PMC12459261](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12459261/)
* **Methodology**:
  - Introduced the "scEssentials" statistical framework to evaluate essential genes at single-cell resolution.
  - Filters essential genes from the Database of Essential Genes (DEG15) to exclude those with low detectability and stability across cell types and sequencing platforms to account for dropout rates.
  - Investigates cell type-specific co-expression networks, gene damage index (GDI), promoter chromatin accessibility (scATAC-seq), and expression stability during aging via generalized linear models.
* **Findings on Gene Essentiality Heterogeneity / Variability**:
  - Identified 1,969 human and 733 mouse scEssentials genes.
  - Demonstrates that scEssentials genes maintain consistently high expression and low biological variability across more than 60 cell types.
  - Correlated gene pairs form densely connected co-expression networks enriched for fundamental biological processes (ribosome, translation).
  - High essentiality scores correspond to low mutation damage (low GDI) and high promoter chromatin accessibility.
  - In aging models, only 20% of scEssentials genes show significant aging-related changes, indicating they represent a robust, stably expressed reference during aging.
* **Datasets Extracted**:
  - **Essential Genes**: DEG15 database. URL: [http://tubic.tju.edu.cn/deg/](http://tubic.tju.edu.cn/deg/)
  - **Single-Cell Atlases**: Tabula Muris (mouse) and Tabula Sapiens v2 (human) scRNA-seq atlases.
  - **Aging dataset**: Tabula Muris Senis (FACS-smartseq2).
  - **mESC platform data**: GEO Accession `GSE75790` (URL: [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75790](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75790))
  - **Human donor platform data**: GEO Accession `GSE118767` (URL: [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118767](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118767))
  - **Mixed-species platform data**: GEO Accession `GSE133549` (URL: [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133549))
  - **Mouse scATAC-seq**: Marrow cells. URL: [https://atlas.gs.washington.edu/mouse-atac/data](https://atlas.gs.washington.edu/mouse-atac/data)
  - **TFs and background genes**: AnimalTFDB 3.0 and Mouse Genome Informatics (MGI) databases.
  - **Code Repository**: [https://github.com/huiwenzh/scEssentials](https://github.com/huiwenzh/scEssentials)

---

## Extracted Datasets (Accessions and URLs)

This section provides a consolidated list of datasets, accessions, and URLs utilized in the analyzed studies:

| Dataset / Resource Name | Accession Number / Identifier | Source Study | URL / Access |
|---|---|---|---|
| **DepMap 20Q4 Avana CRISPR screen** | 20Q4 | Kim et al., 2022 | [https://depmap.org/portal/](https://depmap.org/portal/) |
| **Cancer Cell Line Encyclopedia (CCLE)** | Mutation, Expression, Metadata | Kim et al., 2022 | [https://portals.broadinstitute.org/ccle](https://portals.broadinstitute.org/ccle) |
| **PRISM Drug Sensitivity** | Release 19Q3 | Kim et al., 2022 | [https://depmap.org/portal/](https://depmap.org/portal/) |
| **diffnet Portal** | Online interaction database | Kim et al., 2022 | [http://diffnet.hart-lab.org](http://diffnet.hart-lab.org) |
| **DepMap 22Q1 Chronos/DEMETER** | Release 22Q1 | Cantore et al., 2025 | [https://depmap.org/portal/](https://depmap.org/portal/) |
| **Sanger Project Score** | SCORE | Cantore et al., 2025 | [https://score.depmap.sanger.ac.uk/](https://score.depmap.sanger.ac.uk/) |
| **STRING Database** | version 11 | Cantore et al., 2025 | [https://string-db.org/](https://string-db.org/) |
| **recount3 (TCGA-BRCA)** | TCGA-BRCA | Cantore et al., 2025 | [https://jhubiostatistics.shinyapps.io/recount3/](https://jhubiostatistics.shinyapps.io/recount3/) |
| **Trastuzumab breast cancer cohort** | GEO Accession / PMID: 36513065 | Cantore et al., 2025 | [https://www.ncbi.nlm.nih.gov/geo/](https://www.ncbi.nlm.nih.gov/geo/) |
| **Database of Essential Genes (DEG)** | DEG15 | Zheng et al., 2025 | [http://tubic.tju.edu.cn/deg/](http://tubic.tju.edu.cn/deg/) |
| **Tabula Sapiens v2** | Human single-cell atlas | Zheng et al., 2025 | [https://tabula-sapiens-portal.ds.czbiohub.org/](https://tabula-sapiens-portal.ds.czbiohub.org/) |
| **Tabula Muris / Tabula Muris Senis** | Mouse single-cell atlas | Zheng et al., 2025 | [https://tabula-muris.ds.czbiohub.org/](https://tabula-muris.ds.czbiohub.org/) |
| **Mouse embryonic stem cells data** | GEO Accession: `GSE75790` | Zheng et al., 2025 | [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75790](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75790) |
| **Human donor platform data** | GEO Accession: `GSE118767` | Zheng et al., 2025 | [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118767](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118767) |
| **Mixed-species platform data** | GEO Accession: `GSE133549` | Zheng et al., 2025 | [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133549) |
| **Mouse scATAC-seq** | Marrow cells | Zheng et al., 2025 | [https://atlas.gs.washington.edu/mouse-atac/data](https://atlas.gs.washington.edu/mouse-atac/data) |
| **scEssentials Code Repository** | GitHub | Zheng et al., 2025 | [https://github.com/huiwenzh/scEssentials](https://github.com/huiwenzh/scEssentials) |
