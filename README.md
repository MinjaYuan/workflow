### 1. Phenotypic Characterization & Multi-Trait Prep
* **01.phe_cor.R**: Visualizes phenotypic correlations to justify the multi-trait strategy and detect pleiotropy.

### 2. Genetic Mapping & Signal Detection (PC-GWAS)
*Utilizing the multi-trait strategy to enhance statistical power.*
* **02.sort_pheno.pl**: Cleans and formats raw phenotypic data.
* **02.pca_phe.R**: Performs Principal Component Analysis (PCA) to create "integrated drought-response" traits.
* **02.for_GWAS.sh**: The main execution pipeline for Genome-Wide Association Studies.
* **02.manhattan_cmplot.R**: Generates Manhattan and QQ plots to visualize significant genetic signals.

### 3. Evolutionary Analysis & Selective Sweeps
* **03.selective_sweep.sh**: The main pipeline for identifying selection signatures across the population.
* **03.fst_pi_select_sweep.r**: Calculates $F_{ST}$ and $\pi$ (nucleotide diversity) to identify local adaptive differentiation.

### 4. Structural Variation (SV) & Regulatory Mapping
*Building the SV landscape and identifying eQTL hotspots.*
* **04.Genotype.sh**: Data Preprocessing & Matrix Construction phase optimized for Matrix eQTL.
* **04.matrix_eQTL.R**: Performs SV-based eQTL mapping to identify drought-responsive regulatory hotspots.

### 5. Independent Component Analysis & Hub Gene Feature Analysis
* **05.ICA.sh**: Independent Component Analysis (ICA) to identify modular gene networks.
* **05.ICmodule_hub_hoteQTL.sh**: Identifies hub genes and calculates the regulatory intensity of hotspots on IC modules.
* **05.hoteqtl_links_plot.R**: Circos visualization for IC-GWAS signals with the target gene of eQTL hotspots.

---

**The above outlines the main analytical methods and processes involved in this project. We hope this information will be helpful to you.**
