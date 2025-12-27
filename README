# Larval_ATAC_Atlas_Sjap

Code for **"Dynamic chromatin landscapes during larval transition in the human parasite *Schistosoma japonicum*"**.

This repository contains R Markdown and Jupyter Notebooks to replicate the figures and analysis results presented in the paper.

## Project Structure

The analysis code is located in the `Larval_ATAC_Atlas_Sjap` directory.

### R Markdown Analysis Pipelines (`Larval_ATAC_Atlas_Sjap/`)

*   **`bulkATACSeq_AnalysisPipeline_01.Rmd`**: Quality Control (QC), Fragment size distribution, TSS enrichment, PCA, and generation of Figures 1, 2, 3 (and related Supplementary Figures).
*   **`bulkATACSeq_AnalysisPipeline_02.Rmd`**: Differential Accessibility (DA) analysis, MA plots, GO enrichment, and ATAC-seq/RNA-seq integration (Figures 4, 5).
*   **`bulkATACSeq_AnalysisPipeline_03.Rmd`**: K-means clustering of promoter accessibility, Motif analysis (MEME, Gimme Maelstrom), and ATAC-RNA correlation (Figure 5, S5, S6, S7).
*   **`bulkATACSeq_AnalysisPipeline_04.Rmd`**: Orthology analysis (comparing *S. japonicum* and *S. mansoni*), and integration with Histone modification data (Figure 6, S8, S9).
*   **`bulkATACSeq_AnalysisPipeline_05.Rmd`**: SNP analysis within Accessible Chromatin Regions (ACRs) (Figure 7).
*   **`bulkATACSeq_Analysis_selfFuncs.R`**: Contains utility R functions used across the pipelines.

### Python Scripts and Notebooks (`Larval_ATAC_Atlas_Sjap/python_scripts/`)

*   **`bulkATAC_AnalysisPipeline.ipynb`**: Jupyter notebook for additional analysis steps.
*   **`gimmetools.ipynb`**: Notebook for Gimme Maelstrom motif analysis.
*   **`process_bams.py`**, **`PeakCalling.py`**, **`BamProcessor.py`**, etc.: Helper scripts for BAM file processing and peak calling.

## Usage

1.  **Clone this repository.**
2.  **R Analysis**: Open the `.Rmd` files in RStudio. Ensure you have the required R packages installed (e.g., `ChIPseeker`, `GenomicFeatures`, `edgeR`, `clusterProfiler`, `ATACseqQC`). Run the chunks sequentially to reproduce the analysis.
3.  **Python Analysis**: Open `.ipynb` notebooks in JupyterLab or run specific `.py` scripts as needed for data preprocessing.

## Requirements

*   **R** and **RStudio** (for `.Rmd` files)
*   **Python** and **Jupyter Notebook** (for `.ipynb` and `.py` files)

## Contact

For questions or issues, please contact: shawyunchan@gmail.com

 