
# Shen_et_al.2025

This repository contains R Jupyter notebooks (IRkernel) for the eCLIP-seq and bulk RNA-seq analyses associated with Shen et al. 2025, plus scripted IFI27-focused analyses using longitudinal, single-cell, and spatial transcriptomic data.

## eCLIP-seq differential binding

- **Human dsRNA eCLIP-seq:** [`eclipseq.293T.differential_binding.ipynb`](eCLIPseq/eclipseq.293T.differential_binding.ipynb) — differential binding analysis of the Human 293T KO eCLIP-seq data. [HTML preview](https://htmlpreview.github.io/?https://github.com/plc-rna-lab/Shen_et_al.2025/blob/main/eCLIPseq/eclipseq.293T.differential_binding.html)

## Bulk RNA-seq differential gene expression

- **Mouse hepatocytes:** [`rnaseq.hepatocytes.dgea.ipynb`](RNAseq/rnaseq.hepatocytes.dgea.ipynb) — differential gene expression analysis of the mouse hepatocyte cKO RNA-seq data. [HTML preview](https://htmlpreview.github.io/?https://github.com/plc-rna-lab/Shen_et_al.2025/blob/main/RNAseq/rnaseq.hepatocytes.dgea.html)
- **Mouse liver tissue with or without drug treatment:** [`rnaseq.mouse.dgea.ipynb`](RNAseq/rnaseq.mouse.dgea.ipynb) — differential gene expression analysis of the mouse liver tissue drug-treatment RNA-seq data. [HTML preview](https://htmlpreview.github.io/?https://github.com/plc-rna-lab/Shen_et_al.2025/blob/main/RNAseq/rnaseq.mouse.dgea.html)

## IFI27 analyses

- **Longitudinal SLE cohorts:** [`IFI27_longitudinal/`](IFI27_longitudinal/) tests whether candidate ISG expression above the contemporaneous ISG program is associated with later interferon-response activity. The workflow analyzes five independent cohorts and includes a random-effects meta-analysis. See the [folder README](IFI27_longitudinal/README.md).
- **Single-cell RNA-seq:** [`IFI27_scRNA/`](IFI27_scRNA/) provides a donor-level pseudobulk workflow for GSE174188, including interferon-response measures, IFI27 excess, ancestry models, result tables, and plots. See the [folder README](IFI27_scRNA/README.md).
- **Spatial transcriptomics:** [`IFI27_spatial/`](IFI27_spatial/) analyzes one SLE skin sample and four lupus-nephritis samples using spatial IFN-alpha scores and an IFI27-excess model, and generates tissue maps. See the [folder README](IFI27_spatial/README.md).

The eCLIP-seq and bulk RNA-seq notebooks and their HTML previews are in `eCLIPseq/` and `RNAseq/`. Each IFI27 analysis folder has its own README with data sources, methods, requirements, and instructions for running the workflow.
