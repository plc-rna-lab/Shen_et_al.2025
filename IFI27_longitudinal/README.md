# IFI27 excess longitudinal analysis

This repository contains the complete analysis and plotting workflow for testing whether a candidate interferon-stimulated gene (ISG), expressed above the level expected from the contemporaneous ISG program, is associated with subsequent interferon-response activity in longitudinal systemic lupus erythematosus (SLE) cohorts.

The workflow starts with GEO expression matrices, fits the candidate-specific leave-one-out SVD-PC1 model, applies limma empirical-Bayes moderation and Benjamini–Hochberg correction, and writes the analysis tables and publication-ready plots. It also fits one repeated-measures IFI27 association per independent cohort and combines the five cohort estimates in a random-effects meta-analysis. It does not require any previous analysis output or local cache folder.

## Start from a clean checkout

Install R, then install the required packages once:

```r
install.packages(c("dplyr", "tidyr", "data.table", "ggplot2", "ggrepel", "nlme"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("limma")
```

From the repository directory, download the public expression inputs and run the analysis:

```sh
Rscript download_data.R
Rscript run_analysis.R --outdir=results/run_01
```

`download_data.R --plan-only` prints the accessions, source URLs, and relative destinations without downloading files or creating directories. The downloader leaves existing non-empty files in place, validates the full gzip stream for each new download, and writes a source/size manifest. The GEO matrices are large; they are intentionally not committed to this repository.

The scripts locate their own repository directory, so the commands may also be launched from another working directory by supplying the script path. All input and output locations are resolved relative to the repository. The analysis refuses to overwrite a non-empty output directory.

## Public expression inputs

The downloader retrieves these five GEO files:

| Accession | Input | GEO record |
|---|---|---|
| GSE88885 | Processed ILLUMINATE-1 expression matrix | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE88885) |
| GSE88886 | Processed ILLUMINATE-2 expression matrix | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE88886) |
| GSE185047 | Series matrix | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185047) |
| GSE65391 | Series matrix | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65391) |
| GSE121239 | Series matrix | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121239) |

NCBI's [GEO programmatic access documentation](https://www.ncbi.nlm.nih.gov/geo/info/geo_paccess.html) describes the series-matrix and supplementary-file directory structure used by the downloader. Fixed platform mappings, reconstructed ILLUMINATE sample metadata, and the cohort-specific Hallmark IFN-alpha gene lists are included under `data/reference/`; their provenance is summarized in that directory's README.

## Outputs

Each run writes into the chosen new output directory, for example `results/run_01/`:

- `summary/`: candidate-level estimates, IFI27 results, cohort/sample QC, metadata, method summary, and R session details.
- `LOO_SVD_PC1/raw_data/`: complete model tables and cohort-specific tables.
- `figures/volcano_illuminate1_week16.pdf`: standardized candidate effects and moderated P values, highlighting IFI27 and CMPK2.
- `figures/candidate_isg_rankings.pdf`: candidate estimates ranked separately within each cohort/timepoint, with 95% confidence intervals and FDR coloring.
- `figures/ifi27_forest_plot.pdf`: cohort/timepoint-specific IFI27 estimates and 95% confidence intervals, with FDR coloring.
- `figures/ifi27_random_effects_meta_forest_plot.pdf`: one IFI27 estimate per independent cohort plus the random-effects summary diamond and Hartung-Knapp 95% confidence interval. Cohort estimates are red for BH-adjusted FDR < 0.05 and grey otherwise; the pooled diamond is the separate overall meta-analysis estimate.
- `meta_analysis/IFI27_cohort_level_effects.csv` and `meta_analysis/IFI27_random_effects_summary.csv`: cohort-level inputs and pooled random-effects results.
- Matching 600-dpi PNG files and the plotted data tables are saved alongside the PDFs.

The plot files are independent and unlettered. Output tables include both standardized and native-scale coefficients; the ranking and plot encodings use the standardized coefficients. The original timepoint forest plot is retained separately and is not relabeled as a meta-analysis.
