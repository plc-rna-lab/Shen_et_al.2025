# IFI27 and interferon-response analysis

This repository contains a raw-data-to-results workflow for donor-level
pseudobulk analysis of GSE174188. It builds pseudobulk counts from the H5AD,
normalizes them, calculates the interferon-response measures and IFI27 excess,
fits ancestry models, and saves plots and result tables. The scripts do not
depend on any local analysis folders or precomputed expression matrices.

## Data and gene set

The source data are the processed single-cell H5AD associated with GEO series
[GSE174188](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174188).
Run the included download script from this directory; it obtains the H5AD from
the [NCBI GEO download service](https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE174188&format=file&file=GSE174188%5FCLUES1%5Fadjusted%2Eh5ad%2Egz),
checks the decompressed HDF5 signature, and stores the file under `data/raw/`.
The source is large: allow roughly 25 GB of free disk space during download
and extraction. The downloaded data are excluded from version control.

The 97-symbol list in `data/Hallmark_IFN_alpha_genes.txt` is the Hallmark
Interferon Alpha Response set (`HALLMARK_INTERFERON_ALPHA_RESPONSE`) used for
this analysis. The source database is [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/).
The list is included so a run uses the same membership rather than silently
changing when an online collection is updated. Cite MSigDB and its Hallmark
collection in publications.

## Requirements and run

The tested environment was Python 3.12.14, R 4.3.3, and edgeR 4.0.16. Install
Python and R, then from this directory run:

```powershell
python -m pip install -r requirements.txt
python download_dataset.py
```

Install the required R packages once:

```r
install.packages("BiocManager")
BiocManager::install("edgeR")
install.packages("reticulate")
```

The included one-command launcher is written for Windows PowerShell. Then
launch the complete analysis from this directory:

```powershell
.\run_pipeline.ps1
```

If Python or R is not on `PATH`, supply their executable names or paths and an
output directory relative to this package:

```powershell
.\run_pipeline.ps1 `
  -PythonExe "python" `
  -RscriptExe "Rscript" `
  -H5adPath "data/raw/GSE174188.h5ad" `
  -OutputDir "results/run_01"
```

The run creates raw pseudobulk counts, normalized expression, plots, tables,
software-session records, and a run summary beneath the selected output
directory. It refuses to write into a non-empty output directory.

## Analysis files

- `download_dataset.py` — obtains and unpacks the source H5AD.
- `build_pseudobulk_from_h5ad.py` — sums raw counts by donor, disease state,
  and cell type using chunked sparse matrix operations.
- `normalize_pseudobulk.R` — combines disease states at the donor level and
  calculates TMM-normalized log2CPM with edgeR.
- `analyze_expression.R` — calculates PC1 activity, IFI27 LOO excess,
  gene-specific excess estimates, ancestry statistics, plots, and tables.
- `run_pipeline.ps1` — runs all stages in order using package-relative paths.
- `METHODS.md` — statistical and computational methods.

The primary outputs are `ifn_pc1_by_ancestry`, `ifi27_excess_by_ancestry`,
and `healthy_hallmark_excess_rank` in PNG and PDF formats. CSV tables contain
the donor-level scores and model estimates used to create the plots.

