# Spatial IFI27 and Neighboring IFN Analysis

This project contains the scripts to download the public spatial transcriptomic files, calculate candidate-specific leave-one-out (LOO) Hallmark IFN-alpha scores, fit the IFI27-excess spatial model, and generate tissue maps for one SLE skin sample and four lupus-nephritis samples.

Data sources: [GSE186476](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186476), [GSM6021876](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6021876), [GSE333529](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE333529), and the [public Visium barcode layout](https://github.com/LieberInstitute/VistoSeg/blob/main/pipeline_outputs/spaceranger/tissue_positions_list.csv). Hallmark symbols are retrieved using [`msigdbr`](https://cran.r-project.org/package=msigdbr).

## Contents

- `scripts/install_dependencies.R` installs the required R packages.
- `scripts/download_data.R` obtains the public GEO files, the Visium barcode layout used to register the SLE image, and the Hallmark gene set through `msigdbr`.
- `scripts/run_analysis.R` calculates scores, spatial neighborhoods, model results, and map-ready spot values.
- `scripts/make_maps.R` creates one map set per sample as PNG and vector PDF, using the earlier corrected map workflow's pooled color limits, colors, image crops, spot-size rule, and legend layout.
- `scripts/run_all.R` runs data acquisition, analysis, and map generation in sequence.
- `METHODS.md` documents the analysis definitions and limitations.

All paths in the scripts are relative to this project directory. Downloaded data are kept under `data/`; generated tables and maps are written under `results/`. Large source data are excluded from Git by `.gitignore`.

## Run from a fresh checkout

From this project directory, run:

```r
Rscript scripts/install_dependencies.R
Rscript scripts/run_all.R
```

`download_data.R` skips a file only when it already exists and passes its basic integrity check. To re-download an individual source file, remove that file from this project's `data/` folder and rerun the download script.
The first Hallmark retrieval may fetch the gene-set archive used internally by `msigdbr`; if that source is unavailable, the script falls back to the public Broad MSigDB 2026.1.Hs GMT file. This is separate from the GEO expression-data download.

The SLE sample's small low-IFI27-excess cluster is excluded in the primary run using the previously applied exploratory rule (`generic-IFN-adjusted IFI27 < -4` on the log-CPM scale). It is not a prospectively established biological exclusion. Set `KEEP_SLE_LOW_EXCESS_CLUSTER=1` before running `run_analysis.R` to retain those spots for a sensitivity analysis. This setting does not affect the four lupus-nephritis samples.

The model treats spatial spots as observations within each section; it does not treat spots as independent patient replicates. P values are conventional spot-level linear-model values and do not account for residual spatial dependence. Results should therefore be interpreted as exploratory within-section spatial associations.


