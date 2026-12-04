# Join raw pseudobulk counts by donor and cell type, calculate edgeR TMM/log2CPM,
# and write the normalized inputs consumed by analyze_expression.R.
#
# Required R packages: edgeR, reticulate. reticulate must point to the Python
# environment used for H5AD processing and have numpy installed.
#
# Usage:
# Rscript normalize_pseudobulk.R --pseudobulk-dir PATH --output-dir PATH

options(stringsAsFactors = FALSE)

`%||%` <- function(x, y) if (is.null(x) || !length(x) || is.na(x) || !nzchar(x)) y else x

parse_args <- function(args) {
  out <- list(); i <- 1L
  while (i <= length(args)) {
    if (!startsWith(args[i], "--") || i == length(args))
      stop("Arguments must be --name value pairs. Unexpected argument: ", args[i])
    out[[substring(args[i], 3L)]] <- args[i + 1L]
    i <- i + 2L
  }
  out
}
args <- parse_args(commandArgs(trailingOnly = TRUE))
if (!requireNamespace("edgeR", quietly = TRUE))
  stop("Install edgeR (tested with edgeR 4.0.16) before running normalization.")
if (!requireNamespace("reticulate", quietly = TRUE))
  stop("Install reticulate and configure its Python environment before running.")

PSEUDOBULK_DIR <- normalizePath(args[["pseudobulk-dir"]], winslash = "/", mustWork = TRUE)
OUT_DIR <- args[["output-dir"]] %||% file.path(PSEUDOBULK_DIR, "normalized")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_DIR <- normalizePath(OUT_DIR, winslash = "/", mustWork = TRUE)

CELL_TYPES <- c("B", "T4", "T8", "NK", "cM", "ncM", "cDC", "pDC")
np <- reticulate::import("numpy", convert = FALSE)
donor_meta_file <- file.path(PSEUDOBULK_DIR, "donor_metadata.csv")
if (!file.exists(donor_meta_file)) stop("Missing raw-derived donor_metadata.csv")
donor_meta <- read.csv(donor_meta_file, check.names = FALSE, stringsAsFactors = FALSE)
names(donor_meta) <- tolower(names(donor_meta))
if (!all(c("donor", "ancestry", "sex") %in% names(donor_meta)))
  stop("donor_metadata.csv must contain donor, ancestry, and sex columns.")
donor_meta <- donor_meta[, c("donor", "ancestry", "sex"), drop = FALSE]

count_by_cell <- list()
meta_by_cell <- list()
genes_reference <- NULL
for (cell in CELL_TYPES) {
  npz_path <- file.path(PSEUDOBULK_DIR, paste0(cell, "_pseudobulk_counts.npz"))
  meta_path <- file.path(PSEUDOBULK_DIR, paste0(cell, "_pseudobulk_metadata.csv"))
  if (!file.exists(npz_path) || !file.exists(meta_path))
    stop("Missing pseudobulk NPZ or metadata for cell type ", cell)
  z <- np$load(npz_path, allow_pickle = TRUE)
  counts <- reticulate::py_to_r(z$get("counts"))
  genes <- as.character(reticulate::py_to_r(z$get("genes")))
  group_ids <- as.character(reticulate::py_to_r(z$get("group_ids")))
  if (nrow(counts) != length(group_ids) || ncol(counts) != length(genes))
    stop("Pseudobulk array dimension mismatch for ", cell)
  if (is.null(genes_reference)) genes_reference <- genes
  if (!identical(genes, genes_reference)) stop("Raw gene order differs for ", cell)

  m <- read.csv(meta_path, check.names = FALSE, stringsAsFactors = FALSE)
  m <- m[match(group_ids, m$group_id), , drop = FALSE]
  if (anyNA(m$group_id)) stop("NPZ groups and metadata do not align for ", cell)
  m$cell_type <- cell
  m$donor <- as.character(m$donor_id)
  m$disease <- ifelse(m$disease_state == "na", "Healthy", "SLE")
  m$ancestry <- donor_meta$ancestry[match(m$donor, donor_meta$donor)]
  m$ancestry[m$ancestry %in% c("European American", "European-American")] <- "EA"
  m$sex <- donor_meta$sex[match(m$donor, donor_meta$donor)]
  if (anyNA(m$ancestry) || anyNA(m$sex))
    stop("Ancestry/sex metadata missing for at least one ", cell, " pseudobulk group.")
  m$key <- paste(m$donor, cell, sep = "__")

  # Preserve the original analysis unit (one donor x cell type). A donor may
  # have multiple SLE states; counts are summed across states as in the source
  # analysis. A donor crossing Healthy and SLE is not silently collapsed.
  disease_per_key <- split(m$disease, m$key)
  mixed <- names(Filter(function(v) length(unique(v)) > 1L, disease_per_key))
  if (length(mixed)) stop("Donor-cell-type groups span Healthy and SLE: ", paste(mixed, collapse = ", "))
  first <- !duplicated(m$key)
  m_sample <- m[first, c("key", "donor", "cell_type", "disease", "ancestry", "sex"), drop = FALSE]
  aggregated <- rowsum(counts, group = m$key, reorder = FALSE)
  if (!identical(rownames(aggregated), m_sample$key))
    stop("Aggregated count samples and metadata order mismatch for ", cell)
  count_by_cell[[cell]] <- t(aggregated)
  rownames(count_by_cell[[cell]]) <- genes
  meta_by_cell[[cell]] <- m_sample
  message(cell, ": ", nrow(counts), " raw state-level groups -> ", nrow(m_sample), " donor-cell-type samples")
  rm(z, counts, aggregated)
  gc(verbose = FALSE)
}

pb_counts <- do.call(cbind, count_by_cell)
pb_meta <- do.call(rbind, meta_by_cell)
if (anyDuplicated(pb_meta$key) || !identical(colnames(pb_counts), pb_meta$key))
  stop("Combined donor-cell-type counts and metadata do not align.")

y <- edgeR::DGEList(counts = pb_counts)
y <- edgeR::calcNormFactors(y, method = "TMM")
logcpm <- edgeR::cpm(y, log = TRUE, prior.count = 1)
out_expr <- file.path(OUT_DIR, "donor_celltype_TMM_log2CPM.csv")
write.csv(data.frame(gene = rownames(logcpm), logcpm, check.names = FALSE),
          out_expr, row.names = FALSE, na = "")
write.csv(pb_meta, file.path(OUT_DIR, "donor_celltype_metadata.csv"),
          row.names = FALSE, na = "")
write.csv(data.frame(key = colnames(pb_counts), library_size = y$samples$lib.size,
                     TMM_normalization_factor = y$samples$norm.factors),
          file.path(OUT_DIR, "TMM_library_factors.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "normalization_sessionInfo.txt"))
message("TMM/log2CPM and aligned donor metadata written to: ", OUT_DIR)
