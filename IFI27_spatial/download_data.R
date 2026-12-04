args <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", args[grepl("^--file=", args)][1])
project <- normalizePath(file.path(dirname(script_arg), ".."), winslash = "/", mustWork = TRUE)
.libPaths(c(file.path(project, "r_packages"), .libPaths()))
data_dir <- file.path(project, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace("msigdbr", quietly = TRUE)) {
  stop("Install dependencies first: Rscript scripts/install_dependencies.R")
}

download_checked <- function(url, dest, min_bytes = 1000) {
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(dest) && file.info(dest)$size >= min_bytes) {
    message("Already present: ", basename(dest))
    return(invisible(dest))
  }
  tmp <- paste0(dest, ".download")
  if (file.exists(tmp)) unlink(tmp)
  utils::download.file(url, tmp, mode = "wb", method = "auto", quiet = FALSE)
  if (!file.exists(tmp) || file.info(tmp)$size < min_bytes) {
    if (file.exists(tmp)) unlink(tmp)
    stop("Download failed or file was unexpectedly small: ", url)
  }
  if (!file.rename(tmp, dest)) stop("Could not move downloaded file into place: ", dest)
  invisible(dest)
}

sle_dir <- file.path(data_dir, "GSE186476")
download_checked(
  "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6021nnn/GSM6021876/suppl/GSM6021876_lupus-spatial_expr_matrix.h5",
  file.path(sle_dir, "GSM6021876_lupus-spatial_expr_matrix.h5"), 1000000
)
download_checked(
  "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6021nnn/GSM6021876/suppl/GSM6021876_lupus-spatial_tissue_image.png.gz",
  file.path(sle_dir, "GSM6021876_lupus-spatial_tissue_image.png.gz"), 1000000
)
download_checked(
  "https://raw.githubusercontent.com/LieberInstitute/VistoSeg/main/pipeline_outputs/spaceranger/tissue_positions_list.csv",
  file.path(sle_dir, "tissue_positions_list.csv"), 1000
)

ln_dir <- file.path(data_dir, "GSE333529")
raw_tar <- file.path(ln_dir, "GSE333529_RAW.tar")
download_checked(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333529/suppl/GSE333529_RAW.tar",
  raw_tar, 10000000
)
extract_dir <- file.path(ln_dir, "raw")
dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)
members <- utils::untar(raw_tar, list = TRUE)
member_names <- basename(members)
valid_name <- grepl("^GSM976774[1-4]_P[1-4]_[A-Za-z0-9_.-]+\\.(tsv|mtx|csv|json|png|jpg)\\.gz$", member_names)
safe_path <- !grepl("(^|[/\\\\])\\.\\.([/\\\\]|$)|^[/\\\\]|:", members)
safe_members <- members[valid_name & safe_path]
if (length(safe_members) < 36L) {
  stop("The GEO archive did not contain the expected files for all four samples.")
}
utils::untar(raw_tar, exdir = extract_dir, files = safe_members)

gene_set_dir <- file.path(data_dir, "gene_sets")
dir.create(gene_set_dir, recursive = TRUE, showWarnings = FALSE)
gene_set_source <- "msigdbr"
gene_set <- tryCatch({
  msig <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
  unique(as.character(msig$gene_symbol[
    msig$gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE"
  ]))
}, error = function(e) {
  message("msigdbr data retrieval failed; trying the public Broad MSigDB GMT file: ", conditionMessage(e))
  gene_set_source <<- "Broad MSigDB 2026.1.Hs GMT fallback"
  gmt_file <- file.path(gene_set_dir, "h.all.v2026.1.Hs.symbols.gmt")
  download_checked(
    "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/h.all.v2026.1.Hs.symbols.gmt",
    gmt_file, 20000
  )
  gmt <- readLines(gmt_file, warn = FALSE)
  hit <- gmt[startsWith(gmt, "HALLMARK_INTERFERON_ALPHA_RESPONSE\t")]
  if (length(hit) != 1L) stop("Could not locate a unique Hallmark IFN-alpha entry in the GMT file.")
  strsplit(hit, "\t", fixed = TRUE)[[1]][-(1:2)]
})
gene_set <- sort(unique(gene_set[!is.na(gene_set) & nzchar(gene_set)]))
if (length(gene_set) < 80L) stop("The Hallmark IFN-alpha gene set was not retrieved correctly.")
writeLines(gene_set, file.path(gene_set_dir, "HALLMARK_INTERFERON_ALPHA_RESPONSE.symbols.txt"))
writeLines(capture.output(utils::packageVersion("msigdbr")),
           file.path(gene_set_dir, "msigdbr_version.txt"))
writeLines(gene_set_source, file.path(gene_set_dir, "gene_set_source.txt"))

cat("Downloaded source files and Hallmark symbols under the project data folder.\n")
