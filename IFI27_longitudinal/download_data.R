#!/usr/bin/env Rscript

# Download the public GEO expression matrices required by run_analysis.R.
# All files are written below data/geo; no local machine paths are used.

args <- commandArgs(trailingOnly = TRUE)
unknown <- setdiff(args, "--plan-only")
if (length(unknown)) stop("Unrecognized argument(s): ", paste(unknown, collapse = ", "))
plan_only <- "--plan-only" %in% args

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (!length(script_arg)) stop("Could not determine the location of download_data.R")
script_file <- normalizePath(sub("^--file=", "", script_arg[1]),
                             winslash = "/", mustWork = TRUE)
repo_root <- dirname(script_file)
setwd(repo_root)

series_matrix_url <- function(gse_id) {
  group <- paste0(substr(gse_id, 1L, nchar(gse_id) - 3L), "nnn")
  filename <- paste0(gse_id, "_series_matrix.txt.gz")
  paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/", group, "/", gse_id,
         "/matrix/", filename)
}

downloads <- data.frame(
  accession = c("GSE88885", "GSE88886", "GSE185047", "GSE65391", "GSE121239"),
  filename = c(
    "GSE88885_ILLUMINATE1_pd_preprocessed.txt.gz",
    "GSE88886_ILLUMINATE2_pd_preprocessed.txt.gz",
    "GSE185047_series_matrix.txt.gz",
    "GSE65391_series_matrix.txt.gz",
    "GSE121239_series_matrix.txt.gz"
  ),
  stringsAsFactors = FALSE
)
downloads$url <- c(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE88nnn/GSE88885/suppl/GSE88885_ILLUMINATE1_pd_preprocessed.txt.gz",
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE88nnn/GSE88886/suppl/GSE88886_ILLUMINATE2_pd_preprocessed.txt.gz",
  series_matrix_url("GSE185047"),
  series_matrix_url("GSE65391"),
  series_matrix_url("GSE121239")
)
downloads$destination <- file.path("data", "geo", downloads$filename)

cat("GEO expression inputs\n")
for (i in seq_len(nrow(downloads))) {
  cat(sprintf("%-9s  %s\n          -> %s\n",
              downloads$accession[i], downloads$url[i], downloads$destination[i]))
}
if (plan_only) {
  cat("Plan only: no directories or files were created.\n")
  quit(save = "no", status = 0L)
}

geo_dir <- file.path(repo_root, "data", "geo")
dir.create(geo_dir, recursive = TRUE, showWarnings = FALSE)

check_gzip_stream <- function(path) {
  con <- gzfile(path, open = "rb")
  on.exit(close(con), add = TRUE)
  first <- readBin(con, what = "raw", n = 1024L * 1024L)
  if (!length(first)) stop("Downloaded gzip file is empty: ", path)
  repeat {
    block <- readBin(con, what = "raw", n = 1024L * 1024L)
    if (!length(block)) break
  }
  invisible(TRUE)
}

manifest <- vector("list", nrow(downloads))
for (i in seq_len(nrow(downloads))) {
  target <- file.path(repo_root, downloads$destination[i])
  if (file.exists(target) && is.finite(file.info(target)$size) && file.info(target)$size > 0) {
    message("Already present; leaving unchanged: ", downloads$destination[i])
    manifest[[i]] <- data.frame(
      accession = downloads$accession[i], filename = downloads$filename[i],
      source_url = downloads$url[i], size_bytes = file.info(target)$size,
      retrieval_date = NA_character_, status = "already_present",
      stringsAsFactors = FALSE
    )
    next
  }
  if (file.exists(target) && file.info(target)$size == 0) unlink(target)

  part <- paste0(target, ".part")
  if (file.exists(part)) unlink(part)
  message("Downloading ", downloads$accession[i], " to ", downloads$destination[i])
  status <- tryCatch(
    utils::download.file(downloads$url[i], destfile = part,
                         mode = "wb", method = "libcurl", quiet = FALSE),
    error = function(e) stop("Download failed for ", downloads$accession[i], ": ",
                             conditionMessage(e))
  )
  if (!identical(as.integer(status), 0L) || !file.exists(part) ||
      !is.finite(file.info(part)$size) || file.info(part)$size == 0) {
    if (file.exists(part)) unlink(part)
    stop("Download did not produce a non-empty file for ", downloads$accession[i])
  }

  tryCatch(check_gzip_stream(part), error = function(e) {
    if (file.exists(part)) unlink(part)
    stop("Downloaded file failed gzip integrity validation for ",
         downloads$accession[i], ": ", conditionMessage(e))
  })
  if (!file.rename(part, target)) {
    if (file.exists(part)) unlink(part)
    stop("Could not move the validated download into place: ", downloads$destination[i])
  }
  manifest[[i]] <- data.frame(
    accession = downloads$accession[i], filename = downloads$filename[i],
    source_url = downloads$url[i], size_bytes = file.info(target)$size,
    retrieval_date = as.character(Sys.Date()), status = "downloaded_and_validated",
    stringsAsFactors = FALSE
  )
}

manifest <- do.call(rbind, manifest)
utils::write.csv(manifest, file.path(geo_dir, "download_manifest.csv"),
                 row.names = FALSE, na = "")
message("GEO inputs are ready under data/geo.")
