#!/usr/bin/env Rscript

# IFI27 excess longitudinal analysis and publication-plot generation.
# First run download_data.R, then run this script from any working directory:
#   Rscript run_analysis.R --outdir=results/run_01

args <- commandArgs(trailingOnly = TRUE)
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
REPO_ROOT <- normalizePath(dirname(script_file), winslash = "/", mustWork = TRUE)
setwd(REPO_ROOT)

OUT_ARG <- paste0("results/run_", format(Sys.time(), "%Y%m%d_%H%M%S"))
for (arg in args) {
  if (startsWith(arg, "--outdir=")) {
    OUT_ARG <- substring(arg, nchar("--outdir=") + 1L)
  } else {
    stop("Unrecognized argument: ", arg, "\nSupported argument: --outdir=DIR")
  }
}
if (grepl("^([A-Za-z]:|/|\\\\)", OUT_ARG))
  stop("--outdir must be a path relative to the repository directory.")
ROOT <- file.path(REPO_ROOT, OUT_ARG)
ROOT <- normalizePath(ROOT, winslash = "/", mustWork = FALSE)
if (!startsWith(tolower(ROOT), paste0(tolower(REPO_ROOT), "/"))) {
  stop("--outdir must remain inside the repository directory.")
}
if (dir.exists(ROOT) && length(list.files(ROOT, all.files = TRUE, no.. = TRUE))) {
  stop("Refusing to overwrite a non-empty output directory: ", ROOT,
       "\nChoose a new --outdir.")
}
dir.create(ROOT, recursive = TRUE, showWarnings = FALSE)

METHODS <- "LOO_SVD_PC1"
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(limma)
  library(data.table)
})
if (!requireNamespace("nlme", quietly = TRUE)) {
  stop("Install the recommended R package 'nlme' to run the cohort-level meta-analysis.")
}

DATA_DIR <- file.path(REPO_ROOT, "data", "reference")
GEO_DIR <- file.path(REPO_ROOT, "data", "geo")

dir.create(ROOT, recursive = TRUE, showWarnings = FALSE)
for (m in METHODS) {
  dir.create(file.path(ROOT, m, "raw_data"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(ROOT, m, "plots"), recursive = TRUE, showWarnings = FALSE)
}
dir.create(file.path(ROOT, "summary"), recursive = TRUE, showWarnings = FALSE)

safe_scale <- function(x) {
  x <- as.numeric(x)
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

usable_terms <- function(data, terms) {
  terms[vapply(terms, function(term) {
    x <- data[[term]]
    if (is.factor(x) || is.character(x)) length(unique(x[!is.na(x)])) > 1
    else sum(is.finite(x)) > 1 && is.finite(sd(x, na.rm = TRUE)) && sd(x, na.rm = TRUE) > 0
  }, logical(1))]
}

make_design <- function(data, terms) {
  terms <- usable_terms(data, terms)
  design <- model.matrix(reformulate(terms), data = data)
  # limma reports non-estimable coefficients when two supplied covariates are
  # identical (for example current and future trial in ILLUMINATE).  Retain the
  # earliest independent columns and remove only exact linear redundancies.
  qr_design <- qr(design)
  if (qr_design$rank < ncol(design)) {
    keep <- sort(qr_design$pivot[seq_len(qr_design$rank)])
    design <- design[, keep, drop = FALSE]
  }
  design
}

lmfit_residuals <- function(y, design) {
  y <- as.numeric(y)
  keep <- is.finite(y) & complete.cases(design)
  out <- rep(NA_real_, length(y))
  if (sum(keep) <= ncol(design)) return(out)
  yy <- matrix(y[keep], nrow = 1)
  fit <- limma::lmFit(yy, design[keep, , drop = FALSE])
  out[keep] <- as.numeric(limma::residuals.MArrayLM(fit, yy))
  out
}

fit_lmfit_one <- function(y, design, coefficient = "excess_z", block = NULL) {
  y <- as.numeric(y)
  keep <- is.finite(y) & complete.cases(design)
  if (!is.null(block)) keep <- keep & !is.na(block)
  y <- y[keep]
  design <- design[keep, , drop = FALSE]
  block_used <- if (is.null(block)) NULL else droplevels(factor(block[keep]))
  if (length(y) <= ncol(design) + 2) return(NULL)
  correlation <- NA_real_
  yy <- matrix(y, nrow = 1)
  if (!is.null(block_used) && anyDuplicated(block_used)) {
    dc <- tryCatch(limma::duplicateCorrelation(yy, design, block = block_used),
                   error = function(e) NULL)
    if (!is.null(dc) && is.finite(dc$consensus.correlation)) {
      correlation <- max(-0.95, min(0.95, dc$consensus.correlation))
      fit <- limma::lmFit(yy, design, block = block_used, correlation = correlation)
    } else {
      fit <- limma::lmFit(yy, design)
    }
  } else {
    fit <- limma::lmFit(yy, design)
  }
  j <- match(coefficient, colnames(design))
  if (is.na(j)) stop("Coefficient not found: ", coefficient)
  beta <- unname(fit$coefficients[1, j])
  stdev_unscaled <- unname(fit$stdev.unscaled[1, j])
  sigma <- unname(fit$sigma[1])
  df <- unname(fit$df.residual[1])
  t_raw <- beta / (sigma * stdev_unscaled)
  list(beta = beta, stdev_unscaled = stdev_unscaled, sigma = sigma, df = df,
       t_raw = t_raw, p_raw = 2 * pt(-abs(t_raw), df = df), N = length(y),
       duplicate_correlation = correlation)
}

apply_ebayes <- function(data, suffix = c("standardized", "native")) {
  suffix <- match.arg(suffix)
  beta_name <- paste0("beta_", suffix)
  su_name <- paste0("stdev_unscaled_", suffix)
  sigma_name <- paste0("sigma_", suffix)
  df_name <- paste0("df_", suffix)
  ok <- is.finite(data[[beta_name]]) & is.finite(data[[su_name]]) &
    is.finite(data[[sigma_name]]) & is.finite(data[[df_name]])
  if (sum(ok) < 2) return(data)
  genes <- make.unique(as.character(data$gene[ok]))
  fit <- list(
    coefficients = matrix(data[[beta_name]][ok], ncol = 1,
                           dimnames = list(genes, "excess_z")),
    stdev.unscaled = matrix(data[[su_name]][ok], ncol = 1,
                            dimnames = list(genes, "excess_z")),
    sigma = data[[sigma_name]][ok],
    df.residual = data[[df_name]][ok],
    cov.coefficients = matrix(1, 1, 1,
                              dimnames = list("excess_z", "excess_z")),
    pivot = 1L, rank = 1L, Amean = rep(0, sum(ok))
  )
  class(fit) <- "MArrayLM"
  eb <- limma::eBayes(fit, robust = TRUE, trend = FALSE)
  data[[paste0("moderated_t_", suffix)]] <- NA_real_
  data[[paste0("moderated_p_", suffix)]] <- NA_real_
  data[[paste0("moderated_SE_", suffix)]] <- NA_real_
  data[[paste0("df_total_", suffix)]] <- NA_real_
  data[[paste0("s2_post_", suffix)]] <- NA_real_
  data[[paste0("moderated_t_", suffix)]][ok] <- eb$t[, 1]
  data[[paste0("moderated_p_", suffix)]][ok] <- eb$p.value[, 1]
  data[[paste0("moderated_SE_", suffix)]][ok] <-
    sqrt(eb$s2.post) * data[[su_name]][ok]
  data[[paste0("df_total_", suffix)]][ok] <- eb$df.total
  data[[paste0("s2_post_", suffix)]][ok] <- eb$s2.post
  data
}

moderate_analysis_groups <- function(results) {
  groups <- split(results, interaction(results$method, results$analysis, drop = TRUE))
  out <- lapply(groups, function(x) {
    x <- apply_ebayes(x, "standardized")
    x <- apply_ebayes(x, "native")
    x$FDR_standardized <- p.adjust(x$moderated_p_standardized, "BH")
    x$FDR_native <- p.adjust(x$moderated_p_native, "BH")
    x$rank_standardized <- rank(-x$moderated_t_standardized,
                                ties.method = "min", na.last = "keep")
    x$rank_native <- rank(-x$moderated_t_native,
                          ties.method = "min", na.last = "keep")
    x$CI_low_standardized <- x$beta_standardized - 1.96 * x$moderated_SE_standardized
    x$CI_high_standardized <- x$beta_standardized + 1.96 * x$moderated_SE_standardized
    x$CI_low_native <- x$beta_native - 1.96 * x$moderated_SE_native
    x$CI_high_native <- x$beta_native + 1.96 * x$moderated_SE_native
    x
  })
  bind_rows(out)
}

prepare_score_matrices <- function(expr, genes, sample_ids, cohort_label) {
  sample_ids <- intersect(sample_ids, colnames(expr))
  genes <- intersect(genes, rownames(expr))
  x <- expr[genes, sample_ids, drop = FALSE]
  keep <- apply(x, 1, function(v) {
    v <- v[is.finite(v)]
    length(v) >= 5 && is.finite(sd(v)) && sd(v) > 0
  })
  x <- x[keep, , drop = FALSE]
  genes <- rownames(x)
  gene_mean <- rowMeans(x, na.rm = TRUE)
  gene_sd <- apply(x, 1, sd, na.rm = TRUE)
  score_input <- sweep(sweep(x, 1, gene_mean, "-"), 1, gene_sd, "/")

  loo_mean <- matrix(NA_real_, length(genes), length(sample_ids),
                     dimnames = list(genes, sample_ids))
  svd_pc1 <- loo_mean
  for (gene in genes) {
    use <- setdiff(genes, gene)
    score_block <- score_input[use, , drop = FALSE]
    mean_score <- colMeans(score_block, na.rm = TRUE)
    loo_mean[gene, ] <- mean_score
    score_block[!is.finite(score_block)] <- 0
    decomp <- svd(t(score_block), nu = 1, nv = 0)
    pc1 <- decomp$u[, 1] * decomp$d[1]
    if (is.finite(cor(pc1, mean_score, use = "complete.obs")) &&
        cor(pc1, mean_score, use = "complete.obs") < 0) pc1 <- -pc1
    svd_pc1[gene, ] <- pc1
  }

  message(cohort_label, ": calculated ", length(genes),
          " candidate-specific LOO SVD-PC1 scores")
  out <- list(LOO_SVD_PC1 = svd_pc1)
  out$genes <- genes
  out
}

expression_qc <- function(expr, cohort, technical_covariates, note = "") {
  vals <- as.numeric(expr)
  qs <- quantile(vals[is.finite(vals)], c(0, .01, .25, .5, .75, .99, 1), na.rm = TRUE)
  data.frame(cohort = cohort, genes = nrow(expr), samples = ncol(expr),
             minimum = qs[1], p01 = qs[2], q1 = qs[3], median = qs[4],
             q3 = qs[5], p99 = qs[6], maximum = qs[7],
             expression_scale = "Processed/log2 microarray expression; no additional normalization",
             technical_covariates = technical_covariates, note = note)
}

# -----------------------------------------------------------------------------
# Memory-conscious GEO input preparation (only Hallmark probes are retained).
# -----------------------------------------------------------------------------
read_gene_set <- function(filename) {
  path <- file.path(DATA_DIR, filename)
  if (!file.exists(path)) stop("Bundled Hallmark candidate list is missing: ", path)
  genes <- unique(trimws(readLines(path, warn = FALSE)))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (!length(genes)) stop("Bundled Hallmark candidate list is empty: ", path)
  genes
}
IFN_ILLUMINATE <- read_gene_set("Hallmark_IFNa_genes_ILLUMINATE.txt")
IFN_GSE185047 <- read_gene_set("Hallmark_IFNa_genes_GSE185047.txt")
IFN_GSE65391 <- read_gene_set("Hallmark_IFNa_genes_GSE65391.txt")
IFN_GSE121239 <- read_gene_set("Hallmark_IFNa_genes_GSE121239.txt")
IFN_GENES <- unique(c(IFN_ILLUMINATE, IFN_GSE185047, IFN_GSE65391, IFN_GSE121239))
writeLines(IFN_GENES, file.path(ROOT, "summary", "hallmark_ifn_alpha_candidates.txt"))

unquote_fields <- function(x) {
  x <- sub('^"', "", x)
  x <- sub('"$', "", x)
  gsub('""', '"', x, fixed = TRUE)
}

read_header_names <- function(header_line) {
  names(data.table::fread(text = header_line, sep = "\t", header = TRUE,
                          nrows = 0L, quote = '"', check.names = FALSE,
                          data.table = TRUE, showProgress = FALSE))
}

read_selected_chunks <- function(con, header_line, sample_columns, row_match,
                                 chunk_size = 2500L) {
  header_names <- read_header_names(header_line)
  id_column <- header_names[1]
  selected_samples <- intersect(as.character(sample_columns), header_names)
  if (!length(selected_samples)) stop("No requested sample columns found in expression header.")
  selected <- vector("list", 0L)
  repeat {
    lines <- readLines(con, n = chunk_size, warn = FALSE)
    if (!length(lines)) break
    end_marker <- grep("^!series_matrix_table_end", lines)
    finished <- length(end_marker) > 0L
    if (finished) {
      lines <- if (end_marker[1] > 1L) lines[seq_len(end_marker[1] - 1L)] else character()
    }
    if (length(lines)) {
      chunk <- data.table::fread(
        text = paste(c(header_line, lines), collapse = "\n"),
        sep = "\t", header = TRUE, quote = '"', check.names = FALSE,
        select = c(id_column, selected_samples), data.table = TRUE,
        showProgress = FALSE, fill = TRUE
      )
      keep <- row_match(as.character(chunk[[id_column]]))
      if (any(keep)) selected[[length(selected) + 1L]] <- chunk[keep]
    }
    if (finished) break
  }
  if (!length(selected)) stop("No Hallmark/candidate probe rows were found in the expression matrix.")
  data.table::rbindlist(selected, use.names = TRUE, fill = TRUE)
}

collapse_probe_table <- function(tab, probe_map, sample_columns,
                                 probe_column = "probe", symbol_column = "SYMBOL",
                                 id_column = names(tab)[1], strip_suffix = FALSE) {
  probe_id <- as.character(tab[[id_column]])
  if (strip_suffix) probe_id <- sub(":.*$", "", probe_id)
  symbols <- as.character(probe_map[[symbol_column]][match(probe_id, probe_map[[probe_column]])])
  keep <- !is.na(symbols) & nzchar(symbols)
  tab <- tab[keep]
  symbols <- symbols[keep]
  sample_columns <- intersect(sample_columns, names(tab))
  values <- as.matrix(tab[, ..sample_columns])
  storage.mode(values) <- "numeric"
  gene_names <- unique(symbols)
  gene_values <- matrix(NA_real_, nrow = length(gene_names), ncol = length(sample_columns),
                        dimnames = list(gene_names, sample_columns))
  for (i in seq_along(gene_names)) {
    block <- values[symbols == gene_names[i], , drop = FALSE]
    gene_values[i, ] <- vapply(seq_along(sample_columns), function(j) {
      stats::median(block[, j], na.rm = TRUE)
    }, numeric(1))
  }
  gene_values
}

extract_characteristic <- function(meta, key) {
  cols <- grep("^characteristics_ch1", names(meta), value = TRUE)
  out <- rep(NA_character_, nrow(meta))
  pattern <- paste0("^\\s*", key, "\\s*:")
  for (column in cols) {
    value <- as.character(meta[[column]])
    hit <- !is.na(value) & grepl(pattern, value, ignore.case = TRUE)
    out[hit] <- trimws(sub("^\\s*[^:]+:\\s*", "", value[hit]))
  }
  out
}

read_map <- function(filename) {
  path <- file.path(DATA_DIR, filename)
  if (!file.exists(path)) stop("Bundled platform/sample map is missing: ", path)
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

ensure_series_matrix <- function(gse_id) {
  filename <- paste0(gse_id, "_series_matrix.txt.gz")
  path <- file.path(GEO_DIR, filename)
  if (!file.exists(path) || file.info(path)$size == 0)
    stop("Missing input: ", file.path("data", "geo", filename),
         ". Run Rscript download_data.R before the analysis.")
  path
}

read_series_matrix_hallmark <- function(gse_id, probe_map, gene_set) {
  matrix_file <- ensure_series_matrix(gse_id)
  message("Streaming Hallmark rows from ", matrix_file)
  hallmark_map <- probe_map[!is.na(probe_map$SYMBOL) & probe_map$SYMBOL %in% gene_set,
                            , drop = FALSE]
  wanted_probes <- unique(as.character(hallmark_map$probe))
  con <- gzfile(matrix_file, open = "rt")
  on.exit(close(con), add = TRUE)
  meta_rows <- list()
  key_counts <- integer()
  repeat {
    line <- readLines(con, n = 1L, warn = FALSE)
    if (!length(line)) stop("Series-matrix table marker not found in ", matrix_file)
    if (grepl("^!series_matrix_table_begin", line)) break
    if (startsWith(line, "!Sample_")) {
      fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
      key <- sub("^!Sample_", "", fields[1])
      values <- unquote_fields(fields[-1])
      key_counts[key] <- if (key %in% names(key_counts)) key_counts[key] + 1L else 1L
      column_name <- if (key_counts[key] == 1L) key else paste0(key, ".", key_counts[key] - 1L)
      meta_rows[[column_name]] <- values
    }
  }
  header_line <- readLines(con, n = 1L, warn = FALSE)
  header_fields <- unquote_fields(strsplit(header_line, "\t", fixed = TRUE)[[1]])
  if (length(header_fields) < 2L) stop("Malformed series-matrix expression header in ", gse_id)
  sample_ids <- header_fields[-1]
  if (is.null(meta_rows$geo_accession)) stop("GEO sample accessions missing for ", gse_id)
  meta <- as.data.frame(lapply(meta_rows, function(x) {
    if (length(x) != length(meta_rows$geo_accession))
      stop("Sample metadata length mismatch in ", gse_id)
    x
  }), check.names = FALSE, stringsAsFactors = FALSE)
  names(meta)[names(meta) == "geo_accession"] <- "GSM"
  meta <- meta[match(sample_ids, meta$GSM), , drop = FALSE]
  if (anyNA(meta$GSM)) stop("Could not align GEO sample metadata with expression columns for ", gse_id)
  tab <- read_selected_chunks(con, header_line, sample_ids,
                             function(ids) ids %in% wanted_probes)
  expr <- collapse_probe_table(tab, hallmark_map, sample_ids,
                               probe_column = "probe", id_column = names(tab)[1])
  if (!identical(colnames(expr), sample_ids)) stop("Expression/sample metadata order mismatch in ", gse_id)
  list(expr = expr, meta = meta, matrix_file = matrix_file,
       IFN_present = intersect(gene_set, rownames(expr)))
}

clean_cel <- function(x) sub("\\.gz$", "", basename(x), ignore.case = TRUE)

read_illum_matrix <- function(gse_id, pattern, metadata, annotation, gene_set) {
  metadata <- metadata[metadata$treatment == "Placebo", , drop = FALSE]
  if (!nrow(metadata)) stop("No placebo participants in bundled metadata for ", gse_id)
  metadata$CEL <- clean_cel(metadata$CEL)
  metadata$sample_id <- metadata$CEL
  metadata$analysis_subject <- paste(metadata$trial, metadata$subject, sep = "::")
  candidates <- list.files(GEO_DIR, pattern = pattern, full.names = TRUE,
                           ignore.case = TRUE)
  if (length(candidates) != 1L)
    stop("Expected one downloaded processed matrix for ", gse_id,
         " in data/geo. Run Rscript download_data.R and check that folder.")
  matrix_file <- candidates[1]
  message("Streaming Hallmark rows from ", matrix_file)
  annotation <- annotation[!duplicated(annotation$probe_base), , drop = FALSE]
  probes <- unique(as.character(annotation$probe_base[annotation$SYMBOL %in% gene_set]))
  con <- gzfile(matrix_file, open = "rt")
  on.exit(close(con), add = TRUE)
  header_line <- readLines(con, n = 1L, warn = FALSE)
  if (!length(header_line)) stop("Empty ILLUMINATE matrix: ", matrix_file)
  full_header <- read_header_names(header_line)
  full_header_clean <- clean_cel(full_header)
  selected_samples <- full_header[match(metadata$sample_id, full_header_clean)]
  selected_samples <- selected_samples[!is.na(selected_samples)]
  if (length(selected_samples) != nrow(metadata)) {
    stop("Could not match all placebo CEL names to columns in ", gse_id,
         "; matched ", length(selected_samples), " of ", nrow(metadata), ".")
  }
  tab <- read_selected_chunks(con, header_line, selected_samples,
                             function(ids) sub(":.*$", "", ids) %in% probes)
  expr <- collapse_probe_table(tab, annotation, selected_samples,
                               probe_column = "probe_base", id_column = names(tab)[1],
                               strip_suffix = TRUE)
  colnames(expr) <- clean_cel(colnames(expr))
  expr <- expr[, metadata$sample_id, drop = FALSE]
  list(expr = expr, meta = metadata)
}

run_fixed_cohort <- function(expr, meta, cohort, subject_col, time_col,
                             baseline_label, future_labels, genes,
                             technical_cols = character()) {
  sample_ids <- as.character(meta$sample_id)
  scores <- prepare_score_matrices(expr, genes, sample_ids, cohort)
  all_rows <- list()
  for (method in METHODS) {
    score_matrix <- scores[[method]]
    for (gene in scores$genes) {
      d <- meta
      d$score <- as.numeric(score_matrix[gene, d$sample_id])
      d$candidate <- as.numeric(expr[gene, d$sample_id])
      base <- d[d[[time_col]] == baseline_label, , drop = FALSE]
      base <- base[!duplicated(base[[subject_col]]), , drop = FALSE]
      residual_terms <- c("score", technical_cols)
      residual_design <- make_design(base, residual_terms)
      base$excess <- lmfit_residuals(base$candidate, residual_design)
      base$excess_z <- safe_scale(base$excess)
      for (future_label in future_labels) {
        future <- d[d[[time_col]] == future_label, , drop = FALSE]
        future <- future[!duplicated(future[[subject_col]]), , drop = FALSE]
        keep_future <- c(subject_col, "score", technical_cols)
        future <- future[, unique(keep_future), drop = FALSE]
        names(future)[names(future) == "score"] <- "future_score"
        names(future)[names(future) %in% technical_cols] <-
          paste0(names(future)[names(future) %in% technical_cols], "_future")
        dd <- merge(base, future, by = subject_col, all = FALSE)
        dd$current_score_z <- safe_scale(dd$score)
        dd$future_score_z <- safe_scale(dd$future_score)
        # Fixed-timepoint analyses pair the same participant across visits.
        # Stable participant-level covariates such as trial are therefore
        # identical at current and future visits and must enter only once.
        final_technical <- technical_cols
        design_native <- make_design(dd, c("score", "excess_z", final_technical))
        design_standardized <- make_design(dd, c("current_score_z", "excess_z", final_technical))
        fit_native <- fit_lmfit_one(dd$future_score, design_native)
        fit_standardized <- fit_lmfit_one(dd$future_score_z, design_standardized)
        if (is.null(fit_native) || is.null(fit_standardized)) next
        all_rows[[length(all_rows) + 1]] <- data.frame(
          method = method, dataset = cohort, timepoint = as.character(future_label),
          analysis = paste(cohort, future_label), gene = gene,
          beta_standardized = fit_standardized$beta,
          stdev_unscaled_standardized = fit_standardized$stdev_unscaled,
          sigma_standardized = fit_standardized$sigma,
          df_standardized = fit_standardized$df,
          raw_t_standardized = fit_standardized$t_raw,
          raw_p_standardized = fit_standardized$p_raw,
          beta_native = fit_native$beta,
          stdev_unscaled_native = fit_native$stdev_unscaled,
          sigma_native = fit_native$sigma,
          df_native = fit_native$df,
          raw_t_native = fit_native$t_raw,
          raw_p_native = fit_native$p_raw,
          N = fit_native$N, N_patients = length(unique(dd[[subject_col]])),
          duplicate_correlation = NA_real_,
          technical_covariates = if (length(final_technical))
            paste(final_technical, collapse = ";") else "None",
          stringsAsFactors = FALSE)
      }
    }
  }
  bind_rows(all_rows)
}

run_repeated_cohort <- function(expr, meta, cohort, subject_col, order_col,
                                genes, gap_divisor = 1,
                                technical_cols = character()) {
  sample_ids <- as.character(meta$sample_id)
  scores <- prepare_score_matrices(expr, genes, sample_ids, cohort)
  all_rows <- list()
  for (method in METHODS) {
    score_matrix <- scores[[method]]
    for (gene in scores$genes) {
      d <- meta
      d$score <- as.numeric(score_matrix[gene, d$sample_id])
      d$candidate <- as.numeric(expr[gene, d$sample_id])
      residual_design <- make_design(d, c("score", technical_cols))
      d$excess <- lmfit_residuals(d$candidate, residual_design)
      d <- d %>% arrange(.data[[subject_col]], .data[[order_col]]) %>%
        group_by(.data[[subject_col]]) %>%
        mutate(future_score = lead(score),
               future_order = lead(.data[[order_col]]))
      for (tech in technical_cols) d[[paste0(tech, "_future")]] <-
        ave(d[[tech]], d[[subject_col]], FUN = function(x) c(x[-1], NA))
      d <- d %>% ungroup() %>% filter(is.finite(future_score))
      d$interval <- as.numeric(d$future_order - d[[order_col]]) / gap_divisor
      d$excess_z <- safe_scale(d$excess)
      d$current_score_z <- safe_scale(d$score)
      d$future_score_z <- safe_scale(d$future_score)
      final_technical <- if (length(technical_cols)) {
        c(technical_cols, paste0(technical_cols, "_future"))
      } else {
        character()
      }
      design_native <- make_design(d, c("score", "excess_z", "interval", final_technical))
      design_standardized <- make_design(d, c("current_score_z", "excess_z", "interval", final_technical))
      block <- d[[subject_col]]
      fit_native <- fit_lmfit_one(d$future_score, design_native, block = block)
      fit_standardized <- fit_lmfit_one(d$future_score_z, design_standardized, block = block)
      if (is.null(fit_native) || is.null(fit_standardized)) next
      all_rows[[length(all_rows) + 1]] <- data.frame(
        method = method, dataset = cohort, timepoint = "all next visits",
        analysis = paste(cohort, "all next visits"), gene = gene,
        beta_standardized = fit_standardized$beta,
        stdev_unscaled_standardized = fit_standardized$stdev_unscaled,
        sigma_standardized = fit_standardized$sigma,
        df_standardized = fit_standardized$df,
        raw_t_standardized = fit_standardized$t_raw,
        raw_p_standardized = fit_standardized$p_raw,
        beta_native = fit_native$beta,
        stdev_unscaled_native = fit_native$stdev_unscaled,
        sigma_native = fit_native$sigma,
        df_native = fit_native$df,
        raw_t_native = fit_native$t_raw,
        raw_p_native = fit_native$p_raw,
        N = fit_native$N, N_patients = length(unique(block)),
        duplicate_correlation = fit_native$duplicate_correlation,
        technical_covariates = if (length(final_technical))
          paste(c("interval", final_technical), collapse = ";") else "interval",
        stringsAsFactors = FALSE)
    }
  }
  bind_rows(all_rows)
}

# Candidate-specific IFI27 LOO SVD-PC1 score used for the cohort-level
# repeated-measures estimates that feed the random-effects meta-analysis.
loo_svd_pc1_for_target <- function(expr, genes, sample_ids, target, cohort_label) {
  sample_ids <- intersect(as.character(sample_ids), colnames(expr))
  genes <- intersect(genes, rownames(expr))
  x <- expr[genes, sample_ids, drop = FALSE]
  keep <- apply(x, 1, function(v) {
    v <- v[is.finite(v)]
    length(v) >= 5L && is.finite(sd(v)) && sd(v) > 0
  })
  x <- x[keep, , drop = FALSE]
  if (!target %in% rownames(x))
    stop(cohort_label, " does not contain the target gene ", target, ".")
  loo_genes <- setdiff(rownames(x), target)
  if (length(loo_genes) < 2L)
    stop(cohort_label, " has fewer than two usable genes for the LOO score.")
  gene_mean <- rowMeans(x, na.rm = TRUE)
  gene_sd <- apply(x, 1, sd, na.rm = TRUE)
  z <- sweep(sweep(x, 1, gene_mean, "-"), 1, gene_sd, "/")
  mean_score <- colMeans(z[loo_genes, , drop = FALSE], na.rm = TRUE)
  score_block <- z[loo_genes, , drop = FALSE]
  score_block[!is.finite(score_block)] <- 0
  decomp <- svd(t(score_block), nu = 1, nv = 0)
  pc1 <- decomp$u[, 1] * decomp$d[1]
  orientation <- suppressWarnings(cor(pc1, mean_score, use = "complete.obs"))
  if (is.finite(orientation) && orientation < 0) pc1 <- -pc1
  names(pc1) <- sample_ids
  pc1
}

fit_meta_random_intercept <- function(data, fixed_terms, subject_col,
                                     cohort_label) {
  fixed_terms <- usable_terms(data, fixed_terms)
  selected_terms <- character()
  for (term in fixed_terms) {
    candidate_terms <- c(selected_terms, term)
    mm <- model.matrix(reformulate(candidate_terms), data = data)
    if (qr(mm)$rank == ncol(mm)) selected_terms <- candidate_terms
  }
  if (!"excess_z" %in% selected_terms)
    stop(cohort_label, ": IFI27 excess is not estimable in the cohort-level model.")
  model_data <- data[, unique(c("future_score_z", subject_col,
                               selected_terms)), drop = FALSE]
  keep <- complete.cases(model_data)
  model_data <- droplevels(model_data[keep, , drop = FALSE])
  if (nrow(model_data) <= length(selected_terms) + 2L ||
      length(unique(model_data[[subject_col]])) < 3L)
    stop(cohort_label, ": insufficient complete repeated observations for meta-model.")
  fixed_formula <- reformulate(selected_terms, response = "future_score_z")
  random_formula <- as.formula(paste0("~ 1 | ", subject_col))
  fit <- tryCatch(
    nlme::lme(
      fixed = fixed_formula, random = random_formula, data = model_data,
      method = "REML", na.action = na.fail,
      control = nlme::lmeControl(opt = "optim", maxIter = 200,
                                 msMaxIter = 200, niterEM = 50)
    ),
    error = function(e) stop(cohort_label, ": random-intercept model failed: ",
                              conditionMessage(e), call. = FALSE)
  )
  tab <- summary(fit)$tTable
  if (!"excess_z" %in% rownames(tab))
    stop(cohort_label, ": IFI27 excess coefficient is absent from the fitted model.")
  estimate <- unname(tab["excess_z", "Value"])
  se <- unname(tab["excess_z", "Std.Error"])
  df <- unname(tab["excess_z", "DF"])
  t_value <- unname(tab["excess_z", "t-value"])
  p_value <- unname(tab["excess_z", "p-value"])
  critical <- qt(0.975, df = df)
  list(
    beta_standardized = estimate,
    SE = se,
    df = df,
    t_value = t_value,
    p_value = p_value,
    CI_low = estimate - critical * se,
    CI_high = estimate + critical * se,
    n_observations = nrow(model_data),
    n_patients = length(unique(model_data[[subject_col]])),
    random_intercept_variance = as.numeric(nlme::VarCorr(fit)[1, "Variance"]),
    model_terms = paste(selected_terms, collapse = ";"),
    model = "nlme random-intercept linear mixed model; REML"
  )
}

run_meta_fixed_cohort <- function(expr, meta, cohort, subject_col, time_col,
                                  baseline_label, future_labels, genes,
                                  technical_cols = character(),
                                  target = "IFI27") {
  if (!target %in% genes) stop(cohort, " does not test ", target, ".")
  score <- loo_svd_pc1_for_target(
    expr, genes, meta$sample_id, target, cohort
  )
  d <- meta
  d$score <- unname(score[as.character(d$sample_id)])
  d$candidate <- as.numeric(expr[target, as.character(d$sample_id)])
  base <- d[d[[time_col]] == baseline_label, , drop = FALSE]
  base <- base[!duplicated(base[[subject_col]]), , drop = FALSE]
  base_design <- make_design(base, c("score", technical_cols))
  base$excess <- lmfit_residuals(base$candidate, base_design)
  base$excess_z <- safe_scale(base$excess)
  base$current_score_z <- safe_scale(base$score)
  base_keep <- unique(c(subject_col, "current_score_z", "excess_z", technical_cols))
  base <- base[, base_keep, drop = FALSE]
  future_rows <- list()
  for (future_label in future_labels) {
    future <- d[d[[time_col]] == future_label, , drop = FALSE]
    future <- future[!duplicated(future[[subject_col]]), , drop = FALSE]
    future_keep <- unique(c(subject_col, "score", technical_cols))
    future <- future[, future_keep, drop = FALSE]
    names(future)[names(future) == "score"] <- "future_score"
    for (tech in technical_cols) {
      names(future)[names(future) == tech] <- paste0(tech, "_future")
    }
    aligned <- merge(base, future, by = subject_col, all = FALSE, sort = FALSE)
    aligned$followup <- as.character(future_label)
    future_rows[[length(future_rows) + 1L]] <- aligned
  }
  dd <- bind_rows(future_rows)
  dd$followup <- factor(dd$followup, levels = as.character(future_labels))
  dd$future_score_z <- safe_scale(dd$future_score)
  fit <- fit_meta_random_intercept(
    dd,
    c("current_score_z", "excess_z", "followup", technical_cols,
      paste0(technical_cols, "_future")),
    subject_col, cohort
  )
  data.frame(
    cohort = cohort, cohort_label = cohort,
    followups_included = paste(future_labels, collapse = ";"),
    beta_standardized = fit$beta_standardized, SE = fit$SE, df = fit$df,
    t_value = fit$t_value, p_value = fit$p_value,
    CI_low = fit$CI_low, CI_high = fit$CI_high,
    n_observations = fit$n_observations, n_patients = fit$n_patients,
    random_intercept_variance = fit$random_intercept_variance,
    model_terms = fit$model_terms, model = fit$model,
    stringsAsFactors = FALSE
  )
}

run_meta_repeated_cohort <- function(expr, meta, cohort, subject_col, order_col,
                                     genes, gap_divisor = 1,
                                     technical_cols = character(),
                                     target = "IFI27") {
  if (!target %in% genes) stop(cohort, " does not test ", target, ".")
  score <- loo_svd_pc1_for_target(
    expr, genes, meta$sample_id, target, cohort
  )
  d <- meta
  d$score <- unname(score[as.character(d$sample_id)])
  d$candidate <- as.numeric(expr[target, as.character(d$sample_id)])
  residual_design <- make_design(d, c("score", technical_cols))
  d$excess <- lmfit_residuals(d$candidate, residual_design)
  d <- d %>% arrange(.data[[subject_col]], .data[[order_col]]) %>%
    group_by(.data[[subject_col]]) %>%
    mutate(future_score = lead(score), future_order = lead(.data[[order_col]]))
  for (tech in technical_cols) {
    d[[paste0(tech, "_future")]] <-
      ave(d[[tech]], d[[subject_col]], FUN = function(x) c(x[-1], NA))
  }
  d <- d %>% ungroup() %>% filter(is.finite(future_score))
  d$interval <- as.numeric(d$future_order - d[[order_col]]) / gap_divisor
  d$excess_z <- safe_scale(d$excess)
  d$current_score_z <- safe_scale(d$score)
  d$future_score_z <- safe_scale(d$future_score)
  fixed_terms <- c("current_score_z", "excess_z", "interval", technical_cols,
                   paste0(technical_cols, "_future"))
  fit <- fit_meta_random_intercept(d, fixed_terms, subject_col, cohort)
  data.frame(
    cohort = cohort, cohort_label = cohort,
    followups_included = "all consecutive next-visit transitions",
    beta_standardized = fit$beta_standardized, SE = fit$SE, df = fit$df,
    t_value = fit$t_value, p_value = fit$p_value,
    CI_low = fit$CI_low, CI_high = fit$CI_high,
    n_observations = fit$n_observations, n_patients = fit$n_patients,
    random_intercept_variance = fit$random_intercept_variance,
    model_terms = fit$model_terms, model = fit$model,
    stringsAsFactors = FALSE
  )
}

random_effects_reml_hk <- function(yi, sei) {
  keep <- is.finite(yi) & is.finite(sei) & sei > 0
  yi <- as.numeric(yi[keep])
  vi <- as.numeric(sei[keep]^2)
  k <- length(yi)
  if (k < 3L) stop("At least three independent cohort estimates are required.")
  reml_nll <- function(tau2) {
    v <- vi + tau2
    w <- 1 / v
    mu <- sum(w * yi) / sum(w)
    0.5 * (sum(log(v)) + log(sum(w)) +
             sum(w * (yi - mu)^2) + (k - 1) * log(2 * pi))
  }
  upper <- max(1, stats::var(yi) * 100, max(vi) * 100)
  for (i in seq_len(8L)) {
    opt <- optimize(reml_nll, interval = c(0, upper))
    if (opt$minimum < 0.9 * upper) break
    upper <- upper * 10
  }
  candidates <- c(0, opt$minimum)
  tau2 <- candidates[which.min(vapply(candidates, reml_nll, numeric(1)))]
  w <- 1 / (vi + tau2)
  estimate <- sum(w * yi) / sum(w)
  q_hk <- sum(w * (yi - estimate)^2) / (k - 1)
  se_hk <- sqrt(q_hk / sum(w))
  df_hk <- k - 1
  t_hk <- estimate / se_hk
  critical <- qt(0.975, df = df_hk)
  fixed_w <- 1 / vi
  fixed_mu <- sum(fixed_w * yi) / sum(fixed_w)
  q_fixed <- sum(fixed_w * (yi - fixed_mu)^2)
  v_typical <- (k - 1) / sum(fixed_w)
  data.frame(
    k = k, estimate = estimate, SE_HK = se_hk, df_HK = df_hk,
    t_HK = t_hk, p_value_HK = 2 * pt(-abs(t_hk), df = df_hk),
    CI_low_HK = estimate - critical * se_hk,
    CI_high_HK = estimate + critical * se_hk,
    tau2_REML = tau2,
    I2_percent = if (tau2 + v_typical > 0) 100 * tau2 / (tau2 + v_typical) else 0,
    Q_fixed = q_fixed, Q_df = k - 1L,
    Q_p_value = pchisq(q_fixed, df = k - 1L, lower.tail = FALSE),
    method = "Random-effects REML; Hartung-Knapp t-based inference",
    stringsAsFactors = FALSE
  )
}

all_results <- list()
all_qc <- list()
meta_cohort_estimates <- list()

# ILLUMINATE-1 and -2: placebo samples only; pooled model adjusts for trial.
ill_annotation <- read_map("GPL17586_transcript_cluster_to_symbol.csv")
meta85 <- read_map("GSE88885_reconstructed_metadata.csv")
meta86 <- read_map("GSE88886_reconstructed_metadata.csv")
i1 <- read_illum_matrix("GSE88885", "ILLUMINATE1.*preprocessed.*txt\\.gz$",
                        meta85, ill_annotation, IFN_ILLUMINATE)
i2 <- read_illum_matrix("GSE88886", "ILLUMINATE2.*preprocessed.*txt\\.gz$",
                        meta86, ill_annotation, IFN_ILLUMINATE)
ill_genes <- Reduce(intersect, list(IFN_ILLUMINATE, rownames(i1$expr), rownames(i2$expr)))
all_results[["ILLUMINATE-1"]] <- run_fixed_cohort(
  i1$expr, i1$meta, "ILLUMINATE-1", "analysis_subject", "time", "baseline",
  c("week16", "week52"), ill_genes)
all_results[["ILLUMINATE-2"]] <- run_fixed_cohort(
  i2$expr, i2$meta, "ILLUMINATE-2", "analysis_subject", "time", "baseline",
  c("week16", "week52"), ill_genes)
meta_cohort_estimates[["ILLUMINATE-1"]] <- run_meta_fixed_cohort(
  i1$expr, i1$meta, "ILLUMINATE-1", "analysis_subject", "time", "baseline",
  c("week16", "week52"), ill_genes)
meta_cohort_estimates[["ILLUMINATE-2"]] <- run_meta_fixed_cohort(
  i2$expr, i2$meta, "ILLUMINATE-2", "analysis_subject", "time", "baseline",
  c("week16", "week52"), ill_genes)
common_rows <- intersect(rownames(i1$expr), rownames(i2$expr))
ip_expr <- cbind(i1$expr[common_rows, , drop = FALSE], i2$expr[common_rows, , drop = FALSE])
ip_meta <- bind_rows(i1$meta, i2$meta)
all_results[["ILLUMINATE pooled"]] <- run_fixed_cohort(
  ip_expr, ip_meta, "ILLUMINATE pooled", "analysis_subject", "time", "baseline",
  c("week16", "week52"), ill_genes, technical_cols = "trial")
all_qc[["ILLUMINATE-1"]] <- expression_qc(i1$expr, "ILLUMINATE-1", "None")
all_qc[["ILLUMINATE-2"]] <- expression_qc(i2$expr, "ILLUMINATE-2", "None")
all_qc[["ILLUMINATE pooled"]] <- expression_qc(ip_expr, "ILLUMINATE pooled", "trial",
                                                "Pooled analysis only")
rm(i1, i2, ip_expr, ip_meta, ill_annotation, meta85, meta86); gc()

# GSE185047: placebo arm at scheduled Week 0/12/24/36 visits.
map185 <- read_map("GPL570_probe_to_symbol_map.csv")
g185 <- read_series_matrix_hallmark("GSE185047", map185, IFN_GSE185047)
m185 <- g185$meta
m185$diagnosis <- extract_characteristic(m185, "diagnosis")
m185$treatment <- extract_characteristic(m185, "treatment")
m185$time_raw <- extract_characteristic(m185, "time point")
m185$patient <- extract_characteristic(m185, "patient")
m185$week <- NA_real_
for (week in c(0, 12, 24, 36))
  m185$week[grepl(paste0("Week ", week), m185$time_raw, ignore.case = TRUE)] <- week
m185 <- m185[m185$diagnosis == "SLE" & m185$week %in% c(0, 12, 24, 36) &
               m185$treatment == "PBO", , drop = FALSE]
m185$sample_id <- m185$GSM
e185 <- g185$expr[, m185$sample_id, drop = FALSE]
genes185 <- intersect(IFN_GSE185047, rownames(e185))
all_results[["GSE185047 placebo"]] <- run_fixed_cohort(
  e185, m185, "GSE185047 placebo", "patient", "week", 0,
  c(12, 24, 36), genes185)
meta_cohort_estimates[["GSE185047 placebo"]] <- run_meta_fixed_cohort(
  e185, m185, "GSE185047 placebo", "patient", "week", 0,
  c(12, 24, 36), genes185)
all_qc[["GSE185047 placebo"]] <- expression_qc(
  e185, "GSE185047 placebo", "None",
  "No assay batch field in GEO metadata; placebo arm and scheduled visits only")
write.csv(m185, file.path(ROOT, "summary", "GSE185047_placebo_scheduled_metadata.csv"),
          row.names = FALSE)
rm(g185, m185, e185, map185); gc()

# GSE65391: repeated SLE visits; remove documented technical replicates and
# adjust current and future observations for the explicit GEO batch field.
map653 <- read_map("GPL10558_probe_to_symbol_map.csv")
g653 <- read_series_matrix_hallmark("GSE65391", map653, IFN_GSE65391)
p653 <- g653$meta
p653$disease_state <- extract_characteristic(p653, "disease state")
p653$batch_replicate <- extract_characteristic(p653, "batch_replicate")
p653$subject <- extract_characteristic(p653, "subject")
p653$visit_raw <- extract_characteristic(p653, "visit")
p653$batch <- extract_characteristic(p653, "batch")
p653$set <- extract_characteristic(p653, "set")
keep653 <- toupper(p653$disease_state) == "SLE" & toupper(p653$batch_replicate) != "TRUE"
m653 <- data.frame(
  sample_id = p653$GSM[keep653],
  subject = as.character(p653$subject[keep653]),
  visit = suppressWarnings(as.numeric(p653$visit_raw[keep653])),
  batch = factor(p653$batch[keep653]),
  set = factor(p653$set[keep653]),
  stringsAsFactors = FALSE)
if (anyDuplicated(m653[, c("subject", "visit")]))
  stop("GSE65391 still has duplicate subject-visit rows after removing technical replicates")
e653 <- g653$expr[, m653$sample_id, drop = FALSE]
genes653 <- intersect(IFN_GSE65391, rownames(e653))
all_results[["GSE65391"]] <- run_repeated_cohort(
  e653, m653, "GSE65391", "subject", "visit", genes653,
  gap_divisor = 1, technical_cols = "batch")
meta_cohort_estimates[["GSE65391"]] <- run_meta_repeated_cohort(
  e653, m653, "GSE65391", "subject", "visit", genes653,
  gap_divisor = 1, technical_cols = "batch")
all_qc[["GSE65391"]] <- expression_qc(
  e653, "GSE65391", "current batch; future batch",
  paste0("Excluded ", sum(!keep653 & toupper(p653$disease_state) == "SLE"),
         " documented technical-replicate arrays; set audited but not treated as assay batch"))
write.csv(m653, file.path(ROOT, "summary", "GSE65391_SLE_analysis_metadata.csv"),
          row.names = FALSE)
rm(g653, p653, m653, e653, map653); gc()

# GSE121239: repeated SLE visits; use actual visit intervals and no assay-batch
# covariate because no assay-batch field is present in the GEO metadata.
map121 <- read_map("GPL13158_probe_to_symbol_map.csv")
g121 <- read_series_matrix_hallmark("GSE121239", map121, IFN_GSE121239)
m121 <- g121$meta
m121$disease_raw <- extract_characteristic(m121, "disease state")
m121$subject <- extract_characteristic(m121, "patient id")
m121$SLEDAI <- suppressWarnings(as.numeric(extract_characteristic(m121, "SLEDAI")))
m121$visit_date <- as.Date(extract_characteristic(m121, "visit date"), format = "%Y-%m-%d")
m121 <- m121[m121$disease_raw == "Systemic Lupus Erythematosus", , drop = FALSE]
if (anyNA(m121$visit_date)) stop("GSE121239 contains an unparsed SLE visit date.")
m121$sample_id <- m121$GSM
e121 <- g121$expr[, m121$sample_id, drop = FALSE]
genes121 <- intersect(IFN_GSE121239, rownames(e121))
all_results[["GSE121239"]] <- run_repeated_cohort(
  e121, m121, "GSE121239", "subject", "visit_date", genes121,
  gap_divisor = 100, technical_cols = character())
meta_cohort_estimates[["GSE121239"]] <- run_meta_repeated_cohort(
  e121, m121, "GSE121239", "subject", "visit_date", genes121,
  gap_divisor = 100, technical_cols = character())
all_qc[["GSE121239"]] <- expression_qc(
  e121, "GSE121239", "None",
  "No assay batch field in GEO metadata; visit interval included")
write.csv(m121, file.path(ROOT, "summary", "GSE121239_SLE_analysis_metadata.csv"),
          row.names = FALSE)
rm(g121, m121, e121, map121); gc()

all_results <- lapply(all_results, function(x) {
  x$timepoint <- as.character(x$timepoint)
  x
})
results <- bind_rows(all_results)
results <- moderate_analysis_groups(results)
results$rank_by_moderated_t_standardized <- results$rank_standardized
results$rank_by_moderated_t_native <- results$rank_native
results$ranking_metric <-
  "moderated t, descending (largest positive moderated t = rank 1)"
qc <- bind_rows(all_qc)
meta_cohort_effects <- bind_rows(meta_cohort_estimates)
expected_meta_cohorts <- c("ILLUMINATE-1", "ILLUMINATE-2", "GSE185047 placebo",
                           "GSE65391", "GSE121239")
if (nrow(meta_cohort_effects) != length(expected_meta_cohorts) ||
    !setequal(meta_cohort_effects$cohort, expected_meta_cohorts)) {
  stop("The IFI27 meta-analysis must contain exactly one estimate from each of the five independent cohorts.")
}
# Adjust the five cohort-level IFI27 tests as one family for forest-plot
# significance coloring. The pooled meta-analysis is a separate overall test.
meta_cohort_effects$FDR_BH <- p.adjust(meta_cohort_effects$p_value, method = "BH")
meta_summary <- random_effects_reml_hk(
  meta_cohort_effects$beta_standardized, meta_cohort_effects$SE
)
meta_cohort_effects$meta_method <-
  "Random-effects REML; Hartung-Knapp t-based inference across five independent cohorts"
META_DIR <- file.path(ROOT, "meta_analysis")
dir.create(META_DIR, recursive = TRUE, showWarnings = FALSE)
write.csv(meta_cohort_effects,
          file.path(META_DIR, "IFI27_cohort_level_effects.csv"), row.names = FALSE)
write.csv(meta_summary,
          file.path(META_DIR, "IFI27_random_effects_summary.csv"), row.names = FALSE)

write.csv(results, file.path(ROOT, "summary", "all_candidate_results.csv"),
          row.names = FALSE)
write.csv(filter(results, gene == "IFI27"),
          file.path(ROOT, "summary", "IFI27_results.csv"),
          row.names = FALSE)
write.csv(qc, file.path(ROOT, "summary", "expression_and_covariate_QC.csv"),
          row.names = FALSE)

method_notes <- data.frame(
  item = c("input_expression", "candidate_specific_score", "candidate_excess",
           "primary_model", "standardized_effect", "limma_modeling",
           "multiple_testing", "repeated_patients", "technical_covariates",
           "IFI27_meta_analysis"),
  value = c(
    "Processed log2 microarray expression; no additional normalization",
    "For each target, exclude that gene; gene-wise standardize the remaining Hallmark IFN-alpha genes across samples; take the first SVD component and orient it to correlate positively with the leave-one-out mean-z score",
    "Residual from current raw candidate expression regressed on the current target-excluded score and available current technical covariates; standardize the residual to one SD",
    "Future standardized target-excluded score ~ current standardized target-excluded score + current standardized candidate excess + available covariates",
    "Change in future score SD per one-SD increase in current candidate excess, conditional on current score and covariates",
    "Candidate-specific models are fitted with limma::lmFit; empirical-Bayes moderation is applied across candidates within each analysis",
    "Two-sided moderated P values are adjusted by Benjamini-Hochberg within each cohort/timepoint analysis",
    "Repeated transitions use limma::duplicateCorrelation and block-by-patient fitting when a correlation estimate is available",
    "Pooled ILLUMINATE models adjust for trial; GSE65391 excludes documented technical replicate arrays and adjusts for independently estimable current/future batch terms, removing exact redundancies; no assay-batch field is available in GEO metadata for GSE121239 or GSE185047",
    "One repeated-measures IFI27 estimate per cohort; all scheduled follow-ups are combined within ILLUMINATE-1, ILLUMINATE-2, and GSE185047, while all next-visit transitions are used for GSE65391 and GSE121239; random-intercept cohort models are pooled using random-effects REML with Hartung-Knapp inference; pooled ILLUMINATE is excluded to avoid participant double counting"
  ), stringsAsFactors = FALSE)
write.csv(method_notes, file.path(ROOT, "summary", "analysis_method.csv"), row.names = FALSE)

for (method_id in METHODS) {
  d <- results %>% filter(.data$method == .env$method_id)
  write.csv(d, file.path(ROOT, method_id, "raw_data", "all_ISGs_model1_limma_ebayes_results.csv"),
            row.names = FALSE)
  write.csv(filter(d, gene == "IFI27"),
            file.path(ROOT, method_id, "raw_data", "IFI27_model1_limma_ebayes_results.csv"),
            row.names = FALSE)
  for (dataset_name in unique(d$dataset)) {
    stub <- gsub("[^A-Za-z0-9]+", "_", dataset_name)
    write.csv(filter(d, dataset == dataset_name),
              file.path(ROOT, method_id, "raw_data", paste0(stub, "_all_ISGs.csv")),
              row.names = FALSE)
  }
}

capture.output(sessionInfo(), file = file.path(ROOT, "summary", "sessionInfo.txt"))

# Publication plots are generated directly from the newly fitted model results.
required_plot_packages <- c("ggplot2", "ggrepel")
missing_plot_packages <- required_plot_packages[
  !vapply(required_plot_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_plot_packages)) {
  stop("Install required plotting packages: ", paste(missing_plot_packages, collapse = ", "))
}
suppressPackageStartupMessages(library(ggplot2))
FIG_DIR <- file.path(ROOT, "figures")
PLOT_DATA_DIR <- file.path(FIG_DIR, "plot_data")
dir.create(PLOT_DATA_DIR, recursive = TRUE, showWarnings = FALSE)

analysis_order <- c(
  "ILLUMINATE-1 week16", "ILLUMINATE-1 week52",
  "ILLUMINATE-2 week16", "ILLUMINATE-2 week52",
  "ILLUMINATE pooled week16", "ILLUMINATE pooled week52",
  "GSE185047 placebo 12", "GSE185047 placebo 24", "GSE185047 placebo 36",
  "GSE65391 all next visits", "GSE121239 all next visits"
)
analysis_labels <- c(
  "ILLUMINATE-1 week16" = "ILLUMINATE-1 W16",
  "ILLUMINATE-1 week52" = "ILLUMINATE-1 W52",
  "ILLUMINATE-2 week16" = "ILLUMINATE-2 W16",
  "ILLUMINATE-2 week52" = "ILLUMINATE-2 W52",
  "ILLUMINATE pooled week16" = "ILLUMINATE pooled W16",
  "ILLUMINATE pooled week52" = "ILLUMINATE pooled W52",
  "GSE185047 placebo 12" = "GSE185047 placebo W12",
  "GSE185047 placebo 24" = "GSE185047 placebo W24",
  "GSE185047 placebo 36" = "GSE185047 placebo W36",
  "GSE65391 all next visits" = "GSE65391 all next visits",
  "GSE121239 all next visits" = "GSE121239 all next visits"
)
rank_analyses <- c(
  "ILLUMINATE-1 week16", "ILLUMINATE-1 week52",
  "ILLUMINATE-2 week16", "ILLUMINATE-2 week52",
  "GSE185047 placebo 12", "GSE185047 placebo 24", "GSE185047 placebo 36",
  "GSE65391 all next visits", "GSE121239 all next visits"
)
fdr_colors <- c("FDR < 0.05" = "#C43C39", "FDR >= 0.05" = "#8A8A8A")
plot_theme <- theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 12, color = "#202020"),
    plot.subtitle = element_text(size = 9, color = "grey30"),
    axis.title = element_text(size = 9.5),
    axis.text = element_text(size = 8, color = "grey20"),
    strip.background = element_rect(fill = "grey96", color = "grey75"),
    strip.text = element_text(face = "bold", size = 8),
    legend.position = "bottom", legend.title = element_blank(),
    plot.margin = margin(8, 12, 8, 8)
  )
save_plot_pair <- function(plot, stem, width, height) {
  ggsave(file.path(FIG_DIR, paste0(stem, ".pdf")), plot,
         width = width, height = height, units = "in", device = grDevices::pdf)
  ggsave(file.path(FIG_DIR, paste0(stem, ".png")), plot,
         width = width, height = height, units = "in", dpi = 600, bg = "white")
}

# Volcano plot for ILLUMINATE-1 at Week 16.
volcano_data <- results[results$analysis == "ILLUMINATE-1 week16", , drop = FALSE]
if (!nrow(volcano_data) || !all(c("IFI27", "CMPK2") %in% volcano_data$gene)) {
  stop("ILLUMINATE-1 Week 16 results must include IFI27 and CMPK2.")
}
volcano_data$minus_log10_p <- -log10(pmax(volcano_data$moderated_p_standardized,
                                      .Machine$double.xmin))
volcano_data$highlight <- volcano_data$gene %in% c("IFI27", "CMPK2")
write.csv(volcano_data, file.path(PLOT_DATA_DIR, "volcano_data.csv"), row.names = FALSE)
volcano_plot <- ggplot(volcano_data, aes(beta_standardized, minus_log10_p)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             color = "grey45", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dotted",
             color = "grey35", linewidth = 0.45) +
  geom_point(data = volcano_data[!volcano_data$highlight, , drop = FALSE],
             color = "grey38", size = 1.8, alpha = 0.82) +
  geom_point(data = volcano_data[volcano_data$highlight, , drop = FALSE],
             aes(fill = gene), shape = 21, color = "black", size = 3.2,
             stroke = 0.55, show.legend = FALSE) +
  ggrepel::geom_text_repel(
    data = volcano_data[volcano_data$highlight, , drop = FALSE], aes(label = gene),
    seed = 271, size = 3.1, min.segment.length = 0,
    box.padding = 0.35, point.padding = 0.25, max.overlaps = Inf,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = c("IFI27" = "#C43C39", "CMPK2" = "#28658C")) +
  labs(title = "Candidate-gene excess and subsequent IFN activity",
       subtitle = "ILLUMINATE-1, Week 16; moderated two-sided P values",
       x = "Standardized effect on subsequent IFN activity",
       y = "-log10(P)") + plot_theme +
  theme(legend.position = "none")
save_plot_pair(volcano_plot, "volcano_illuminate1_week16", 6.4, 5.2)

# Within-analysis rankings; the rank direction is smallest to largest beta.
ranking_data <- results[results$analysis %in% rank_analyses, , drop = FALSE]
missing_analyses <- setdiff(rank_analyses, unique(ranking_data$analysis))
if (length(missing_analyses)) {
  stop("Ranking plot is missing analyses: ", paste(missing_analyses, collapse = ", "))
}
ranking_data$analysis_label <- factor(unname(analysis_labels[ranking_data$analysis]),
                                 levels = unname(analysis_labels[rank_analyses]))
ranking_data$fdr_group <- ifelse(ranking_data$FDR_standardized < 0.05,
                            "FDR < 0.05", "FDR >= 0.05")
ranking_data <- ranking_data[order(ranking_data$analysis, ranking_data$beta_standardized,
                                   ranking_data$gene), , drop = FALSE]
ranking_data$rank_within_analysis <- ave(
  ranking_data$beta_standardized, ranking_data$analysis,
  FUN = function(x) rank(x, ties.method = "first")
)
ranking_data$ifi27 <- ranking_data$gene == "IFI27"
if (length(unique(ranking_data$analysis)) != 9L ||
    length(unique(ranking_data$analysis[ranking_data$ifi27])) != 9L) {
  stop("Ranking plot requires nine analyses with an IFI27 estimate in each.")
}
write.csv(ranking_data, file.path(PLOT_DATA_DIR, "candidate_isg_ranking_data.csv"), row.names = FALSE)
ranking_plot <- ggplot(ranking_data, aes(rank_within_analysis, beta_standardized)) +
  geom_hline(yintercept = 0, color = "grey65", linewidth = 0.35) +
  geom_linerange(aes(ymin = CI_low_standardized, ymax = CI_high_standardized),
                 color = "grey82", linewidth = 0.25) +
  geom_point(aes(color = fdr_group), size = 1.35, alpha = 0.95) +
  geom_point(data = ranking_data[ranking_data$ifi27, , drop = FALSE],
             shape = 21, size = 2.8, stroke = 0.65,
             color = "black", fill = NA, show.legend = FALSE) +
  facet_wrap(~analysis_label, ncol = 3, scales = "free_x") +
  scale_x_continuous(limits = c(1, NA), expand = expansion(mult = c(0.01, 0.03))) +
  scale_color_manual(values = fdr_colors, breaks = names(fdr_colors)) +
  labs(title = "Candidate ISGs ranked within cohort and time point",
       subtitle = "Ranked by standardized effect; 95% CIs shown; IFI27 circled",
       x = "Within-analysis rank (lowest to highest standardized effect)",
       y = "Standardized effect (95% CI)", color = NULL) +
  plot_theme + theme(legend.position = "bottom", axis.text.x = element_text(size = 7))
save_plot_pair(ranking_plot, "candidate_isg_rankings", 11.5, 8.2)

# Separate IFI27 estimates by analysis; this is not a meta-analysis.
forest_data <- results[results$gene == "IFI27" & results$analysis %in% analysis_order,
                   , drop = FALSE]
forest_data <- forest_data[match(analysis_order, forest_data$analysis), , drop = FALSE]
forest_data <- forest_data[!is.na(forest_data$analysis), , drop = FALSE]
if (nrow(forest_data) != length(analysis_order)) {
  stop("Forest plot expected one IFI27 estimate for each of 11 analyses; found ",
       nrow(forest_data), ".")
}
forest_data$analysis_label <- factor(unname(analysis_labels[forest_data$analysis]),
                                 levels = rev(unname(analysis_labels[analysis_order])))
forest_data$fdr_group <- ifelse(forest_data$FDR_standardized < 0.05,
                            "FDR < 0.05", "FDR >= 0.05")
write.csv(forest_data, file.path(PLOT_DATA_DIR, "ifi27_forest_data.csv"), row.names = FALSE)
forest_plot <- ggplot(forest_data, aes(y = analysis_label, x = beta_standardized,
                                color = fdr_group)) +
  geom_vline(xintercept = 0, color = "grey65", linewidth = 0.45) +
  geom_segment(aes(x = CI_low_standardized, xend = CI_high_standardized,
                   yend = analysis_label), linewidth = 0.65) +
  geom_point(size = 2.4) +
  scale_color_manual(values = fdr_colors, breaks = names(fdr_colors)) +
  labs(title = "IFI27 excess and subsequent IFN activity",
       subtitle = "Standardized effect estimates with 95% confidence intervals",
       x = "Standardized effect (95% CI)", y = NULL, color = NULL) +
  plot_theme + theme(axis.text.y = element_text(size = 8), legend.position = "bottom")
save_plot_pair(forest_plot, "ifi27_forest_plot", 8.8, 6.5)

# Cohort-level random-effects meta-analysis; unlike the plot above, this has
# one independent estimate per cohort and a pooled-summary diamond.
meta_plot_order <- c("ILLUMINATE-1", "ILLUMINATE-2", "GSE185047 placebo",
                     "GSE65391", "GSE121239")
meta_plot_data <- meta_cohort_effects[
  match(meta_plot_order, meta_cohort_effects$cohort), , drop = FALSE
]
meta_plot_data$y <- rev(seq_len(nrow(meta_plot_data)))
meta_plot_data$plot_label <- paste0(meta_plot_data$cohort_label,
                                    " (n = ", meta_plot_data$n_patients, ")")
meta_plot_data$fdr_group <- ifelse(meta_plot_data$FDR_BH < 0.05,
                                   "FDR < 0.05", "FDR >= 0.05")
meta_fdr_colors <- c("FDR < 0.05" = "#C7463A", "FDR >= 0.05" = "#9AA0A6")
write.csv(meta_plot_data,
          file.path(PLOT_DATA_DIR, "ifi27_random_effects_meta_forest_data.csv"),
          row.names = FALSE)
meta_diamond <- data.frame(
  x = c(meta_summary$CI_low_HK, meta_summary$estimate,
        meta_summary$CI_high_HK, meta_summary$estimate),
  y = c(0, 0.16, 0, -0.16)
)
meta_x_min <- min(meta_plot_data$CI_low, meta_summary$CI_low_HK)
meta_x_max <- max(meta_plot_data$CI_high, meta_summary$CI_high_HK)
meta_x_pad <- max((meta_x_max - meta_x_min) * 0.08, 0.04)
meta_breaks <- c(meta_plot_data$y, 0)
meta_labels <- c(meta_plot_data$plot_label, "Random-effects summary")
meta_forest_plot <- ggplot() +
  geom_vline(xintercept = 0, color = "grey65", linewidth = 0.5) +
  geom_segment(data = meta_plot_data,
               aes(x = CI_low, xend = CI_high, y = y, yend = y,
                   color = fdr_group), linewidth = 0.75) +
  geom_segment(data = meta_plot_data,
               aes(x = CI_low, xend = CI_low, y = y - 0.09, yend = y + 0.09,
                   color = fdr_group), linewidth = 0.65) +
  geom_segment(data = meta_plot_data,
               aes(x = CI_high, xend = CI_high, y = y - 0.09, yend = y + 0.09,
                   color = fdr_group), linewidth = 0.65) +
  geom_point(data = meta_plot_data,
             aes(x = beta_standardized, y = y, color = fdr_group),
             shape = 16, size = 2.8) +
  geom_polygon(data = meta_diamond, aes(x = x, y = y),
               fill = "#34495E", color = "#263746", linewidth = 0.45) +
  scale_color_manual(values = meta_fdr_colors, breaks = names(meta_fdr_colors),
                     name = "Cohort-level FDR (BH-adjusted)") +
  scale_y_continuous(breaks = meta_breaks, labels = meta_labels,
                     limits = c(-0.5, 5.5), expand = expansion(mult = 0)) +
  coord_cartesian(xlim = c(meta_x_min - meta_x_pad, meta_x_max + meta_x_pad),
                  clip = "off") +
  labs(
    title = "IFI27 excess and subsequent IFN activity across cohorts",
    subtitle = sprintf(
      "Random-effects REML summary: beta = %.2f (95%% CI %.2f to %.2f); Hartung-Knapp inference",
      meta_summary$estimate, meta_summary$CI_low_HK, meta_summary$CI_high_HK
    ),
    x = "Standardized effect on subsequent IFN score (95% CI)",
    y = NULL
  ) +
  plot_theme +
  theme(axis.text.y = element_text(size = 8), legend.position = "bottom",
        plot.margin = margin(8, 14, 8, 8))
save_plot_pair(meta_forest_plot, "ifi27_random_effects_meta_forest_plot", 8.8, 5.0)

capture.output(sessionInfo(), file = file.path(ROOT, "summary", "sessionInfo_plots.txt"))
summary_lines <- c(
  "End-to-end IFI27 excess analysis and plot generation completed.",
  paste("Output:", OUT_ARG),
  paste("Unique candidate ISGs:", length(unique(results$gene))),
  paste("Model-result rows:", nrow(results)),
  paste("Volcano-plot estimates:", nrow(volcano_data)),
  paste("Ranked analyses:", length(unique(ranking_data$analysis))),
  paste("Ranked estimates:", nrow(ranking_data)),
  paste("Forest-plot estimates:", nrow(forest_data)),
  paste("Independent cohort estimates in IFI27 meta-analysis:", meta_summary$k),
  paste("Meta-analysis standardized beta:", signif(meta_summary$estimate, 5)),
  paste("Meta-analysis 95% CI:",
        paste(signif(c(meta_summary$CI_low_HK, meta_summary$CI_high_HK), 5),
              collapse = " to ")),
  paste("Meta-analysis Hartung-Knapp P:", signif(meta_summary$p_value_HK, 5)),
  paste("Meta-analysis tau-squared (REML):", signif(meta_summary$tau2_REML, 5)),
  paste("Meta-analysis I-squared (%):", signif(meta_summary$I2_percent, 5)),
  paste("R:", getRversion()),
  paste("limma:", as.character(packageVersion("limma"))),
  paste("nlme:", as.character(packageVersion("nlme"))),
  paste("ggplot2:", as.character(packageVersion("ggplot2"))),
  paste("ggrepel:", as.character(packageVersion("ggrepel")))
)
writeLines(summary_lines, file.path(ROOT, "run_summary.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")
