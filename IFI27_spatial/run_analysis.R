args <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", args[grepl("^--file=", args)][1])
project <- normalizePath(file.path(dirname(script_arg), ".."), winslash = "/", mustWork = TRUE)
.libPaths(c(file.path(project, "r_packages"), .libPaths()))
data_dir <- file.path(project, "data")
out_dir <- file.path(project, "results", Sys.getenv("SPATIAL_RUN_NAME", "analysis"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

needed <- c("Matrix", "hdf5r")
absent <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(absent)) stop("Missing packages; run scripts/install_dependencies.R: ", paste(absent, collapse = ", "))
suppressPackageStartupMessages({
  library(Matrix)
  library(hdf5r)
})

assert_file <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path, "\nRun Rscript scripts/download_data.R first.")
  path
}

read_gzip_png <- function(path) {
  con <- gzfile(assert_file(path), open = "rb")
  on.exit(close(con), add = TRUE)
  bytes <- readBin(con, what = "raw", n = 2e9)
  tmp <- tempfile(fileext = ".png", tmpdir = out_dir)
  writeBin(bytes, tmp)
  on.exit(unlink(tmp), add = TRUE)
  png::readPNG(tmp)
}

read_10x_h5 <- function(path) {
  h5 <- hdf5r::H5File$new(assert_file(path), mode = "r")
  on.exit(h5$close_all(), add = TRUE)
  g <- h5[["matrix"]]
  shape <- as.integer(g[["shape"]][])
  m <- Matrix::sparseMatrix(
    i = as.integer(g[["indices"]][]) + 1L,
    p = as.integer(g[["indptr"]][]),
    x = as.numeric(g[["data"]][]), dims = shape, repr = "C"
  )
  rownames(m) <- make.unique(as.character(g[["features"]][["name"]][]))
  colnames(m) <- as.character(g[["barcodes"]][])
  m
}

read_10x_mtx <- function(prefix) {
  ff <- assert_file(paste0(prefix, "_features.tsv.gz"))
  bf <- assert_file(paste0(prefix, "_barcodes.tsv.gz"))
  mf <- assert_file(paste0(prefix, "_matrix.mtx.gz"))
  features <- read.delim(gzfile(ff), header = FALSE, sep = "\t", quote = "",
                         comment.char = "", stringsAsFactors = FALSE)
  barcodes <- readLines(gzfile(bf), warn = FALSE)
  m <- methods::as(Matrix::readMM(gzfile(mf)), "dgCMatrix")
  genes <- if (ncol(features) >= 2L) features[[2]] else features[[1]]
  if (nrow(m) != length(genes) || ncol(m) != length(barcodes)) stop("10x matrix dimensions do not match its features/barcodes: ", prefix)
  rownames(m) <- make.unique(as.character(genes))
  colnames(m) <- barcodes
  m
}

normalize_counts <- function(counts, scale_factor = 1e4) {
  counts <- methods::as(counts, "dgCMatrix")
  lib <- as.numeric(Matrix::colSums(counts))
  nnz <- diff(counts@p)
  if (length(counts@x)) counts@x <- log1p(counts@x / rep(pmax(lib, 1), nnz) * scale_factor)
  counts
}

zscore <- function(x) {
  s <- stats::sd(x)
  if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - mean(x)) / s
}

expression_bins <- function(logdata, nbin = 24L) {
  avg <- as.numeric(Matrix::rowMeans(logdata))
  names(avg) <- rownames(logdata)
  ord <- order(avg, names(avg))
  b <- integer(length(ord))
  b[ord] <- ceiling(seq_along(ord) * nbin / length(ord))
  names(b) <- names(avg)
  b
}

strict_loo_score <- function(logdata, hallmark, candidate, bins, seed) {
  positive <- setdiff(intersect(hallmark, rownames(logdata)), candidate)
  pool <- setdiff(rownames(logdata), candidate)
  if (!length(positive)) stop("No Hallmark features remain after excluding ", candidate)
  set.seed(seed)
  controls <- unlist(lapply(positive, function(g) {
    eligible <- pool[bins[pool] == bins[g]]
    if (!length(eligible)) stop("No matched control genes for ", g)
    sample(eligible, size = min(100L, length(eligible)), replace = FALSE)
  }), use.names = FALSE)
  controls <- unique(controls)
  as.numeric(Matrix::colMeans(logdata[positive, , drop = FALSE]) -
               Matrix::colMeans(logdata[controls, , drop = FALSE]))
}

image_mask <- function(image) {
  rgb <- image[, , 1:3, drop = FALSE]
  mean_rgb <- (rgb[, , 1] + rgb[, , 2] + rgb[, , 3]) / 3
  chroma <- apply(rgb, c(1, 2), max) - apply(rgb, c(1, 2), min)
  mask <- mean_rgb < 0.965 & chroma > 0.04
  mask
}

orient_array <- function(xy, code) {
  p <- sweep(xy, 2, colMeans(xy), "-")
  if (code >= 4L) p[, 1] <- -p[, 1]
  for (i in seq_len(code %% 4L)) p <- cbind(-p[, 2], p[, 1])
  p
}

register_array_to_image <- function(array_xy, mask) {
  tissue <- which(mask, arr.ind = TRUE)
  if (nrow(tissue) < 1000L) stop("Too few tissue pixels detected for SLE image registration.")
  h <- nrow(mask); w <- ncol(mask)
  bbox <- c(quantile(tissue[, 2], .005), quantile(tissue[, 1], .005),
            quantile(tissue[, 2], .995), quantile(tissue[, 1], .995))
  best <- NULL
  all_fits <- list()
  for (code in 0:7) {
    o <- orient_array(array_xy, code)
    span <- apply(o, 2, function(z) diff(range(z)))
    scale0 <- .94 * min((bbox[3:4] - bbox[1:2]) / span)
    initial <- sweep(o * scale0, 2, c(mean(bbox[c(1, 3)]), mean(bbox[c(2, 4)])), "+")
    center <- colMeans(initial)
    spacing <- scale0
    transform <- function(par) {
      theta <- par[4]; sc <- exp(par[3])
      rot <- matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), 2, 2)
      sweep((sweep(initial, 2, center, "-") %*% rot) * sc, 2,
            center + par[1:2], "+")
    }
    objective <- function(par) {
      if (abs(par[1]) > 220 || abs(par[2]) > 220 || abs(par[3]) > log(1.22) ||
          par[3] < log(.78) || abs(par[4]) > pi / 10) return(1e4)
      xy <- transform(par)
      xx <- round(xy[, 1]); yy <- round(xy[, 2])
      outside <- xx < 1 | xx > w | yy < 1 | yy > h
      xx <- pmin(w, pmax(1, xx)); yy <- pmin(h, pmax(1, yy))
      cover <- mean(mask[cbind(yy, xx)])
      # Nearby mask samples make the image fit less sensitive to pixel-level noise.
      offsets <- round(spacing * .24)
      local <- numeric(length(xx))
      for (dx in c(-offsets, 0, offsets)) for (dy in c(-offsets, 0, offsets)) {
        x2 <- pmin(w, pmax(1, xx + dx)); y2 <- pmin(h, pmax(1, yy + dy))
        local <- local + mask[cbind(y2, x2)]
      }
      local <- local / 9
      1 - .35 * cover - .65 * mean(local) + 4 * mean(outside) +
        .00008 * sum(par[1:2]^2) + 20 * spacing^0 * par[3]^2
    }
    fit <- stats::optim(c(0, 0, 0, 0), objective, method = "Nelder-Mead",
                        control = list(maxit = 1500, reltol = 1e-9))
    fitted <- transform(fit$par)
    xx <- pmin(w, pmax(1, round(fitted[, 1])))
    yy <- pmin(h, pmax(1, round(fitted[, 2])))
    coverage <- mean(mask[cbind(yy, xx)])
    all_fits[[code + 1L]] <- data.frame(orientation = code, objective = fit$value,
                                       tissue_fraction = coverage, converged = fit$convergence == 0)
    if (is.null(best) || coverage > best$coverage ||
        (coverage == best$coverage && fit$value < best$objective)) {
      best <- list(xy = fitted, coverage = coverage, objective = fit$value,
                   orientation = code, scale = spacing * exp(fit$par[3]))
    }
  }
  list(xy = best$xy, fit = do.call(rbind, all_fits), selected = best)
}

read_hallmark <- function() {
  p <- assert_file(file.path(data_dir, "gene_sets", "HALLMARK_INTERFERON_ALPHA_RESPONSE.symbols.txt"))
  unique(readLines(p, warn = FALSE))
}

hallmark <- read_hallmark()
sle_path <- file.path(data_dir, "GSE186476", "GSM6021876_lupus-spatial_expr_matrix.h5")
sle_counts <- read_10x_h5(sle_path)
sle_barcode_layout <- read.csv(assert_file(file.path(data_dir, "GSE186476", "tissue_positions_list.csv")),
                               header = FALSE, stringsAsFactors = FALSE)
if (ncol(sle_barcode_layout) < 4L) stop("Unexpected Visium barcode layout format.")
names(sle_barcode_layout)[1:4] <- c("barcode", "reference_in_tissue", "array_row", "array_col")
sle_layout <- sle_barcode_layout[match(colnames(sle_counts), sle_barcode_layout$barcode), , drop = FALSE]
if (anyNA(sle_layout$barcode)) stop("The public Visium layout did not map all filtered SLE barcodes.")
sle_xy_array <- cbind(as.numeric(sle_layout$array_col) / 2,
                      as.numeric(sle_layout$array_row) * sqrt(3) / 2)

# Recreate the previously used low-excess cluster rule from the raw expression data.
sle_lib <- as.numeric(Matrix::colSums(sle_counts))
sle_logcpm <- normalize_counts(sle_counts, scale_factor = 1e6)
generic <- setdiff(intersect(hallmark, rownames(sle_logcpm)), c("IFI27", "CMPK2"))
if (!"IFI27" %in% rownames(sle_logcpm) || length(generic) < 50L) stop("Required genes are missing from the SLE matrix.")
generic_ifn <- as.numeric(Matrix::colMeans(sle_logcpm[generic, , drop = FALSE]))
legacy_excess <- residuals(stats::lm(as.numeric(sle_logcpm["IFI27", ]) ~ generic_ifn))
sle_left_cluster <- legacy_excess < -4
keep_cluster <- identical(Sys.getenv("KEEP_SLE_LOW_EXCESS_CLUSTER", "0"), "1")
sle_keep <- if (keep_cluster) rep(TRUE, ncol(sle_counts)) else !sle_left_cluster

registration_override <- Sys.getenv("SLE_REGISTRATION_FILE", "")
if (nzchar(registration_override)) {
  registration_path <- file.path(project, registration_override)
  coordinates <- read.csv(assert_file(registration_path), check.names = FALSE)
  x_name <- intersect(c("official_HE_x", "image_x", "x_image"), names(coordinates))[1]
  y_name <- intersect(c("official_HE_y", "image_y", "y_image"), names(coordinates))[1]
  if (is.na(x_name) || is.na(y_name) || !"barcode" %in% names(coordinates)) {
    stop("SLE_REGISTRATION_FILE must include barcode and image-coordinate columns.")
  }
  coord_idx <- match(colnames(sle_counts), coordinates$barcode)
  if (anyNA(coord_idx)) stop("The supplied SLE registration does not include every H5 barcode.")
  sle_registration <- list(xy = cbind(coordinates[[x_name]][coord_idx], coordinates[[y_name]][coord_idx]),
                           fit = data.frame(source = "relative-coordinate-override"))
} else {
  if (!requireNamespace("png", quietly = TRUE)) stop("Install packages first, or provide SLE_REGISTRATION_FILE for a test run.")
  sle_image_path <- assert_file(file.path(data_dir, "GSE186476", "GSM6021876_lupus-spatial_tissue_image.png.gz"))
  sle_image <- read_gzip_png(sle_image_path)
  sle_registration <- register_array_to_image(sle_xy_array, image_mask(sle_image))
}
utils::write.csv(sle_registration$fit, file.path(out_dir, "SLE_image_registration_qc.csv"), row.names = FALSE)
utils::write.csv(data.frame(barcode = colnames(sle_counts), image_x = sle_registration$xy[, 1],
                            image_y = sle_registration$xy[, 2], low_excess_cluster = sle_left_cluster,
                            retained = sle_keep), file.path(out_dir, "SLE_registered_coordinates.csv"), row.names = FALSE)

samples <- list(list(dataset = "GSE186476", sample = "SLE", gsm = "GSM6021876",
                     counts = sle_counts[, sle_keep, drop = FALSE],
                     x = sle_registration$xy[sle_keep, 1], y = sle_registration$xy[sle_keep, 2],
                     image = NULL, image_scale = 1,
                     n_left_cluster_excluded = sum(!sle_keep)))

for (i in 1:4) {
  prefix <- paste0("GSM976774", i, "_P", i)
  base <- file.path(data_dir, "GSE333529", "raw", prefix)
  counts <- read_10x_mtx(base)
  pos <- read.csv(gzfile(assert_file(paste0(base, "_tissue_positions.csv.gz"))),
                  check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(c("barcode", "in_tissue", "pxl_row_in_fullres", "pxl_col_in_fullres") %in% names(pos))) {
    stop("Unexpected tissue-position columns for ", prefix)
  }
  pos <- pos[match(colnames(counts), pos$barcode), , drop = FALSE]
  if (anyNA(pos$barcode)) stop("Some matrix barcodes lack spatial positions for ", prefix)
  all_library <- as.numeric(Matrix::colSums(counts))
  all_detected <- diff(methods::as(counts, "dgCMatrix")@p)
  keep <- as.integer(pos$in_tissue) == 1L & all_library >= 500 & all_detected >= 500
  counts <- counts[, keep, drop = FALSE]
  pos <- pos[keep, , drop = FALSE]
  scale_text <- paste(readLines(gzfile(assert_file(paste0(base, "_scalefactors_json.json.gz"))), warn = FALSE), collapse = "")
  scale_match <- regmatches(scale_text, regexec('"tissue_hires_scalef"[[:space:]]*:[[:space:]]*([0-9.eE+-]+)', scale_text))[[1]]
  hires_scale <- if (length(scale_match) >= 2L) as.numeric(scale_match[2]) else NA_real_
  if (!is.finite(hires_scale)) stop("Could not parse tissue_hires_scalef for ", prefix)
  samples[[length(samples) + 1L]] <- list(
    dataset = "GSE333529", sample = paste0("P", i), gsm = paste0("GSM976774", i),
    counts = counts, x = as.numeric(pos$pxl_col_in_fullres) * hires_scale,
    y = as.numeric(pos$pxl_row_in_fullres) * hires_scale,
    image = NULL, image_scale = hires_scale, n_left_cluster_excluded = 0L
  )
}

graph_for <- function(x, y, k = 6L) {
  xy <- cbind(as.numeric(x), as.numeric(y))
  d <- as.matrix(stats::dist(xy)); diag(d) <- Inf
  if (nrow(d) <= k) stop("Too few tissue spots for six-neighbor analysis.")
  nn <- t(vapply(seq_len(nrow(d)), function(i) order(d[i, ], seq_len(nrow(d)))[seq_len(k)], integer(k)))
  sorted <- t(vapply(seq_len(nrow(d)), function(i) sort(d[i, ])[seq_len(k)], numeric(k)))
  list(nn = nn, max6 = sorted[, k], mean6_distance = rowMeans(sorted))
}

fit_gene <- function(neighbor, excess, center, lib, detected, adjusted = TRUE) {
  if (adjusted) {
    dat <- data.frame(neighbor = zscore(neighbor), excess = zscore(excess),
                      center = zscore(center), log_library = zscore(log1p(lib)),
                      log_detected = zscore(log1p(detected)))
    fit <- stats::lm(neighbor ~ excess + center + log_library + log_detected, data = dat)
  } else {
    dat <- data.frame(neighbor = zscore(neighbor), excess = zscore(excess))
    fit <- stats::lm(neighbor ~ excess, data = dat)
  }
  cf <- summary(fit)$coefficients["excess", , drop = FALSE]
  ci <- stats::confint(fit, "excess", level = .95)
  data.frame(beta = unname(cf[1, "Estimate"]), low95 = unname(ci[1]), high95 = unname(ci[2]),
             p_value = unname(cf[1, "Pr(>|t|)"]), r_squared = summary(fit)$r.squared)
}

all_adjusted <- list(); all_simple <- list(); summary_rows <- list()
for (si in seq_along(samples)) {
  s <- samples[[si]]
  message("Scoring ", s$dataset, " / ", s$sample, " (", ncol(s$counts), " tissue spots)")
  counts <- s$counts
  logdata <- normalize_counts(counts)
  lib <- as.numeric(Matrix::colSums(counts))
  detected <- diff(counts@p)
  tested <- intersect(hallmark, rownames(logdata))
  if (!"IFI27" %in% tested || length(tested) < 50L) stop("Insufficient Hallmark features in ", s$sample)
  bins <- expression_bins(logdata)
  graph <- graph_for(s$x, s$y)
  cutoff <- 1.20 * median(graph$max6)
  centers <- which(graph$max6 <= cutoff)
  n <- ncol(counts)
  score_ifi <- excess_ifi <- rep(NA_real_, n)
  adj_rows <- simple_rows <- vector("list", length(tested))
  seed_sample_index <- if (s$dataset == "GSE186476") 1L else as.integer(sub("P", "", s$sample, fixed = TRUE)) + 4L
  for (j in seq_along(tested)) {
    gene <- tested[j]
    score <- strict_loo_score(logdata, tested, gene, bins,
                              seed = 1000L + seed_sample_index * 10000L + j)
    expr <- as.numeric(logdata[gene, ])
    excess <- residuals(stats::lm(expr ~ score))
    neighbor <- rowMeans(matrix(score[as.vector(graph$nn[centers, , drop = FALSE])],
                                nrow = length(centers), ncol = 6L))
    center <- score[centers]
    terms <- list(neighbor = neighbor, excess = excess[centers], center = center,
                  lib = lib[centers], detected = detected[centers])
    adj <- fit_gene(terms$neighbor, terms$excess, terms$center,
                    terms$lib, terms$detected, adjusted = TRUE)
    simple <- fit_gene(terms$neighbor, terms$excess, terms$center,
                       terms$lib, terms$detected, adjusted = FALSE)
    meta_row <- data.frame(dataset = s$dataset, sample = s$sample, gsm = s$gsm,
                           gene = gene, score_method = "strict_candidate_LOO_AddModuleScore",
                           n_spots = n, n_centers = length(centers),
                           stringsAsFactors = FALSE)
    adj_rows[[j]] <- cbind(meta_row, model = "adjusted", adj)
    simple_rows[[j]] <- cbind(meta_row, model = "simple", simple)
    if (gene == "IFI27") {
      score_ifi <- score
      excess_ifi <- excess
    }
  }
  adjusted <- do.call(rbind, adj_rows)
  simple <- do.call(rbind, simple_rows)
  adjusted$fdr_bh_within_sample <- stats::p.adjust(adjusted$p_value, method = "BH")
  simple$fdr_bh_within_sample <- stats::p.adjust(simple$p_value, method = "BH")
  all_adjusted[[si]] <- adjusted; all_simple[[si]] <- simple

  neighbor_ifi <- rowMeans(matrix(score_ifi[as.vector(graph$nn[centers, , drop = FALSE])],
                                  nrow = length(centers), ncol = 6L))
  nuisance_fit <- stats::lm(neighbor_ifi ~ score_ifi[centers] + log1p(lib[centers]) + log1p(detected[centers]))
  nuisance_residual <- rep(NA_real_, n)
  nuisance_residual[centers] <- residuals(nuisance_fit)
  excess_ifi[centers] <- excess_ifi[centers]
  values <- data.frame(dataset = s$dataset, sample = s$sample, gsm = s$gsm,
                       barcode = colnames(counts), x_image = s$x, y_image = s$y,
                       library_size = lib, detected_genes = detected,
                       IFI27_normalized_expression = as.numeric(logdata["IFI27", ]),
                       IFI27_center_LOO_score = score_ifi,
                       IFI27_excess = excess_ifi,
                       mean_six_neighbor_LOO_IFNa = NA_real_,
                       nuisance_adjusted_neighbor_IFNa = nuisance_residual,
                       compact_center = seq_len(n) %in% centers,
                       max_six_neighbor_distance = graph$max6,
                       stringsAsFactors = FALSE)
  values$mean_six_neighbor_LOO_IFNa[centers] <- neighbor_ifi
  utils::write.csv(values, file.path(out_dir, paste0(s$dataset, "_", s$sample, "_spot_values.csv")), row.names = FALSE)
  utils::write.csv(adjusted, file.path(out_dir, paste0(s$dataset, "_", s$sample, "_all_Hallmark_adjusted.csv")), row.names = FALSE)
  utils::write.csv(simple, file.path(out_dir, paste0(s$dataset, "_", s$sample, "_all_Hallmark_simple.csv")), row.names = FALSE)
  ifi <- adjusted[adjusted$gene == "IFI27", , drop = FALSE]
  summary_rows[[si]] <- data.frame(dataset = s$dataset, sample = s$sample, gsm = s$gsm,
                                    n_spots = n, n_centers = length(centers),
                                    Hallmark_genes_tested = length(tested),
                                    low_excess_cluster_excluded = s$n_left_cluster_excluded,
                                    compact_distance_cutoff = cutoff,
                                    beta = ifi$beta, low95 = ifi$low95, high95 = ifi$high95,
                                    p_value = ifi$p_value,
                                    fdr_bh_within_sample = ifi$fdr_bh_within_sample)
  utils::write.csv(data.frame(dataset = s$dataset, sample = s$sample, gsm = s$gsm,
                              barcode = colnames(counts), array_x = if (s$dataset == "GSE186476") sle_xy_array[sle_keep, 1] else NA_real_,
                              array_y = if (s$dataset == "GSE186476") sle_xy_array[sle_keep, 2] else NA_real_,
                              x_image = s$x, y_image = s$y),
                   file.path(out_dir, paste0(s$dataset, "_", s$sample, "_map_coordinates.csv")), row.names = FALSE)
}

all_adjusted_df <- do.call(rbind, all_adjusted)
all_simple_df <- do.call(rbind, all_simple)
summary_df <- do.call(rbind, summary_rows)
utils::write.csv(all_adjusted_df, file.path(out_dir, "all_samples_all_Hallmark_adjusted.csv"), row.names = FALSE)
utils::write.csv(all_simple_df, file.path(out_dir, "all_samples_all_Hallmark_simple.csv"), row.names = FALSE)
utils::write.csv(summary_df, file.path(out_dir, "IFI27_excess_model_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "software_versions.txt"))
writeLines(c(
  paste0("SLE low-excess cluster rule active: ", !keep_cluster),
  paste0("SLE spots removed by that rule: ", sum(!sle_keep)),
  "The cluster threshold is exploratory and can be disabled with KEEP_SLE_LOW_EXCESS_CLUSTER=1.",
  "All eligible compact centers were used; centers are not restricted to a non-reciprocal set.",
  "Conventional spot-level regression P values do not account for spatial dependence or patient-level replication."
), file.path(out_dir, "analysis_notes.txt"))
print(summary_df)
cat("\nResults saved under the project results folder.\n")
