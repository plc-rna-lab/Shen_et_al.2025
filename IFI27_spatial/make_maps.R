args <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", args[grepl("^--file=", args)][1])
project <- normalizePath(file.path(dirname(script_arg), ".."), winslash = "/", mustWork = TRUE)
.libPaths(c(file.path(project, "r_packages"), .libPaths()))
run_name <- Sys.getenv("SPATIAL_RUN_NAME", "analysis")
in_dir <- file.path(project, "results", run_name)
out_dir <- file.path(in_dir, "maps_previous_parameters")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
need <- c("png")
absent <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(absent)) stop("Missing packages; run scripts/install_dependencies.R: ", paste(absent, collapse = ", "))

if (!dir.exists(in_dir)) stop("Analysis results are missing. Run scripts/run_analysis.R first.")
if (!requireNamespace("grid", quietly = TRUE)) stop("The base R grid package is required.")

W <- 1000
H <- 1100
BW <- 420
BH <- 390
SPOT_DIAMETER_FACTOR <- 0.82
LOW <- "#F7F4EA"
CORAL <- "#F26B38"
CYAN <- "#00B8D4"
CHARCOAL <- "#34363A"
INK <- "#1F2937"
MUTED <- "#5F6B78"

read_gzip_png <- function(path) {
  if (!file.exists(path)) stop("Missing image input: ", path)
  con <- gzfile(path, open = "rb")
  on.exit(close(con), add = TRUE)
  bytes <- readBin(con, what = "raw", n = 2e9)
  tmp <- tempfile(fileext = ".png", tmpdir = out_dir)
  on.exit(unlink(tmp), add = TRUE)
  writeBin(bytes, tmp)
  png::readPNG(tmp)
}

nearest_distances <- function(x, y) {
  xy <- cbind(as.numeric(x), as.numeric(y))
  keep <- complete.cases(xy)
  if (sum(keep) < 2L) stop("At least two valid tissue coordinates are required.")
  d <- as.matrix(stats::dist(xy[keep, , drop = FALSE]))
  diag(d) <- Inf
  result <- rep(NA_real_, nrow(xy))
  result[keep] <- apply(d, 1L, min)
  result
}

read_sample <- function(dataset, sample) {
  prefix <- paste(dataset, sample, sep = "_")
  values <- read.csv(file.path(in_dir, paste0(prefix, "_spot_values.csv")),
                     stringsAsFactors = FALSE, check.names = FALSE)
  coord <- read.csv(file.path(in_dir, paste0(prefix, "_map_coordinates.csv")),
                    stringsAsFactors = FALSE, check.names = FALSE)
  idx <- match(values$barcode, coord$barcode)
  if (anyNA(idx)) stop("Some spots lack map coordinates for ", prefix)
  values$x_image <- coord$x_image[idx]
  values$y_image <- coord$y_image[idx]
  values$compact_center <- as.logical(values$compact_center)
  if (anyNA(values$compact_center)) stop("Could not parse compact-center flags for ", prefix)

  if (dataset == "GSE186476") {
    image_path <- file.path(project, "data", "GSE186476", "GSM6021876_lupus-spatial_tissue_image.png.gz")
    image <- read_gzip_png(image_path)
    full_coord <- read.csv(file.path(in_dir, "SLE_registered_coordinates.csv"),
                           stringsAsFactors = FALSE, check.names = FALSE)
    # This is the all-barcode affine registration used by the earlier
    # corrected SLE figure. It is used only for display; neighbor graphs and
    # regression values remain those calculated in run_analysis.R.
    layout_path <- file.path(project, "data", "GSE186476", "tissue_positions_list.csv")
    layout <- read.csv(layout_path, header = FALSE,
                       col.names = c("barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"),
                       stringsAsFactors = FALSE)
    layout_idx <- match(full_coord$barcode, layout$barcode)
    if (anyNA(layout_idx)) stop("The SLE barcode layout is incomplete for map registration.")
    can_x <- as.numeric(layout$array_col[layout_idx]) / 2
    can_y <- as.numeric(layout$array_row[layout_idx]) * sqrt(3) / 2
    full_coord$image_x <- 252.235071753966622 + 0.067274396484530 * can_x + 22.554674425894760 * can_y
    full_coord$image_y <- 1745.088994411694785 - 22.554674425894774 * can_x + 0.067274396484527 * can_y
    value_layout_idx <- match(values$barcode, layout$barcode)
    if (anyNA(value_layout_idx)) stop("Some retained SLE spots lack canonical array coordinates.")
    value_can_x <- as.numeric(layout$array_col[value_layout_idx]) / 2
    value_can_y <- as.numeric(layout$array_row[value_layout_idx]) * sqrt(3) / 2
    values$x_image <- 252.235071753966622 + 0.067274396484530 * value_can_x + 22.554674425894760 * value_can_y
    values$y_image <- 1745.088994411694785 - 22.554674425894774 * value_can_x + 0.067274396484527 * value_can_y
    crop_x <- full_coord$image_x
    crop_y <- full_coord$image_y
    crop_pad_multiplier <- 2.2
  } else {
    stem <- paste0("GSM976774", as.integer(sub("P", "", sample, fixed = TRUE)), "_", sample)
    image_path <- file.path(project, "data", "GSE333529", "raw", paste0(stem, "_tissue_hires_image.png.gz"))
    image <- read_gzip_png(image_path)
    crop_x <- values$x_image
    crop_y <- values$y_image
    crop_pad_multiplier <- 1.8
  }

  dims <- dim(image)
  image_h <- dims[1]
  image_w <- dims[2]
  spacing <- nearest_distances(crop_x, crop_y)
  median_nearest <- stats::median(spacing[is.finite(spacing) & spacing > 0])
  if (!is.finite(median_nearest) || median_nearest <= 0) stop("Could not determine spot spacing for ", prefix)
  pad <- crop_pad_multiplier * median_nearest
  x0 <- max(0, floor(min(crop_x, na.rm = TRUE) - pad))
  x1 <- min(image_w, ceiling(max(crop_x, na.rm = TRUE) + pad))
  y0 <- max(0, floor(min(crop_y, na.rm = TRUE) - pad))
  y1 <- min(image_h, ceiling(max(crop_y, na.rm = TRUE) + pad))
  if (x1 <= x0 || y1 <= y0) stop("Invalid image crop for ", prefix)
  if (length(dims) == 2L) {
    crop <- image[(y0 + 1L):y1, (x0 + 1L):x1, drop = FALSE]
  } else {
    crop <- image[(y0 + 1L):y1, (x0 + 1L):x1, , drop = FALSE]
  }
  values$median_nearest <- median_nearest
  values$crop_x0 <- x0
  values$crop_y0 <- y0
  list(prefix = prefix, values = values, crop = as.raster(crop),
       crop_w = x1 - x0, crop_h = y1 - y0,
       crop_x0 = x0, crop_y0 = y0, median_nearest = median_nearest)
}

blend_rgb <- function(a, b, t) {
  t <- pmax(0, pmin(1, as.numeric(t)))
  ca <- grDevices::col2rgb(a)[, 1]
  cb <- grDevices::col2rgb(b)[, 1]
  out <- vapply(t, function(z) round(ca * (1 - z) + cb * z), numeric(3))
  grDevices::rgb(out[1, ], out[2, ], out[3, ], maxColorValue = 255)
}

bivariate_rgb <- function(x, y) {
  x <- pmax(0, pmin(1, as.numeric(x)))
  y <- pmax(0, pmin(1, as.numeric(y)))
  corners <- grDevices::col2rgb(c(LOW, CORAL, CYAN, CHARCOAL))
  out <- vapply(seq_along(x), function(i) {
    weights <- c((1 - x[i]) * (1 - y[i]), x[i] * (1 - y[i]),
                 (1 - x[i]) * y[i], x[i] * y[i])
    round(as.numeric(corners %*% weights))
  }, numeric(3))
  grDevices::rgb(out[1, ], out[2, ], out[3, ], maxColorValue = 255)
}

scaled <- function(x, limits) pmax(0, pmin(1, (x - limits[1]) / diff(limits)))

grid_text_pt <- function(label, x, y, size, colour = INK, bold = FALSE, just = "centre") {
  grid::grid.text(label, x = grid::unit(x, "native"), y = grid::unit(y, "native"),
                  gp = grid::gpar(fontfamily = "sans", fontsize = size,
                                  fontface = if (bold) "bold" else "plain", col = colour),
                  just = just)
}

draw_spot_circle <- function(x, y, radius, fill = NA, border, lwd) {
  grid::grid.circle(x = grid::unit(x, "native"), y = grid::unit(y, "native"),
                    r = grid::unit(radius, "pt"),
                    gp = grid::gpar(fill = fill, col = border, lwd = lwd))
}

draw_map <- function(sample_data, px, py, mode, limits_x, limits_y, stats) {
  d <- sample_data$values
  # Match the earlier hybrid-PDF page geometry and centered image fit.
  grid::grid.roundrect(x = grid::unit(px + BW / 2, "native"),
                       y = grid::unit(py + (BH + 30) / 2, "native"),
                       width = grid::unit(BW + 12, "pt"),
                       height = grid::unit(BH + 38, "pt"),
                       r = grid::unit(7, "pt"),
                       gp = grid::gpar(fill = "#FFFFFF", col = NA))
  title <- switch(mode,
    he = "Matched H&E",
    ifi27 = "IFI27 excess",
    neighbor = "Adjusted six-neighbor IFN-alpha",
    overlap = sprintf("Bivariate overlap   beta=%.3f; p=%.2e; FDR=%.2e",
                      stats$beta, stats$p_value, stats$fdr_bh_within_sample))
  grid_text_pt(title, px + BW / 2, py + BH + 17,
               if (mode == "overlap") 9 else 10, bold = TRUE)

  imscale <- min(BW / sample_data$crop_w, BH / sample_data$crop_h)
  iw <- sample_data$crop_w * imscale
  ih <- sample_data$crop_h * imscale
  ox <- px + (BW - iw) / 2
  oy <- py + (BH - ih) / 2
  grid::grid.raster(sample_data$crop,
                    x = grid::unit(ox + iw / 2, "native"),
                    y = grid::unit(oy + ih / 2, "native"),
                    width = grid::unit(iw, "pt"), height = grid::unit(ih, "pt"),
                    interpolate = TRUE)
  if (mode == "he") return(invisible(NULL))

  center <- d$compact_center & is.finite(d$x_image) & is.finite(d$y_image)
  xpt <- ox + (d$x_image - sample_data$crop_x0) * imscale
  ypt <- oy + ih - (d$y_image - sample_data$crop_y0) * imscale
  diameter <- max(7, sample_data$median_nearest * imscale * SPOT_DIAMETER_FACTOR)
  radius <- diameter / 2
  other <- !center & is.finite(xpt) & is.finite(ypt)
  if (any(other)) {
    for (i in which(other)) {
      draw_spot_circle(xpt[i], ypt[i], radius, fill = NA,
                       border = grDevices::rgb(.72, .75, .78, alpha = .55), lwd = .25)
    }
  }
  ci <- which(center)
  xv <- scaled(d$IFI27_excess[ci], limits_x)
  yv <- scaled(d$nuisance_adjusted_neighbor_IFNa[ci], limits_y)
  cols <- switch(mode,
    ifi27 = blend_rgb(LOW, CORAL, xv),
    neighbor = blend_rgb(LOW, CYAN, yv),
    overlap = bivariate_rgb(xv, yv))
  for (j in seq_along(ci)) {
    i <- ci[j]
    draw_spot_circle(xpt[i], ypt[i], radius, fill = cols[j],
                     border = grDevices::rgb(1, 1, 1, alpha = .75), lwd = .22)
  }
}

draw_legend <- function(x, y, width, label, limits, start, finish) {
  grid_text_pt(label, x, y + 12, 7, bold = TRUE, just = "left")
  n <- 80L
  cols <- blend_rgb(start, finish, (seq_len(n) - .5) / n)
  for (k in seq_len(n)) {
    x0 <- x + width * (k - 1) / n
    grid::grid.rect(x = grid::unit(x0 + width / (2 * n), "native"),
                    y = grid::unit(y + 3.5, "native"),
                    width = grid::unit(width / n + .2, "pt"), height = grid::unit(7, "pt"),
                    gp = grid::gpar(fill = cols[k], col = NA))
  }
  grid_text_pt(sprintf("%.2f  low", limits[1]), x, y - 2, 6, MUTED, just = "left")
  grid_text_pt(sprintf("%.2f  high", limits[2]), x + width, y - 2, 6, MUTED, just = "right")
}

render_page <- function(path, sample_data, limits_x, limits_y, stats, device = c("pdf", "png")) {
  device <- match.arg(device)
  if (device == "pdf") {
    grDevices::cairo_pdf(path, width = W / 72, height = H / 72, onefile = TRUE)
  } else {
    grDevices::png(path, width = 3000, height = 3300, res = 216, type = "cairo", bg = "white")
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(xscale = c(0, W), yscale = c(0, H), clip = "off"))
  grid::grid.rect(gp = grid::gpar(fill = "#FFFFFF", col = NA))
  specimen <- switch(sample_data$prefix,
    GSE186476_SLE = "GSE186476 - SLE skin",
    GSE333529_P1 = "GSE333529 - P1 lupus-nephritis kidney",
    GSE333529_P2 = "GSE333529 - P2 lupus-nephritis kidney",
    GSE333529_P3 = "GSE333529 - P3 lupus-nephritis kidney",
    GSE333529_P4 = "GSE333529 - P4 lupus-nephritis kidney")
  header <- paste(specimen, "- IFI27 excess")
  grid_text_pt(header, W / 2, H - 28, 18, bold = TRUE)
  boxes <- list(c(55, 575), c(525, 575), c(55, 110), c(525, 110))
  modes <- c("he", "ifi27", "neighbor", "overlap")
  for (k in seq_along(modes)) {
    draw_map(sample_data, boxes[[k]][1], boxes[[k]][2], modes[k], limits_x, limits_y, stats)
  }
  draw_legend(78, 72, 360, "IFI27 excess", limits_x, LOW, CORAL)
  draw_legend(562, 72, 360, "Adjusted neighbor IFN-alpha", limits_y, LOW, CYAN)
  grid_text_pt("Both low: neutral  |  IFI27 high: coral  |  Neighbor IFN high: cyan  |  Both high: charcoal",
               W / 2, 38, 6, MUTED)
  grid_text_pt("H&E is the raster source image; spot markers, labels, legends, and statistics are vector objects.",
               W / 2, 25, 6, MUTED)
  grid::popViewport()
  invisible(NULL)
}

samples <- lapply(list(c("GSE186476", "SLE"),
                       c("GSE333529", "P1"), c("GSE333529", "P2"),
                       c("GSE333529", "P3"), c("GSE333529", "P4")),
                  function(z) read_sample(z[1], z[2]))
all_x <- unlist(lapply(samples, function(s) s$values$IFI27_excess[s$values$compact_center]))
all_y <- unlist(lapply(samples, function(s) s$values$nuisance_adjusted_neighbor_IFNa[s$values$compact_center]))
limits_x <- as.numeric(stats::quantile(all_x[is.finite(all_x)], c(.02, .98), names = FALSE))
limits_y <- as.numeric(stats::quantile(all_y[is.finite(all_y)], c(.02, .98), names = FALSE))
summary <- read.csv(file.path(in_dir, "IFI27_excess_model_summary.csv"), stringsAsFactors = FALSE)

qc <- vector("list", length(samples))
for (j in seq_along(samples)) {
  s <- samples[[j]]
  keys <- if (s$prefix == "GSE186476_SLE") c("GSE186476", "SLE") else c("GSE333529", sub("GSE333529_", "", s$prefix, fixed = TRUE))
  stat <- summary[summary$dataset == keys[1] & summary$sample == keys[2], , drop = FALSE]
  if (nrow(stat) != 1L) stop("Expected one IFI27 summary record for ", s$prefix)
  pdf_file <- file.path(out_dir, paste0(s$prefix, "_IFI27_excess_four_panel_vector.pdf"))
  png_file <- file.path(out_dir, paste0(s$prefix, "_IFI27_excess_four_panel.png"))
  render_page(pdf_file, s, limits_x, limits_y, stat[1, ], "pdf")
  render_page(png_file, s, limits_x, limits_y, stat[1, ], "png")
  qc[[j]] <- data.frame(sample = s$prefix, compact_centers = sum(s$values$compact_center),
                        median_nearest_distance_px = s$median_nearest,
                        spot_diameter_factor = SPOT_DIAMETER_FACTOR,
                        IFI27_q02 = limits_x[1], IFI27_q98 = limits_x[2],
                        neighbor_IFN_q02 = limits_y[1], neighbor_IFN_q98 = limits_y[2],
                        color_IFI27_low = LOW, color_IFI27_high = CORAL,
                        color_neighbor_low = LOW, color_neighbor_high = CYAN,
                        color_both_high = CHARCOAL,
                        SLE_display_registration = if (s$prefix == "GSE186476_SLE") "validated all-barcode affine mapping to official H&E" else NA_character_,
                        stringsAsFactors = FALSE)
  message("Saved previous-parameter maps for ", s$prefix)
}
utils::write.csv(do.call(rbind, qc), file.path(out_dir, "map_render_parameters.csv"), row.names = FALSE)
writeLines(c(
  "Map-only rendering parameters ported from the earlier corrected hybrid vector-PDF workflow.",
  "Shared color limits: 2nd-98th percentiles pooled across all five samples.",
  "Single-variable ramps use linear RGB blending from #F7F4EA to #F26B38 (IFI27 excess) and #F7F4EA to #00B8D4 (neighbor IFN-alpha).",
  "Bivariate colors use bilinear RGB blending across both-low #F7F4EA, IFI27-high-only #F26B38, neighbor-high-only #00B8D4, and both-high #34363A.",
  "Spot diameter is 0.82 times median nearest-neighbor spacing, with a 7-point minimum in PDF output. Compact centers are filled with white outlines; other retained spots are faint outline circles.",
  "Images are cropped around tissue coordinates with 2.2 median-neighbor spacings of padding for the SLE skin image and 1.8 for lupus-nephritis images.",
  "SLE display coordinates use the previously validated affine mapping from canonical array positions to the official GSM6021876 H&E. This display-only registration does not alter the analysis neighbor graph or model.",
  "Panel letters were omitted. Analysis values, samples, spot selection, and regression models are unchanged."
), file.path(out_dir, "map_render_parameters.txt"))
cat("Maps written under ", out_dir, "\n", sep = "")
