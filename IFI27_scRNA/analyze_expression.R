# Analyze normalized donor-by-cell-type expression and create plots and tables.
# Usage: Rscript analyze_expression.R [--expression-file PATH]
#        [--metadata-file PATH] [--genes-file PATH] [--output-dir PATH]

options(stringsAsFactors = FALSE, scipen = 4)

`%||%` <- function(x, y) if (is.null(x) || !length(x) || is.na(x) || !nzchar(x)) y else x

parse_args <- function(args) {
  out <- list()
  i <- 1L
  while (i <= length(args)) {
    if (!startsWith(args[i], "--") || i == length(args))
      stop("Arguments must be --name value pairs. Unexpected argument: ", args[i])
    out[[substring(args[i], 3L)]] <- args[i + 1L]
    i <- i + 2L
  }
  out
}

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L]
if (is.na(script_arg)) stop("Run this file with Rscript so its location can be resolved.")
SCRIPT_DIR <- normalizePath(dirname(sub("^--file=", "", script_arg)),
                            winslash = "/", mustWork = TRUE)
setwd(SCRIPT_DIR)
args <- parse_args(commandArgs(trailingOnly = TRUE))
OUT_DIR <- args[["output-dir"]] %||% file.path("results", "analysis")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

EXPR_FILE <- args[["expression-file"]] %||% file.path("results", "normalized",
  "donor_celltype_TMM_log2CPM.csv")
META_FILE <- args[["metadata-file"]] %||% file.path("results", "normalized",
  "donor_celltype_metadata.csv")
GENES_FILE <- args[["genes-file"]] %||% file.path("data", "Hallmark_IFN_alpha_genes.txt")
for (f in c(EXPR_FILE, META_FILE, GENES_FILE))
  if (!file.exists(f)) stop("Required input file not found: ", f)

CELL_TYPES <- c("B", "T4", "T8", "NK", "cM", "ncM", "cDC", "pDC")
CELL_LABELS <- c(B = "B", T4 = "CD4 T", T8 = "CD8 T", NK = "NK",
                 cM = "cM", ncM = "ncM", cDC = "cDC", pDC = "pDC")
DISEASES <- c("Healthy", "SLE")
ANCESTRIES <- c("EA", "Asian")
ANCESTRY_COLORS <- c(EA = "#7892B5", Asian = "#E58E78")
GREY <- "#818992"
GOLD <- "#D8A33B"
IFI27_RED <- "#C94F3D"

unquote <- function(x) sub('^"(.*)"$', "\\1", x)
read_hallmark_rows <- function(path, target_genes) {
  con <- file(path, open = "r", encoding = "UTF-8")
  on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L, warn = FALSE), ",", fixed = TRUE)[[1L]]
  sample_names <- unquote(header[-1L])
  out <- matrix(NA_real_, nrow = length(target_genes), ncol = length(sample_names),
                dimnames = list(target_genes, sample_names))
  found <- setNames(rep(FALSE, length(target_genes)), target_genes)
  repeat {
    line <- readLines(con, n = 1L, warn = FALSE)
    if (!length(line)) break
    fields <- strsplit(line, ",", fixed = TRUE)[[1L]]
    gene <- unquote(fields[1L])
    if (gene %in% target_genes) {
      if (length(fields) != length(sample_names) + 1L)
        stop("Unexpected number of expression values for gene ", gene)
      out[gene, ] <- suppressWarnings(as.numeric(unquote(fields[-1L])))
      found[gene] <- TRUE
      if (all(found)) break
    }
  }
  attr(out, "found_genes") <- names(found)[found]
  out
}

hallmark_genes <- unique(trimws(readLines(GENES_FILE, warn = FALSE)))
hallmark_genes <- hallmark_genes[nzchar(hallmark_genes)]
if (length(hallmark_genes) != 97L)
  warning("The supplied Hallmark gene file contains ", length(hallmark_genes),
          " entries (expected 97 for the current human set). Using it as supplied.")
requested_genes <- unique(c(hallmark_genes, "IFI27"))
expr <- read_hallmark_rows(EXPR_FILE, requested_genes)
measured_genes <- intersect(hallmark_genes,
                            rownames(expr)[rowSums(is.finite(expr)) > 0])
if (!"IFI27" %in% measured_genes) stop("IFI27 is not measured in the expression matrix.")
if (length(measured_genes) != 96L)
  warning("This matrix contains ", length(measured_genes),
          " measured Hallmark genes; expected 96 for the current analysis.")

meta_all <- read.csv(META_FILE, check.names = FALSE)
required_meta <- c("key", "cell_type", "donor", "ancestry", "disease", "sex")
if (!all(required_meta %in% names(meta_all)))
  stop("Metadata is missing: ", paste(setdiff(required_meta, names(meta_all)), collapse = ", "))
if (anyDuplicated(meta_all$key)) stop("Metadata contains duplicate donor-cell-type keys.")
if (anyNA(match(meta_all$key, colnames(expr))))
  stop("Some metadata keys are absent from the expression matrix columns.")
meta_all <- meta_all[meta_all$cell_type %in% CELL_TYPES & meta_all$disease %in% DISEASES &
                       !is.na(meta_all$sex) & !is.na(meta_all$donor), , drop = FALSE]
meta_all$sex <- factor(meta_all$sex)
meta_all$cell_type <- factor(meta_all$cell_type, levels = CELL_TYPES)
meta_all$disease <- factor(meta_all$disease, levels = DISEASES)
meta <- meta_all[meta_all$ancestry %in% ANCESTRIES, , drop = FALSE]
meta$ancestry <- factor(meta$ancestry, levels = ANCESTRIES)
meta$sex <- factor(meta$sex)
meta$cell_type <- factor(meta$cell_type, levels = CELL_TYPES)
meta$disease <- factor(meta$disease, levels = DISEASES)

z_by_gene <- function(x) {
  mu <- rowMeans(x)
  s <- apply(x, 1L, sd)
  keep <- is.finite(s) & s > 0 & apply(x, 1L, function(v) all(is.finite(v)))
  if (!any(keep)) return(matrix(numeric(), nrow = 0L, ncol = ncol(x),
                                dimnames = list(character(), colnames(x))))
  sweep(sweep(x[keep, , drop = FALSE], 1L, mu[keep], "-"), 1L, s[keep], "/")
}

fit_ancestry <- function(y, d, standardize = FALSE) {
  # Restrict the analysis population before computing N. Factoring an
  # unrecognized ancestry to NA and letting lm() omit it would otherwise make
  # the reported N larger than the number of observations actually analyzed.
  ok <- is.finite(y) & d$ancestry %in% ANCESTRIES & !is.na(d$sex)
  d <- d[ok, , drop = FALSE]
  y <- y[ok]
  d$ancestry <- droplevels(factor(d$ancestry, levels = ANCESTRIES))
  d$sex <- droplevels(factor(d$sex))
  if (nrow(d) < 6L || nlevels(d$ancestry) < 2L) return(NULL)
  if (standardize) {
    sy <- sd(y)
    if (!is.finite(sy) || sy == 0) return(NULL)
    y <- (y - mean(y)) / sy
  }
  d$y <- y
  fit <- tryCatch(lm(if (nlevels(d$sex) > 1L) y ~ ancestry + sex else y ~ ancestry,
                     data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  co <- coef(summary(fit))
  term <- grep("^ancestry", rownames(co), value = TRUE)[1L]
  if (is.na(term)) return(NULL)
  c(beta = unname(co[term, "Estimate"]), SE = unname(co[term, "Std. Error"]),
    p = unname(co[term, "Pr(>|t|)" ]), N = nrow(d),
    N_EA = sum(d$ancestry == "EA"), N_Asian = sum(d$ancestry == "Asian"))
}

format_p <- function(p) {
  if (!length(p) || !is.finite(p)) return("NA")
  if (p < 0.001) "p < 0.001" else paste0("p = ", sprintf("%.3f", p))
}

# Calculate donor-level PC1 separately for each cell type. The PCA uses all
# available samples in this metadata set; IFI27 is excluded to avoid circularity.
pc1_scores <- list()
for (cell in CELL_TYPES) {
  d <- meta_all[meta_all$cell_type == cell, , drop = FALSE]
  cols <- match(d$key, colnames(expr))
  genes <- setdiff(intersect(measured_genes, rownames(expr)), "IFI27")
  x <- expr[genes, cols, drop = FALSE]
  gene_sd <- apply(x, 1L, sd)
  keep <- is.finite(gene_sd) & gene_sd > 0 & apply(x, 1L, function(v) all(is.finite(v)))
  x <- x[keep, , drop = FALSE]
  if (nrow(x) < 2L || ncol(x) < 6L) next
  pc <- prcomp(t(x), center = TRUE, scale. = TRUE)
  score <- pc$x[, 1L]
  orient <- sign(suppressWarnings(cor(score, colMeans(x))))
  if (!is.finite(orient) || orient == 0) orient <- 1
  score <- score * orient
  pc1_scores[[cell]] <- data.frame(
    key = d$key, donor = d$donor, cell_type = cell,
    disease = as.character(d$disease), ancestry = as.character(d$ancestry),
    sex = as.character(d$sex), PC1 = as.numeric(score),
    PC1_variance_explained = summary(pc)$importance[2L, 1L],
    PC1_genes = nrow(x), stringsAsFactors = FALSE)
}
PC1 <- do.call(rbind, pc1_scores)
if (is.null(PC1) || !nrow(PC1)) stop("Could not calculate PC1 for any cell type.")

pc1_stats <- list()
for (disease in DISEASES) for (cell in CELL_TYPES) {
  d <- PC1[PC1$disease == disease & PC1$cell_type == cell, , drop = FALSE]
  f <- fit_ancestry(d$PC1, d, standardize = TRUE)
  if (!is.null(f)) pc1_stats[[length(pc1_stats) + 1L]] <- data.frame(
    cell_type = cell, disease = disease, beta_standardized = f["beta"],
    SE = f["SE"], p = f["p"], N = f["N"], N_EA = f["N_EA"], N_Asian = f["N_Asian"])
}
PC1_STATS <- do.call(rbind, pc1_stats)
write.csv(PC1, file.path(OUT_DIR, "ifn_pc1_sample_scores.csv"), row.names = FALSE)
write.csv(PC1_STATS, file.path(OUT_DIR, "ifn_pc1_ancestry_stats.csv"), row.names = FALSE)

# IFI27 excess: cell-type gene Z-scores are calculated across eligible EA and
# Asian donors. For each disease, the common reference is pooled EA + Asian:
# IFI27 expression ~ IFI27-excluded Hallmark LOO score. Residuals are compared
# between ancestries with sex adjustment.
excess_samples <- list()
excess_stats <- list()
gene_rank <- list()
for (cell in CELL_TYPES) {
  d_all <- meta[meta$cell_type == cell, , drop = FALSE]
  cols_all <- match(d_all$key, colnames(expr))
  x_all <- expr[measured_genes, cols_all, drop = FALSE]
  z_all <- z_by_gene(x_all)
  if (!"IFI27" %in% rownames(z_all)) stop("IFI27 Z-score unavailable for ", cell)

  # IFI27-specific leave-one-out score.
  ifn_loo <- colMeans(z_all[setdiff(rownames(z_all), "IFI27"), , drop = FALSE])
  for (disease in DISEASES) {
    ii <- which(d_all$disease == disease)
    d <- d_all[ii, , drop = FALSE]
    raw <- as.numeric(x_all["IFI27", ii])
    ref <- lm(raw ~ ifn_loo[ii])
    residual <- as.numeric(residuals(ref))
    excess_samples[[length(excess_samples) + 1L]] <- data.frame(
      key = d$key, donor = d$donor, cell_type = cell, disease = disease,
      ancestry = as.character(d$ancestry), sex = as.character(d$sex),
      IFI27_log2CPM = raw, IFI27_LOO_ISG_score = ifn_loo[ii],
      IFI27_excess = residual, stringsAsFactors = FALSE)
  }

  # Each target gene is regressed against its own LOO score in pooled
  # healthy EA + Asian donors, then residual ancestry effects are sex-adjusted.
  h <- which(d_all$disease == "Healthy")
  dh <- d_all[h, , drop = FALSE]
  for (gene in intersect(measured_genes, rownames(z_all))) {
    loo_genes <- setdiff(rownames(z_all), gene)
    if (length(loo_genes) < 2L) next
    score <- colMeans(z_all[loo_genes, , drop = FALSE])
    ref <- lm(as.numeric(x_all[gene, h]) ~ score[h])
    residual <- as.numeric(residuals(ref))
    f <- fit_ancestry(residual, dh, standardize = FALSE)
    if (is.null(f)) next
    gene_rank[[length(gene_rank) + 1L]] <- data.frame(
      cell_type = cell, gene = gene, beta_excess_log2 = f["beta"],
      SE = f["SE"], p = f["p"], N = f["N"], N_EA = f["N_EA"],
      N_Asian = f["N_Asian"], excess_FC_ratio = 2^f["beta"],
      abs_excess_effect_gt_1 = abs(f["beta"]) > 1,
      stringsAsFactors = FALSE)
  }
}
EXCESS <- do.call(rbind, excess_samples)
RANK <- do.call(rbind, gene_rank)
if (is.null(EXCESS) || is.null(RANK)) stop("Failed to calculate excess outcomes.")
EXCESS_STATS <- do.call(rbind, lapply(split(EXCESS, interaction(EXCESS$cell_type,
  EXCESS$disease, drop = TRUE)), function(d) {
    f <- fit_ancestry(d$IFI27_excess, d, standardize = TRUE)
    if (is.null(f)) return(NULL)
    data.frame(cell_type = as.character(d$cell_type[1L]),
      disease = as.character(d$disease[1L]), beta_standardized = f["beta"],
      SE = f["SE"], p = f["p"], N = f["N"], N_EA = f["N_EA"], N_Asian = f["N_Asian"])
  }))
RANK$FDR <- ave(RANK$p, RANK$cell_type, FUN = function(p) p.adjust(p, method = "BH"))
write.csv(EXCESS, file.path(OUT_DIR, "ifi27_excess_sample_data.csv"), row.names = FALSE)
write.csv(EXCESS_STATS, file.path(OUT_DIR, "ifi27_excess_ancestry_stats.csv"), row.names = FALSE)
write.csv(RANK, file.path(OUT_DIR, "healthy_hallmark_excess_rank.csv"), row.names = FALSE)

draw_violin_plot <- function(dat, value_col, stats, plot_title, subtitle, file_stem) {
  render <- function() {
    par(mfrow = c(2, 8), mar = c(2.7, 2.8, 2.0, 0.35),
        oma = c(2.2, 3.1, 2.1, 0.3), xaxs = "i", yaxs = "i",
        family = "sans", cex = 0.82)
    for (row in seq_along(DISEASES)) {
      disease <- DISEASES[row]
      for (j in seq_along(CELL_TYPES)) {
        cell <- CELL_TYPES[j]
        d <- dat[dat$cell_type == cell & dat$disease == disease, , drop = FALSE]
        y <- d[[value_col]]
        if (!length(y)) { plot.new(); next }
        yr <- range(y, finite = TRUE)
        span <- max(diff(yr), 0.5)
        ylim <- c(yr[1L] - 0.12 * span, yr[2L] + 0.35 * span)
        plot(NA, xlim = c(0.48, 2.52), ylim = ylim, xaxt = "n",
             yaxt = if (j == 1L) "s" else "n", xlab = "", ylab = "",
             bty = "l", cex.axis = 0.72, cex.lab = 0.82, mgp = c(1.45, 0.35, 0))
        axis(1, at = 1:2, labels = c("EA", "Asian"), cex.axis = 0.66, tcl = -0.15)
        for (a in 1:2) {
          vals <- y[d$ancestry == ANCESTRIES[a]]
          vals <- vals[is.finite(vals)]
          if (length(vals) >= 2L && length(unique(vals)) > 1L) {
            den <- density(vals, n = 128)
            half <- 0.31 * den$y / max(den$y)
            polygon(c(a - half, rev(a + half)), c(den$x, rev(den$x)),
                    col = adjustcolor(ANCESTRY_COLORS[a], alpha.f = 0.68), border = NA)
          }
          if (length(vals)) {
            q <- quantile(vals, c(.25, .5, .75), names = FALSE)
            segments(a, min(vals), a, max(vals), col = "#49515A", lwd = 0.55)
            rect(a - .055, q[1L], a + .055, q[3L], col = "white",
                 border = "#49515A", lwd = 0.55)
            segments(a - .055, q[2L], a + .055, q[2L], col = "#252A30", lwd = 0.9)
            set.seed(700 + a + j + row)
            points(a + runif(length(vals), -.025, .025), vals, pch = 16,
                   cex = 0.18, col = adjustcolor("#30343A", alpha.f = 0.22))
          }
        }
        st <- stats[stats$cell_type == cell & stats$disease == disease, , drop = FALSE]
        if (nrow(st)) text(1.5, ylim[2L] - 0.13 * span,
                           format_p(st$p[1L]), cex = 0.72, font = 2)
        if (row == 1L) mtext(CELL_LABELS[[cell]], side = 3, line = 0.40,
                             cex = 0.78, font = 2)
        if (j == 1L) mtext(disease, side = 2, line = 1.35, las = 0,
                           cex = 0.72, font = 2)
      }
    }
    mtext(plot_title, side = 3, outer = TRUE, line = 0.60, adj = 0,
          cex = 0.95, font = 2)
    mtext(subtitle, side = 1, outer = TRUE, line = 0.75, cex = 0.70)
  }
  pdf(file.path(OUT_DIR, paste0(file_stem, ".pdf")), width = 13.2, height = 3.65,
      useDingbats = FALSE, family = "Helvetica")
  render(); dev.off()
  png(file.path(OUT_DIR, paste0(file_stem, ".png")), width = 3960, height = 1095,
      res = 300, type = "cairo")
  render(); dev.off()
}

draw_rank_plot <- function(dat, file_stem) {
  render <- function() {
    par(mfrow = c(2, 4), mar = c(3.2, 3.2, 2.1, 0.45),
        oma = c(2.35, 2.35, 2.4, 0.3), xaxs = "i", yaxs = "r",
        family = "sans", cex = 0.88)
    for (cell in CELL_TYPES) {
      d <- dat[dat$cell_type == cell, , drop = FALSE]
      d <- d[order(d$beta_excess_log2), , drop = FALSE]
      d$rank <- seq_len(nrow(d))
      lo <- d$beta_excess_log2 - 1.96 * d$SE
      hi <- d$beta_excess_log2 + 1.96 * d$SE
      lim <- range(c(lo, hi, 0), finite = TRUE)
      pad <- max(diff(lim), 0.5) * 0.10
      plot(NA, xlim = c(1, nrow(d)), ylim = lim + c(-pad, pad), xaxt = "n",
           xlab = "Rank (Asian - EA excess effect)", ylab = if (cell %in% c("B", "cM"))
             "Asian - EA excess (log2)" else "", bty = "l", cex.axis = 0.75,
           cex.lab = 0.80, mgp = c(1.7, 0.45, 0))
      axis(1, at = c(1, 48, nrow(d)), labels = c("1", "48", as.character(nrow(d))),
           cex.axis = 0.72, tcl = -0.18)
      abline(h = 0, lty = 2, lwd = 0.6, col = "#9299A1")
      segments(d$rank, lo, d$rank, hi, col = adjustcolor(GREY, alpha.f = 0.27), lwd = 0.45)
      gold <- d$abs_excess_effect_gt_1 & d$gene != "IFI27"
      ordinary <- !gold & d$gene != "IFI27"
      points(d$rank[ordinary], d$beta_excess_log2[ordinary], pch = 16,
             cex = 0.48, col = adjustcolor(GREY, alpha.f = 0.70))
      points(d$rank[gold], d$beta_excess_log2[gold], pch = 24, cex = 0.78,
             bg = GOLD, col = "#8A621F", lwd = 0.55)
      ii <- which(d$gene == "IFI27")
      if (length(ii)) {
        points(d$rank[ii], d$beta_excess_log2[ii], pch = 23, cex = 1.1,
               bg = IFI27_RED, col = "#75271F", lwd = 0.75)
        label_y <- d$beta_excess_log2[ii] + ifelse(d$beta_excess_log2[ii] >= 0, 0.10, -0.13) * diff(par("usr")[3:4])
        text(d$rank[ii], label_y, "IFI27", pos = ifelse(d$beta_excess_log2[ii] >= 0, 3, 1),
             cex = 0.68, col = "#A33C30", font = 2, xpd = NA)
      }
      mtext(CELL_LABELS[[cell]], side = 3, line = 0.36, cex = 0.85, font = 2)
    }
    mtext("Healthy donors | Hallmark IFN-alpha gene excess", side = 3, outer = TRUE,
          line = 1.15, adj = 0, cex = 0.98, font = 2)
    mtext("Gold: |excess effect| > 1; red diamond: IFI27; bars: 95% CI; excess = observed minus pooled-reference expected expression",
          side = 1, outer = TRUE, line = 0.90, cex = 0.71)
  }
  pdf(file.path(OUT_DIR, paste0(file_stem, ".pdf")), width = 12.6, height = 7.0,
      useDingbats = FALSE, family = "Helvetica")
  render(); dev.off()
  png(file.path(OUT_DIR, paste0(file_stem, ".png")), width = 3780, height = 2100,
      res = 300, type = "cairo")
  render(); dev.off()
}

draw_violin_plot(PC1, "PC1", PC1_STATS,
  "Cell-type-specific Hallmark IFN-alpha activity",
  "PC1 from 95 IFI27-excluded Hallmark genes; p values are sex-adjusted Asian-versus-EA tests",
  "ifn_pc1_by_ancestry")
draw_violin_plot(EXCESS, "IFI27_excess", EXCESS_STATS,
  "IFI27 excess relative to the LOO ISG program",
  "Disease- and cell-type-specific pooled EA + Asian reference; p values are sex-adjusted",
  "ifi27_excess_by_ancestry")
draw_rank_plot(RANK, "healthy_hallmark_excess_rank")

write.csv(data.frame(
  item = c("MSigDB Hallmark IFN-alpha response genes in supplied list",
           "Genes measured in expression matrix", "Genes used for PC1",
           "Cell types", "PC1 input expression", "Expression matrix"),
  value = c(length(hallmark_genes), length(measured_genes),
            length(setdiff(measured_genes, "IFI27")), length(CELL_TYPES),
            "TMM-normalized log2CPM; per-gene centered and scaled for PCA",
            EXPR_FILE)),
  file.path(OUT_DIR, "input_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "session_info.txt"))
writeLines(c(
  "Analysis completed successfully.",
  paste("R:", R.version.string),
  paste("Hallmark genes present:", length(measured_genes), "of", length(hallmark_genes)),
  paste("PC1 genes (IFI27 excluded):", length(setdiff(measured_genes, "IFI27"))),
  paste("PC1 ancestry tests:", nrow(PC1_STATS)),
  paste("IFI27 excess ancestry tests:", nrow(EXCESS_STATS)),
  paste("Gene-wise excess estimates:", nrow(RANK)),
  paste("Output directory:", OUT_DIR)),
  file.path(OUT_DIR, "analysis_summary.txt"))
message("Plots and result tables saved to: ", OUT_DIR)
