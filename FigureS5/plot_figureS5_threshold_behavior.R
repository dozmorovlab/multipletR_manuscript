# ============================================================
# plot_figureS5_threshold_behavior.R
# Supplementary Figure S5: threshold-expansion behavior for VCU-BC-037.
# A 3x3 grid: rows T1 / T2 / T3, columns % Overlap / Mode Difference /
# Bimodality (-log10 p). Each panel traces the metric at every step as that
# threshold sweeps (the other two held at their initial values), with the
# 10X and Scrublet reference lines, the p = 0.05 bimodality line, the first
# bimodal step, and the algorithm's stop value.
#
# Plot-only in spirit: it reproduces the descriptive per-step sweep from the
# stored per-barcode data. It does NOT run the detection/stopping algorithm,
# the stop lines are read from the stored final thresholds (TableS7).
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this file and
#             click Source; or Rscript FigureS5/plot_figureS5_threshold_behavior.R
#
# Inputs
#   FigureS2/data/VCU-BC-037_GRCm39_barcode_reads_and_calls.csv   per-barcode reads, 10x call, scrublet_pred
#   SupplementaryTables/data/TableS7_threshold_expansion.csv       T1/T2/T3 final (algorithm-stop) values
#
# Output
#   FigureS5/output/Figure_S5.png, Figure_S5.svg
# ============================================================

pkgs <- c("ggplot2", "gridExtra", "grid", "diptest", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
library(ggplot2); library(gridExtra); library(grid); library(diptest)

DATASET_FOLDER  <- "VCU-BC-037"
DATASET_IN_S7   <- "VCU-BC-037"

# -- repository root --
find_root <- function(d = getwd()) {
  d <- normalizePath(d, winslash = "/", mustWork = FALSE)
  while (!file.exists(file.path(d, "multipletR_manuscript.Rproj"))) {
    if (dirname(d) == d) stop("Run this script from inside the multipletR_manuscript folder.")
    d <- dirname(d)
  }
  d
}
ROOT    <- find_root()
DATA_S2 <- file.path(ROOT, "FigureS2", "data")
TBL_S7  <- file.path(ROOT, "SupplementaryTables", "data", "TableS7_threshold_expansion.csv")
OUT     <- file.path(ROOT, "FigureS5", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Load VCU-BC-037 per-barcode data
# ------------------------------------------------------------
rf <- file.path(DATA_S2, paste0(DATASET_FOLDER, "_GRCm39_barcode_reads_and_calls.csv"))
if (!file.exists(rf)) stop("Missing reads file: ", rf)
r <- read.csv(rf, stringsAsFactors = FALSE, check.names = FALSE)
mouse_col <- intersect(c("mouse_reads", "GRCm39", "mm39", "mm10"), names(r))[1]
common_cells <- data.frame(
  barcode       = r$barcode,
  human_10x     = r$GRCh38,
  mouse_10x     = r[[mouse_col]],
  call_10x      = r$call,
  scrublet_pred = r$scrublet_pred,
  stringsAsFactors = FALSE)
common_cells$total_reads   <- common_cells$human_10x + common_cells$mouse_10x
common_cells$pct_mouse_10x <- (common_cells$mouse_10x / common_cells$total_reads) * 100
common_cells$call_10x[common_cells$call_10x == "GRCh38"] <- "Human"
common_cells$call_10x[!common_cells$call_10x %in% c("Human", "Multiplet")] <- "Mouse"

min_reads <- min(common_cells$total_reads, na.rm = TRUE)
max_reads <- max(common_cells$total_reads, na.rm = TRUE)
init_t1 <- 70
init_t2 <- 30
init_t3 <- as.numeric(quantile(common_cells$total_reads, 0.25, na.rm = TRUE))

# ------------------------------------------------------------
# Metric helpers (ported from the analysis; descriptive only)
# ------------------------------------------------------------
find_mode <- function(x) {
  x <- x[!is.na(x) & is.finite(x)]
  if (length(x) < 10) return(NA_real_)
  tryCatch({ d <- density(x, n = 512); as.numeric(d$x[which.max(d$y)][1]) },
           error = function(e) NA_real_)
}
test_bimodality <- function(x, alpha = 0.05, min_cells_for_test = 30) {
  x <- x[!is.na(x) & is.finite(x)]
  if (length(x) < min_cells_for_test) return(list(is_bimodal = FALSE, p_value = NA_real_))
  tryCatch({ dr <- dip.test(x); list(is_bimodal = dr$p.value < alpha, p_value = dr$p.value) },
           error = function(e) list(is_bimodal = FALSE, p_value = NA_real_))
}
calc_metrics <- function(data, min_cells_for_bimodality = 30) {
  out <- list(n_cells = 0, pct_overlap = NA_real_, diff_modes = NA_real_,
              min_dip_pval = NA_real_, human_bimodal = FALSE, mouse_bimodal = FALSE)
  if (is.null(data) || nrow(data) < 10) { if (!is.null(data)) out$n_cells <- nrow(data); return(out) }
  hl <- log(data$human_10x + 1); ml <- log(data$mouse_10x + 1)
  hl <- hl[is.finite(hl)]; ml <- ml[is.finite(ml)]
  out$n_cells <- nrow(data)
  if (length(hl) < 10 || length(ml) < 10) return(out)
  mh <- find_mode(hl); mm <- find_mode(ml)
  if (!is.na(mh) && !is.na(mm)) out$diff_modes <- abs(mh - mm)
  bh <- test_bimodality(hl, min_cells_for_test = min_cells_for_bimodality)
  bm <- test_bimodality(ml, min_cells_for_test = min_cells_for_bimodality)
  out$human_bimodal <- bh$is_bimodal; out$mouse_bimodal <- bm$is_bimodal
  out$min_dip_pval <- suppressWarnings(min(c(bh$p_value, bm$p_value), na.rm = TRUE))
  if (!is.finite(out$min_dip_pval)) out$min_dip_pval <- NA_real_
  tryCatch({
    xa <- c(hl, ml)
    rmin <- min(xa) - 0.1 * diff(range(xa)); rmax <- max(xa) + 0.1 * diff(range(xa))
    if (is.finite(rmin) && is.finite(rmax) && rmax > rmin) {
      dh <- density(hl, from = rmin, to = rmax, n = 2000)
      dm <- density(ml, from = rmin, to = rmax, n = 2000)
      dx <- diff(dh$x)
      ah <- sum((dh$y[-1] + dh$y[-length(dh$y)]) / 2 * dx)
      am <- sum((dm$y[-1] + dm$y[-length(dm$y)]) / 2 * dx)
      oy <- pmin(dh$y, dm$y); oa <- sum((oy[-1] + oy[-length(oy)]) / 2 * dx)
      out$pct_overlap <- ((oa / ah + oa / am) / 2) * 100
    }
  }, error = function(e) {})
  out
}
select_cells_behavior <- function(data, lower_reads, upper_reads, lower_pct, upper_pct) {
  data[data$total_reads >= lower_reads & data$total_reads <= upper_reads &
       data$pct_mouse_10x >= lower_pct & data$pct_mouse_10x <= upper_pct, ]
}

# sweep ONE threshold, holding the other two at their initial values
sweep_threshold <- function(data, which_t, step_pct = 1, step_reads = 500) {
  vals <- switch(which_t,
    "T1" = seq(init_t1, 100, by = step_pct),
    "T2" = seq(init_t2, 0,   by = -step_pct),
    "T3" = seq(init_t3, min_reads, by = -step_reads))
  out <- data.frame()
  for (i in seq_along(vals)) {
    v <- vals[i]
    cells <- switch(which_t,
      "T1" = select_cells_behavior(data, init_t3, max_reads, init_t2, v),
      "T2" = select_cells_behavior(data, init_t3, max_reads, v, init_t1),
      "T3" = select_cells_behavior(data, v, max_reads, init_t2, init_t1))
    m <- calc_metrics(cells)
    out <- rbind(out, data.frame(step = i, threshold_value = v, n_cells = m$n_cells,
      pct_overlap = m$pct_overlap, diff_modes = m$diff_modes, min_dip_pval = m$min_dip_pval,
      human_bimodal = m$human_bimodal, mouse_bimodal = m$mouse_bimodal, stringsAsFactors = FALSE))
  }
  out
}

cat("Sweeping thresholds for", DATASET_FOLDER, "...\n")
results_t1 <- sweep_threshold(common_cells, "T1")
results_t2 <- sweep_threshold(common_cells, "T2")
results_t3 <- sweep_threshold(common_cells, "T3")
cat("  T1:", nrow(results_t1), "steps | T2:", nrow(results_t2),
    "steps | T3:", nrow(results_t3), "steps\n")

# ------------------------------------------------------------
# Reference lines (10X and Scrublet) and algorithm-stop values
# ------------------------------------------------------------
tenx_ref <- calc_metrics(common_cells[common_cells$call_10x == "Multiplet", ])
scr_ref  <- calc_metrics(common_cells[common_cells$scrublet_pred == "Doublet", ])

s7 <- read.csv(TBL_S7, stringsAsFactors = FALSE, check.names = FALSE)
names(s7) <- trimws(names(s7))
row7 <- s7[trimws(s7$Dataset) == DATASET_IN_S7, ]
num <- function(x) as.numeric(gsub("[^0-9.]", "", x))
final_thresholds <- list(
  t1_mouse_pct   = num(row7$T1_Final),
  t2_human_pct   = num(row7$T2_Final),
  t3_lower_reads = num(row7$T3_Final))
cat(sprintf("References: 10X overlap=%.1f mode=%.2f | Scrublet overlap=%.1f mode=%.2f\n",
            tenx_ref$pct_overlap, tenx_ref$diff_modes, scr_ref$pct_overlap, scr_ref$diff_modes))
cat(sprintf("Stop (from TableS7): T1=%g T2=%g T3=%g\n",
            final_thresholds$t1_mouse_pct, final_thresholds$t2_human_pct, final_thresholds$t3_lower_reads))

# ------------------------------------------------------------
# One panel: a single metric vs threshold expansion
# ------------------------------------------------------------
behavior_panel <- function(results, threshold_name, metric,
                           tenx = NULL, scrublet = NULL, stop_value = NULL) {
  reverse_x <- threshold_name %in% c("T2", "T3")
  fb_step <- which(results$human_bimodal | results$mouse_bimodal)[1]
  fb_val  <- if (!is.na(fb_step)) results$threshold_value[fb_step] else NA
  if (metric == "overlap")      { results$y <- results$pct_overlap; ylab <- "% Overlap"; col <- "blue" }
  else if (metric == "modediff"){ results$y <- results$diff_modes;  ylab <- "Mode Difference"; col <- "purple" }
  else                          { results$y <- -log10(results$min_dip_pval + 1e-10); ylab <- "-log10(p)"; col <- "darkorange" }
  xlab <- switch(threshold_name, "T1" = "T1: Mouse % (UP)", "T2" = "T2: Human % (DOWN)", "T3" = "T3: Reads (DOWN)")
  p <- ggplot(results, aes(threshold_value, y)) +
    geom_line(color = col, linewidth = 1) + geom_point(color = col, size = 1.3, alpha = 0.6)
  if (metric == "bimodality") {
    p <- p + geom_hline(yintercept = -log10(0.05), color = "black", linetype = "dashed")
  } else {
    if (!is.null(tenx)     && !is.na(tenx))     p <- p + geom_hline(yintercept = tenx,     color = "red",        linetype = "dashed")
    if (!is.null(scrublet) && !is.na(scrublet)) p <- p + geom_hline(yintercept = scrublet, color = "darkorange", linetype = "dashed")
  }
  if (!is.na(fb_val))       p <- p + geom_vline(xintercept = fb_val,     color = "orange", linetype = "dotted", linewidth = 0.9)
  if (!is.null(stop_value)) p <- p + geom_vline(xintercept = stop_value, color = "green4", linetype = "dashed", linewidth = 0.9)
  p <- p + labs(x = xlab, y = ylab) + theme_minimal(base_size = 12) +
    theme(plot.margin = margin(4, 6, 4, 6),
          axis.text = element_text(size = 13), axis.title = element_text(size = 14.5))
  if (reverse_x) p <- p + scale_x_reverse()
  p
}

# standalone color-key legend for the reference lines
make_line_legend <- function() {
  entries <- list(
    list(lab = "10X reference",      col = "red",        lty = "22"),
    list(lab = "Scrublet reference", col = "darkorange", lty = "22"),
    list(lab = "p = 0.05",           col = "black",      lty = "22"),
    list(lab = "First bimodal step", col = "orange",     lty = "11"),
    list(lab = "Algorithm stop",     col = "green4",     lty = "22"))
  grobs <- list(); x0 <- 0.02
  for (e in entries) {
    xe <- x0 + 0.030
    grobs <- c(grobs, list(linesGrob(x = unit(c(x0, xe), "npc"), y = unit(c(0.5, 0.5), "npc"),
                                     gp = gpar(col = e$col, lwd = 2.4, lty = e$lty))))
    grobs <- c(grobs, list(textGrob(e$lab, x = unit(xe + 0.005, "npc"), y = 0.5, hjust = 0,
                                    gp = gpar(fontsize = 11))))
    x0 <- xe + 0.005 + (nchar(e$lab) * 0.0092) + 0.018
  }
  gTree(children = do.call(gList, grobs))
}

# ------------------------------------------------------------
# Assemble the 3x3 grid + legend
# ------------------------------------------------------------
rows <- list(
  list(r = results_t1, name = "T1", stop = final_thresholds$t1_mouse_pct),
  list(r = results_t2, name = "T2", stop = final_thresholds$t2_human_pct),
  list(r = results_t3, name = "T3", stop = final_thresholds$t3_lower_reads))

panels <- list()
for (rw in rows) {
  panels <- c(panels, list(
    behavior_panel(rw$r, rw$name, "overlap",    tenx = tenx_ref$pct_overlap, scrublet = scr_ref$pct_overlap, stop_value = rw$stop),
    behavior_panel(rw$r, rw$name, "modediff",   tenx = tenx_ref$diff_modes,  scrublet = scr_ref$diff_modes,  stop_value = rw$stop),
    behavior_panel(rw$r, rw$name, "bimodality", stop_value = rw$stop)))
}

hdr <- function(t) textGrob(t, gp = gpar(fontsize = 15, fontface = "bold"))
body <- arrangeGrob(
  grobs = c(list(hdr("% Overlap"), hdr("Mode Difference"), hdr("Bimodality (-log10 p)")), panels),
  ncol = 3, heights = c(0.35, 3, 3, 3))
fig <- arrangeGrob(body, make_line_legend(), ncol = 1, heights = c(10, 0.5))

png(file.path(OUT, "Figure_S5.png"), width = 12, height = 11, units = "in", res = 300)
grid.newpage(); grid.draw(fig); dev.off()
svglite::svglite(file.path(OUT, "Figure_S5.svg"), width = 12, height = 11)
grid.newpage(); grid.draw(fig); dev.off()
grid.newpage(); grid.draw(fig)

cat("\nSaved Figure_S5.png and .svg to", OUT, "\n")
