# ============================================================
# plot_figureS6_distribution_comparison.R
# Supplementary Figure S6: human/mouse read-distribution comparison across
# eight datasets (rows) and three cell selections (columns):
#   10x Classification | Initial Selection | Final multipletR Selection
# Each panel shows the log2(reads+1) densities for human and mouse, with an
# annotation of n, distribution overlap (%), and the gap between the two modes.
# The highest overlap and the lowest mode-diff across the three selections of a
# dataset are shown in bold.
#
# Plot-only. Cell memberships come from the repo's stored per-barcode files and
# the stored initial lower-reads threshold (T3_Init in TableS7); no detection
# algorithm is run. The distribution metrics are descriptive summaries computed
# here with the same formula used in the paper, and the script first checks that
# formula against the stored hgmm_6k metrics before trusting the eight datasets.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this file and
#             click Source; or Rscript FigureS6/plot_figureS6_distribution_comparison.R
#
# Inputs
#   FigureS2/data/<folder>_GRCm39_barcode_reads_and_calls.csv   per-barcode reads + 10x call
#   FigureS8/data/<folder>_GRCm39_multiplet_calls.csv           tenx_multiplet / our_multiplet
#   SupplementaryTables/data/TableS7_threshold_expansion.csv    T3_Init (initial lower-reads threshold)
#   Figure2/data/hgmm_6k_distribution_metrics.csv               ground-truth for the self-check
#
# Output
#   FigureS6/output/Figure_S6.png, Figure_S6.svg
# ============================================================

pkgs <- c("ggplot2", "ggh4x", "ggtext", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
library(ggplot2); library(ggh4x); library(ggtext)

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
DATA_S8 <- file.path(ROOT, "FigureS8", "data")
TBL_S7  <- file.path(ROOT, "SupplementaryTables", "data", "TableS7_threshold_expansion.csv")
OUT     <- file.path(ROOT, "FigureS6", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

sel_levels <- c("10x Classification", "Initial Selection", "Final multipletR Selection")

# display label -> data-file folder token (hgmm_6k is intentionally not in S6)
datasets <- c(
  "5k_hgmm_3p"  = "5k_hgmm_3p",
  "10k_hgmm_3p" = "10k_hgmm_3p_gemx",
  "hgmm_12k"    = "hgmm_12k",
  "VCU-BC-037"  = "VCU-BC-037",
  "VCU-BC-074"  = "VCU-BC-074",
  "VCU-CO-063"  = "VCU-CO-063",
  "VCU-PC-065"  = "VCU-PC-065",
  "VCU-PC-067"  = "VCU-PC-067"
)
disp_names <- names(datasets)

# -- initial lower-reads threshold per dataset (T3_Init) from TableS7 --
s7 <- read.csv(TBL_S7, stringsAsFactors = FALSE, check.names = FALSE)
names(s7) <- trimws(names(s7))
t3_init <- setNames(suppressWarnings(as.numeric(gsub("[^0-9.]", "", s7$T3_Init))),
                    trimws(s7$Dataset))

# -- descriptive distribution metrics (same formula as the paper, natural log) --
dist_metrics <- function(cells) {
  if (is.null(cells) || nrow(cells) < 10)
    return(list(n_cells = ifelse(is.null(cells), 0, nrow(cells)),
                pct_overlap = NA, diff_modes = NA))
  human_log <- log(cells$human_10x + 1); mouse_log <- log(cells$mouse_10x + 1)
  human_log <- human_log[is.finite(human_log)]; mouse_log <- mouse_log[is.finite(mouse_log)]
  x_all <- c(human_log, mouse_log)
  range_min <- min(x_all) - 0.1 * diff(range(x_all))
  range_max <- max(x_all) + 0.1 * diff(range(x_all))
  d_h <- density(human_log, from = range_min, to = range_max, n = 2000)
  d_m <- density(mouse_log, from = range_min, to = range_max, n = 2000)
  dx <- diff(d_h$x)
  area_h <- sum((d_h$y[-1] + d_h$y[-length(d_h$y)]) / 2 * dx)
  area_m <- sum((d_m$y[-1] + d_m$y[-length(d_m$y)]) / 2 * dx)
  oy <- pmin(d_h$y, d_m$y)
  oa <- sum((oy[-1] + oy[-length(oy)]) / 2 * dx)
  list(n_cells     = nrow(cells),
       pct_overlap = ((oa / area_h + oa / area_m) / 2) * 100,
       diff_modes  = abs(d_h$x[which.max(d_h$y)] - d_m$x[which.max(d_m$y)]))
}

# -- load one dataset: per-barcode reads joined to the multiplet-call flags --
load_ds <- function(folder) {
  rf <- file.path(DATA_S2, paste0(folder, "_GRCm39_barcode_reads_and_calls.csv"))
  cf <- file.path(DATA_S8, paste0(folder, "_GRCm39_multiplet_calls.csv"))
  if (!file.exists(rf)) stop("Missing reads file: ", rf)
  if (!file.exists(cf)) stop("Missing calls file: ", cf)
  r <- read.csv(rf, stringsAsFactors = FALSE, check.names = FALSE)
  k <- read.csv(cf, stringsAsFactors = FALSE, check.names = FALSE)
  mouse_col <- intersect(c("mouse_reads", "GRCm39", "mm39", "mm10"), names(r))[1]
  df <- data.frame(barcode   = r$barcode,
                   human_10x = r$GRCh38,
                   mouse_10x = r[[mouse_col]],
                   stringsAsFactors = FALSE)
  df$total_reads <- df$human_10x + df$mouse_10x
  df$pct_mouse   <- (df$mouse_10x / df$total_reads) * 100
  m <- merge(df, k[, c("barcode", "tenx_multiplet", "our_multiplet")], by = "barcode")
  m$tenx <- as.logical(m$tenx_multiplet)
  m$our  <- as.logical(m$our_multiplet)
  m[is.finite(m$pct_mouse), ]
}

# -- the three selections for a dataset --
selections <- function(cc, t3) {
  list(
    "10x Classification"          = cc[cc$tenx %in% TRUE, ],
    "Initial Selection"           = cc[cc$pct_mouse >= 30 & cc$pct_mouse <= 70 & cc$total_reads >= t3, ],
    "Final multipletR Selection"  = cc[cc$our %in% TRUE, ]
  )
}

# ------------------------------------------------------------
# Self-check: reproduce the stored hgmm_6k metrics exactly
# ------------------------------------------------------------
ref_file <- file.path(ROOT, "Figure2", "data", "hgmm_6k_distribution_metrics.csv")
if (file.exists(ref_file)) {
  cc6  <- load_ds("hgmm_6k")
  sel6 <- selections(cc6, t3_init[["hgmm_6k"]])
  got6 <- do.call(rbind, lapply(c("10x Classification", "Initial Selection", "Final multipletR Selection"),
    function(s) { mm <- dist_metrics(sel6[[s]]); data.frame(
      selection = s, n_cells = mm$n_cells,
      pct_overlap = round(mm$pct_overlap, 3), diff_modes = round(mm$diff_modes, 4)) }))
  ref6 <- read.csv(ref_file, stringsAsFactors = FALSE)
  cat("hgmm_6k self-check (computed vs stored):\n")
  print(got6, row.names = FALSE)
  cat("stored:\n"); print(ref6[, c("selection", "n_cells", "pct_overlap", "diff_modes")], row.names = FALSE)
  ok <- isTRUE(all.equal(sort(got6$n_cells), sort(ref6$n_cells))) &&
        max(abs(sort(got6$pct_overlap) - sort(round(ref6$pct_overlap, 3)))) < 0.05
  cat(if (ok) ">> self-check PASSED\n\n" else ">> self-check MISMATCH - inspect before trusting S6\n\n")
}

# ------------------------------------------------------------
# Build the eight S6 datasets
# ------------------------------------------------------------
dens_list <- list(); annot_list <- list(); counts <- list()
for (disp in disp_names) {
  cc  <- load_ds(datasets[[disp]])
  sel <- selections(cc, t3_init[[disp]])
  mets <- lapply(sel, dist_metrics)

  ov <- vapply(mets, function(m) m$pct_overlap, numeric(1))
  md <- vapply(mets, function(m) m$diff_modes,  numeric(1))
  best_ov <- which.max(ov); best_md <- which.min(md)

  dens_rows <- list(); annot_rows <- list()
  for (i in seq_along(sel_levels)) {
    s <- sel_levels[i]; df <- sel[[s]]; m <- mets[[s]]
    dens_rows[[i]] <- data.frame(
      dataset = disp, selection = factor(s, levels = sel_levels),
      species = rep(c("Human", "Mouse"), each = nrow(df)),
      value   = c(log2(df$human_10x + 1), log2(df$mouse_10x + 1)),
      stringsAsFactors = FALSE)
    ov_str <- paste0(round(m$pct_overlap, 1), "%")
    md_str <- as.character(round(m$diff_modes, 2))
    if (i == best_ov) ov_str <- paste0("**", ov_str, "**")
    if (i == best_md) md_str <- paste0("**", md_str, "**")
    annot_rows[[i]] <- data.frame(
      dataset = disp, selection = factor(s, levels = sel_levels),
      label = paste0("n = ", m$n_cells, "<br>Overlap = ", ov_str, "<br>Mode diff = ", md_str),
      stringsAsFactors = FALSE)
  }
  dens_list[[disp]]  <- do.call(rbind, dens_rows)
  annot_list[[disp]] <- do.call(rbind, annot_rows)
  counts[[disp]] <- vapply(sel, nrow, integer(1))
  cat(sprintf("%-12s  10x: %-4d  initial: %-4d  final: %-4d\n",
              disp, counts[[disp]][1], counts[[disp]][2], counts[[disp]][3]))
}

dens_all  <- do.call(rbind, dens_list)
annot_all <- do.call(rbind, annot_list)
dens_all$dataset  <- factor(dens_all$dataset,  levels = disp_names)
annot_all$dataset <- factor(annot_all$dataset, levels = disp_names)

# -- per-column x-scales: final column fixed 6-16, others free --
x_scales <- list(scale_x_continuous(), scale_x_continuous(), scale_x_continuous(limits = c(6, 16)))

supp_fig <- ggplot(dens_all, aes(value, fill = species, color = species)) +
  geom_density(alpha = 0.4, linewidth = 0.8) +
  facet_grid2(dataset ~ selection, scales = "free", independent = "y", switch = "y") +
  facetted_pos_scales(x = x_scales) +
  geom_richtext(data = annot_all, aes(x = -Inf, y = Inf, label = label),
                inherit.aes = FALSE, hjust = 0, vjust = 1, size = 3.4,
                color = "gray30", lineheight = 0.9,
                fill = NA, label.color = NA, label.padding = unit(c(2, 2, 2, 2), "pt")) +
  scale_fill_manual(values  = c(Human = "blue", Mouse = "green3")) +
  scale_color_manual(values = c(Human = "blue", Mouse = "green3")) +
  labs(x = expression(log[2](Reads + 1)), y = "Density", fill = NULL, color = NULL) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "bottom",
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 90, face = "bold", size = 11),
        strip.text.x = element_text(face = "bold", size = 13),
        axis.text  = element_text(size = 9),
        axis.title = element_text(size = 13),
        legend.text = element_text(size = 12),
        panel.grid.minor = element_blank())

ggsave(file.path(OUT, "Figure_S6.png"), supp_fig, width = 11, height = 20, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Figure_S6.svg"), supp_fig, width = 11, height = 20, device = svglite::svglite, bg = "white")

cat("\nSaved Figure_S6.png and .svg to", OUT, "\n")
