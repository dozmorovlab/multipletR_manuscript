# ============================================================
# plot_figure2_adaptive_thresholds.R
# Figure 2: the adaptive-threshold algorithm on the hgmm_6k dataset.
#   Panel A  total reads vs percent mouse with the initial (blue dashed)
#            and final (red solid) thresholds and expansion arrows
#   Panel B  algorithm pseudocode box (drawn with ggplot text)
#   Panel C  human/mouse read distributions, log2(reads + 1), for the
#            10x multiplets, the initial selection and the final selection
#
# This script only plots. The thresholds, selected barcodes and
# distribution metrics are read from Figure2/data/; they were produced
# by the multipletR adaptive algorithm (find_adaptive_thresholds_3t()),
# see README.md.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript Figure2/plot_figure2_adaptive_thresholds.R
#
# Input (Figure2/data/)
#   hgmm_6k_GRCm39_barcode_reads_and_calls.csv  per-barcode human/mouse reads, 10x call
#   hgmm_6k_adaptive_thresholds.csv             initial and final T1, T2, T3
#   hgmm_6k_adaptive_selection.csv              barcodes in the initial / final selection
#   hgmm_6k_distribution_metrics.csv            n, overlap %, mode difference (panel C labels)
#
# Output (Figure2/output/)
#   Figure_2.png, Figure_2.svg
#   panels/Figure2_PanelA.*, Figure2_PanelB.*, Figure2_PanelC.*
# ============================================================

pkgs <- c("ggplot2", "gridExtra", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
library(ggplot2); library(gridExtra); library(grid); library(svglite)

# -- find the repository root (the folder containing multipletR_manuscript.Rproj) --
find_root <- function(d = getwd()) {
  d <- normalizePath(d, winslash = "/", mustWork = FALSE)
  while (!file.exists(file.path(d, "multipletR_manuscript.Rproj"))) {
    if (dirname(d) == d) stop("Run this script from inside the multipletR_manuscript folder.")
    d <- dirname(d)
  }
  d
}
ROOT <- find_root()
DATA <- file.path(ROOT, "Figure2", "data")
OUT  <- file.path(ROOT, "Figure2", "output")
dir.create(file.path(OUT, "panels"), recursive = TRUE, showWarnings = FALSE)

# ============================================================
# SETUP - load hgmm_6k and the adaptive-algorithm results
# ============================================================
data_raw  <- read.csv(file.path(DATA, "hgmm_6k_GRCm39_barcode_reads_and_calls.csv"),
                      stringsAsFactors = FALSE, check.names = FALSE)
mouse_col <- intersect(c("mouse_reads", "GRCm39", "mm10", "mm39"), names(data_raw))[1]
common_cells <- data.frame(
  barcode   = data_raw$barcode,
  human_10x = data_raw$GRCh38,
  mouse_10x = data_raw[[mouse_col]],
  call_10x  = data_raw$call,
  stringsAsFactors = FALSE
)
common_cells$total_reads   <- common_cells$human_10x + common_cells$mouse_10x
common_cells$pct_mouse_10x <- (common_cells$mouse_10x / common_cells$total_reads) * 100
common_cells$call_10x[common_cells$call_10x == "GRCh38"] <- "Human"
common_cells$call_10x[!common_cells$call_10x %in% c("Human", "Multiplet")] <- "Mouse"

# thresholds: one row each for the initial and the final thresholds
th_table <- read.csv(file.path(DATA, "hgmm_6k_adaptive_thresholds.csv"), stringsAsFactors = FALSE)
initial_thresholds <- as.list(th_table[th_table$stage == "initial", -1])
thresholds         <- as.list(th_table[th_table$stage == "final",   -1])

# barcodes in the initial selection and in the final (adaptive) multiplet set
selection <- read.csv(file.path(DATA, "hgmm_6k_adaptive_selection.csv"), stringsAsFactors = FALSE)
stopifnot(setequal(selection$barcode, common_cells$barcode))
selection <- selection[match(common_cells$barcode, selection$barcode), ]

# n, overlap % and mode difference shown in panel C
metrics <- read.csv(file.path(DATA, "hgmm_6k_distribution_metrics.csv"), stringsAsFactors = FALSE)
metrics_of <- function(sel) as.list(metrics[metrics$selection == sel, ])

max_reads            <- max(common_cells$total_reads, na.rm = TRUE)
tenx_multiplets      <- common_cells[common_cells$call_10x == "Multiplet", ]
initial_cells        <- common_cells[selection$initial_selection, ]
our_final_multiplets <- common_cells[selection$adaptive_multiplet, ]
metrics_10x     <- metrics_of("10x")
metrics_initial <- metrics_of("initial")
metrics_final   <- metrics_of("final")

cat("  Total cells:      ", nrow(common_cells),         "(expect 7441)\n")
cat("  10X multiplets:   ", nrow(tenx_multiplets),      "(expect 163)\n")
cat("  Initial cells:    ", nrow(initial_cells),        "(expect 136)\n")
cat("  Final multiplets: ", nrow(our_final_multiplets), "(expect 268)\n")
stopifnot(nrow(tenx_multiplets) == metrics_10x$n_cells,
          nrow(initial_cells) == metrics_initial$n_cells,
          nrow(our_final_multiplets) == metrics_final$n_cells)

# ============================================================
# PANEL A - initial vs final region with expansion arrows
# ============================================================
upper_bound <- max(common_cells$total_reads)
common_cells$our_detected <- ifelse(
  common_cells$total_reads >= thresholds$t3_lower_reads &
    common_cells$total_reads <= thresholds$upper_reads_fixed &
    common_cells$pct_mouse_10x >= thresholds$t2_human_pct &
    common_cells$pct_mouse_10x <= thresholds$t1_mouse_pct,
  "Our Method", "Not Selected")
mid_pct   <- (thresholds$t2_human_pct + thresholds$t1_mouse_pct) / 2
mid_reads <- (initial_thresholds$t3_lower_reads + max_reads) / 2

p_panel_A_core <- ggplot(common_cells, aes(x = total_reads, y = pct_mouse_10x)) +
  annotate("rect",
           xmin = initial_thresholds$t3_lower_reads, xmax = upper_bound,
           ymin = initial_thresholds$t2_human_pct,
           ymax = initial_thresholds$t1_mouse_pct,
           fill = "lightblue", alpha = 0.3, color = NA) +
  annotate("rect",
           xmin = thresholds$t3_lower_reads, xmax = upper_bound,
           ymin = thresholds$t2_human_pct, ymax = thresholds$t1_mouse_pct,
           fill = "yellow", alpha = 0.15, color = NA) +
  geom_vline(xintercept = initial_thresholds$t3_lower_reads,
             color = "blue", linewidth = 1.2, linetype = "dashed") +
  geom_hline(yintercept = initial_thresholds$t2_human_pct,
             color = "blue", linewidth = 1.2, linetype = "dashed") +
  geom_hline(yintercept = initial_thresholds$t1_mouse_pct,
             color = "blue", linewidth = 1.2, linetype = "dashed") +
  geom_vline(xintercept = thresholds$t3_lower_reads,
             color = "red", linewidth = 1.5, linetype = "solid") +
  geom_hline(yintercept = thresholds$t2_human_pct,
             color = "red", linewidth = 1.5, linetype = "solid") +
  geom_hline(yintercept = thresholds$t1_mouse_pct,
             color = "red", linewidth = 1.5, linetype = "solid") +
  geom_point(aes(color = our_detected), alpha = 0.5, size = 1.2) +
  scale_color_manual(values = c("Our Method" = "red", "Not Selected" = "gray60"),
                     labels = c("Our Method" = "Multiplet", "Not Selected" = "Not selected")) +
  annotate("segment",
           x = initial_thresholds$t3_lower_reads - 500,
           xend = thresholds$t3_lower_reads + 1000, y = mid_pct, yend = mid_pct,
           arrow = arrow(length = unit(0.3, "cm")), color = "purple", linewidth = 1.3) +
  annotate("text",
           x = (initial_thresholds$t3_lower_reads + thresholds$t3_lower_reads) / 2,
           y = mid_pct + 4, label = "T3 expands", color = "purple", size = 6, fontface = "italic") +
  annotate("segment", x = mid_reads, xend = mid_reads,
           y = initial_thresholds$t2_human_pct - 1,
           yend = thresholds$t2_human_pct + 2,
           arrow = arrow(length = unit(0.3, "cm")), color = "blue", linewidth = 1.3) +
  annotate("text", x = mid_reads + max_reads * 0.05,
           y = (initial_thresholds$t2_human_pct + thresholds$t2_human_pct) / 2,
           label = "T2 expands", color = "blue", size = 6, fontface = "italic", hjust = 0) +
  annotate("segment", x = mid_reads, xend = mid_reads,
           y = initial_thresholds$t1_mouse_pct + 1,
           yend = thresholds$t1_mouse_pct - 2,
           arrow = arrow(length = unit(0.3, "cm")), color = "darkgreen", linewidth = 1.3) +
  annotate("text", x = mid_reads + max_reads * 0.05,
           y = (initial_thresholds$t1_mouse_pct + thresholds$t1_mouse_pct) / 2,
           label = "T1 expands", color = "darkgreen", size = 6, fontface = "italic", hjust = 0) +
  annotate("text", x = initial_thresholds$t3_lower_reads + max_reads * 0.03,
           y = 102, label = "Initial T3", color = "blue", size = 6, hjust = 0) +
  annotate("text", x = max_reads * 0.85, y = initial_thresholds$t2_human_pct - 3,
           label = paste0("Initial T2 = ", initial_thresholds$t2_human_pct, "%"),
           color = "blue", size = 6) +
  annotate("text", x = max_reads * 0.85, y = initial_thresholds$t1_mouse_pct + 3,
           label = paste0("Initial T1 = ", initial_thresholds$t1_mouse_pct, "%"),
           color = "blue", size = 6) +
  labs(x = "Total Reads (Human + Mouse)", y = "Percent Mouse (%)", color = "") +
  theme_minimal(base_size = 15) +
  theme(axis.title = element_text(size = 17), axis.text = element_text(size = 15),
        legend.position = c(0.99, 0.985), legend.justification = c(1, 1),
        legend.direction = "horizontal",
        legend.background = element_rect(fill = "white", colour = "grey70", linewidth = 0.4),
        legend.margin = margin(3, 6, 3, 6), legend.text = element_text(size = 14)) +
  coord_cartesian(ylim = c(-5, 105))

ggsave(file.path(OUT, "panels/Figure2_PanelA.png"), p_panel_A_core, width = 10, height = 8, dpi = 300, bg = "white")
ggsave(file.path(OUT, "panels/Figure2_PanelA.svg"), p_panel_A_core, width = 10, height = 8, bg = "white")

# ============================================================
# PANEL B - algorithm pseudocode box
# ============================================================
p_panel_B_core <- ggplot() +
  xlim(0, 14.5) + ylim(1.0, 17.5) +
  annotate("rect", xmin = 0.3, xmax = 14.2, ymin = 1.3, ymax = 17.3,
           fill = "white", color = "black", linewidth = 2.0) +
  annotate("rect", xmin = 0.3, xmax = 14.2, ymin = 16.0, ymax = 17.3,
           fill = "gray90", color = "black", linewidth = 2.0) +
  annotate("text", x = 7.25, y = 16.65,
           label = "Algorithm: multipletR threshold optimization", fontface = "bold", size = 8.7) +
  annotate("text", x = 0.8, y = 15.5, label = "Input:", fontface = "bold", size = 7.6, hjust = 0) +
  annotate("text", x = 2.5, y = 15.5, label = "Barcodes with human and mouse read counts", size = 7.4, hjust = 0) +
  annotate("text", x = 0.8, y = 14.7, label = "Initialize:", fontface = "bold", size = 7.6, hjust = 0) +
  annotate("text", x = 1.5, y = 14.0,
           label = paste0("T1 = 70% mouse (step = 1%)\n",
                          "T2 = 30% mouse (step = 1%)\n",
                          "T3 = Q1 of total reads (step = 500 reads)"),
           size = 6.6, hjust = 0, vjust = 1, lineheight = 0.95) +
  annotate("segment", x = 0.8, xend = 13.7, y = 11.5, yend = 11.5,
           color = "gray60", linewidth = 0.5, linetype = "dashed") +
  annotate("text", x = 0.8, y = 10.9, label = "Repeat", fontface = "bold", size = 7.6, hjust = 0) +
  annotate("text", x = 2.9, y = 10.9,
           label = "for each threshold T \u2208 {T1, T2, T3} in rotation:", size = 7.4, hjust = 0) +
  annotate("text", x = 1.3, y = 10.0, label = "1.", fontface = "bold", size = 7.4, hjust = 0) +
  annotate("text", x = 2.0, y = 10.0, label = "Expand T by one step", size = 7.4, hjust = 0) +
  annotate("text", x = 1.3, y = 9.2, label = "2.", fontface = "bold", size = 7.4, hjust = 0) +
  annotate("text", x = 2.0, y = 9.2, label = "Select barcodes within current boundaries", size = 7.4, hjust = 0) +
  annotate("text", x = 1.3, y = 8.4, label = "3.", fontface = "bold", size = 7.4, hjust = 0) +
  annotate("text", x = 2.0, y = 8.4, label = "Calculate overlap, mode difference, bimodality",
           size = 7.4, hjust = 0, fontface = "bold") +
  annotate("text", x = 1.3, y = 7.6, label = "4.", fontface = "bold", size = 7.4, hjust = 0) +
  annotate("text", x = 2.0, y = 7.6, label = "Stop T if any criterion is met:", size = 7.4, hjust = 0) +
  annotate("text", x = 2.9, y = 6.8, label = "\u2022  Bimodality detected (dip test p < 0.05)", size = 7.0, hjust = 0) +
  annotate("text", x = 2.9, y = 6.1, label = "\u2022  Overlap > 10% below peak (3 consecutive steps)", size = 7.0, hjust = 0) +
  annotate("text", x = 2.9, y = 5.4, label = "\u2022  Mode difference increased > 0.9 from previous step", size = 7.0, hjust = 0) +
  annotate("text", x = 1.3, y = 4.5, label = "5.", fontface = "bold", size = 7.4, hjust = 0) +
  annotate("text", x = 2.0, y = 4.5, label = "Otherwise, accept expansion and continue", size = 7.4, hjust = 0) +
  annotate("segment", x = 0.8, xend = 13.7, y = 3.7, yend = 3.7,
           color = "gray60", linewidth = 0.5, linetype = "dashed") +
  annotate("text", x = 0.8, y = 3.0, label = "Until", fontface = "bold", size = 7.6, hjust = 0) +
  annotate("text", x = 2.5, y = 3.0, label = "all thresholds have stopped", size = 7.4, hjust = 0) +
  annotate("text", x = 0.8, y = 2.2, label = "Output:", fontface = "bold", size = 7.6, hjust = 0) +
  annotate("text", x = 2.7, y = 2.2, label = "Barcodes within final boundaries = multiplets", size = 7.4, hjust = 0) +
  theme_void()

ggsave(file.path(OUT, "panels/Figure2_PanelB.png"), p_panel_B_core, width = 9.5, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(OUT, "panels/Figure2_PanelB.svg"), p_panel_B_core, width = 9.5, height = 7.5, bg = "white")

# ============================================================
# PANEL C - human/mouse read distributions (10x / initial / final)
# ============================================================
make_dist_plot <- function(cells_df, metrics, xlim_range = c(13, 16), show_legend = FALSE) {
  human_log2 <- log2(cells_df$human_10x + 1)
  mouse_log2 <- log2(cells_df$mouse_10x + 1)
  plot_df <- data.frame(value = c(human_log2, mouse_log2),
                        species = rep(c("Human", "Mouse"), each = length(human_log2)))
  fill_cols <- c("Human" = "#8FA8E8", "Mouse" = "#8FD68F")
  line_cols <- c("Human" = "blue",    "Mouse" = "green3")
  p <- ggplot(plot_df, aes(x = value)) +
    geom_density(data = subset(plot_df, species == "Mouse"), aes(fill = "Mouse"), colour = NA) +
    geom_density(data = subset(plot_df, species == "Human"), aes(fill = "Human"), colour = NA) +
    geom_density(data = subset(plot_df, species == "Mouse"), aes(colour = "Mouse"), fill = NA, linewidth = 1) +
    geom_density(data = subset(plot_df, species == "Human"), aes(colour = "Human"), fill = NA, linewidth = 1) +
    scale_fill_manual(values = fill_cols, name = NULL) +
    scale_colour_manual(values = line_cols, name = NULL) +
    annotate("text", x = -Inf, y = Inf,
             label = paste0("n = ", metrics$n_cells,
                            "\nOverlap = ", round(metrics$pct_overlap, 1), "%",
                            "\nMode diff = ", round(metrics$diff_modes, 2)),
             hjust = -0.1, vjust = 1.5, size = 6, color = "gray30") +
    labs(x = expression(log[2](Reads + 1)), y = "Density") +
    coord_cartesian(xlim = xlim_range) +
    theme_minimal(base_size = 15) +
    theme(plot.title = element_blank(), axis.title = element_text(size = 16),
          axis.text = element_text(size = 14), legend.position = "none")
  if (show_legend) {
    p <- p + theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1),
                   legend.direction = "horizontal", legend.title = element_blank(),
                   legend.text = element_text(size = 11), legend.key.size = unit(11, "pt"),
                   legend.background = element_rect(fill = "white", colour = "grey70", linewidth = 0.3),
                   legend.margin = margin(2, 4, 2, 4)) +
      guides(fill = "none", colour = guide_legend(override.aes = list(fill = NA)))
  }
  p
}

p_10x     <- make_dist_plot(tenx_multiplets,      metrics_10x,     show_legend = TRUE)
p_initial <- make_dist_plot(initial_cells,        metrics_initial)
p_final   <- make_dist_plot(our_final_multiplets, metrics_final)

mk_titled <- function(p, title) {
  arrangeGrob(p, top = textGrob(title, x = 0.5, hjust = 0.5,
                                gp = gpar(fontsize = 17, fontface = "bold")))
}
panelC_body <- arrangeGrob(
  mk_titled(p_10x,     "10x Classification"),
  mk_titled(p_initial, "Initial Selection"),
  mk_titled(p_final,   "Final multipletR Selection"),
  nrow = 1)

ggsave(file.path(OUT, "panels/Figure2_PanelC.png"), panelC_body, width = 20, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(OUT, "panels/Figure2_PanelC.svg"), panelC_body, width = 20, height = 5.5, bg = "white")

# ============================================================
# ASSEMBLE - A + B on top, C full width below (reproduction only)
# ============================================================
pA <- arrangeGrob(p_panel_A_core, top = textGrob("A", x = 0.02, hjust = 0, gp = gpar(fontsize = 24, fontface = "bold")))
pB <- arrangeGrob(p_panel_B_core, top = textGrob("B", x = 0.02, hjust = 0, gp = gpar(fontsize = 24, fontface = "bold")))
pC <- arrangeGrob(panelC_body,    top = textGrob("C", x = 0.02, hjust = 0, gp = gpar(fontsize = 24, fontface = "bold")))
top_row  <- arrangeGrob(pA, pB, ncol = 2, widths = c(1, 1))
figure2  <- arrangeGrob(top_row, pC, ncol = 1, heights = c(1.4, 1))

ggsave(file.path(OUT, "Figure_2.png"), figure2, width = 19, height = 13, dpi = 300, bg = "white")
svglite(file.path(OUT, "Figure_2.svg"), width = 19, height = 13)
grid.draw(figure2); invisible(dev.off())

cat("Figure 2 saved to", OUT, "\n")
