# ============================================================
# plot_figureS4_initial_region.R
# Supplementary Figure S4: the initial conservative region in the hgmm_6k
# dataset. Percent mouse (y) vs total reads (x) for every barcode; the four
# initial thresholds are drawn as dashed lines and the initial region is
# shaded, with the barcodes inside it highlighted.
#   T1  upper percent mouse, 70%            (green)
#   T2  lower percent mouse, 30%            (blue)
#   T3  lower total reads, 25th percentile  (purple)
#   T4  upper total reads, 75th percentile  (red)
#
# Plot-only. Thresholds come from the initial row of the Figure 2 thresholds
# table when present (so S4 and Figure 2A show the same T1-T3); T4 is the
# 75th percentile of total reads (per Supplementary Appendix B). No analysis
# code is run.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this file and
#             click Source; or Rscript FigureS4/plot_figureS4_initial_region.R
#
# Input (Figure2/data/)
#   hgmm_6k_GRCm39_barcode_reads_and_calls.csv   per-barcode reads and 10x call
#   hgmm_6k_adaptive_thresholds.csv              initial T1, T2, T3 (optional)
#
# Output (FigureS4/output/)
#   Figure_S4.png, Figure_S4.svg
# ============================================================

pkgs <- c("ggplot2", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
library(ggplot2); library(svglite)

# -- find the repository root --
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
OUT  <- file.path(ROOT, "FigureS4", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# -- load hgmm_6k per-barcode reads --
reads_file <- file.path(DATA, "hgmm_6k_GRCm39_barcode_reads_and_calls.csv")
if (!file.exists(reads_file)) stop("Missing reads file: ", reads_file)
r <- read.csv(reads_file, stringsAsFactors = FALSE, check.names = FALSE)
mouse_col <- intersect(c("mouse_reads", "GRCm39", "mm39", "mm10"), names(r))[1]
cc <- data.frame(
  total_reads = r$GRCh38 + r[[mouse_col]],
  stringsAsFactors = FALSE)
cc$pct_mouse <- (r[[mouse_col]] / cc$total_reads) * 100
cc <- cc[is.finite(cc$pct_mouse), ]

# -- initial thresholds: T1/T2/T3 from the Figure 2 table if present, else defaults --
T1 <- 70                                              # upper percent mouse
T2 <- 30                                              # lower percent mouse
T3 <- as.numeric(quantile(cc$total_reads, 0.25, na.rm = TRUE))  # lower reads
th_file <- file.path(DATA, "hgmm_6k_adaptive_thresholds.csv")
if (file.exists(th_file)) {
  th <- read.csv(th_file, stringsAsFactors = FALSE)
  init <- th[th$stage == "initial", ]
  if (nrow(init) == 1) {
    if ("t1_mouse_pct"   %in% names(init)) T1 <- init$t1_mouse_pct
    if ("t2_human_pct"   %in% names(init)) T2 <- init$t2_human_pct
    if ("t3_lower_reads" %in% names(init)) T3 <- init$t3_lower_reads
  }
}
T4 <- as.numeric(quantile(cc$total_reads, 0.75, na.rm = TRUE))  # upper reads (Q3)

# -- barcodes inside the initial region (between T3-T4 reads and T2-T1 % mouse) --
cc$region <- cc$total_reads >= T3 & cc$total_reads <= T4 &
             cc$pct_mouse  >= T2 & cc$pct_mouse  <= T1
cat("Barcodes in the initial region:", sum(cc$region), "\n")

xmax <- max(cc$total_reads, na.rm = TRUE)

p <- ggplot(cc, aes(total_reads, pct_mouse)) +
  annotate("rect", xmin = T3, xmax = T4, ymin = T2, ymax = T1,
           fill = "lightblue", alpha = 0.3) +
  geom_point(data = subset(cc, !region), color = "grey70", alpha = 0.5, size = 1) +
  geom_point(data = subset(cc,  region), color = "blue",   alpha = 0.9, size = 1.6) +
  geom_vline(xintercept = T3, linetype = "dashed", color = "purple",    linewidth = 1) +
  geom_vline(xintercept = T4, linetype = "dashed", color = "red",       linewidth = 1) +
  geom_hline(yintercept = T1, linetype = "dashed", color = "darkgreen", linewidth = 1) +
  geom_hline(yintercept = T2, linetype = "dashed", color = "blue",      linewidth = 1) +
  annotate("text", x = T3, y = 103, label = "T3 (lower reads, Q1)",
           color = "purple", hjust = 0, size = 5, fontface = "bold") +
  annotate("text", x = T4, y = 103, label = "T4 (upper reads)",
           color = "red", hjust = 0, size = 5, fontface = "bold") +
  annotate("text", x = xmax * 0.52, y = T1 + 3, label = "T1 (upper % mouse, 70%)",
           color = "darkgreen", hjust = 0, size = 5, fontface = "bold") +
  annotate("text", x = xmax * 0.52, y = T2 - 3, label = "T2 (lower % mouse, 30%)",
           color = "blue", hjust = 0, size = 5, fontface = "bold") +
  labs(x = "Total Reads", y = "Percent Mouse (%)") +
  coord_cartesian(xlim = c(0, xmax), ylim = c(-2, 108)) +
  theme_minimal(base_size = 15) +
  theme(axis.title = element_text(size = 17),
        axis.text  = element_text(size = 13),
        panel.grid.minor = element_blank())

ggsave(file.path(OUT, "Figure_S4.png"), p, width = 11, height = 7, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Figure_S4.svg"), p, width = 11, height = 7, device = svglite::svglite, bg = "white")

cat("Saved Figure_S4.png and .svg to", OUT, "\n")
