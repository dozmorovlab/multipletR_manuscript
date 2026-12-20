# ============================================================
# plot_figureS1_multiplet_detection_grid.R
# Supplementary Figure S1: multiplet detection across all nine datasets.
# 9 rows (datasets) x 4 columns:
#   [10x multiplets: Mouse vs Human]        [10x multiplets: % mouse vs Total]
#   [multipletR multiplets: Mouse vs Human] [multipletR multiplets: % mouse vs Total]
# Multiplets in red, all other barcodes in grey.
#
# Plot-only. The multiplet calls are read from the repository, not recomputed:
#   - per-barcode reads and the 10x call from FigureS2/data
#   - the multipletR call (our_multiplet) from FigureS8/data
# (The original analysis script ran find_adaptive_thresholds_3t() to get the
#  multipletR multiplets; that analysis code is not part of this repository.)
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this file and
#             click Source; or, from a terminal inside the repository, run
#             Rscript FigureS1/plot_figureS1_multiplet_detection_grid.R
#
# Input
#   FigureS2/data/<dataset>_GRCm39_barcode_reads_and_calls.csv   (reads + 10x call)
#   FigureS8/data/<dataset>_GRCm39_multiplet_calls.csv           (our_multiplet flag)
#
# Output (FigureS1/output/)
#   Figure_S1.png, Figure_S1.svg
# ============================================================

pkgs <- c("ggplot2", "gridExtra", "grid", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
library(ggplot2); library(gridExtra); library(grid); library(svglite)

# -- find the repository root (the folder with multipletR_manuscript.Rproj) --
find_root <- function(d = getwd()) {
  d <- normalizePath(d, winslash = "/", mustWork = FALSE)
  while (!file.exists(file.path(d, "multipletR_manuscript.Rproj"))) {
    if (dirname(d) == d) stop("Run this script from inside the multipletR_manuscript folder.")
    d <- dirname(d)
  }
  d
}
ROOT      <- find_root()
READS_DIR <- file.path(ROOT, "FigureS2", "data")
CALLS_DIR <- file.path(ROOT, "FigureS8", "data")
OUT       <- file.path(ROOT, "FigureS1", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# -- discover the nine datasets from the reads files, in a fixed display order --
reads_suffix <- "_GRCm39_barcode_reads_and_calls.csv"
tokens <- sub(paste0(reads_suffix, "$"), "",
              list.files(READS_DIR, pattern = paste0(reads_suffix, "$")))
if (length(tokens) == 0) stop("No '*", reads_suffix, "' files found in ", READS_DIR)
pref <- c("5k_hgmm_3p", "10k_hgmm_3p_gemx", "10k_hgmm_3p", "hgmm_6k", "hgmm_12k",
          "VCU-BC-037", "VCU-BC-074", "VCU-CO-063", "VCU-PC-065", "VCU-PC-067")
tokens <- tokens[order(match(tokens, pref))]           # known ones first, in order
label_of <- function(t) sub("_gemx$", "", t)           # 10k_hgmm_3p_gemx -> 10k_hgmm_3p

hl_cols <- c("Multiplet" = "#E15759", "Other" = "grey82")

theme_panel <- theme_minimal(base_size = 10) +
  theme(axis.title = element_text(size = 9),
        axis.text  = element_text(size = 7.5),
        legend.position = "none",
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, color = "grey90"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
        plot.margin = margin(3, 5, 3, 5),
        panel.spacing = unit(0.2, "lines"))

# format big numbers compactly: 100000 -> "100k"
k_fmt <- function(x) ifelse(is.na(x), "",
  ifelse(x >= 1000, paste0(round(x / 1000), "k"), as.character(round(x))))

# -- load one dataset: reads + 10x call + multipletR call, joined by barcode --
load_one <- function(token) {
  reads_file <- file.path(READS_DIR, paste0(token, reads_suffix))
  calls_file <- file.path(CALLS_DIR, paste0(token, "_GRCm39_multiplet_calls.csv"))
  if (!file.exists(reads_file)) stop("Missing reads file: ", reads_file)
  if (!file.exists(calls_file)) stop("Missing multiplet-calls file: ", calls_file)

  r <- read.csv(reads_file, stringsAsFactors = FALSE, check.names = FALSE)
  mouse_col <- intersect(c("mouse_reads", "GRCm39", "mm39", "mm10"), names(r))[1]
  cc <- data.frame(
    barcode   = r$barcode,
    human_10x = r$GRCh38,
    mouse_10x = r[[mouse_col]],
    call_10x  = r$call,
    stringsAsFactors = FALSE)
  cc$total_reads   <- cc$human_10x + cc$mouse_10x
  cc$pct_mouse_10x <- (cc$mouse_10x / cc$total_reads) * 100

  m <- read.csv(calls_file, stringsAsFactors = FALSE, check.names = FALSE)
  our_col <- intersect(c("our_multiplet", "multipletR", "our"), names(m))[1]
  if (is.na(our_col)) stop("No multipletR-call column in ", calls_file)
  m$our_flag <- as.logical(m[[our_col]])
  cc <- merge(cc, m[, c("barcode", "our_flag")], by = "barcode", all.x = TRUE)
  cc$our_flag[is.na(cc$our_flag)] <- FALSE

  cc$tenx <- factor(ifelse(cc$call_10x == "Multiplet", "Multiplet", "Other"),
                    levels = c("Other", "Multiplet"))
  cc$ours <- factor(ifelse(cc$our_flag, "Multiplet", "Other"),
                    levels = c("Other", "Multiplet"))
  cc
}

# -- the two plot types (multiplets drawn on top) --
reads_plot <- function(df, colorby) {
  d    <- df[order(df[[colorby]] == "Multiplet"), ]       # Multiplet rows last = on top
  xmax <- quantile(d$human_10x, 0.99, na.rm = TRUE)
  ymax <- quantile(d$mouse_10x, 0.99, na.rm = TRUE)
  ggplot(d, aes(human_10x, mouse_10x, color = .data[[colorby]])) +
    geom_point(alpha = 0.5, size = 0.4) +
    scale_color_manual(values = hl_cols) +
    scale_x_continuous(labels = k_fmt, n.breaks = 4) +
    scale_y_continuous(labels = k_fmt, n.breaks = 4) +
    labs(x = "Human reads", y = "Mouse reads") + theme_panel +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, ymax))  # zoom to the 99th percentile
}
pct_plot <- function(df, colorby) {
  d <- df[order(df[[colorby]] == "Multiplet"), ]
  ggplot(d, aes(total_reads, pct_mouse_10x, color = .data[[colorby]])) +
    geom_point(alpha = 0.5, size = 0.4) +
    scale_color_manual(values = hl_cols) +
    scale_x_continuous(labels = k_fmt, n.breaks = 4) +
    labs(x = "Total reads", y = "% mouse") + theme_panel +
    coord_cartesian(xlim = c(0, NA), ylim = c(0, 100))
}

# -- build all nine rows --
all_rows <- list()
for (i in seq_along(tokens)) {
  cc    <- load_one(tokens[i])
  label <- label_of(tokens[i])
  plots <- list(reads_plot(cc, "tenx"), pct_plot(cc, "tenx"),
                reads_plot(cc, "ours"), pct_plot(cc, "ours"))
  all_rows[[i]] <- arrangeGrob(
    grobs = plots, nrow = 1,
    left = textGrob(label, rot = 90, gp = gpar(fontface = "bold", fontsize = 11)))
  cat("Built row", i, ":", label,
      "| 10x:", sum(cc$tenx == "Multiplet"),
      "multipletR:", sum(cc$ours == "Multiplet"), "\n")
}

# -- column headers describing the four plots --
col_header <- arrangeGrob(
  textGrob("10x multiplets\nMouse vs Human",          gp = gpar(fontsize = 10, fontface = "bold")),
  textGrob("10x multiplets\n% mouse vs Total",        gp = gpar(fontsize = 10, fontface = "bold")),
  textGrob("multipletR multiplets\nMouse vs Human",   gp = gpar(fontsize = 10, fontface = "bold")),
  textGrob("multipletR multiplets\n% mouse vs Total", gp = gpar(fontsize = 10, fontface = "bold")),
  nrow = 1, left = textGrob("  ", rot = 90))

# -- stack header + rows --
full <- arrangeGrob(
  grobs   = c(list(col_header), all_rows),
  ncol    = 1,
  heights = unit.c(unit(0.5, "null"), rep(unit(1, "null"), length(all_rows))))

# -- save --
svglite(file.path(OUT, "Figure_S1.svg"), width = 9, height = 13)
grid.newpage(); grid.draw(full); invisible(dev.off())
ggsave(file.path(OUT, "Figure_S1.png"), full, width = 9, height = 13, dpi = 200, bg = "white")

cat("\nSaved Figure_S1.png and .svg to", OUT, "\n")
