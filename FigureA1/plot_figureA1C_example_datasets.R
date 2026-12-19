# ============================================================
# plot_figureA1C_example_datasets.R
# Appendix Figure A1 C: three example synthetic datasets, % mouse UMIs
# vs total UMIs per droplet, with the true labels, multipletR's starting
# window (mint), its final window (green box) and the 10x rule cut-off
# (dashed curve; droplets to its right are called). All 3' v3.1, seed 1,
# thinned:
#   1  50% human singlets, 5% multiplets
#   2  50% human singlets, 20% multiplets  (multiplet-rate change)
#   3  95% human singlets, 5% multiplets   (edge case; arrow marks the singlets)
# Datasets 1 and 3 have the same 500 multiplets (same seed); only the
# singlets differ. The x axis is cut at 25,000 UMIs; deeper droplets are
# drawn at the edge.
#
# This script only plots. The per-droplet UMI counts, true labels and
# the stored multipletR and 10x rule calls come from the synthetic sweep;
# multipletR's final window is read from FigureA1/data (the original
# plotting script computed it with the multipletR package). The 10x
# rule cut-off is recomputed from the counts and checked against the
# stored 10x calls. The numbers called by each method (caption of
# Appendix Figure A1) are printed in the console.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript FigureA1/plot_figureA1C_example_datasets.R
#
# Input (FigureA1/data/)  NOT INCLUDED in the repository, see README.md
#   synthetic_3p_v31_human50_mult5_seed1_calls_per_barcode.csv    dataset 1
#   synthetic_3p_v31_human50_mult20_seed1_calls_per_barcode.csv   dataset 2
#   synthetic_3p_v31_human95_mult5_seed1_calls_per_barcode.csv    dataset 3
#   synthetic_3p_v31_seed1_multipletR_windows.csv  multipletR's start/final window per dataset
#
# Output (FigureA1/output/)
#   FigureA1C_scatter_sh50_mr5.svg/.png, FigureA1C_scatter_sh50_mr20.*,
#   FigureA1C_scatter_sh95_mr5.*   (55 x 70 mm each)
#   FigureA1C_legend.svg/.png      shared legend (170 x 8 mm)
#   FigureA1C_preview_row.png      legend + the three scatters (needs patchwork)
# ============================================================

# the plot text contains primes, dashes and the plus-minus sign: use UTF-8 characters
# when R runs in a non-UTF-8 locale
if (!isTRUE(l10n_info()[["UTF-8"]])) invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))

pkgs <- c("ggplot2", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages(library(ggplot2))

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
DATA <- file.path(ROOT, "FigureA1", "data")
OUT  <- file.path(ROOT, "FigureA1", "output")
source(file.path(ROOT, "FigureA1", "synthetic_figures_style.R"))

SETS <- data.frame(
  tag   = c("3p_v31_hm5_sh50_n10000_thin_seed1", "3p_v31_hm20_sh50_n10000_thin_seed1", "3p_v31_hm5_sh95_n10000_thin_seed1"),
  title = c("50% human, 5% multiplets", "50% human, 20% multiplets", "95% human, 5% multiplets"),
  file  = c("FigureA1C_scatter_sh50_mr5", "FigureA1C_scatter_sh50_mr20", "FigureA1C_scatter_sh95_mr5"),
  input = c("synthetic_3p_v31_human50_mult5_seed1_calls_per_barcode.csv",
            "synthetic_3p_v31_human50_mult20_seed1_calls_per_barcode.csv",
            "synthetic_3p_v31_human95_mult5_seed1_calls_per_barcode.csv"))
WINDOWS <- "synthetic_3p_v31_seed1_multipletR_windows.csv"

inputs <- file.path(DATA, c(SETS$input, WINDOWS))
if (!all(file.exists(inputs))) {
  stop("Input data not found in FigureA1/data/: ",
       paste(basename(inputs[!file.exists(inputs)]), collapse = ", "),
       "\nThese synthetic-sweep results are not included in the repository; ",
       "README.md (Appendix Figure A1) describes them and how they were made.")
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

pt2mm <- 1 / ggplot2::.pt
BLUE <- "#378ADD"; RED <- "#E24B4A"; ORANGE <- "#BA7517"; GREEN <- COL_METHOD[["multipletR"]]
XCUT <- 25000                                              # as Figure S-C, scatter panel

# multipletR's starting and final windows (package defaults), one row per dataset and window
windows <- read.csv(file.path(DATA, WINDOWS), stringsAsFactors = FALSE)

pkg_windows <- function(d, tag) {               # final window of multipletR, read from data/
  w <- windows[windows$dataset == tag & windows$window == "final", ]
  stopifnot(nrow(w) == 1)
  total_reads <- d$GRCh38 + d$GRCm39; pct_mouse_10x <- d$GRCm39 / total_reads * 100
  inside <- total_reads >= w$total_umi_low & total_reads <= w$total_umi_high &
            pct_mouse_10x >= w$pct_mouse_low & pct_mouse_10x <= w$pct_mouse_high
  stopifnot(all(inside == as.logical(d$multipletR)))        # final window = calls stored by sweep_v3.R
  list(lo = w$pct_mouse_low, hi = w$pct_mouse_high, floor = w$total_umi_low,
       start_floor = windows$total_umi_low[windows$dataset == tag & windows$window == "start"])
}

panel <- function(i) {
  s <- SETS[i, ]
  d <- read.csv(file.path(DATA, s$input))
  d$multipletR <- as.logical(d$multipletR); d$tenx <- as.logical(d$tenx)
  d$total <- d$GRCh38 + d$GRCm39; d$pm <- 100 * d$GRCm39 / d$total; d$x <- pmin(d$total, XCUT)
  q1 <- quantile(d$total, 0.25, names = FALSE)              # starting window floor (T3 = 25th percentile)
  fin <- pkg_windows(d, s$tag)
  # 10x rule on these axes (same rule as sweep_v3.R): multiplet if T >= max(100*tm/p, 100*th/(100 - p))
  th <- quantile(d$GRCh38[d$GRCh38 > d$GRCm39], 0.10, names = FALSE)
  tm <- quantile(d$GRCm39[d$GRCm39 > d$GRCh38], 0.10, names = FALSE)
  stopifnot(all((d$GRCh38 >= th & d$GRCm39 >= tm) == d$tenx))   # reproduces the stored 10x calls
  u <- data.frame(p = seq(0.5, 99.5, 0.25)); u$T <- pmax(100 * tm / u$p, 100 * th / (100 - u$p)); u <- u[u$T <= XCUT, ]
  d$grp <- ifelse(d$truth == "human", "Human singlet", ifelse(d$truth == "mouse", "Mouse singlet",
                  ifelse(d$multipletR, "Called by multipletR", "Missed by multipletR")))
  m <- d[d$truth == "multiplet", ]
  # Lighter SVG for Illustrator (as in supp_fig_sa.R): singlets all sit on the 0% and 100% lines,
  # so draw one point per species per 25-UMI step; the picture is the same, with ~80% fewer points.
  # Counts (console, legend text) still come from every droplet.
  sing <- d[d$truth != "multiplet", ]
  sing <- sing[!duplicated(data.frame(sing$grp, round(sing$x / 25))), ]
  cat(sprintf("%-38s singlets H %d / M %d | multiplets %d | multipletR %d | 10x %d | tH %.0f tM %.0f\n",
              s$tag, sum(d$truth == "human"), sum(d$truth == "mouse"), nrow(m), sum(m$multipletR), sum(m$tenx), th, tm))
  p <- ggplot() +
    annotate("rect", xmin = q1, xmax = XCUT, ymin = 30, ymax = 70, fill = MINT) +
    annotate("rect", xmin = fin$floor, xmax = XCUT, ymin = fin$lo, ymax = fin$hi, fill = NA, colour = GREEN, linewidth = 0.45) +
    geom_point(data = sing, aes(x, pm, colour = grp), size = 0.35, stroke = 0, alpha = 0.5) +
    geom_point(data = m, aes(x, pm, colour = grp), size = 0.6, stroke = 0) +
    geom_path(data = u, aes(T, p), linetype = "dashed", colour = "grey45", linewidth = 0.3) +
    scale_colour_manual(values = c("Human singlet" = BLUE, "Mouse singlet" = RED,
                                   "Called by multipletR" = ORANGE, "Missed by multipletR" = SY_INK),
                        name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(0, XCUT), breaks = seq(0, XCUT, 5000), labels = c("0", paste0(seq(5, 25, 5), "K")),
                       expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), expand = expansion(add = 2.5)) +
    labs(title = s$title, x = "Total UMIs per droplet", y = "% mouse UMIs") +
    theme_sy() + theme(legend.position = "none", plot.title.position = "panel", plot.margin = margin(4, 9, 2, 2, "pt"),
                       plot.title = element_text(size = SY_BASE, face = "bold", family = FONT, hjust = 0))
  if (grepl("sh95", s$tag)) {                                # edge case: point at the human singlets on the 0% line
    nh <- format(sum(d$truth == "human"), big.mark = ",")
    p <- p + annotate("segment", x = 17500, y = 19, xend = 14500, yend = 2.5, colour = SY_INK, linewidth = 0.3,
                      arrow = grid::arrow(length = grid::unit(1.2, "mm"), type = "closed")) +
             annotate("text", x = XCUT * 0.98, y = 20, hjust = 1, vjust = 0, size = SY_MIN * pt2mm, family = FONT,
                      colour = SY_INK, lineheight = 0.95,
                      label = sprintf("95%% of singlets\nare human (%s)", nh))
  }
  save_sy(p, file.path(OUT, s$file), 55, 70)
  p
}
plots <- lapply(seq_len(nrow(SETS)), panel)

# shared legend as its own small panel, for Illustrator (points invisible, keys shown)
LEV <- c("Human singlet", "Mouse singlet", "Called by multipletR", "Missed by multipletR")
lg <- ggplot(data.frame(g = factor(LEV, levels = LEV), x = 1:4, y = 1), aes(x, y, colour = g)) +
  geom_point(alpha = 0) +
  scale_colour_manual(values = setNames(c(BLUE, RED, ORANGE, SY_INK), LEV), name = NULL,
                      guide = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 1.6))) +
  theme_void(base_family = FONT) + theme(legend.position = "top", legend.text = element_text(size = SY_BASE))
save_sy(lg, file.path(OUT, "FigureA1C_legend"), 170, 8)
if (requireNamespace("patchwork", quietly = TRUE)) {
  pg <- lg / patchwork::wrap_plots(plots, nrow = 1) + patchwork::plot_layout(heights = c(1, 9))
  ggsave(file.path(OUT, "FigureA1C_preview_row.png"), pg, width = 174, height = 78, units = "mm", dpi = 300)
}
cat("Appendix Figure A1 C saved to", OUT, "\n")
