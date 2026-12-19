# ============================================================
# plot_figureA3C_callers_precision_recall.R
# Appendix Figure A3 C: precision vs recall of multipletR, the 10x rule
# and five transcriptome doublet callers (scDblFinder, scds,
# DoubletDetection, Scrublet, Solo) on 18 synthetic datasets
# (3' v3.1 N = 10,000 and 5' GEM-X N = 4,500 x 15/50/85% human singlets
# x seeds 1-3; 5% multiplets). Point = mean, bars = SD over the 9
# datasets of each chemistry. 170 x 70 mm.
# NOTE: the published Appendix Figure A3 PNG (FigureA3_published.png) has
# only panels A and B; this panel is described in the caption but was
# made after that PNG was exported.
#
# This script only plots. The per-dataset precision and recall of every
# method were computed by scoring the callers' outputs against the true
# labels (see README.md). The panel letter was to be added in Illustrator.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript FigureA3/plot_figureA3C_callers_precision_recall.R
#
# Input (FigureA3/data/)  NOT INCLUDED in the repository, see README.md
#   synthetic_callers_scores_by_dataset.csv   one row per dataset x method
#
# Output (FigureA3/output/)
#   FigureA3C_callers_precision_recall.svg/.png
#   FigureA3C_callers_precision_recall_summary.csv   mean and SD per chemistry x method (the plotted values)
# ============================================================

# the plot text contains primes, dashes and the plus-minus sign: use UTF-8 characters
# when R runs in a non-UTF-8 locale
if (!isTRUE(l10n_info()[["UTF-8"]])) invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))

pkgs <- c("ggplot2", "dplyr", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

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
DATA <- file.path(ROOT, "FigureA3", "data")
OUT  <- file.path(ROOT, "FigureA3", "output")
source(file.path(ROOT, "FigureA3", "synthetic_figures_style.R"))

IN_FILE <- file.path(DATA, "synthetic_callers_scores_by_dataset.csv")
if (!file.exists(IN_FILE)) {
  stop("Input data not found in FigureA3/data/: ", basename(IN_FILE),
       "\nThis result is not included in the repository; ",
       "README.md (Appendix Figure A3) describes it and how it was made.")
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
pt2mm <- 1 / ggplot2::.pt

METHODS <- c("multipletR", "10x rule", "scDblFinder", "scds", "DoubletDetection", "Scrublet", "Solo")
COLS <- c(COL_METHOD, "scDblFinder" = "#4C72B0", "scds" = "#8172B3", "DoubletDetection" = "#3F8FA3",
          "Scrublet" = "#B07A2E", "Solo" = "#B05A7A")
SHAPES <- c("multipletR" = 16, "10x rule" = 16, "scDblFinder" = 15, "scds" = 18,
            "DoubletDetection" = 17, "Scrublet" = 25, "Solo" = 3)

d <- read.csv(IN_FILE)
s <- d %>% group_by(chemistry, method) %>%
  summarise(p = mean(precision), ps = sd(precision), r = mean(recall), rs = sd(recall),
            n = n(), .groups = "drop") %>%
  mutate(method = factor(method, METHODS), chem = factor(CHEM[chemistry], CHEM))
stopifnot(all(s$n == 9))

# label positions: offset from the point (recall, precision units) and alignment,
# set per chemistry so labels avoid points and error bars
lab <- tribble(
  ~chemistry, ~method,            ~dx,   ~dy,   ~hj,
  "3p_v31",  "multipletR",        0,     -0.09, 0.5,
  "3p_v31",  "10x rule",         -0.035, 0,     1,
  "3p_v31",  "scDblFinder",       0.035, 0.07,  0,
  "3p_v31",  "scds",              0,     -0.09, 0.5,
  "3p_v31",  "DoubletDetection",  0,     0.10,  0.5,
  "3p_v31",  "Scrublet",         -0.03,  0.10,  1,
  "3p_v31",  "Solo",              0,     -0.09, 0.5,
  "5p_gemx", "multipletR",        0,     -0.09, 0.5,
  "5p_gemx", "10x rule",         -0.035, 0,     1,
  "5p_gemx", "scDblFinder",       0,     0.09,  0.5,
  "5p_gemx", "scds",              0,     -0.09, 0.5,
  "5p_gemx", "DoubletDetection",  0,     0.10,  0.5,
  "5p_gemx", "Scrublet",          0.035, -0.08, 0,
  "5p_gemx", "Solo",             -0.03,  0.08,  1)
s <- s %>% left_join(lab, by = c("chemistry", "method")) %>%
  mutate(lx = r + dx, ly = p + dy,
         lcol = ifelse(method == "10x rule", SY_INK2, COLS[as.character(method)]),
         lface = ifelse(method == "multipletR", "bold", "plain"))

p <- ggplot(s, aes(r, p, colour = method)) +
  geom_errorbar(aes(ymin = pmax(p - ps, 0), ymax = pmin(p + ps, 1)), width = 0, linewidth = 0.25) +
  geom_errorbar(aes(xmin = pmax(r - rs, 0), xmax = pmin(r + rs, 1)), orientation = "y", width = 0, linewidth = 0.25) +
  geom_point(aes(shape = method, fill = method), size = 1.8, stroke = 0.5) +
  geom_text(aes(lx, ly, label = method, hjust = hj, fontface = lface), colour = s$lcol,
            size = SY_BASE * pt2mm, family = FONT, show.legend = FALSE) +
  facet_wrap(~chem, nrow = 1) +
  scale_colour_manual(values = COLS, guide = "none") +
  scale_fill_manual(values = COLS, guide = "none") +
  scale_shape_manual(values = SHAPES, guide = "none") +
  scale_x_continuous("Recall (share of true multiplets found)", limits = c(0, 1.05),
                     breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  scale_y_continuous("Precision (share of calls\nthat are true multiplets)", limits = c(-0.02, 1.1),
                     breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_sy() + theme(panel.spacing = grid::unit(10, "mm"))

save_sy(p, file.path(OUT, "FigureA3C_callers_precision_recall"), width_mm = 170, height_mm = 70)
write.csv(s %>% select(chemistry, method, precision_mean = p, precision_sd = ps,
                       recall_mean = r, recall_sd = rs, n_datasets = n),
          file.path(OUT, "FigureA3C_callers_precision_recall_summary.csv"), row.names = FALSE)
cat("Appendix Figure A3 C saved to", OUT, "\n")
