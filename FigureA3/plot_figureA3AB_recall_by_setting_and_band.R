# ============================================================
# plot_figureA3AB_recall_by_setting_and_band.R
# Appendix Figure A3 A-B: recall of multipletR and the 10x rule on the
# synthetic multiplets, 3' v3.1 and 5' GEM-X side by side.
#   Panel A  recall in every setting, mean +/- SD over 10 seeds
#            (cell mix: 5-95% human singlets at 5% multiplets;
#             multiplet rate: 2, 10, 20% at 50% human singlets)   85 x 72 mm
#   Panel B  recall by % mouse UMIs inside the true multiplet (50% human
#            singlets, 5% multiplets, seeds 1-10 pooled); shaded = the
#            30-70% starting band; numbers = true multiplets per band 85 x 72 mm
# Precision was 1.000 for both methods in every dataset (the script stops
# otherwise; stated in the legend, not drawn).
#
# This script only plots. Recall and precision per setting and per band
# were computed by the synthetic sweep (see README.md). Panel letters and
# the layout were added in Illustrator.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript FigureA3/plot_figureA3AB_recall_by_setting_and_band.R
#
# Input (FigureA3/data/)  NOT INCLUDED in the repository, see README.md
#   synthetic_sweep_summary_by_setting.csv   panel A (precision/recall mean and SD per setting, method)
#   synthetic_recall_by_mouse_band.csv       panel B (true multiplets and recall per % mouse band)
#
# Output (FigureA3/output/)
#   FigureA3A_recall_by_setting.svg/.png
#   FigureA3B_recall_by_mouse_band.svg/.png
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
DATA <- file.path(ROOT, "FigureA3", "data")
OUT  <- file.path(ROOT, "FigureA3", "output")
source(file.path(ROOT, "FigureA3", "synthetic_figures_style.R"))

inputs <- file.path(DATA, c("synthetic_sweep_summary_by_setting.csv", "synthetic_recall_by_mouse_band.csv"))
if (!all(file.exists(inputs))) {
  stop("Input data not found in FigureA3/data/: ",
       paste(basename(inputs[!file.exists(inputs)]), collapse = ", "),
       "\nThese synthetic-sweep results are not included in the repository; ",
       "README.md (Appendix Figure A3) describes them and how they were made.")
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
pt2mm <- 1 / ggplot2::.pt

# ============================================================ A: recall in every setting (forest)
s <- read.csv(file.path(DATA, "synthetic_sweep_summary_by_setting.csv"))
s <- s[toupper(as.character(s$thin)) == "TRUE", ]
stopifnot(all(s$n_errors == 0), all(s$precision_mean == 1))
hps <- c(5, 15, 30, 50, 70, 85, 95)
set <- rbind(data.frame(hp = hps, rate = 0.05, lab = paste0(hps, "% human")),
             data.frame(hp = 50, rate = c(0.02, 0.10, 0.20), lab = paste0(c(2, 10, 20), "% multiplets")))
set$y <- c(12:6, 3:1)                                                    # header row above each block
HDR <- data.frame(y = c(12.95, 3.95), lab = c("Cell mix", "Multiplet rate"),   # fixed values (5% multiplets; 50% human) go in the legend
                  chem = factor(CHEM[["3p_v31"]], levels = CHEM))
YL <- c(0.45, 13.5)
f <- merge(s, set, by.x = c("human_pct", "rate"), by.y = c("hp", "rate"))
f$chem   <- factor(CHEM[f$pair], levels = CHEM)
f$method <- factor(f$method, levels = names(COL_METHOD))
f$yy     <- f$y + ifelse(f$method == "multipletR", 0.17, -0.17)

# y axis: bold group headings above their rows, all labels left-aligned (plotmath, no extra package)
ybrk <- c(HDR$y, set$y)
ylab <- c(sprintf('bold("%s")', HDR$lab), sprintf('"%s"', set$lab))
# direct labels instead of a legend: each method named above its own column of points
top <- f[f$human_pct == 5 & abs(f$rate - 0.05) < 1e-9, ]                          # one label per method per column
top$lab <- as.character(top$method)
# 3′: points far apart, names roughly centred on them; 5′: points close, so both names are
# right-aligned: "10x rule" ends just left of its point, "multipletR" ends at the axis end
is5 <- top$pair == "5p_gemx"; is10 <- top$lab == "10x rule"
top$hj <- ifelse(is5, 1, ifelse(is10, 0.7, 0.55))
top$lx <- ifelse(is5, ifelse(is10, top$recall_mean - 0.035, 1.015), top$recall_mean)

pC <- ggplot(f, aes(recall_mean, yy, colour = method)) +
  geom_hline(yintercept = 4.6, colour = "grey85", linewidth = 0.25) +
  geom_errorbar(aes(xmin = recall_mean - recall_sd, xmax = recall_mean + recall_sd),
                width = 0, linewidth = 0.35, orientation = "y") +
  geom_point(size = 1.2) +
  geom_text(data = top, aes(lx, 12.95, label = lab, hjust = hj), vjust = 0.5,
            size = SY_MIN * pt2mm, family = FONT) +
  scale_colour_manual(values = COL_METHOD, guide = "none") +
  scale_x_continuous(breaks = seq(0.4, 1, 0.2)) +
  scale_y_continuous(breaks = ybrk, labels = parse(text = ylab)) +
  coord_cartesian(xlim = c(0.4, 1.02), ylim = YL, expand = FALSE, clip = "off") +   # clip the view, never drop an SD bar
  facet_wrap(~ chem, nrow = 1) +
  labs(x = "Recall (mean ± SD, 10 seeds)", y = NULL) +
  theme_sy() + theme(panel.spacing.x = unit(6, "mm"), axis.ticks.y = element_blank(),
                     plot.margin = margin(6, 12, 2, 2, "pt"),          # room for "multipletR" at the right edge
                     axis.text.y = element_text(hjust = 0, size = SY_MIN, colour = SY_INK))
save_sy(pC, file.path(OUT, "FigureA3A_recall_by_setting"), width_mm = 85, height_mm = 72)

# ============================================================ B: recall by % mouse band
LABS <- c("0-5", "5-10", "10-20", "20-30", "30-70", "70-80", "80-90", "90-95", "95-100")
bd <- read.csv(file.path(DATA, "synthetic_recall_by_mouse_band.csv"))
bd <- bd[bd$thinning == "thin", ]
stopifnot(setequal(bd$band, LABS))
long <- rbind(
  data.frame(pair = bd$pair, band = bd$band, n = bd$n, method = "multipletR", recall = bd$recall_multipletR),
  data.frame(pair = bd$pair, band = bd$band, n = bd$n, method = "10x rule",   recall = bd$recall_10x))
long$band   <- factor(long$band, levels = LABS, labels = gsub("-", "–", LABS))
long$chem   <- factor(CHEM[long$pair], levels = CHEM)
long$method <- factor(long$method, levels = names(COL_METHOD))
nlab <- unique(long[, c("chem", "band", "n")])

pD <- ggplot(long, aes(band, recall, colour = method, group = method)) +
  annotate("rect", xmin = 4.5, xmax = 5.5, ymin = -Inf, ymax = Inf, fill = MINT) +
  geom_line(linewidth = 0.45) + geom_point(size = 1.1) +
  geom_text(data = nlab, aes(band, 1.1, label = format(n, big.mark = ",")), inherit.aes = FALSE,
            size = SY_MIN * pt2mm, family = FONT, colour = SY_INK2, angle = 90, hjust = 0) +
  scale_colour_manual(values = COL_METHOD, guide = "none") +
  scale_y_continuous(limits = c(0, 1.36), breaks = c(0, 0.5, 1)) +
  facet_wrap(~ chem, nrow = 1) +
  labs(x = "% mouse UMIs in the multiplet", y = "Recall") +
  theme_sy() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = SY_MIN),
                     panel.spacing.x = unit(3, "mm"))
save_sy(pD, file.path(OUT, "FigureA3B_recall_by_mouse_band"), width_mm = 85, height_mm = 72)

cat("Appendix Figure A3 A-B saved to", OUT, "\n")
