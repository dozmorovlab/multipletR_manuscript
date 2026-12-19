# ============================================================
# plot_figureA1B_dataset_settings.R
# Appendix Figure A1 B: droplets per class (human singlets, mouse
# singlets, multiplets) in one synthetic dataset, for the 10 settings
# of the synthetic sweep (3' v3.1, N = 10,000 droplets).
#   Cell mix: singlets 5-95% human, 5% multiplets
#   Multiplet rate: 2, 10, 20% multiplets, 50% human singlets
#      (the 50% human, 5% setting is drawn once, under cell mix)
# Counts follow the generator: multiplets = N x rate; singlets = N - multiplets,
# split by the human share. 5' GEM-X (N = 4,500) has the same shares.
#
# This script only plots. The counts are computed from the design of
# the synthetic sweep (N and the settings typed below); no data file
# is read. Panel letters were added in Illustrator.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript FigureA1/plot_figureA1B_dataset_settings.R
#
# Input
#   none (FigureA1/synthetic_figures_style.R holds the shared style)
#
# Output (FigureA1/output/)
#   FigureA1B_dataset_settings.svg, .png   106 x 96 mm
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
OUT  <- file.path(ROOT, "FigureA1", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source(file.path(ROOT, "FigureA1", "synthetic_figures_style.R"))
pt2mm <- 1 / ggplot2::.pt

N <- 10000
# same colours as Figure S-A, panel B (human, mouse at 50% alpha; multiplets orange)
COLS <- c("Human singlets"   = adjustcolor("#378ADD", 0.55),
          "Mouse singlets"   = adjustcolor("#E24B4A", 0.55),
          "Multiplets"       = adjustcolor("#BA7517", 0.80))

settings <- rbind(
  data.frame(series = "A", label = paste0(c(5, 15, 30, 50, 70, 85, 95), "% human"),
             human = c(5, 15, 30, 50, 70, 85, 95) / 100, rate = 0.05),
  data.frame(series = "B", label = paste0(c(2, 10, 20), "% multiplets"),
             human = 0.5, rate = c(2, 10, 20) / 100))
settings$mult  <- round(N * settings$rate)
settings$hs    <- round((N - settings$mult) * settings$human)
settings$ms    <- N - settings$mult - settings$hs

# y positions: series A rows on top, a gap for the B header, then series B rows
settings$y <- c(rev(seq_len(7)) + 4.6, rev(seq_len(3)))
long <- do.call(rbind, lapply(seq_len(nrow(settings)), function(i) {
  s <- settings[i, ]
  data.frame(y = s$y, class = names(COLS),
             xmin = c(0, s$hs, s$hs + s$ms),
             xmax = c(s$hs, s$hs + s$ms, N),
             n = c(s$hs, s$ms, s$mult))
}))
long$class <- factor(long$class, levels = names(COLS))
lab <- long[long$n >= 1400, ]                     # numbers only where the bar is wide enough (106 mm panel)
BH <- 0.36                                        # half bar height

hdr <- data.frame(y = c(max(settings$y) + 1, max(settings$y[settings$series == "B"]) + 1),
                  txt = c("Cell mix (5% multiplets)",
                          "Multiplet rate (50% human singlets)"))

p <- ggplot(long) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - BH, ymax = y + BH, fill = class),
            colour = "white", linewidth = 0.25) +
  geom_text(data = lab, aes(x = (xmin + xmax) / 2, y = y, label = format(n, big.mark = ",")),
            size = SY_MIN * pt2mm, family = FONT, colour = SY_INK) +
  geom_text(data = hdr, aes(x = 0, y = y - 0.1, label = txt), hjust = 0,
            size = SY_BASE * pt2mm, family = FONT, fontface = "bold", colour = SY_INK) +
  scale_fill_manual(values = COLS) +
  scale_x_continuous(breaks = seq(0, N, 2500), labels = function(x) format(x, big.mark = ","),
                     expand = expansion(mult = c(0, 0.01))) +
  scale_y_continuous(breaks = settings$y, labels = settings$label,
                     expand = expansion(add = c(0.5, 0.3))) +
  coord_cartesian(xlim = c(0, N), clip = "off") +
  labs(x = "Droplets in one dataset", y = NULL) +
  theme_sy() +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        plot.margin = margin(6, 14, 2, 2, "pt"))   # right margin so "10,000" is not cut

save_sy(p, file.path(OUT, "FigureA1B_dataset_settings"), width_mm = 106, height_mm = 96)

# droplets per class in each setting (the numbers drawn on the bars)
print(settings[, c("label", "hs", "ms", "mult")], row.names = FALSE)
cat("Appendix Figure A1 B saved to", OUT, "\n")
