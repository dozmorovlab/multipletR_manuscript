# ============================================================
# plot_figureA1A_pipeline_schematic.R
# Appendix Figure A1 A: how each synthetic dataset is made and scored
# (flowchart drawn with ggplot2 boxes, text and arrows). Both methods
# see only the human and mouse UMIs per droplet; the true labels are
# used only for scoring.
#
# This script only draws the schematic; it reads no data.
# Panel letters and the final layout of Appendix Figure A1 (A | B on
# top, the three scatters of panel C below) were added in Illustrator.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript FigureA1/plot_figureA1A_pipeline_schematic.R
#
# Input
#   none (FigureA1/synthetic_figures_style.R holds the shared style)
#
# Output (FigureA1/output/)
#   FigureA1A_pipeline_schematic.svg, .png   64 x 96 mm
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
BLUE <- "#378ADD"; RED <- "#E24B4A"; ORANGE <- "#BA7517"
SAND <- "#F1EFE8"; EDGE <- "#B4B2A9"; PEACH <- "#FAEEDA"; PEACH_EDGE <- "#E0B872"
GREEN <- COL_METHOD[["multipletR"]]

# ============================================================ A: pipeline (vertical)
WA <- 64; HA <- 96; XW <- 54                 # panel size; boxes span x 0..XW, true-label line at the right
LINE <- 3.4                                  # mm per 8 pt text line
box_h <- function(body) 5.2 + LINE * length(strsplit(body, "\n")[[1]])
steps <- data.frame(
  head = c("10x matrices", "Shared genes", "Make each multiplet", "Add singlets", "Synthetic dataset"),
  body = c("Human and mouse PBMC\n3′ v3.1 and 5′ GEM-X",
           "Keep 1:1 orthologs only",
           "1  Pick 1 human, 1 mouse cell\n2  Draw f ~ U(0.5, 1)\n3  Keep each UMI with prob. f\n4  Sum the two thinned cells",
           "From the remaining cells",
           "Human, mouse UMIs per droplet"),
  fill = c(SAND, SAND, SAND, SAND, MINT), col = c(EDGE, EDGE, EDGE, EDGE, "#8FC9B5"))
GAP <- 3.0
steps$h <- sapply(steps$body, box_h)
steps$top <- HA - 1 - c(0, cumsum(steps$h + GAP))[seq_len(nrow(steps))]
steps$y <- steps$top - steps$h; steps$x <- 0; steps$w <- XW; steps$headcol <- SY_INK
mh <- box_h("x"); my_top <- min(steps$y) - GAP
meth <- data.frame(head = c("multipletR", "10x rule"), body = c("Package defaults", "10th percentile"),
                   x = c(0, XW / 2 + 1), w = XW / 2 - 1, top = my_top, h = mh,
                   fill = "white", col = unname(COL_METHOD), headcol = c(GREEN, SY_INK))
meth$y <- meth$top - meth$h
cmp <- data.frame(head = "Compare with true labels", body = "Precision, recall", x = 0, w = XW,
                  top = my_top - mh - GAP, h = mh, fill = PEACH, col = PEACH_EDGE, headcol = SY_INK)
cmp$y <- cmp$top - cmp$h
BX <- rbind(steps[, names(cmp)], meth[, names(cmp)], cmp)
stopifnot(min(BX$y) > 0)

cx <- XW / 2
arrA <- rbind(
  data.frame(x = cx, y = steps$y[-nrow(steps)], xend = cx, yend = steps$top[-1]),      # down the stack
  data.frame(x = cx, y = steps$y[nrow(steps)], xend = meth$x + meth$w / 2, yend = meth$top),
  data.frame(x = meth$x + meth$w / 2, y = meth$y, xend = cx, yend = cmp$top))
yd <- steps$y[nrow(steps)] + steps$h[nrow(steps)] / 2; yc <- cmp$y + cmp$h / 2; xr <- XW + 4.5
pA <- ggplot() +
  geom_rect(data = BX, aes(xmin = x, xmax = x + w, ymin = y, ymax = top), fill = BX$fill, colour = BX$col, linewidth = 0.3) +
  geom_text(data = BX, aes(x + 1.6, top - 1.6, label = head), hjust = 0, vjust = 1, size = SY_BASE * pt2mm,
            family = FONT, fontface = "bold", colour = BX$headcol) +
  geom_text(data = BX, aes(x + 1.6, top - 5.2, label = body), hjust = 0, vjust = 1, lineheight = 0.95,
            size = SY_MIN * pt2mm, family = FONT, colour = SY_INK2) +
  geom_segment(data = arrA, aes(x, y, xend = xend, yend = yend), linewidth = 0.3, colour = SY_INK2,
               arrow = arrow(length = unit(1.3, "mm"), type = "closed")) +
  # true labels bypass the two methods (dashed)
  annotate("segment", x = XW, y = yd, xend = xr, yend = yd, linewidth = 0.3, colour = PEACH_EDGE, linetype = "22") +
  annotate("segment", x = xr, y = yd, xend = xr, yend = yc, linewidth = 0.3, colour = PEACH_EDGE, linetype = "22") +
  annotate("segment", x = xr, y = yc, xend = XW, yend = yc, linewidth = 0.3, colour = PEACH_EDGE, linetype = "22",
           arrow = arrow(length = unit(1.3, "mm"), type = "closed")) +
  annotate("text", x = xr + 2.6, y = (yd + yc) / 2, label = "true labels", angle = -90, vjust = 0.5,
           size = SY_MIN * pt2mm, family = FONT, colour = "#A0742A") +
  coord_fixed(xlim = c(0, WA), ylim = c(0, HA), expand = FALSE, clip = "off") +
  theme_void(base_family = FONT) + theme(plot.margin = margin(0, 0, 0, 0))
save_sy(pA, file.path(OUT, "FigureA1A_pipeline_schematic"), width_mm = WA, height_mm = HA)

cat("Appendix Figure A1 A saved to", OUT, "\n")
