# ============================================================
# plot_figureA2_multiplet_density_by_band.R
# Appendix Figure A2: binned analysis of ground-truth multiplet read
# distributions, one synthetic dataset (3' v3.1, 50% human singlets,
# 5% multiplets, seed 1).
#   Panel A  % mouse UMIs vs total UMIs, true labels; dashed lines = the
#            % mouse bands, 30-70% (multipletR's starting band) shaded;
#            band key bar on the right               85 x 85 mm
#   Panel B  true multiplets, density of ln(UMIs) per genome, one row
#            per symmetric band, 30-70% at top -> 5-10/90-95% at bottom
#                                                    85 x 150 mm
#   Panel C  the same density for all true multiplets (all bands)
#                                                    85 x 62 mm
# Method follows Amy Olex's multiplet_density_band_analysis.R / utils.R /
# viz_utils.R (Dec 9 2026): percentHost = mouse / (human + mouse); cuts
# .05 .10 .20 .30 .70 .80 .90 .95 (findInterval, left-closed); symmetric
# pairs 5-10/90-95, 10-20/80-90, 20-30/70-80, 30-70; <5% and >95% excluded
# from B; density = ggplot2 geom_density defaults on log(count) (natural
# log), one curve per genome. Labels = simulation truth. Mouse reference GRCm39.
#
# This script only plots, from the per-droplet UMI counts and true labels
# of one synthetic dataset. Panel letters and the layout (A and C on the
# left, B on the right) were added in Illustrator.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript FigureA2/plot_figureA2_multiplet_density_by_band.R
#
# Input (FigureA2/data/)  NOT INCLUDED in the repository, see README.md
#   synthetic_3p_v31_human50_mult5_seed1_calls_per_barcode.csv
#     uses columns barcode, GRCh38, GRCm39, truth
#
# Output (FigureA2/output/)
#   FigureA2A_scatter_bands.svg/.png
#   FigureA2B_density_by_band.svg/.png
#   FigureA2C_density_all_multiplets.svg/.png
#   FigureA2_band_counts.csv   true multiplets per symmetric band (the n in panel B)
# ============================================================

# the plot text contains primes, dashes and the plus-minus sign: use UTF-8 characters
# when R runs in a non-UTF-8 locale
if (!isTRUE(l10n_info()[["UTF-8"]])) invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))

pkgs <- c("ggplot2", "dplyr", "scales", "svglite")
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
DATA <- file.path(ROOT, "FigureA2", "data")

GENOME  <- "GRCm39"
IN_FILE <- file.path(DATA, "synthetic_3p_v31_human50_mult5_seed1_calls_per_barcode.csv")
OUT     <- file.path(ROOT, "FigureA2", "output")
source(file.path(ROOT, "FigureA2", "synthetic_figures_style.R"))
if (!file.exists(IN_FILE)) {
  stop("Input data not found in FigureA2/data/: ", basename(IN_FILE),
       "\nThis synthetic-sweep result is not included in the repository; ",
       "README.md (Appendix Figure A2) describes it and how it was made.")
}
if (!exists("SAVE") || SAVE) dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- data -------------------------------------------------------------------
d <- read.csv(path.expand(IN_FILE), check.names = FALSE)
names(d)[names(d) == GENOME] <- "mouse"
d$total <- d$GRCh38 + d$mouse
d <- d[d$total > 0, ]                       # drops empty barcodes only
d$p     <- d$mouse / d$total
cuts <- c(.05, .10, .20, .30, .70, .80, .90, .95)
labs <- paste0(c(0, cuts) * 100, "-", c(cuts, 1) * 100)
d$band <- factor(labs[findInterval(d$p, cuts) + 1], levels = labs)
SYM <- c("5-10" = "5–10 / 90–95%", "90-95" = "5–10 / 90–95%",
         "10-20" = "10–20 / 80–90%", "80-90" = "10–20 / 80–90%",
         "20-30" = "20–30 / 70–80%", "70-80" = "20–30 / 70–80%",
         "30-70" = "30–70%")
LADDER <- c("30–70%", "20–30 / 70–80%", "10–20 / 80–90%", "5–10 / 90–95%")   # top -> bottom
d$sym  <- factor(SYM[as.character(d$band)], levels = LADDER)
d$call <- factor(c(human = "Human", mouse = "Mouse", multiplet = "Multiplet")[d$truth],
                 levels = c("Human", "Mouse", "Multiplet"))
stopifnot(!anyNA(d$call))
mult <- d[d$call == "Multiplet", ]
cat(basename(IN_FILE), ": barcodes", nrow(d), "| true multiplets", nrow(mult), "\n")
print(table(band = mult$band))
n_sym <- table(mult$sym)
print(n_sym)

# long format: one row per multiplet x genome; log(count) as in Amy's code
long <- rbind(data.frame(sym = mult$sym, genome = "Human (GRCh38)", lnc = log(mult$GRCh38)),
              data.frame(sym = mult$sym, genome = paste0("Mouse (", GENOME, ")"), lnc = log(mult$mouse)))
long$genome <- factor(long$genome, levels = c("Human (GRCh38)", paste0("Mouse (", GENOME, ")")))
cat("multiplets with a zero count (dropped from that genome's curve, as log(0) in Amy's code):", sum(!is.finite(long$lnc)), "\n")
long <- long[is.finite(long$lnc), ]
XL <- range(long$lnc) + c(-0.3, 0.3)

# colours from supp_fig_sa.R (Figure S-A): human blue, mouse red, multiplet orange
BLUE <- "#378ADD"; RED <- "#E24B4A"; ORANGE <- "#BA7517"
COL_SP   <- setNames(c(BLUE, RED), levels(long$genome))
COL_CALL <- c(Human = BLUE, Mouse = RED, Multiplet = ORANGE)
# bands: 30-70% = multipletR's starting window (mint, as in Figure S-A); outer bands sand -> grey
COL_BAND <- setNames(c("#8FC9B5", "#D3D1C7", "#A8A69D", "#6E6D68"), LADDER)

# ---- A: scatter with shaded symmetric bands ----------------------------------
rect <- data.frame(sym = factor(c("5–10 / 90–95%", "10–20 / 80–90%", "20–30 / 70–80%", "30–70%",
                                  "20–30 / 70–80%", "10–20 / 80–90%", "5–10 / 90–95%"), levels = LADDER),
                   lo = c(5, 10, 20, 30, 70, 80, 90), hi = c(10, 20, 30, 70, 80, 90, 95))
XCUT <- if (exists("XCUT")) XCUT else 25000    # as Figure S-A panel B; deeper droplets pinned at the edge
if (is.infinite(XCUT)) XCUT <- max(d$total)     # Inf = show every droplet (review pages)
d$tx <- pmin(d$total, XCUT); mult$tx <- pmin(mult$total, XCUT)
bar  <- transform(rect, x0 = XCUT * 1.03, x1 = XCUT * 1.08)        # band key bar right of the data
nlab <- table(d$call)
pA <- ggplot() +
  annotate("rect", xmin = 0, xmax = XCUT, ymin = 30, ymax = 70, fill = MINT) +   # 30-70% = starting window
  geom_hline(yintercept = c(10, 20, 30, 70, 80, 90), colour = "grey75", linewidth = 0.25, linetype = "dashed") +
  geom_hline(yintercept = c(5, 95), colour = SY_INK2, linewidth = 0.3) +
  geom_point(data = d[d$call != "Multiplet", ], aes(tx, 100 * p, colour = call), size = 0.5, stroke = 0, alpha = 0.6) +
  geom_point(data = mult, aes(tx, 100 * p, colour = call), size = 0.6, stroke = 0) +
  geom_rect(data = bar, aes(xmin = x0, xmax = x1, ymin = lo, ymax = hi, fill = sym), colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = COL_BAND, guide = "none") +
  scale_colour_manual(values = COL_CALL, name = NULL,
                      labels = c(Human = sprintf("Human singlet (%s)", format(nlab[["Human"]], big.mark = ",")),
                                 Mouse = sprintf("Mouse singlet (%s)", format(nlab[["Mouse"]], big.mark = ",")),
                                 Multiplet = sprintf("Multiplet (%s)", format(nlab[["Multiplet"]], big.mark = ","))),
                      guide = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 1.6, alpha = 1))) +
  scale_x_continuous(breaks = scales::breaks_pretty(5), labels = scales::label_number(scale_cut = scales::cut_short_scale()),
                     expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(breaks = c(0, 5, 10, 20, 30, 50, 70, 80, 90, 95, 100), expand = expansion(add = 2.5)) +
  labs(x = "Total UMIs per droplet", y = "% mouse UMIs") +
  theme_sy() + theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
SAVE <- if (exists("SAVE")) SAVE else TRUE      # FALSE: build the plots only (batch review)
if (SAVE) save_sy(pA, file.path(OUT, "FigureA2A_scatter_bands"), 85, 85)

# ---- density panel builder -----------------------------------------------------
dens_plot <- function(dat, facet) {
  p <- ggplot(dat, aes(lnc, colour = genome, fill = genome)) +
    geom_density(alpha = 0.2, linewidth = 0.35) +           # Amy: geom_density defaults
    scale_colour_manual(values = COL_SP, name = NULL) +
    scale_fill_manual(values = COL_SP, name = NULL) +
    scale_x_continuous(limits = XL, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
    labs(x = "ln(UMIs) per genome", y = "Density") +
    theme_sy() + theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
  if (facet) {
    lab <- data.frame(sym = factor(LADDER, levels = LADDER),
                      txt = sprintf("%s  (n = %d)", LADDER, as.integer(n_sym[LADDER])),
                      x0 = -Inf, x1 = Inf, y0 = -Inf, y1 = Inf)
    p <- p + facet_grid(sym ~ ., scales = "free_y") +
      geom_rect(data = lab, aes(xmin = XL[1], xmax = XL[1] + 0.09, ymin = y0, ymax = y1),
                inherit.aes = FALSE, fill = COL_BAND[as.character(lab$sym)], colour = NA) +
      geom_text(data = lab, aes(x = XL[1] + 0.25, y = Inf, label = txt), inherit.aes = FALSE,
                hjust = 0, vjust = 1.4, size = SY_BASE / .pt, family = FONT, fontface = "bold",
                colour = SY_INK) +
      theme(strip.text = element_blank(), panel.spacing.y = unit(4, "pt"))
  }
  p
}
# small-n bands still drawn, but flagged in the console (Amy's min_cells = 5)
if (any(n_sym < 5)) message("Bands with < 5 multiplets (Amy's code would skip them): ",
                            paste(names(n_sym)[n_sym < 5], collapse = ", "))

pB <- dens_plot(long[!is.na(long$sym) & long$sym %in% names(n_sym)[n_sym >= 2], ], facet = TRUE)
if (SAVE) save_sy(pB, file.path(OUT, "FigureA2B_density_by_band"), 85, 150)

pC <- dens_plot(long, facet = FALSE) +          # Amy's "all": every multiplet, <5% and >95% included
  annotate("text", x = XL[1] + 0.2, y = Inf, hjust = 0, vjust = 1.5, size = SY_BASE / .pt, family = FONT,
           label = sprintf("All true multiplets (n = %d)", nrow(mult)))
if (SAVE) save_sy(pC, file.path(OUT, "FigureA2C_density_all_multiplets"), 85, 62)

if (SAVE) write.csv(data.frame(band = names(n_sym), n_multiplets = as.integer(n_sym)),
          file.path(OUT, "FigureA2_band_counts.csv"), row.names = FALSE)
cat("Appendix Figure A2 saved to", OUT, "\n")
