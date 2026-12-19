# ============================================================
# plot_figureS3_xengsort_vs_10x.R
# Supplementary Figure S3: multiplets detected by the 10x Cell Ranger
# (barnyard reference) and by the Xengsort alignment method.
#   Panel A  proportional Venn (Euler) diagrams of the overlap between
#            Xengsort and 10x multiplets: 10x benchmark datasets (upper
#            row) and PDX datasets (lower row)
#   Panel B  percent plots (total reads vs percent mouse reads) with the
#            Xengsort multiplets in red, all nine datasets
# Xengsort call: a barcode is a multiplet when Cell Ranger called it a cell
# both in the graft (human) and the host (mouse) run on Xengsort-sorted
# reads. 10x call: Cell Ranger gem_classification.csv, GRCh38 + GRCm39
# barnyard reference. For 5k_hgmm_3p_nextgem and 10k_hgmm_3p_gemx both
# sequencing libraries (gex1 and gex2) were combined.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript FigureS3/plot_figureS3_xengsort_vs_10x.R
#
# Input (FigureS3/data/)
#   xengsort_vs_10x_barcode_calls.csv   per-barcode human/mouse reads, 10x
#                                       call and Xengsort call, 9 datasets
#
# Output (FigureS3/output/)
#   Figure_S3.png, Figure_S3.svg
# ============================================================

pkgs <- c("dplyr", "ggplot2", "eulerr", "gridExtra", "svglite", "ragg")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(eulerr)
  library(gridExtra)
  library(ggplot2)
  library(grid)
  library(svglite)
  library(ragg)
})
set.seed(1)
options(stringsAsFactors = FALSE)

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
DATA <- file.path(ROOT, "FigureS3", "data")
OUT  <- file.path(ROOT, "FigureS3", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Per-barcode calls: one row per barcode of the Cell Ranger gem_classification.csv
# (columns barcode, GRCh38, GRCm39, call_10x) with the Xengsort call added
# (call_xengsort: GRCh38, GRCm39, Multiplet; empty = not a cell in either Xengsort run)
barcode_calls <- read.csv(file.path(DATA, "xengsort_vs_10x_barcode_calls.csv"),
                          stringsAsFactors = FALSE, na.strings = c("", "NA"))

# Define the exact sample names in the requested order
samples <- c(
  "5k_hgmm_3p_nextgem",
  "10k_hgmm_3p_gemx",
  "hgmm_6k",
  "hgmm_12k",
  "VCU-BC-037_110509",
  "VCU-BC-043_110216",
  "VCU-BC-074_1929",
  "VCU-PC-065_1815",
  "VCU-PC-067_1823"
)

# Initialize lists to store individual plots
venn_plots <- list()
percent_plots <- list()

# --- Loop Through All Samples ---
for (base_type in samples) {
  message("Processing sample: ", base_type)

  # 1-2. Xengsort classification (graft-only = GRCh38, host-only = GRCm39,
  #      in both = Multiplet), read from data/
  d <- barcode_calls[barcode_calls$dataset == base_type, ]

  # 3. GEM Classification (Cell Ranger gem_classification.csv), read from data/
  gem_classification <- d[!is.na(d$call_10x), c("barcode", "GRCh38", "GRCm39", "call_10x")]
  names(gem_classification)[names(gem_classification) == "call_10x"] <- "call"

  x_bc <- d$barcode[d$call_xengsort %in% "Multiplet"]
  g_bc <- gem_classification$barcode[gem_classification$call == "Multiplet"]

  # --- PANEL A: Venn/Euler Plot Generation ---
  # Changed "GEM" to "10x" to match your legend requirements
  fit <- euler(list(Xengsort = x_bc, `10x` = g_bc))
  p_venn <- plot(fit,
                 quantities = TRUE,
                 labels = FALSE,
                 fills = list(fill = c("#C9623D", "#4E88D7"), alpha = 0.6), # Updated colors
                 edges = "black",
                 main = list(label = base_type, fontsize = 10, fontface = "bold"))

  # --- PANEL B: Percent Plot Generation ---
  gem_classification <- gem_classification %>%
    mutate(
      totalReads = GRCh38 + GRCm39,
      percentMouse = (GRCm39 / totalReads) * 100
    )

  df_plot <- gem_classification %>%
    mutate(status = ifelse(barcode %in% x_bc, "Highlight", "Background")) %>%
    arrange(status)

  p_percent <- ggplot(df_plot, aes(x = totalReads, y = percentMouse, color = status)) +
    geom_point(alpha = 0.5, size = 0.8) +
    scale_color_manual(values = c("Background" = "grey80", "Highlight" = "red")) +
    theme_minimal(base_size = 8) +
    labs(
      title = base_type,
      x = "Total Reads (Human + Mouse)",
      y = "Percent Mouse (%)"
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5)
    )

  # Append to respective lists
  venn_plots[[base_type]] <- p_venn
  percent_plots[[base_type]] <- ggplotGrob(p_percent)
}

# --- 4. Custom Legend Generation ---

# Panel A Legend: Colored Squares (shape = 15)
p_legA <- ggplot() +
  annotate("point", x = 1, y = 1.7, color = "#C9623D", shape = 15, size = 7) +
  annotate("text", x = 1.25, y = 1.7, label = "Xengsort", hjust = 0, size = 4.5, fontface = "bold") +
  annotate("point", x = 1, y = 1.1, color = "#4E88D7", shape = 15, size = 7) +
  annotate("text", x = 1.25, y = 1.1, label = "10x", hjust = 0, size = 4.5, fontface = "bold") +
  xlim(0.8, 2.2) + ylim(0.5, 2.3) +
  theme_void()
legend_A_grob <- ggplotGrob(p_legA)

# Panel B Legend: Colored Dots/Circles (shape = 16)
p_legB <- ggplot() +
  annotate("point", x = 1, y = 1.7, color = "grey80", shape = 16, size = 7) +
  annotate("text", x = 1.25, y = 1.7, label = "Singlets", hjust = 0, size = 4.5, fontface = "bold") +
  annotate("point", x = 1, y = 1.1, color = "red", shape = 16, size = 7) +
  annotate("text", x = 1.25, y = 1.1, label = "Multiplets", hjust = 0, size = 4.5, fontface = "bold") +
  xlim(0.8, 2.2) + ylim(0.5, 2.3) +
  theme_void()
legend_B_grob <- ggplotGrob(p_legB)


# --- 5. Layout & Assembly ---

# Construct Panel A List (with custom square legend in slot 5)
panel_A_grobs <- list(
  venn_plots[[1]], venn_plots[[2]], venn_plots[[3]], venn_plots[[4]], legend_A_grob,
  venn_plots[[5]], venn_plots[[6]], venn_plots[[7]], venn_plots[[8]], venn_plots[[9]]
)

# Construct Panel B List (with custom dot legend in slot 5)
panel_B_grobs <- list(
  percent_plots[[1]], percent_plots[[2]], percent_plots[[3]], percent_plots[[4]], legend_B_grob,
  percent_plots[[5]], percent_plots[[6]], percent_plots[[7]], percent_plots[[8]], percent_plots[[9]]
)

# Combine into multi-row sub-grids
grid_A <- arrangeGrob(
  grobs = panel_A_grobs, ncol = 5, nrow = 2,
  top = textGrob("Panel A: Multiplet Overlap Venn Diagrams", gp = gpar(fontSize = 16, fontface = "bold"))
)

grid_B <- arrangeGrob(
  grobs = panel_B_grobs, ncol = 5, nrow = 2,
  top = textGrob("Panel B: Percent Plots", gp = gpar(fontSize = 16, fontface = "bold"))
)

# Final page arrangement
final_page_figure <- arrangeGrob(grid_A, grid_B, ncol = 1, nrow = 2, heights = c(1, 1))


# --- 6. Save Outputs ---

# Save as SVG using svglite
svglite(file.path(OUT, "Figure_S3.svg"), width = 18, height = 14)
grid.draw(final_page_figure)
invisible(dev.off())

# Save as high-res PNG using ragg
agg_png(file.path(OUT, "Figure_S3.png"), width = 18, height = 14, units = "in", res = 300)
grid.draw(final_page_figure)
invisible(dev.off())

cat("Supplementary Figure S3 saved to", OUT, "\n")
