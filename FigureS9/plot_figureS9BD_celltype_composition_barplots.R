# ============================================================
# plot_figureS9BD_celltype_composition_barplots.R
# Supplementary Figure S9B, S9D: cell-type composition of the control (con)
# and gemcitabine (gem) samples of the PDAC PDX data (Hou et al. 2023),
# stacked proportional barplots.
#   Panel B  human cell types
#   Panel D  mouse cell types
#
# This script only plots: the proportions are read from the composition
# tables written by 02_PDX_scRNAseq.Rmd (cells per cell type and condition,
# with a per-cell-type Fisher's exact test of con vs gem; the test results
# are not shown in the figure).
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run
#             Rscript FigureS9/plot_figureS9BD_celltype_composition_barplots.R
#
# Input (FigureS9/data/)
#   PDAC_PDX_celltype_composition_human.csv   panel B
#   PDAC_PDX_celltype_composition_mouse.csv   panel D
#     one row per cell type: cluster, n_con, n_gem, prop_con, prop_gem,
#     odds_ratio, p_value, FDR, prop_diff
#
# Output (FigureS9/output/)
#   FigureS9B_barplot_composition_human.png / .svg
#   FigureS9D_barplot_composition_mouse.png / .svg
# ============================================================

pkgs <- c("ggplot2", "dplyr", "tidyr", "scales", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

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
DATA <- file.path(ROOT, "FigureS9", "data")
OUT  <- file.path(ROOT, "FigureS9", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# cell types in the factor order of the Seurat objects. The original converted the
# character column to a factor inside ggplot2, i.e. sorted it in the session's locale;
# fixing the levels keeps the published order and colors in any locale (in the C locale
# "NK cells" would sort before "Neutrophils").
celltype_levels <- list(
  human = c("Epithelial / Ductal Tumor Cells", "Fibroblasts",
            "Gemcitabine-Resistant Subclone", "Surviving / Proliferative Subclone"),
  mouse = c("Endothelial cells", "Fibroblasts", "Macrophages", "Neutrophils", "NK cells"))

read_composition <- function(species) {
  comp <- read.csv(file.path(DATA, paste0("PDAC_PDX_celltype_composition_", species, ".csv")),
                   stringsAsFactors = FALSE)
  comp$cluster <- factor(comp$cluster, levels = celltype_levels[[species]])
  stopifnot(!anyNA(comp$cluster))
  print(comp)
  comp
}

## Stacked proportional barplot (02_PDX_scRNAseq.Rmd, chunk helpers) ---------------
proportion_barplot <- function(comp, title) {
  comp %>%
    select(cluster, con = prop_con, gem = prop_gem) %>%
    pivot_longer(c(con, gem), names_to = "group", values_to = "proportion") %>%
    mutate(group = factor(group, levels = c("con", "gem"))) %>%
    ggplot(aes(x = group, y = proportion, fill = cluster)) +
    geom_col(width = 0.65, colour = "white", linewidth = 0.2) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(title = title, x = NULL, y = "Proportion of cells", fill = NULL) +
    theme_classic(base_size = 13) +
    theme(legend.position = "right")
}

## Save a plot as both PNG and SVG ----------------------------------------------------
save_png_svg <- function(plot, stem, width = 12, height = 6) {
  ggsave(paste0(stem, ".png"), plot = plot, width = width, height = height,
         dpi = 300, bg = "white")
  ggsave(paste0(stem, ".svg"), plot = plot, width = width, height = height,
         device = svglite::svglite, bg = "white")
  message("wrote ", stem, ".png / .svg")
}

comp_human <- read_composition("human")
comp_mouse <- read_composition("mouse")

# -- 02_PDX_scRNAseq.Rmd, chunks barplots and save-barplots --
b_hum <- proportion_barplot(comp_human, "Human cell-type composition")
b_mou <- proportion_barplot(comp_mouse, "Mouse cell-type composition")

save_png_svg(b_hum, file.path(OUT, "FigureS9B_barplot_composition_human"),
             width = 5, height = 5)
save_png_svg(b_mou, file.path(OUT, "FigureS9D_barplot_composition_mouse"),
             width = 4, height = 5)

cat("Supplementary Figure S9B, S9D saved to", OUT, "\n")
