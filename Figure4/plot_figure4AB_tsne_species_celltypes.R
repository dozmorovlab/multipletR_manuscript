# ============================================================
# plot_figure4AB_tsne_species_celltypes.R
# Figure 4A-B: t-SNE of the PDAC PDX scRNA-seq data (Hou et al. 2023;
# control and gemcitabine-treated samples, all cells after QC).
#   Panel A  cells colored by the Cell Ranger genome call
#            (GRCh38 = human, GRCm39 = mouse, Multiplet)
#   Panel B  cells colored by the annotated human and mouse cell types
#
# The original panels were drawn with Seurat::DimPlot() on the Seurat
# object (1.4 GB). This script draws the same plots with ggplot2 from the
# exported t-SNE coordinates, using DimPlot's defaults (Seurat 5.5.1): cells
# drawn in object order, point size min(1583 / n_cells, 1), point stroke
# 0.6, theme_cowplot(), default ggplot2 hue colors for panel B, legend keys
# of size 3, and the plot wrapped in a patchwork as DimPlot returns it.
# The SVGs equal the original Seurat SVGs.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript Figure4/plot_figure4AB_tsne_species_celltypes.R
#
# Input (Figure4/data/)
#   PDAC_PDX_tsne_all_cells.csv   one row per cell: cell, group (con/gem),
#                                 call (Cell Ranger genome call), cell_type,
#                                 tSNE_1, tSNE_2
#
# Output (Figure4/output/)
#   Figure4A_tsne_genome_call.png / .svg
#   Figure4B_tsne_cell_types.png / .svg
# ============================================================

pkgs <- c("ggplot2", "cowplot", "patchwork", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
library(ggplot2)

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
DATA <- file.path(ROOT, "Figure4", "data")
OUT  <- file.path(ROOT, "Figure4", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cells <- read.csv(file.path(DATA, "PDAC_PDX_tsne_all_cells.csv"), stringsAsFactors = FALSE)
# factor levels as in the Seurat object (legend order and color assignment)
cells$call <- factor(cells$call, levels = c("GRCh38", "GRCm39", "Multiplet"))
cells$cell_type <- factor(cells$cell_type, levels = c(
  "Human: Epithelial / Ductal Tumor Cells", "Human: Fibroblasts",
  "Human: Gemcitabine-Resistant Subclone", "Human: Surviving / Proliferative Subclone",
  "Mouse: Endothelial cells", "Mouse: Fibroblasts", "Mouse: Macrophages",
  "Mouse: Neutrophils", "Mouse: NK cells"))
stopifnot(!anyNA(cells$call), !anyNA(cells$cell_type))
cat("cells:", nrow(cells), "\n"); print(table(cells$call))

# -- DimPlot-equivalent scatter --
pt_size <- min(1583 / nrow(cells), 1)          # Seurat:::AutoPointSize()
pt_stroke <- 0.600075815011372                 # stroke Seurat's SingleDimPlot() passes to geom_point()
dim_plot <- function(color_by) {
  ggplot(cells, aes(tSNE_1, tSNE_2, colour = .data[[color_by]])) +
    geom_point(size = pt_size, stroke = pt_stroke) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(colour = NULL) +
    cowplot::theme_cowplot()
}

save_png_svg <- function(plot, stem, width, height) {
  ggsave(file.path(OUT, paste0(stem, ".png")), plot, width = width, height = height,
         dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(stem, ".svg")), plot, width = width, height = height,
         device = svglite::svglite, bg = "white")
}

# -- Panel A: genome call (02_PDX_scRNAseq.Rmd, chunk tsne-all, p_call) --
p_call <- dim_plot("call") +
  scale_colour_manual(values = c("GRCh38" = "#1B75BB", "GRCm39" = "#E4572E",
                                 "Multiplet" = "#6E6E6E")) +
  coord_fixed() +
  theme(legend.text  = element_text(size = 14),
        legend.title = element_text(size = 16),
        plot.title   = element_blank(),
        strip.text   = element_blank())
p_call <- patchwork::wrap_plots(list(p_call))   # DimPlot returns a patchwork
save_png_svg(p_call, "Figure4A_tsne_genome_call", width = 7, height = 6)

# -- Panel B: annotated cell types (02_PDX_scRNAseq.Rmd, chunk tsne-annotated, p_all) --
p_all <- dim_plot("cell_type") +
  coord_fixed() +
  theme(legend.text = element_text(size = 10),
        plot.title  = element_blank(),
        strip.text  = element_blank())
p_all <- patchwork::wrap_plots(list(p_all))     # DimPlot returns a patchwork
# 8 x 6 in, the size of the panel used in the figure (results/02_tSNE_annotated_all.png is
# 2400 x 1800 px at 300 dpi); the save chunk of 02_PDX_scRNAseq.Rmd now says 12 x 10
save_png_svg(p_all, "Figure4B_tsne_cell_types", width = 8, height = 6)

cat("Figure 4A-B saved to", OUT, "\n")
