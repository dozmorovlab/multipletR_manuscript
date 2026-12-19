# ============================================================
# plot_figureS9AC_tsne_human_mouse_by_condition.R
# Supplementary Figure S9A, S9C: t-SNE of the PDAC PDX scRNA-seq data
# (Hou et al. 2023), split by condition (con = control, gem = gemcitabine)
# and colored and labelled by the annotated cell types.
#   Panel A  human cells (GRCh38 / GRCm39 count ratio > 1)
#   Panel C  mouse cells
#
# The original panels were drawn with
#   Seurat::DimPlot(obj, reduction = "tsne", split.by = "group",
#                   group.by = "cell_type", label = TRUE, label.size = 5,
#                   repel = TRUE)
# on the human (975 MB) and mouse (257 MB) Seurat objects. This script
# draws the same plots with ggplot2 from the exported t-SNE coordinates,
# using DimPlot's defaults (Seurat 5.5.1): cells drawn in object order,
# point size min(1583 / n_cells, 1), point stroke 0.6, theme_cowplot(),
# centered title, bold facet labels without background, cell-type labels
# placed by Seurat::LabelClusters() - at the median t-SNE coordinates of
# each cell type within each condition, repelled with
# ggrepel::geom_text_repel() - and the plot wrapped in a patchwork, as
# DimPlot returns it (this sets the layout and the white plot border). Seurat does not fix the ggrepel seed, so the
# published label positions came from an unknown random state; here the
# seed is fixed (42) and the labels can sit slightly differently.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run
#             Rscript FigureS9/plot_figureS9AC_tsne_human_mouse_by_condition.R
#
# Input (FigureS9/data/)
#   PDAC_PDX_tsne_human_cells.csv   one row per human cell: cell, group
#   PDAC_PDX_tsne_mouse_cells.csv   (con/gem), call (Cell Ranger genome
#                                   call), cell_type, tSNE_1, tSNE_2
#
# Output (FigureS9/output/)
#   FigureS9A_tsne_human_by_condition.png / .svg
#   FigureS9C_tsne_mouse_by_condition.png / .svg
# ============================================================

pkgs <- c("ggplot2", "cowplot", "ggrepel", "patchwork", "svglite")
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
DATA <- file.path(ROOT, "FigureS9", "data")
OUT  <- file.path(ROOT, "FigureS9", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

seed <- 42   # params_list$seed in 02_PDX_scRNAseq.Rmd; used here for the ggrepel label placement

# factor levels as in the Seurat objects (color assignment)
celltype_levels <- list(
  human = c("Epithelial / Ductal Tumor Cells", "Fibroblasts",
            "Gemcitabine-Resistant Subclone", "Surviving / Proliferative Subclone"),
  mouse = c("Endothelial cells", "Fibroblasts", "Macrophages", "Neutrophils", "NK cells"))

read_cells <- function(species) {
  cells <- read.csv(file.path(DATA, paste0("PDAC_PDX_tsne_", species, "_cells.csv")),
                    stringsAsFactors = FALSE)
  cells$cell_type <- factor(cells$cell_type, levels = celltype_levels[[species]])
  cells$group     <- factor(cells$group, levels = c("con", "gem"))
  stopifnot(!anyNA(cells$cell_type), !anyNA(cells$group))
  cat(species, "cells:", nrow(cells), "\n"); print(table(cells$cell_type, cells$group))
  cells
}

# -- DimPlot(split.by = "group", group.by = "cell_type", label = TRUE, repel = TRUE) equivalent --
dim_plot_split <- function(cells, label.size = 5) {
  pt_size <- min(1583 / nrow(cells), 1)          # Seurat:::AutoPointSize()
  # Seurat::LabelClusters(): one label per cell type and condition, at the median
  # coordinates; cell types and conditions in order of first appearance in the object
  labels_loc <- do.call(rbind, lapply(unique(as.character(cells$cell_type)), function(ct) {
    d <- cells[cells$cell_type == ct, ]
    do.call(rbind, lapply(unique(as.character(d$group)), function(g) {
      data.frame(tSNE_1 = median(d$tSNE_1[d$group == g]),
                 tSNE_2 = median(d$tSNE_2[d$group == g]),
                 group = g, cell_type = ct)
    }))
  }))
  labels_loc$group <- factor(labels_loc$group, levels = levels(cells$group))

  p <- ggplot(cells, aes(tSNE_1, tSNE_2, colour = cell_type)) +
    geom_point(size = pt_size, stroke = 0.600075815011372) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(colour = NULL) +
    ggrepel::geom_text_repel(data = labels_loc,
                             aes(x = tSNE_1, y = tSNE_2, label = cell_type),
                             show.legend = FALSE, inherit.aes = FALSE,
                             size = label.size, color = "black",
                             seed = seed) +   # not set by Seurat; added for reproducibility
    cowplot::theme_cowplot() +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold")) + # FacetTheme()
    facet_wrap(facets = vars(group), ncol = nlevels(cells$group)) +
    theme(plot.title = element_text(hjust = 0.5))                         # CenterTitle()
  patchwork::wrap_plots(list(p), ncol = 1)    # DimPlot(combine = TRUE) returns a patchwork
}

save_png_svg <- function(plot, stem, width = 12, height = 6) {
  ggsave(paste0(stem, ".png"), plot = plot, width = width, height = height,
         dpi = 300, bg = "white")
  ggsave(paste0(stem, ".svg"), plot = plot, width = width, height = height,
         device = svglite::svglite, bg = "white")
  message("wrote ", stem, ".png / .svg")
}

human <- read_cells("human")
mouse <- read_cells("mouse")

# -- 02_PDX_scRNAseq.Rmd, chunk tsne-annotated (p_hum, p_mou) --
p_hum <- dim_plot_split(human, label.size = 5) +
  ggtitle("tSNE, human cells - annotated") + coord_fixed() + theme(legend.position = "none")
p_mou <- dim_plot_split(mouse, label.size = 5) +
  ggtitle("tSNE, mouse cells - annotated") + coord_fixed() + theme(legend.position = "none")

# -- 02_PDX_scRNAseq.Rmd, chunk save-tsne-annotated --
save_png_svg(p_hum, file.path(OUT, "FigureS9A_tsne_human_by_condition"),
             width = 11, height = 7)
save_png_svg(p_mou, file.path(OUT, "FigureS9C_tsne_mouse_by_condition"),
             width = 11, height = 7)

cat("Supplementary Figure S9A, S9C saved to", OUT, "\n")
