# ============================================================
# plot_figureS8_umap_multiplets.R
# Supplementary Figure S8: multiplets on the UMAP of each dataset
# (Cell Ranger v10, GRCh38 + GRCm39). For each dataset, three UMAPs of
# the same embedding with the multiplets of one method in red:
#   10x GEM (Cell Ranger) | Scrublet (seed 42) | multipletR method
#   Panel A  10x barnyard datasets: 5k_hgmm_3p, 10k_hgmm_3p_gemx,
#            hgmm_6k, hgmm_12k (2 x 2 datasets)
#   Panel B  PDX datasets: VCU-BC-037, VCU-BC-074, VCU-CO-063,
#            VCU-PC-065, VCU-PC-067 (3 rows of 2 datasets)
#
# The original redrew Seurat::DimPlot() from the saved Seurat objects
# (<dataset>_umap.rds). This script rebuilds a minimal Seurat object from
# the saved UMAP coordinates and the multiplet calls, and draws the plots
# with the same DimPlot() call.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript FigureS8/plot_figureS8_umap_multiplets.R
#
# Input (FigureS8/data/)
#   <dataset>_GRCm39_multiplet_calls.csv     one row per barcode: barcode,
#       tenx_multiplet (Cell Ranger call == Multiplet), scrublet_multiplet
#       (Scrublet, seed 42), our_multiplet (multipletR); TRUE/FALSE
#   <dataset>_GRCm39_umap_coordinates.csv    one row per barcode, in the
#       cell order of the Seurat object: barcode, umap_1, umap_2
#       NOT INCLUDED in this repository (see README); datasets without
#       this file are left empty, and the script stops if all are missing.
#
# Output (FigureS8/output/)
#   FigureS8A_umap_10x_benchmark_datasets.png / .svg
#   FigureS8B_umap_PDX_datasets.png / .svg
#   Figure_S8.png / .svg   (A over B, one page)
# ============================================================

pkgs <- c("Seurat", "SeuratObject", "Matrix", "ggplot2", "patchwork", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork); library(svglite) })

# -- find the repository root (the folder containing multipletR_manuscript.Rproj) --
find_root <- function(d = getwd()) {
  d <- normalizePath(d, winslash = "/", mustWork = FALSE)
  while (!file.exists(file.path(d, "multipletR_manuscript.Rproj"))) {
    if (dirname(d) == d) stop("Run this script from inside the multipletR_manuscript folder.")
    d <- dirname(d)
  }
  d
}
ROOT    <- find_root()
DATA    <- file.path(ROOT, "FigureS8", "data")
OUT_DIR <- file.path(ROOT, "FigureS8", "output")

# panel order + labels (as in the published figure: "10x GEM", "multipletR method")
METHODS <- c(tenx_multiplet = "10x GEM",
             scrublet_multiplet = "Scrublet",
             our_multiplet = "multipletR method")

BARNYARD <- c("5k_hgmm_3p", "10k_hgmm_3p_gemx", "hgmm_6k", "hgmm_12k")
PDX      <- c("VCU-BC-037", "VCU-BC-074", "VCU-CO-063", "VCU-PC-065", "VCU-PC-067")

coords_file <- function(sample) file.path(DATA, paste0(sample, "_GRCm39_umap_coordinates.csv"))
calls_file  <- function(sample) file.path(DATA, paste0(sample, "_GRCm39_multiplet_calls.csv"))

have_coords <- file.exists(coords_file(c(BARNYARD, PDX)))
if (!any(have_coords)) {
  stop("No UMAP coordinates in ", DATA, ": the files <dataset>_GRCm39_umap_coordinates.csv ",
       "are not included in this repository (see README, Supplementary Figure S8).")
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# --- rebuild a minimal Seurat object: saved UMAP embedding + multiplet calls ---
# (the original read <sample>_umap.rds, made by 02_make_multiplet_umaps_CR10_GRCm39.R)
load_umap_object <- function(sample) {
  coords <- read.csv(coords_file(sample), stringsAsFactors = FALSE)
  emb <- as.matrix(coords[, c("umap_1", "umap_2")])
  rownames(emb) <- coords$barcode
  # placeholder count matrix (one empty feature); DimPlot only needs the embedding
  counts <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                 dims = c(1L, nrow(emb)),
                                 dimnames = list("placeholder", coords$barcode))
  obj <- suppressWarnings(CreateSeuratObject(counts = counts, project = sample))
  obj[["umap"]] <- CreateDimReducObject(embeddings = emb, key = "umap_", assay = "RNA")

  ## --- join the multiplet calls on barcode (as in 02_make_multiplet_umaps_CR10_GRCm39.R) ---
  calls <- read.csv(calls_file(sample), stringsAsFactors = FALSE)
  rownames(calls) <- calls$barcode
  calls <- calls[colnames(obj), ]             # align to object cell order
  message("   ", sample, " barcode overlap: ", sum(!is.na(calls$barcode)), " / ", ncol(obj))

  for (m in names(METHODS)) {
    v <- calls[[m]]                            # logical TRUE/FALSE (may be NA)
    obj@meta.data[[m]] <- ifelse(is.na(v), "Unknown",
                                 ifelse(v, "Multiplet", "Singlet"))
  }
  obj
}

# --- one sample block: 3 highlighted UMAPs with a sample header --------------
sample_block <- function(sample) {
  if (!file.exists(coords_file(sample))) {
    warning("missing ", coords_file(sample)); return(patchwork::plot_spacer())
  }
  obj <- load_umap_object(sample)
  panels <- lapply(names(METHODS), function(m) {
    hl <- rownames(obj@meta.data)[obj@meta.data[[m]] == "Multiplet"]
    DimPlot(obj, cells.highlight = hl, cols = "grey85", cols.highlight = "red",
            sizes.highlight = 0.4, pt.size = 0.3) +
      NoLegend() +
      ggtitle(sprintf("%s  (n=%d)", METHODS[[m]], length(hl))) +
      theme(plot.title = element_text(size = 11, face = "bold"))
  })
  wrap_elements(
    wrap_plots(panels, nrow = 1) +
      # "\u2014" is an em dash, written as an escape so it also prints in a non-UTF-8 locale
      plot_annotation(title = paste0(sample, "  \u2014  CR10 / GRCm39   (multiplets in red)"),
                      theme = theme(plot.title = element_text(size = 12, face = "bold")))
  )
}

# --- Panel A: 4 barnyard datasets (2 x 2) ------------------------------------
A <- (sample_block(BARNYARD[1]) | sample_block(BARNYARD[2])) /
     (sample_block(BARNYARD[3]) | sample_block(BARNYARD[4])) +
     plot_annotation(title = "A   10x barnyard reference datasets",
                     theme = theme(plot.title = element_text(size = 16, face = "bold")))
ggsave(file.path(OUT_DIR, "FigureS8A_umap_10x_benchmark_datasets.png"), A, width = 24, height = 9, dpi = 200)
ggsave(file.path(OUT_DIR, "FigureS8A_umap_10x_benchmark_datasets.svg"), A, width = 24, height = 9, device = svglite::svglite)

# --- Panel B: 5 PDX datasets (2 per row) -------------------------------------
B <- (sample_block(PDX[1]) | sample_block(PDX[2])) /
     (sample_block(PDX[3]) | sample_block(PDX[4])) /
     (sample_block(PDX[5]) | patchwork::plot_spacer()) +
     plot_annotation(title = "B   PDX (VCU) datasets",
                     theme = theme(plot.title = element_text(size = 16, face = "bold")))
ggsave(file.path(OUT_DIR, "FigureS8B_umap_PDX_datasets.png"), B, width = 24, height = 13, dpi = 200)
ggsave(file.path(OUT_DIR, "FigureS8B_umap_PDX_datasets.svg"), B, width = 24, height = 13, device = svglite::svglite)

# --- One-page: A over B ------------------------------------------------------
# Canvas is ~square (24 x 22) so the UMAP panels keep their original width;
# heights c(9,13) match panel A (2 rows) vs panel B (3 rows).
onepage <- wrap_elements(A) / wrap_elements(B) + plot_layout(heights = c(9, 13))
ggsave(file.path(OUT_DIR, "Figure_S8.png"), onepage, width = 24, height = 22, dpi = 200)
ggsave(file.path(OUT_DIR, "Figure_S8.svg"), onepage, width = 24, height = 22, device = svglite::svglite)
message("saved panels + one-page (png/svg) in ", OUT_DIR)
