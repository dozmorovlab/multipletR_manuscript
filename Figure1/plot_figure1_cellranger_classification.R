# ============================================================
# plot_figure1_cellranger_classification.R
# Figure 1: PDX scRNA-seq overview and Cell Ranger (10x) multiplet
# classification in a 10x benchmark dataset vs. a PDX dataset.
#   Panel A  schematic (static image, drawn in Adobe Illustrator)
#   Panel B  hgmm_12k: mouse reads vs human reads, colored by 10x call
#   Panel C  hgmm_12k: percent mouse vs total reads (10% / 90% lines)
#   Panel D  VCU-PC-065: mouse reads vs human reads
#   Panel E  VCU-PC-065: percent mouse vs total reads
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript Figure1/plot_figure1_cellranger_classification.R
#
# Input (Figure1/data/)
#   hgmm_12k_GRCm39_barcode_reads_and_calls.csv     panels B, C
#   VCU-PC-065_GRCm39_barcode_reads_and_calls.csv   panels D, E
#   Figure1A_schematic.png                          panel A
#   (per-barcode human/mouse read counts and the Cell Ranger v10 call,
#    GRCh38 + GRCm39 reference)
#
# Output (Figure1/output/)
#   Figure_1.png, Figure_1.svg
# ============================================================

pkgs <- c("ggplot2", "gridExtra", "svglite", "png")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
library(ggplot2); library(gridExtra); library(grid); library(svglite); library(png)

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
DATA <- file.path(ROOT, "Figure1", "data")
OUT  <- file.path(ROOT, "Figure1", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

file_10x    <- file.path(DATA, "hgmm_12k_GRCm39_barcode_reads_and_calls.csv")
file_pdx    <- file.path(DATA, "VCU-PC-065_GRCm39_barcode_reads_and_calls.csv")
cartoon_png <- file.path(DATA, "Figure1A_schematic.png")

# -- load one dataset's per-barcode read data --
load_dataset <- function(file_path) {
  data <- read.csv(file_path, stringsAsFactors = FALSE)
  if ("hg19" %in% colnames(data)) {
    data$human_reads <- data$hg19; data$mouse_reads <- data$mm10
  } else if ("GRCh38" %in% colnames(data)) {
    data$human_reads <- data$GRCh38
    if ("GRCm39" %in% colnames(data)) data$mouse_reads <- data$GRCm39
    else if ("mm10" %in% colnames(data)) data$mouse_reads <- data$mm10
    else if ("mouse_reads" %in% colnames(data)) data$mouse_reads <- data$mouse_reads
  }
  data$total_reads <- data$human_reads + data$mouse_reads
  data$pct_mouse   <- (data$mouse_reads / data$total_reads) * 100
  data <- data[data$total_reads >= 500, ]
  data$Species <- "Unknown"
  if ("call" %in% colnames(data)) {
    data$Species[data$call %in% c("GRCh38", "hg19")] <- "Human"
    data$Species[data$call %in% c("GRCm39", "mm10")] <- "Mouse"
    data$Species[tolower(data$call) == "multiplet"]  <- "Multiplet"
  }
  data
}

data_10x <- load_dataset(file_10x)
data_pdx <- load_dataset(file_pdx)

species_colors <- c("Human"="#3366CC","Mouse"="#33AA33","Multiplet"="#FF6600","Unknown"="#999999")
species_labels <- c("Human"="Human Singlets","Mouse"="Mouse Singlets","Multiplet"="10X Multiplets")

theme_panel <- theme_minimal() +
  theme(axis.title = element_text(size = 17),
        axis.text  = element_text(size = 13),
        legend.position = "none", panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        plot.margin = margin(5, 22, 5, 8))   # right margin fits the last x tick label

# -- Panels B-E --
# B: hgmm_12k mouse vs human (carries the in-plot legend)
plot_B <- ggplot(data_10x, aes(human_reads, mouse_reads, color = Species)) +
  geom_point(alpha = 0.4, size = 0.5) +
  scale_color_manual(values = species_colors, labels = species_labels,
                     breaks = c("Human","Mouse","Multiplet")) +
  labs(x = "Human Reads", y = "Mouse Reads") + theme_panel +
  scale_x_continuous(breaks = c(0, 20000, 40000, 60000, 80000)) +
  coord_cartesian(xlim = c(0, NA), ylim = c(0, NA)) +
  theme(legend.position   = c(0.97, 0.97),
        legend.justification = c(1, 1),
        legend.direction  = "vertical",
        legend.title      = element_blank(),
        legend.text       = element_text(size = 9),
        legend.key.size   = unit(8, "pt"),
        legend.spacing.y  = unit(1, "pt"),
        legend.background = element_rect(fill = "white", colour = "grey60", linewidth = 0.4),
        legend.margin     = margin(2, 3, 2, 3)) +
  guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1), ncol = 1))

plot_C <- ggplot(data_10x, aes(total_reads, pct_mouse, color = Species)) +
  geom_point(alpha = 0.4, size = 0.5) + scale_color_manual(values = species_colors) +
  geom_hline(yintercept = c(10, 90), linetype = "dashed", color = "red", linewidth = 0.7) +
  labs(x = "Total Reads", y = "Percent Mouse (%)") + theme_panel +
  scale_x_continuous(breaks = c(0, 20000, 40000, 60000, 80000)) +
  coord_cartesian(xlim = c(0, NA), ylim = c(0, 100))

plot_D <- ggplot(data_pdx, aes(human_reads, mouse_reads, color = Species)) +
  geom_point(alpha = 0.4, size = 0.5) + scale_color_manual(values = species_colors) +
  labs(x = "Human Reads", y = "Mouse Reads") + theme_panel +
  coord_cartesian(xlim = c(0, NA), ylim = c(0, NA))

plot_E <- ggplot(data_pdx, aes(total_reads, pct_mouse, color = Species)) +
  geom_point(alpha = 0.4, size = 0.5) + scale_color_manual(values = species_colors) +
  geom_hline(yintercept = c(10, 90), linetype = "dashed", color = "red", linewidth = 0.7) +
  labs(x = "Total Reads", y = "Percent Mouse (%)") + theme_panel +
  coord_cartesian(xlim = c(0, NA), ylim = c(0, 100))

pB <- arrangeGrob(plot_B, top = textGrob("B", x = 0.02, hjust = 0, gp = gpar(fontsize = 24, fontface = "bold")))
pC <- arrangeGrob(plot_C, top = textGrob("C", x = 0.02, hjust = 0, gp = gpar(fontsize = 24, fontface = "bold")))
pD <- arrangeGrob(plot_D, top = textGrob("D", x = 0.02, hjust = 0, gp = gpar(fontsize = 24, fontface = "bold")))
pE <- arrangeGrob(plot_E, top = textGrob("E", x = 0.02, hjust = 0, gp = gpar(fontsize = 24, fontface = "bold")))

row_10x <- textGrob("10x (hgmm_12k)",   rot = 90, gp = gpar(fontsize = 16, fontface = "bold"))
row_pdx <- textGrob("PDX (VCU-PC-065)", rot = 90, gp = gpar(fontsize = 16, fontface = "bold"))

be_block <- arrangeGrob(
  row_10x, pB, pC,
  row_pdx, pD, pE,
  layout_matrix = rbind(c(1, 2, 3), c(4, 5, 6)),
  widths = c(0.85, 5, 5), heights = c(5, 5))

# -- Panel A: schematic (static image drawn in Illustrator, not generated by code) --
cartoon_img     <- readPNG(cartoon_png)
panelA          <- rasterGrob(cartoon_img, interpolate = TRUE)
panelA_lettered <- arrangeGrob(
  panelA, top = textGrob("A", x = 0.02, hjust = 0, gp = gpar(fontsize = 24, fontface = "bold")))

# -- combine: A on the left, B-E block on the right --
figure1 <- arrangeGrob(panelA_lettered, be_block, ncol = 2, widths = c(1, 1.3))

# -- save PNG + SVG --
ggsave(file.path(OUT, "Figure_1.png"), figure1, width = 17, height = 8, dpi = 300, bg = "white")
svglite(file.path(OUT, "Figure_1.svg"), width = 17, height = 8)
grid.draw(figure1); invisible(dev.off())

cat("Figure 1 saved to", OUT, "\n")
