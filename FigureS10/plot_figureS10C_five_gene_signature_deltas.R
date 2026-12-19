# ============================================================
# plot_figureS10C_five_gene_signature_deltas.R
# Supplementary Figure S10C: effect of multiplet removal on the 5-gene
# gemcitabine sensitivity signature (SLC46A1, PCSK1N, KRT7, CAV2, LDHA) in
# the human Gemcitabine-Resistant Subclone of the PDAC PDX data
# (Hou et al. 2023), gem vs con.
#   Top row     delta log2FC          = <scenario>_avg_log2FC - all_avg_log2FC
#   Bottom row  delta -log10(p_val)   = -log10(<scenario>_p_val) - -log10(all_p_val)
#   one bar per removal scenario (10x, multipletR, Scrublet multiplets removed)
#
# This script only plots: the differential expression statistics of the five
# genes are read from Supplementary Table S11 (sheet "Gemcitabine-Resistant
# Subclone"; Seurat FindMarkers(), Wilcoxon, gem vs con, all cells and after
# removing each method's multiplets). The deltas are simple differences
# computed here, as in the original plotting code.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run
#             Rscript FigureS10/plot_figureS10C_five_gene_signature_deltas.R
#
# Input (FigureS10/data/)
#   SuppTableS11_DE_human_GemResistant_5genes.csv   the five gene rows of
#     Supplementary Table S11, sheet "Gemcitabine-Resistant Subclone", all
#     columns (gene; all_*, no10x_*, nomultipletR_*, noScrublet_* statistics)
#
# Output (FigureS10/output/)
#   FigureS10C_five_gene_deltas.png / .svg
#   FigureS10C_five_gene_deltas_values.csv   the plotted values
# ============================================================

pkgs <- c("dplyr", "tidyr", "tibble", "purrr", "ggplot2", "scales", "svglite", "ragg")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
  library(scales)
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
DATA <- file.path(ROOT, "FigureS10", "data")
OUT  <- file.path(ROOT, "FigureS10", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

params_list <- list(
  de_csv    = "SuppTableS11_DE_human_GemResistant_5genes.csv",
  de_sheet  = "Gemcitabine-Resistant Subclone",   # sheet of Supplementary Table S11; used in the title
  genes     = c("SLC46A1", "PCSK1N", "KRT7", "CAV2", "LDHA"),
  scenarios = c(no10x = "10x", nomultipletR = "multipletR", noScrublet = "Scrublet"),
  baseline  = "all",
  seed      = 42
)
set.seed(params_list$seed)

method_colors <- c("10x" = "#1B75BB", "multipletR" = "#E4572E", "Scrublet" = "#2E9E5B")

## Save a ggplot as PNG + SVG (06_Venn_UpSet_GenePanel.Rmd, chunk helpers-io) -------
save_png_svg <- function(plot, stem, width = 8, height = 7) {
  png_device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else NULL
  if (is.null(png_device)) {
    ggsave(paste0(stem, ".png"), plot, width = width, height = height,
           dpi = 300, bg = "white")
  } else {
    ggsave(paste0(stem, ".png"), plot, width = width, height = height,
           dpi = 300, bg = "white", device = png_device)
  }
  ggsave(paste0(stem, ".svg"), plot, width = width, height = height,
         device = svglite::svglite, bg = "white")
  message("wrote ", stem, ".png / .svg")
  invisible(paste0(stem, c(".png", ".svg")))
}

# ── Read the five genes (chunk read-de) ─────────────────────────────────
de <- read.csv(file.path(DATA, params_list$de_csv), stringsAsFactors = FALSE,
               check.names = FALSE)

missing_genes <- setdiff(params_list$genes, de$gene)
if (length(missing_genes)) {
  warning("not in the sheet: ", paste(missing_genes, collapse = ", "))
}
genes_present <- intersect(params_list$genes, de$gene)
cat("genes found:", length(genes_present), "of", length(params_list$genes), "\n")

# ── Deltas (chunk compute-gene-deltas) ──────────────────────────────────
## p-value floor for p-values that underflowed to 0. The original computed it over the
## whole sheet (13,056 genes); that sheet has no zero p-values, so the floor is never
## applied and computing it over the five extracted genes gives the same plot.
p_cols <- c(paste0(params_list$baseline, "_p_val"),
            paste0(names(params_list$scenarios), "_p_val"))
all_p  <- unlist(de[, intersect(p_cols, colnames(de))], use.names = FALSE)
pos_p  <- all_p[is.finite(all_p) & all_p > 0]
p_floor <- if (length(pos_p)) min(pos_p) / 10 else .Machine$double.xmin
n_floored <- sum(is.finite(all_p) & all_p == 0, na.rm = TRUE)
cat("p-value floor:", format(p_floor, digits = 3),
    "| zero p-values floored:", n_floored, "\n")

nlog10 <- function(p) {
  p <- as.numeric(p)
  p[is.finite(p) & p == 0] <- p_floor
  -log10(p)
}

sub <- de %>% filter(gene %in% genes_present)

gene_deltas <- map_dfr(names(params_list$scenarios), function(sc) {
  tibble(
    gene         = sub$gene,
    method       = params_list$scenarios[[sc]],
    all_log2FC   = as.numeric(sub[[paste0(params_list$baseline, "_avg_log2FC")]]),
    scen_log2FC  = as.numeric(sub[[paste0(sc, "_avg_log2FC")]]),
    all_p_val    = as.numeric(sub[[paste0(params_list$baseline, "_p_val")]]),
    scen_p_val   = as.numeric(sub[[paste0(sc, "_p_val")]])
  )
}) %>%
  mutate(
    delta_log2FC = scen_log2FC - all_log2FC,
    delta_nlogP  = nlog10(scen_p_val) - nlog10(all_p_val),
    # a p-value that underflowed to 0 was replaced by the floor. If BOTH values were
    # floored the delta is exactly 0 by construction - that means "both p-values are
    # beyond floating-point resolution", NOT "significance did not change".
    all_p_floored  = is.finite(all_p_val)  & all_p_val  == 0,
    scen_p_floored = is.finite(scen_p_val) & scen_p_val == 0,
    any_p_floored  = all_p_floored | scen_p_floored,
    gene   = factor(gene, levels = params_list$genes),
    method = factor(method, levels = unname(params_list$scenarios))
  ) %>%
  arrange(gene, method)

write.csv(gene_deltas, file.path(OUT, "FigureS10C_five_gene_deltas_values.csv"),
          row.names = FALSE)

# ── Gene panel (chunk gene-panel) ───────────────────────────────────────
panel_df <- gene_deltas %>%
  select(gene, method, delta_log2FC, delta_nlogP, any_p_floored) %>%
  pivot_longer(c(delta_log2FC, delta_nlogP),
               names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(metric, levels = c("delta_log2FC", "delta_nlogP"),
                         labels = c("Delta log2FC",
                                    "Delta -log10(p_val)")),
         # asterisk marks a delta computed from at least one floored p-value
         flagged = any_p_floored & metric == "Delta -log10(p_val)",
         bar_label = paste0(sprintf("%+.2f", value), ifelse(flagged, "*", "")))

p_panel <- ggplot(panel_df, aes(x = method, y = value, fill = method)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_col(width = 0.7, colour = "grey25", linewidth = 0.25) +
  geom_text(aes(label = bar_label, vjust = ifelse(value >= 0, -0.35, 1.25)),
            size = 2.7, colour = "grey20") +
  # 2 rows (metrics) x 5 columns (genes); y scale is shared within a row so genes
  # are comparable, and free between rows because the units differ
  facet_grid(metric ~ gene, scales = "free_y", switch = "y") +
  scale_fill_manual(values = method_colors) + # , name = "multiplets removed"
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.18))) +
  labs(
    title = paste0("Effect of multiplet removal on five genes - ", params_list$de_sheet),
    x = NULL, y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        strip.placement = "outside",
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text.y.left = element_text(angle = 90, face = "bold"),
        strip.text.x = element_text(face = "bold.italic"),
        panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 40, hjust = 1))
save_png_svg(p_panel, file.path(OUT, "FigureS10C_five_gene_deltas"),
             width = 10, height = 6)

print(as.data.frame(gene_deltas %>% select(gene, method, delta_log2FC, delta_nlogP)))
cat("Supplementary Figure S10C saved to", OUT, "\n")
