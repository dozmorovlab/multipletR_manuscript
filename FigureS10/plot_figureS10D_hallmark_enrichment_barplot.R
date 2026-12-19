# ============================================================
# plot_figureS10D_hallmark_enrichment_barplot.R
# Supplementary Figure S10D: hypergeometric enrichment, in the mouse hallmark
# (MSigDB MH) gene sets, of the genes that became more significant AND more
# upregulated (group up_sig_up_fc) in the mouse gem vs con comparison
# (all cells) after removing the 10x, multipletR or Scrublet multiplets
# (PDAC PDX data, Hou et al. 2023).
#   Top 5 gene sets by p-value in the multipletR (nomultipletR) run,
#   -log10(p) per removal scenario; numbers = overlapping genes;
#   dashed line = p 0.05.
#
# This script only plots: the enrichment results are read from the workbook
# written by 07_Enrichment_hallmark.Rmd. The ranking, top-5 selection and
# completion of missing bars below are the original plotting-chunk code.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run
#             Rscript FigureS10/plot_figureS10D_hallmark_enrichment_barplot.R
#
# Input (FigureS10/data/)
#   PDAC_PDX_mouse_hallmark_enrichment.xlsx   sheet "up_sig_up_fc": one row
#     per method and gene set with >= 1 overlapping gene (method, group,
#     gene_set, n_universe, query_size, set_size, overlap, expected,
#     fold_enrichment, p_value, genes, FDR); sheets "down_sig_down_fc"
#     and "query_sizes" are not plotted
#
# Output (FigureS10/output/)
#   FigureS10D_hallmark_enrichment_up_sig_up_fc.png / .svg
# ============================================================

pkgs <- c("readxl", "dplyr", "tidyr", "tibble", "stringr", "ggplot2", "scales",
          "svglite", "ragg")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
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
  enrichment_xlsx = "PDAC_PDX_mouse_hallmark_enrichment.xlsx",
  # caller labels, in plotting order
  sheets = c(mouse_no10x        = "no10x",
             mouse_nomultipletR = "nomultipletR",
             mouse_noScrublet   = "noScrublet"),
  # gene group(s) to draw; the original also drew "down_sig_down_fc" (not in the figure)
  groups = c("up_sig_up_fc"),
  # --- reporting ----------------------------------------------------------------
  sort_by_method = "nomultipletR",
  n_top          = 5,
  # if the sorting run has fewer than n_top gene sets with any overlap, fill the
  # remaining slots with the best sets from the other callers
  pad_top        = TRUE,
  p_threshold    = 0.05,
  seed           = 42
)
set.seed(params_list$seed)

method_colors <- c(no10x = "#1B75BB", nomultipletR = "#E4572E", noScrublet = "#2E9E5B")

save_png_svg <- function(plot, stem, width = 9, height = 6) {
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

## Prettify MSigDB names for the figure (07_Enrichment_hallmark.Rmd, chunk helpers-enrichment)
pretty_set_name <- function(x) {
  x %>% str_remove("^HALLMARK_") %>% str_replace_all("_", " ") %>% str_to_title() %>%
    # keep well-known acronyms upper-case
    str_replace_all(c("Tnfa" = "TNFA", "Nfkb" = "NF-kB", "Il6" = "IL6", "Il2" = "IL2",
                      "Stat3" = "STAT3", "Stat5" = "STAT5", "Jak" = "JAK",
                      "Kras" = "KRAS", "Myc" = "MYC", "Tgf" = "TGF", "Wnt" = "WNT",
                      "Mtorc1" = "MTORC1", "Pi3k" = "PI3K", "Akt" = "AKT",
                      "Mtor" = "MTOR", "E2f" = "E2F", "G2m" = "G2M", "Dna" = "DNA",
                      "Uv" = "UV", "P53" = "P53", "Interferon" = "IFN"))
}

## Grouped barplot: -log10(p) on X, gene sets on Y, one bar per caller (chunk helpers-plot)
plot_enrichment <- function(df_top, group_name, methods, n_padded = 0L) {
  df_top <- df_top %>%
    mutate(method = factor(method, levels = methods),
           set_label = factor(pretty_set_name(gene_set),
                              levels = rev(unique(pretty_set_name(gene_set)))))

  ggplot(df_top, aes(x = nlogp, y = set_label, fill = method)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75,
             colour = "grey30", linewidth = 0.2) +
    geom_vline(xintercept = -log10(params_list$p_threshold),
               linetype = "dashed", colour = "grey35", linewidth = 0.4) +
    geom_text(aes(label = ifelse(overlap > 0, overlap, "")),
              position = position_dodge(width = 0.8), hjust = -0.25, size = 2.8,
              colour = "grey25") +
    scale_fill_manual(values = method_colors) + # , name = "multiplets removed")
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(
      title = paste0("Hallmark enrichment of ", group_name, " genes"), # , " genes (mouse)"
      x = expression(-log[10]~"(hypergeometric p-value)"), y = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          panel.grid.major.y = element_blank(),
          plot.subtitle = element_text(size = 9, colour = "grey30"))
}

# ── Read the enrichment results (written by chunk write-enrichment) ─────
path <- file.path(DATA, params_list$enrichment_xlsx)
stopifnot(file.exists(path))
enrichment <- bind_rows(lapply(params_list$groups, function(g) {
  readxl::read_excel(path, sheet = g)
}))

# ── Figures (chunk figures) ─────────────────────────────────────────────
methods <- unname(params_list$sheets)
plots <- list()

for (g in params_list$groups) {
  sub <- enrichment %>% filter(group == g)
  if (nrow(sub) == 0) { message("skipping figure for ", g, " - no results"); next }

  ranking <- sub %>% filter(method == params_list$sort_by_method) %>% arrange(p_value)
  if (nrow(ranking) == 0) {
    # fall back to the best p-value across callers if the sorting run has no results
    message("no ", params_list$sort_by_method, " results for ", g,
            "; ranking by best p-value across callers instead")
    ranking <- sub %>% group_by(gene_set) %>% slice_min(p_value, n = 1) %>% ungroup() %>%
      arrange(p_value)
  }
  top_sets <- head(ranking$gene_set, params_list$n_top)
  # A small query can leave the sorting run with fewer than n_top gene sets that have
  # any overlap. Pad with the best remaining sets from the other callers so the figure
  # is not short.
  n_padded <- 0L
  if (params_list$pad_top && length(top_sets) < params_list$n_top) {
    extra <- sub %>% filter(!gene_set %in% top_sets) %>%
      group_by(gene_set) %>% slice_min(p_value, n = 1, with_ties = FALSE) %>%
      ungroup() %>% arrange(p_value) %>%
      head(params_list$n_top - length(top_sets)) %>% pull(gene_set)
    n_padded <- length(extra)
    top_sets <- c(top_sets, extra)
  }

  df_top <- sub %>%
    filter(gene_set %in% top_sets) %>%
    select(gene_set, method, p_value, FDR, overlap, set_size, query_size,
           fold_enrichment) %>%
    # a gene set with no overlap in one caller has no row: give it p = 1 so the bar
    # is drawn at zero height instead of silently disappearing
    complete(gene_set = top_sets, method = methods,
             fill = list(p_value = 1, FDR = 1, overlap = 0L)) %>%
    mutate(nlogp = -log10(p_value),
           gene_set = factor(gene_set, levels = top_sets)) %>%
    arrange(gene_set, method)

  p <- plot_enrichment(df_top, g, methods, n_padded = n_padded)
  plots[[g]] <- p
  save_png_svg(p, file.path(OUT, paste0("FigureS10D_hallmark_enrichment_", g)),
               width = 6, height = 6)

  print(as.data.frame(df_top %>% mutate(across(c(p_value, FDR), ~ signif(.x, 3)))))
}

cat("Supplementary Figure S10D saved to", OUT, "\n")
