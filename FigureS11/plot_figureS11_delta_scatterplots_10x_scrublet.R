# ============================================================
# plot_figureS11_delta_scatterplots_10x_scrublet.R
# Supplementary Figure S11: effect of removing 10x (Cell Ranger) or Scrublet
# multiplets on the gemcitabine vs control differential expression of all
# cells combined per condition (PDAC PDX data, Hou et al. 2023).
#   Panel A  human cells, 10x multiplets removed
#   Panel B  mouse cells, 10x multiplets removed
#   Panel C  human cells, Scrublet multiplets removed
#   Panel D  mouse cells, Scrublet multiplets removed
# The multipletR version of the same plots is Figure 4C-D.
# X axis: change in avg_log2FC, Y axis: change in -log10(p_val_adj),
# both "no multiplets" minus "all cells". Colored genes changed on both
# axes beyond the thresholds (|delta log2FC| > 0.1, |delta -log10 p| > 1);
# black genes are the top/bottom 5 per axis among the remaining genes.
#
# This script only plots: the differential expression statistics are
# read from Supplementary Tables S10 (human) and S12 (mouse), which hold
# Seurat FindMarkers() (Wilcoxon) results for all cells and after
# removing the 10x, multipletR or Scrublet multiplets.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run
#             Rscript FigureS11/plot_figureS11_delta_scatterplots_10x_scrublet.R
#
# Input (Figure4/data/; the same workbooks as Figure 4C-D, not duplicated here)
#   SuppTableS10_DE_human_all_cells.xlsx   sheet "bulk_gem_vs_con"   panels A, C
#   SuppTableS12_DE_mouse_all_cells.xlsx   sheet "bulk_gem_vs_con"   panels B, D
#
# Output (FigureS11/output/)
#   FigureS11A_delta_scatter_human_10x.png / .svg
#   FigureS11B_delta_scatter_mouse_10x.png / .svg
#   FigureS11C_delta_scatter_human_Scrublet.png / .svg
#   FigureS11D_delta_scatter_mouse_Scrublet.png / .svg
#   FigureS11_delta_scatter_summary.csv   genes per color group
# ============================================================

pkgs <- c("readxl", "dplyr", "purrr", "tibble", "ggplot2", "ggrepel", "scales", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(dplyr); library(purrr); library(tibble)
  library(ggplot2); library(ggrepel); library(scales)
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
DATA <- file.path(ROOT, "Figure4", "data")     # Supplementary Tables S10 and S12, shared with Figure 4
OUT  <- file.path(ROOT, "FigureS11", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

params_list <- list(
  de_xlsx  = c(human = "SuppTableS10_DE_human_all_cells.xlsx",
               mouse = "SuppTableS12_DE_mouse_all_cells.xlsx"),
  # scenario column prefix -> method name used in file names and titles
  methods  = c(no10x = "10x", noScrublet = "Scrublet"),
  baseline = "all",
  # --- delta thresholds ---------------------------------------------------------
  thr_log2FC   = 0.1,
  thr_nlogP    = 1,
  require_both = TRUE,
  n_label      = 5,
  # axis extremes: top n and bottom n of delta_log2FC and of delta_nlogP -> black
  n_extreme    = 5,
  # "unchanged" = extremes are picked only among genes that did NOT cross both
  # thresholds, so the colored groups are labelled first
  extreme_pool = "unchanged",
  # --- output ------------------------------------------------------------------
  fig_width    = 8,
  fig_height   = 7,
  use_unicode_arrows = TRUE,
  seed         = 42
)
panel_of <- c("human|no10x" = "FigureS11A", "mouse|no10x" = "FigureS11B",
              "human|noScrublet" = "FigureS11C", "mouse|noScrublet" = "FigureS11D")
set.seed(params_list$seed)

# ── Group levels, colors and legend labels ──────────────────────────────
## Group levels, colours and legend glyphs (identical to step 04) ----------------
arrow_up   <- if (params_list$use_unicode_arrows) "\u2191" else "up "
arrow_down <- if (params_list$use_unicode_arrows) "\u2193" else "down "

## quadrant levels: the threshold-based classification (used for counting)
grp_levels <- c("up_sig_up_fc", "down_sig_down_fc", "up_sig_down_fc",
                "down_sig_up_fc", "unchanged")

## plotting levels: quadrants plus the axis-extreme overlay, which is drawn on top
plot_levels <- c("up_sig_up_fc", "down_sig_down_fc", "up_sig_down_fc",
                 "down_sig_up_fc", "axis_extreme", "unchanged")

grp_labels <- c(
  up_sig_up_fc     = paste0(arrow_up,   " sig ", arrow_up,   " logFC"),
  down_sig_down_fc = paste0(arrow_down, " sig ", arrow_down, " logFC"),
  up_sig_down_fc   = paste0(arrow_up,   " sig ", arrow_down, " logFC"),
  down_sig_up_fc   = paste0(arrow_down, " sig ", arrow_up,   " logFC"),
  axis_extreme     = paste0("extreme delta (top/bottom ", params_list$n_extreme,
                            " per axis",
                            if (identical(params_list$extreme_pool, "unchanged"))
                              ", of the rest" else "", ")"),
  unchanged        = "no coordinated change"
)

grp_colors <- c(
  up_sig_up_fc     = "#E74C3C",   # red    - more significant, larger effect
  down_sig_down_fc = "#2E6DB4",   # blue   - less significant, smaller effect
  up_sig_down_fc   = "#8E44AD",   # purple - more significant, smaller effect
  down_sig_up_fc   = "#1E8E6A",   # green  - less significant, larger effect
  axis_extreme     = "#000000",   # black  - most extreme delta on either axis
  unchanged        = "#D0D0D0"    # light grey
)

# ── Deltas, quadrant classification, labels ─────────────────────────────
## -log10 with a floor for adjusted p-values that underflow to exactly 0 ---------
nlog10_floored <- function(p) {
  p <- as.numeric(p)
  pos <- p[is.finite(p) & p > 0]
  floor_p <- if (length(pos)) min(pos) / 10 else .Machine$double.xmin
  n_floored <- sum(is.finite(p) & p == 0, na.rm = TRUE)
  p[is.finite(p) & p == 0] <- floor_p
  list(value = -log10(p), floor_p = floor_p, n_floored = n_floored)
}

## Per-gene deltas of one scenario against the all-cells baseline ----------------
compute_deltas <- function(df, scenario, baseline = params_list$baseline) {
  cols <- c(fc_a = paste0(baseline, "_avg_log2FC"), p_a = paste0(baseline, "_p_val_adj"),
            fc_b = paste0(scenario, "_avg_log2FC"), p_b = paste0(scenario, "_p_val_adj"))
  if (!all(cols %in% colnames(df))) return(NULL)

  a <- nlog10_floored(df[[cols[["p_a"]]]])
  b <- nlog10_floored(df[[cols[["p_b"]]]])

  out <- tibble(
    gene            = as.character(df$gene),
    all_avg_log2FC  = as.numeric(df[[cols[["fc_a"]]]]),
    all_nlogP       = a$value,
    scen_avg_log2FC = as.numeric(df[[cols[["fc_b"]]]]),
    scen_nlogP      = b$value
  ) %>%
    mutate(delta_log2FC = scen_avg_log2FC - all_avg_log2FC,
           delta_nlogP  = scen_nlogP - all_nlogP)

  n_total   <- nrow(out)
  out_clean <- out %>% filter(is.finite(delta_log2FC), is.finite(delta_nlogP))
  attr(out_clean, "qc") <- list(
    n_genes = n_total, n_dropped_na = n_total - nrow(out_clean),
    n_floored = a$n_floored + b$n_floored,
    floor_all = a$floor_p, floor_scen = b$floor_p
  )
  out_clean
}

## Quadrant assignment ----------------------------------------------------------
classify_deltas <- function(d, thr_fc = params_list$thr_log2FC,
                            thr_p = params_list$thr_nlogP,
                            require_both = params_list$require_both) {
  fc_up <- d$delta_log2FC >  thr_fc; fc_dn <- d$delta_log2FC < -thr_fc
  p_up  <- d$delta_nlogP  >  thr_p;  p_dn  <- d$delta_nlogP  < -thr_p
  combine <- if (require_both) `&` else `|`
  d$group <- factor(
    dplyr::case_when(
      combine(p_up, fc_up) ~ "up_sig_up_fc",
      combine(p_dn, fc_dn) ~ "down_sig_down_fc",
      combine(p_up, fc_dn) ~ "up_sig_down_fc",
      combine(p_dn, fc_up) ~ "down_sig_up_fc",
      TRUE                 ~ "unchanged"
    ),
    levels = grp_levels
  )
  d
}

## Up to n genes per coloured group, ranked by BOTH deltas -----------------------
pick_labels <- function(d, n = params_list$n_label) {
  d %>%
    filter(group != "unchanged") %>%
    group_by(group) %>%
    mutate(rank_sum = rank(-abs(delta_log2FC), ties.method = "min") +
                      rank(-abs(delta_nlogP),  ties.method = "min")) %>%
    slice_min(rank_sum, n = n, with_ties = FALSE) %>%
    ungroup()
}

## Axis extremes: top n and bottom n on EACH axis separately ---------------------
## Runs AFTER classify_deltas() and, with pool = "unchanged", only on the genes the
## quadrant classification left over - so the four coloured groups are labelled first
## and the black overlay marks the largest remaining shifts. A gene qualifies by one
## axis alone, which is why these genes can sit inside the grey band of the other axis.
## Up to 4 * n genes, fewer when the same gene wins several rules; `extreme_reason`
## records every rule it satisfied.
flag_axis_extremes <- function(d, n = params_list$n_extreme,
                               pool = params_list$extreme_pool) {
  stopifnot(pool %in% c("unchanged", "all"), "group" %in% colnames(d))
  cand <- if (pool == "unchanged") filter(d, group == "unchanged") else d

  if (nrow(cand) == 0) {
    reasons <- tibble(gene = character(0), extreme_reason = character(0))
  } else {
    rules <- list(
      "max delta_log2FC" = cand %>% slice_max(delta_log2FC, n = n, with_ties = FALSE),
      "min delta_log2FC" = cand %>% slice_min(delta_log2FC, n = n, with_ties = FALSE),
      "max delta_nlogP"  = cand %>% slice_max(delta_nlogP,  n = n, with_ties = FALSE),
      "min delta_nlogP"  = cand %>% slice_min(delta_nlogP,  n = n, with_ties = FALSE)
    )
    reasons <- imap_dfr(rules, ~ tibble(gene = .x$gene, reason = .y)) %>%
      group_by(gene) %>%
      summarise(extreme_reason = paste(reason, collapse = "; "), .groups = "drop")
  }

  d %>%
    left_join(reasons, by = "gene") %>%
    mutate(is_axis_extreme = !is.na(extreme_reason),
           # quadrant assignment is kept in `group`; `group_plot` adds the overlay so
           # the legend counts stay mutually exclusive and sum to the genes plotted
           group_plot = factor(ifelse(is_axis_extreme, "axis_extreme",
                                      as.character(group)),
                               levels = plot_levels))
}

# ── Plot helpers ────────────────────────────────────────────────────────
sanitize_name <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}

## Delta scatterplot with count-annotated legend ---------------------------------
plot_delta_scatter <- function(d, species, method, qc) {
  counts <- table(d$group_plot)[plot_levels]
  counts[is.na(counts)] <- 0
  legend_labels <- setNames(
    sprintf("%s (n = %s)", grp_labels[plot_levels], comma(as.integer(counts))),
    plot_levels
  )
  # labels: top n per quadrant (by both deltas) plus every axis-extreme gene
  lab <- bind_rows(pick_labels(filter(d, !is_axis_extreme)),
                   filter(d, is_axis_extreme)) %>%
    distinct(gene, .keep_all = TRUE)

  ggplot(d, aes(x = delta_log2FC, y = delta_nlogP, colour = group_plot)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_hline(yintercept = c(-1, 1) * params_list$thr_nlogP,
               linetype = "dashed", colour = "grey55", linewidth = 0.3) +
    geom_vline(xintercept = c(-1, 1) * params_list$thr_log2FC,
               linetype = "dashed", colour = "grey55", linewidth = 0.3) +
    # drawing order: grey, then quadrant colours, then the black extremes on top
    geom_point(data = filter(d, group_plot == "unchanged"), size = 1.1, alpha = 0.5) +
    geom_point(data = filter(d, !group_plot %in% c("unchanged", "axis_extreme")),
               size = 1.8, alpha = 0.9) +
    geom_point(data = filter(d, group_plot == "axis_extreme"), size = 2.4, alpha = 1) +
    ggrepel::geom_text_repel(
      data = lab, aes(label = gene), size = 3.2, fontface = "italic",
      show.legend = FALSE, max.overlaps = Inf, box.padding = 0.4,
      min.segment.length = 0, segment.size = 0.25, seed = params_list$seed
    ) +
    scale_colour_manual(values = grp_colors, labels = legend_labels,
                        breaks = plot_levels, drop = FALSE, name = NULL) +
    # two rows: a single row of five count-annotated labels is clipped at this width
    guides(colour = guide_legend(nrow = 2, byrow = TRUE,
                                 override.aes = list(size = 3, alpha = 1))) +
    labs(
      title    = sprintf("%s, all cells (bulk): effect of removing %s multiplets",
                         species, method),
      # subtitle = sprintf(
      #   "delta = (no %s) - (all cells); thresholds |log2FC| > %s, |-log10 p_adj| > %s; %s genes plotted%s",
      #   method, params_list$thr_log2FC, params_list$thr_nlogP, comma(nrow(d)),
      #   if (qc$n_dropped_na > 0)
      #     sprintf(", %s with undefined delta excluded", comma(qc$n_dropped_na)) else ""
      # ),
      x = expression(Delta~"avg_log2FC  (no multiplets - all cells)"),
      y = expression(Delta~-log[10]~"(p_val_adj)  (no multiplets - all cells)")
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          legend.text = element_text(size = 9),
          plot.subtitle = element_text(size = 9, colour = "grey30"),
          panel.grid.minor = element_blank())
}

save_png_svg <- function(plot, stem, width = params_list$fig_width,
                         height = params_list$fig_height) {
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
  invisible(paste0(stem, c(".png", ".svg")))
}

# ── Read the differential expression statistics (Supplementary Tables S10, S12) ──
de_bulk_list <- map(names(params_list$de_xlsx), function(species) {
  path <- file.path(DATA, params_list$de_xlsx[[species]])
  stopifnot(file.exists(path))
  readxl::read_excel(path, sheet = "bulk_gem_vs_con", guess_max = 100000) %>%
    as.data.frame()
}) %>% setNames(names(params_list$de_xlsx))

# ── Delta scatterplots ──────────────────────────────────────────────────
summary_rows <- list()
delta_store  <- list()

for (species in names(de_bulk_list)) {
  merged <- de_bulk_list[[species]]
  if (is.null(merged)) next
  for (scenario in names(params_list$methods)) {
    method <- params_list$methods[[scenario]]
    d <- compute_deltas(merged, scenario)
    if (is.null(d) || nrow(d) == 0) {
      message("no usable data: ", species, " / ", scenario); next
    }
    qc <- attr(d, "qc")
    d  <- flag_axis_extremes(classify_deltas(d))

    p <- plot_delta_scatter(d, species, method, qc)
    stem <- file.path(OUT, paste0(panel_of[[paste(species, scenario, sep = "|")]], "_delta_scatter_",
                                  species, "_", sanitize_name(method)))
    save_png_svg(p, stem)

    delta_store[[paste(species, scenario, sep = "|")]] <-
      d %>% mutate(species = species, method = method, .before = 1)

    cnt <- as.list(table(d$group)[grp_levels]); names(cnt) <- grp_levels
    # quadrant counts come from `group`, i.e. BEFORE the black overlay, so they stay
    # comparable with the step-04 per-cluster summary
    summary_rows[[length(summary_rows) + 1]] <- tibble(
      species = species, method = method, n_plotted = nrow(d),
      n_dropped_na = qc$n_dropped_na, n_p_floored = qc$n_floored,
      !!!lapply(cnt, function(x) as.integer(ifelse(is.na(x), 0, x))),
      n_axis_extreme = sum(d$is_axis_extreme),
      file = basename(stem)
    )
  }
}

scatter_summary <- bind_rows(summary_rows)
write.csv(scatter_summary, file.path(OUT, "FigureS11_delta_scatter_summary.csv"), row.names = FALSE)
print(as.data.frame(scatter_summary))
cat("Supplementary Figure S11 saved to", OUT, "\n")
