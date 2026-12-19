# ============================================================
# plot_figureS2_percent_mouse_by_method.R
# Supplementary Figure S2: the effect of the mm10 and GRCm39 mouse
# reference on multiplet detection (Cell Ranger v10, GRCh38 human).
# Each small plot: total reads (x) vs percent mouse reads (y) per
# barcode, multiplets/doublets of one method in red, 30/50/70% lines.
#   Panel A  VCU-PC-065, mm10:   10x GEM, scds, scDblFinder,
#            DoubletDetection, Solo (t = 0.7), Scrublet (seed 42)
#   Panel B  VCU-PC-065, GRCm39: the same six methods
#   Panel C  Scrublet (seed 42), GRCm39, the other eight datasets
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript FigureS2/plot_figureS2_percent_mouse_by_method.R
#
# Input (FigureS2/data/)
#   <dataset>_<reference>_barcode_reads_and_calls.csv   one row per barcode:
#       barcode, GRCh38 (human reads), mouse_reads, call (Cell Ranger
#       gem_classification call), scrublet_score, scrublet_pred,
#       total_reads, percent_mouse
#       VCU-PC-065_mm10, VCU-PC-065_GRCm39                    panels A, B
#       5k_hgmm_3p, 10k_hgmm_3p_gemx, hgmm_6k, hgmm_12k,
#       VCU-PC-067, VCU-CO-063, VCU-BC-037, VCU-BC-074 (_GRCm39)  panel C
#   VCU-PC-065_<reference>_demuxafy_solo_calls.csv       panels A, B
#       barcode, scds_DropletType, scDblFinder_DropletType,
#       DoubletDetection_DropletType, solo_score, solo_call_07
#       NOT INCLUDED in this repository (see README). Without these two
#       files the script draws panel C only.
#   FigureS2_multiplet_counts_by_method_mm10_GRCm39.csv   published counts
#       per method; used only to check the counts in the plot titles
#
# Output (FigureS2/output/)
#   FigureS2C_scrublet_GRCm39_eight_datasets.png / .svg
#   and, when the Demuxafy/Solo calls are present,
#   FigureS2A_VCU-PC-065_mm10_six_methods.png / .svg
#   FigureS2B_VCU-PC-065_GRCm39_six_methods.png / .svg
#   Figure_S2.png / .svg   (A, B, C stacked)
# ============================================================

pkgs <- c("ggplot2", "dplyr", "readr", "patchwork", "tidyr", "scales", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(patchwork)
  library(tidyr)
  library(svglite)   # lean, text-preserving SVG output (install.packages("svglite"))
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
ROOT    <- find_root()
DATA    <- file.path(ROOT, "FigureS2", "data")
OUT_DIR <- file.path(ROOT, "FigureS2", "output")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ── Design constants ──────────────────────────────────────────
# Reduced height plots, larger fonts, thicker elements
BASE_SIZE   <- 14   # axis text size (was 9)
TITLE_SIZE  <- 18   # panel title size (was 9, now like old main title)
PT_SIZE     <- 1.2  # point size (was 0.5)
LINE_SIZE   <- 0.8  # line thickness (was 0.4)
ALPHA       <- 0.65

# ── Data loader ───────────────────────────────────────────────
# The original read the Cell Ranger gem_classification.csv, the Demuxafy
# combined_results.tsv, the Solo solo_doublets_singlets.tsv and the Scrublet
# scrublet_calls.csv of each sample and inner-joined them by barcode. Here the
# 10x and Scrublet calls come from one per-barcode table, and the Demuxafy and
# Solo calls (panels A, B only) from a second table.
load_sample <- function(study_id, reference, with_demuxafy_solo = TRUE) {
  mouse_col <- if (reference == "mm10") "mm10" else "GRCm39"

  reads_csv <- file.path(DATA, paste0(study_id, "_barcode_reads_and_calls.csv"))
  calls_csv <- file.path(DATA, paste0(study_id, "_demuxafy_solo_calls.csv"))
  needed    <- if (with_demuxafy_solo) c(reads_csv, calls_csv) else reads_csv
  for (f in needed) {
    if (!file.exists(f)) stop("Missing: ", f)
  }

  gem <- read_csv(reads_csv, show_col_types = FALSE) %>%
    select(barcode, GRCh38, mouse_reads, call, scrublet_score, scrublet_pred) %>%
    mutate(barcode = as.character(barcode),
           GRCh38 = as.numeric(GRCh38),
           mouse_reads = as.numeric(mouse_reads),
           total_reads = GRCh38 + mouse_reads,
           pct_mouse = ifelse(total_reads > 0, 100 * mouse_reads / total_reads, NA_real_))

  merged <- gem
  if (with_demuxafy_solo) {
    demuxafy_solo <- read_csv(calls_csv, show_col_types = FALSE) %>%
      mutate(barcode = as.character(barcode))
    merged <- merged %>% inner_join(demuxafy_solo, by = "barcode")
  }

  list(data = merged, mouse_col = mouse_col)
}

# ── Single panel maker ────────────────────────────────────────
# show_legend: TRUE only for first panel in a row
make_panel <- function(data, color_col, doublet_val, title, mouse_col,
                       show_legend = FALSE, show_ylab = TRUE) {

  # Handle DoubletDetection NA
  if (color_col == "DoubletDetection_DropletType") {
    data <- data %>% mutate(.color_var = case_when(
      DoubletDetection_DropletType == "doublet" ~ "Doublet",
      DoubletDetection_DropletType == "singlet" ~ "Singlet",
      TRUE ~ "Unclassified"
    ))
    color_values <- c("Singlet" = "grey75", "Doublet" = "red", "Unclassified" = "blue")
    aes_col <- "(.color_var == 'Doublet')"
  } else {
    data <- data %>% mutate(.color_var = .data[[color_col]])
    color_values <- c("FALSE" = "grey75", "TRUE" = "red")
  }

  n_doub <- if (color_col == "DoubletDetection_DropletType") {
    sum(data$DoubletDetection_DropletType == "doublet", na.rm = TRUE)
  } else {
    sum(data[[color_col]] == doublet_val, na.rm = TRUE)
  }

  is_doublet <- if (color_col == "DoubletDetection_DropletType") {
    data$.color_var == "Doublet"
  } else {
    data[[color_col]] == doublet_val
  }

  # Reorder so doublets plot on top
  plot_data <- data %>%
    mutate(.is_doublet = is_doublet) %>%
    arrange(.is_doublet)

  p <- ggplot(plot_data, aes(x = total_reads, y = pct_mouse, color = .is_doublet)) +
    geom_point(alpha = ALPHA, size = PT_SIZE) +
    geom_hline(yintercept = 50, linetype = "dashed", color = "black",   linewidth = LINE_SIZE) +
    geom_hline(yintercept = c(30, 70), linetype = "dashed", color = "orange", linewidth = LINE_SIZE) +
    scale_color_manual(values = c("FALSE" = "grey75", "TRUE" = "red"),
                       labels = c("FALSE" = "Singlet", "TRUE" = "Doublet"),
                       name = NULL) +
    scale_x_continuous(labels = scales::label_number(big.mark = "")) +
    labs(title = paste0(title, "\n(n=", n_doub, ")"),
         x = "Total Reads",
         y = if (show_ylab) paste0("% ", mouse_col, " Reads") else NULL) +
    theme_bw(base_size = BASE_SIZE) +
    theme(
      plot.title       = element_text(face = "bold", size = TITLE_SIZE, hjust = 0.5),
      axis.title       = element_text(size = BASE_SIZE),
      axis.text        = element_text(size = BASE_SIZE - 2),
      legend.position  = if (show_legend) c(0.98, 0.98) else "none",
      legend.justification = c(1, 1),
      legend.background = element_rect(fill = "white", color = "grey80"),
      legend.text      = element_text(size = BASE_SIZE - 2),
      legend.key.size  = unit(0.5, "cm"),
      plot.margin      = margin(4, 4, 4, 4)
    )

  # Handle DoubletDetection unclassified separately
  if (color_col == "DoubletDetection_DropletType") {
    n_na <- sum(!data$DoubletDetection_DropletType %in% c("doublet","singlet"), na.rm = TRUE)
    plot_data2 <- data %>%
      mutate(.dd_call = case_when(
        DoubletDetection_DropletType == "doublet" ~ "Doublet",
        DoubletDetection_DropletType == "singlet" ~ "Singlet",
        TRUE ~ "Unclassified"
      )) %>% arrange(.dd_call != "Doublet")

    p <- ggplot(plot_data2, aes(x = total_reads, y = pct_mouse, color = .dd_call)) +
      geom_point(alpha = ALPHA, size = PT_SIZE) +
      geom_hline(yintercept = 50, linetype = "dashed", color = "black",   linewidth = LINE_SIZE) +
      geom_hline(yintercept = c(30, 70), linetype = "dashed", color = "orange", linewidth = LINE_SIZE) +
      scale_color_manual(
        values = c("Singlet" = "grey75", "Doublet" = "red", "Unclassified" = "blue"),
        name = NULL) +
      scale_x_continuous(labels = scales::label_number(big.mark = "")) +
      labs(title = paste0(title, "\n(n=", n_doub, ")"),
           x = "Total Reads",
           y = if (show_ylab) paste0("% ", mouse_col, " Reads") else NULL,
           caption = if (n_na > 0) paste0("n=", n_na, " unclassified (blue)") else NULL) +
      theme_bw(base_size = BASE_SIZE) +
      theme(
        plot.title   = element_text(face = "bold", size = TITLE_SIZE, hjust = 0.5),
        axis.title   = element_text(size = BASE_SIZE),
        axis.text    = element_text(size = BASE_SIZE - 2),
        legend.position = if (show_legend) c(0.98, 0.98) else "none",
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", color = "grey80"),
        legend.text  = element_text(size = BASE_SIZE - 2),
        legend.key.size = unit(0.5, "cm"),
        plot.caption = element_text(size = 9, color = "grey50"),
        plot.margin  = margin(4, 4, 4, 4)
      )
  }
  p
}

# ── Build 6-panel row for one sample ─────────────────────────
make_6panel_row <- function(study_id, reference, panel_label) {
  message("Loading: ", study_id, " [", reference, "]")
  res       <- load_sample(study_id, reference)
  d         <- res$data
  mouse_col <- res$mouse_col

  p1 <- make_panel(d, "call", "Multiplet",
                   "10X GEM", mouse_col, show_legend = TRUE, show_ylab = TRUE)
  p2 <- make_panel(d, "scds_DropletType", "doublet",
                   "scds", mouse_col, show_legend = FALSE, show_ylab = FALSE)
  p3 <- make_panel(d, "scDblFinder_DropletType", "doublet",
                   "scDblFinder", mouse_col, show_legend = FALSE, show_ylab = FALSE)
  p4 <- make_panel(d, "DoubletDetection_DropletType", "doublet",
                   "DoubletDetection", mouse_col, show_legend = FALSE, show_ylab = FALSE)
  p5 <- make_panel(d, "solo_call_07", "Doublet",
                   "Solo (t=0.7)", mouse_col, show_legend = FALSE, show_ylab = FALSE)
  p6 <- make_panel(d, "scrublet_pred", "Doublet",
                   "Scrublet seed=42", mouse_col, show_legend = FALSE, show_ylab = FALSE)

  row <- (p1 | p2 | p3 | p4 | p5 | p6) +
    plot_annotation(
      title = paste0(panel_label, ": ", study_id, " [", reference, "]"),
      theme = theme(plot.title = element_text(face = "bold", size = TITLE_SIZE + 4, hjust = 0))
    )
  row
}

# ── Panel C: Scrublet GRCm39 for 8 remaining samples ─────────
make_panel_C <- function() {
  SAMPLES_C <- c(
    "5k_hgmm_3p_GRCm39", "10k_hgmm_3p_gemx_GRCm39",
    "hgmm_6k_GRCm39",    "hgmm_12k_GRCm39",
    "VCU-PC-067_GRCm39", "VCU-CO-063_GRCm39",
    "VCU-BC-037_GRCm39", "VCU-BC-074_GRCm39"
  )

  LABELS_C <- c(
    "5k hgmm 3p NextGEM", "10k hgmm 3p GEM-X",
    "hgmm 6k",            "hgmm 12k",
    "VCU-PC-067",         "VCU-CO-063",
    "VCU-BC-037",         "VCU-BC-074"
  )

  plots <- list()
  for (i in seq_along(SAMPLES_C)) {
    sid   <- SAMPLES_C[i]
    label <- LABELS_C[i]
    message("Panel C: ", sid)

    # panel C uses only the 10x and Scrublet columns; the Demuxafy/Solo join is not needed
    res <- load_sample(sid, "GRCm39", with_demuxafy_solo = FALSE)
    d   <- res$data
    mc  <- res$mouse_col

    n_scrub <- sum(d$scrublet_pred == "Doublet", na.rm = TRUE)
    show_leg <- (i == 1)
    show_y   <- (i %in% c(1, 3, 5, 7))  # left column only

    plot_data <- d %>%
      mutate(.is_doublet = scrublet_pred == "Doublet") %>%
      arrange(.is_doublet)

    p <- ggplot(plot_data, aes(x = total_reads, y = pct_mouse, color = .is_doublet)) +
      geom_point(alpha = ALPHA, size = PT_SIZE) +
      geom_hline(yintercept = 50, linetype = "dashed", color = "black",   linewidth = LINE_SIZE) +
      geom_hline(yintercept = c(30, 70), linetype = "dashed", color = "orange", linewidth = LINE_SIZE) +
      scale_color_manual(values = c("FALSE" = "grey75", "TRUE" = "red"),
                         labels = c("FALSE" = "Singlet", "TRUE" = "Doublet"), name = NULL) +
      scale_x_continuous(labels = scales::label_number(big.mark = "")) +
      labs(title = paste0(label, "\n(n=", n_scrub, ")"),
           x = "Total Reads",
           y = if (show_y) paste0("% ", mc, " Reads") else NULL) +
      theme_bw(base_size = BASE_SIZE) +
      theme(
        plot.title   = element_text(face = "bold", size = TITLE_SIZE, hjust = 0.5),
        axis.title   = element_text(size = BASE_SIZE),
        axis.text    = element_text(size = BASE_SIZE - 2),
        legend.position  = if (show_leg) c(0.98, 0.98) else "none",
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", color = "grey80"),
        legend.text  = element_text(size = BASE_SIZE - 2),
        legend.key.size = unit(0.5, "cm"),
        plot.margin  = margin(4, 4, 4, 4)
      )
    plots[[i]] <- p
  }

  # 2x4 layout (4 columns, 2 rows)
  (plots[[1]] | plots[[2]] | plots[[3]] | plots[[4]]) /
  (plots[[5]] | plots[[6]] | plots[[7]] | plots[[8]]) +
    plot_annotation(
      # "\u2014" is an em dash, written as an escape so it also prints in a non-UTF-8 locale
      title = "Panel C: Scrublet seed=42 \u2014 GRCm39 Reference (remaining 8 samples)",
      theme = theme(plot.title = element_text(face = "bold", size = TITLE_SIZE + 4, hjust = 0))
    )
}

# ── Generate panels ───────────────────────────────────────────
# Panels A and B need the Demuxafy (scds, scDblFinder, DoubletDetection) and
# Solo calls, which are not included in this repository (see README).
calls_AB <- file.path(DATA, c("VCU-PC-065_mm10_demuxafy_solo_calls.csv",
                              "VCU-PC-065_GRCm39_demuxafy_solo_calls.csv"))
have_AB  <- all(file.exists(calls_AB))

if (have_AB) {
  message("\n=== Building Panel A: VCU-PC-065 mm10 ===")
  panel_A <- make_6panel_row("VCU-PC-065_mm10", "mm10", "Panel A")

  message("\n=== Building Panel B: VCU-PC-065 GRCm39 ===")
  panel_B <- make_6panel_row("VCU-PC-065_GRCm39", "GRCm39", "Panel B")
} else {
  message("\nPanels A and B skipped: missing ",
          paste(basename(calls_AB[!file.exists(calls_AB)]), collapse = ", "),
          " (Demuxafy and Solo calls; see README)")
}

message("\n=== Building Panel C: Scrublet GRCm39 ===")
panel_C <- make_panel_C()

# ── Save individual panels ────────────────────────────────────
# Reduced height: width 18", height 4" per 6-panel row (was ~6")
save_png_svg <- function(plot, stem, width, height) {
  ggsave(file.path(OUT_DIR, paste0(stem, ".png")), plot, width = width, height = height, dpi = 300)
  ggsave(file.path(OUT_DIR, paste0(stem, ".svg")), plot, width = width, height = height, device = svglite::svglite)
}

if (have_AB) {
  save_png_svg(panel_A, "FigureS2A_VCU-PC-065_mm10_six_methods",   width = 18, height = 4.5)
  save_png_svg(panel_B, "FigureS2B_VCU-PC-065_GRCm39_six_methods", width = 18, height = 4.5)
}
save_png_svg(panel_C, "FigureS2C_scrublet_GRCm39_eight_datasets", width = 18, height = 7)

message("Panels saved to: ", OUT_DIR)

# ── Full supplementary figure (A/B/C stacked) ────────────────
if (have_AB) {
  full_fig <- panel_A / panel_B / panel_C +
    plot_layout(heights = c(1, 1, 1.6))

  save_png_svg(full_fig, "Figure_S2", width = 18, height = 16)
  message("Full figure saved!")
}

# ── Check the plotted counts against the published counts ─────
published <- read_csv(file.path(DATA, "FigureS2_multiplet_counts_by_method_mm10_GRCm39.csv"),
                      show_col_types = FALSE)
# method -> column and value counted, as in the plot titles
call_rule <- list("10X GEM"          = c("call", "Multiplet"),
                  "scds"             = c("scds_DropletType", "doublet"),
                  "scDblFinder"      = c("scDblFinder_DropletType", "doublet"),
                  "DoubletDetection" = c("DoubletDetection_DropletType", "doublet"),
                  "Solo"             = c("solo_call_07", "Doublet"),
                  "Scrublet"         = c("scrublet_pred", "Doublet"))
count_calls <- function(d, meth) vapply(meth, function(m)
  sum(d[[call_rule[[m]][1]]] == call_rule[[m]][2], na.rm = TRUE), integer(1))
check <- list()
for (s in c("VCU-PC-065_mm10", "VCU-PC-065_GRCm39", paste0(c("5k_hgmm_3p", "10k_hgmm_3p_gemx",
            "hgmm_6k", "hgmm_12k", "VCU-PC-067", "VCU-CO-063", "VCU-BC-037", "VCU-BC-074"), "_GRCm39"))) {
  ref  <- sub(".*_", "", s)
  base <- sub("_[^_]+$", "", s)
  with_ds <- have_AB && base == "VCU-PC-065"
  d    <- load_sample(s, ref, with_demuxafy_solo = with_ds)$data
  meth <- if (with_ds) names(call_rule) else c("10X GEM", "Scrublet")
  n    <- count_calls(d, meth)
  pub  <- unlist(published[published$Sample == base, paste(ref, meth)])
  check[[s]] <- data.frame(sample = s, method = meth, plotted = as.integer(n),
                           published = as.integer(pub), row.names = NULL)
}
check <- do.call(rbind, check)
print(check, row.names = FALSE)
if (any(check$plotted != check$published)) warning("Plotted counts differ from the published counts")

message("\n=== All done! ===")
message("Output directory: ", OUT_DIR)
