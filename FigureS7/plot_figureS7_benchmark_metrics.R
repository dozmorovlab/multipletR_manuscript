# ============================================================
# plot_figureS7_benchmark_metrics.R
# Supplementary Figure S7: benchmark of the 10x calls and the multipletR calls
# against Scrublet, across four 10x-benchmark datasets and five PDX datasets.
#   Panel A: Specificity and Accuracy (boxplots, by dataset type)
#   Panel B: True/False Positive/Negative cell counts per dataset
#
# Plot-only. Each method's calls and the Scrublet reference are read from the
# stored per-barcode multiplet-call files; the confusion metrics are plain
# counts computed from those boolean columns. No detection algorithm is run,
# and Scrublet is the reference (not a biological ground truth), matching the
# Methods text.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this file and
#             click Source; or Rscript FigureS7/plot_figureS7_benchmark_metrics.R
#
# Input
#   FigureS8/data/<folder>_GRCm39_multiplet_calls.csv
#       columns: barcode, tenx_multiplet, scrublet_multiplet, our_multiplet
#
# Output
#   FigureS7/output/Figure_S7.png, Figure_S7.svg
# ============================================================

pkgs <- c("ggplot2", "patchwork", "svglite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
library(ggplot2); library(patchwork)

# -- repository root --
find_root <- function(d = getwd()) {
  d <- normalizePath(d, winslash = "/", mustWork = FALSE)
  while (!file.exists(file.path(d, "multipletR_manuscript.Rproj"))) {
    if (dirname(d) == d) stop("Run this script from inside the multipletR_manuscript folder.")
    d <- dirname(d)
  }
  d
}
ROOT    <- find_root()
DATA_S8 <- file.path(ROOT, "FigureS8", "data")
OUT     <- file.path(ROOT, "FigureS7", "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# -- datasets: display name, data-file folder token, dataset type --
ds <- data.frame(
  display = c("5k_hgmm_3p", "10k_hgmm_3p", "hgmm_6k", "hgmm_12k",
              "VCU-BC-037", "VCU-BC-074", "VCU-CO-063", "VCU-PC-065", "VCU-PC-067"),
  folder  = c("5k_hgmm_3p", "10k_hgmm_3p_gemx", "hgmm_6k", "hgmm_12k",
              "VCU-BC-037", "VCU-BC-074", "VCU-CO-063", "VCU-PC-065", "VCU-PC-067"),
  type    = c(rep("10x benchmark", 4), rep("PDX", 5)),
  stringsAsFactors = FALSE
)

to_bool <- function(x) {
  if (is.logical(x)) return(x)
  tolower(as.character(x)) %in% c("true", "t", "1", "doublet", "multiplet", "yes")
}

# -- confusion metrics of a prediction against a reference (same as the paper) --
metrics <- function(pred, truth) {
  TP <- sum(pred & truth);   FP <- sum(pred & !truth)
  TN <- sum(!pred & !truth); FN <- sum(!pred & truth)
  sens <- TP / (TP + FN); spec <- TN / (TN + FP); prec <- TP / (TP + FP)
  acc  <- (TP + TN) / length(truth); f1 <- 2 * prec * sens / (prec + sens)
  den  <- sqrt(as.double(TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  mcc  <- if (den == 0) NA else (as.double(TP) * TN - as.double(FP) * FN) / den
  c(TP = TP, FP = FP, TN = TN, FN = FN, Sensitivity = sens, Specificity = spec,
    Precision = prec, Accuracy = acc, F1 = f1, MCC = mcc)
}

# -- build the long results table from the stored call files --
results <- data.frame()
for (i in seq_len(nrow(ds))) {
  cf <- file.path(DATA_S8, paste0(ds$folder[i], "_GRCm39_multiplet_calls.csv"))
  if (!file.exists(cf)) stop("Missing calls file: ", cf)
  k <- read.csv(cf, stringsAsFactors = FALSE, check.names = FALSE)
  truth <- to_bool(k$scrublet_multiplet)
  preds <- list("10x" = to_bool(k$tenx_multiplet),
                "multipletR method" = to_bool(k$our_multiplet))
  for (m in names(preds)) {
    v <- metrics(preds[[m]], truth)
    results <- rbind(results, data.frame(
      Dataset = ds$display[i], Type = ds$type[i], Method = m,
      Metric = names(v), Value = as.numeric(v), row.names = NULL,
      stringsAsFactors = FALSE))
  }
  cc <- subset(results, Dataset == ds$display[i] & Metric %in% c("TP", "FP", "FN", "TN"))
  cat(sprintf("%-12s  %s\n", ds$display[i],
      paste(sprintf("%s:%s=%d", cc$Method, cc$Metric, as.integer(cc$Value)), collapse = "  ")))
}
results$Method  <- factor(results$Method,  levels = c("10x", "multipletR method"))
results$Type    <- factor(results$Type,    levels = c("10x benchmark", "PDX"))
results$Dataset <- factor(results$Dataset, levels = ds$display)

# -- Panel A: Specificity + Accuracy boxplots --
make_box <- function(metric_set) {
  d <- subset(results, Metric %in% metric_set)
  d$Metric <- factor(d$Metric, levels = metric_set)
  ggplot(d, aes(Method, Value, fill = Type)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.45, position = position_dodge(0.8)) +
    geom_point(aes(color = Type),
               position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8),
               size = 2, alpha = 0.9) +
    facet_wrap(~ Metric, scales = "free_y", ncol = 2) +
    scale_fill_manual(values  = c("10x benchmark" = "#7FB3D5", "PDX" = "#E8A87C")) +
    scale_color_manual(values = c("10x benchmark" = "#2E6DA4", "PDX" = "#D9603B")) +
    labs(x = NULL, y = "Score", fill = NULL, color = NULL) +
    theme_bw(base_size = 15) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 13),
          axis.text.y = element_text(size = 12),
          axis.title.y = element_text(size = 15),
          strip.text = element_text(size = 14, face = "bold"),
          legend.position = "bottom",
          legend.text = element_text(size = 13),
          legend.key.size = unit(16, "pt"),
          panel.grid.minor = element_blank())
}
pA <- make_box(c("Specificity", "Accuracy"))

# -- Panel B: TP / FP / FN / TN counts --
counts <- subset(results, Metric %in% c("TP", "FP", "FN", "TN"))
counts$Metric <- factor(counts$Metric, levels = c("TP", "FP", "FN", "TN"),
  labels = c("True positives (TP)", "False positives (FP)",
             "False negatives (FN)", "True negatives (TN)"))
pB <- ggplot(counts, aes(Dataset, Value, fill = Method)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_vline(xintercept = 4.5, linetype = "dashed", color = "grey60") +
  facet_wrap(~ Metric, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c("10x" = "#F0A24B", "multipletR method" = "#E15759")) +
  labs(x = NULL, y = "Number of cells", fill = NULL,
       caption = "Left of dashed line: 10x benchmark datasets; right: PDX datasets.") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        panel.grid.minor = element_blank())

# -- stack A over B with panel letters --
figS7 <- pA / pB +
  plot_layout(heights = c(1, 1.9)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 24, face = "bold"))

ggsave(file.path(OUT, "Figure_S7.png"), figS7, width = 11, height = 12, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Figure_S7.svg"), figS7, width = 11, height = 12, device = svglite::svglite, bg = "white")

cat("\nSaved Figure_S7.png and .svg to", OUT, "\n")
