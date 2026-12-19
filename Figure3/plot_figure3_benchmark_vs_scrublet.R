# ============================================================
# plot_figure3_benchmark_vs_scrublet.R
# Figure 3: multiplet detection benchmarked against Scrublet across the
# four 10x benchmark datasets and the five PDX datasets.
#   Panel A  three-way proportional Venn diagrams of the multiplet
#            barcodes called by 10x Cell Ranger, Scrublet and multipletR
#   Panel B  sensitivity, precision, F1 and MCC of the 10x and multipletR
#            calls, scored against Scrublet as the reference
#   Panel C  distribution overlap (%) and mode difference of the human
#            and mouse read distributions among each method's multiplets
# Draws all panels and the layout; nothing is edited by hand afterwards.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript Figure3/plot_figure3_benchmark_vs_scrublet.R
#
# Input (Figure3/data/)
#   SuppTableS8_method_agreement.csv       panels A, B (multiplet counts and overlaps)
#   Table1_multiplet_detection.csv         panel B (total cells per dataset)
#   SuppTableS9_distribution_quality.csv   panel C (overlap %, mode difference)
#
# Output (Figure3/output/)
#   Figure_3.png (600 dpi), Figure_3.svg
#   panels/Figure_3A.svg, Figure_3B.svg, Figure_3C.svg
#   Figure_3_metrics.csv    the values plotted in panel B
# ============================================================

pkgs <- c("ggplot2", "patchwork", "eulerr", "svglite", "ragg")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
library(ggplot2)
library(patchwork)

# ── settings ────────────────────────────────────────────────
FONT   <- "Arial"
WIDTH  <- 7      # inches
HEIGHT <- 5.5   # inches
DPI    <- 600

METHODS      <- c("10x method", "Scrublet", "multipletR method")
METHOD_FILL  <- c("10x method" = "#F0A24B", "Scrublet" = "#4E79A7", "multipletR method" = "#E15759")
METHOD_EDGE  <- c("10x method" = "#B36A1E", "Scrublet" = "#2F4B6E", "multipletR method" = "#9C2E30")
GROUP_FILL   <- c("10x benchmark" = "#7FB3D5", "PDX" = "#E8A87C")
GROUP_POINT  <- c("10x benchmark" = "#2E6DA4", "PDX" = "#D9603B")

BENCHMARK <- c("5k_hgmm_3p", "10k_hgmm_3p", "hgmm_6k", "hgmm_12k")
PDX       <- c("VCU-BC-037", "VCU-BC-074", "VCU-CO-063", "VCU-PC-065", "VCU-PC-067")

# ── find the repository root (the folder containing multipletR_manuscript.Rproj) ──
find_root <- function(d = getwd()) {
  d <- normalizePath(d, winslash = "/", mustWork = FALSE)
  while (!file.exists(file.path(d, "multipletR_manuscript.Rproj"))) {
    if (dirname(d) == d) stop("Run this script from inside the multipletR_manuscript folder.")
    d <- dirname(d)
  }
  d
}
ROOT <- find_root()
DATA <- file.path(ROOT, "Figure3", "data")
OUT  <- file.path(ROOT, "Figure3", "output")
dir.create(file.path(OUT, "panels"), recursive = TRUE, showWarnings = FALSE)

# ── read the tables, with one set of dataset names ──────────
fix_names <- function(x) {
  x[x == "10k_hgmm_3p_gemx"] <- "10k_hgmm_3p"
  sub("^(BC|CO|PC)([0-9]{2})$", "VCU-\\1-0\\2", x)
}
read_table <- function(path, id) {
  d <- read.csv(file.path(DATA, path), check.names = FALSE)
  d$dataset <- fix_names(d[[id]])
  rownames(d) <- d$dataset
  stopifnot(setequal(d$dataset, c(BENCHMARK, PDX)))
  d[c(BENCHMARK, PDX), ]
}
agree   <- read_table("SuppTableS8_method_agreement.csv",     "dataset")
quality <- read_table("SuppTableS9_distribution_quality.csv", "Dataset")
table1  <- read_table("Table1_multiplet_detection.csv",       "Dataset")

# The three tables must agree with each other before anything is drawn
stopifnot(
  agree$n_10x == quality$tenx_N, agree$n_10x == table1$Multiplets,
  agree$n_our == quality$our_N,  agree$n_our == table1$Adaptive,
  agree$n_scrublet == quality$scr_N
)

# ── shared look ─────────────────────────────────────────────
theme_fig <- theme_bw(base_size = 6.5, base_family = FONT) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#EBEBEB", linewidth = 0.25),
        panel.border     = element_rect(colour = "#333333", fill = NA, linewidth = 0.3),
        axis.ticks       = element_line(colour = "#333333", linewidth = 0.25),
        axis.ticks.length = unit(1.5, "pt"),
        axis.text        = element_text(size = 5, colour = "#4D4D4D"),
        axis.title       = element_text(size = 6.5),
        strip.background = element_rect(fill = "#D9D9D9", colour = "#333333", linewidth = 0.3),
        strip.text       = element_text(size = 6.5, face = "bold", margin = margin(2, 2, 2, 2)),
        legend.text      = element_text(size = 6),
        legend.title     = element_blank(),
        legend.key.size  = unit(7, "pt"),
        legend.margin    = margin(0, 0, 0, 0),
        plot.margin      = margin(2, 3, 2, 3))

# ── Panel A: proportional Venn diagrams ─────────────────────
# eulerr only works out where the shapes go; the drawing is done here.
# Another version of eulerr may turn a diagram slightly, but the numbers
# and areas stay the same (tested with eulerr 7.0.2 and 8.4.3).
SETS <- c("10x", "Scrublet", "multipletR")   # same order as METHODS

# One layout: centre h, k; half-axes a, b; rotation phi. NULL if a count is off.
fit_shapes <- function(regions, shape, seed) {
  set.seed(seed)
  fit <- eulerr::euler(regions, shape = shape)
  if (max(abs(regions - fit$fitted.values[names(regions)])) >= 1) return(NULL)
  as.data.frame(coef(fit))[SETS, ]
}

# Points on the outline of shape i, and whether points lie inside shape i
outline_of <- function(e, i, n = 361) {
  angle <- seq(0, 2 * pi, length.out = n)
  data.frame(
    x = e$h[i] + e$a[i] * cos(angle) * cos(e$phi[i]) - e$b[i] * sin(angle) * sin(e$phi[i]),
    y = e$k[i] + e$a[i] * cos(angle) * sin(e$phi[i]) + e$b[i] * sin(angle) * cos(e$phi[i]))
}
is_inside <- function(p, e, i) {
  dx <- p$x - e$h[i]; dy <- p$y - e$k[i]
  u  <-  dx * cos(e$phi[i]) + dy * sin(e$phi[i])
  v  <- -dx * sin(e$phi[i]) + dy * cos(e$phi[i])
  (u / e$a[i])^2 + (v / e$b[i])^2 < 1
}

# Two outlines that cross more than twice cut a region into separate pieces
most_crossings <- function(e) {
  pairs <- rbind(c(1, 2), c(1, 3), c(2, 3))
  max(apply(pairs, 1, function(q)
    sum(diff(is_inside(outline_of(e, q[1], 2001), e, q[2])) != 0)))
}

one_venn <- function(ds) {
  a <- agree[ds, ]
  # counts for each separate region of the diagram
  regions <- c(
    "10x"                     = a$only_10x,
    "Scrublet"                = a$only_scrublet,
    "multipletR"              = a$only_our,
    "10x&Scrublet"            = a$x10x_and_scrub - a$all_three,
    "10x&multipletR"          = a$our_and_10x    - a$all_three,
    "Scrublet&multipletR"     = a$our_and_scrub  - a$all_three,
    "10x&Scrublet&multipletR" = a$all_three
  )
  stopifnot(regions >= 0,
            sum(regions[grep("10x", names(regions))])        == a$n_10x,
            sum(regions[grep("Scrublet", names(regions))])   == a$n_scrublet,
            sum(regions[grep("multipletR", names(regions))]) == a$n_our)

  # Circles when they can show every count to within 1 barcode. Three circles
  # cannot do this for every dataset (a region can vanish), so use ellipses then.
  # Among 30 ellipse layouts, keep the roundest one in which no region is split
  # into two pieces (a split piece would look like a region without a number).
  e <- fit_shapes(regions, "circle", seed = 1)
  if (is.null(e)) {
    tries <- Filter(Negate(is.null), lapply(1:30, function(s) fit_shapes(regions, "ellipse", s)))
    tries <- Filter(function(e) most_crossings(e) <= 2, tries)
    if (length(tries) == 0) stop(ds, ": no Venn layout matches the counts")
    stretch <- vapply(tries, function(e) max(pmax(e$a, e$b) / pmin(e$a, e$b)), numeric(1))
    e <- tries[[which.min(stretch)]]
  }

  # outlines, always stacked in the same order so overlap colors are consistent
  outline <- do.call(rbind, lapply(1:3, function(i)
    data.frame(set = METHODS[i], outline_of(e, i))))
  outline$set <- factor(outline$set, METHODS)

  # put each number at the widest spot of its region
  pts <- expand.grid(x = seq(min(outline$x), max(outline$x), length.out = 300),
                     y = seq(min(outline$y), max(outline$y), length.out = 300))
  in_set <- sapply(1:3, function(i) is_inside(pts, e, i))
  spots <- do.call(rbind, lapply(names(regions)[regions > 0], function(r) {
    inside <- SETS %in% strsplit(r, "&")[[1]]
    p <- pts[rowSums(in_set == rep(inside, each = nrow(pts))) == 3, ]
    if (nrow(p) == 0) stop(ds, ": region ", r, " is not visible in the Venn diagram")
    room <- rep(Inf, nrow(p))             # distance to the nearest outline
    for (j in seq(1, nrow(outline), by = 3))
      room <- pmin(room, (p$x - outline$x[j])^2 + (p$y - outline$y[j])^2)
    best <- p[sqrt(room) > 0.97 * sqrt(max(room)), ]
    k <- which.min((best$x - mean(best$x))^2 + (best$y - mean(best$y))^2)
    data.frame(x = best$x[k], y = best$y[k], n = regions[[r]])
  }))

  ggplot(outline, aes(x, y)) +
    geom_polygon(aes(fill = set), alpha = 0.42) +
    geom_path(aes(colour = set), linewidth = 0.3) +
    geom_text(data = spots, aes(label = n), size = 6 / .pt, family = FONT) +
    scale_fill_manual(values = METHOD_FILL) +
    scale_colour_manual(values = METHOD_EDGE) +
    coord_fixed(clip = "off") +
    ggtitle(ds) +
    theme_void() +
    theme(legend.position = "none",
          plot.title  = element_text(family = FONT, face = "bold", size = 7, hjust = 0.5,
                                     margin = margin(0, 0, 2, 0)),
          plot.margin = margin(2, 3, 2, 3))
}

legend_a <- ggplot(data.frame(m = factor(METHODS, METHODS), y = 3:1)) +
  geom_tile(aes(1, y, fill = m, colour = m), width = 0.6, height = 0.6, alpha = 0.6, linewidth = 0.25) +
  geom_text(aes(1.55, y, label = m), hjust = 0, size = 6.5 / .pt, family = FONT) +
  scale_fill_manual(values = METHOD_FILL) +
  scale_colour_manual(values = METHOD_EDGE) +
  coord_fixed(xlim = c(0.5, 6.5), ylim = c(-0.5, 4.5)) +
  theme_void() + theme(legend.position = "none")

row_1 <- wrap_plots(c(lapply(BENCHMARK, one_venn), list(legend_a)), nrow = 1)
row_2 <- wrap_plots(lapply(PDX, one_venn), nrow = 1)
panel_a <- row_1 / row_2

# ── Panel B: agreement with Scrublet as the reference ───────
metrics <- function(method, called, tp) {
  fp <- called - tp
  fn <- agree$n_scrublet - tp
  tn <- table1$Total_Cells - tp - fp - fn
  data.frame(
    dataset = agree$dataset,
    group   = ifelse(agree$dataset %in% PDX, "PDX", "10x benchmark"),
    method  = method, TP = tp, FP = fp, FN = fn, TN = tn,
    Sensitivity = tp / (tp + fn),
    Precision   = tp / (tp + fp),
    F1          = 2 * tp / (2 * tp + fp + fn),
    MCC         = (tp * tn - fp * fn) /
      (sqrt(tp + fp) * sqrt(tp + fn) * sqrt(tn + fp) * sqrt(tn + fn))
  )
}
scores <- rbind(
  metrics("10x method",        agree$n_10x, agree$x10x_and_scrub),
  metrics("multipletR method", agree$n_our, agree$our_and_scrub)
)
write.csv(scores, file.path(OUT, "Figure_3_metrics.csv"), row.names = FALSE)

METRICS <- c("Sensitivity", "Precision", "F1", "MCC")
long <- do.call(rbind, lapply(METRICS, function(m)
  data.frame(scores[c("dataset", "group", "method")], metric = m, value = scores[[m]])))
long$metric <- factor(long$metric, METRICS)

panel_b <- ggplot(long, aes(method, value, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.7, linewidth = 0.3, alpha = 0.45, colour = "#333333",
               position = position_dodge(0.8)) +
  geom_point(aes(colour = group), size = 0.8, alpha = 0.9, show.legend = FALSE,
             position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8, seed = 1)) +
  facet_wrap(~metric, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = GROUP_FILL) +
  scale_colour_manual(values = GROUP_POINT) +
  labs(x = NULL, y = "Score") +
  theme_fig +
  theme(legend.position = "bottom")

# ── Panel C: overlap % and mode difference ──────────────────
SHORT <- c("5k_hgmm_3p" = "5k", "10k_hgmm_3p" = "10k", "hgmm_6k" = "6k", "hgmm_12k" = "12k")
qual_long <- function(cols) {
  d <- do.call(rbind, lapply(seq_along(METHODS), function(i)
    data.frame(dataset = quality$dataset, method = METHODS[i], value = quality[[cols[i]]])))
  d$group  <- ifelse(d$dataset %in% PDX, "PDX", "10x benchmark")
  d$method <- factor(d$method, METHODS)
  d$label  <- ifelse(d$dataset %in% PDX, d$dataset, SHORT[d$dataset])
  d$label  <- factor(d$label, c(SHORT, PDX))
  d
}
bars <- function(d, ylab, ylim, breaks) {
  ggplot(d, aes(label, value, fill = method)) +
    geom_col(position = position_dodge(0.8), width = 0.72) +
    facet_grid(~group, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = METHOD_FILL) +
    scale_y_continuous(breaks = breaks, expand = expansion(mult = c(0.04, 0))) +
    scale_x_discrete(labels = function(x) sub("^VCU-", "VCU-\n", x)) +
    coord_cartesian(ylim = ylim) +
    labs(x = NULL, y = ylab) +
    theme_fig +
    theme(panel.grid.major.x = element_blank(), legend.position = "bottom",
          axis.title.y = element_text(size = 6))
}
overlap <- qual_long(c("tenx_ov", "scr_ov", "our_ov"))
mode_d  <- qual_long(c("tenx_md", "scr_md", "our_md"))

MODE_TOP <- 1.8   # taller bars are cut here and labeled with their value
cut_bars <- mode_d[mode_d$value > MODE_TOP, ]
stopifnot(cut_bars$method == "10x method")   # the label is placed for the first bar

c_top <- bars(overlap, "Distribution Overlap %", c(0, 105), seq(0, 100, 25)) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "none")
c_bottom <- bars(mode_d, "Mode difference", c(0, MODE_TOP), seq(0, 1.5, 0.5)) +
  geom_text(data = cut_bars, aes(label, MODE_TOP, label = sprintf("%.2f", value)),
            inherit.aes = FALSE, hjust = 0, nudge_x = -0.1, vjust = 1.5, size = 5 / .pt, family = FONT) +
  theme(strip.text = element_blank(), strip.background = element_blank())
panel_c <- c_top / c_bottom

# ── put it together ─────────────────────────────────────────
tag_style <- element_text(family = FONT, face = "bold", size = 10, hjust = 0, vjust = 1)
tagged <- function(p, letter, left) {
  wrap_elements(full = p & theme(plot.background = element_blank())) +
    labs(tag = letter) +
    theme(plot.tag = tag_style,
          plot.tag.position = c(0, 1),
          plot.margin = margin(1, 1, 1, left))
}
A <- tagged(panel_a, "A", 4)

# B and C are placed side by side without wrap_elements(), so patchwork aligns
# their outer panel edges: the top of the topmost strips and the bottom of the
# bottommost panels line up across B and C (inner rows are not forced to align).
# The B|C row is then wrapped as one element so that panel A keeps the full width.
tag_theme <- theme(plot.tag = tag_style, plot.tag.position = c(0, 1),
                   plot.margin = margin(2, 3, 2, 12))
B  <- panel_b + labs(tag = "B") + tag_theme
C  <- (c_top + labs(tag = "C") + tag_theme) / c_bottom
BC <- wrap_elements(full = wrap_plots(B, C, widths = c(1, 1.35)))

figure_3 <- A / BC +
  plot_layout(heights = c(1.2, 1)) +
  plot_annotation(caption = "Figure 3",
                  theme = theme(plot.caption = element_text(family = FONT, size = 8, colour = "grey20"),
                                plot.margin = margin(2, 2, 2, 2)))

# ── save ────────────────────────────────────────────────────
# fix_text_size = FALSE keeps letters unstretched when opened in Illustrator
save_svg <- function(p, file, w, h)
  ggsave(file.path(OUT, file), p, width = w, height = h, device = svglite::svglite,
         fix_text_size = FALSE, bg = "white")

ggsave(file.path(OUT, "Figure_3.png"), figure_3, width = WIDTH, height = HEIGHT,
       dpi = DPI, device = ragg::agg_png, bg = "white")
save_svg(figure_3, "Figure_3.svg", WIDTH, HEIGHT)
save_svg(panel_a, "panels/Figure_3A.svg", 7, 2.8)
save_svg(panel_b, "panels/Figure_3B.svg", 3, 2.5)
save_svg(panel_c, "panels/Figure_3C.svg", 4, 2.5)

message("Figure 3 saved in ", OUT)
