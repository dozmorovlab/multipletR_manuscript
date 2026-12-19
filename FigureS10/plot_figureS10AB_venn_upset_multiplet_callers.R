# ============================================================
# plot_figureS10AB_venn_upset_multiplet_callers.R
# Supplementary Figure S10A, S10B: agreement between the 10x (Cell Ranger),
# multipletR and Scrublet multiplet calls in the PDAC PDX data
# (Hou et al. 2023; control and gemcitabine samples combined).
#   Panel A  area-proportional Venn (Euler) diagram, eulerr
#   Panel B  UpSet plot of the exclusive intersections, UpSetR
# The unit is the unique raw barcode string (title "(unique barcodes)").
#
# This script only plots: the multiplet barcodes are read from the lists
# written by 03_Multiplets_and_DE.Rmd; the overlap table is a simple count
# of the membership patterns.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run
#             Rscript FigureS10/plot_figureS10AB_venn_upset_multiplet_callers.R
#
# Input (FigureS10/data/)
#   PDAC_PDX_multiplets_10x.csv          one column "barcode"
#   PDAC_PDX_multiplets_multipletR.csv   one column "barcode"
#   PDAC_PDX_multiplets_Scrublet.csv     one column "barcode"
#
# Output (FigureS10/output/)
#   FigureS10A_venn_multiplet_callers.png / .svg
#   FigureS10B_upset_multiplet_callers.png / .svg
#   FigureS10AB_multiplet_overlap_counts.csv   exclusive intersection counts
# ============================================================

pkgs <- c("dplyr", "tibble", "purrr", "stringr", "ggplot2", "eulerr", "UpSetR",
          "svglite", "ragg")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(purrr)
  library(stringr)
  library(ggplot2)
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
  multiplet_files = c(
    "10x"        = "PDAC_PDX_multiplets_10x.csv",
    "multipletR" = "PDAC_PDX_multiplets_multipletR.csv",
    "Scrublet"   = "PDAC_PDX_multiplets_Scrublet.csv"
  ),
  # "UpSetR" (grid-based, version-stable) or "ComplexUpset" (ggplot-based, but 1.3.3
  # does not render under ggplot2 >= 4)
  upset_engine = "UpSetR",
  # "auto" uses eulerr when installed and falls back to VennDiagram (scaled, no
  # compilation required); force one with "eulerr" or "VennDiagram"
  venn_engine  = "auto",
  seed         = 42
)
set.seed(params_list$seed)

## Packages used for one figure each; loaded on demand with an actionable message.
require_pkg <- function(pkg, what) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(what, " needs the '", pkg, "' package:\n",
         "  install.packages(\"", pkg, "\")", call. = FALSE)
  }
  invisible(TRUE)
}

method_colors <- c("10x" = "#1B75BB", "multipletR" = "#E4572E", "Scrublet" = "#2E9E5B")

# ── Helper functions (06_Venn_UpSet_GenePanel.Rmd, chunks helpers-io, helpers-sets,
#    helpers-figures) ─────────────────────────────────────────────────────────────
## Read a one-column barcode file ------------------------------------------------
read_barcode_list <- function(file) {
  path <- file.path(DATA, file)
  stopifnot(file.exists(path))
  df <- read.csv(path, stringsAsFactors = FALSE)
  if (ncol(df) == 1 && !"barcode" %in% colnames(df)) colnames(df) <- "barcode"
  stopifnot("barcode" %in% colnames(df))
  unique(as.character(df$barcode))
}

## Save a ggplot as PNG + SVG ----------------------------------------------------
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

## Save a base/grid graphic (eulerr, UpSetR) as PNG + SVG ------------------------
## These are not ggplots, so the device has to be opened explicitly and the object
## drawn inside it rather than handed to ggsave().
save_grid_png_svg <- function(draw_fun, stem, width = 8, height = 7, res = 300) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(paste0(stem, ".png"), width = width, height = height,
                  units = "in", res = res, background = "white")
  } else {
    grDevices::png(paste0(stem, ".png"), width = width, height = height,
                   units = "in", res = res, bg = "white")
  }
  draw_fun(); dev.off()

  svglite::svglite(paste0(stem, ".svg"), width = width, height = height, bg = "white")
  draw_fun(); dev.off()
  message("wrote ", stem, ".png / .svg")
  invisible(paste0(stem, c(".png", ".svg")))
}

## Binary membership matrix from a named list of sets ----------------------------
membership_matrix <- function(sets) {
  universe <- sort(unique(unlist(sets, use.names = FALSE)))
  m <- as.data.frame(lapply(sets, function(s) as.integer(universe %in% s)))
  colnames(m) <- names(sets)
  tibble(id = universe) %>% bind_cols(m)
}

## Every observed intersection, as exclusive combinations ------------------------
## "exclusive" = a barcode is counted once, in the single combination that matches its
## full membership pattern (the quantity an UpSet plot shows).
intersection_counts <- function(sets) {
  m <- membership_matrix(sets)
  nm <- names(sets)
  m %>%
    mutate(pattern = apply(across(all_of(nm)), 1,
                           function(r) paste(nm[r == 1], collapse = " & "))) %>%
    count(pattern, name = "n_exclusive") %>%
    mutate(degree = str_count(pattern, "&") + 1L) %>%
    arrange(desc(degree), desc(n_exclusive))
}

## Area-proportional Venn / Euler diagram ---------------------------------------
## Two engines, because neither is universally installable:
##  * eulerr - the better fit (optimises circle positions and radii), and it reports
##    how far the drawn areas are from the real counts via `stress` / `diagError`.
##  * VennDiagram - pure R, no compilation, and `euler.d = TRUE, scaled = TRUE` gives
##    an area-scaled three-set diagram.
## Returns a draw() closure because both engines produce grid graphics, not ggplots.
make_venn <- function(sets, title, engine = params_list$venn_engine) {
  if (engine == "auto") {
    engine <- if (requireNamespace("eulerr", quietly = TRUE)) "eulerr" else "VennDiagram"
  }
  fills <- unname(method_colors[names(sets)])

  if (engine == "eulerr") {
    require_pkg("eulerr", "The proportional Venn diagram")
    binary <- membership_matrix(sets) %>% select(-id) %>%
      mutate(across(everything(), as.logical)) %>% as.data.frame()
    fit <- eulerr::euler(binary)
    # richer quantity labels are not supported by every eulerr version
    gram <- tryCatch(
      plot(fit, quantities = list(type = c("counts", "percent"), cex = 0.85),
           fills = list(fill = fills, alpha = 0.55),
           edges = list(col = "grey25", lwd = 1.2),
           labels = list(font = 2, cex = 1.0), main = title),
      error = function(e) {
        message("eulerr: falling back to plain counts (", conditionMessage(e), ")")
        plot(fit, quantities = TRUE, fills = list(fill = fills, alpha = 0.55),
             main = title)
      }
    )
    return(list(engine = engine, draw = function() print(gram),
                diagnostics = tibble(engine = engine, stress = fit$stress,
                                     diagError = fit$diagError)))
  }

  require_pkg("VennDiagram", "The proportional Venn diagram")
  draw <- function() {
    grid::grid.newpage()
    g <- VennDiagram::venn.diagram(
      sets, filename = NULL, euler.d = TRUE, scaled = TRUE,
      fill = fills, alpha = 0.5, col = "grey25", lwd = 1.2, cex = 1.1,
      cat.cex = 1.05, cat.fontface = "bold",
      margin = 0.1, cat.default.pos = "outer", cat.dist = c(0.07, 0.07, 0.04),
      # without this VennDiagram drops a futile.logger file per call in the workdir
      disable.logging = TRUE,
      main = title, main.cex = 1.2, main.fontface = "bold"
    )
    grid::pushViewport(grid::viewport(width = 0.94, height = 0.84, y = 0.54))
    grid::grid.draw(g)
    grid::popViewport()
  }
  list(engine = engine, draw = draw,
       diagnostics = tibble(engine = engine, stress = NA_real_, diagError = NA_real_))
}

## UpSet plot -------------------------------------------------------------------
## UpSetR is the default engine. ComplexUpset returns a ggplot, but version 1.3.3
## fails to render against ggplot2 >= 4, so it is opt-in.
make_upset <- function(sets, title, engine = params_list$upset_engine) {
  m  <- membership_matrix(sets)
  nm <- names(sets)

  if (engine == "ComplexUpset") {
    require_pkg("ComplexUpset", "The UpSet plot")
    df <- as.data.frame(m, check.names = FALSE)   # keep "10x" from becoming "X10x"
    df[nm] <- lapply(df[nm], as.logical)
    p <- ComplexUpset::upset(
      df, intersect = nm, name = "multiplet caller",
      min_size = 0, keep_empty_groups = TRUE, width_ratio = 0.25,
      base_annotations = list(
        "Barcodes" = ComplexUpset::intersection_size(text = list(vjust = -0.3, size = 3))
      ),
      set_sizes = ComplexUpset::upset_set_size() + ylab("calls per method")
    ) + ggtitle(title)
    return(list(kind = "ggplot", plot = p))
  }

  require_pkg("UpSetR", "The UpSet plot")
  df <- as.data.frame(m[, nm, drop = FALSE], check.names = FALSE)
  list(kind = "grid",
       plot = function() {
         print(UpSetR::upset(df, sets = rev(nm), keep.order = TRUE,
                             order.by = "freq", text.scale = 1.3,
                             mainbar.y.label = "Barcodes in intersection",
                             sets.x.label = "Calls per method"))
         grid::grid.text(title, x = 0.65, y = 0.97,
                         gp = grid::gpar(fontsize = 13, fontface = "bold"))
       })
}

## Build, draw and save both set figures for one collection of sets --------------
save_set_figures <- function(sets, suffix = "", title_extra = "") {
  stem_venn  <- file.path(OUT, paste0("FigureS10A_venn_multiplet_callers", suffix))
  stem_upset <- file.path(OUT, paste0("FigureS10B_upset_multiplet_callers", suffix))

  vd <- make_venn(sets, paste0("Multiplet callers", title_extra))
  save_grid_png_svg(vd$draw, stem_venn, width = 7, height = 6)

  up <- make_upset(sets, paste0("Multiplet caller intersections", title_extra))
  if (up$kind == "ggplot") {
    save_png_svg(up$plot, stem_upset, width = 9, height = 6)
  } else {
    save_grid_png_svg(up$plot, stem_upset, width = 9, height = 6)
  }
  list(venn = vd, upset = up)
}

# ── Agreement between the three callers (chunks read-sets, overlap-tables, set-figures) ──
sets_barcode <- map(params_list$multiplet_files, read_barcode_list)
names(sets_barcode) <- names(params_list$multiplet_files)
print(tibble(method = names(sets_barcode), n_barcodes = lengths(sets_barcode)))

inter_barcode <- intersection_counts(sets_barcode)
print(as.data.frame(inter_barcode))
write.csv(mutate(inter_barcode, unit = "unique barcode", .before = 1),
          file.path(OUT, "FigureS10AB_multiplet_overlap_counts.csv"), row.names = FALSE)

figs_barcode <- save_set_figures(sets_barcode, suffix = "",
                                 title_extra = " (unique barcodes)")
print(figs_barcode$venn$diagnostics)

cat("Supplementary Figure S10A, S10B saved to", OUT, "\n")
