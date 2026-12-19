# synthetic_figures_style.R: shared style of the Appendix A figure scripts in this folder.
# Copied unchanged from multipletR.dev Gamze/synthetic_multiplets/supp_figures/synth_style.R
# (only these two header lines were added).
# =============================================================================
#  synth_style.R  —  figure style for the synthetic-multiplet supplement
#  Copied from NIMBLE figures_ms/nimble_style.R (Dec 8 2026): same SVG export
#  and Illustrator fixes, sizes set for BMC Bioinformatics.
#
#  Specs (BMC figure guidelines, biomedcentral.com/getpublished/writing-resources):
#    width     85 mm single column, 170 mm double column (176 mm also quoted;
#              170 fits both); height max 225 mm
#    type      Arial, 8 pt everywhere: BMC's floor is 8 pt (NIMBLE used 7)
#    lines     at least 0.5 pt: ggplot linewidth 0.25 = 0.53 pt, so nothing thinner
#              no titles, no panel letters
#              (letters go on one Illustrator layer)
#    output    one SVG per panel at final size -> Illustrator -> PDF / TIFF
#              + a PNG preview of every panel
# =============================================================================

SY_W1 <- 85; SY_W2 <- 170; SY_HMAX <- 225
mm2in <- function(mm) mm / 25.4

sy_font <- function() {
  fams <- tryCatch(unique(systemfonts::system_fonts()$family), error = function(e) character(0))
  for (f in c("Arial", "Helvetica", "Nimbus Sans", "DejaVu Sans")) if (f %in% fams) return(f)
  "Arial"
}
FONT <- sy_font()
SY_BASE <- 8; SY_MIN <- 8   # BMC: no text below 8 pt
SY_INK <- "#1A1A1A"; SY_INK2 <- "#555555"

# method colours, same as every earlier synthetic figure
COL_METHOD <- c("multipletR" = "#3B6D11", "10x rule" = "#888780")
MINT <- "#E1F5EE"                                  # multipletR's starting window
CHEM <- c("3p_v31" = "3′ v3.1", "5p_gemx" = "5′ GEM-X")

theme_sy <- function(base = SY_BASE) {
  ggplot2::theme_classic(base_size = base, base_family = FONT) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = SY_INK),
      axis.text = ggplot2::element_text(size = SY_MIN, colour = SY_INK),
      axis.title = ggplot2::element_text(size = base, colour = SY_INK),
      axis.line = ggplot2::element_line(linewidth = 0.25, colour = SY_INK),
      axis.ticks = ggplot2::element_line(linewidth = 0.25, colour = SY_INK),
      axis.ticks.length = grid::unit(1.2, "pt"),
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = base, colour = SY_INK, hjust = 0),
      legend.key.size = grid::unit(6, "pt"),
      legend.background = ggplot2::element_blank(),
      plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(6, 4, 2, 2, "pt"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = base, colour = SY_INK, face = "bold"),
      panel.grid = ggplot2::element_blank())
}

# SVG (editable text, Illustrator fixes from nimble_style.R) + 600 dpi PNG preview
save_sy <- function(plot, file, width_mm, height_mm, dpi = 600) {
  stopifnot(width_mm <= SY_W2 + 1e-9, height_mm <= SY_HMAX + 1e-9)
  w <- mm2in(width_mm); h <- mm2in(height_mm)
  svg_file <- paste0(file, ".svg")
  svglite::svglite(svg_file, width = w, height = h, bg = "white"); print(plot); grDevices::dev.off()
  txt <- readLines(svg_file, warn = FALSE)
  txt <- gsub(" textLength='[^']*'", "", txt)
  txt <- gsub(" lengthAdjust='[^']*'", "", txt)
  txt <- gsub("<text ", "<text xml:space='preserve' ", txt, fixed = TRUE)
  txt <- gsub("<text[^>]*>[[:space:]]*</text>", "", txt, useBytes = TRUE)
  writeLines(txt, svg_file, useBytes = TRUE)
  ggplot2::ggsave(paste0(file, ".png"), plot, width = w, height = h, units = "in", dpi = dpi)
  cat(sprintf("  %-34s %3.0f x %3.0f mm\n", basename(svg_file), width_mm, height_mm))
  invisible(svg_file)
}
