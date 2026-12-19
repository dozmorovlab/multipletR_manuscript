# ============================================================
# render_supplementary_tables.R
# Supplementary Tables S1-S9 and S14, and the tables of Supplementary
# Appendices A and C: formats each table from its CSV with the functions
# in format_supplementary_tables.R (flextable) and writes all of them,
# with their captions, to one Word document and one HTML page.
# Supplementary Tables S10-S13 are large Excel workbooks (differential
# expression) distributed by the journal; they are not rendered here.
#
# How to run: open multipletR_manuscript.Rproj in RStudio, open this
#             file and click Source; or, from a terminal inside the
#             repository, run  Rscript SupplementaryTables/render_supplementary_tables.R
#
# Input (SupplementaryTables/data/)   one CSV per table, see README.md
# Output (SupplementaryTables/output/)
#   Supplementary_Tables.docx, Supplementary_Tables.html
# ============================================================

# the captions contain arrows and dashes: use UTF-8 characters when R runs in a non-UTF-8 locale
if (!isTRUE(l10n_info()[["UTF-8"]])) invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))

pkgs <- c("flextable", "officer")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}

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
TAB  <- file.path(ROOT, "SupplementaryTables")
DATA <- file.path(TAB, "data")
OUT  <- file.path(TAB, "output")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# formatting functions, one per table (same file the supplement used)
source(file.path(TAB, "format_supplementary_tables.R"))

# the caption of each table is the name of its list element
tables <- list(
  "Supplementary Table S1. Dataset characteristics. 10x Genomics benchmark datasets contain designed human-mouse mixtures; Patient-Derived Xenograft datasets represent experimental samples from three cancer types. For each dataset, the table lists the full dataset name, type or cancer, total cell count, total reads (reported by 10x Cell Ranger, pre-filtering), expected total multiplet rate (all species), chemistry, and download URL. Expected multiplet rate was estimated from the recovered cell count assuming the 10x Genomics multiplet-rate function for the relevant chemistry (~0.8% per 1,000 cells for Next GEM 3'; ~2-fold lower for GEM-X 3' v4 per manufacturer specification). Values reflect total (all-species) multiplets expected from Poisson co-encapsulation at the given cell load and are independent of detection method. Benchmark dataset URLs are listed below (a-d); Patient-Derived Xenograft datasets are available upon request." =
    make_supp_table_S1(file.path(DATA, "TableS1_dataset_details.csv")),
  "Supplementary Table S2. Cell Ranger multiplet counts under the mm10 versus GRCm39 mouse reference. Negative differences indicate fewer multiplets with GRCm39." =
    make_supp_table_S2(file.path(DATA, "TableS2_multiplets_mm10_vs_GRCm39.csv")),
  "Supplementary Table S3. Average per-barcode change in human and mouse read assignment between the mm10 and GRCm39 mouse references (GRCm39 minus mm10, over barcodes matched across the two alignments). Negative values indicate fewer reads with GRCm39." =
    make_supp_table_S3(file.path(DATA, "TableS3_read_shift_mm10_vs_GRCm39.csv")),
  "Supplementary Table S4. Multiplet counts by method under Cell Ranger v9 and v10 (GRCm39 alignment; Scrublet run standalone at fixed seed 42). Each cell shows the count under v9 \u2192 v10 with the change in parentheses. Initial region is the conservative starting selection (30\u201370% mouse, reads above the 25th percentile) before threshold expansion." =
    make_supp_table_S4(file.path(DATA, "TableS4_multiplets_CellRanger_v9_vs_v10.csv")),
  "Supplementary Table S5. Sensitivity of the multiplet count to the three stopping parameters across the nine datasets (GRCm39, Cell Ranger v10; default order T1,T2,T3). Each parameter was varied around its default while the other two were held fixed (overlap drop 10, mode difference 0.9, patience 3). The mode-difference threshold had almost no effect, because the dip test and the overlap-drop check usually stop the expansion first. Patience changed the counts modestly in some datasets, and the overlap-drop value had the largest effect, since it controls how far the thresholds expand. The default overlap drop of 10 is the more conservative choice." =
    make_supp_table_params(file.path(DATA, "TableS5_stopping_parameter_sensitivity.csv")),
  "Supplementary Table S6. Sensitivity of the multiplet calls to the order in which the three thresholds are updated. For each dataset, the number of barcodes called as multiplets under all six T1/T2/T3 update orders (GRCm39, Cell Ranger v10); T1,T2,T3 is the default order used throughout. The four benchmark datasets are identical across all orders. On the PDX datasets the count varies with order, but the default order gives the highest distribution overlap in seven of the nine datasets, and is within about one point of the best in the other two." =
    make_supp_table_order(file.path(DATA, "TableS6_update_order_sensitivity.csv")),
  "Supplementary Table S7. Threshold expansion across all nine datasets. For each threshold (T1 upper percent mouse, T2 lower percent mouse, T3 lower total reads), the table shows the initial value, final value, number of expansion steps, and the criterion that stopped expansion. The upper reads boundary is fixed at the maximum total reads and is not shown." =
    make_supp_table_S5(file.path(DATA, "TableS7_threshold_expansion.csv")),
  "Supplementary Table S8. Per-dataset multiplet calls and agreement between the 10x Cell Ranger, Scrublet, and multipletR methods (GRCm39, Cell Ranger v10; Scrublet run standalone at fixed seed 42). For each dataset, the table lists the number of barcodes called as multiplets by each method, the number shared by all three, the pairwise overlaps (which include the all-three count), and the number called by each method alone. These counts underlie the Venn diagrams in Figure 3A." =
    make_supp_table_agreement(file.path(DATA, "TableS8_method_agreement.csv")),
  "Supplementary Table S9. Distribution quality of the multiplets called by each method (GRCm39 alignment, Cell Ranger v10). For each method, N is the number of barcodes called as multiplets, overlap % is the overlap between the human and mouse read distributions among those calls (higher = both species well represented, as expected for genuine multiplets), and mode diff is the difference between the modes of the two distributions (lower = more similar). For each dataset, the best metric is bolded." =
    make_supp_table_S6(file.path(DATA, "TableS9_distribution_quality.csv")),
  "Supplementary Table S14. Order and stopping-parameter sensitivity on synthetic multiplets with known labels (18 datasets: both chemistries, 15/50/85% human singlets, seeds 1\u20133, 5% multiplets). Each setting was varied while the others were held at their defaults (order T1,T2,T3; overlap drop 10; mode difference 0.9; patience 3); precision and recall were scored against the known labels and averaged across datasets. Precision was 1.000 for every order and every parameter value. The update order and the mode-difference threshold changed recall little; the overlap-drop threshold had the largest effect and patience a modest one. No setting produced a false call." =
    make_supp_table_synth_sensitivity(file.path(DATA, "TableS14_synthetic_sensitivity.csv")),
  "Supplementary Appendix A. Source datasets used to generate the synthetic multiplets." =
    make_appendix_table_source_data(
      read.csv(file.path(DATA, "AppendixA_source_datasets.csv"), colClasses = "character",
               check.names = FALSE, encoding = "UTF-8"),
      urls = read.csv(file.path(DATA, "AppendixA_source_dataset_links.csv"),
                      colClasses = "character")$link),
  "Supplementary Appendix C. Code for the main figures." =
    make_appendix_code_map(file.path(DATA, "AppendixC_main_figure_code_map.csv"))
)

flextable::save_as_docx(values = tables, path = file.path(OUT, "Supplementary_Tables.docx"))
flextable::save_as_html(values = tables, path = file.path(OUT, "Supplementary_Tables.html"),
                        title = "multipletR Supplementary Tables")
cat(length(tables), "tables saved to", OUT, "\n")
