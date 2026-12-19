# =============================================================================
# make_tableS14_synthetic_sensitivity.R
# Builds the numbers of Supplementary Table S14 (order and stopping-parameter
# sensitivity on synthetic multiplets) from the summary written by the
# sensitivity analysis, so the table is not copied by hand.
#
# Input  (SupplementaryTables/data/)
#   TableS14_source_sensitivity_summary.csv   one row per setting and value:
#     kind, value, min_precision, total_FP, mean_recall, max_abs_recall_change_pts
# Output (SupplementaryTables/data/)
#   TableS14_synthetic_sensitivity.csv        setting, value, precision, mean_recall
#                                              (3 decimals; defaults marked "(default)")
# If the output exists and differs, the script stops and prints both unless
# OVERWRITE <- TRUE is set before sourcing.
# =============================================================================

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
IN  <- file.path(ROOT, "SupplementaryTables", "data", "TableS14_source_sensitivity_summary.csv")
OUT <- file.path(ROOT, "SupplementaryTables", "data", "TableS14_synthetic_sensitivity.csv")
OVERWRITE <- if (exists("OVERWRITE")) OVERWRITE else FALSE

s <- read.csv(IN, colClasses = c(value = "character"))

# setting names, row order and defaults as in the supplement
SETTINGS <- data.frame(
  kind    = c("order", "overlap drop", "mode difference", "patience"),
  label   = c("Update order", "Overlap drop", "Mode difference", "Patience"),
  default = c("T1,T2,T3", "10", "0.9", "3"))
VALUE_ORDER <- list(
  "order"           = c("T1,T2,T3", "T1,T3,T2", "T2,T1,T3", "T2,T3,T1", "T3,T1,T2", "T3,T2,T1"),
  "overlap drop"    = c("5", "10", "15", "20"),
  "mode difference" = c("0.5", "0.9", "1.3", "2"),
  "patience"        = c("1", "2", "3", "5"))

tab <- do.call(rbind, lapply(seq_len(nrow(SETTINGS)), function(i) {
  k <- SETTINGS$kind[i]; v <- VALUE_ORDER[[k]]
  x <- s[s$kind == k, ]
  stopifnot(setequal(x$value, v))                       # every value present, nothing extra
  x <- x[match(v, x$value), ]
  shown <- ifelse(k == "mode difference" & x$value == "2", "2.0", x$value)
  shown <- ifelse(x$value == SETTINGS$default[i], paste(shown, "(default)"), shown)
  data.frame(setting = SETTINGS$label[i], value = shown,
             precision = sprintf("%.3f", x$min_precision),
             mean_recall = sprintf("%.3f", x$mean_recall))
}))

tmp <- tempfile(fileext = ".csv")
writeLines(paste(names(tab), collapse = ","), tmp)     # plain header
write.table(tab, tmp, append = TRUE, sep = ",", row.names = FALSE, col.names = FALSE,
            quote = 2)                                 # quote only the value column
if (file.exists(OUT) && !OVERWRITE) {
  if (!identical(readLines(tmp), readLines(OUT))) {
    message("The new table differs from ", OUT, ":")
    print(tab, row.names = FALSE); print(read.csv(OUT), row.names = FALSE)
    stop("Not overwritten. Set OVERWRITE <- TRUE and source again to replace it.")
  }
  message("Table S14 matches ", basename(OUT), " exactly; file left as it is.")
} else {
  file.copy(tmp, OUT, overwrite = TRUE)
  message("Wrote ", OUT)
}
print(tab, row.names = FALSE)
