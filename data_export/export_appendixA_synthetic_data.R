# =============================================================================
#  export_appendixA_data.R
#  Collects the data behind Appendix Figures A1 C, A2 and A3 into the layout of
#  the dozmorovlab/multipletR_manuscript repository (FigureA1/data, FigureA2/data,
#  FigureA3/data), with the file names its plotting scripts expect.
#
#  Nothing is calculated "on the fly" any more:
#   - five files are copied unchanged from the synthetic pilot folder;
#   - multipletR's starting and final windows for the three example datasets
#     (Appendix Figure A1 C) are computed here with multipletR 0.99.9 and the
#     detect_multiplets() defaults, and saved. The script stops unless each final
#     window reproduces the multipletR calls stored by sweep_v3.R exactly.
#  It also writes MANIFEST.csv: every output file, the figure panel it feeds,
#  where it came from, how it was made, its row count and md5 checksum.
#
#  Run in RStudio:  source("export_appendixA_data.R")
#  Needs: multipletR 0.99.9 installed (or MR_SRC pointing to its R/ folder),
#         diptest, tools.
#  Input:  PILOT = the "GB Effort Nov 20 2026 synthetic pilot" folder
#  Output: OUT   = <PILOT>/export_multipletR_manuscript/
# =============================================================================

PILOT  <- Sys.getenv("PILOT",
  "~/Desktop/Amy Olex multiplet project/GB Effort Nov 20 2026 synthetic pilot")
OUT    <- Sys.getenv("OUT", file.path(PILOT, "export_multipletR_manuscript"))
MR_SRC <- Sys.getenv("MR_SRC", "")   # optional: folder with multipletR 0.99.9 R/*.R files
PILOT <- path.expand(PILOT); OUT <- path.expand(OUT)

# ---- multipletR: the installed package, or its source files ------------------
if (nzchar(MR_SRC)) {
  mr <- new.env()
  for (f in list.files(MR_SRC, pattern = "\\.R$", full.names = TRUE)) sys.source(f, envir = mr)
  find_thr  <- get("find_adaptive_thresholds_3t", envir = mr)
  defaults  <- formals(get("detect_multiplets", envir = mr))
  mr_version <- paste0("source files in ", MR_SRC)
} else {
  stopifnot(requireNamespace("multipletR", quietly = TRUE))
  find_thr  <- multipletR:::find_adaptive_thresholds_3t
  defaults  <- formals(multipletR::detect_multiplets)
  mr_version <- as.character(utils::packageVersion("multipletR"))
}

# ---- what goes where ---------------------------------------------------------
SIM <- file.path(PILOT, "v3", "sim", "3p_v31")
EXAMPLES <- data.frame(
  dataset = c("3p_v31_hm5_sh50_n10000_thin_seed1",
              "3p_v31_hm20_sh50_n10000_thin_seed1",
              "3p_v31_hm5_sh95_n10000_thin_seed1"),
  out = c("synthetic_3p_v31_human50_mult5_seed1_calls_per_barcode.csv",
          "synthetic_3p_v31_human50_mult20_seed1_calls_per_barcode.csv",
          "synthetic_3p_v31_human95_mult5_seed1_calls_per_barcode.csv"),
  stringsAsFactors = FALSE)

COPIES <- rbind(
  data.frame(figure = "A1 C", folder = "FigureA1/data", out = EXAMPLES$out,
             src = file.path("v3/sim/3p_v31", EXAMPLES$dataset, "calls_per_barcode.csv")),
  data.frame(figure = "A2 A-C", folder = "FigureA2/data", out = EXAMPLES$out[1],
             src = file.path("v3/sim/3p_v31", EXAMPLES$dataset[1], "calls_per_barcode.csv")),
  data.frame(figure = "A3 A", folder = "FigureA3/data", out = "synthetic_sweep_summary_by_setting.csv",
             src = "v3/sweep_v3_results/summary.csv"),
  data.frame(figure = "A3 B", folder = "FigureA3/data", out = "synthetic_recall_by_mouse_band.csv",
             src = "v3/sweep_v3_results/r2_3_recall_by_band.csv"),
  data.frame(figure = "A3 C", folder = "FigureA3/data", out = "synthetic_callers_scores_by_dataset.csv",
             src = "v3/callers_scores_v3/scores_by_dataset.csv"))

manifest <- list()
add <- function(figure, path, source, how) {
  n <- nrow(utils::read.csv(path, check.names = FALSE))
  manifest[[length(manifest) + 1]] <<- data.frame(
    output = sub(paste0("^", OUT, "/"), "", path), figure = figure, source = source,
    how = how, rows = n, md5 = unname(tools::md5sum(path)))
}

# ---- 1. copy the five source files unchanged -----------------------------------
for (i in seq_len(nrow(COPIES))) {
  src <- file.path(PILOT, COPIES$src[i]); dst <- file.path(OUT, COPIES$folder[i], COPIES$out[i])
  if (!file.exists(src)) stop("Missing input: ", src)
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(src, dst, overwrite = TRUE))
  stopifnot(tools::md5sum(src) == tools::md5sum(dst))
  add(COPIES$figure[i], dst, paste0("<pilot>/", COPIES$src[i]), "copied unchanged")
}

# ---- 2. multipletR windows for the three example datasets ---------------------
windows <- function(dataset) {
  d <- utils::read.csv(file.path(SIM, dataset, "calls_per_barcode.csv"))
  cc <- data.frame(barcode = d$barcode, human_10x = d$GRCh38, mouse_10x = d$GRCm39,
                   call_10x = NA_character_)
  cc$total_reads   <- cc$human_10x + cc$mouse_10x
  cc$pct_mouse_10x <- cc$mouse_10x / cc$total_reads * 100
  cc$pct_human_10x <- cc$human_10x / cc$total_reads * 100
  res <- find_thr(cc, percent_lower = eval(defaults$T2), percent_upper = eval(defaults$T1),
                  reads_percentile = eval(defaults$T3),
                  overlap_drop_threshold = eval(defaults$overlapDrop),
                  mode_diff_increase_threshold = eval(defaults$modeDiff), verbose = FALSE)
  box <- function(lo, hi, floor, top) {
    inside <- cc$total_reads >= floor & cc$total_reads <= top &
              cc$pct_mouse_10x >= lo & cc$pct_mouse_10x <= hi
    list(inside = inside, row = data.frame(pct_mouse_low = lo, pct_mouse_high = hi,
         total_umi_low = floor, total_umi_high = top, droplets_inside = sum(inside)))
  }
  th <- res$thresholds; it <- res$initial_thresholds
  fin <- box(th$t2_human_pct, th$t1_mouse_pct, th$t3_lower_reads, th$upper_reads_fixed)
  # the final window must reproduce the stored multipletR calls exactly
  if (!all(fin$inside == as.logical(d$multipletR)))
    stop("Final window does not reproduce the stored multipletR calls for ", dataset)
  st <- box(it$t2_human_pct, it$t1_mouse_pct, it$t3_lower_reads, th$upper_reads_fixed)
  rbind(cbind(dataset = dataset, window = "start", st$row),
        cbind(dataset = dataset, window = "final", fin$row))
}
win <- do.call(rbind, lapply(EXAMPLES$dataset, windows))
wfile <- file.path(OUT, "FigureA1/data/synthetic_3p_v31_seed1_multipletR_windows.csv")
utils::write.csv(win, wfile, row.names = FALSE)
add("A1 C", wfile, paste0("<pilot>/v3/sim/3p_v31/<dataset>/calls_per_barcode.csv (3 datasets)"),
    paste0("computed: find_adaptive_thresholds_3t(), detect_multiplets() defaults, multipletR ",
           mr_version, "; final window checked against stored calls"))

# ---- 3. manifest and session info ---------------------------------------------
man <- do.call(rbind, manifest)
utils::write.csv(man, file.path(OUT, "MANIFEST.csv"), row.names = FALSE)
writeLines(c(paste("Exported", format(Sys.time(), "%Y-%m-%d %H:%M %Z"), "by export_appendixA_data.R"),
             paste("multipletR:", mr_version), "", capture.output(sessionInfo())),
           file.path(OUT, "sessionInfo.txt"))
print(win, row.names = FALSE)
cat("\nWrote", nrow(man), "files to", OUT, "\n")
