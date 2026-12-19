# =============================================================================
#  06_export_for_multipletR_manuscript.R        (run on Cardinal)
#  Exports the cluster-only data that the dozmorovlab/multipletR_manuscript
#  repository needs, in its file layout and names:
#
#   FigureS2/data/VCU-PC-065_<mm10|GRCm39>_demuxafy_solo_calls.csv
#       barcode, scds_DropletType, scDblFinder_DropletType,
#       DoubletDetection_DropletType, solo_score, solo_call_07
#       from Demuxafy <id>_combined_results.tsv and Solo solo_doublets_singlets.tsv
#       (Supplementary Figure S2 panels A, B)
#   FigureS8/data/<dataset>_GRCm39_umap_coordinates.csv
#       barcode, umap_1, umap_2 from umap_out/<dataset>_umap.rds, in cell order
#       (Supplementary Figure S8)
#   umap_settings.csv   the PCs (dims) and seed RunUMAP actually used, read from
#                       each saved object; settles the PC-067 question (20 vs 40)
#   MANIFEST.csv        every output: figure panel, source file, rows, md5
#   sessionInfo.txt
#
#  Checks: the S2 doublet counts must match the published figure
#  (mm10 1588/673/76/928; GRCm39 1617/714/77/843 for scds/scDblFinder/
#  DoubletDetection/Solo); the script stops if they do not.
#
#  Run on Cardinal (an R module with SeuratObject):
#      Rscript 06_export_for_multipletR_manuscript.R
#  Output: $GB_SCRIPTS_ROOT/Demuxafy_March_2026/export_multipletR_manuscript/
# =============================================================================
suppressPackageStartupMessages({ library(SeuratObject); library(tools) })

ROOT <- Sys.getenv("GB_SCRIPTS_ROOT", unset = "/global/home/gbbulut/GB_scripts")
DEMUXAFY_DIR <- file.path(ROOT, "Demuxafy_March_2026/Demuxafy_CR10")
UMAP_DIR     <- file.path(ROOT, "Demuxafy_March_2026/make_umaps/umap_out")
OUT          <- file.path(ROOT, "Demuxafy_March_2026/export_multipletR_manuscript")

manifest <- list()
add <- function(figure, path, source, how) {
  manifest[[length(manifest) + 1]] <<- data.frame(
    output = sub(paste0("^", OUT, "/"), "", path), figure = figure, source = source, how = how,
    rows = nrow(read.csv(path)), md5 = unname(md5sum(path)))
}

# ---- 1. Supplementary Figure S2 A, B: Demuxafy + Solo calls for VCU-PC-065 ----
EXPECTED <- list(mm10   = c(scds = 1588, scDblFinder = 673, DoubletDetection = 76, solo = 928),
                 GRCm39 = c(scds = 1617, scDblFinder = 714, DoubletDetection = 77, solo = 843))
dir.create(file.path(OUT, "FigureS2/data"), recursive = TRUE, showWarnings = FALSE)
for (ref in names(EXPECTED)) {
  id <- paste0("VCU-PC-065_", ref)
  comb_f <- file.path(DEMUXAFY_DIR, paste0(id, "_combined"), paste0(id, "_combined_results.tsv"))
  solo_f <- file.path(DEMUXAFY_DIR, paste0(id, "_solo"), "solo_doublets_singlets.tsv")
  for (f in c(comb_f, solo_f)) if (!file.exists(f)) stop("Missing: ", f)
  comb <- read.delim(comb_f, check.names = FALSE)
  names(comb)[names(comb) == "Barcode"] <- "barcode"
  solo <- read.delim(solo_f, check.names = FALSE)
  d <- merge(comb[, c("barcode", "scds_DropletType", "scDblFinder_DropletType",
                      "DoubletDetection_DropletType")],
             solo[, c("barcode", "solo_score", "solo_call_07")], by = "barcode", sort = FALSE)
  got <- c(scds = sum(d$scds_DropletType == "doublet", na.rm = TRUE),
           scDblFinder = sum(d$scDblFinder_DropletType == "doublet", na.rm = TRUE),
           DoubletDetection = sum(d$DoubletDetection_DropletType == "doublet", na.rm = TRUE),
           solo = sum(d$solo_call_07 == "Doublet", na.rm = TRUE))
  cat(id, ":", paste(names(got), got, sep = " ", collapse = " | "), "\n")
  if (!all(got == EXPECTED[[ref]]))   # compare values (counts are integers, expected are doubles)
    stop(id, ": doublet counts differ from the published figure: ",
         paste(got, collapse = "/"), " vs ", paste(EXPECTED[[ref]], collapse = "/"))
  out_f <- file.path(OUT, "FigureS2/data", paste0(id, "_demuxafy_solo_calls.csv"))
  write.csv(d, out_f, row.names = FALSE)
  add(paste("S2", if (ref == "mm10") "A" else "B"), out_f,
      paste(sub(paste0(ROOT, "/"), "<GB_scripts>/", c(comb_f, solo_f)), collapse = " + "),
      "columns selected and joined on barcode; counts checked against the published figure")
}

# ---- 2. Supplementary Figure S8: UMAP coordinates + the settings actually used ----
DATASETS <- c("5k_hgmm_3p", "10k_hgmm_3p_gemx", "hgmm_6k", "hgmm_12k",
              "VCU-BC-037", "VCU-BC-074", "VCU-CO-063", "VCU-PC-065", "VCU-PC-067")
dir.create(file.path(OUT, "FigureS8/data"), recursive = TRUE, showWarnings = FALSE)
settings <- list()
for (ds in DATASETS) {
  rds <- file.path(UMAP_DIR, paste0(ds, "_umap.rds"))
  if (!file.exists(rds)) stop("Missing: ", rds)
  obj <- readRDS(rds)
  emb <- Embeddings(obj, "umap")
  out_f <- file.path(OUT, "FigureS8/data", paste0(ds, "_GRCm39_umap_coordinates.csv"))
  write.csv(data.frame(barcode = colnames(obj), umap_1 = emb[, 1], umap_2 = emb[, 2]),
            out_f, row.names = FALSE)
  add(paste("S8", if (grepl("^VCU", ds)) "B" else "A"), out_f,
      paste0("<GB_scripts>/Demuxafy_March_2026/make_umaps/umap_out/", ds, "_umap.rds"),
      "Embeddings(obj, \"umap\") in cell order")
  cmd <- obj@commands[[grep("^RunUMAP", names(obj@commands))[1]]]
  dims <- if (is.null(cmd)) NA else cmd$dims
  settings[[ds]] <- data.frame(dataset = ds, cells = ncol(obj),
    umap_dims = if (all(is.na(dims))) NA else paste0(min(dims), ":", max(dims)),
    umap_seed = if (is.null(cmd)) NA else cmd$seed.use,
    run_time = if (is.null(cmd)) NA else format(cmd@time.stamp))
}
st <- do.call(rbind, settings)
write.csv(st, file.path(OUT, "umap_settings.csv"), row.names = FALSE)
print(st, row.names = FALSE)

# ---- 3. manifest + session -----------------------------------------------------
write.csv(do.call(rbind, manifest), file.path(OUT, "MANIFEST.csv"), row.names = FALSE)
writeLines(c(paste("Exported", format(Sys.time(), "%Y-%m-%d %H:%M %Z"),
                   "by 06_export_for_multipletR_manuscript.R on", Sys.info()[["nodename"]]),
             "", capture.output(sessionInfo())), file.path(OUT, "sessionInfo.txt"))
cat("\nWrote", length(manifest), "files to", OUT, "\n")
