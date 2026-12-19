# ============================================================
# Supplementary table formatting functions
# Each reads a CSV (data) and returns a formatted flextable.
# Numbers/data live in supplementary/tables/, not here.
# ============================================================

library(flextable)

# ------------------------------------------------------------
# Shared layout for every supplementary table, called last.
# - widths: one value (inches) per column; the page text area is 6.5 in
# - fixed widths so Word does not squeeze columns or run past the margins
# - same font and size in all tables; a table stays on one page when it fits
# ------------------------------------------------------------
finish_supp_table <- function(ft, widths, size = 8, pad = 2) {
  stopifnot(length(widths) == length(ft$col_keys), sum(widths) <= 6.5 + 1e-6)
  ft <- font(ft, fontname = "Arial", part = "all")
  ft <- fontsize(ft, size = size, part = "all")
  ft <- padding(ft, padding.top = pad, padding.bottom = pad,
                padding.left = 2, padding.right = 2, part = "all")
  ft <- line_spacing(ft, space = 1, part = "all")
  ft <- set_table_properties(ft, layout = "fixed")
  ft <- width(ft, j = seq_along(widths), width = widths)
  ft <- paginate(ft, init = TRUE, hdr_ftr = TRUE)
  # the last row must not be tied to the caption of the next table
  last_part <- if (nrow_part(ft, "footer") > 0) "footer" else "body"
  ft <- keep_with_next(ft, i = nrow_part(ft, last_part), value = FALSE, part = last_part)
  ft
}

make_supp_table_S1 <- function(csv_path) {
  tab <- read.csv(csv_path, check.names = FALSE, colClasses = "character")

  # -- format big numbers with thousands separators --
  for (col in c("Total_Cells", "Total_Reads")) {
    tab[[col]] <- format(as.numeric(tab[[col]]), big.mark = "", trim = TRUE)
  }

  # -- clean display label for gemx dataset --
  tab$Dataset[tab$Dataset == "10k_hgmm_3p_gemx"] <- "10k_hgmm_3p"

  # -- URL footnote letters ONLY for rows with a real URL (http...) --
  has_url <- grepl("^http", tab$URL)
  url_full <- tab$URL[has_url]                       # the real URLs, in order
  letters_ref <- letters[seq_len(sum(has_url))]      # a, b, c, ... for those
  tab$URL[has_url] <- letters_ref                    # replace URL with its letter
  # non-URL rows (PDX) keep their text ("Available upon request")

  # -- group values: his exact wording, grouped layout like Table 1 --
  tab$Source <- ifelse(tab$Source == "VCU",
                       "Patient-Derived Xenograft",
                       "10x Genomics benchmark")
  tab$Source <- factor(tab$Source,
                       levels = c("10x Genomics benchmark", "Patient-Derived Xenograft"))

  # -- display columns; Source becomes the grouping variable --
  tab <- tab[, c("Source", "Dataset", "Full_name", "Type",
                 "Total_Cells", "Total_Reads", "Chemistry", "Expected_Total_Multiplet_Rate", "URL")]

  grouped <- as_grouped_data(tab, groups = "Source")
  ft <- as_flextable(grouped, hide_grouplabel = TRUE)
  group_rows <- which(!is.na(grouped$Source))

  ft <- set_header_labels(ft,
                          Dataset     = "Dataset",
                          Full_name   = "Full dataset name",
                          Type        = "Type/Cancer",
                          Total_Cells = "Total Cells",
                          Total_Reads = "Total Reads",
                          Chemistry   = "Chemistry",
                          Expected_Total_Multiplet_Rate = "Expected Total Multiplet Rate",
                          URL         = "URL")
  ft <- theme_booktabs(ft)

  ft <- align(ft, align = "left", part = "all")
  ft <- align(ft, j = c("Total_Cells", "Total_Reads"), align = "center", part = "all")
  ft <- align(ft, j = "URL", align = "center", part = "all")
  ft <- bold(ft, part = "header")

  # -- style group-header rows: bold + left --
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")

  # -- footer: one real URL per line, "a) https://..." --
  footnotes <- paste0(letters_ref, ") ", url_full)
  ft <- add_footer_lines(ft, values = footnotes)

  finish_supp_table(ft, widths = c(0.84, 1.39, 0.78, 0.44, 0.70, 0.98, 0.58, 0.79),
                    pad = 1)   # long table: tighter rows so it fits one page with its caption
}


make_supp_table_S2 <- function(csv_path) {
  tab <- read.csv(csv_path, check.names = FALSE)

  # ── REVERSED difference: GRCm39 - mm10 (his comment; matches Table 4 direction) ──
  tab$Difference <- tab$GRCm39 - tab$mm10   # negative = fewer multiplets with GRCm39

  # ── Sort ONLY the PDX block alphabetically; benchmark order unchanged ──
  is_pdx <- tab$Type == "PDX"
  pdx_sorted <- tab[is_pdx, ][order(tab$Dataset[is_pdx]), ]
  tab <- rbind(tab[!is_pdx, ], pdx_sorted)
  rownames(tab) <- NULL

  # ── group means (computed on the reversed difference) ──
  m10 <- round(mean(tab$Difference[tab$Type == "10X benchmark"]))
  mpd <- round(mean(tab$Difference[tab$Type == "PDX"]))

  # ── clean display label + his exact group wording ──
  tab$Dataset[tab$Dataset == "10k_hgmm_3p_gemx"] <- "10k_hgmm_3p"
  tab$Type[tab$Type == "10X benchmark"] <- "10x Genomics benchmark"
  tab$Type[tab$Type == "PDX"]           <- "Patient-Derived Xenograft"
  tab$Type <- factor(tab$Type, levels = c("10x Genomics benchmark", "Patient-Derived Xenograft"))

  # ── keep display columns; Type becomes the grouping variable ──
  tab2 <- tab[, c("Type", "Dataset", "mm10", "GRCm39", "Difference")]

  # ── turn Type into grouped ROW HEADERS (removes it as a column) ──
  grouped <- as_grouped_data(tab2, groups = "Type")

  # ── append the two mean rows at the bottom (label in Dataset column) ──
  mean_rows <- data.frame(
    Dataset    = c("Mean (10x Genomics benchmark)", "Mean (Patient-Derived Xenograft)"),
    mm10       = c(NA, NA),
    GRCm39     = c(NA, NA),
    Difference = c(m10, mpd),
    stringsAsFactors = FALSE
  )
  # grouped has a leading Type column (NA for data rows); add it so rbind matches
  mean_rows <- cbind(Type = c(NA, NA), mean_rows)
  grouped2 <- rbind(grouped, mean_rows)

  ft <- as_flextable(grouped2, hide_grouplabel = TRUE)

  # identify row types in grouped2
  is_group_hdr <- !is.na(grouped2$Type)                      # the 2 group-header rows
  is_mean_row  <- grepl("^Mean", grouped2$Dataset) & !is.na(grouped2$Dataset)
  group_rows   <- which(is_group_hdr)
  mean_rows_i  <- which(is_mean_row)
  n_all        <- nrow(grouped2)

  # ── headers ──
  ft <- set_header_labels(ft,
                          Dataset = "Dataset",
                          mm10 = "mm10", GRCm39 = "GRCm39",
                          Difference = "Difference (GRCm39 \u2212 mm10)")   # reversed header
  ft <- theme_booktabs(ft)

  # ── formatting ──
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = "Dataset", align = "left", part = "body")
  ft <- bold(ft, part = "header")
  ft <- colformat_num(ft, j = c("mm10", "GRCm39", "Difference"), digits = 0, big.mark = "", na_str = "")

  # ── style group-header rows: bold + left ──
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")

  # ── bold the mean rows ──
  ft <- bold(ft, i = mean_rows_i, part = "body")

  # ── divider line above the mean rows ──
  ft <- hline(ft, i = mean_rows_i[1] - 1,
              border = officer::fp_border(color = "gray40", width = 1.2), part = "body")

  finish_supp_table(ft, widths = c(2.40, 0.90, 0.90, 2.00))
}



make_supp_table_S3 <- function(csv_path) {
  tab <- read.csv(csv_path, check.names = FALSE)

  # ── Sort ONLY the PDX block alphabetically; benchmark order unchanged ──
  is_pdx <- tab$Type == "PDX"
  pdx_sorted <- tab[is_pdx, ][order(tab$Dataset[is_pdx]), ]
  tab <- rbind(tab[!is_pdx, ], pdx_sorted)
  rownames(tab) <- NULL

  # ── group means (computed before grouping) ──
  hum10 <- round(mean(tab$d_human[tab$Type == "10X benchmark"]), 1)
  mou10 <- round(mean(tab$d_mouse[tab$Type == "10X benchmark"]), 1)
  humpd <- round(mean(tab$d_human[tab$Type == "PDX"]), 1)
  moupd <- round(mean(tab$d_mouse[tab$Type == "PDX"]), 1)

  # ── clean display label + his exact group wording ──
  tab$Dataset[tab$Dataset == "10k_hgmm_3p_gemx"] <- "10k_hgmm_3p"
  tab$Type[tab$Type == "10X benchmark"] <- "10x Genomics benchmark"
  tab$Type[tab$Type == "PDX"]           <- "Patient-Derived Xenograft"
  tab$Type <- factor(tab$Type, levels = c("10x Genomics benchmark", "Patient-Derived Xenograft"))

  # ── keep display columns; Type becomes the grouping variable ──
  tab2 <- tab[, c("Type", "Dataset", "d_human", "d_mouse")]

  # ── turn Type into grouped ROW HEADERS (removes it as a column) ──
  grouped <- as_grouped_data(tab2, groups = "Type")

  # ── append the two mean rows at the bottom (label in Dataset column) ──
  mean_rows <- data.frame(
    Dataset = c("Mean (10x Genomics benchmark)", "Mean (Patient-Derived Xenograft)"),
    d_human = c(hum10, humpd),
    d_mouse = c(mou10, moupd),
    stringsAsFactors = FALSE
  )
  mean_rows <- cbind(Type = c(NA, NA), mean_rows)   # match grouped's leading Type col
  grouped2 <- rbind(grouped, mean_rows)

  ft <- as_flextable(grouped2, hide_grouplabel = TRUE)

  # identify row types
  group_rows  <- which(!is.na(grouped2$Type))
  mean_rows_i <- which(grepl("^Mean", grouped2$Dataset) & !is.na(grouped2$Dataset))

  # ── headers ──
  ft <- set_header_labels(ft,
                          Dataset = "Dataset",
                          d_human = "\u0394 human reads (GRCm39 \u2212 mm10)",
                          d_mouse = "\u0394 mouse reads (GRCm39 \u2212 mm10)")
  ft <- theme_booktabs(ft)

  # ── formatting ──
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = "Dataset", align = "left", part = "body")
  ft <- bold(ft, part = "header")
  ft <- colformat_num(ft, j = c("d_human", "d_mouse"), digits = 1, big.mark = "", na_str = "")

  # ── style group-header rows: bold + left ──
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")

  # ── bold the mean rows ──
  ft <- bold(ft, i = mean_rows_i, part = "body")

  # ── divider line above the mean rows ──
  ft <- hline(ft, i = mean_rows_i[1] - 1,
              border = officer::fp_border(color = "gray40", width = 1.2), part = "body")

  finish_supp_table(ft, widths = c(2.30, 2.10, 2.10))
}


make_supp_table_S4 <- function(csv_path) {
  cmp <- read.csv(csv_path, check.names = FALSE)

  # ── Sort ONLY the PDX block alphabetically; benchmark order unchanged ──
  is_pdx <- cmp$Type == "PDX"
  pdx_sorted <- cmp[is_pdx, ][order(cmp$Dataset[is_pdx]), ]
  cmp <- rbind(cmp[!is_pdx, ], pdx_sorted)
  rownames(cmp) <- NULL

  # ── format one method as "v9 -> v10 (delta)" ──
  fmt <- function(a, b) {
    d <- b - a
    paste0(a, " \u2192 ", b, " (", ifelse(d > 0, paste0("+", d), as.character(d)), ")")
  }

  # ── clean display label + his exact group wording ──
  cmp$Dataset[cmp$Dataset == "10k_hgmm_3p_gemx"] <- "10k_hgmm_3p"
  grp <- cmp$Type
  grp[grp == "10X benchmark"] <- "10x Genomics benchmark"
  grp[grp == "PDX"]           <- "Patient-Derived Xenograft"

  disp <- data.frame(
    Type          = factor(grp, levels = c("10x Genomics benchmark", "Patient-Derived Xenograft")),
    Dataset       = cmp$Dataset,
    `10X`         = fmt(cmp$tenx_cr9, cmp$tenx_cr10),
    Scrublet      = fmt(cmp$scr_cr9,  cmp$scr_cr10),
    Initial       = fmt(cmp$init_cr9, cmp$init_cr10),
    `Our method`  = fmt(cmp$our_cr9,  cmp$our_cr10),
    check.names = FALSE, stringsAsFactors = FALSE
  )

  # ── turn Type into grouped ROW HEADERS (removes it as a column) ──
  grouped <- as_grouped_data(disp, groups = "Type")
  ft <- as_flextable(grouped, hide_grouplabel = TRUE)

  # group-header rows
  group_rows <- which(!is.na(grouped$Type))

  # ── headers ──
  ft <- set_header_labels(ft,
                          Dataset = "Dataset", `10X` = "10x",
                          Scrublet = "Scrublet", Initial = "Initial region",
                          `Our method` = "multipletR")
  ft <- theme_booktabs(ft)

  # ── formatting ──
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = "Dataset", align = "left", part = "body")
  ft <- bold(ft, part = "header")

  # ── style group-header rows: bold + left ──
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")

  finish_supp_table(ft, widths = c(1.10, 1.35, 1.35, 1.35, 1.35))
}


make_supp_table_S5 <- function(csv_path) {
  tab <- read.csv(csv_path, check.names = FALSE, colClasses = "character")

  # ── Tag each dataset as benchmark or PDX ──
  benchmark_datasets <- c("5k_hgmm_3p", "10k_hgmm_3p", "hgmm_6k", "hgmm_12k")
  tab$Source <- ifelse(tab$Dataset %in% benchmark_datasets,
                       "10x Genomics benchmark", "Patient-Derived Xenograft")
  tab$Source <- factor(tab$Source,
                       levels = c("10x Genomics benchmark", "Patient-Derived Xenograft"))

  # ── Sort: benchmark block first, then PDX alphabetically ──
  is_bench <- tab$Source == "10x Genomics benchmark"
  bench_block <- tab[is_bench, ]
  pdx_block   <- tab[!is_bench, ][order(tab$Dataset[!is_bench]), ]
  tab <- rbind(bench_block, pdx_block)

  # ── Display commas on the T3 read columns ──
  for (col in c("T3_Init", "T3_Final")) {
    tab[[col]] <- format(as.numeric(tab[[col]]), big.mark = "", trim = TRUE)
  }

  # ── Column order: Source (grouping) + Dataset + the 12 threshold columns ──
  tab <- tab[, c("Source", "Dataset",
                 "T1_Init", "T1_Final", "T1_Steps", "T1_Stop",
                 "T2_Init", "T2_Final", "T2_Steps", "T2_Stop",
                 "T3_Init", "T3_Final", "T3_Steps", "T3_Stop")]

  # ── Turn Source into grouped ROW HEADERS (like Table 1) ──
  grouped <- as_grouped_data(tab, groups = "Source")
  ft <- as_flextable(grouped, hide_grouplabel = TRUE)
  group_rows <- which(!is.na(grouped$Source))

  # ── Column labels ──
  ft <- set_header_labels(ft,
                          Dataset = "Dataset",
                          T1_Init = "Init", T1_Final = "Final", T1_Steps = "Steps", T1_Stop = "Stop",
                          T2_Init = "Init", T2_Final = "Final", T2_Steps = "Steps", T2_Stop = "Stop",
                          T3_Init = "Init", T3_Final = "Final", T3_Steps = "Steps", T3_Stop = "Stop")

  # ── Top header row spanning T1 / T2 / T3 ──
  ft <- add_header_row(ft,
                       values = c("", "T1 Mouse %", "T2 Human %", "T3 Total Reads"),
                       colwidths = c(1, 4, 4, 4))

  ft <- theme_booktabs(ft)
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = "Dataset", align = "left", part = "body")
  ft <- bold(ft, part = "header")

  # ── Style the group-header rows: bold + left ──
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")

  finish_supp_table(ft, widths = c(0.83, rep(c(0.39, 0.42, 0.41, 0.67), 3)))
}


make_supp_table_S6 <- function(csv_path) {
  qt <- read.csv(csv_path, check.names = FALSE)

  # ── Sort ONLY the PDX block alphabetically; leave benchmark order as-is ──
  is_pdx <- qt$Type == "PDX"
  pdx_sorted <- qt[is_pdx, ][order(qt$Dataset[is_pdx]), ]
  qt <- rbind(qt[!is_pdx, ], pdx_sorted)
  rownames(qt) <- NULL

  # ── Relabel group values to his exact wording ──
  qt$Type[qt$Type == "10X benchmark"] <- "10x Genomics benchmark"
  qt$Type[qt$Type == "PDX"]           <- "Patient-Derived Xenograft"
  qt$Type <- factor(qt$Type, levels = c("10x Genomics benchmark", "Patient-Derived Xenograft"))

  # optional: clean display label for the gemx dataset
  qt$Dataset[qt$Dataset == "10k_hgmm_3p_gemx"] <- "10k_hgmm_3p"

  # ── compute winning columns per row (for bolding) ──
  ov_cols <- c("tenx_ov", "scr_ov", "our_ov")
  md_cols <- c("tenx_md", "scr_md", "our_md")
  ov_win <- ov_cols[apply(qt[, ov_cols], 1, which.max)]
  md_win <- md_cols[apply(qt[, md_cols], 1, which.min)]

  # ── keep only display columns (Dataset + methods); Type becomes the group ──
  keep <- c("Type", "Dataset", "tenx_N","tenx_ov","tenx_md",
            "scr_N","scr_ov","scr_md", "our_N","our_ov","our_md")
  qt2 <- qt[, keep]

  # ── turn Type into grouped ROW HEADERS (removes it as a column) ──
  grouped <- as_grouped_data(qt2, groups = "Type")
  ft <- as_flextable(grouped, hide_grouplabel = TRUE)

  # which rows in the grouped object are data vs group-headers
  is_data_row  <- !is.na(grouped$Dataset)
  data_rows    <- which(is_data_row)      # positions of the 9 data rows
  group_rows   <- which(!is_data_row)     # positions of the 2 group-header rows

  # ── header labels ──
  ft <- set_header_labels(ft,
                          Dataset="Dataset",
                          tenx_N="N", tenx_ov="Overlap %", tenx_md="Mode diff",
                          scr_N="N",  scr_ov="Overlap %",  scr_md="Mode diff",
                          our_N="N",  our_ov="Overlap %",  our_md="Mode diff")
  ft <- add_header_row(ft,
                       values = c("", "10x CellRanger", "Scrublet", "multipletR"),
                       colwidths = c(1, 3, 3, 3))
  ft <- theme_booktabs(ft)

  # ── bold best overlap/mode diff per data row ──
  # data_rows[k] is the grouped-object row for the k-th original data row
  for (k in seq_along(data_rows)) {
    ft <- bold(ft, i = data_rows[k], j = ov_win[k], part = "body")
    ft <- bold(ft, i = data_rows[k], j = md_win[k], part = "body")
  }

  # ── formatting ──
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = "Dataset", align = "left", part = "body")
  ft <- bold(ft, part = "header")
  ft <- colformat_double(ft, j = c("tenx_ov","scr_ov","our_ov"), digits = 2)
  ft <- colformat_double(ft, j = c("tenx_md","scr_md","our_md"), digits = 3)
  ft <- colformat_double(ft, j = c("tenx_N","scr_N","our_N"),    digits = 0)

  # ── style group-header rows: bold + left ──
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")

  finish_supp_table(ft, widths = c(0.95, rep(c(0.45, 0.70, 0.70), 3)))
}

make_supp_table_agreement <- function(csv_path) {
  tab <- read.csv(csv_path, check.names = FALSE)

  # ── map the venn labels to display names + benchmark/PDX group ──
  disp_map <- c(
    "5k_hgmm_3p"="5k_hgmm_3p", "10k_hgmm_3p_gemx"="10k_hgmm_3p",
    "hgmm_6k"="hgmm_6k", "hgmm_12k"="hgmm_12k",
    "BC37"="VCU-BC-037", "BC74"="VCU-BC-074", "CO63"="VCU-CO-063",
    "PC65"="VCU-PC-065", "PC67"="VCU-PC-067")
  benchmark <- c("5k_hgmm_3p","10k_hgmm_3p_gemx","hgmm_6k","hgmm_12k")

  tab$Source <- ifelse(tab$dataset %in% benchmark,
                       "10x Genomics benchmark", "Patient-Derived Xenograft")
  tab$Source <- factor(tab$Source,
                       levels = c("10x Genomics benchmark", "Patient-Derived Xenograft"))
  tab$Dataset <- as.character(disp_map[tab$dataset])

  # ── benchmark block as given, then PDX alphabetically ──
  bench_block <- tab[tab$Source == "10x Genomics benchmark", , drop = FALSE]
  pdx_block   <- tab[tab$Source != "10x Genomics benchmark", , drop = FALSE]
  pdx_block   <- pdx_block[order(pdx_block$Dataset), ]
  tab <- rbind(bench_block, pdx_block)

  tab <- tab[, c("Source", "Dataset",
                 "n_10x", "n_scrublet", "n_our",
                 "all_three", "our_and_10x", "our_and_scrub", "x10x_and_scrub",
                 "only_10x", "only_scrublet", "only_our")]

  grouped <- as_grouped_data(tab, groups = "Source")
  ft <- as_flextable(grouped, hide_grouplabel = TRUE)
  group_rows <- which(!is.na(grouped$Source))

  ft <- set_header_labels(ft,
                          Dataset = "Dataset",
                          n_10x = "10x", n_scrublet = "Scrublet", n_our = "multipletR",
                          all_three = "All three",
                          our_and_10x = "multipletR and 10x",
                          our_and_scrub = "multipletR and Scrublet",
                          x10x_and_scrub = "10x and Scrublet",
                          only_10x = "10x only", only_scrublet = "Scrublet only", only_our = "multipletR only")

  ft <- add_header_row(ft,
                       values = c("", "Multiplets called", "Shared between methods", "Called by one method only"),
                       colwidths = c(1, 3, 4, 3))

  ft <- theme_booktabs(ft)
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = "Dataset", align = "left", part = "body")
  ft <- bold(ft, part = "header")
  ft <- colformat_num(ft, j = c("n_10x","n_scrublet","n_our","all_three",
                                "our_and_10x","our_and_scrub","x10x_and_scrub",
                                "only_10x","only_scrublet","only_our"), digits = 0, big.mark = "")
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")
  finish_supp_table(ft, widths = c(1.00, 0.42, 0.56, 0.64, 0.46, 0.64, 0.64, 0.56, 0.42, 0.56, 0.60))
}


make_supp_table_order <- function(csv_path) {
  tab <- read.csv(csv_path, check.names = FALSE)
  benchmark <- c("5k_hgmm_3p","10k_hgmm_3p_gemx","hgmm_6k","hgmm_12k")
  tab$Source <- ifelse(tab$dataset %in% benchmark,
                       "10x Genomics benchmark", "Patient-Derived Xenograft")
  tab$Source <- factor(tab$Source,
                       levels = c("10x Genomics benchmark", "Patient-Derived Xenograft"))
  tab$Dataset <- ifelse(tab$dataset == "10k_hgmm_3p_gemx", "10k_hgmm_3p", tab$dataset)

  bench <- tab[tab$Source == "10x Genomics benchmark", , drop = FALSE]
  pdx   <- tab[tab$Source != "10x Genomics benchmark", , drop = FALSE]
  pdx   <- pdx[order(pdx$Dataset), ]
  tab   <- rbind(bench, pdx)

  tab <- tab[, c("Source","Dataset",
                 "c_T1T2T3","c_T1T3T2","c_T2T1T3","c_T2T3T1","c_T3T1T2","c_T3T2T1")]
  grouped <- as_grouped_data(tab, groups = "Source")
  ft <- as_flextable(grouped, hide_grouplabel = TRUE)
  group_rows <- which(!is.na(grouped$Source))

  ft <- set_header_labels(ft, Dataset = "Dataset",
                          c_T1T2T3="T1,T2,T3", c_T1T3T2="T1,T3,T2", c_T2T1T3="T2,T1,T3",
                          c_T2T3T1="T2,T3,T1", c_T3T1T2="T3,T1,T2", c_T3T2T1="T3,T2,T1")
  ft <- add_header_row(ft, values = c("", "Multiplet count by update order"), colwidths = c(1,6))
  ft <- theme_booktabs(ft)
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = "Dataset", align = "left", part = "body")
  ft <- bold(ft, part = "header")
  ft <- colformat_num(ft, j = c("c_T1T2T3","c_T1T3T2","c_T2T1T3","c_T2T3T1","c_T3T1T2","c_T3T2T1"), digits = 0, big.mark = "")
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")
  finish_supp_table(ft, widths = c(1.10, rep(0.90, 6)))
}

make_supp_table_params <- function(csv_path) {
  tab <- read.csv(csv_path, check.names = FALSE)
  benchmark <- c("5k_hgmm_3p","10k_hgmm_3p_gemx","hgmm_6k","hgmm_12k")
  tab$Source <- ifelse(tab$dataset %in% benchmark,
                       "10x Genomics benchmark", "Patient-Derived Xenograft")
  tab$Source <- factor(tab$Source,
                       levels = c("10x Genomics benchmark", "Patient-Derived Xenograft"))
  tab$Dataset <- ifelse(tab$dataset == "10k_hgmm_3p_gemx", "10k_hgmm_3p", tab$dataset)

  bench <- tab[tab$Source == "10x Genomics benchmark", , drop = FALSE]
  pdx   <- tab[tab$Source != "10x Genomics benchmark", , drop = FALSE]
  pdx   <- pdx[order(pdx$Dataset), ]
  tab   <- rbind(bench, pdx)

  tab <- tab[, c("Source","Dataset",
                 "od5","od10","od15","od20","md05","md09","md13","md20","pt1","pt2","pt3","pt5")]
  grouped <- as_grouped_data(tab, groups = "Source")
  ft <- as_flextable(grouped, hide_grouplabel = TRUE)
  group_rows <- which(!is.na(grouped$Source))

  ft <- set_header_labels(ft, Dataset = "Dataset",
                          od5="5", od10="10", od15="15", od20="20",
                          md05="0.5", md09="0.9", md13="1.3", md20="2.0",
                          pt1="1", pt2="2", pt3="3", pt5="5")
  ft <- add_header_row(ft,
                       values = c("", "Overlap drop (default 10)", "Mode difference (default 0.9)", "Patience (default 3)"),
                       colwidths = c(1,4,4,4))
  ft <- theme_booktabs(ft)
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = "Dataset", align = "left", part = "body")
  ft <- bold(ft, part = "header")
  ft <- colformat_num(ft, j = c("od5","od10","od15","od20","md05","md09","md13","md20","pt1","pt2","pt3","pt5"), digits = 0, big.mark = "")
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")
  finish_supp_table(ft, widths = c(0.86, rep(0.47, 12)))
}

make_supp_table_synth_sensitivity <- function(csv_path) {
  tab <- read.csv(csv_path, check.names = FALSE, stringsAsFactors = FALSE)
  tab$Setting <- factor(tab$setting,
                        levels = c("Update order","Overlap drop","Mode difference","Patience"))
  tab <- tab[order(tab$Setting), c("Setting","value","mean_recall")]
  grouped <- as_grouped_data(tab, groups = "Setting")
  ft <- as_flextable(grouped, hide_grouplabel = TRUE)
  group_rows <- which(!is.na(grouped$Setting))
  ft <- set_header_labels(ft, value = "Value", mean_recall = "Mean recall")
  ft <- theme_booktabs(ft)
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = "value", align = "left", part = "body")
  ft <- bold(ft, part = "header")
  ft <- colformat_double(ft, j = "mean_recall", digits = 3)
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")
  finish_supp_table(ft, widths = c(3.00, 2.00))
}

# Appendix A, source datasets: the data are typed in the Rmd chunk and passed as a data frame
make_appendix_table_source_data <- function(tab, urls) {
  tab$Chemistry <- factor(tab$Chemistry, levels = unique(tab$Chemistry))
  grouped <- as_grouped_data(tab, groups = "Chemistry")
  ft <- as_flextable(grouped, hide_grouplabel = TRUE)
  group_rows <- which(!is.na(grouped$Chemistry))
  ft <- set_header_labels(ft,
                          Full_name = "Full dataset name",
                          Cell_Ranger = "Cell Ranger / ref.",
                          Median_Reads = "Median Reads")
  ft <- theme_booktabs(ft)
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = c("Dataset", "Full_name"), align = "left", part = "all")
  ft <- bold(ft, part = "header")
  ft <- bold(ft, i = group_rows, part = "body")
  ft <- align(ft, i = group_rows, align = "left", part = "body")
  ft <- add_footer_lines(ft, values = paste0(letters[seq_along(urls)], ") ", urls))
  finish_supp_table(ft, widths = c(0.85, 2.05, 0.60, 1.05, 0.80, 0.80, 0.35))
}


# ------------------------------------------------------------
# Appendix C: code map for the main figures (Reviewer 2, minor 1)
# ------------------------------------------------------------
make_appendix_code_map <- function(csv_path) {
  tab <- read.csv(csv_path, check.names = FALSE, colClasses = "character",
                  encoding = "UTF-8")
  # let long repository paths break after "/" and "_" in Word
  zw <- "\u200b"
  for (col in c("Input", "Analysis", "FigureCode"))
    tab[[col]] <- gsub("([/_])", paste0("\\1", zw), tab[[col]])
  # optional "Shared" row: steps used by several figures, shown full width
  # above the column headers (two stacked tables)
  is_shared <- tab$Figure == "Shared"
  shared_txt <- tab$Analysis[is_shared]
  shared_lab <- tab$Input[is_shared]
  tab <- tab[!is_shared, ]
  ft <- flextable(tab)
  ft <- set_header_labels(ft,
                          Figure     = "Figure",
                          Input      = "Input data",
                          Analysis   = "Analysis code (output)",
                          FigureCode = "Figure code (output)",
                          Combined   = "Combined in")
  ft <- theme_booktabs(ft)
  if (length(shared_txt) > 0) {
    ft <- add_header_lines(ft, values = shared_txt, top = TRUE)
    ft <- bold(ft, i = seq_along(shared_txt), part = "header", bold = FALSE)
    ft <- compose(ft, i = seq_along(shared_txt), j = 1, part = "header",
                  value = as_paragraph(as_b(paste0(shared_lab, ". ")),
                                       as_chunk(shared_txt)))
    ft <- border_inner_h(ft, part = "header",
                         border = officer::fp_border(width = 0))
    ft <- hline(ft, i = length(shared_txt), part = "header",
                border = officer::fp_border(width = 1))
  }
  ft <- align(ft, align = "left", part = "all")
  ft <- valign(ft, valign = "top", part = "body")
  ft <- bold(ft, i = nrow_part(ft, "header"), part = "header")  # column names only
  finish_supp_table(ft, widths = c(0.45, 1.30, 1.95, 1.90, 0.90))
}
