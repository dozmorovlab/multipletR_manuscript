# multipletR manuscript: code and data to reproduce the figures and tables

This repository holds the plotting code and the results data behind the figures and tables of the
multipletR manuscript: the four main figures, Supplementary Figures S1–S11, Appendix Figures A1–A3 and
the Supplementary Tables. Each figure has its own folder with the R script(s) that draw it, a `data/`
folder with the inputs, and the published figure for comparison (`FigureN_published.png`).

An interactive demo of the multipletR threshold expansion is available as a Shiny app: https://bb7ja8-gamze-bulut.shinyapps.io/multipletR-expansion/

The scripts only plot (or, for the tables, format). They start from results tables: per-barcode read
counts and calls, multiplet counts, t-SNE coordinates, differential expression statistics. The upstream
analysis (alignment, multiplet calling, the multipletR algorithm, Seurat processing, differential
expression, synthetic data generation) is not part of this repository. Each section below says which
analysis produced each input. When the plotting code or an input could not be found, the section says
so under **Missing** and describes what is needed.

## Contents

```
multipletR_manuscript/
├── multipletR_manuscript.Rproj    marks the repository root; the scripts locate their data from it
├── Figure1/ ... Figure4/          main figures
├── FigureS1/ ... FigureS11/       Supplementary Figures S1-S11
├── FigureA1/ ... FigureA3/        Appendix Figures A1-A3 (Supplementary Appendix A)
├── data_export/                   scripts that exported the S2, S8 and Appendix A inputs from the analysis outputs
└── SupplementaryTables/           Supplementary Tables S1-S9, S14 and the Appendix A and C tables
```

Each figure folder holds `plot_*.R` (one or more scripts), `data/` (inputs, when any are included) and
`FigureN_published.png`. Each script writes to `<folder>/output/` (created on first run; not tracked by
git).

## Requirements

R (tested with R 4.6.0) and these CRAN packages (tested versions in parentheses):
ggplot2 (4.0.4), svglite (2.2.2), ragg (1.5.2), patchwork (1.3.2), gridExtra (2.3.1), png (0.1.9),
cowplot (1.2.0), ggrepel (0.9.8), eulerr (7.1.0), UpSetR (1.4.0), scales (1.4.0), dplyr (1.2.1),
tidyr (1.3.2), tibble (3.3.1), purrr (1.2.2), stringr (1.6.0), readr (2.2.0), readxl (1.5.0),
flextable (0.9.11), officer (0.7.9).

```r
install.packages(c("ggplot2", "svglite", "ragg", "patchwork", "gridExtra", "png", "cowplot",
                   "ggrepel", "eulerr", "UpSetR", "scales", "dplyr", "tidyr", "tibble", "purrr",
                   "stringr", "readr", "readxl", "flextable", "officer"))
```

Supplementary Figure S8 also needs Seurat (5.5.1), SeuratObject (5.4.0) and Matrix (1.7.5).

Several plots contain non-ASCII characters (primes, dashes, ±). Run R in a UTF-8 locale (the default
in RStudio and in most terminals); the scripts that need it switch R to UTF-8 characters when it runs in
the C locale.

## How to run

Open `multipletR_manuscript.Rproj` in RStudio, open a script and click **Source**. Or, from a terminal
in the repository folder:

```sh
for f in Figure*/plot_*.R SupplementaryTables/render_*.R; do Rscript "$f"; done
```

The scripts find the repository root by looking for `multipletR_manuscript.Rproj` above the working
directory, so they can be run from any folder inside the repository. All included scripts run on the
included data. Supplementary Figures S1 and S4–S7 have no plotting script yet; see their sections.

## Overview: main figures

| Figure | Panels | Script | Input (`FigureN/data/`) | Output (`FigureN/output/`) |
|---|---|---|---|---|
| 1 | A | `plot_figure1_cellranger_classification.R` | `Figure1A_schematic.png` (static image) | `Figure_1.png`, `.svg` |
| 1 | B, C | same | `hgmm_12k_GRCm39_barcode_reads_and_calls.csv` | same |
| 1 | D, E | same | `VCU-PC-065_GRCm39_barcode_reads_and_calls.csv` | same |
| 2 | A–C | `plot_figure2_adaptive_thresholds.R` | `hgmm_6k_GRCm39_barcode_reads_and_calls.csv`, `hgmm_6k_adaptive_thresholds.csv`, `hgmm_6k_adaptive_selection.csv`, `hgmm_6k_distribution_metrics.csv` | `Figure_2.png`, `.svg`, `panels/Figure2_Panel{A,B,C}.*` |
| 3 | A | `plot_figure3_benchmark_vs_scrublet.R` | `SuppTableS8_method_agreement.csv` | `Figure_3.png`, `.svg`, `panels/Figure_3A.svg` |
| 3 | B | same | `SuppTableS8_method_agreement.csv`, `Table1_multiplet_detection.csv` | `panels/Figure_3B.svg`, `Figure_3_metrics.csv` |
| 3 | C | same | `SuppTableS9_distribution_quality.csv` | `panels/Figure_3C.svg` |
| 4 | A, B | `plot_figure4AB_tsne_species_celltypes.R` | `PDAC_PDX_tsne_all_cells.csv` | `Figure4A_tsne_genome_call.*`, `Figure4B_tsne_cell_types.*` |
| 4 | C, D | `plot_figure4CD_delta_scatterplots.R` | `SuppTableS10_DE_human_all_cells.xlsx`, `SuppTableS12_DE_mouse_all_cells.xlsx` | `Figure4C_delta_scatter_human_multipletR.*`, `Figure4D_delta_scatter_mouse_multipletR.*`, `Figure4CD_delta_scatter_summary.csv` |

Figures 1, 2 and 4 were assembled in Inkscape for the manuscript (panel placement, panel letters,
"Figure N" label). The scripts produce the same plots, and for Figures 1 and 2 a code-assembled layout,
so the reproduced figures can differ from `FigureN_published.png` in layout but not in content.
Figure 3 is produced entirely by its script, with no manual steps.

## Overview: supplementary figures and tables

Status: **reproduced** = the script runs on the included data; **data missing** = the script is
included but an input could not be found; **code missing** = no plotting code was found.

| Figure | Panels | Script | Input | Output (`<folder>/output/`) | Status |
|---|---|---|---|---|---|
| S1 | all | none | `FigureS2/data/*_GRCm39_barcode_reads_and_calls.csv`, Table S7 | — | code missing |
| S2 | A, B | `plot_figureS2_percent_mouse_by_method.R` | `VCU-PC-065_{mm10,GRCm39}_barcode_reads_and_calls.csv`, `VCU-PC-065_{mm10,GRCm39}_demuxafy_solo_calls.csv` | `FigureS2A_VCU-PC-065_mm10_six_methods.*`, `FigureS2B_VCU-PC-065_GRCm39_six_methods.*`, `Figure_S2.*` | reproduced |
| S2 | C | same | `<dataset>_GRCm39_barcode_reads_and_calls.csv` (8 datasets) | `FigureS2C_scrublet_GRCm39_eight_datasets.*` | reproduced |
| S3 | A, B | `plot_figureS3_xengsort_vs_10x.R` | `xengsort_vs_10x_barcode_calls.csv` | `Figure_S3.png`, `.svg` | reproduced |
| S4 | — | none | `Figure2/data/` | — | code missing |
| S5 | all | none | per-step trace (missing), Tables S7, S9 | — | code and data missing |
| S6 | all | none | `FigureS2/data/`, Tables S7, S9 | — | code missing |
| S7 | A, B | none | `Figure3/output/Figure_3_metrics.csv` | — | code missing |
| S8 | A, B | `plot_figureS8_umap_multiplets.R` | `<dataset>_GRCm39_multiplet_calls.csv` (9), `<dataset>_GRCm39_umap_coordinates.csv` (9) | `FigureS8A_umap_10x_benchmark_datasets.*`, `FigureS8B_umap_PDX_datasets.*`, `Figure_S8.*` | reproduced |
| S9 | A, C | `plot_figureS9AC_tsne_human_mouse_by_condition.R` | `PDAC_PDX_tsne_human_cells.csv`, `PDAC_PDX_tsne_mouse_cells.csv` | `FigureS9A_tsne_human_by_condition.*`, `FigureS9C_tsne_mouse_by_condition.*` | reproduced |
| S9 | B, D | `plot_figureS9BD_celltype_composition_barplots.R` | `PDAC_PDX_celltype_composition_{human,mouse}.csv` | `FigureS9B_barplot_composition_human.*`, `FigureS9D_barplot_composition_mouse.*` | reproduced |
| S10 | A, B | `plot_figureS10AB_venn_upset_multiplet_callers.R` | `PDAC_PDX_multiplets_{10x,multipletR,Scrublet}.csv` | `FigureS10A_venn_multiplet_callers.*`, `FigureS10B_upset_multiplet_callers.*`, `FigureS10AB_multiplet_overlap_counts.csv` | reproduced |
| S10 | C | `plot_figureS10C_five_gene_signature_deltas.R` | `SuppTableS11_DE_human_GemResistant_5genes.csv` | `FigureS10C_five_gene_deltas.*`, `FigureS10C_five_gene_deltas_values.csv` | reproduced |
| S10 | D | `plot_figureS10D_hallmark_enrichment_barplot.R` | `PDAC_PDX_mouse_hallmark_enrichment.xlsx` | `FigureS10D_hallmark_enrichment_up_sig_up_fc.*` | reproduced |
| S11 | A–D | `plot_figureS11_delta_scatterplots_10x_scrublet.R` | `Figure4/data/SuppTableS10_DE_human_all_cells.xlsx`, `Figure4/data/SuppTableS12_DE_mouse_all_cells.xlsx` | `FigureS11{A,B,C,D}_delta_scatter_*.*`, `FigureS11_delta_scatter_summary.csv` | reproduced |
| A1 | A, B | `plot_figureA1A_pipeline_schematic.R`, `plot_figureA1B_dataset_settings.R` | none | `FigureA1A_pipeline_schematic.*`, `FigureA1B_dataset_settings.*` | reproduced |
| A1 | C | `plot_figureA1C_example_datasets.R` | `synthetic_3p_v31_*_seed1_calls_per_barcode.csv` (3), `synthetic_3p_v31_seed1_multipletR_windows.csv` | `FigureA1C_scatter_*.*`, `FigureA1C_legend.*`, `FigureA1C_preview_row.png` | reproduced |
| A2 | A–C | `plot_figureA2_multiplet_density_by_band.R` | `synthetic_3p_v31_human50_mult5_seed1_calls_per_barcode.csv` | `FigureA2A_scatter_bands.*`, `FigureA2B_density_by_band.*`, `FigureA2C_density_all_multiplets.*`, `FigureA2_band_counts.csv` | reproduced |
| A3 | A, B | `plot_figureA3AB_recall_by_setting_and_band.R` | `synthetic_sweep_summary_by_setting.csv`, `synthetic_recall_by_mouse_band.csv` | `FigureA3A_recall_by_setting.*`, `FigureA3B_recall_by_mouse_band.*` | reproduced |
| A3 | C | `plot_figureA3C_callers_precision_recall.R` | `synthetic_callers_scores_by_dataset.csv` | `FigureA3C_callers_precision_recall.*`, `FigureA3C_callers_precision_recall_summary.csv` | reproduced |
| Tables | S1–S9, S14, Appendix A, C | `SupplementaryTables/render_supplementary_tables.R` | `SupplementaryTables/data/*.csv` | `Supplementary_Tables.docx`, `.html` | reproduced |
| Tables | S10–S13 | none | Excel workbooks from the journal's website | — | not included (size) |

Supplementary figures were assembled in Inkscape or Illustrator (panel letters, layout). Inputs are in
the figure's own `data/` folder unless a path is given. The supplementary-figure sections come after the
main-figure sections; the tables section is last.

---

# Main figures

## Figure 1. PDX scRNA-seq overview and Cell Ranger multiplet classification

**Script:** `Figure1/plot_figure1_cellranger_classification.R`
<!-- Original code: multipletR.dev repository, manuscript/code/make_figure1.R -->
<!-- Changes from the original: input/output paths; legend label "Multiplets" -> "10X Multiplets" and row labels
     "10X benchmark (hgmm_12k)" -> "10x (hgmm_12k)", "PDX (PC65)" -> "PDX (VCU-PC-065)" to match the published figure;
     wider right plot margin so the last x tick label (200000) is not clipped; writes Figure_1.* instead of
     Figure1_reproduced.*; no longer copies itself and sessionInfo into a code/ folder. -->

| Panel | What it shows | Input |
|---|---|---|
| A | PDX and droplet schematic, barcode categories | `data/Figure1A_schematic.png` |
| B | hgmm_12k (10x benchmark): mouse vs human reads, colored by Cell Ranger call | `data/hgmm_12k_GRCm39_barcode_reads_and_calls.csv` |
| C | hgmm_12k: percent mouse vs total reads, 10% and 90% reference lines | same |
| D | VCU-PC-065 (PDX): mouse vs human reads | `data/VCU-PC-065_GRCm39_barcode_reads_and_calls.csv` |
| E | VCU-PC-065: percent mouse vs total reads | same |

**Data.**
- `*_GRCm39_barcode_reads_and_calls.csv`: one row per barcode in the Cell Ranger v10 filtered matrix
  (combined GRCh38 + GRCm39 reference). Columns: `barcode`, `GRCh38` (human reads), `mouse_reads`
  (GRCm39 reads), `call` (Cell Ranger `gem_classification.csv` call: GRCh38, GRCm39 or Multiplet),
  `scrublet_score`, `scrublet_pred` (Scrublet v0.2.3, seed 42), `total_reads`, `percent_mouse`. The
  script keeps barcodes with at least 500 total reads.
  <!-- Original data: multipletR.dev repository,
       manuscript/figures_main/figure_inputs/results_scrublet_CR10_seed42/hgmm_12k_GRCm39/scrublet_percent_plot_data.csv and
       manuscript/figures_main/figure_inputs/results_scrublet_CR10_seed42/VCU-PC-065_GRCm39/scrublet_percent_plot_data.csv;
       per make_figure1.R the files are also available from GEO GSE318034. -->
  <!-- Produced by: Cell Ranger v10 (Gamze/07_vcu_pdx_inhouse/01_align/01_submit_all_cellranger10.sh), Scrublet
       (Gamze/07_vcu_pdx_inhouse/02_multiplet_calling/04a_run_scrublet_one_seed42.py), merged by
       Gamze/07_vcu_pdx_inhouse/04_figures_tables/03_make_scrublet_percent_plots.R -->
- `Figure1A_schematic.png`: the panel A schematic.
  <!-- Original data: multipletR.dev repository, manuscript/figures_main/figure_inputs/cartooni.png -->

**Missing.** Panel A is not generated by code. It was drawn in Adobe Illustrator using Adobe Stock
images and is included as a finished image.

## Figure 2. The adaptive-threshold algorithm on hgmm_6k

**Script:** `Figure2/plot_figure2_adaptive_thresholds.R`
<!-- Original code: multipletR.dev repository, manuscript/code/make_figure2.R -->
<!-- Changes from the original: the original sourced alexandra_gerveni/FUNCTIONS_MANUSCRIPT/functions.R and ran
     find_adaptive_thresholds_3t() inside the script; here the algorithm's results are read from data/ (see below)
     and the plotting code for panels A-C is unchanged. Text changed to match the published figure: panel B title
     "Adaptive Threshold Optimization" -> "multipletR threshold optimization", Initialize lines in the regular font
     instead of monospace, panel C titles "10X Classification" -> "10x Classification" and "Final Adaptive Selection" ->
     "Final multipletR Selection". Panels A and B get equal widths in the assembled layout (was 1.1 : 1) so the
     pseudocode fits its box. Writes Figure_2.* instead of Figure2_reproduced.*. -->

| Panel | What it shows | Input |
|---|---|---|
| A | Total reads vs percent mouse; initial (blue dashed) and final (red) thresholds T1, T2, T3; final multiplets in red | `hgmm_6k_GRCm39_barcode_reads_and_calls.csv`, `hgmm_6k_adaptive_thresholds.csv` |
| B | Pseudocode of the algorithm (text drawn with ggplot2) | none |
| C | Human and mouse read distributions, log2(reads + 1), for the 10x multiplets, the initial selection and the final selection, with n, overlap % and mode difference | `hgmm_6k_GRCm39_barcode_reads_and_calls.csv`, `hgmm_6k_adaptive_selection.csv`, `hgmm_6k_distribution_metrics.csv` |

**Data.**
- `hgmm_6k_GRCm39_barcode_reads_and_calls.csv`: per-barcode reads and calls, same format as Figure 1.
  <!-- Original data: multipletR.dev repository,
       manuscript/figures_main/figure_inputs/results_scrublet_CR10_seed42/hgmm_6k_GRCm39/scrublet_percent_plot_data.csv -->
- `hgmm_6k_adaptive_thresholds.csv`: initial and final thresholds (`t1_mouse_pct`, `t2_human_pct`,
  `t3_lower_reads`, `upper_reads_fixed`). The initial T1 = 70% mouse, T2 = 30% mouse, T3 = 25th
  percentile of total reads; final T1 = 96%, T2 = 3%, T3 = 5,763 reads.
- `hgmm_6k_adaptive_selection.csv`: one row per barcode, `initial_selection` (inside the initial
  thresholds) and `adaptive_multiplet` (inside the final thresholds, the multipletR call).
- `hgmm_6k_distribution_metrics.csv`: `n_cells`, `pct_overlap` and `diff_modes` (natural-log counts)
  for the 10x multiplets (163), the initial selection (136) and the final selection (268).
  <!-- Produced by: running find_adaptive_thresholds_3t() with default parameters from
       alexandra_gerveni/FUNCTIONS_MANUSCRIPT/functions.R on the hgmm_6k data, exactly as in
       manuscript/code/make_figure2.R lines 62-91; the 10x metrics come from calculate_distribution_metrics() in the
       same file. Exported for this repository on 2026-12-19. -->

**Missing.** The multipletR algorithm (`find_adaptive_thresholds_3t()`) is analysis code and is not
included; the three `hgmm_6k_adaptive_*` / `*_metrics` tables are its output. To regenerate them, run
the multipletR package or the manuscript implementation of the algorithm on
`hgmm_6k_GRCm39_barcode_reads_and_calls.csv` with default parameters.

## Figure 3. Multiplet detection benchmarked against Scrublet

**Script:** `Figure3/plot_figure3_benchmark_vs_scrublet.R`
<!-- Original code: multipletR.dev repository, manuscript/code/make_figure_3.R -->
<!-- Changes from the original: input/output paths only; no longer copies itself and sessionInfo into a code/ folder.
     The B/C alignment (outer box edges of panels B and C line up) was made in both the original and this copy. -->

| Panel | What it shows | Input |
|---|---|---|
| A | Proportional three-way Venn diagrams of the 10x, Scrublet and multipletR multiplet calls, nine datasets | `SuppTableS8_method_agreement.csv` |
| B | Sensitivity, precision, F1 and MCC of the 10x and multipletR calls against Scrublet, boxes per dataset group | `SuppTableS8_method_agreement.csv`, `Table1_multiplet_detection.csv` (total cells, for true negatives) |
| C | Overlap % and mode difference of the human/mouse read distributions of each method's multiplets | `SuppTableS9_distribution_quality.csv` |

**Data.** The three tables are the manuscript's Table 1 and Supplementary Tables S8 and S9, computed
from the per-barcode files (format as in Figure 1) of the four 10x benchmark datasets (5k_hgmm_3p,
10k_hgmm_3p_gemx, hgmm_6k, hgmm_12k) and five PDX datasets (VCU-BC-037, VCU-BC-074, VCU-CO-063,
VCU-PC-065, VCU-PC-067). The script checks that the multiplet counts agree across the three tables.
- `Table1_multiplet_detection.csv`: per dataset, total/human/mouse cells, total reads, 10x multiplets
  (`Multiplets`), multipletR multiplets (`Adaptive`), and cell counts after multipletR.
  <!-- Original data: multipletR.dev repository, manuscript/tables/table1_datasets.csv -->
  <!-- Produced by: alexandra_gerveni/FUNCTIONS_MANUSCRIPT/Derived.R (Table 1 section) -->
- `SuppTableS8_method_agreement.csv`: per dataset, multiplets called by each method (`n_10x`,
  `n_scrublet`, `n_our` = multipletR), barcodes called by all three, pairwise overlaps (which include
  the all-three count), and barcodes called by one method only.
  <!-- Original data: multipletR.dev repository, manuscript/supplementary/tables/supp_table_agreement.csv
       (named supp_table_S11_agreement.csv before 2026-12-18) -->
  <!-- Produced by: no script in the multipletR.dev repository; the CSV was added in commit 7441c89 (2026-12-06). -->
- `SuppTableS9_distribution_quality.csv`: per dataset and method, number of multiplets (`*_N`),
  overlap % (`*_ov`) and mode difference (`*_md`) of the human and mouse read distributions
  (`tenx` = 10x, `scr` = Scrublet, `our` = multipletR).
  <!-- Original data: multipletR.dev repository, manuscript/supplementary/tables/supp_table_dist_quality.csv
       (named supp_table_S6_dist_quality.csv before 2026-12-18) -->
  <!-- Produced by: alexandra_gerveni/FUNCTIONS_MANUSCRIPT/Derived.R (distribution quality section) -->

**Missing.** The code that computes Supplementary Table S8 was not found. It is a barcode-level
intersection, per dataset, of three sets from the per-barcode files: Cell Ranger `call == "Multiplet"`,
Scrublet `scrublet_pred == "Doublet"`, and the multipletR multiplets (barcodes inside the final
adaptive thresholds). The multipletR algorithm that produces Table 1 and Table S9 is analysis code and
is not included.

## Figure 4. Effect of multiplet removal on differential expression (PDAC PDX)

Data: the pancreatic cancer PDX scRNA-seq data of Hou et al. 2023 (SRA PRJNA943436), control and
gemcitabine-treated samples, Cell Ranger v10 with the GRCh38 + GRCm39 reference, 19,786 cells after
quality control.

### Panels A, B: t-SNE

**Script:** `Figure4/plot_figure4AB_tsne_species_celltypes.R`
<!-- Original code: multipletR.dev repository, Gamze/PDAC_figures_CR_outs_etc/02_PDX_scRNAseq.Rmd, chunk "tsne-all"
     (p_call, saved as results/02_tSNE_call_all.png/.svg) for panel A and chunk "tsne-annotated" (p_all, saved as
     results/02_tSNE_annotated_all.png/.svg) for panel B. -->
<!-- Changes from the original: the original used Seurat::DimPlot() on the Seurat object; here the same plots are
     drawn with ggplot2 from the exported coordinates, using DimPlot's defaults in Seurat 5.5.1 (cells in object order,
     point size min(1583 / n, 1), point stroke 0.6, theme_cowplot(), legend keys of size 3, the plot wrapped in a
     patchwork). Theme settings and colors are unchanged. Panel B is saved at 8 x 6 in, the size of the panel used in the
     figure (results/02_tSNE_annotated_all.png is 2400 x 1800 px); the save chunk of 02_PDX_scRNAseq.Rmd now says 12 x 10.
     The output SVGs are byte-identical to results/02_tSNE_call_all.svg and results/02_tSNE_annotated_all.svg. -->

| Panel | What it shows | Input |
|---|---|---|
| A | t-SNE of all cells, colored by the Cell Ranger genome call (GRCh38, GRCm39, Multiplet) | `PDAC_PDX_tsne_all_cells.csv` |
| B | The same t-SNE, colored by annotated human and mouse cell types | `PDAC_PDX_tsne_all_cells.csv` |

**Data.** `PDAC_PDX_tsne_all_cells.csv`: one row per cell, in the order of the Seurat object.
Columns: `cell`, `group` (con = control, gem = gemcitabine), `call` (Cell Ranger genome call),
`cell_type` (annotation, prefixed "Human:" or "Mouse:"), `tSNE_1`, `tSNE_2`.
<!-- Original data: exported on 2026-12-19 from Gamze/PDAC_figures_CR_outs_etc/results/02_Seurat_all.rds (1.4 GB,
     not in the repository): Embeddings(sce, "tsne") plus the metadata columns group, call and cell_type. -->
<!-- Produced by: Gamze/PDAC_figures_CR_outs_etc/02_PDX_scRNAseq.Rmd (QC, SCTransform, PCA, t-SNE on 40 PCs, seed 42;
     species split by GRCh38/GRCm39 ratio; AddModuleScore annotation) -->

**Missing.** The Seurat processing (QC, normalization, t-SNE, clustering and marker-based
annotation) is analysis code and is not included; the CSV holds its output.

### Panels C, D: delta scatterplots

**Script:** `Figure4/plot_figure4CD_delta_scatterplots.R`
<!-- Original code: multipletR.dev repository, Gamze/PDAC_figures_CR_outs_etc/05_Delta_scatterplot_v2.Rmd, chunks
     "helpers-colors", "helpers-deltas", "helpers-plot", "de-read" and "scatterplots" (original outputs
     results/05_Scatterplot_multipletR_human_bulk.png/.svg and results/05_Scatterplot_multipletR_mouse_bulk.png/.svg). -->
<!-- Changes from the original: only the re-plot path (de_source = "xlsx") is kept, the differential expression
     computation from the Seurat objects is removed; only the multipletR scenario is drawn (the original also drew
     10x and Scrublet, Supplementary Figure S11); plot title "<species>, all cells (bulk): effect of removing
     <method> multiplets" -> "<species>, removing <method> multiplets" as in the published figure; output file names. -->

| Panel | What it shows | Input |
|---|---|---|
| C | Human cells: change in avg_log2FC (x) and in -log10(p_val_adj) (y) of gem vs con after removing multipletR multiplets, relative to all cells | `SuppTableS10_DE_human_all_cells.xlsx` |
| D | Same for mouse cells | `SuppTableS12_DE_mouse_all_cells.xlsx` |

Genes are colored when both deltas pass the thresholds (|Δ log2FC| > 0.1 and |Δ −log10 p| > 1); up
to 5 genes per colored group are labelled; black genes are the 5 highest and 5 lowest deltas on each
axis among the remaining genes. The legend counts match the published figure (human: 0, 1, 0, 0
colored, 20 black, 12,677 grey; mouse: 31, 10, 0, 4 colored, 20 black, 9,028 grey).

**Data.** The two workbooks are Supplementary Tables S10 (human) and S12 (mouse). Sheet
`bulk_gem_vs_con` holds Seurat `FindMarkers()` results (Wilcoxon, gem vs con, all cells of the
species object, `logfc.threshold = 0`, `min.pct = 0.1`), merged by gene for four scenarios. Columns are
prefixed `all_`, `no10x_`, `nomultipletR_`, `noScrublet_` (all cells, and after removing the 10x,
multipletR or Scrublet multiplets); the plot uses `all_*` and `nomultipletR_*` `avg_log2FC` and
`p_val_adj`.
<!-- Original data: Gamze/PDAC_figures_CR_outs_etc/results/05_Differential_bulk_human.xlsx and
     05_Differential_bulk_mouse.xlsx; identical to manuscript/supplementary/tables/supp_table_S10_Differential_bulk_human.xlsx
     and supp_table_S12_Differential_bulk_mouse.xlsx -->
<!-- Produced by: Gamze/PDAC_figures_CR_outs_etc/05_Delta_scatterplot_v2.Rmd with de_source = "compute", from
     results/02_Seurat_human.rds and 02_Seurat_mouse.rds (02_PDX_scRNAseq.Rmd) and the multiplet calls in
     results/03_Multiplets_by_sample.csv (03_Multiplets_and_DE.Rmd; multipletR calls from
     Gamze/02_multiplet_calling/02a_run_pdac_multipletR.R, Scrublet from Gamze/02_multiplet_calling/01a_run_scrublet_one_seed42.py,
     Cell Ranger from Gamze/01_download_align/04_cellranger_count.sh) -->

To also draw the 10x and Scrublet versions (Supplementary Figure S11), set
`methods = c(no10x = "10x", nomultipletR = "multipletR", noScrublet = "Scrublet")` in the script.

**Missing.** The differential expression analysis and the per-cell multiplet calls are analysis code
and are not included; the workbooks hold their output. The final Figure 4 layout (panels A–D side by
side, panel C/D titles placed inside the plot area) was arranged in Inkscape.

---

# Supplementary figures

## Supplementary Figure S1. Multiplet detection across all nine datasets

**Script:** none; the plotting code was not found.
<!-- Searched: the multipletR.dev repository (all folders, including git-ignored ones, and its git history), the knitted
     drafts, and the zip archives of the supplementary figures. The figure was assembled in Inkscape
     (manuscript/supplementary/figures_suppl/figures/SUPP_FIG_S1/Figure_S1.svg, 64 MB). -->

| Panel | What it shows | Input a plotting script would use |
|---|---|---|
| 9 rows × 4 columns | One row per dataset (four 10x benchmark, then five PDX datasets): 10x Cell Ranger multiplets (mouse vs human reads; percent mouse vs total reads), then multipletR multiplets (the same two views); multiplets red, other barcodes grey | `FigureS2/data/<dataset>_GRCm39_barcode_reads_and_calls.csv` (nine files), `SupplementaryTables/data/TableS7_threshold_expansion.csv` |

**Data.** No separate data. The per-barcode reads and 10x calls of the nine datasets are in
`FigureS2/data/`. The multipletR multiplets are the barcodes inside each dataset's final thresholds in
Supplementary Table S7: total reads ≥ `T3_Final` (up to the maximum), and percent mouse between
`T2_Final` and `T1_Final`, inclusive. This selection reproduces the multipletR counts of Table 1 for
all nine datasets (157, 327, 268, 995, 59, 358, 172, 72, 50).

**Missing.** Plotting code: a 9 × 4 grid of scatter plots in the style of Figure 1 B–E.

## Supplementary Figure S2. The effect of the mm10 and GRCm39 reference genome on multiplet detection

**Script:** `FigureS2/plot_figureS2_percent_mouse_by_method.R`
<!-- Original code: multipletR.dev repository, Gamze/07_vcu_pdx_inhouse/04_figures_tables/02b_make_supplementary_figure_svg.R
     (identical to 02_make_supplementary_figure_png.R plus SVG output; named make_supplementary_figure_CR10_seed42.R on the cluster) -->
<!-- Changes from the original: input/output paths. The per-sample loader reads data/<dataset>_<reference>_barcode_reads_and_calls.csv
     (10x and Scrublet calls, already merged) and, for panels A and B, data/VCU-PC-065_<reference>_demuxafy_solo_calls.csv; it no
     longer inner-joins gem_classification.csv, Demuxafy combined_results.tsv, Solo solo_doublets_singlets.tsv and scrublet_calls.csv.
     Panel C no longer joins the Demuxafy/Solo calls (it does not use them, and the joins dropped no barcodes). When the
     Demuxafy/Solo files are missing, panels A and B and the stacked figure are skipped with a message. Output file names; PNG and
     SVG only (no PDF). The em dash in the panel C title is written as "\u2014" so it prints in a non-UTF-8 locale. The merged
     mm10/GRCm39 count table is no longer written (it needs all18_6panel_summary_CR10_seed42.csv from
     01_make_6panel_all18_CR10_seed42.R); the plotted counts are printed next to the published copy of that table instead, with a
     warning if they differ. The x-axis tick labels are written without thousands separators
     (scales::label_number(big.mark = "") instead of scales::comma), as in the published figure, where the separated labels
     overlapped. Otherwise the plotting code, plot text and sizes are unchanged. -->

| Panel | What it shows | Input (`FigureS2/data/`) |
|---|---|---|
| A | VCU-PC-065 aligned to GRCh38 + mm10: total reads vs % mm10 reads per barcode; multiplets in red for 10x (Cell Ranger), scds, scDblFinder, DoubletDetection (unclassified in blue), Solo (threshold 0.7) and Scrublet (seed 42); dashed lines at 30, 50 and 70% | `VCU-PC-065_mm10_barcode_reads_and_calls.csv`, `VCU-PC-065_mm10_demuxafy_solo_calls.csv` |
| B | The same for VCU-PC-065 aligned to GRCh38 + GRCm39 | `VCU-PC-065_GRCm39_barcode_reads_and_calls.csv`, `VCU-PC-065_GRCm39_demuxafy_solo_calls.csv` |
| C | Scrublet multiplets in the other eight datasets aligned to GRCm39 (5k_hgmm_3p, 10k_hgmm_3p_gemx, hgmm_6k, hgmm_12k, VCU-PC-067, VCU-CO-063, VCU-BC-037, VCU-BC-074), 2 × 4 grid | `<dataset>_GRCm39_barcode_reads_and_calls.csv` (8 files) |

**Data.**
- `<dataset>_<reference>_barcode_reads_and_calls.csv` (10 files: the nine datasets aligned to GRCm39, plus
  VCU-PC-065 aligned to mm10): per-barcode reads and calls, same format as Figure 1, one row per barcode in the
  Cell Ranger v10 filtered matrix (for the mm10 file, `mouse_reads` holds the mm10 reads). These nine GRCm39
  files are also the inputs a plotting script would need for Supplementary Figures S1, S5 and S6. The files for
  hgmm_12k, VCU-PC-065 and hgmm_6k are identical to those in `Figure1/data` and `Figure2/data`.
  <!-- Original data: the results_scrublet_CR10_seed42 folder, outside the repository, <dataset>_<reference>/scrublet_percent_plot_data.csv
       (VCU-PC-065_mm10 and the GRCm39 folders of 5k_hgmm_3p, 10k_hgmm_3p_gemx, VCU-PC-067, VCU-CO-063, VCU-BC-037, VCU-BC-074);
       multipletR.dev repository, manuscript/figures_main/figure_inputs/results_scrublet_CR10_seed42/<dataset>_GRCm39/scrublet_percent_plot_data.csv
       (VCU-PC-065, hgmm_6k, hgmm_12k) -->
  <!-- Produced by: Cell Ranger v10 (Gamze/07_vcu_pdx_inhouse/01_align/01_submit_all_cellranger10.sh), Scrublet
       (Gamze/07_vcu_pdx_inhouse/02_multiplet_calling/04a_run_scrublet_one_seed42.py), merged by
       Gamze/07_vcu_pdx_inhouse/04_figures_tables/03_make_scrublet_percent_plots.R -->
- `FigureS2_multiplet_counts_by_method_mm10_GRCm39.csv`: per dataset, cells and multiplets per method for mm10
  and GRCm39; used only to check the counts in the plot titles.
  <!-- Original data: multipletR.dev repository, manuscript/supplementary/figures_suppl/figures/SUPP_FIG_S2/Table_merged_mm10_GRCm39.csv -->
  <!-- Produced by: the merged-table section of Gamze/07_vcu_pdx_inhouse/04_figures_tables/02_make_supplementary_figure_png.R, from
       all18_6panel_summary_CR10_seed42.csv written by 01_make_6panel_all18_CR10_seed42.R -->
- `VCU-PC-065_{mm10,GRCm39}_demuxafy_solo_calls.csv` (7,779 and 7,646 rows): `barcode`,
  `scds_DropletType`, `scDblFinder_DropletType`, `DoubletDetection_DropletType` (`doublet` or `singlet`; anything
  else counts as unclassified), `solo_score` and `solo_call_07` (`Doublet` or `Singlet`), from the Demuxafy 3.0.0
  output `VCU-PC-065_<reference>_combined_results.tsv` and the Solo output `solo_doublets_singlets.tsv`. Doublets
  (scds / scDblFinder / DoubletDetection / Solo): mm10 1,588 / 673 / 76 / 928; GRCm39 1,617 / 714 / 77 / 843, as in
  the published figure. Exported on the computing cluster by `data_export/export_cluster_S2_S8_data.R`, which
  checks these counts (see `data_export/`).
<!-- Original data (cluster): GB_scripts/Demuxafy_March_2026/Demuxafy_CR10/VCU-PC-065_<reference>_combined/VCU-PC-065_<reference>_combined_results.tsv
     and VCU-PC-065_<reference>_solo/solo_doublets_singlets.tsv -->
<!-- Produced by: Gamze/07_vcu_pdx_inhouse/02_multiplet_calling/01_submit_demuxafy_4methods_CR10.sh,
     02_submit_solo_all_CR10_cpu.sh + 02a_run_solo_CR10_cpu.slurm, 03_run_make_solo_calls_CR10.sh + 03a_make_solo_calls.py -->

**Note.** `FigureS2_published.png` is the Cell Ranger v10 / Scrublet seed 42 version of the figure (10x
multiplets in VCU-PC-065: 1,171 with mm10 and 579 with GRCm39), matching Supplementary Tables S2 and S4. It
replaced, on 2026-12-19, an older version made from Cell Ranger v9 data (1,165 and 577).
<!-- How the published figure was made: the three panels drawn by the original script (multipletR.dev repository,
     manuscript/supplementary/figures_suppl/figures/SUPP_FIG_S2/Panel{A_PC065_mm10,B_PC065_GRCm39,C_Scrublet_GRCm39}.pdf,
     2026-06-11) had their x tick labels rewritten without thousands separators (re-centred on the ticks) and the page
     widened by 10 pt so the last label is not clipped (Panel*_tick_labels_fixed.pdf in the same folder); they were rendered
     at 300 dpi with Ghostscript and stacked. The replaced files are in SUPP_FIG_S2/outdated/. -->

## Supplementary Figure S3. Multiplets detected by 10x Cell Ranger and by the Xengsort alignment method

**Script:** `FigureS3/plot_figureS3_xengsort_vs_10x.R`
<!-- Original code: multipletR.dev repository, Mikhail/06_Xengsort_figure.Rmd (the single R chunk, lines 27-205; writes
     results/multiplet_analysis_summary.svg/.png) -->
<!-- Changes from the original: the original read, for each dataset, the graft and host Cell Ranger filtered matrices with
     Seurat::Read10X() and the barnyard gem_classification.csv, and derived the Xengsort call inside the loop (barcode a cell
     only in the graft run = GRCh38, only in the host run = GRCm39, in both = Multiplet). Here the read counts and both calls
     are read from data/xengsort_vs_10x_barcode_calls.csv. The plotting code (Euler/Venn diagrams, percent plots, legends,
     layout, sizes) is unchanged. Input/output paths use find_root(); writes FigureS3/output/Figure_S3.svg/.png instead of
     results/multiplet_analysis_summary.svg/.png; knitr, pander, Seurat and tidyverse are no longer loaded. No text labels
     were changed. -->

| Panel | What it shows | Input |
|---|---|---|
| A | Proportional Venn (Euler) diagrams of multiplets called by Xengsort and by 10x Cell Ranger. Upper row: 10x benchmark datasets 5k_hgmm_3p_nextgem, 10k_hgmm_3p_gemx, hgmm_6k, hgmm_12k. Lower row: PDX datasets VCU-BC-037_110509, VCU-CO-063_1805, VCU-BC-074_1929, VCU-PC-065_1815, VCU-PC-067_1823 | `data/xengsort_vs_10x_barcode_calls.csv` (`call_xengsort`, `call_10x`) |
| B | Percent plots for the same nine datasets: total reads (human + mouse) vs percent mouse for every barcode in the 10x `gem_classification.csv`; Xengsort multiplets in red, all other barcodes grey ("Singlets") | same (`GRCh38`, `GRCm39`, `call_xengsort`) |

**Data.**
- `xengsort_vs_10x_barcode_calls.csv` (4.5 MB, 78,546 rows): one row per barcode in the Cell Ranger
  `gem_classification.csv` of each dataset (barnyard run, combined GRCh38 + GRCm39 reference). Columns:
  `dataset`, `barcode`, `GRCh38` and `GRCm39` (human and mouse counts per barcode from
  `gem_classification.csv`), `call_10x` (Cell Ranger call: GRCh38, GRCm39 or Multiplet), `call_xengsort`
  (GRCh38 = a cell only in the graft run, GRCm39 = only in the host run, Multiplet = in both, empty = in
  neither Xengsort run; 497 barcodes). Every Xengsort multiplet is among these barcodes. For
  5k_hgmm_3p_nextgem and 10k_hgmm_3p_gemx both sequencing libraries (gex1 and gex2) were combined, so their
  10x multiplet counts (110 and 256) are higher than in Table 1.
  <!-- Original data: multipletR.dev repository, data/ folder (git-ignored, ~12 GB). For each dataset <ds>:
       data/<ds>_multi/outs/per_sample_outs/<ds>_multi/analysis/gem_classification.csv,
       data/<ds>_graft_multi/outs/per_sample_outs/<ds>_graft_multi/sample_filtered_feature_bc_matrix/ and
       data/<ds>_host_multi/outs/per_sample_outs/<ds>_host_multi/sample_filtered_feature_bc_matrix/ (barcodes only). -->
  <!-- Produced by: Mikhail/Xengsort_pipeline/. xengsort_00_cellranger_full.sh runs Cell Ranger multi with the
       GRCh38_and_GRCm39-2024-A reference (gem_classification.csv); xengsort_01-05 sort the reads with Xengsort into
       graft/host/ambiguous/neither and prepare the FASTQs; xengsort_06_cellranger.sh runs Cell Ranger multi on the graft
       reads (GRCh38-2024-A) and the host reads (GRCm39-2024-A); Cell Ranger 10.0.0 per xengsort_config.sh. The table was
       merged with the data-loading code of Mikhail/06_Xengsort_figure.Rmd, lines 65-97 (Read10X, setdiff/intersect of
       graft and host barcodes), and exported for this repository on 2026-12-19. -->
  <!-- 2026-12-19: the PDX dataset VCU-BC-043_110216 was replaced by VCU-CO-063_1805, as in the published figure
       (one of the nine datasets of the paper). Its rows were built with the same rule (graft only = GRCh38, host only =
       GRCm39, both = Multiplet, neither = empty) from the gem_classification.csv and graft/host barcode lists in
       GB Effort June 1 2026/Figure_S3_CO063_Dec17/xengsort_S3/ (outside the repository); the same rule applied to the
       BC-043 files there reproduces the previous BC-043 rows exactly. CO-063: 112 Xengsort only, 117 both, 8 10x only. -->

**Missing.** Nothing needed for plotting. The panel letters "A" and "B" were added in Inkscape (the
script draws the "Panel A: ..." and "Panel B: ..." titles that also appear in the published figure).
The Xengsort read sorting and Cell Ranger runs (`Mikhail/Xengsort_pipeline/` in the multipletR.dev
repository) and their outputs (~12 GB) are not included. To rebuild the table, run that pipeline on
each dataset's FASTQs, call a barcode a Xengsort multiplet when it is in both the graft and the host
filtered matrix, and join this to the barnyard `gem_classification.csv`.

## Supplementary Figure S4. Initial conservative region in the hgmm_6k dataset

**Script:** none; the plotting code was not found.
<!-- Searched: the multipletR.dev repository (all folders, including git-ignored ones, and its git history) and the
     Inkscape file manuscript/supplementary/figures_suppl/figures/SUPP_FIG_S4/Figure_S4.svg. The figure style matches
     Figure 2A (manuscript/code/make_figure2.R). -->

| Panel | What it shows | Input a plotting script would use |
|---|---|---|
| single | hgmm_6k: percent mouse vs total reads; dashed lines T1 (70% mouse), T2 (30% mouse), T3 (25th percentile of total reads), T4 (upper total reads); barcodes inside the shaded initial region in blue | `Figure2/data/hgmm_6k_GRCm39_barcode_reads_and_calls.csv`, `Figure2/data/hgmm_6k_adaptive_thresholds.csv` (initial T1, T2, T3) |

**Data.** No separate data: the per-barcode reads and the initial thresholds are in `Figure2/data/`.
T4 is not in those files; per Supplementary Appendix B it was initialized at the 75th percentile of
total reads.

**Missing.** Plotting code: a ggplot2 scatter of percent mouse against total reads with the four
threshold lines and the initial region shaded, in the style of Figure 2A
(`Figure2/plot_figure2_adaptive_thresholds.R`).

## Supplementary Figure S5. Stopping-criteria behavior for VCU-BC-037

**Script:** none; the plotting code was not found.
<!-- Searched as for Supplementary Figure S4. The data behind the curves come from analyze_threshold_behavior() in
     alexandra_gerveni/FUNCTIONS_MANUSCRIPT/functions.R (multipletR.dev repository), which expands one threshold at a time
     over its full range and records n_cells, pct_overlap, diff_modes and the dip-test p-values at each step; its output
     was not saved. -->

| Panel | What it shows | Input a plotting script would use |
|---|---|---|
| rows T1, T2, T3; columns overlap, mode difference, bimodality | Overlap %, mode difference and −log10 dip-test p at each expansion step of one threshold (others fixed at their initial values); dashed reference lines for 10x (red) and Scrublet (orange), p = 0.05 (black), first bimodal step (orange dotted), algorithm stop (green dashed) | per-step trace (missing); reference values: `SupplementaryTables/data/TableS9_distribution_quality.csv`, row VCU-BC-037 (10x 35.74% and 1.302; Scrublet 55.02% and 1.571); stop positions: `SupplementaryTables/data/TableS7_threshold_expansion.csv` (T1 75%, T2 25%, T3 1,029 reads) |

**Missing.** The per-step trace for VCU-BC-037 (analysis output of `analyze_threshold_behavior()` run
for T1, T2 and T3 on the VCU-BC-037 GRCm39 per-barcode data) and the code that plots it (3 × 3 grid of
line plots with the reference lines listed above).

## Supplementary Figure S6. Read-distribution comparison across datasets

**Script:** none; the plotting code was not found.
<!-- Searched as for Supplementary Figure S1. Each panel has the style of Figure 2C, drawn by make_dist_plot() in
     manuscript/code/make_figure2.R (Figure2/plot_figure2_adaptive_thresholds.R here). -->

| Panel | What it shows | Input a plotting script would use |
|---|---|---|
| 8 rows × 3 columns | One row per dataset (5k_hgmm_3p, 10k_hgmm_3p, hgmm_12k and the five PDX datasets): densities of log2(reads + 1) for human and mouse reads among the 10x multiplets, the initial selection and the final multipletR selection, with n, overlap % and mode difference (best value per dataset in bold) | `FigureS2/data/<dataset>_GRCm39_barcode_reads_and_calls.csv`, `SupplementaryTables/data/TableS7_threshold_expansion.csv`, `SupplementaryTables/data/TableS9_distribution_quality.csv` |

**Data.** No separate data. The three selections can be made from the per-barcode files:
- 10x multiplets: `call == "Multiplet"`.
- Initial selection: percent mouse 30–70%, total reads ≥ `T3_Init`.
- Final multipletR selection: the final thresholds, as for Supplementary Figure S1.

The n, overlap % and mode difference of the 10x and multipletR selections are in Table S9. Those of
the initial selection are not saved; they come from `calculate_adaptive_metrics()` in the multipletR
code.

**Missing.** The script that arranges the 24 panels and bolds the best values. Each panel can be drawn
with `make_dist_plot()` from `Figure2/plot_figure2_adaptive_thresholds.R`.

## Supplementary Figure S7. Additional benchmark metrics and confusion-cell counts

**Script:** none; the plotting code was not found.
<!-- Searched as for Supplementary Figure S4. Panel A has the style of Figure 3B (manuscript/code/make_figure_3.R). -->

| Panel | What it shows | Input a plotting script would use |
|---|---|---|
| A | Specificity and accuracy of the 10x and multipletR calls scored against Scrublet, boxes per dataset group | `Figure3/output/Figure_3_metrics.csv` (written by `Figure3/plot_figure3_benchmark_vs_scrublet.R`) |
| B | True positives, false positives, false negatives and true negatives per dataset, 10x vs multipletR | same |

**Data.** `Figure_3_metrics.csv` holds TP, FP, FN and TN for each dataset and method (Scrublet as the
reference; TN from the total cells in Table 1). Specificity = TN / (TN + FP) and accuracy =
(TP + TN) / (TP + FP + FN + TN) computed from it reproduce panel A (e.g., 10x on VCU-PC-065:
specificity 0.929; multipletR on VCU-PC-067: 0.950), and the counts reproduce panel B.

**Missing.** Plotting code: boxplots with dataset points for the two metrics (as in Figure 3B) and
dodged bar charts of the four counts per dataset, with a dashed line between the benchmark and PDX
datasets.

## Supplementary Figure S8. Multiplet overlap with clustered scRNA-seq data

**Script:** `FigureS8/plot_figureS8_umap_multiplets.R`
<!-- Original code: multipletR.dev repository, Gamze/07_vcu_pdx_inhouse/03_objects_umaps/03_relabel_and_assemble_umaps.R (DimPlot
     panels and layout); the barcode join and the Multiplet/Singlet/Unknown labels come from umap_one() in
     Gamze/07_vcu_pdx_inhouse/03_objects_umaps/02_make_multiplet_umaps_CR10_GRCm39.R -->
<!-- Changes from the original: the original read the Seurat objects <dataset>_umap.rds. Here a minimal Seurat object is rebuilt from
     data/<dataset>_GRCm39_umap_coordinates.csv (embedding "umap", key "umap_", one empty placeholder feature), the calls in
     data/<dataset>_GRCm39_multiplet_calls.csv are joined as in umap_one(), and the same DimPlot(cells.highlight = ...) call draws the
     panels. Method labels "10X GEM" -> "10x GEM" and "Adaptive Method" -> "multipletR method", as in the published figure (edited in
     Inkscape). Datasets without coordinates are left blank, as in the original; the script stops with a message if no coordinate
     file is present. Paths and output file names; PNG and SVG only (no PDF); the em dash is written as "\u2014". -->

| Panel | What it shows | Input (`FigureS8/data/`) |
|---|---|---|
| A | 10x benchmark datasets (5k_hgmm_3p, 10k_hgmm_3p_gemx, hgmm_6k, hgmm_12k): for each, three UMAPs of all Cell Ranger barcodes with the multiplets of 10x, Scrublet or multipletR in red | `<dataset>_GRCm39_multiplet_calls.csv`, `<dataset>_GRCm39_umap_coordinates.csv` |
| B | PDX datasets (VCU-BC-037, VCU-BC-074, VCU-CO-063, VCU-PC-065, VCU-PC-067), same layout | same |

**Data.** `<dataset>_GRCm39_multiplet_calls.csv` (9 files): one row per barcode of the Cell Ranger v10 filtered
matrix (GRCh38 + GRCm39), with TRUE/FALSE columns `tenx_multiplet` (Cell Ranger call = Multiplet),
`scrublet_multiplet` (Scrublet seed 42 = Doublet) and `our_multiplet` (multipletR). The counts match the
published plot titles (e.g., VCU-PC-065: 579 / 45 / 59), and the 10x and Scrublet columns agree barcode for
barcode with the `FigureS2/data` tables.
<!-- Original data: the multiplet_barcodes_for_gamze folder (also as .zip), outside the repository: <name>_multiplet_barcodes.csv with
     names 5k_hgmm_3p, 10k_hgmm_3p_gemx, hgmm_6k, hgmm_12k, BC37, BC74, CO63, PC65, PC67 (on the cluster: CSV_DIR of
     02_make_multiplet_umaps_CR10_GRCm39.R) -->
<!-- Produced by: no script in the multipletR.dev repository writes these files; the multipletR counts equal those computed by
     alexandra_gerveni/FUNCTIONS_MANUSCRIPT/Derived.R (find_adaptive_thresholds_3t()) from the results_scrublet_CR10_seed42 tables. -->

`<dataset>_GRCm39_umap_coordinates.csv` (9 files, 77,368 rows in total): `barcode`, `umap_1`, `umap_2`, the 2-D
embedding of all barcodes in the Seurat objects `umap_out/<dataset>_umap.rds` (Cell Ranger v10 filtered matrix
without cell filtering; LogNormalize, 2,000 variable genes, ScaleData, PCA with 50 PCs, RunUMAP with seed 42 on
PCs 1–20, or PCs 1–30 for VCU-PC-067), in cell order. The PCs and seed were read from each saved object and are
listed in `data_export/FigureS8_umap_settings.csv`. Every barcode matches the multiplet-call tables one to one.
Exported on the computing cluster by `data_export/export_cluster_S2_S8_data.R`.
<!-- Original data (cluster): GB_scripts/Demuxafy_March_2026/make_umaps/umap_out/<dataset>_umap.rds -->
<!-- Produced by: Gamze/07_vcu_pdx_inhouse/03_objects_umaps/02_make_multiplet_umaps_CR10_GRCm39.R (DIMS_PER_SAMPLE: 20, and 30
     for VCU-PC-067). -->

**Missing.** Nothing needed for plotting. The Seurat processing is analysis code and is not included.

## Supplementary Figure S9. Cell types and their proportions in the PDAC PDX data, control vs gemcitabine

Data: the PDAC PDX scRNA-seq data of Hou et al. 2023 (see Figure 4). Cells were split into human
(GRCh38 / GRCm39 count ratio > 1; 14,407 cells) and mouse (5,379 cells) objects, re-clustered and
annotated separately.

### Panels A, C: t-SNE split by condition

**Script:** `FigureS9/plot_figureS9AC_tsne_human_mouse_by_condition.R`
<!-- Original code: multipletR.dev repository, Gamze/PDAC_figures_CR_outs_etc/02_PDX_scRNAseq.Rmd, chunk "tsne-annotated"
     (p_hum, p_mou) and chunk "save-tsne-annotated" (results/02_tSNE_annotated_human.png/.svg and
     results/02_tSNE_annotated_mouse.png/.svg, 11 x 7 in). -->
<!-- Changes from the original: the original called Seurat::DimPlot(obj, reduction = "tsne", split.by = "group",
     group.by = "cell_type", label = TRUE, label.size = 5, repel = TRUE) on the Seurat objects; here the same plot is drawn
     with ggplot2 from the exported coordinates using Seurat 5.5.1 DimPlot defaults: cells in object order, point size
     min(1583 / n, 1), point stroke 0.6, theme_cowplot(), FacetTheme() (bold strips, no background), facet_wrap(~group),
     CenterTitle(), labels at the median coordinates of each cell type within each condition as in Seurat::LabelClusters()
     drawn with ggrepel::geom_text_repel(size = 5), and the plot wrapped in a patchwork as DimPlot returns it. NoLegend() is
     written as theme(legend.position = "none"). The ggrepel seed is fixed at 42; Seurat leaves it unset, so the label
     positions differ slightly from the published figure. Output file names. Apart from the label positions, the SVGs equal
     the original SVGs. -->

### Panels B, D: cell-type composition barplots

**Script:** `FigureS9/plot_figureS9BD_celltype_composition_barplots.R`
<!-- Original code: multipletR.dev repository, Gamze/PDAC_figures_CR_outs_etc/02_PDX_scRNAseq.Rmd, function
     proportion_barplot() (chunk "helpers"), chunks "barplots" and "save-barplots" (results/02_Barplot_human.png/.svg,
     5 x 5 in; results/02_Barplot_mouse.png/.svg, 4 x 5 in). -->
<!-- Changes from the original: the composition tables are read from data/ instead of being computed from the Seurat objects
     with composition_table(). The cell-type factor levels are set explicitly: the original let ggplot2 sort the character
     column in the session locale, and in the C locale "NK cells" sorts before "Neutrophils", which swaps their colors.
     Output file names. The SVGs are byte-identical to the originals. -->

| Panel | What it shows | Input (`FigureS9/data/`) |
|---|---|---|
| A | Human cells: t-SNE, con and gem side by side, colored and labelled by cell type | `PDAC_PDX_tsne_human_cells.csv` |
| B | Human cell-type proportions, con vs gem, stacked bars | `PDAC_PDX_celltype_composition_human.csv` |
| C | Mouse cells: t-SNE, con and gem side by side, colored and labelled by cell type | `PDAC_PDX_tsne_mouse_cells.csv` |
| D | Mouse cell-type proportions, con vs gem, stacked bars | `PDAC_PDX_celltype_composition_mouse.csv` |

**Data.**
- `PDAC_PDX_tsne_human_cells.csv`, `PDAC_PDX_tsne_mouse_cells.csv`: one row per cell, in the order of the
  Seurat object. Columns: `cell`, `group` (con, gem), `call` (Cell Ranger genome call), `cell_type`, `tSNE_1`,
  `tSNE_2`. Human: 14,407 cells (464 Cell Ranger multiplets); mouse: 5,379 cells (383 multiplets).
  <!-- Original data: exported on 2026-12-19 from Gamze/PDAC_figures_CR_outs_etc/results/02_Seurat_human.rds (975 MB) and
       02_Seurat_mouse.rds (257 MB), not in the repository: Embeddings(obj, "tsne") plus the metadata columns group, call
       and cell_type (Seurat 5.5.1). -->
  <!-- Produced by: Gamze/PDAC_figures_CR_outs_etc/02_PDX_scRNAseq.Rmd (QC, species split by GRCh38/GRCm39 count ratio,
       per-species SCTransform, PCA, t-SNE on 40 PCs, clustering at resolution 0.8, AddModuleScore marker annotation) -->
- `PDAC_PDX_celltype_composition_human.csv`, `PDAC_PDX_celltype_composition_mouse.csv`: one row per cell type:
  `cluster` (cell type), `n_con`, `n_gem`, `prop_con`, `prop_gem`, a Fisher's exact test of that cell type vs
  all others, con vs gem (`odds_ratio`, `p_value`, BH `FDR`), and `prop_diff`. The plot uses `prop_con` and
  `prop_gem`.
  <!-- Original data: Gamze/PDAC_figures_CR_outs_etc/results/02_Composition_human.csv and 02_Composition_mouse.csv -->
  <!-- Produced by: 02_PDX_scRNAseq.Rmd, composition_table(), chunks "composition-human" and "composition-mouse" -->

**Missing.** No plotting code is missing. The Seurat processing and annotation are analysis code and are
not included; the CSVs hold their output. Panels A–D were arranged in Inkscape.

## Supplementary Figure S10. Multiplet callers and the biological effect of removing their multiplets

### Panels A, B: Venn diagram and UpSet plot

**Script:** `FigureS10/plot_figureS10AB_venn_upset_multiplet_callers.R`
<!-- Original code: multipletR.dev repository, Gamze/PDAC_figures_CR_outs_etc/06_Venn_UpSet_GenePanel.Rmd, chunks
     "helpers-io", "helpers-sets", "helpers-figures", "read-sets", "overlap-tables" and "set-figures"
     (results/06_Venn_multiplets.png/.svg and results/06_UpSet_multiplets.png/.svg). -->
<!-- Changes from the original: input/output paths and file names. The pairwise_overlap() table and the cell-resolved variant
     (chunk "by-cell", results/06_*_by_cell.*) are not produced; their counts are identical and they are not in the figure.
     The exclusive-intersection table is written as FigureS10AB_multiplet_overlap_counts.csv. The SVGs are byte-identical to
     the originals. -->

### Panel C: 5-gene gemcitabine sensitivity signature

**Script:** `FigureS10/plot_figureS10C_five_gene_signature_deltas.R`
<!-- Original code: multipletR.dev repository, Gamze/PDAC_figures_CR_outs_etc/06_Venn_UpSet_GenePanel.Rmd, chunks "read-de",
     "compute-gene-deltas" and "gene-panel" (results/06_Gene_Risk_Panel.png/.svg, results/06_Gene_Risk_Panel_values.csv). -->
<!-- Changes from the original: reads the five gene rows extracted from Supplementary Table S11 instead of the whole workbook.
     The original computed the zero-p-value floor over the whole sheet; the sheet has no zero p-values, so the floor is never
     applied and the result is unchanged. Commented-out subtitle and caption lines removed; output file names. The SVG is
     byte-identical to the original, and the values CSV equals 06_Gene_Risk_Panel_values.csv. -->

### Panel D: hallmark enrichment

**Script:** `FigureS10/plot_figureS10D_hallmark_enrichment_barplot.R`
<!-- Original code: multipletR.dev repository, Gamze/PDAC_figures_CR_outs_etc/07_Enrichment_hallmark.Rmd, chunks "helpers-io"
     (save_png_svg), "helpers-enrichment" (pretty_set_name), "helpers-plot" and "figures"
     (results/07_enrichment_up_sig_up_fc.png/.svg, 6 x 6 in). -->
<!-- Changes from the original: the enrichment results are read from data/ instead of being computed (msigdbr gene sets,
     hypergeometric tests). Only the up_sig_up_fc group is drawn; the original also drew down_sig_down_fc
     (results/07_enrichment_down_sig_down_fc.*), which is not in the figure. Commented-out subtitle removed; output file
     names. The ranking, top-5 selection and completion of missing bars are the original code. The SVG is byte-identical to
     the original. -->

| Panel | What it shows | Input (`FigureS10/data/`) |
|---|---|---|
| A | Area-proportional Venn diagram (eulerr) of the 10x, multipletR and Scrublet multiplet barcodes, con and gem samples together | `PDAC_PDX_multiplets_10x.csv`, `PDAC_PDX_multiplets_multipletR.csv`, `PDAC_PDX_multiplets_Scrublet.csv` |
| B | UpSet plot (UpSetR) of the same sets: exclusive intersections and calls per method | same |
| C | Five signature genes (SLC46A1, PCSK1N, KRT7, CAV2, LDHA), human Gemcitabine-Resistant Subclone, gem vs con: change in log2FC (top) and in −log10(p_val) (bottom) after removing each method's multiplets | `SuppTableS11_DE_human_GemResistant_5genes.csv` |
| D | Mouse, all cells: −log10 hypergeometric p of the up_sig_up_fc genes (more significant and more upregulated after removal) in the top 5 hallmark gene sets of the multipletR run; numbers = overlapping genes; dashed line p = 0.05 | `PDAC_PDX_mouse_hallmark_enrichment.xlsx` |

**Data.**
- `PDAC_PDX_multiplets_{10x,multipletR,Scrublet}.csv`: one column, `barcode`: the unique raw barcodes each
  method called multiplets in the two libraries (12C = con, 12G = gem): 919 (10x), 824 (multipletR) and 914
  (Scrublet), before quality control. Barcode strings can repeat across the two libraries, but the
  cell-resolved counts (library + barcode) are the same, so the figure is unaffected.
  <!-- Original data: Gamze/PDAC_figures_CR_outs_etc/results/03_Multiplets_10x.csv, 03_Multiplets_multipletR.csv,
       03_Multiplets_Scrublet.csv -->
  <!-- Produced by: Gamze/PDAC_figures_CR_outs_etc/03_Multiplets_and_DE.Rmd, chunk "write-multiplet-files", from Cell Ranger
       outs/analysis/gem_classification.csv (call == "Multiplet"), data/multipletR_ours/*_multipletR_out.csv
       (our_classification == "Multiplet"; Gamze/02_multiplet_calling/02a_run_pdac_multipletR.R) and
       data/scrublet_seed42/*_scrublet_calls.csv (scrublet_pred == "Doublet"; Gamze/02_multiplet_calling/01a_run_scrublet_one_seed42.py) -->
- `SuppTableS11_DE_human_GemResistant_5genes.csv`: the rows of the five genes, all 33 columns, from
  Supplementary Table S11, sheet "Gemcitabine-Resistant Subclone": Seurat `FindMarkers()` (Wilcoxon, gem vs
  con) statistics prefixed `all_`, `no10x_`, `nomultipletR_` and `noScrublet_`. The plot uses `*_avg_log2FC`
  and `*_p_val`.
  <!-- Original data: extracted on 2026-12-19 from Gamze/PDAC_figures_CR_outs_etc/results/03_Differential_human.xlsx, identical
       to manuscript/supplementary/tables/supp_table_S11_Differential_human.xlsx -->
  <!-- Produced by: Gamze/PDAC_figures_CR_outs_etc/03_Multiplets_and_DE.Rmd (per-cluster gem vs con differential expression,
       all cells and after removing each method's multiplets) -->
- `PDAC_PDX_mouse_hallmark_enrichment.xlsx`: sheets `up_sig_up_fc` (plotted), `down_sig_down_fc` and
  `query_sizes`. One row per method and gene set with at least one query gene: `n_universe`, `query_size`,
  `set_size`, `overlap`, `expected`, `fold_enrichment`, `p_value`, `genes`, BH `FDR`.
  <!-- Original data: Gamze/PDAC_figures_CR_outs_etc/results/07_Enrichment_results.xlsx -->
  <!-- Produced by: Gamze/PDAC_figures_CR_outs_etc/07_Enrichment_hallmark.Rmd: hypergeometric test (stats::phyper) of the
       up_sig_up_fc and down_sig_down_fc genes in results/05_Delta_statistics_bulk.xlsx (sheets mouse_no10x,
       mouse_nomultipletR, mouse_noScrublet; written by 05_Delta_scatterplot_v2.Rmd) against the 50 mouse hallmark gene sets
       of the R package msigdbr 26.1.0, msigdbr(species = "Mus musculus", db_species = "MM", collection = "MH"); universe =
       all genes in each sheet; gene sets of 5-1000 genes. -->

**Missing.** No plotting code is missing. The differential expression, delta classification and
enrichment tests are analysis code. Recomputing the enrichment would need the per-gene delta table
(`results/05_Delta_statistics_bulk.xlsx` in the multipletR.dev repository, 6.2 MB, not included) and
msigdbr 26.1.0. The five genes are the gemcitabine sensitivity signature of Hou et al. 2023. Panels
A–D were arranged in Inkscape.

## Supplementary Figure S11. Delta scatterplots after removing 10x or Scrublet multiplets

**Script:** `FigureS11/plot_figureS11_delta_scatterplots_10x_scrublet.R`
<!-- Original code: multipletR.dev repository, Gamze/PDAC_figures_CR_outs_etc/05_Delta_scatterplot_v2.Rmd, chunks
     "helpers-colors", "helpers-deltas", "helpers-plot", "de-read" and "scatterplots" (results/05_Scatterplot_10x_human_bulk,
     05_Scatterplot_10x_mouse_bulk, 05_Scatterplot_Scrublet_human_bulk, 05_Scatterplot_Scrublet_mouse_bulk, .png/.svg). -->
<!-- Changes from the original: the same code as Figure4/plot_figure4CD_delta_scatterplots.R (only the re-plot path,
     de_source = "xlsx", is kept; the differential expression computation is removed) with
     methods = c(no10x = "10x", noScrublet = "Scrublet"). The plot title keeps the original wording, as in the published
     figure. The input is read from Figure4/data; output file names. The SVGs match the originals except sub-point shifts
     of the repelled gene labels. -->

| Panel | What it shows | Input |
|---|---|---|
| A | Human cells: change in avg_log2FC (x) and −log10(p_val_adj) (y) of gem vs con after removing 10x multiplets, relative to all cells | `Figure4/data/SuppTableS10_DE_human_all_cells.xlsx` |
| B | Mouse cells, 10x multiplets removed | `Figure4/data/SuppTableS12_DE_mouse_all_cells.xlsx` |
| C | Human cells, Scrublet multiplets removed | `Figure4/data/SuppTableS10_DE_human_all_cells.xlsx` |
| D | Mouse cells, Scrublet multiplets removed | `Figure4/data/SuppTableS12_DE_mouse_all_cells.xlsx` |

Thresholds and coloring are as in Figure 4C–D. The legend counts match the published figure (colored
groups ↑↑, ↓↓, ↑↓, ↓↑; black; grey): A 0, 0, 0, 0, 20, 12,657; B 55, 3, 0, 9, 20, 8,955; C 0, 5, 0, 0,
20, 12,670; D 10, 11, 0, 5, 20, 9,044.

**Data.** Supplementary Tables S10 (human) and S12 (mouse), sheet `bulk_gem_vs_con`, shared with Figure 4
and read from `Figure4/data/` (see Figure 4C–D). The plot uses the `all_*`, `no10x_*` and `noScrublet_*`
`avg_log2FC` and `p_val_adj` columns.
<!-- Original data: Gamze/PDAC_figures_CR_outs_etc/results/05_Differential_bulk_human.xlsx and 05_Differential_bulk_mouse.xlsx
     (identical to manuscript/supplementary/tables/supp_table_S10_Differential_bulk_human.xlsx and
     supp_table_S12_Differential_bulk_mouse.xlsx) -->
<!-- Produced by: Gamze/PDAC_figures_CR_outs_etc/05_Delta_scatterplot_v2.Rmd with de_source = "compute" (see Figure 4C-D) -->

**Missing.** No plotting code is missing. The differential expression analysis is analysis code and is
not included. Panels A–D were arranged in Inkscape.

## Appendix Figure A1. Generation of synthetic multiplets and three example datasets

The synthetic datasets of Supplementary Appendix A (v3 sweep): 1:1-ortholog human and mouse PBMC
matrices from 10x (3′ v3.1, N = 10,000 droplets; 5′ GEM-X, N = 4,500), human-mouse multiplets made by
summing one human and one mouse cell after binomial thinning (f ~ U(0.5, 1)), 10 settings × 10 seeds per
chemistry, each scored for multipletR 0.99.9 (package defaults) and for the 10x rule.

**Scripts:** `FigureA1/plot_figureA1A_pipeline_schematic.R` (panel A), `FigureA1/plot_figureA1B_dataset_settings.R`
(panel B), `FigureA1/plot_figureA1C_example_datasets.R` (panel C); all source `FigureA1/synthetic_figures_style.R`.
<!-- Original code: multipletR.dev repository, Gamze/synthetic_multiplets/supp_figures/supp_fig_sa.R, section "A: pipeline"
     (panel A, original output supp_fig_sa_A_pipeline.svg); supp_fig_settings.R (panel B, supp_fig_settings.svg);
     supp_fig_sa_scatters.R (panel C, scatter_sh50_mr5/scatter_sh50_mr20/scatter_sh95_mr5.svg, legend_scatters.svg,
     preview_scatters_row.png); style: supp_figures/synth_style.R, copied as synthetic_figures_style.R (3 header comment
     lines added). -->
<!-- Changes from the original: input/output paths (find_root()) and output file names; a UTF-8 locale guard at the top.
     Panel A: only section A of supp_fig_sa.R is kept (its sections C and D are Appendix Figure A3 A-B; its section B, a
     one-dataset scatter, is not in the published figure). Panel B: prints the droplet counts per setting. Panel C:
     multipletR's final window is read from data/synthetic_3p_v31_seed1_multipletR_windows.csv instead of being computed
     with the multipletR package (multipletR:::find_adaptive_thresholds_3t() with detect_multiplets() defaults, in
     pkg_windows()); the original check that the window reproduces the stored multipletR calls is kept; the "preview"
     fallback is removed; stops with a message if an input is missing. No plotted text was changed. -->

| Panel | What it shows | Input (`FigureA1/data/`) |
|---|---|---|
| A | How each synthetic dataset is made and scored (flowchart drawn with ggplot2 boxes, text and arrows) | none |
| B | Droplets per class (human singlets, mouse singlets, multiplets) in one 3′ v3.1 dataset (N = 10,000) for the 10 settings: cell mix 5–95% human singlets at 5% multiplets; 2, 10, 20% multiplets at 50% human singlets | none (N and the settings are typed in the script, as in the generator) |
| C | Three example datasets (3′ v3.1, seed 1): % mouse UMIs vs total UMIs, true labels, multipletR called/missed, starting window, final window, 10x rule cut-off | `synthetic_3p_v31_human{50,95}_mult{5,20}_seed1_calls_per_barcode.csv` (3 files), `synthetic_3p_v31_seed1_multipletR_windows.csv` |

Panel letters and the layout were added in Illustrator; the scripts write one SVG and a 600 dpi PNG
per panel. The panel C script prints the number of multiplets each method called (given in the caption).

**Data.** Exported by `data_export/export_appendixA_synthetic_data.R` (see `data_export/`).
- `synthetic_3p_v31_human50_mult5_seed1_calls_per_barcode.csv`, `..._human50_mult20_seed1_...`,
  `..._human95_mult5_seed1_...`: one row per droplet (10,000; about 0.5 MB each): `barcode`, `GRCh38` (human
  UMIs), `GRCm39` (mouse UMIs), `pct_human`, `truth` (human / mouse / multiplet), `tenx` (10x rule call),
  `multipletR` (multipletR call).
  <!-- Original data: <pilot>/v3/sim/3p_v31/3p_v31_hm5_sh50_n10000_thin_seed1/calls_per_barcode.csv,
       .../3p_v31_hm20_sh50_n10000_thin_seed1/calls_per_barcode.csv, .../3p_v31_hm5_sh95_n10000_thin_seed1/calls_per_barcode.csv,
       where <pilot> is the "GB Effort Nov 20 2026 synthetic pilot" folder outside the repository
       (Gamze/synthetic_multiplets/README.md); copied unchanged. -->
  <!-- Produced by: Gamze/synthetic_multiplets/generator/sweep_v3.R (sources simulate_hm_doublets.R; 10x h5 inputs from
       download_10x_pbmc.R; orthologs_babelgene_mouse.csv; multipletR 0.99.9 detect_multiplets() with defaults; tenx_rule()) -->
- `synthetic_3p_v31_seed1_multipletR_windows.csv`: multipletR's starting and final window per dataset, two rows
  per dataset: `dataset` (e.g. 3p_v31_hm5_sh50_n10000_thin_seed1), `window` (start / final), `pct_mouse_low` (T2),
  `pct_mouse_high` (T1), `total_umi_low` (T3), `total_umi_high`, `droplets_inside`, at full precision. For the
  first dataset the window expanded from 30–70% to 16–84% mouse and its total-UMI floor dropped from 3,044 to 78.
  <!-- Produced by: data_export/export_appendixA_synthetic_data.R, with multipletR 0.99.9 (commit a3af58a)
       find_adaptive_thresholds_3t() and the detect_multiplets() defaults, as in supp_fig_sa_scatters.R (pkg_windows());
       the export stops unless each final window reproduces the stored multipletR calls exactly. -->

**Missing.** Nothing needed for plotting. The synthetic data generation (`sweep_v3.R`) is analysis code
and is not included; the full set of synthetic datasets is on the lab Google Drive (MultipletR_WorkingDir ›
GB Effort Nov 20 2026 synthetic pilot › v3), available on request.

## Appendix Figure A2. Binned analysis of ground-truth multiplet read distributions

**Script:** `FigureA2/plot_figureA2_multiplet_density_by_band.R` (sources `FigureA2/synthetic_figures_style.R`)
<!-- Original code: multipletR.dev repository, Gamze/synthetic_multiplets/supp_figures/supp_fig_density_ladder.R (outputs
     A_scatter.svg, B_ladder.svg, C_all.svg, band_counts.csv); method after Amy Olex's multiplet_density_band_analysis.R,
     utils.R and viz_utils.R (not in the repository). -->
<!-- Changes from the original: input/output paths (the HERE/IN_FILE/OUT overrides replaced by fixed repository paths; the
     XCUT and SAVE overrides kept); input file name; output names A_scatter -> FigureA2A_scatter_bands, B_ladder ->
     FigureA2B_density_by_band, C_all -> FigureA2C_density_all_multiplets, band_counts.csv -> FigureA2_band_counts.csv;
     a UTF-8 locale guard at the top; stops with a message if the input is missing. No plotted text was changed. -->

| Panel | What it shows | Input (`FigureA2/data/`) |
|---|---|---|
| A | % mouse UMIs vs total UMIs (cut at 25,000) with true labels; lines at the band edges, 30–70% shaded | `synthetic_3p_v31_human50_mult5_seed1_calls_per_barcode.csv` |
| B | True multiplets: density of ln(UMIs) per genome (human, mouse), one row per symmetric band (30–70%, 20–30/70–80%, 10–20/80–90%, 5–10/90–95%) | same |
| C | The same density for all 500 true multiplets | same |

Panel letters and the layout were added in Illustrator.

**Data.** `synthetic_3p_v31_human50_mult5_seed1_calls_per_barcode.csv`: the
dataset 3′ v3.1, 50% human singlets, 5% multiplets, seed 1 (the same file as Appendix Figure A1 C,
dataset 1). The script uses `barcode`, `GRCh38`, `GRCm39` and `truth`.
<!-- Original data: <pilot>/v3/sim/3p_v31/3p_v31_hm5_sh50_n10000_thin_seed1/calls_per_barcode.csv (<pilot> = the
     "GB Effort Nov 20 2026 synthetic pilot" folder outside the repository); copied unchanged by
     data_export/export_appendixA_synthetic_data.R. -->
<!-- Produced by: Gamze/synthetic_multiplets/generator/sweep_v3.R (sources simulate_hm_doublets.R) -->

**Missing.** Nothing needed for plotting (see Appendix Figure A1 for the synthetic data generation).

## Appendix Figure A3. Precision and recall of multipletR, the 10x rule and transcriptome-based callers on synthetic multiplets

**Scripts:** `FigureA3/plot_figureA3AB_recall_by_setting_and_band.R` (panels A, B),
`FigureA3/plot_figureA3C_callers_precision_recall.R` (panel C); both source `FigureA3/synthetic_figures_style.R`.
<!-- Original code: multipletR.dev repository, Gamze/synthetic_multiplets/supp_figures/supp_fig_sa.R, sections
     "C: recall in every setting" and "D: recall by % mouse band" (supp_fig_sa_C_recall.svg, supp_fig_sa_D_ratio.svg) for
     panels A and B; supp_fig_callers.R (supp_fig_callers.svg, supp_fig_callers_data.csv) for panel C. -->
<!-- Changes from the original: input/output paths and file names (supp_fig_sa_C_recall -> FigureA3A_recall_by_setting,
     supp_fig_sa_D_ratio -> FigureA3B_recall_by_mouse_band, supp_fig_callers -> FigureA3C_callers_precision_recall,
     supp_fig_callers_data.csv -> FigureA3C_callers_precision_recall_summary.csv); section comments C/D renamed A/B; a UTF-8
     locale guard at the top; stops with a message if an input is missing. No plotted text was changed. -->

| Panel | What it shows | Input (`FigureA3/data/`) |
|---|---|---|
| A | Recall of multipletR and the 10x rule in every setting, mean ± SD over 10 seeds, 3′ v3.1 and 5′ GEM-X (the script stops unless precision is 1.000 everywhere) | `synthetic_sweep_summary_by_setting.csv` |
| B | Recall by % mouse UMIs in the true multiplet (50% human singlets, 5% multiplets, seeds 1–10 pooled); numbers = true multiplets per band | `synthetic_recall_by_mouse_band.csv` |
| C | Precision vs recall of multipletR, the 10x rule, scDblFinder, scds, DoubletDetection, Scrublet and Solo on 18 datasets (15/50/85% human singlets, 5% multiplets, seeds 1–3); mean ± SD over the 9 datasets per chemistry | `synthetic_callers_scores_by_dataset.csv` |

Panel letters and the layout were added in Illustrator. `FigureA3_published.png` is the published figure
with panels A–C (replaced on 2026-12-19; the earlier copy showed panels A and B only).

**Data.** Copied unchanged by `data_export/export_appendixA_synthetic_data.R` (see `data_export/`).
- `synthetic_sweep_summary_by_setting.csv`: one row per chemistry (`pair`), setting (`human_pct`, `rate`),
  thinning (`thin`) and `method` (44 rows): `n_runs`, `n_errors`, and mean and SD over seeds of precision,
  recall, F1, MCC, FP and FN. Panel A uses the rows with `thin == TRUE`.
  <!-- Original data: <pilot>/v3/sweep_v3_results/summary.csv -->
  <!-- Produced by: Gamze/synthetic_multiplets/generator/sweep_v3.R (200 thinned datasets + 20 not thinned) -->
- `synthetic_recall_by_mouse_band.csv`: per chemistry (`pair`), `thinning` (thin / sum) and % mouse `band`
  (36 rows): `n` true multiplets, `outside_start`, `caught_multipletR`, `caught_10x`, `recall_multipletR`,
  `recall_10x`. Panel B uses `thinning == "thin"`.
  <!-- Original data: <pilot>/v3/sweep_v3_results/r2_3_recall_by_band.csv -->
  <!-- Produced by: Gamze/synthetic_multiplets/generator/bands_r2_3.R, from the calls_per_barcode.csv files of sweep_v3.R -->
- `synthetic_callers_scores_by_dataset.csv`: one row per dataset and method (126 rows): `dataset`, `chemistry`,
  `pct_human_singlets`, `seed`, `method`, `n_droplets`, `n_true`, `n_called`, `TP`, `FP`, `FN`,
  `barcodes_missing`, `precision`, `recall`, `pct_singlets_removed`.
  <!-- Original data: <pilot>/v3/callers_scores_v3/scores_by_dataset.csv -->
  <!-- Produced by: Gamze/synthetic_multiplets/callers_v3/08_score_callers_v3.py, from the caller outputs of
       07_run_callers_array_v3.slurm (Demuxafy 3.0.0 scds and DoubletDetection, scDblFinder_dbr.R with dbr = 0.05,
       run_scrublet_one_seed42.py, make_solo_calls.py) on the matrices of 07a_make_callers_input_v3_mac.R, and the multipletR
       and 10x calls in calls_per_barcode.csv (sweep_v3.R) -->

**Missing.** Nothing needed for plotting. The synthetic sweep (`sweep_v3.R`, `bands_r2_3.R`) and the doublet
caller runs and scoring (`Gamze/synthetic_multiplets/callers_v3/`) are analysis code and are not included.

---

# Supplementary tables

**Scripts:** `SupplementaryTables/render_supplementary_tables.R` (renders all tables below, with their
captions, into `SupplementaryTables/output/Supplementary_Tables.docx` and `.html`) and
`SupplementaryTables/format_supplementary_tables.R` (one flextable formatting function per table).
<!-- Original code: multipletR.dev repository, manuscript/supplementary/code/supp_table_functions.R (copied unchanged as
     format_supplementary_tables.R). render_supplementary_tables.R repeats the table chunks of
     manuscript/supplementary/Supplementary_Manuscript.Rmd (one make_*() call per table, captions from the same file);
     the Appendix A table, typed inside the Rmd chunk, was saved as two CSV files. -->

The CSV files hold the final numbers; the formatting functions only lay them out. The function names
follow an older table numbering (e.g., `make_supp_table_S5()` formats Table S7).

| Table | Content | Data (`SupplementaryTables/data/`) | Formatting function | How the numbers were produced |
|---|---|---|---|---|
| S1 | Dataset characteristics | `TableS1_dataset_details.csv` | `make_supp_table_S1()` | compiled by hand (dataset descriptions, chemistry, expected multiplet rate, URLs; cell and read counts from Cell Ranger) |
| S2 | 10x multiplet counts, mm10 vs GRCm39 | `TableS2_multiplets_mm10_vs_GRCm39.csv` | `make_supp_table_S2()` | `Derived.R`, section "SUPP TABLE S2" |
| S3 | Per-barcode read shift, mm10 → GRCm39 | `TableS3_read_shift_mm10_vs_GRCm39.csv` | `make_supp_table_S3()` | `Derived.R`, section "SUPP TABLE S3" |
| S4 | Multiplet counts, Cell Ranger v9 vs v10 | `TableS4_multiplets_CellRanger_v9_vs_v10.csv` | `make_supp_table_S4()` | `Derived.R`, section "SUPPLEMENTARY TABLE S4" |
| S5 | Sensitivity to the stopping parameters | `TableS5_stopping_parameter_sensitivity.csv` | `make_supp_table_params()` | code not found |
| S6 | Sensitivity to the threshold update order | `TableS6_update_order_sensitivity.csv` | `make_supp_table_order()` | code not found |
| S7 | Threshold expansion, nine datasets | `TableS7_threshold_expansion.csv` | `make_supp_table_S5()` | `Derived.R`, section "SUPPLEMENTARY TABLE S5" |
| S8 | Agreement between 10x, Scrublet and multipletR | `TableS8_method_agreement.csv` | `make_supp_table_agreement()` | code not found |
| S9 | Distribution quality of each method's multiplets | `TableS9_distribution_quality.csv` | `make_supp_table_S6()` | `Derived.R`, section "SUPP TABLE S6" |
| S10–S13 | Differential expression before and after multiplet removal | not here; see below | none | see below |
| S14 | Order and stopping-parameter sensitivity on synthetic multiplets | `TableS14_synthetic_sensitivity.csv` | `make_supp_table_synth_sensitivity()` | `sensitivity_order_params_v3.R` on the 18 synthetic datasets; its summary (`TableS14_source_sensitivity_summary.csv`) is turned into the table by `make_tableS14_synthetic_sensitivity.R` |
| Appendix A | Source datasets of the synthetic multiplets | `AppendixA_source_datasets.csv`, `AppendixA_source_dataset_links.csv` | `make_appendix_table_source_data()` | typed in the supplement |
| Appendix C | Code map for the main figures (multipletR.dev paths) | `AppendixC_main_figure_code_map.csv` | `make_appendix_code_map()` | typed in the supplement |

<!-- Original data (multipletR.dev repository, manuscript/supplementary/tables/): supp_table_S1_dataset_details.csv,
     supp_table_S2_mm10_vs_grcm39.csv, supp_table_S3_read_shift.csv, supp_table_S4_cr9_vs_cr10.csv, supp_table_params.csv (S5),
     supp_table_order.csv (S6), supp_table_expansion.csv (S7), supp_table_agreement.csv (S8), supp_table_dist_quality.csv (S9),
     supp_table_S14_synth_sensitivity.csv, supp_code_map_main_figures.csv (Appendix C). The Appendix A table is typed in
     manuscript/supplementary/Supplementary_Manuscript.Rmd, chunk "appendix-table-source-data". -->
<!-- Produced by: Derived.R = alexandra_gerveni/FUNCTIONS_MANUSCRIPT/Derived.R (with functions.R in the same folder), which runs
     the multipletR algorithm on the per-barcode files of the nine datasets (GRCm39; the mm10 and Cell Ranger v9 versions for
     S2-S4) and writes *_TEST.csv copies of the tables. Tables S5, S6 and S8 were added in commit 7441c89 (2026-12-06) without
     generating code. Table S14: Gamze/synthetic_multiplets/sensitivity_v3/sensitivity_order_params_v3.R (multipletR 0.99.9; six
     update orders, overlap drop 5/10/15/20, mode difference 0.5/0.9/1.3/2.0, patience 1/2/3/5, one at a time) on the 18 v3
     synthetic datasets of Appendix A; its summary.csv is copied as data/TableS14_source_sensitivity_summary.csv and
     SupplementaryTables/make_tableS14_synthetic_sensitivity.R builds the table from it (columns setting, value,
     precision = min_precision, mean_recall, rounded to 3 decimals); its output is identical to the published table. -->

**Missing.**
- The code that computed Tables S5 (stopping parameters), S6 (update order) and S8 (agreement). S5 and
  S6 come from rerunning the multipletR algorithm on the nine per-barcode files with one stopping
  parameter changed at a time, or with each of the six T1/T2/T3 update orders, and counting the
  multiplets. S8 is a per-dataset intersection of three barcode sets: Cell Ranger
  `call == "Multiplet"`, Scrublet `scrublet_pred == "Doublet"`, and the multipletR multiplets.
- The multipletR algorithm and `Derived.R` themselves (analysis code) are not included.

**Supplementary Tables S10–S13** are large Excel workbooks (3–9 MB each) distributed with the article
on the journal's website. They hold Seurat `FindMarkers()` (Wilcoxon) results for gemcitabine vs
control, for all cells and after removing the 10x, multipletR or Scrublet multiplets (columns prefixed
`all_`, `no10x_`, `nomultipletR_`, `noScrublet_`):
- S10, human cells, all cells combined; S12, mouse cells, all cells combined. Both are also included in
  `Figure4/data/` because Figure 4C–D and Supplementary Figure S11 are drawn from them.
- S11, human cells, per cluster; S13, mouse cells, per cluster (one sheet per cluster). Human
  Fibroblasts have no sheet in S11: the cluster has 148 control cells and one gemcitabine cell, below
  the minimum of three cells per condition.
<!-- Original data: multipletR.dev repository, manuscript/supplementary/tables/supp_table_S10_Differential_bulk_human.xlsx,
     supp_table_S11_Differential_human.xlsx, supp_table_S12_Differential_bulk_mouse.xlsx, supp_table_S13_Differential_mouse.xlsx -->
<!-- Produced by: S10 and S12, Gamze/PDAC_figures_CR_outs_etc/05_Delta_scatterplot_v2.Rmd (results/05_Differential_bulk_*.xlsx);
     S11 and S13, Gamze/PDAC_figures_CR_outs_etc/03_Multiplets_and_DE.Rmd (results/03_Differential_*.xlsx). -->

---

# Data export scripts

`data_export/` holds the two scripts that exported the inputs of Supplementary Figures S2 A–B and S8 and of
Appendix Figures A1 C, A2 and A3 from the analysis outputs, and a manifest of each export (every file, the
figure panel it feeds, its source, how it was made, row count and md5). They are records of how the data
were made, not part of the plotting workflow; they read files outside this repository.

| Script | Runs on | Writes | Manifest |
|---|---|---|---|
| `export_cluster_S2_S8_data.R` | the computing cluster, in R with SeuratObject | `FigureS2/data/VCU-PC-065_{mm10,GRCm39}_demuxafy_solo_calls.csv`, `FigureS8/data/<dataset>_GRCm39_umap_coordinates.csv` (9), `FigureS8_umap_settings.csv` | `MANIFEST_cluster_S2_S8.csv` |
| `export_appendixA_synthetic_data.R` | a computer with the synthetic results folder and multipletR 0.99.9 | `FigureA1/data/` (3 example datasets + multipletR windows), `FigureA2/data/`, `FigureA3/data/` (3 result tables) | `MANIFEST_appendixA_synthetic.csv` |

Checks built into the exports: the Demuxafy and Solo doublet counts must equal those in the published
Figure S2, and each multipletR window must reproduce the stored multipletR calls exactly. After the export
(2026-12-19), the scripts in FigureS2, FigureS8 and FigureA1–A3 were run on the included data and
reproduce the published panels.
<!-- Original code: multipletR.dev repository, Gamze/07_vcu_pdx_inhouse/04_figures_tables/06_export_for_multipletR_manuscript.R
     and Gamze/synthetic_multiplets/export/export_appendixA_data.R (copied unchanged). -->

Larger inputs (raw sequencing data, Cell Ranger outputs, the full set of synthetic datasets and the cluster
results) are not in this repository. The synthetic datasets and the exported files are on the lab Google
Drive (MultipletR_WorkingDir › GB Effort Nov 20 2026 synthetic pilot), available on request.
