# data_export

Scripts that exported plotting inputs from the analysis outputs, and their manifests. See the
"Data export scripts" section of the main README.md.

- `export_cluster_S2_S8_data.R`: run on the computing cluster (Dec 19, 2026). Writes the Demuxafy/Solo calls
  for VCU-PC-065 (Supplementary Figure S2 A–B) and the UMAP coordinates of the nine datasets (Supplementary
  Figure S8). Manifest: `MANIFEST_cluster_S2_S8.csv`; RunUMAP settings read from the saved objects:
  `FigureS8_umap_settings.csv` (PCs 1:20, and 1:30 for VCU-PC-067; seed 42).
- `export_appendixA_synthetic_data.R`: run on Dec 19, 2026 with multipletR 0.99.9 (commit a3af58a). Copies
  the synthetic results behind Appendix Figures A1 C, A2 and A3 and computes multipletR's starting and final
  windows for the three example datasets. Manifest: `MANIFEST_appendixA_synthetic.csv`.

In the manifests, `<pilot>` is the "GB Effort Nov 20 2026 synthetic pilot" folder and `<GB_scripts>` the
scripts folder on the cluster; neither is part of this repository.
