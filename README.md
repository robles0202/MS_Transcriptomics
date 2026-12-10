# Transcriptomic signatures of multiple sclerosis subtypes

**Project for the MSc in Bioinformatics, Universitat de València (course: *In silico studies in Biomedicine*, 2025–2026).**
Author: **Rubén Ballester Robles**

🇪🇸 *Versión en español: [README.es.md](README.es.md)*

---

## TL;DR

| | |
|---|---|
| **Question** | Can blood gene expression tell the clinical forms of multiple sclerosis apart (relapsing-remitting RRMS, secondary progressive SPMS, primary progressive PPMS)? |
| **Data** | GEO [GSE17048](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17048): **144 whole-blood samples** (36 RRMS, 20 SPMS, 43 PPMS, 45 healthy controls), Illumina HumanHT-12 V3, treatment-naive patients; **8,143 genes** analysed. |
| **Approach** | Modular R pipeline: QC and PCA → **6 limma contrasts** (\|log2FC\| > 0.3, FDR < 0.1, Benjamini–Hochberg) → Venn analysis of subtype-specific genes → GO/KEGG enrichment → STRING protein–protein interaction networks. |
| **Result** | **44 DEGs in RRMS** and **42 in PPMS** vs. controls, largely subtype-specific (only 8 shared). No significant genes for SPMS (smallest group, n = 20). PPI networks reveal 4 functional modules per subtype. |

<p align="center">
  <img src="results/figures/volcano_combined_vs_control.png" width="48%" alt="Volcano plots vs. controls">
  <img src="results/figures/ppi_network_ppms.png" width="48%" alt="PPI network, PPMS-specific genes">
</p>

## Pipeline

```
scripts/
├── 01_setup/                    # install packages, download GEO data
├── 02_qc/                       # quality control, PCA, clustering, outliers
├── 03_differential_expression/  # limma contrasts, subtype-specific genes
├── 04_functional_analysis/      # GO/KEGG enrichment, STRING PPI networks
└── 05_visualization/            # Venn diagrams, volcano plots, heatmaps
```

All figures are in `results/figures/` and all tables (DEGs, enrichment, network metrics) in `results/tables/`.

## Run it

```r
source("scripts/01_setup/install_packages.R")
source("scripts/01_setup/download_data.R")
source("scripts/run_all.R")   # or run the numbered scripts in order
```

Requires R ≥ 4.5 with Bioconductor (GEOquery, limma, biomaRt, clusterProfiler, enrichplot, org.Hs.eg.db, ComplexHeatmap) and tidyverse, pheatmap, ggrepel, VennDiagram, UpSetR.

## Limitations

- Microarray data from whole blood: cell-type composition can drive part of the signal.
- The SPMS group is small, which limits statistical power.
- Thresholds are permissive (exploratory analysis); results are hypotheses to validate, not biomarkers.

---
**Contact:** [robles0202.github.io](https://robles0202.github.io) · rubaro@alumni.uv.es
