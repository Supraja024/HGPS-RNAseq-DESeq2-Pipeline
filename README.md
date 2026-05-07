# RNA-Seq Interaction and Leading-Edge Analysis Pipeline

Comprehensive RNA-seq analysis workflow for differential expression, interaction modeling, GSEA, leading-edge analysis, PCA, volcano plots, heatmaps, and visualization using DESeq2 in HGPS and Wild Type samples treated with Selinexor.

---

## Features

- Differential expression analysis using DESeq2
- Group × Treatment interaction modeling
- Variance stabilizing transformation (VST)
- PCA visualization
- Volcano plot generation
- Heatmap visualization
- Gene Set Enrichment Analysis (GSEA)
- Leading-edge gene prioritization
- High-confidence interaction gene extraction
- Publication-ready figure export
- Automated CSV result generation

---

## Experimental Design

This pipeline analyzes transcriptomic changes between:

- Wild Type + DMSO
- Wild Type + Selinexor
- HGPS + DMSO
- HGPS + Selinexor

using the DESeq2 interaction model:

```r
~ Group * Treatment
```

This allows:

- Main treatment effect analysis
- Group effect analysis
- Interaction effect analysis

---

## Repository Structure

```text
HGPS-RNAseq-Interaction-LeadingEdge/
│
├── README.md
├── LICENSE
├── .gitignore
│
├── input/
│   ├── count.csv
│   └── metadata.csv
│
├── scripts/
│   └── rnaseq_interaction_leadingedge_pipeline.R
│
├── output/
│   ├── DEG_results.csv
│   ├── DEG_results_strict.csv
│   ├── GSEA_results.csv
│   ├── Top_leading_edge_genes.csv
│   ├── Interaction_high_confidence_genes.csv
│   └── Top15_interaction_genes_final.csv
│
├── figures/
│   ├── PCA_plot.png
│   ├── Volcano_plot.png
│   ├── Heatmap.png
│   └── Interaction_plot.tiff
│
└── docs/
    └── workflow.png
```

---

## Requirements

### R Version

- R ≥ 4.2

### Required Packages

```r
DESeq2
tidyverse
clusterProfiler
org.Hs.eg.db
pheatmap
EnhancedVolcano
ggplot2
matrixStats
dplyr
```

---

## Installation

Install CRAN packages:

```r
install.packages(c(
  "tidyverse",
  "pheatmap",
  "EnhancedVolcano",
  "ggplot2",
  "matrixStats",
  "dplyr"
))
```

Install Bioconductor packages:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c(
  "DESeq2",
  "clusterProfiler",
  "org.Hs.eg.db"
))
```

---

## Input Files

### count.csv

Raw count matrix.

Example:

| Gene | Sample1 | Sample2 |
|------|----------|----------|
| TP53 | 120 | 140 |
| LMNA | 90 | 102 |

---

### metadata.csv

Sample metadata.

Example:

| Sample | Group | Treatment | Replicate |
|--------|-------|------------|------------|
| S1 | Wild Type | DMSO | 1 |
| S2 | HGPS | Selinexor | 1 |

---

## Usage

Run the pipeline:

```bash
Rscript scripts/rnaseq_interaction_leadingedge_pipeline.R
```

---

## Output Files

| File | Description |
|------|-------------|
| DEG_results.csv | Standard differential expression results |
| DEG_results_strict.csv | Strict DEG filtering |
| GSEA_results.csv | Gene set enrichment analysis results |
| Top_leading_edge_genes.csv | Leading-edge prioritized genes |
| Interaction_high_confidence_genes.csv | Significant interaction genes |
| Top15_interaction_genes_final.csv | Top interaction genes |
| PCA_plot.png | PCA visualization |
| Volcano_plot.png | Volcano plot |
| Heatmap.png | Expression heatmap |
| Interaction_plot.tiff | Interaction effect visualization |

---

## Statistical Thresholds

### Standard DEG Filter

```r
padj < 0.05
abs(log2FoldChange) > 1
```

### Strict DEG Filter

```r
padj < 0.01
abs(log2FoldChange) > 1.5
```

---

## Leading-Edge Analysis

Leading-edge analysis identifies genes contributing most strongly to significantly enriched pathways from GSEA results.

The pipeline:

- extracts core enrichment genes,
- computes enrichment frequency,
- prioritizes recurrent genes,
- exports top leading-edge candidates.

---

## Interaction Analysis

Interaction analysis identifies genes with differential Selinexor response between HGPS and Wild Type samples using:

```r
GroupHGPS.TreatmentSelinexor
```

Top interaction genes are visualized using normalized count interaction plots.

---

