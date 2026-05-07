############################################################
# RNA-SEQ ANALYSIS PIPELINE
# HGPS vs WT + Selinexor
############################################################

############################
# 1. LOAD LIBRARIES
############################

library(DESeq2)
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)
library(pheatmap)
library(EnhancedVolcano)
library(ggplot2)
library(matrixStats)
library(dplyr)

############################
# 2. CREATE OUTPUT DIRECTORIES
############################

dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

############################
# 3. REPRODUCIBILITY
############################

set.seed(123)

############################
# 4. LOAD DATA
############################

count_data <- read.csv("input/count.csv", row.names = 1)
meta_data  <- read.csv("input/metadata.csv", row.names = 1)

# Ensure correct sample order
meta_data <- meta_data[colnames(count_data), ]

############################
# 5. METADATA PROCESSING
############################

meta_data$Group <- factor(meta_data$Group)
meta_data$Treatment <- factor(meta_data$Treatment)

meta_data$Group <- relevel(meta_data$Group,
                           ref = "Wild Type")

meta_data$Treatment <- relevel(meta_data$Treatment,
                               ref = "DMSO")

meta_data$Condition <- paste(meta_data$Group,
                             meta_data$Treatment,
                             sep = "+")

############################
# 6. CREATE DESEQ2 OBJECT
############################

dds <- DESeqDataSetFromMatrix(
  countData = count_data,
  colData = meta_data,
  design = ~ Group * Treatment
)

# Low-count filtering

dds <- dds[rowSums(counts(dds)) > 10, ]

############################
# 7. RUN DESEQ2
############################

dds <- DESeq(dds)

############################
# 8. TREATMENT EFFECT
############################

res_treat <- lfcShrink(
  dds,
  coef = "Treatment_Selinexor_vs_DMSO",
  type = "apeglm"
)

############################
# 9. PCA ANALYSIS
############################

vsd <- vst(dds, blind = FALSE)

png("figures/PCA_plot.png",
    width = 1200,
    height = 1000,
    res = 150)

plotPCA(vsd,
        intgroup = c("Group", "Treatment"))

dev.off()

############################
# 10. VOLCANO PLOT
############################

png("figures/Volcano_plot.png",
    width = 1400,
    height = 1200,
    res = 150)

EnhancedVolcano(
  res_treat,
  lab = rownames(res_treat),
  x = "log2FoldChange",
  y = "pvalue"
)

dev.off()

############################
# 11. HEATMAP
############################

meta_data$Replicate <- factor(
  meta_data$Replicate,
  levels = c(4, 3, 2, 1)
)

meta_data <- meta_data %>%
  arrange(Condition, Replicate)

vsd_mat <- assay(vsd)[, rownames(meta_data)]

rownames(vsd_mat) <- gsub(
  "^_",
  "",
  rownames(vsd_mat)
)

# Top variable genes

top_genes <- head(
  order(rowVars(vsd_mat), decreasing = TRUE),
  50
)

annotation_col <- data.frame(
  Condition = meta_data$Condition,
  Replicate = meta_data$Replicate
)

rownames(annotation_col) <- rownames(meta_data)

png("figures/Heatmap.png",
    width = 1600,
    height = 1800,
    res = 200)

pheatmap(
  vsd_mat[top_genes, ],
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  scale = "row",
  annotation_col = annotation_col
)

dev.off()

############################
# 12. DIFFERENTIAL EXPRESSION
############################

res_df <- as.data.frame(res_treat)
res_df$SYMBOL <- rownames(res_df)

# Remove NA values

res_df <- res_df %>%
  filter(!is.na(padj))

############################
# 13. STANDARD DEG FILTER
############################

deg_table <- res_df %>%
  filter(padj < 0.05 & abs(log2FoldChange) > 1)

############################
# 14. STRICT DEG FILTER
############################

deg_strict <- res_df %>%
  filter(padj < 0.01 & abs(log2FoldChange) > 1.5)

############################
# 15. DEG SUMMARY
############################

deg_total <- nrow(deg_table)

up_genes <- deg_table %>%
  filter(log2FoldChange > 1) %>%
  nrow()

down_genes <- deg_table %>%
  filter(log2FoldChange < -1) %>%
  nrow()

cat("Total DEGs:", deg_total, "\n")
cat("Upregulated genes:", up_genes, "\n")
cat("Downregulated genes:", down_genulated genes, "\n")

############################
# 16. SAVE DEG RESULTS
############################

write.csv(
  deg_table,
  "output/DEG_results.csv",
  row.names = FALSE
)

write.csv(
  deg_strict,
  "output/DEG_results_strict.csv",
  row.names = FALSE
)

############################
# 17. GSEA PREPARATION
############################

gene_df <- bitr(
  res_df$SYMBOL,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

res_df <- merge(
  res_df,
  gene_df,
  by = "SYMBOL"
)

gene_list <- res_df$log2FoldChange
names(gene_list) <- res_df$ENTREZID

gene_list <- gene_list[!is.na(gene_list)]
gene_list <- gene_list[!duplicated(names(gene_list))]

gene_list <- sort(
  gene_list,
  decreasing = TRUE
)

############################
# 18. GSEA ANALYSIS
############################

gsea <- gseGO(
  geneList = gene_list,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  keyType = "ENTREZID",
  verbose = FALSE
)

############################
# 19. SAVE GSEA RESULTS
############################

write.csv(
  as.data.frame(gsea),
  "output/GSEA_results.csv",
  row.names = FALSE
)

############################
# 20. LEADING-EDGE ANALYSIS
############################

gsea_res <- as.data.frame(gsea)

top_pathways <- gsea_res %>%
  arrange(p.adjust) %>%
  filter(!is.na(core_enrichment)) %>%
  head(30)

leading_edge_list <- strsplit(
  top_pathways$core_enrichment,
  "/"
)

gene_freq <- table(unlist(leading_edge_list))

gene_freq <- sort(
  gene_freq,
  decreasing = TRUE
)

gene_freq_df <- data.frame(
  ENTREZID = names(gene_freq),
  Frequency = as.numeric(gene_freq)
)

leading_edge_symbols <- bitr(
  gene_freq_df$ENTREZID,
  fromType = "ENTREZID",
  toType = "SYMBOL",
  OrgDb = org.Hs.eg.db
)

top_genes_final <- merge(
  gene_freq_df,
  leading_edge_symbols,
  by = "ENTREZID"
)

write.csv(
  top_genes_final,
  "output/Top_leading_edge_genes.csv",
  row.names = FALSE
)

############################
# 21. INTERACTION ANALYSIS
############################

res_interaction <- results(
  dds,
  name = "GroupHGPS.TreatmentSelinexor"
)

res_interaction_df <- as.data.frame(res_interaction)
res_interaction_df$SYMBOL <- rownames(res_interaction_df)

############################
# 22. STRICT INTERACTION FILTER
############################

sig_interaction_strict <- res_interaction_df %>%
  filter(!is.na(padj)) %>%
  filter(padj < 0.01 & abs(log2FoldChange) > 1.5) %>%
  filter(!grepl("^LOC", SYMBOL)) %>%
  arrange(desc(abs(log2FoldChange)))

write.csv(
  sig_interaction_strict,
  "output/Interaction_high_confidence_genes.csv",
  row.names = FALSE
)

############################
# 23. TOP INTERACTION GENES
############################

top15_genes <- sig_interaction_strict %>%
  select(SYMBOL, log2FoldChange, padj) %>%
  head(15)

colnames(top15_genes) <- c(
  "Gene",
  "Log2 Fold Change",
  "Adjusted p-value"
)

write.csv(
  top15_genes,
  "output/Top15_interaction_genes_final.csv",
  row.names = FALSE
)

############################
# 24. INTERACTION PLOT
############################

plot_genes <- sig_interaction_strict %>%
  slice(1:4) %>%
  pull(SYMBOL)

plot_list <- lapply(plot_genes, function(gene) {

  plot_data <- plotCounts(
    dds,
    gene = gene,
    intgroup = c("Group", "Treatment"),
    returnData = TRUE
  )

  plot_data$Gene <- paste0(
    "bolditalic('",
    gene,
    "')"
  )

  plot_data
})

plot_data_all <- do.call(rbind, plot_list)

p <- ggplot(
  plot_data_all,
  aes(
    x = Treatment,
    y = count,
    color = Group
  )
) +
  geom_point(size = 2.5) +
  stat_summary(
    aes(group = Group),
    fun = mean,
    geom = "line",
    linewidth = 1.2
  ) +
  facet_wrap(
    ~Gene,
    scales = "free_y",
    labeller = label_parsed
  ) +
  scale_color_manual(
    values = c(
      "Wild Type" = "#3C5488",
      "HGPS" = "#E64B35"
    )
  ) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Interaction effects across high-confidence genes",
    x = "Treatment",
    y = "Normalized counts"
  )

print(p)

############################
# 25. SAVE INTERACTION PLOT
############################

ggsave(
  "figures/Interaction_plot.tiff",
  plot = p,
  width = 8,
  height = 6,
  dpi = 300
)

############################
# 26. PIPELINE COMPLETED
############################

cat("\nRNA-seq analysis completed successfully.\n")
cat("Results saved in: output/\n")
cat("Figures saved in: figures/\n")

############################################################
# END OF PIPELINE
############################################################
```
