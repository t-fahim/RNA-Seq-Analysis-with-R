#=========================================================
# load required packages
#=========================================================

library(tidyverse) # Data manipulation and visualization (ggplot2, dplyr, etc.)
library(airway) # Example RNA-Seq dataset from airway smooth muscle cells
library(DESeq2) # Differential gene expression (DEG) analysis
library(RColorBrewer) # Color palettes for plots and heatmaps
library(EnhancedVolcano) # Publication-ready volcano plots for DEG results
library(pheatmap) # Pretty heatmaps for expression matrix clustering
library(PoiClaClu) # Poisson distance calculations
library(genefilter) # Variance filtering and row-wise gene calculations
library(org.Hs.eg.db) # Genome-wide annotation database for Human (Homo sapiens)
library(AnnotationDbi) # Query interface for annotation databases

#=========================================================
# load data from "airway' dataset
#=========================================================

data("airway")
class(airway)

# get the raw counts_data
counts_data <- assay(airway)

# get the col_data / metadata
col_data <- as.data.frame(colData(airway))

# making sure row names in col_data matches to column names in counts_data
colnames(counts_data)
rownames(col_data)
all(colnames(counts_data) %in% rownames(col_data))

# are the order also same ?
all(colnames(counts_data) == rownames(col_data))

# construct a DESeqDataSetFromMatix data object
dds <- DESeqDataSetFromMatrix(countData = counts_data,
                              colData = col_data,
                              design = ~ dex)

#=========================================================
# plot heatmap of poison distances between samples
#=========================================================

# poison distance for raw (non-normalized) count data
# use Euclidean distance for data normalized by  regularized-logarithm transform (rlog)
# or variance stabilization transformation (vst)

poisd <- PoissonDistance(t(counts(dds)))
sample_poison_matrix <- as.matrix(poisd$dd)
rownames(sample_poison_matrix) <- paste(dds$dex, sep = '-')
colnames(sample_poison_matrix) <- NULL
sample_poison_matrix

colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

pheatmap(
    sample_poison_matrix,
    clustering_distance_rows = poisd$dd,
    clustering_distance_cols = poisd$dd,
    color = colors
)

#=========================================================
# perform differential gene expression analysis
#=========================================================

dds <- DESeq(dds)

# obtain result
result <- results(dds)
result_df <- as.data.frame(result)
names(result)
head(result)


#=========================================================
# Visualization
#=========================================================

# plot average expression versus log2 fold change
# points are colored blue if padj < 0.1

plotMA(result)
plotMA(result, ylim = c(-4, 4))

# plot histogram of P-values
hist(
    result$pvalue,
    breaks = 20,
    col = "grey50",
    border = 'white'
)

# plot histogram of Padj values
hist(
    result$padj,
    breaks = 20,
    col = "grey50",
    border = 'white'
)

# plot histogram of P-value
# improved version by filtering out genes with very low expression levels

hist(result$pvalue[result$baseMean > 1],
     col = "grey50",
     border = 'white')

#=========================================================
# Add gene annotation to results
#=========================================================

rownames(result)
colnames(result)
anno <- AnnotationDbi::select(
    org.Hs.eg.db,
    rownames(result),
    columns = c('ENSEMBL', 'ENTREZID', 'SYMBOL', 'GENENAME'),
    keytype = 'ENSEMBL'
)

names(anno)

# convert result into data frame
result_df <- as.data.frame(result)

# adding name to row names column in result
result_df <- result_df %>%
    rownames_to_column(var = "ENSEMBL")

names(result_df)

# join annotation tables to results
anno_results <- left_join(result_df, anno, by = 'ENSEMBL')

#=========================================================
# Volcano Plot
#=========================================================

# default cutoffs are log2FC > |2| and adjusted p-value < 0.05
EnhancedVolcano(anno_results,
                lab = anno_results$SYMBOL,
                x = "log2FoldChange",
                y = "padj")

# add custom log2FC and adjusted P-value cutoffs and size of points

EnhancedVolcano(
    anno_results,
    lab = anno_results$SYMBOL,
    x = "log2FoldChange",
    y = "padj",
    pCutoff = 0.001,
    FCcutoff = 2,
    pointSize = 1.5,
    labSize = 3.0,
    title = "Untreated vs. Treated"
)

# Adjust axis limits

EnhancedVolcano(
    anno_results,
    lab = anno_results$SYMBOL,
    x = "log2FoldChange",
    y = "padj",
    pCutoff = 0.001,
    FCcutoff = 2,
    pointSize = 1.5,
    labSize = 3.0,
    xlim = c(-5, 5),
    ylim = c(0, -log10(10e-10)),
    title = "Untreated vs. Treated"
)

# Modify border and remove gird lines

EnhancedVolcano(
    anno_results,
    lab = anno_results$SYMBOL,
    x = "log2FoldChange",
    y = "padj",
    pCutoff = 0.001,
    FCcutoff = 2,
    pointSize = 1.5,
    labSize = 3.0,
    xlim = c(-5, 5),
    ylim = c(0, -log10(10e-10)),
    border = 'full',
    borderColour = "black",
    borderWidth = 1.5,
    gridlines.major = FALSE,
    title = "Untreated vs. Treated",
    subtitle = NULL
)

#=========================================================
# perform regularized-logarithm transformation (rlog) on the data
#=========================================================

rld <- rlog(dds)

#=========================================================
# plot Principal component analysis
#=========================================================

plotPCA(rld, intgroup = 'dex')

# subset genes

result_significant <- anno_results %>%
    filter(padj < 0.01 & abs(log2FoldChange) >= 1)

# DE genes with strongest down-regulation(head)
downregulation <- result_significant %>%
    arrange(log2FoldChange)

# DE genes with strongest up-regulation(tail)
upregulation <- result_significant %>%
    arrange(desc(log2FoldChange))

#=========================================================
# plot expression of individual genes
#=========================================================

# gene with largest positive log2FC
plotCounts(dds,
           gene = which.max(anno_results$log2FoldChange),
           intgroup = 'dex')

# gene with smallest positive log2FC
plotCounts(dds,
           gene = which.min(anno_results$log2FoldChange),
           intgroup = 'dex')

# Check/Plot specific gene of interest (e.g., TXNIP)
plotCounts(dds,
           gene = "ENSG00000127824",
           intgroup = "dex",
           returnData = FALSE)
