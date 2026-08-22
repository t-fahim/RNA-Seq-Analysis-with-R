# load required packages
library(tidyverse)

# importing data
data <- read.csv("data/GSE183947_counts_final.csv")
head(data)

#=========================================================
# Visualization
#=========================================================

# 1. bar plot

data %>%
    distinct(gene)

data |>
    filter(gene == "BRCA1") |>
    ggplot(aes(x = samples, y = fpkm, fill = tissue)) + geom_col()

# 2. box plot
data |>
    filter(gene == "BRCA1") |>
    ggplot(aes(x = metastasis, y = fpkm, fill = tissue)) + geom_boxplot()

# 3. violin plot
data |>
    filter(gene == "BRCA1") |>
    ggplot(aes(x = metastasis, y = fpkm, fill = tissue)) + geom_violin()

# 4. histogram
data |>
    filter(gene == "BRCA1") |>
    ggplot(aes(x = fpkm, fill = tissue)) + geom_histogram() +
    facet_wrap( ~ tissue)

# 5. density
data |>
    filter(gene == "BRCA1") |>
    ggplot(aes(x = fpkm, fill = tissue)) + geom_density() +
    facet_wrap( ~ tissue)

# 6. scatter plot
data |>
    filter(gene %in% c("BRCA1", "BRCA2")) |>
    pivot_wider(names_from = gene, values_from = fpkm) |>
    ggplot(aes(x = BRCA1, y = BRCA2, color = tissue)) +
    geom_point()

# add stats
data |>
    filter(gene %in% c("BRCA1", "BRCA2")) |>
    pivot_wider(names_from = gene, values_from = fpkm) |>
    ggplot(aes(x = BRCA1, y = BRCA2, color = tissue)) +
    geom_point() +
    geom_smooth(method = 'lm', se = FALSE)

# heatmap
gene_of_interest <- c("BRCA1", "BRCA2", "TP53", "ALK", "MYCN")
data |>
    filter(gene %in% gene_of_interest) |>
    ggplot(aes(x = samples, y = gene, fill = fpkm)) +
    geom_tile() +
    scale_fill_gradient(low = "white", high = "red")
