# load required packages
library(tidyverse)
library(GEOquery)
library(ggpubr)
library(openxlsx)
library(naniar)

# import raw counts data
counts_data <- read.csv(gzfile("data/GSE183947_fpkm.csv.gz"), row.names = 1)
head(counts_data)

# get metadata
result <- getGEO(GEO = "GSE183947",GSEMatrix = TRUE)
class(result)
result

# metadata
metadata <- pData(phenoData(result[[1]]))
names(metadata)

# subset metadata
metadata_subset <- metadata |> 
    select(title,characteristics_ch1,characteristics_ch1.1,description,)

# data prepossessing
metadata_modified <- metadata_subset |> 
    rename(tissue = characteristics_ch1, metastasis=characteristics_ch1.1) |> 
    mutate(tissue = gsub('tissue: ','',tissue)) |> 
    mutate(metastasis = gsub('metastasis: ','',metastasis))

# reshaping count data
counts_data_long <- counts_data |> 
    rownames_to_column(var = "gene") |> 
    pivot_longer(-gene,
                 names_to = 'samples',
                 values_to = 'fpkm')

# joining counts_data_long & metadata_subset
counts_final <- counts_data_long |> 
    left_join(metadata_modified, by = c("samples" = "description"))

# export count_final data
write.csv(counts_final,"data/GSE183947_counts_final.csv", row.names=FALSE)
