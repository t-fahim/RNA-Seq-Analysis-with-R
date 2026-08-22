# install required R packages
install.packages(c("tidyverse", "ggpubr", "openxlsx"))

# install required bioconductor packages
BiocManager::install(c("GEOquery", "TCGAbiolinks", "DESeq2", "airway"))

# load required packages
library(tidyverse)
library(GEOquery)
library(ggpubr)
library(openxlsx)
library(naniar)

#=========================================================
# data manipulation
#=========================================================

# showing current location
getwd()

# List files in current directory to check if the file exists here
list.files()

##### importing data #####
data <- read.csv("data/GSE183947_fpkm_long.csv")
head(data)
head(data, 10)
tail(data)
tail(data, 10)

dim(data)
ncol(data)
nrow(data)
names(data)

##### sampling #####
sample(data)
sample_n(data, 100)
sample_frac(data, 0.20)

##### finding missing value  ######

is.na(data)
sum(is.na(data))
miss_var_summary(data)
gg_miss_var(data)
miss_var_which(data)

##### 1.select #####

# 1.1 select single column by col number
select(data, 1)

# 1.2 select multiple column by col number
select(data, c(1, 3, 5))

# 1.3 select range of columns using : operator
select(data, 1:3)

# 1.4 select single column by column name
select(data, gene)

# 1.5 select multiple column by column name
select(data, gene, title)

##### 2.filter #####

# 2.1 filter data for single variable
filter(data, metastasis == 'yes')
filter(data, fpkm > 10)
filter(data, fpkm <= 10)


# 2.2 filter data using "&"
filter(data, metastasis == 'yes' & fpkm >= 10)

# 2.3 filter data using "|"
filter(data, metastasis == 'yes' | fpkm < 10)

# 2.4 select and filter
new_data <- select(data, gene, metastasis, fpkm)
filter(new_data, metastasis == 'yes')

# chaining method (pipe operator "ctrl + shift + m")
data |>
    select(gene, metastasis, fpkm) |>
    filter(metastasis == 'yes') |>
    head()

# multiple filtering (%in%)
data |>
    filter(gene %in% c("BRCA1", "BRCA2", "TP53", "ALK", "MYCN")) |>
    head()

##### 3.mutate(adding new column) #####
data |>
    mutate(fpkm_log = log(fpkm)) |>
    head()

##### 4.grouping and summarizing #####
data |>
    filter(gene == "BRCA1" | gene == "BRCA2") |>
    group_by(tissue, gene) |>
    summarise(mean_fpkm = mean(fpkm), median_fpkm = median(fpkm))

##### 5.arrange

# default is ascending order on numerical column
data |>
    filter(gene == "BRCA1" | gene == "BRCA2") |>
    group_by(tissue, gene) |>
    summarise(mean_fpkm = mean(fpkm), median_fpkm = median(fpkm)) |>
    arrange(mean_fpkm)

# arranging in descending
data |>
    filter(gene == "BRCA1" | gene == "BRCA2") |>
    group_by(tissue, gene) |>
    summarise(mean_fpkm = mean(fpkm), median_fpkm = median(fpkm)) |>
    arrange(desc(mean_fpkm))