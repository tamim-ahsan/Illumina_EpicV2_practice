###
# Purpose: Explore the ewastools package for Illumina EPIC V2 Methylation data analysis
# Tutorial link: https://hhhh5.github.io/ewastools/articles/exemplary_ewas.html
# Tasks
  # 1. I just looked at their QC workflow, which I found to be quite streamlined
###

# 1. Packages and data
## Packages
library(ewastools)
library(data.table)
library(dplyr)
library(ggplot2)

## Read data
in_dir <- "../data"
sample_table <- data.frame(
  Accession = c(
    "GSM7698438",
    "GSM7698446",
    "GSM7698462",
    "GSM7698435",
    "GSM7698443",
    "GSM7698459"
  ),
  Name = c(
    "LNCAP_500_1",
    "LNCAP_500_2",
    "LNCAP_500_3",
    "PREC_500_1",
    "PREC_500_2",
    "PREC_500_3"
  ),
  Type = c("LNCaP", "LNCaP", "LNCaP", "PREC", "PREC", "PREC")
)

sample_table$Name2 <- paste(sample_table$Accession, sample_table$Name, sep = "_")
sample_table$Paths <- paste0(in_dir, "/",
                                sample_table$Accession, "/",
                                sample_table$Name2)
sample_table$Paths

idat_files <- read_idats(sample_table$Paths,
                         quiet = T,
                         on_disk = F)
View(idat_files)
names(idat_files)
idat_files$platform == "EPICv2"

# 2. Preprocessing
beta_vals <- idat_files |>
  detectionP() |>
  mask(0.01) |>
  correct_dye_bias(method = "affine") |>
  beta_values()
dim(beta_vals)

# 3. Qulaity checks
## 3.1 Control metrics
ctrls = control_metrics(idat_files)
stripchart(ctrls$`Bisulfite Conversion II`, method = "jitter", pch = 4, xlab = 'Bisulfite Conversion II', xlim = c(0, 10))
abline(v = 1, col = 2, lty = 3)

## 3.2 Failed samples
identical(idat_files$meta$sample_id, sample_table$Name2)
sample_table$failed <- sample_failure(ctrls)
table(sample_table$failed)

## 3.3 Genotype and outliers
snps <- idat_files$manifest[probe_type == "rs", index]
snps
snps <- beta_vals[snps,] 
dim(snps)

genotypes <- call_genotypes(snps, learn = F)

sample_table$outlier <- snp_outliers(genotypes)
any(sample_table$outlier > -2)

sessionInfo()