###
# Purpose: Download Illumina EPIC V2 Methylation array data
# Tutorial to follow: https://clark-lab.github.io/EPICv2_tutorial/
###


# 1. Packages
## Load packages 
library(GEOquery)

# 2.Download data
out_dir <- "../data"
accessions <- c(
  "GSM7698438",
  "GSM7698446",
  "GSM7698462",
  "GSM7698435",
  "GSM7698443",
  "GSM7698459"
)

gmlist <- sapply(accessions,
                 getGEOSuppFiles,
                 makeDirectory = T,
                 baseDir = out_dir)

## Check downloaded data
is_downloaded <- sapply(file.path(out_dir, accessions), dir.exists)
any(!is_downloaded)


sessionInfo()