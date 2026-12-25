###
# Purpose: Analyse Illumina EPIC V2 Methylation array data using sesame and DMRcate
# Tutorial to follow: https://clark-lab.github.io/EPICv2_tutorial/
# Tasks to perform
  # 1. Quality control
  # 2. DM CpG site identification
  # 3. DMR identification
  # 4. Basic data visualizations
###

# 1. Package and data
## Packages
library(sesame)
library(DMRcate)
library(dplyr)
library(data.table)
library(ggplot2)
sesameDataCache() # Run only once per installation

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

idats <- searchIDATprefixes(in_dir)
idats

## beta values
prep <- "CDB" # Q and P are left out for the time being 
beta_vals <- openSesame(idats,
                        prep = prep,
                        func = getBetas)
dim(beta_vals)

## Match with the sample table
beta_vals <- beta_vals[, sample_table$Name2]
identical(colnames(beta_vals), sample_table$Name2)

# 2. Quality control
## 2.1 Sample mix-up with SNPs
sdfs <- openSesame(idats, prep = "", func = NULL)
sesameQC_plotHeatSNPs(sdfs)

## 2.2 Detection p value
pvals <- openSesame(idats,
                    func = pOOBAH,
                    return.pval = TRUE)
dim(pvals)

p_thresh <- 0.01 # probes with detection p < 0.01 is unreliable
pvals[pvals > p_thresh] <- NA
sum(is.na(pvals))
pvals <- pvals[, sample_table$Name2] # reorder the columns
identical(colnames(pvals), sample_table$Name2)

na_per_probe <- rowSums(is.na(pvals)) # Count the NA values per probe
na_per_probe[1:10]

failure_rate <- 0.1 # Probes with p > 0.01 in > 10% samples and samples with > 10% probes with p > 0.01 are failed
failed_probes <- which(na_per_probe > failure_rate * ncol(pvals))
cat("The total number of failed probes =", length(failed_probes))

### Remove failed probes
beta_vals2 <- beta_vals[-failed_probes,]
dim(beta_vals2)
pvals2 <- pvals[-failed_probes,]
dim(pvals2)

beta_vals2[is.na(pvals2)] <- NA
sum(is.na(beta_vals2))

### Removed failed samples
na_per_sample <- colSums(is.na(pvals2))
length(na_per_sample)
na_per_sample
failed_samples <- which(na_per_sample > failure_rate*nrow(pvals))
if(length(failed_samples) > 0){
  cat(length(failed_samples), "Samples need to be reomoved.\n")
} else {
  cat("All samples passed QC!")
}

## 2.3 SNP, cross-hybridising, control and duplicated probes
beta_vals3 <- rmSNPandCH(beta_vals2)
dim(beta_vals3)


## 2.4 High level survey of the data
x <- beta_vals3 |>
  as_tibble() |>
  tidyr::pivot_longer(cols = colnames(beta_vals3),
                      values_to = "betas",
                      names_to = "samples")
head(x)
cell_line_info <- sample_table$Type
names(cell_line_info) <- sample_table$Name2
x$cline <- cell_line_info[x$samples]
head(x)
dim(x)

### Density plot by cell-lines
x |>
  ggplot(aes(x = betas, color = cline)) +
  geom_density() +
  theme_minimal()

### Density plot by sample
x |>
  ggplot(aes(x= betas, color = samples)) +
  geom_density() +
  theme_minimal()

### MDS plot
limma::plotMDS(
  beta_vals3,
  top = nrow(beta_vals3),
  cex = 0.5,
  main = "All Samples",
  labels = colnames(beta_vals3),
  plot = T
)

# 3. Differentially methylated regions
## 3.1 DM cpg sites
M <- BetaValueToMValue(beta_vals3)
design <- model.matrix(~ factor(cell_line_info))
my_annotation <- cpg.annotate(
  datatype = "array",
  object = M,
  what = "M",
  arraytype = "EPICv2",
  epicv2Remap = F,
  epicv2Filter = "mean", # takes care of the replicate probes
  analysis.type = "differential",
  design = design,
  coef = 2
)

### Change the FDR cut-off
new_fdr <- 1e-10
my_annotation <- changeFDR(my_annotation, new_fdr)

## 3.2 DMR identification
dm_regions <- dmrcate(my_annotation)
class(dm_regions)
slotNames(dm_regions)
res_ranges <- extractRanges(dmrcoutput = dm_regions,
                            genome = "hg38")
length(res_ranges) # 20593

# 4. Visualization
## DMR plot
DMR.plot(ranges = res_ranges,
         dmr = 1,
         CpGs = beta_vals3,
         arraytype = "EPICv2",
         what = "Beta",
         genome = "hg38",
         phen.col = c("blue", "red"))

sessionInfo()