###
# Purpose: Analyse Illumina EPIC V2 Methylation array data using minfi and DMRcate
# Tutorial to follow: https://clark-lab.github.io/EPICv2_tutorial/
# Tasks to perform
  # 1. Quality control
  # 2. DM CpG site identification
  # 3. DMR identification
  # 4. Enrichment analysis 
###

# 1. Packages and data
## Packages
library(minfi)
library(DMRcate)
library(sva)
library(limma)
library(missMethyl)
library(dplyr)
library(ggplot2)

## Data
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
sample_table$Basename <- paste0(in_dir, "/",
                               sample_table$Accession, "/",
                               sample_table$Name2)

## Read data
rg_set <- read.metharray.exp(targets = sample_table,
                             recursive = TRUE,
                             extended = TRUE,
                             force = TRUE)
dim(rg_set)
slotNames(rg_set)

# 2. P value detection 
pvals <- detectionP(rgSet = rg_set)
hist(pvals)
p_thresh <- 0.01
failure_rate <- 0.1

failed_probes <- rowMeans(pvals > p_thresh, na.rm = TRUE) > failure_rate
sum(failed_probes)
failed_samples <- colMeans(pvals > p_thresh, na.rm = TRUE) > failure_rate
sum(failed_samples)

## 3. Normalization and value extraction
set_norm <- preprocessFunnorm(rg_set,
                              nPCs = 2,
                              sex = NULL,
                              bgCorr = TRUE,
                              dyeCorr = TRUE)
## Remove failed probes
if(any(failed_probes)){
  common_probes <- intersect(rownames(set_norm), names(failed_probes))
  failed_probes_sub <- failed_probes[common_probes]
  set_norm <- set_norm[!failed_probes_sub,]
  cat(sum(failed_probes_sub), "failed probes were removed!\n")
} else {
  cat("All probes passed QC!\n")
}

## Extract beta values
beta_vals <- getBeta(set_norm)
dim(beta_vals)
m_vals <- getM(set_norm)
dim(m_vals)

# 4. Further probe filtering
annotations <- getAnnotation(set_norm)
dim(annotations)
slotNames(annotations)
colnames(annotations)

## Gather problematic probes
cross_reactive <- rownames(annotations)[!is.na(annotations$Probe_rs) |
                                          !is.na(annotations$CpG_rs) |
                                          !is.na(annotations$SBE_rs)]
length(cross_reactive)
sex_chr_probes <- rownames(annotations)[annotations$chr %in% c("chrX", "chrY")]
length(sex_chr_probes)
probes_to_remove <- unique(c(cross_reactive, sex_chr_probes))
length(probes_to_remove) # 202586
probes_to_keep <- !rownames(set_norm) %in% probes_to_remove
sum(probes_to_keep) # 721553
nrow(set_norm) # 924139

set_norm_clean <- set_norm[probes_to_keep,]
nrow(set_norm_clean)
betas_clean <- getBeta(set_norm_clean)
dim(betas_clean)
m_clean <- getM(set_norm_clean)
dim(m_clean)

## Keep only those probes with complete information
complete_probes <- complete.cases(m_clean) &
  apply(m_clean, 1, function(x) all(is.finite(x)))
sum(complete_probes) # 721553
all(complete_probes) # TRUE

# 5. Sample outliers
pc_res <- prcomp(t(m_clean),
                 center = TRUE,
                 scale. = FALSE)
var_explained <- summary(pc_res)$importance[2, 1:6]
View(var_explained)
pc_res$x |>
  data.frame() |>
  mutate(cline = unlist(lapply(rownames(pc_res$x), function(x) stringr::str_split(string = x, pattern = "_")[[1]][[2]]))) |>
  ggplot(aes(x = PC1, y = PC2, color = cline)) +
  geom_point(size = 5) +
  labs(x = paste("PC1 (", round(var_explained[1], 2)*100, "%)"),
       y = paste("PC2 (", round(var_explained[2], 2)*100, "%)")) +
  theme_minimal()

# 6. Differential methylation analysis 
variable_of_choice <- factor(sample_table$Type)
des_mat <- model.matrix(~0+variable_of_choice)
des_mat
colnames(des_mat) <- gsub("variable_of_choice", "", colnames(des_mat))
colnames(des_mat)

contrast_mat <- makeContrasts(
  Group_Diff = paste0(colnames(des_mat)[1], "-", colnames(des_mat)[2]),
  levels = des_mat
)
contrast_mat
colnames(m_clean)

fit <- lmFit(m_clean, des_mat)
fit_contrasts <- contrasts.fit(fit, contrast_mat)
fit_eb <- eBayes(fit_contrasts)

dmc_res <- topTable(fit_eb,
                    coef = colnames(contrast_mat),
                    n = Inf,
                    p.value = 1,
                    lfc = 0,
                    sort.by = "p")
head(dmc_res)

annotations_sub <- annotations[rownames(dmc_res),]
annotated_res <- cbind(dmc_res, annotations_sub)
dim(annotated_res)

annotated_res |>
  filter(adj.P.Val < 0.05) |>
  nrow()

# 7. DMR analysis 
dmr_annotation <- cpg.annotate(
  object = m_clean,
  datatype = "array",
  what = "M",
  arraytype = "EPICv2",
  analysis.type = "differential",
  design = des_mat,
  contrasts = TRUE,
  cont.matrix = contrast_mat,
  coef = colnames(contrast_mat)[1],
  fdr = 0.05
)

dmrs <- dmrcate(dmr_annotation, lambda = 1000, C = 2, pcutoff = 0.05)
dmr_results <- extractRanges(dmrs, genome = "hg38")

# 8. Enrichment anlaysis
kegg_results <- missMethyl::gometh(
  sig.cpg = rownames(dmc_res[dmc_res$adj.P.Val < 0.05,]),
  all.cpg = rownames(dmc_res),
  collection = "KEGG",
  array.type = "EPIC_V2"
)
dim(kegg_results)
kegg_results |>
  arrange(FDR) |>
  head()

# Genes 
dmr_genes <- unique(unlist(strsplit(data.frame(dmr_results)$overlapping.genes, ", ")))
length(dmr_genes)
dmr_genes <- dmr_genes[!is.na(dmr_genes) & dmr_genes != ""]
length(dmr_genes)
dmr_genes[1:10]