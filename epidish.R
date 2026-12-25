### 
# Purpose: Follow the tutorial on EpiDISH
# Tutorial link: https://bioconductor.org/packages/release/bioc/vignettes/EpiDISH/inst/doc/EpiDISH.html
# Tasks in the tutorial -
  # Estimation of 
  # 1. Blood cell fraction
  # 2. Solid tissue generic cell-type fraction
  # 3. Solid tissue immune cell-type fraction
  # and 4. identification of differentially methylated cell-types
###

# 1. Estimate cell-type fractions in blood
library(EpiDISH)
## Load data
data("centDHSbloodDMC.m")
data("LiuDataSub.m")

## See what the data contains 
dim(centDHSbloodDMC.m)
colnames(centDHSbloodDMC.m)
dim(LiuDataSub.m)
colnames(LiuDataSub.m)
common_probes <- intersect(rownames(LiuDataSub.m), rownames(centDHSbloodDMC.m))
length(common_probes) # 326

## Look at the documentation
?epidish

## Run EpiDISH
blood_cell_frac <- epidish(beta.m = LiuDataSub.m, ref.m = centDHSbloodDMC.m, method = "RPC")$estF
dim(blood_cell_frac)
boxplot(blood_cell_frac)

# 2. Estimate generic cell-type fractions in solid tissue
data("centEpiFibFatIC.m")
dim(centEpiFibFatIC.m)
data("DummyBeta.m")
dim(DummyBeta.m)
common_probes2 <- intersect(rownames(centEpiFibFatIC.m), rownames(DummyBeta.m))
length(common_probes2) # 301

dummy_cell_frac <- epidish(beta.m = DummyBeta.m, ref.m = centEpiFibIC.m, method = "RPC")
boxplot(dummy_cell_frac$estF)

# 3. Immune cell-type fraction
data("centBloodSub.m")
blood_sub_frac <- hepidish(beta.m = DummyBeta.m, ref1.m = centEpiFibIC.m,
                           ref2.m = centBloodSub.m[,c(1, 2, 5)], h.CT.idx = 3, method = "RPC")
boxplot(blood_sub_frac)

# 4. Identify differentially methylated cell-types in EWAS
pheno.v <- rep(c(0, 1), each = 5)
dm_ct <- CellDMC(DummyBeta.m, pheno.v, blood_sub_frac)
dm_ct$dmct

sessionInfo()
