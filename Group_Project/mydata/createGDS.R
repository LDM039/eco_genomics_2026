setwd("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata")
library(SeqArray)

vcf.fn <- "Lottia_gigantea_flt3_sub0.01.vcf.gz"
gds.fn <- "Lottia_gigantea_flt3_sub0.01.gds"
seqVCF2GDS(vcf.fn, gds.fn, parallel = 8)

