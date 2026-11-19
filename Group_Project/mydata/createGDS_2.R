setwd("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata")
library(SeqArray)

vcf.fn <- "Urchin_all_filtered.vcf.gz"
gds.fn <- "Urchin_all_filtered.vcf.gds"
seqVCF2GDS(vcf.fn, gds.fn, parallel = 8)
