setwd("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata")
library(SeqArray)

vcf.fn <- "Haliotis_rufescens_filt3.contigremoved3.nohop.vcf.gz"
gds.fn <- "Haliotis_rufescens_filt3.contigremoved3.nohop.gds"
seqVCF2GDS(vcf.fn, gds.fn, parallel = 8)
