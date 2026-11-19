library(gradientForest)

load("GF_chunk_1.RData");  GF1  <- GF
load("GF_chunk_2.RData");  GF2  <- GF
load("GF_chunk_3.RData");  GF3  <- GF
load("GF_chunk_4.RData");  GF4  <- GF
load("GF_chunk_5.RData");  GF5  <- GF
load("GF_chunk_6.RData");  GF6  <- GF
load("GF_chunk_7.RData");  GF7  <- GF
load("GF_chunk_8.RData");  GF8  <- GF
load("GF_chunk_9.RData");  GF9  <- GF
load("GF_chunk_10.RData"); GF10 <- GF

GF_combined <- combinedGradientForest(
  GF1, GF2, GF3, GF4, GF5,
  GF6, GF7, GF8, GF9, GF10,
  nbin = 101,
  method = 2,
  standardize = c("before","after")[1]
)
gc()

save(GF_combined, file= "GF_combined.RData")