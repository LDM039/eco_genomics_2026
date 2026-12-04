library(gradientForest)
setwd("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata")
### get array task id
task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))

### load metadata
load("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Haliotismetacorfilt.RData")
metafilt2 <- as.data.frame(metafilt2)


### load genotype chunk
chunk_file <- paste0("Hali_Chunked/Haliotis_genotypeGFnew_chunk_", task_id, ".RData")
load(chunk_file)

#load("popnames.RData")

#rownames(chunk)<-popnames

### object expected: genotable_v1
genotable_imputed_noid <- chunk

genotable_imputed_noid <- as.data.frame(genotable_imputed_noid)

### fix SNP column names
colnames(genotable_imputed_noid) <- make.names(
  colnames(genotable_imputed_noid),
  unique = TRUE
)

### Check that SNP names are now valid
stopifnot(
  all(make.names(colnames(genotable_imputed_noid),
                 unique = TRUE) == colnames(genotable_imputed_noid))
)

### gradient forest parameters
maxLevel <- log2(0.368 * nrow(metafilt2) / 2)

cat("Running Gradient Forest for chunk:", task_id, "\n")
cat("Number of SNPs:", ncol(genotable_imputed_noid), "\n")

GF <- gradientForest(
  cbind(metafilt2, genotable_imputed_noid),
  predictor.vars = colnames(metafilt2),
  response.vars = colnames(genotable_imputed_noid),
  ntree = 50,
  maxLevel = maxLevel,
  trace = TRUE,
  corr.threshold = 0.5
)

### save output
outfile <- paste0("Haliotis_GFarray/GF_chunk_new", task_id, ".RData")
save(GF, file = outfile)

cat("Chunk", task_id, "completed\n")