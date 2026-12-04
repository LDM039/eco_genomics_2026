setwd("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata")

task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))

load("af_matrix_imputed_Haliotis.RData")  # contains genotable_v1

# keep only numeric SNP columns first
numeric_cols <- sapply(af_matrix_imputed, is.numeric)
AF <- af_matrix_imputed[, numeric_cols]

total_cols <- ncol(AF)
num_chunks <- 10

chunk_size <- ceiling(total_cols / num_chunks)

start_index <- ((task_id - 1) * chunk_size) + 1
end_index <- min(task_id * chunk_size, total_cols)

# subset SNP chunk (columns)
chunk <- AF[, start_index:end_index, drop = FALSE]

rm(af_matrix_imputed, AF)

# convert to matrix for speed
chunk <- as.matrix(chunk)
mode(chunk) <- "numeric"

save(chunk, file = paste0("Hali_Chunked/Haliotis_genotypeGFnew_chunk_", task_id, ".RData"))

cat("Chunk", task_id, "done: SNP columns", start_index, "-", end_index, "\n")