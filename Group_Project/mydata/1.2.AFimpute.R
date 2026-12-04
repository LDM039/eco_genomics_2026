library(matrixStats)
setwd("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata")
load("AF_matrix_Haliotis.RData")

# Separate pop column
pop <- af_matrix$pop

# Convert to numeric matrix (drop pop)
mat <- as.matrix(af_matrix[ , -1])

# Convert NaN → NA (important!)
mat[is.nan(mat)] <- NA

# Fast column means
col_means <- colMeans2(mat, na.rm = TRUE)

# Replace NA values
na_idx <- which(is.na(mat), arr.ind = TRUE)
mat[na_idx] <- col_means[na_idx[,2]]

# Recombine
af_matrix_imputed <- data.frame(pop = pop, mat, check.names = FALSE)

save(af_matrix_imputed, file = "af_matrix_imputed_Haliotis.RData")
