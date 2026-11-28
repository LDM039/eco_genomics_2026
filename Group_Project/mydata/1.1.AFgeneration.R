library(dplyr)
library(tidyr)
library(readr)

setwd("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata")

af_files <- list.files(pattern = "_AF\\.frq$")

read_af <- function(file){
  pop <- gsub("_AF\\.frq$", "", file)  
  df <- read_tsv(file, col_types = cols(
    CHROM = col_character(),
    POS = col_integer(),
    N_ALLELES = col_integer(),
    N_CHR = col_integer(),
    .default = col_character()
  ))
  
  df <- df %>%
    mutate(AF = sapply(strsplit(df[[5]], " "), function(x){
      as.numeric(sub(".*:(.*)", "\\1", x[1]))
    })) %>%
    select(CHROM, POS, AF)
  
  df$pop <- pop
  return(df)
}

all_af <- lapply(af_files, read_af) %>% bind_rows()

af_matrix <- all_af %>%
  unite(SNP, CHROM, POS, sep=":") %>%
  pivot_wider(names_from = SNP, values_from = AF)



save(af_matrix, file="AF_matrix_Lottia.RData")