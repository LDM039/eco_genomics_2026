library(caret)
library(dplyr)

setwd("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Lottia_Envdata")

allpresent<-read.csv("pop_level_biooracle.csv")

colnames(allpresent)
#[1] "X"            "time"         "latitude"     "longitude"    "thetao_max"  
#[6] "thetao_min"   "thetao_range" "thetao_mean"  "chl_max"      "chl_min"     
#[11] "chl_range"    "chl_mean"     "o2_max"       "o2_min"       "o2_range"    
#[16] "o2_mean"      "ph_max"       "ph_min"       "ph_range"     "ph_mean"     
#[21] "so_max"       "so_min"       "so_range"     "so_mean"      "location" 



metafilt<-allpresent[, -c(1:4)]
metafilt<-metafilt[, -c(20)]
metafilt


cor_site_values<-cor(metafilt, method = "pearson")
cor_site_values

# Identify highly correlated pairs (e.g., correlation > 0.7 is typical in GO papers)
high_corr <- findCorrelation(cor_site_values, cutoff = 0.7)

high_corr

# Remove highly correlated variables
cor_site_values_filter <- cor_site_values[, -high_corr]
cor_site_values_filter

colnames(cor_site_values_filter)

metafilt2 <- metafilt %>%
  select(any_of(colnames(cor_site_values_filter)))

head(metafilt2)

save(metafilt2, file="Urchinmetacorfilt.RData")