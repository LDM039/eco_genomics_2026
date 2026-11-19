library(caret)
library(dplyr)

colnames(meta2020)
# [1] "time"         "latitude"     "longitude"    "thetao_max"   "thetao_min"  
# [6] "thetao_range" "thetao_mean"  "chl_max"      "chl_min"      "chl_range"   
# [11] "chl_mean"     "dfe_max"      "dfe_min"      "dfe_range"    "dfe_mean"    
# [16] "no3_max"      "no3_min"      "no3_range"    "no3_mean"     "o2_max"      
# [21] "o2_min"       "o2_range"     "o2_mean"      "ph_max"       "ph_min"      
# [26] "ph_range"     "ph_mean"      "phyc_max"     "phyc_min"     "phyc_range"  
# [31] "phyc_mean"    "po4_max"      "po4_min"      "po4_range"    "po4_mean"    
# [36] "si_max"       "si_min"       "si_range"     "si_mean"      "so_max"      
# [41] "so_min"       "so_range"     "so_mean"      "swd_max"      "swd_min"     
# [46] "swd_range"    "swd_mean"     "sws_max"      "sws_min"      "sws_range"   
# [51] "sws_mean"     "location_og"  "Loc"          "Country"     

allpresent<-allpresent %>% filter(time == "2010-01-01T00:00:00Z")
rownames(allpresent)<-allpresent$location

metafilt<-meta2020[, -c(1:3, 36:39, 44:54)]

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

save(metafilt2, file="metacorfilt.RData")