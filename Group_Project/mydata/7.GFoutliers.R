###GO for just outliers

library(gradientForest)
library(tidyverse)
library(stringr)
library(SeqArray)
library(data.table)
library(caret)
library(dplyr)
library(gameofthrones)
library(matrixStats)
library(ggthemes)

genofile.path <- "/gpfs1/home/d/s/dsadler1/scratch/SeaUrchinEnvPop/AllProjects/UrchinVCF/Urchin_all_filtered.gds"
genofile <- seqOpen(genofile.path)

subsetpath <-"/gpfs1/home/d/s/dsadler1/scratch/SeaUrchinEnvPop/AllProjects/BayPass/envvar/analysis/"

load(paste0(subsetpath, "xi3outliersAF.RData"))

snps.dt <- data.table(
  variant.id = seqGetData(genofile, "variant.id"),
  chr = seqGetData(genofile, "chromosome"),
  pos = seqGetData(genofile, "position")
)

outliers_with_AF %>% filter(log10(XtXst)> 0) -> highxtxout
outliers_with_AF %>% filter(log10(XtXst)< 0) -> lowxtxout

sig_snps_high <- snps.dt %>%
  semi_join(highxtxout, by = c("chr", "pos"))

sig_snps_low <- snps.dt %>%
  semi_join(lowxtxout, by = c("chr", "pos"))

dim(sig_snps_low)
dim(sig_snps_high)

##also for all outliers 
outliers_with_AF <- snps.dt %>%
  semi_join(outliers_with_AF, by = c("chr", "pos"))

seqSetFilter(genofile, variant.id = sig_snps_low$variant.id)
seqGetData(genofile, "genotype") -> genotypes_low

seqSetFilter(genofile, variant.id = sig_snps_high$variant.id)
seqGetData(genofile, "genotype") -> genotypes_high

seqSetFilter(genofile, variant.id = outliers_with_AF$variant.id)
seqGetData(genofile, "genotype") -> genotypes_all

seqGetData(genofile, "sample.id") -> sampsids_raw
gsub("/users/c/p/cpetak/WGS/BWA_out/", "", sampsids_raw) -> sampsids_f1
gsub("_200925_A00421_0244_AHKML5DSXY_", "_", sampsids_f1) -> sampsids_f2
gsub("_L002_R1_001.rmdup.bam", "", sampsids_f2) -> sampsids_f3
gsub("18170X", "", sampsids_f3) -> sampsids_clean

colnames(genotypes_low) = sampsids_clean
colnames(genotypes_high) = sampsids_clean
colnames(genotypes_all) = sampsids_clean


genotypes_low %>% colSums() %>%
  data.frame(genotype = .) %>%
  mutate(SampleId = row.names(.)) %>%
  separate(SampleId, into = c("id","numid","Sid"), sep = "_") ->
  genotypes_low_final
dim(genotypes_low_final)
save(genotypes_low_final, file="balancedgenotypeGO.RData")

genotypes_high %>% colSums() %>%
  data.frame(genotype = .) %>%
  mutate(SampleId = row.names(.)) %>%
  separate(SampleId, into = c("id","numid","Sid"), sep = "_") ->
  genotypes_high_final
dim(genotypes_high_final)
save(genotypes_high_final, file="posgenotypeGO.RData")

genotypes_all %>% colSums() %>%
  data.frame(genotype = .) %>%
  mutate(SampleId = row.names(.)) %>%
  separate(SampleId, into = c("id","numid","Sid"), sep = "_") ->
  genotypes_all_final
dim(genotypes_all_final)
save(genotypes_all_final, file="alloutgenotypeGO.RData")


###remove non SNP columns
genotypes_high_final_impute<-genotypes_high_final[1:119]

##impute missing data if there are any
genotypes_high_final_impute <- apply(genotypes_high_final_impute, 2, function(x) {
  x[is.na(x)] <- mean(x, na.rm = TRUE)
  return(x)
})
genotypes_high_final_impute <- as.data.frame(genotypes_high_final_impute)

genotypes_low_final_impute<-genotypes_low_final[1:487]

genotypes_low_final_impute <- apply(genotypes_low_final_impute, 2, function(x) {
  x[is.na(x)] <- mean(x, na.rm = TRUE)
  return(x)
})
genotypes_low_final_impute <- as.data.frame(genotypes_low_final_impute)


genotypes_all_final_impute<-genotypes_all_final[1:606]

genotypes_all_final_impute <- apply(genotypes_all_final_impute, 2, function(x) {
  x[is.na(x)] <- mean(x, na.rm = TRUE)
  return(x)
})

genotypes_all_final_impute <- as.data.frame(genotypes_all_final_impute)







meta2020<-read.csv("/gpfs1/home/d/s/dsadler1/scratch/SeaUrchinEnvPop/AllProjects/gradientforest/biooracleGF/indmetaall.csv", header = T)

colnames(meta2020)
rownames(meta2020)<-meta2020$id

##remove non env col
metafilt<-meta2020[,-1]
str(metafilt)

cor_site_values<-cor(metafilt, method = "pearson")
cor_site_values

# Identify highly correlated pairs (e.g., correlation > 0.7 or higher)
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
load("/users/d/s/dsadler1/scratch/SeaUrchinEnvPop/AllProjects/gradientforest/biooracledata/metacorfilt.RData")

maxLevel <- log2(0.368*nrow(metafilt2)/2)
maxLevel

GF_bal <- gradientForest(cbind(metafilt2, genotypes_low_final_impute), predictor.vars=colnames(metafilt2),
                                        response.vars=colnames(genotypes_low_final_impute), ntree=5000, 
                                        maxLevel=maxLevel, trace=T, corr.threshold=0.5)
GF_bal ## will not work for balanced outliers (no R2 generated)

GF_pos <- gradientForest(cbind(metafilt2, genotypes_high_final_impute), predictor.vars=colnames(metafilt2),
                                        response.vars=colnames(genotypes_high_final_impute), ntree=5000, 
                                        maxLevel=maxLevel, trace=T, corr.threshold=0.5)
GF_pos

GF_all <- gradientForest(cbind(metafilt2, genotypes_all_final_impute), predictor.vars=colnames(metafilt2),
                                        response.vars=colnames(genotypes_all_final_impute), ntree=5000, 
                                        maxLevel=maxLevel, trace=T, corr.threshold=0.5)
GF_all

save(GF_pos, file = "GF_pos.RData")
save(GF_all, file = "GF_all_outsig.RData")

load("pop_2050_126.RData")
load("pop_2050_370.RData")
load("pop_2050_585.RData")
load("pop_2100_126.RData")
load("pop_2100_370.RData")
load("pop_2100_585.RData")



pop_2100_585_filt<-pop_2100_585 %>% select(thetao_min, chl_range, chl_mean, so_max)
pop_2100_370_filt<-pop_2100_370 %>% select(thetao_min, chl_range, chl_mean, so_max)
pop_2100_126_filt<-pop_2100_126 %>% select(thetao_min, chl_range, chl_mean, so_max)
pop_2050_126_filt<-pop_2050_126 %>% select(thetao_min, chl_range, chl_mean, so_max)
pop_2050_370_filt<-pop_2050_370 %>% select(thetao_min, chl_range, chl_mean, so_max)
pop_2050_585_filt<-pop_2050_585 %>% select(thetao_min, chl_range, chl_mean, so_max)

pop_2100_585_filt<-pop_2100_585 %>% select(ph_min, o2_range, chl_max)
pop_2100_370_filt<-pop_2100_370 %>% select(ph_min, o2_range, chl_max)
pop_2100_126_filt<-pop_2100_126 %>% select(ph_min, o2_range, chl_max)
pop_2050_126_filt<-pop_2050_126 %>% select(ph_min, o2_range, chl_max)
pop_2050_370_filt<-pop_2050_370 %>% select(ph_min, o2_range, chl_max)
pop_2050_585_filt<-pop_2050_585 %>% select(ph_min, o2_range, chl_max)

accu_imp <- as.data.frame(GF_pos$overall.imp)
accu_imp

names(accu_imp)[1] <- "importance"
accu_imp <- tibble::rownames_to_column(accu_imp, "Variable")

accu_imp

GF_plot <- ggplot(data=accu_imp, aes(x=reorder(Variable, importance),y=(importance))) +geom_bar(stat="identity", colour="black", width=0.8)+
  theme_bw()+#scale_y_continuous(lim=c(0,15),expand = c(0, 0))+
  #Change number of colours to number of "Types" of environmental vairables -- if want to colour by type
  #scale_fill_brewer(palette="Set1")+
  scale_fill_manual(values=c("#005BFFFF","#FF0037FF"))+
  geom_hline(yintercept = 0)+
  coord_flip()+
  theme(panel.grid.major = element_blank(), legend.position=c(0.8,0.3),legend.key.size = unit(1, 'lines'),
        legend.title = element_blank(), panel.border = element_blank(),axis.ticks.y = element_blank(),
        legend.text = element_text(size = 12), axis.line.x = element_line(colour="black"), 
        panel.grid.minor = element_blank(),axis.text.x = element_text(size = 12),axis.text.y=element_text(size = 12),axis.title=element_text(size=14,color="black"),
        panel.background = element_blank())+ylab("Accuracy Importance")+ xlab("")
ggsave(GF_plot, file = "importanceplot.png")


pop_order <- c("SAN", "LOM", "TER", "BOD", "KIB", "CAP", "FOG")

# Add population names to env data
pop_2100_585_filt$POP <- pop_order
pop_2100_370_filt$POP <- pop_order
pop_2100_126_filt$POP <- pop_order
pop_2050_126_filt$POP <- pop_order
pop_2050_370_filt$POP <- pop_order
pop_2050_585_filt$POP <- pop_order

# Extract population from individual names
ind_pop <- sub("_.*", "", rownames(metafilt2))

# Match individuals to environmental data
pop_2100_585_filt <- pop_2100_585_filt[match(ind_pop, pop_2100_585_filt$POP), ]
pop_2100_370_filt <- pop_2100_370_filt[match(ind_pop, pop_2100_370_filt$POP), ]
pop_2100_126_filt <- pop_2100_126_filt[match(ind_pop, pop_2100_126_filt$POP), ]
pop_2050_126_filt <- pop_2050_126_filt[match(ind_pop, pop_2050_126_filt$POP), ]
pop_2050_370_filt <- pop_2050_370_filt[match(ind_pop, pop_2050_370_filt$POP), ]
pop_2050_585_filt <- pop_2050_585_filt[match(ind_pop, pop_2050_585_filt$POP), ]


# Set row names to individual names
rownames(pop_2100_585_filt) <- rownames(metafilt2)
rownames(pop_2100_370_filt) <- rownames(metafilt2)
rownames(pop_2100_126_filt) <- rownames(metafilt2)
rownames(pop_2050_126_filt) <- rownames(metafilt2)
rownames(pop_2050_370_filt) <- rownames(metafilt2)
rownames(pop_2050_585_filt) <- rownames(metafilt2)


# Remove POP column if desired
pop_2100_585_filt$POP <- NULL
pop_2100_370_filt$POP <- NULL
pop_2100_126_filt$POP <- NULL
pop_2050_126_filt$POP <- NULL
pop_2050_370_filt$POP <- NULL
pop_2050_585_filt$POP <- NULL


predOUT_present<- predict(GF_all, metafilt2)
predOUT_present

predOUT_2090_585 <- predict(GF_all, pop_2100_585_filt)
predOUT_2090_585
predOUT_2090_370 <- predict(GF_all, pop_2100_370_filt)
predOUT_2090_370
predOUT_2090_126 <- predict(GF_all, pop_2100_126_filt)
predOUT_2090_126
predOUT_2050_126 <- predict(GF_all, pop_2050_126_filt)
predOUT_2050_126
predOUT_2050_370 <- predict(GF_all, pop_2050_370_filt)
predOUT_2050_370
predOUT_2050_585 <- predict(GF_all, pop_2050_585_filt)
predOUT_2050_585


df_diff_squared_2100_585 <- data.frame(
  lapply(1:ncol(predOUT_2090_585), function(i) {
    (predOUT_2090_585[,i] - predOUT_present[,i])^2
  })
)
rownames(df_diff_squared_2100_585)<-rownames(metafilt2)

df_diff_squared_2100_370 <- data.frame(
  lapply(1:ncol(predOUT_2090_370), function(i) {
    (predOUT_2090_370[,i] - predOUT_present[,i])^2
  })
)
rownames(df_diff_squared_2100_370)<-rownames(metafilt2)

df_diff_squared_2100_126 <- data.frame(
  lapply(1:ncol(predOUT_2090_126), function(i) {
    (predOUT_2090_126[,i] - predOUT_present[,i])^2
  })
)
rownames(df_diff_squared_2100_126)<-rownames(metafilt2)

df_diff_squared_2050_126 <- data.frame(
  lapply(1:ncol(predOUT_2050_126), function(i) {
    (predOUT_2050_126[,i] - predOUT_present[,i])^2
  })
)
rownames(df_diff_squared_2050_126)<-rownames(metafilt2)

df_diff_squared_2050_370 <- data.frame(
  lapply(1:ncol(predOUT_2050_370), function(i) {
    (predOUT_2050_370[,i] - predOUT_present[,i])^2
  })
)
rownames(df_diff_squared_2050_370)<-rownames(metafilt2)

df_diff_squared_2050_585 <- data.frame(
  lapply(1:ncol(predOUT_2050_585), function(i) {
    (predOUT_2050_585[,i] - predOUT_present[,i])^2
  })
)
rownames(df_diff_squared_2050_585)<-rownames(metafilt2)

###check all is good
colnames(df_diff_squared_2050_585) <- paste0("diff_sq_", colnames(predOUT_2050_585))
df_diff_squared_2050_585

colnames(df_diff_squared_2050_370) <- paste0("diff_sq_", colnames(predOUT_2050_370))
df_diff_squared_2050_370

colnames(df_diff_squared_2050_126) <- paste0("diff_sq_", colnames(predOUT_2050_126))
df_diff_squared_2050_126

colnames(df_diff_squared_2100_585) <- paste0("diff_sq_", colnames(predOUT_2090_585))
df_diff_squared_2100_585

colnames(df_diff_squared_2100_370) <- paste0("diff_sq_", colnames(predOUT_2090_370))
df_diff_squared_2100_370

colnames(df_diff_squared_2100_126) <- paste0("diff_sq_", colnames(predOUT_2090_126))
df_diff_squared_2100_126


## Put all projections into a named list
offsets <- list(
  "2050_585" = df_diff_squared_2050_585,
  "2050_370" = df_diff_squared_2050_370,
  "2050_126" = df_diff_squared_2050_126,
  "2100_585" = df_diff_squared_2100_585,
  "2100_370" = df_diff_squared_2100_370,
  "2100_126" = df_diff_squared_2100_126
)

plots <- list()
lat<-pop_2100_585
save(lat, file = "lat.RData")
load("lat.RData") ##latitudes for ordering

for(i in names(offsets)){

  df <- offsets[[i]] %>%
    as.data.frame() %>%
    rownames_to_column("Location") %>%
    mutate(
      Population = str_extract(Location, "^[A-Z]+"),
      Population = factor(Population,
                          levels = c("SAN","LOM","TER","BOD","KIB","CAP","FOG")),
      latitude = lat$latitude,
      Location = fct_reorder(Location, latitude)
    )

  ## Sum all offset columns
  df$sum_all_columns <- rowSums(df[grep("^diff_sq_", names(df))])

  p <- ggplot(df,
              aes(x = Population,
                  y = sum_all_columns,
                  fill = Population)) +
    geom_col() +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text = element_text(colour = "black", size = 14),
      axis.text.y = element_text(colour = "black",
                                 face = "bold",
                                 size = 15),
      axis.title = element_text(face = "bold",
                                size = 15,
                                colour = "black"),
      axis.ticks = element_line(colour = "black"),
      axis.line = element_line(colour = "black"),
      legend.position = "none",
      plot.title = element_text(face = "bold",
                                size = 16)
    ) +
    labs(
      title = i,
      x = NULL,
      y = "Genomic offset"
    ) +
    scale_fill_got_d(option = "Tully", direction = -1) +
    coord_flip()

  plots[[i]] <- p

  ggsave(
    filename = paste0("GFplot_outliersig", i, ".png"),
    plot = p,
    width = 5,
    height = 4,
    dpi = 300
  )
}