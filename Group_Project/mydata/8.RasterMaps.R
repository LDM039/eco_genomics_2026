library(gradientForest)
library(tidyverse)
##need to module load gdal (interpreter for raster data)
library(data.table)
library(caret)
library(viridis)
library(ggnewscale)
library(ggsci)
library(rnaturalearth)
library(sf)
library(raster)
library(gameofthrones)
library(patchwork)


setwd("/gpfs1/home/d/s/dsadler1/scratch/SeaUrchinEnvPop/AllProjects/gradientforest/biooracledata")

present<-read.csv("/gpfs1/home/d/s/dsadler1/scratch/SeaUrchinEnvPop/AllProjects/gradientforest/biooracleGF/indmetaall.csv", header = T)

present_filt<-present %>%
  dplyr::select(thetao_max, thetao_min, thetao_range, thetao_mean,
          chl_max, chl_min, chl_mean, chl_range,
          o2_min, o2_range, o2_mean,
          ph_min, ph_mean, ph_range,
          so_max, so_min, so_mean, so_range)

cor_site_values<-cor(present_filt, method = "pearson")
cor_site_values


high_corr <- findCorrelation(cor_site_values, cutoff = 0.7)
cor_site_values_filter <- cor_site_values[, -high_corr]
cor_site_values_filter




envtif <- list.files(pattern = "biooracle_.*_raster.tif")
envtif <- envtif[!grepl("2050", envtif, ignore.case = TRUE)]
envtif <- envtif[!grepl("2100", envtif, ignore.case = TRUE)]
envtif

dir = "/gpfs2/scratch/dsadler1/SeaUrchinEnvPop/AllProjects/gradientforest/ALLDATA"

envtif_126_2100 <- list.files(dir, pattern = "fut126.*raster.tif")
envtif_126_2100 <- envtif_126_2100[!grepl("2050", envtif_126_2100, ignore.case = TRUE)]
envtif_126_2100

envtif_370_2100 <- list.files(dir, pattern = "fut370.*raster.tif")
envtif_370_2100 <- envtif_370_2100[!grepl("2050", envtif_370_2100, ignore.case = TRUE)]
envtif_370_2100

envtif_585_2100 <- list.files(dir, pattern = "fut585.*raster.tif")
envtif_585_2100 <- envtif_585_2100[!grepl("2050", envtif_585_2100, ignore.case = TRUE)]
envtif_585_2100


envtif_126_2050 <- list.files(dir, pattern = "fut126_2050.*raster.tif")
envtif_126_2050
envtif_370_2050 <- list.files(dir, pattern = "fut370_2050.*raster.tif")
envtif_370_2050
envtif_585_2050 <- list.files(dir, pattern = "fut585_2050.*raster.tif")
envtif_585_2050



env_stack <- stack(envtif)
env_stack_370_2100 <- stack(envtif_370_2100)
env_stack_585_2100 <- stack(envtif_585_2100)
env_stack_126_2100 <- stack(envtif_126_2100)
env_stack_370_2050 <- stack(envtif_370_2050)
env_stack_585_2050 <- stack(envtif_585_2050)
env_stack_126_2050 <- stack(envtif_126_2050)


names(env_stack) <- sub("biooracle_2020_present(.*)_raster.tif", "\\1", envtif)
names(env_stack_370_2100) <- sub("fut370_(.*)_raster.tif", "\\1", envtif_370_2100)
names(env_stack_585_2100) <- sub("fut585_(.*)_raster.tif", "\\1", envtif_585_2100)
names(env_stack_126_2100) <- sub("fut126_(.*)_raster.tif", "\\1", envtif_126_2100)
names(env_stack_370_2050) <- sub("fut370_2050_(.*)_raster.tif", "\\1", envtif_370_2050)
names(env_stack_585_2050) <- sub("fut585_2050_(.*)_raster.tif", "\\1", envtif_585_2050)
names(env_stack_126_2050) <- sub("fut126_2050_(.*)_raster.tif", "\\1", envtif_126_2050)

names(env_stack)
names(env_stack_126_2100) 
names(env_stack_370_2100)
names(env_stack_585_2100)
names(env_stack_126_2050) 
names(env_stack_370_2050) 
names(env_stack_585_2050)


# env_stacksub <- env_stack[[
#   c("chl_max", "chl_mean", "chl_range", "thetao_min")
# ]]

env_stacksub <- env_stack[[
  c("chl_max", "ph_min", "o2_range")
]]
env_stacksub_370_2100 <- env_stack_370_2100[[
  c("chl_max", "ph_min", "o2_range")
]]
env_stacksub_585_2100 <- env_stack_585_2100[[
  c("chl_max", "ph_min", "o2_range")
]]
env_stack_126_2100sub <- env_stack_126_2100[[
  c("chl_max", "ph_min", "o2_range")
]]

env_stacksub_370_2050 <- env_stack_370_2050[[
  c("chl_max", "ph_min", "o2_range")
]]
env_stacksub_585_2050 <- env_stack_585_2050[[
  c("chl_max", "ph_min", "o2_range")
]]
env_stack_126_2050sub <- env_stack_126_2050[[
  c("chl_max", "ph_min", "o2_range")
]]


# env_stack_126_2100sub_trim <- crop(env_stack_126_2100sub, env_stacksub)
# env_stack_126_2100sub_trim
# env_stack_370_2100sub_trim <- crop(env_stacksub_370_2100, env_stacksub)
# env_stack_370_2100sub_trim
# env_stack_585_2100sub_trim <- crop(env_stacksub_585_2100, env_stacksub)
# env_stack_585_2100sub_trim

pcaToRaster <- function(snpPreds, rast, mapCells){
  require(raster)
  
  pca <- prcomp(snpPreds, center=TRUE, scale.=FALSE)
  
  ##assigns to colors, edit as needed to maximize color contrast, etc.
  a1 <- pca$x[,1]; a2 <- pca$x[,2]; a3 <- pca$x[,3]
  r <- a1+a2; g <- -a2; b <- a3+a2-a1
  
  ##scales colors
  scalR <- (r-min(r))/(max(r)-min(r))*255
  scalG <- (g-min(g))/(max(g)-min(g))*255
  scalB <- (b-min(b))/(max(b)-min(b))*255
  
  ##assigns color to raster
  rast1 <- rast2 <- rast3 <- rast
  rast1[mapCells] <- scalR
  rast2[mapCells] <- scalG
  rast3[mapCells] <- scalB
  ##stacks color rasters
  outRast <- stack(rast1, rast2, rast3)
  return(outRast)
}

RGBdiffMap <- function(predMap1, predMap2, rast, mapCells){
  require(vegan)
  PCA1 <- prcomp(predMap1, center=TRUE, scale.=FALSE)
  PCA2 <- prcomp(predMap2, center=TRUE, scale.=FALSE)
  diffProcrust <- procrustes(PCA1, PCA2, scale=TRUE, symmetrical=FALSE)
  residMap <- residuals(diffProcrust)
  rast[mapCells] <- residMap
  return(list(max(residMap), rast))
}


env_df <- as.data.frame(env_stacksub, xy = TRUE, cell = TRUE)
env_df$cell <- cellFromXY(env_stacksub, env_df[, c("x", "y")])
env_df <- env_df %>% dplyr::select(cell, everything())


env_df_126_2100 <- as.data.frame(env_stack_126_2100sub, xy = TRUE, cell = TRUE)
env_df_126_2100$cell <- cellFromXY(env_stack_126_2100sub, env_df_126_2100[, c("x", "y")])
env_df_126_2100 <- env_df_126_2100 %>% dplyr::select(cell, everything())


env_df_370_2100 <- as.data.frame(env_stacksub_370_2100, xy = TRUE, cell = TRUE)
env_df_370_2100$cell <- cellFromXY(env_stacksub_370_2100, env_df_370_2100[, c("x", "y")])
env_df_370_2100 <- env_df_370_2100 %>% dplyr::select(cell, everything())


env_df_585_2100 <- as.data.frame(env_stacksub_585_2100, xy = TRUE, cell = TRUE)
env_df_585_2100$cell <- cellFromXY(env_stacksub_585_2100, env_df_585_2100[, c("x", "y")])
env_df_585_2100 <- env_df_585_2100 %>% dplyr::select(cell, everything())



env_df_126_2050 <- as.data.frame(env_stack_126_2050sub, xy = TRUE, cell = TRUE)
env_df_126_2050$cell <- cellFromXY(env_stack_126_2050sub, env_df_126_2050[, c("x", "y")])
env_df_126_2050 <- env_df_126_2050 %>% dplyr::select(cell, everything())

env_df_370_2050 <- as.data.frame(env_stacksub_370_2050, xy = TRUE, cell = TRUE)
env_df_370_2050$cell <- cellFromXY(env_stacksub_370_2050, env_df_370_2050[, c("x", "y")])
env_df_370_2050 <- env_df_370_2050 %>% dplyr::select(cell, everything())

env_df_585_2050 <- as.data.frame(env_stacksub_585_2050, xy = TRUE, cell = TRUE)
env_df_585_2050$cell <- cellFromXY(env_stacksub_585_2050, env_df_585_2050[, c("x", "y")])
env_df_585_2050 <- env_df_585_2050 %>% dplyr::select(cell, everything())

# env_dfsub<-env_df %>% 
#   dplyr::select("thetao_max", "chl_range", "ph_mean", "so_max", "so_mean")
env_df <- na.omit(env_df)
env_df_126_2100 <- na.omit(env_df_126_2100)
env_df_370_2100 <- na.omit(env_df_370_2100)
env_df_585_2100 <- na.omit(env_df_585_2100)

env_df_126_2050 <- na.omit(env_df_126_2050)
env_df_370_2050 <- na.omit(env_df_370_2050)
env_df_585_2050 <- na.omit(env_df_585_2050)




cat("present rows:    ", nrow(env_df), "\n")
cat("370_2100 rows:   ", nrow(env_df_370_2100), "\n")
cat("370_2050 rows:   ", nrow(env_df_370_2050), "\n")


load("/users/d/s/dsadler1/scratch/SeaUrchinEnvPop/GDS/gradientforest/biooracledata/GF_all.RData")
load("/gpfs2/scratch/dsadler1/SeaUrchinEnvPop/AllProjects/gradientforest/GFrun10/GF_combined_sigout.RData")


env_dfnocell<-env_df[, -c(1:3)]
env_df_126_2100nocell<-env_df_126_2100[, -c(1:3)]
env_df_370_2100nocell<-env_df_370_2100[, -c(1:3)]
env_df_585_2100nocell<-env_df_585_2100[, -c(1:3)]

env_df_126_2050nocell<-env_df_126_2050[, -c(1:3)]
env_df_370_2050nocell<-env_df_370_2050[, -c(1:3)]
env_df_585_2050nocell<-env_df_585_2050[, -c(1:3)]

predRefind <- predict(GF_combined, env_dfnocell) # remove cell column before transforming
predRefind126_2100 <- predict(GF_combined, env_df_126_2100nocell) # remove cell column before transforming
predRefind370_2100 <- predict(GF_combined, env_df_370_2100nocell) # remove cell column before transforming
predRefind585_2100 <- predict(GF_combined, env_df_585_2100nocell) # 

predRefind126_2050 <- predict(GF_combined, env_df_126_2050nocell) # remove cell column before transforming
predRefind370_2050 <- predict(GF_combined, env_df_370_2050nocell) # remove cell column before transforming
predRefind585_2050 <- predict(GF_combined, env_df_585_2050nocell) # 



latitude_range <- c(25, 50)
longitude_range <- c(-128, -112)

study_extent <- extent(longitude_range[1], longitude_range[2], latitude_range[1], latitude_range[2])

raster_resolution <- 0.05

study_raster <- raster(study_extent, res = raster_resolution)

crs(study_raster) <- CRS("+proj=longlat +datum=WGS84")
values(study_raster) <- NA

pdf("mapstudyraster.pdf", width = 8, height = 6)
plot(study_raster, main = "Raster Template for California and Oregon")
dev.off()

refRGBmap <- pcaToRaster(predRefind, study_raster, env_df$cell)
plotRGB(refRGBmap)
writeRaster(refRGBmap, "refSNPs_map.tif", format="GTiff", overwrite=TRUE)
dev.off()

study_raster2<-study_raster
study_raster3<-study_raster

genOffset585_2100 <- sqrt((predRefind585_2100[,1]-predRefind[,1])^2+(predRefind585_2100[,2]-predRefind[,2])^2
                     +(predRefind585_2100[,3]-predRefind[,3])^2
                     )
genOffset370_2100 <- sqrt((predRefind370_2100[,1]-predRefind[,1])^2+(predRefind370_2100[,2]-predRefind[,2])^2
                          +(predRefind370_2100[,3]-predRefind[,3])^2
                          )
genOffset126_2100 <- sqrt((predRefind126_2100[,1]-predRefind[,1])^2+(predRefind126_2100[,2]-predRefind[,2])^2
                          +(predRefind126_2100[,3]-predRefind[,3])^2
                         )


genOffset585_2050 <- sqrt((predRefind585_2050[,1]-predRefind[,1])^2+(predRefind585_2050[,2]-predRefind[,2])^2
                          +(predRefind585_2050[,3]-predRefind[,3])^2
                           )
genOffset370_2050 <- sqrt((predRefind370_2050[,1]-predRefind[,1])^2+(predRefind370_2050[,2]-predRefind[,2])^2
                          +(predRefind370_2050[,3]-predRefind[,3])^2
                          )
genOffset126_2050 <- sqrt((predRefind126_2050[,1]-predRefind[,1])^2+(predRefind126_2050[,2]-predRefind[,2])^2
                          +(predRefind126_2050[,3]-predRefind[,3])^2
                         )

## Pool all pixel-level offsets across scenarios/years for a global z-score
all_offsets_raster <- c(
  genOffset585_2100, genOffset370_2100, genOffset126_2100,
  genOffset585_2050, genOffset370_2050, genOffset126_2050
)
all_offsets_raster <- all_offsets_raster[is.finite(all_offsets_raster)]

global_mean_r <- mean(all_offsets_raster)
global_sd_r   <- sd(all_offsets_raster)

genOffset585_2100_z <- (genOffset585_2100 - global_mean_r) / global_sd_r
genOffset370_2100_z <- (genOffset370_2100 - global_mean_r) / global_sd_r
genOffset126_2100_z <- (genOffset126_2100 - global_mean_r) / global_sd_r
genOffset585_2050_z <- (genOffset585_2050 - global_mean_r) / global_sd_r
genOffset370_2050_z <- (genOffset370_2050 - global_mean_r) / global_sd_r
genOffset126_2050_z <- (genOffset126_2050 - global_mean_r) / global_sd_r

###none pooled
z_score <- function(x) {
  x <- x
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

genOffset585_2100_z <- z_score(genOffset585_2100)
genOffset370_2100_z <- z_score(genOffset370_2100)
genOffset126_2100_z <- z_score(genOffset126_2100)
genOffset585_2050_z <- z_score(genOffset585_2050)
genOffset370_2050_z <- z_score(genOffset370_2050)
genOffset126_2050_z <- z_score(genOffset126_2050)


env_df_585_2100nocell$cell<-env_df_585_2100$cell
env_df_370_2100nocell$cell<-env_df_370_2100$cell
env_df_126_2100nocell$cell<-env_df_126_2100$cell

env_df_585_2050nocell$cell<-env_df_585_2050$cell
env_df_370_2050nocell$cell<-env_df_370_2050$cell
env_df_126_2050nocell$cell<-env_df_126_2050$cell

study_raster[env_df_585_2100nocell$cell]  <- genOffset585_2100_z
study_raster2[env_df_370_2100nocell$cell] <- genOffset370_2100_z
study_raster3[env_df_126_2100nocell$cell] <- genOffset126_2100_z
mask_df585 <- as.data.frame(rasterToPoints(study_raster))
mask_df370 <- as.data.frame(rasterToPoints(study_raster2))
mask_df126 <- as.data.frame(rasterToPoints(study_raster3))



study_raster[env_df_585_2050nocell$cell]  <- genOffset585_2050_z
study_raster2[env_df_370_2050nocell$cell] <- genOffset370_2050_z
study_raster3[env_df_126_2050nocell$cell] <- genOffset126_2050_z
mask_df585_2050 <- as.data.frame(rasterToPoints(study_raster))
mask_df370_2050 <- as.data.frame(rasterToPoints(study_raster2))
mask_df126_2050 <- as.data.frame(rasterToPoints(study_raster3))


study_raster[env_df_585_2100nocell$cell] <- genOffset585_2100
study_raster2[env_df_370_2100nocell$cell] <- genOffset370_2100
study_raster3[env_df_126_2100nocell$cell] <- genOffset126_2100
mask_df585 <- as.data.frame(rasterToPoints(study_raster))
mask_df370 <- as.data.frame(rasterToPoints(study_raster2))
mask_df126 <- as.data.frame(rasterToPoints(study_raster3))

study_raster[env_df_585_2050nocell$cell] <- genOffset585_2050
study_raster2[env_df_370_2050nocell$cell] <- genOffset370_2050
study_raster3[env_df_126_2050nocell$cell] <- genOffset126_2050
mask_df585_2050 <- as.data.frame(rasterToPoints(study_raster))
mask_df370_2050 <- as.data.frame(rasterToPoints(study_raster2))
mask_df126_2050 <- as.data.frame(rasterToPoints(study_raster3))

pdf("map.pdf", width = 8, height = 6)
plot(study_raster)
plot(diffGI5[[2]])
plot(diffGI5[[2]])
dev.off()

pdf("mask.pdf", width = 8, height = 6)
plot(mask)
dev.off()







save(mask_df585, file ="mask_df585.RData")
save(mask_df370, file ="mask_df370.RData")
save(mask_df126, file ="mask_df126.RData")

save(mask_df585_2050, file ="mask_df585_2050.RData")
save(mask_df370_2050, file ="mask_df370_2050.RData")
save(mask_df126_2050, file ="mask_df126_2050.RData")

load("/gpfs2/scratch/dsadler1/SeaUrchinEnvPop/GDS/gradientforest/biooracledata/rasterfiles/mask_df585.RData")
load("/gpfs2/scratch/dsadler1/SeaUrchinEnvPop/GDS/gradientforest/biooracledata/rasterfiles/mask_df370.RData")
load("/gpfs2/scratch/dsadler1/SeaUrchinEnvPop/GDS/gradientforest/biooracledata/rasterfiles/mask_df126.RData")

colnames(mask_df585) <- c("Longitude", "Latitude", "GenOffset")
colnames(mask_df370) <- c("Longitude", "Latitude", "GenOffset")
colnames(mask_df126) <- c("Longitude", "Latitude", "GenOffset")

colnames(mask_df585_2050) <- c("Longitude", "Latitude", "GenOffset")
colnames(mask_df370_2050) <- c("Longitude", "Latitude", "GenOffset")
colnames(mask_df126_2050) <- c("Longitude", "Latitude", "GenOffset")

colnames(mask_df585) <- c("Longitude", "Latitude", "GenOffset_z")
colnames(mask_df370) <- c("Longitude", "Latitude", "GenOffset_z")
colnames(mask_df126) <- c("Longitude", "Latitude", "GenOffset_z")

colnames(mask_df585_2050) <- c("Longitude", "Latitude", "GenOffset_z")
colnames(mask_df370_2050) <- c("Longitude", "Latitude", "GenOffset_z")
colnames(mask_df126_2050) <- c("Longitude", "Latitude", "GenOffset_z")



z_lim <- max(abs(c(mask_df585$GenOffset_z, mask_df370$GenOffset_z, mask_df126$GenOffset_z,
                    mask_df585_2050$GenOffset_z, mask_df370_2050$GenOffset_z, mask_df126_2050$GenOffset_z)),
             na.rm = TRUE)

# Combine all GenOffset values
all_offsets <- c(
  mask_df585$GenOffset,
  mask_df370$GenOffset,
  mask_df126$GenOffset,
  mask_df585_2050$GenOffset,
  mask_df370_2050$GenOffset,
  mask_df126_2050$GenOffset
)

all_offsets <- c(
  mask_df585$GenOffset_z,
  mask_df370$GenOffset_z,
  mask_df126$GenOffset_z,
  mask_df585_2050$GenOffset_z,
  mask_df370_2050$GenOffset_z,
  mask_df126_2050$GenOffset_z
)


# Remove NA
all_offsets <- all_offsets[!is.na(all_offsets)]

global_min <- min(all_offsets)
global_max <- max(all_offsets)

global_min
global_max


sites <- data.frame(
  Longitude = c(-124.075, -124.575, -123.825, -122.075, -120.625, -117.275, -123.075),
  Latitude  = c(44.875, 42.825, 39.625, 36.925, 34.725, 32.675, 38.275),
  Site      = c("FOG", "CAP", "KIB", "TER", "LOM", "SAN", "BOD")
)

# Set correct order
sites$Site <- factor(
  sites$Site,
  levels = c("FOG","CAP","KIB","BOD","TER","LOM","SAN")
)
limits = c(global_min, global_max)


plot_offset <- function(df, title_text) {
  ggplot(df, aes(x = Longitude, y = Latitude, fill = GenOffset)) +
    
    # Raster layer
    geom_raster() +
    
    # Genomic offset scale (continuous magma)
    scale_fill_viridis(
      option = "plasma",
      #limits = c(global_min, global_max),
      na.value = "transparent",
      name = "Genomic Offset"
    ) +
    #  scale_fill_viridis(
    #   option = "plasma",
    #   #limits = c(-z_lim, z_lim),
    #   na.value = "transparent",
    #   name = "GO (z-score)"
    # ) +
    # scale_fill_gradientn(
    #   colours = c("#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"),
    #   limits = c(-z_lim, z_lim),
    #   na.value = "transparent",
    #   name = "GO (z-score)"
    # ) +
    # Reset fill scale
    new_scale_fill() +
    
    # Study site points
    geom_point(data = sites,
               aes(x = Longitude, y = Latitude, fill = factor(Site,
                             levels = c("FOG","CAP","KIB","BOD","TER","LOM","SAN"))),
               inherit.aes = FALSE,
               shape = 21,
               color = "black",
               size = 4,
               stroke = 0.8) +
    geom_label(data = sites,
               aes(x = Longitude, y = Latitude, label = Site),
               inherit.aes = FALSE,
               vjust = 0.5,
               hjust = -0.2,
               color = "black",
               size = 4,
               face="bold") +
    scale_fill_got_d(option = "Tully", direction = 1, guide = "none") +
    
    theme_minimal() +
    coord_fixed() +
    labs(x = "Longitude", y = "Latitude") +
    ggtitle(title_text) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 14, face = "bold", colour = "black"),
       legend.position.inside = c(0.8, 0.8),
       legend.justification = c(1, 1),
       legend.background = element_rect(fill = alpha("white", 0), color = NA),
       legend.title = element_text(face = "bold"),
       legend.text = element_text(size = 13),
       panel.grid.major = element_line(color = "grey70", size = 0.1),
       panel.grid.minor = element_line(color = "grey90", size = 0.2))
      # legend.position = "none"))
}


p585_2100 <- plot_offset(mask_df585, "SSP585 (2100)")
p370_2100 <- plot_offset(mask_df370, "SSP370 (2100)")
p126_2100 <- plot_offset(mask_df126, "SSP126 (2100)")
p585_2050 <- plot_offset(mask_df585_2050, "SSP585 (2050)")
p370_2050 <- plot_offset(mask_df370_2050, "SSP370 (2050)")
p126_2050 <- plot_offset(mask_df126_2050, "SSP126 (2050)")

ggsave(p585_2100, file ="p585_2100free.png")
ggsave(p370_2100, file ="p370_2100free.png")
ggsave(p126_2100, file ="p126_2100free.png")
ggsave(p585_2050, file ="p585_2050free.png")
ggsave(p370_2050, file ="p370_2050free.png")
ggsave(p126_2050, file ="p126_2050free.png")


combined_plot <- (p126_2050 + p370_2050 + p585_2050) /
  (p126_2100 + p370_2100 + p585_2100)

# Save the combined plot
ggsave("combined_offset_plotsfree.pdf", combined_plot,
       width = 18, height = 10, dpi = 500)




###


# p1<-ggplot(mask_df585, aes(x = Longitude, y = Latitude, fill = GenOffset)) +
#   geom_raster() +
#   scale_fill_viridis(option = "magma", na.value = "transparent", name = "Genomic Offset") + 
#   theme_minimal() +
#   coord_fixed() +  # Keeps aspect ratio
#   labs(title = "Genomic Offset Map", 
#        x = "Longitude", 
#        y = "Latitude") +
#   theme(
#     plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
#     axis.title = element_text(size = 12),
#     axis.text = element_text(size = 10)
#   )+
#   ggtitle("SSP585 (2100)")

# p2<-ggplot(mask_df370, aes(x = Longitude, y = Latitude, fill = GenOffset)) +
#   geom_raster() +
#   scale_fill_viridis(option = "magma", na.value = "transparent", name = "Genomic Offset") + 
#   theme_minimal() +
#   coord_fixed() +  # Keeps aspect ratio
#   labs(title = "Genomic Offset Map", 
#        x = "Longitude", 
#        y = "Latitude") +
#   theme(
#     plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
#     axis.title = element_text(size = 12),
#     axis.text = element_text(size = 10)
#   )+
#   ggtitle("SSP370 (2100)")

# p3<-ggplot(mask_df126, aes(x = Longitude, y = Latitude, fill = GenOffset)) +
#   geom_raster() +
#   scale_fill_viridis(option = "magma", na.value = "transparent", name = "Genomic Offset") + 
#   theme_minimal() +
#   coord_fixed() +  # Keeps aspect ratio
#   labs(title = "Genomic Offset Map", 
#        x = "Longitude", 
#        y = "Latitude") +
#   theme(
#     plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
#     axis.title = element_text(size = 12),
#     axis.text = element_text(size = 10)
#   )+
#   ggtitle("SSP126 (2100)")



# ggsave(p1, file = "585_2100map.png")
# ggsave(p2, file = "370_2100map.png")
# ggsave(p3, file = "126_2100map.png")
