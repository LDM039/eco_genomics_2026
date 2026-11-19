##GO for all SNPs
library(gradientForest)
library(tidyverse)
library(gameofthrones)
library(stringr)
library(viridis) 
library(data.table)
library(purrr)
library(bootstrap)

setwd("/users/d/s/dsadler1/scratch/SeaUrchinEnvPop/AllProjects/gradientforest/biooracledata/")

load("/gpfs2/scratch/dsadler1/SeaUrchinEnvPop/AllProjects/gradientforest/GFrun10/GF_combined_sigout.RData")
load("/users/d/s/dsadler1/scratch/SeaUrchinEnvPop/AllProjects/gradientforest/biooracledata/pop_2050_126.RData")
load("pop_2050_370.RData")
load("pop_2050_585.RData")
load("pop_2100_126.RData")
load("pop_2100_370.RData")
load("pop_2100_585.RData")

meta2020<-read.csv("/gpfs1/home/d/s/dsadler1/scratch/SeaUrchinEnvPop/AllProjects/gradientforest/biooracleGF/indmetaall.csv", header = T)

colnames(meta2020)
rownames(meta2020)<-meta2020$id


pop_2100_585 %>% filter(time == "2090-01-01T00:00:00Z") -> pop_2100_585

pop_2100_585_filt<-pop_2100_585 %>% select(ph_min, o2_range, chl_max)
pop_2100_370_filt<-pop_2100_370 %>% select(ph_min, o2_range, chl_max)
pop_2100_126_filt<-pop_2100_126 %>% select(ph_min, o2_range, chl_max)
pop_2050_126_filt<-pop_2050_126 %>% select(ph_min, o2_range, chl_max)
pop_2050_370_filt<-pop_2050_370 %>% select(ph_min, o2_range, chl_max)
pop_2050_585_filt<-pop_2050_585 %>% select(ph_min, o2_range, chl_max)
metafilt2<-meta2020 %>% select(ph_min, o2_range, chl_max)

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


pop_2100_585_filt$POP <- NULL
pop_2100_370_filt$POP <- NULL
pop_2100_126_filt$POP <- NULL
pop_2050_126_filt$POP <- NULL
pop_2050_370_filt$POP <- NULL
pop_2050_585_filt$POP <- NULL


predOUT_present<- predict(GF_combined, metafilt2)
predOUT_present

predOUT_2090_585 <- predict(GF_combined, pop_2100_585_filt)
predOUT_2090_585
predOUT_2090_370 <- predict(GF_combined, pop_2100_370_filt)
predOUT_2090_370
predOUT_2090_126 <- predict(GF_combined, pop_2100_126_filt)
predOUT_2090_126
predOUT_2050_126 <- predict(GF_combined, pop_2050_126_filt)
predOUT_2050_126
predOUT_2050_370 <- predict(GF_combined, pop_2050_370_filt)
predOUT_2050_370
predOUT_2050_585 <- predict(GF_combined, pop_2050_585_filt)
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


## Calculate Euclidean genomic offset for each individual

for(i in names(offsets)){

  offsets[[i]]$genomic_offset <-
    sqrt(rowSums(offsets[[i]][grep("^diff_sq_", names(offsets[[i]]))]))
}

## Global z-score across ALL scenarios


all_offsets <- unlist(lapply(offsets, function(x) x$genomic_offset))

global_mean <- mean(all_offsets)
global_sd   <- sd(all_offsets)

for(i in names(offsets)){

  offsets[[i]]$genomic_offset_z <-
    (offsets[[i]]$genomic_offset - global_mean) / global_sd
}


## Common y-axis limits


all_z <- unlist(lapply(offsets, function(x) x$genomic_offset_z))
ylims <- range(all_z)


plot_df <- bind_rows(lapply(names(offsets), function(i){

  tmp <- offsets[[i]] %>%
    as.data.frame() %>%
    rownames_to_column("Location")

  pieces <- strsplit(i, "_")[[1]]

  tmp$Year <- pieces[1]
  tmp$Scenario <- paste0("SSP", pieces[2])

  tmp$Population <- str_extract(tmp$Location, "^[A-Z]+")

  tmp
}))

plot_df$Year <- factor(plot_df$Year,
                       levels=c("2050","2100"))

plot_df$Scenario <- factor(plot_df$Scenario,
                           levels=c("SSP126","SSP370","SSP585"))

plot_df$Population <- factor(plot_df$Population,
                             levels=c("SAN","LOM","TER","BOD","KIB","CAP","FOG"))

table(plot_df$Year, plot_df$Scenario)


# p1<-ggplot(plot_df,
#        aes(x=Scenario,
#            y=Population,
#            fill=genomic_offset_z))+
#     geom_tile(colour="white")+
#     facet_wrap(~Year)+
#     scale_fill_viridis_c(
#         option="C",
#         name="GO\n(z-score)"
#     )+
#     theme_classic(base_size=14)+
#     theme(axis.text.x = element_text(angle = 45, hjust = 1))

#   ggsave(
#     filename = paste0("GFplot_allout_sigenv_axis_heat_zscore.png"),
#     plot = p1,
#     width = 5,
#     height = 4,
#     dpi = 300
#   )


z_lim <- max(abs(plot_df$genomic_offset_z), na.rm = TRUE)

p1 <- ggplot(plot_df, aes(x = Scenario, y = Population, fill = genomic_offset_z)) +
  geom_tile(color = "white") +
  facet_wrap(~Year) +
  # scale_fill_gradientn(
  #   colours = c("#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"),
  #   values = scales::rescale(c(-z_lim, -1, 0, 1, z_lim)),
  #   name = "GO (z-score)"
  # ) +
  scale_fill_viridis(
      option = "plasma",
      na.value = "transparent",
      name = "GO (z-score)"
    ) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  filename = "GFplot_allout_sigenv_axis_heat_zscore_allcol.png",
  plot = p1,
  width = 5,
  height = 4,
  dpi = 300
)


## Put all projections into a named list


offsets <- list(
  "2050_585" = df_diff_squared_2050_585,
  "2050_370" = df_diff_squared_2050_370,
  "2050_126" = df_diff_squared_2050_126,
  "2100_585" = df_diff_squared_2100_585,
  "2100_370" = df_diff_squared_2100_370,
  "2100_126" = df_diff_squared_2100_126
)


## Compute genomic offset + per-scenario z-score


offsets <- imap(offsets, function(df, nm) {

  df <- as.data.frame(df)

  # Euclidean genomic offset
  diff_cols <- grep("^diff_sq_", names(df), value = TRUE)

  df$genomic_offset <- sqrt(rowSums(df[, diff_cols, drop = FALSE]))

  # per-scenario z-score
  df$genomic_offset_z <- scale(df$genomic_offset)[,1]

  df
})


## Combine into plotting dataframe


plot_df <- imap_dfr(offsets, function(df, nm) {

  tmp <- df %>%
    rownames_to_column("Location")

  pieces <- strsplit(nm, "_")[[1]]

  tmp %>%
    mutate(
      Year = pieces[1],
      Scenario = paste0("SSP", pieces[2]),
      Population = str_extract(Location, "^[A-Z]+")
    )
})


## Factor ordering

plot_df <- plot_df %>%
  mutate(
    Year = factor(Year, levels = c("2050", "2100")),
    Scenario = factor(Scenario, levels = c("SSP126", "SSP370", "SSP585")),
    Population = factor(Population,
                         levels = c("SAN","LOM","TER","BOD","KIB","CAP","FOG"))
  )

## Better colour scaling (manual breaks around z-scores)

z_lim <- max(abs(plot_df$genomic_offset_z), na.rm = TRUE)

p1 <- ggplot(plot_df, aes(x = Scenario, y = Population, fill = genomic_offset_z)) +
  geom_tile(color = "white") +
  facet_wrap(~Year) +

  # scale_fill_gradientn(
  #   colours = c("#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"),
  #   values = scales::rescale(c(-z_lim, -1, 0, 1, z_lim)),
  #   name = "GO (z-score)"
  # ) +
  scale_fill_viridis(
      option = "plasma",
      na.value = "transparent",
      name = "GO (z-score)"
    ) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  filename = "GFplot_allout_sigenv_axis_heat_zscore_byScenariocol.png",
  plot = p1,
  width = 5,
  height = 4,
  dpi = 300
)
