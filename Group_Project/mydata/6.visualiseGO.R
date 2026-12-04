##GO for all SNPs
library(gradientForest)
library(tidyverse)
library(gameofthrones)
library(stringr)
library(viridis) 
library(data.table)
library(purrr)
library(bootstrap)

loaded_metadata<-read.csv("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Urchin_Envdata/biooracleupdated.csv")
load("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Urchinmetacorfilt.RData")
load("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Urchin_GFarray/UrchinGF_combined_new.RData")
load("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Urchin_Envdata/pop_2050_126.RData")
load("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Urchin_Envdata/pop_2050_370.RData")
load("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Urchin_Envdata/pop_2050_585.RData")
load("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Urchin_Envdata/pop_2100_126.RData")
load("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Urchin_Envdata/pop_2100_370.RData")
load("/users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata/Urchin_Envdata/pop_2100_585.RData")
#ls() tells you what you loaded
#for hali 585 future data csv do pop_2100_585<-read.csv(allspp585data.csv)
meta2020 <- loaded_metadata

pop_2100_585 %>% filter(time == "2090-01-01T00:00:00Z") -> pop_2100_585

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

plots <- list()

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
      axis.text.x = element_text(colour = "black", size = 14,
                                 angle = 45,
                                 hjust = 1),
      axis.text.y = element_text(colour = "black",
                                 face = "bold",
                                 size = 15
                                 ),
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
    coord_flip()+
    ylim(0,0.01)

  plots[[i]] <- p

  ggsave(
    filename = paste0("GFplot_allout_sigenv_axis", i, ".png"),
    plot = p,
    width = 5,
    height = 4,
    dpi = 300
  )
}



### Env correlations
envdata <- list (
  "presentday" =   metafilt2,
  "2050_126" = pop_2050_126_filt,
  "2050_370" = pop_2050_370_filt,
  "2050_585" = pop_2050_585_filt,
  "2100_126" = pop_2100_126_filt,
  "2100_370" = pop_2100_370_filt,
  "2100_585" = pop_2100_585_filt)


cors <- lapply(names(offsets), function(scen){

  env_change <- rowSums(abs(envdata[[scen]] - envdata$presentday))

  genomic_offset <- rowSums(offsets[[scen]])

  data.frame(
    scenario = scen,
    cor = cor(env_change,
              genomic_offset,
              method = "pearson"),
    p = cor.test(env_change,
                 genomic_offset)$p.value
  )

})

cors <- do.call(rbind, cors)
cors



df <- map_dfr(names(offsets), function(scen){

  tibble(
    scenario = scen,
    env_change = rowSums(abs(envdata[[scen]] - envdata$presentday)),
    genomic_offset = rowSums(abs(offsets[[scen]]))
  )
})



p1<-ggplot(df, aes(env_change, genomic_offset)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE) +
  facet_wrap(~scenario, scales = "free") +
  theme_bw() +
  labs(
    x = "Environmental change",
    y = "Genomic offset"
  )

ggsave(p1, file = "envcors.png")


###Jacknife validation###

ids <- rownames(offsets[[1]])
pop <- str_extract(ids, "^[A-Z]+")

# statistic to jackknife
theta <- function(i, env_change, genomic_offset){
  cor(env_change[i], genomic_offset[i])
}

res <- lapply(names(offsets), function(scen){

  env_change <- rowSums(abs(envdata[[scen]] - envdata$presentday))
  genomic_offset <- rowSums(offsets[[scen]])

  jk <- jackknife(
    1:length(env_change),
    theta,
    env_change = env_change,
    genomic_offset = genomic_offset
  )

  data.frame(
    scenario = scen,
    cor = cor(env_change, genomic_offset),
    jack.se = jk$jack.se,
    jack.bias = jk$jack.bias
  )
})

do.call(rbind, res)
tests <- list(
  none = character(0),
  CAP = "CAP",
  FOG = "FOG",
  CAP_FOG = c("CAP","FOG")
)

influence <- lapply(names(offsets), function(scen){

  env_change <- rowSums(abs(envdata[[scen]] - envdata$presentday))
  genomic_offset <- rowSums(offsets[[scen]])

  do.call(rbind, lapply(names(tests), function(t){

    keep <- !pop %in% tests[[t]]

    data.frame(
      scenario = scen,
      removed = t,
      n = sum(keep),
      cor = cor(env_change[keep],
                genomic_offset[keep])
    )
  }))
})

influence <- do.call(rbind, influence)