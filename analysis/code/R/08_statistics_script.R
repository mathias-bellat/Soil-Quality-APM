####################################################################
# This script is for statistic after the APM models                #
#                                                                  #                                                   
# Author: Mathias Bellat                                           #
# Affiliation : Tubingen University                                #
# Creation date : 06/10/2025                                       #
# E-mail: mathias.bellat@uni-tuebingen.de                          #
####################################################################


# 0 Environment setup ##########################################################

# 0.1 Prepare environment ======================================================

# Folder check
getwd()

# Set folder direction
save_dir <- file.path(getwd(),"analysis/data/derived_data/04 - Statistics")
setwd(dir="analysis/data/")

# Clean up workspace
rm(list=setdiff(ls(), "save_dir"))

# 0.2 Install packages =========================================================

install.packages("pacman")        
#Install and load the "pacman" package (allow easier download of packages)
library(pacman)
pacman::p_load(viridis, ggplot2, kohonen, readr, sf, aweSOM, GGally, terra, dplyr, patchwork, cli, bestNormalize, 
               htmlwidgets, car)

# Only for Windows distro
# pacman::p_load(webshot2)

# 0.3 Show session infos =======================================================

sessionInfo()

# 01 Import and organise the data sets #########################################

# 1.1 Extract opposite map covariates ==========================================
periods <- c("EBA","MBA","LBA","IA")
cov <- st_read("./raw_data/shapefiles/Hex_grid.gpkg", layer = "Covariates")

# Replace the missing aspect value by 0
cov$Aspect[is.na(cov$Aspect)]  <- 0
cov <- na.omit(cov)

# Check if any missing value
sum(is.na(cov) == TRUE)
cov_opposite <- list()

for (era in periods) {
  opposite_sites <- read.csv(paste0("./derived_data/03 - APM/inputs/",era,"_opposite_presence.csv"), dec=",")
  opposite_sites <- st_as_sf(opposite_sites, coords = c("X", "Y"), crs = 32638) 
  opposite_sites_with_cov <- st_join(opposite_sites, cov)
  cov_name <- c(paste0("Temp_",era), paste0("Prec_",era), paste0("Palaeosol_",era) )
  df_cov <- st_drop_geometry(opposite_sites_with_cov)
  cov_opposite[[era]] <- df_cov[,c(2:19)]
  cov_era <-  df_cov[cov_name]
  colnames(cov_era) <- c("Temp", "Prec", "Palaeosol")
  cov_opposite[[era]] <- cbind(cov_opposite[[era]], cov_era)
  cov_opposite[[era]]$Oak_suitability <- as.factor(cov_opposite[[era]]$Oak_suitability)
  cov_opposite[[era]]$Geomorphology <- as.factor(cov_opposite[[era]]$Geomorphology)
  cov_opposite[[era]]$Geology <- as.factor(cov_opposite[[era]]$Geology)
  cov_opposite[[era]]$Geohydrology <- as.factor(cov_opposite[[era]]$Geohydrology)
  cov_opposite[[era]]$Palaeosol <- as.factor(cov_opposite[[era]]$Palaeosol)
  write_delim(cov_opposite[[era]], paste0("./derived_data/03 - APM/inputs/",era,"_opposite_presence_cov.csv"), delim = ";")
}

rm(list=setdiff(ls(), c("save_dir", "periods")))

# 1.2 Import previous processed data ===========================================

cov_sites <- list()
cov_opposite <- list()
cov_pa <- list()

for (era in periods) {
x_sites <- read.csv2(paste0("./derived_data/03 - APM/inputs/",era,"_sites_cov.csv"))
cov_sites[[era]] <- x_sites[,-c(1:2)]
cov_opposite[[era]] <- read.csv2(paste0("./derived_data/03 - APM/inputs/",era,"_opposite_presence_cov.csv"))
x_pa <- read.csv2(paste0("./derived_data/03 - APM/inputs/PA_cov_",era, ".csv"))
pa_selection <- read.table("./derived_data/03 - APM/models/PA_selection.txt")
x_pa <- x_pa[x_pa$pa == pa_selection[[era]],]
cov_pa[[era]] <- x_pa[,-c(1:2,24)]
}                     
                     
# 1.3 Organise the data ========================================================

# Create the covariates selections
colnames(cov_sites[[1]])
cov_selection <- colnames(cov_sites[[1]][, !colnames(cov_sites[[1]]) %in% c("DEM", "Soil_depth")])
names <- c("Distance to road", "Distance to water", cov_selection[3:12], "Iprod actual", "Iprod potential", "SQI", 
           "Oak sutability", "Past temperatures", "Past precipitations", "Palaeosol")

all_data <- list()
for (era in periods) {
 x <- cov_sites[[era]][, cov_selection, drop = FALSE]
 x$era <- era
 x$type <- "Site"
 y <- cov_opposite[[era]][, cov_selection, drop = FALSE]
 y$era <- era
 y$type <- "Non-site"
 z <- cov_pa[[era]][, cov_selection, drop = FALSE]
 z$era <- era
 z$type <- "PA"
 all_data <- rbind(all_data, x, y, z)
}

all_data$era <- as.factor(all_data$era)
all_data$type <- as.factor(all_data$type)
all_data <- na.omit(all_data)
all_data <- all_data %>%
  mutate(across(c(1:2,6:15,17:18), as.numeric))

# Names the discrete data
all_data$Geology <- factor(all_data$Geology, levels = c (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16), 
                           labels = c("Gercus", "Pilaspi", "Aqra", "Shiranish", "Fatha (undif.)", "Fatha (upper)", 
                                      "Mukdadiyah", "Injana", "Kolosh", "Khurmala", "Bai Hassan", 
                                      "Alluvial fan and plain", "Residual soil", "Slope deposit", "Terrace deposit", 
                                      "Kolosh black clastic"))


all_data$Geomorphology <- factor(all_data$Geomorphology, levels = c(1,3,4,5,6,7,8,10,12,13), 
                                 labels = c("Alluvial deposit", "Alluvial terrace", "Pediment", "Marl", "Sandstone",
                                            "Limestone", "Sandstone on badlands", "Conglomerate", "Anthropic", "River bed"))

all_data$Geohydrology <- factor(all_data$Geohydrology, levels = c(1,2,3,4,5),
                                labels = c("Discontinious productive aquifers", "Extensive and productive aquifers",
                                           "Discontinuous aquifers", "Limited ground water ressources", 
                                           "Limited ground water ressources\nand high salinity"))

all_data$Oak_suitability <- factor(all_data$Oak_suitability, levels = c(0,1,2,4),
                                   labels = c("Unsuitable", "Suitable", "Very suitable", "Extremly suitable"))

all_data$Palaeosol<- factor(all_data$Palaeosol, levels = c(2,3,5,7,10,13),
                              labels = c("Leptosol", "Regosol", "Fluvisol", "Kastanozem", "Cambisol", "Cambisol with \nminor vertisol"))

# Create category for the whole type
data_site <- all_data %>% filter(type == "Site")
data_all <- data_site %>% mutate(era = "All")
data_site <- bind_rows(data_site, data_all)
data_site$era <- factor(data_site$era, levels = c(periods, "All"))

data_opposite <- all_data %>% filter(type == "Non-site")
data_all <- data_opposite %>% mutate(era = "All")
data_opposite <- bind_rows(data_opposite, data_all)
data_opposite$era <- factor(data_opposite$era, levels = c(periods, "All"))

data_pa <- all_data %>% filter(type == "PA")
data_all <- data_pa %>% mutate(era = "All")
data_pa <- bind_rows(data_pa, data_all)
data_pa$era <- factor(data_pa$era, levels = c(periods, "All"))

# 1.4 Summary of the classes ===================================================
#Site
summary(data_site[data_site$era == "EBA",])
summary(data_site[data_site$era == "MBA",])
summary(data_site[data_site$era == "LBA",])
summary(data_site[data_site$era == "IA",])
summary(data_site[data_site$era == "All",])

# Non site
summary(data_opposite[data_opposite$era == "EBA",])
summary(data_opposite[data_opposite$era == "MBA",])
summary(data_opposite[data_opposite$era == "LBA",])
summary(data_opposite[data_opposite$era == "IA",])
summary(data_opposite[data_opposite$era == "All",])

# PA
summary(data_pa[data_pa$era == "EBA",])
summary(data_pa[data_pa$era == "MBA",])
summary(data_pa[data_pa$era == "LBA",])
summary(data_pa[data_pa$era == "IA",])
summary(data_pa[data_pa$era == "All",])

# 02 Plots of density ##########################################################

# 2.1 Continuous variables =====================================================

plot_list <- list()

# Topographic position index
p1 <- ggplot(data_site, aes(x = era, y = TPI, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$TPI), max(all_data$TPI))) +
  xlab("Sites") +
  ylab("TPI (index)") +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(data_opposite, aes(x = era, y = TPI, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$TPI), max(all_data$TPI))) +
  xlab("Non-sites") +
  ylab("TPI (index)") +
  theme_minimal() +
  theme(legend.position="none")

p3 <- ggplot(data_pa, aes(x = era, y = TPI, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$TPI), max(all_data$TPI))) +
  xlab("Pseudo-absences (Background)") +
  ylab("TPI (index)") +
  theme_minimal() +
  theme(legend.position="none")

final_plot <- (p1 / p2/ p3) + 
  plot_annotation(title = "Topographic position index",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["TPI"]] <- final_plot

ggsave(file.path(save_dir, "graphics/TPI_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/TPI_plot.pdf"), final_plot, width = 10, height = 9)

# Iprod potential
p1 <- ggplot(data_site, aes(x = era, y = Iprod_potential, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  xlab("Sites") +
  ylab("Iprod potential score") +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(data_opposite, aes(x = era, y = Iprod_potential, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  xlab("Non-sites") +
  ylab("Iprod potential score") +
  theme_minimal() +
  theme(legend.position="none")

p3 <- ggplot(data_pa, aes(x = era, y = Iprod_potential, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  xlab("Pseudo-absences (Background)") +
  ylab("Iprod potential score") +
  theme_minimal() +
  theme(legend.position="none")

final_plot <- (p1 / p2 / p3) + 
  plot_annotation(title = "Iprod potential",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["Iprod_potential"]] <- final_plot

ggsave(file.path(save_dir, "graphics/Iprod_potential_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/Iprod_potential_plot.pdf"), final_plot, width = 10, height = 9)


# Iprod actual
p1 <- ggplot(data_site, aes(x = era, y = Iprod_actual, color = era)) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  scale_color_viridis_d() +
  coord_cartesian(ylim = c(0, 1)) +
  xlab("Sites") +
  ylab("Iprod actual score") +
  theme_minimal() +
  theme(legend.position="none")

p2 <- ggplot(data_opposite, aes(x = era, y = Iprod_actual, color = era)) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  scale_color_viridis_d() +
  coord_cartesian(ylim = c(0, 1)) +
  xlab("Non-sites") +
  ylab("Iprod actual score") +
  theme_minimal() +
  theme(legend.position="none")

p3 <- ggplot(data_pa, aes(x = era, y = Iprod_actual, color = era)) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  scale_color_viridis_d() +
  coord_cartesian(ylim = c(0, 1)) +
  xlab("Pseudo-absences (Background)") +
  ylab("Iprod actual score") +
  theme_minimal() +
  theme(legend.position="none")

final_plot <- (p1 / p2 / p3) + 
  plot_annotation(title = "Iprod actual",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["Iprod_actual"]] <- final_plot

ggsave(file.path(save_dir, "graphics/Iprod_actual_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/Iprod_actual_plot.pdf"), final_plot, width = 10, height = 9)

# Soil quality
p1 <- ggplot(data_site, aes(x = era, y = SQI, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$SQI), max(all_data$SQI))) +
  xlab("Sites") +
  ylab("SQI") +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(data_opposite, aes(x = era, y = SQI, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$SQI), max(all_data$SQI))) +
  xlab("Non-sites") +
  ylab("SQI") +
  theme_minimal() +
  theme(legend.position="none")

p3 <- ggplot(data_pa, aes(x = era, y = SQI, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$SQI), max(all_data$SQI))) +
  xlab("Pseudo-absences (Background)") +
  ylab("SQI") +
  theme_minimal() +
  theme(legend.position="none")

final_plot <- (p1 / p2 / p3) + 
  plot_annotation(title = "Soil quality index",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["SQI"]] <- final_plot

ggsave(file.path(save_dir, "graphics/SQI_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/SQI_plot.pdf"), final_plot, width = 10, height = 9)

# Road distance
p1 <- ggplot(data_site, aes(x = era, y = Road_dis, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Road_dis), max(all_data$Road_dis))) +
  xlab("Sites") +
  ylab("Distance to the road (m)") +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(data_opposite, aes(x = era, y = Road_dis, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Road_dis), max(all_data$Road_dis))) +
  xlab("Non-sites") +
  ylab("Distance to the road (m)") +
  theme_minimal() +
  theme(legend.position="none")

p3 <- ggplot(data_pa, aes(x = era, y = Road_dis, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Road_dis), max(all_data$Road_dis))) +
  xlab("Pseudo-absences (Background)") +
  ylab("Distance to the road (m)") +
  theme_minimal() +
  theme(legend.position="none")
  
final_plot <- (p1 / p2 / p3) + 
  plot_annotation(title = "Distance to the royal road",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["Road_dis"]] <- final_plot

ggsave(file.path(save_dir, "graphics/Distance_road_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/Distance_road_plot.pdf"), final_plot, width = 10, height = 9)


# River distance
p1 <- ggplot(data_site, aes(x = era, y = Water_dis, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Water_dis), max(all_data$Water_dis))) +
  xlab("Sites") +
  ylab("Distance to rivers (m)") +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(data_opposite, aes(x = era, y = Water_dis, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Water_dis), max(all_data$Water_dis))) +
  xlab("Non-sites") +
  ylab("Distance to rivers (m)") +
  theme_minimal() +
  theme(legend.position="none")

p3 <- ggplot(data_pa, aes(x = era, y = Water_dis, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Water_dis), max(all_data$Water_dis))) +
  xlab("Pseudo-absences (Background)") +
  ylab("Distance to rivers (m)") +
  theme_minimal() +
  theme(legend.position="none")

final_plot <- (p1 / p2 / p3) + 
  plot_annotation(title = "Distance to rivers",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["Water_dis"]] <- final_plot

ggsave(file.path(save_dir, "graphics/Distance_rivers_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/Distance_rivers_plot.pdf"), final_plot, width = 10, height = 9)


# past Prec
p1 <- ggplot(data_site, aes(x = era, y = Prec, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Prec), max(all_data$Prec))) +
  xlab("Sites") +
  ylab("Past annual mean s\num precipation (mm/year)") +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(data_opposite, aes(x = era, y = Prec, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Prec), max(all_data$Prec))) +
  xlab("Non-sites") +
  ylab("Past annual mean \nsum precipation (mm/year)") +
  theme_minimal() +
  theme(legend.position="none")

p3 <- ggplot(data_pa, aes(x = era, y = Prec, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Prec), max(all_data$Prec))) +
  xlab("Pseudo-absences (Background)") +
  ylab("Past annual mean \nsum precipation (mm/year)") +
  theme_minimal() +
  theme(legend.position="none")

final_plot <- (p1 / p2 / p3) + 
  plot_annotation(title = "Past precipitations yearly sum",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["Prec"]] <- final_plot

ggsave(file.path(save_dir, "graphics/Past_prec_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/Past_prec_plot.pdf"), final_plot, width = 10, height = 9)


# Past temperature
p1 <- ggplot(data_site, aes(x = era, y = Temp, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Temp), max(all_data$Temp))) +
  xlab("Sites") +
  ylab(expression("Past annual \nmean temperature (" * degree *  "C)")) +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(data_opposite, aes(x = era, y = Temp, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Temp), max(all_data$Temp))) +
  xlab("Non-sites") +
  ylab(expression("Past annual \nmean temperature (" * degree *  "C)")) +
  theme_minimal() +
  theme(legend.position="none")

p3 <- ggplot(data_pa, aes(x = era, y = Temp, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Temp), max(all_data$Temp))) +
  xlab("Pseudo-absences (Background)") +
  ylab(expression("Past annual \nmean temperature (" * degree *  "C)")) +
  theme_minimal() +
  theme(legend.position="none")

final_plot <- (p1 / p2 / p3) + 
  plot_annotation(title = "Past temperature yearly mean",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["Temp"]] <- final_plot

ggsave(file.path(save_dir, "graphics/Past_temp_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/Past_temp_plot.pdf"), final_plot, width = 10, height = 9)


# 2.2 Discrete variables =======================================================

# Geology
geology_levels <- levels(factor(all_data$Geology))
viridis_colors <- viridis(length(geology_levels), option = "D")

data_site$Geology <- factor(data_site$Geology, levels = geology_levels)
data_opposite$Geology   <- factor(data_opposite$Geology, levels = geology_levels)
data_pa$Geology   <- factor(data_pa$Geology, levels = geology_levels)

p1 <- ggplot(data_site, aes(x = era, fill = Geology)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(values = setNames(viridis_colors, geology_levels), drop = FALSE) +
  xlab("Sites") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "none") 

p2 <- ggplot(data_opposite, aes(x = era, fill = Geology)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(values = setNames(viridis_colors, geology_levels), drop = FALSE) +
  xlab("Non-sites") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "none")

p3 <- ggplot(data_pa, aes(x = era, fill = Geology)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(name = "Formations", values = setNames(viridis_colors, geology_levels),
                    drop = FALSE) +
  xlab("Pseudo-absences (Background)") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "bottom") +
  guides(fill = guide_legend(
    byrow = TRUE,
    nrow = 2,
    title.position = "top"
  ))

final_plot <- (p1 / p2 / p3) +
  plot_annotation(title = "Geological formation",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["Geology"]] <- final_plot

ggsave(file.path(save_dir, "graphics/Geology_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/Geology_plot.pdf"), final_plot, width = 10, height = 9)

# Palaeosol
Palaeosol_levels <- levels(factor(all_data$Palaeosol))
viridis_colors <- viridis(length(Palaeosol_levels), option = "D")

data_site$Palaeosol <- factor(data_site$Palaeosol, levels = Palaeosol_levels)
data_opposite$Palaeosol <- factor(data_opposite$Palaeosol, levels = Palaeosol_levels)
data_pa$Palaeosol <- factor(data_pa$Palaeosol, levels = Palaeosol_levels)

p1 <- ggplot(data_site, aes(x = era, fill = Palaeosol)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(values = setNames(viridis_colors, Palaeosol_levels), drop = FALSE) +
  xlab("Non-sites") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "none") 

p2 <- ggplot(data_opposite, aes(x = era, fill = Palaeosol)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(values = setNames(viridis_colors, Palaeosol_levels), drop = FALSE) +
  xlab("Sites") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "none") 

p3 <- ggplot(data_pa, aes(x = era, fill = Palaeosol)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(name = "Palaeosol tendancy (WRB classes)", 
                    values = setNames(viridis_colors, Palaeosol_levels),drop = FALSE) +
  xlab("Pseudo-absences (Background)") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "bottom") +
  guides(fill = guide_legend(
    byrow = TRUE,
    title.position = "top"
  ))
 

final_plot <- (p1 / p2 / p3) +
  plot_annotation(title = "Palaeosol",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["Palaeosol"]] <- final_plot

ggsave(file.path(save_dir, "graphics/Palaeosol_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/Palaeosol_plot.pdf"), final_plot, width = 10, height = 9)

# Geomorphology
Geomorphology_levels <- levels(factor(all_data$Geomorphology))
viridis_colors <- viridis(length(Geomorphology_levels), option = "D")

data_site$Geomorphology <- factor(data_site$Geomorphology, levels = Geomorphology_levels)
data_opposite$Geomorphology <- factor(data_opposite$Geomorphology, levels = Geomorphology_levels)
data_pa$Geomorphology  <- factor(data_pa$Geomorphology, levels = Geomorphology_levels)

p1 <- ggplot(data_site, aes(x = era, fill = Geomorphology)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(values = setNames(viridis_colors, Geomorphology_levels), drop = FALSE) +
  xlab("Sites") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "none") 

p2 <- ggplot(data_opposite, aes(x = era, fill = Geomorphology)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(values = setNames(viridis_colors, Geomorphology_levels), drop = FALSE) +
  xlab("Non-sites") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "none") 

p3 <- ggplot(data_pa, aes(x = era, fill = Geomorphology)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(name = "Geomorphological strata", 
                    values = setNames(viridis_colors, Geomorphology_levels),drop = FALSE) +
  xlab("Pseudo-absences (Background)") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "bottom") +
  guides(fill = guide_legend(
    byrow = TRUE,
    nrow = 2,
    title.position = "top"
  ))


final_plot <- (p1 / p2 / p3) +
  plot_annotation(title = "Geomorphology",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["Geomorphology"]] <- final_plot

ggsave(file.path(save_dir, "graphics/Geomorphology_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/Geomorphology_plot.pdf"), final_plot, width = 10, height = 9)

# Geohydrology
Geohydrology_levels <- levels(factor(all_data$Geohydrology))
viridis_colors <- viridis(length(Geohydrology_levels), option = "D")

data_site$Geohydrology <- factor(data_site$Geohydrology, levels = Geohydrology_levels)
data_opposite$Geohydrology <- factor(data_opposite$Geohydrology, levels = Geohydrology_levels)
data_pa$Geohydrology  <- factor(data_pa$Geohydrology, levels = Geohydrology_levels)

p1 <- ggplot(data_site, aes(x = era, fill = Geohydrology)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(values = setNames(viridis_colors, Geohydrology_levels), drop = FALSE) +
  xlab("Sites") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "none") 

p2 <- ggplot(data_opposite, aes(x = era, fill = Geohydrology)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(values = setNames(viridis_colors, Geohydrology_levels), drop = FALSE) +
  xlab("Non-sites") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "none") 

p3 <- ggplot(data_pa, aes(x = era, fill = Geohydrology)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(name = "Geomorphological strata", 
                    values = setNames(viridis_colors, Geohydrology_levels),drop = FALSE) +
  xlab("Pseudo-absences (Background)") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "bottom") +
  guides(fill = guide_legend(
    byrow = TRUE,
    nrow = 2,
    title.position = "top"
  ))


final_plot <- (p1 / p2 / p3) +
  plot_annotation(title = "Geohydrology",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
plot_list[["Geohydrology"]] <- final_plot

ggsave(file.path(save_dir, "graphics/Geohydrology_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/Geohydrology_plot.pdf"), final_plot, width = 10, height = 9)

# 2.3 Save the variables =======================================================

write.csv(all_data, "./derived_data/03 - APM/inputs/cov_full.csv")
dir.create(file.path(save_dir, "save/"))
save(all_data, cov_pa, cov_opposite, data_site, data_pa, data_opposite, file = file.path(save_dir, "save/Pre-process_stats.RData"))
save(plot_list, file = file.path(save_dir, "save/Figures_pre-process_stats.RData"))
rm(list=setdiff(ls(), c("save_dir", "periods")))

# 03 SOM clustering ############################################################
load(file.path(save_dir, "save/Pre-process_stats.RData"))

# 3.1 Prepare the data set for era cluster =====================================
som_data <- data_site[data_site$era != "All",]

numVars <- c("TPI", "Iprod_actual", "Iprod_potential", "Road_dis", "SQI", "Water_dis", "Prec", "Temp")
catVars <- c("Geology", "Palaeosol", "Geomorphology", "Geohydrology")
cat.data <- cdt(som_data[catVars])
catLevels <- colnames(cat.data)
train.data <- as.matrix(cbind(som_data[numVars], cat.data))

### Scale training variables (numeric: unit variance, categorical: MCA-type)
train.data[, numVars] <- scale(train.data[, numVars])
train.data[, catLevels] <- 
  t(t(train.data[, catLevels]) / sqrt(colMeans(train.data[, catLevels, drop = FALSE], na.rm = TRUE)))

### Prepare plotting data
plot.data <- cbind(som_data, cat.data)
train.data[is.na(train.data)] <- 0 

# 3.2 Set the self organise map for periods ====================================

set.seed(1070)
init <- somInit(train.data, ncols = 10, nrows = 10)
the.som.1 <- kohonen::som(train.data, grid = kohonen::somgrid(10, 10, "hexagonal", neighbourhood.fct = "gaussian", toroidal = FALSE), 
                        maxNA.fraction = 0.25, rlen = 2000, alpha = c(0.05, 0.01), radius = c(12,-12), init = init, dist.fcts = "sumofsquares")

## Quality measures
somQuality(the.som.1, train.data)

# Look for optimal cluster number
aweSOMscreeplot(the.som.1)

# Create the clusters we choose 80% variance explanation
som.hc <- cutree(hclust(object.distances(
  the.som.1, "codes")),4)

# 3.3 Interactive plots ========================================================

g1 <- aweSOMplot(som = the.som.1, type = "Cloud", data = plot.data, 
           variables = c( "era", "TPI", "Geology", "Iprod_actual", "Iprod_potential", "Palaeosol", "Road_dis", "Geomorphology", "Geohydrology", "SQI", "Water_dis",
                          "Temp", "Prec"),
           superclass = som.hc, obsNames = plot.data[, "era"],
           palsc = "Set2",
           legendFontsize = 20,
           size = 746)

dir.create(file.path(save_dir, "SOM/"))
saveWidget(g1, file.path(save_dir, "SOM/SOM_era_cloud.html"), selfcontained = TRUE)
webshot(file.path(save_dir, "SOM/SOM_era_cloud.html"), file.path(save_dir, "SOM/SOM_era_cloud.pdf"))

################################################################################
# This part of the code is only for linux distro where                         #
# websocket is not supported                                                   #
################################################################################

html <- normalizePath(file.path(save_dir, "SOM/SOM_era_cloud.html"))
pdf  <- file.path(normalizePath(file.path(save_dir, "SOM")), "SOM_era_cloud.pdf")

system2("chromium", c(
  "--headless", "--disable-gpu",
  shQuote(paste0("--print-to-pdf=", pdf)),
  "--no-pdf-header-footer",
  shQuote(paste0("file://", html))
))

################################################################################

g1 <- aweSOMplot(som = the.som.1, type = "Circular", data = plot.data, 
                 variables = c("TPI", "Iprod_actual", "Iprod_potential", "Road_dis", "SQI", "Water_dis", "Prec", "Temp"),
                 superclass = som.hc, 
                 palsc = "Set2",
                 legendFontsize = 20,
                 size = 746)

saveWidget(g1, file.path(save_dir, "SOM/SOM_era_continuous.html"), selfcontained = TRUE)
webshot(file.path(save_dir, "SOM/SOM_era_continuous.html"), file.path(save_dir, "SOM/SOM_era_continuous.pdf"))

################################################################################
# This part of the code is only for linux distro where                         #
# websocket is not supported                                                   #
################################################################################

html <- normalizePath(file.path(save_dir, "SOM/SOM_era_continuous.html"))
pdf  <- file.path(normalizePath(file.path(save_dir, "SOM")), "SOM_era_continuous.pdf")

system2("chromium", c(
  "--headless", "--disable-gpu",
  shQuote(paste0("--print-to-pdf=", pdf)),
  "--no-pdf-header-footer",
  shQuote(paste0("file://", html))
))

################################################################################

for (var in catVars) {
  g1 <- aweSOMplot(som = the.som.1, type = "Pie", data = plot.data,
                   variables= var,
                   superclass = som.hc,
                   palsc = "Set2",
                   legendFontsize = 20,
                   size = 746) 
  
  saveWidget(g1, file.path(save_dir, paste0("SOM/SOM_era_",var,".html")), selfcontained = TRUE)
  webshot(file.path(save_dir, paste0("SOM/SOM_era_",var,".html")), file.path(save_dir, paste0("SOM/SOM_era_",var,".pdf"))) 
}


################################################################################
# This part of the code is only for linux distro where                         #
# websocket is not supported                                                   #
################################################################################

for (var in catVars) {
  g1 <- aweSOMplot(som = the.som.1, type = "Pie", data = plot.data,
                   variables= var,
                   superclass = som.hc,
                   palsc = "Set2",
                   legendFontsize = 20,
                   size = 746) 
  
  saveWidget(g1, file.path(save_dir, paste0("SOM/SOM_era_",var,".html")), selfcontained = TRUE)
  html <- normalizePath(file.path(save_dir, paste0("SOM/SOM_era_",var,".html")))
  pdf  <- file.path(normalizePath(file.path(save_dir, "SOM")), paste0("SOM/SOM_era_",var,".pdf"))
  
  system2("chromium", c(
    "--headless", "--disable-gpu",
    shQuote(paste0("--print-to-pdf=", pdf)),
    "--no-pdf-header-footer",
    shQuote(paste0("file://", html))
  ))
}

################################################################################


# 3.4 Prepare the data set for sites cluster ===================================
som_data <-  all_data[(all_data$type != "PA") & (all_data$era != "All"), ]

numVars <- c("TPI", "Iprod_actual", "Iprod_potential", "Road_dis", "SQI", "Water_dis", "Prec", "Temp")
catVars <- c("Geology", "Palaeosol", "Geomorphology", "Geohydrology")
cat.data <- cdt(som_data[catVars])
catLevels <- colnames(cat.data)
train.data <- as.matrix(cbind(som_data[numVars], cat.data))

### Scale training variables (numeric: unit variance, categorical: MCA-type)
train.data[, numVars] <- scale(train.data[, numVars])
train.data[, catLevels] <- 
  t(t(train.data[, catLevels]) / sqrt(colMeans(train.data[, catLevels, drop = FALSE], na.rm = TRUE)))

### Prepare plotting data
plot.data <- cbind(som_data, cat.data)
train.data[is.na(train.data)] <- 0 

# 3.5 Set the self organise map for sites vs. non-sites ========================

set.seed(1070)
init <- somInit(train.data, ncols = 10, nrows = 10)
the.som.2 <- kohonen::som(train.data, grid = kohonen::somgrid(10, 10, "hexagonal", neighbourhood.fct = "gaussian", toroidal = FALSE), 
                        maxNA.fraction = 0.25, rlen = 2000, alpha = c(0.05, 0.01), radius = c(12,-12), init = init, dist.fcts = "sumofsquares")

## Quality measures
somQuality(the.som.2, train.data)

# Look for optimal cluster number
aweSOMscreeplot(the.som.2)

# Create the clusters we choose 80% variance explanation
som.hc <- cutree(hclust(object.distances(
  the.som.2, "codes")),3)

# 3.6 Interactive plots ========================================================

g1 <- aweSOMplot(som = the.som.2, type = "Cloud", data = plot.data, 
                 variables = c( "type", "TPI", "Geology", "Iprod_actual", "Iprod_potential", "Palaeosol", "Road_dis", "Geomorphology", "Geohydrology", "SQI", "Water_dis",
                                "Temp", "Prec"),
                 superclass = som.hc, obsNames = plot.data[, "type"],
                 palsc = "Set2",
                 legendFontsize = 20,
                 size = 746)

saveWidget(g1, file.path(save_dir, "SOM/SOM_site_cloud.html"), selfcontained = TRUE)
webshot(file.path(save_dir, "SOM/SOM_site_cloud.html"), file.path(save_dir, "SOM/SOM_site_cloud.pdf"))

################################################################################
# This part of the code is only for linux distro where                         #
# websocket is not supported                                                   #
################################################################################

html <- normalizePath(file.path(save_dir, "SOM/SOM_site_cloud.html"))
pdf  <- file.path(normalizePath(file.path(save_dir, "SOM")), "SOM_site_cloud.pdf")

system2("chromium", c(
  "--headless", "--disable-gpu",
  shQuote(paste0("--print-to-pdf=", pdf)),
  "--no-pdf-header-footer",
  shQuote(paste0("file://", html))
))

################################################################################


g1 <- aweSOMplot(som = the.som.2, type = "Circular", data = plot.data, 
                 variables = c("TPI", "Iprod_actual", "Iprod_potential", "Road_dis", "SQI", "Water_dis", "Prec", "Temp"),
                 superclass = som.hc, 
                 palsc = "Set2",
                 legendFontsize = 20,
                 size = 746)

saveWidget(g1, file.path(save_dir, "SOM/SOM_site_continuous.html"), selfcontained = TRUE)
webshot(file.path(save_dir, "SOM/SOM_site_continuous.html"), file.path(save_dir, "SOM/SOM_site_continuous.pdf"))

################################################################################
# This part of the code is only for linux distro where                         #
# websocket is not supported                                                   #
################################################################################

html <- normalizePath(file.path(save_dir, "SOM/SOM_site_continuous.html"))
pdf  <- file.path(normalizePath(file.path(save_dir, "SOM")), "SOM_site_continuous.pdf")

system2("chromium", c(
  "--headless", "--disable-gpu",
  shQuote(paste0("--print-to-pdf=", pdf)),
  "--no-pdf-header-footer",
  shQuote(paste0("file://", html))
))

################################################################################


for (var in catVars) {
  g1 <- aweSOMplot(som = the.som.2, type = "Pie", data = plot.data,
                   variables= var,
                   superclass = som.hc,
                   palsc = "Set2",
                   legendFontsize = 20,
                   size = 746) 
  
  saveWidget(g1, file.path(save_dir, paste0("SOM/SOM_site_",var,".html")), selfcontained = TRUE)
  webshot(file.path(save_dir, paste0("SOM/SOM_site_",var,".html")), file.path(save_dir, paste0("SOM/SOM_site_",var,".pdf"))) 
}


################################################################################
# This part of the code is only for linux distro where                         #
# websocket is not supported                                                   #
################################################################################

for (var in catVars) {
  g1 <- aweSOMplot(som = the.som.2, type = "Pie", data = plot.data,
                   variables= var,
                   superclass = som.hc,
                   palsc = "Set2",
                   legendFontsize = 20,
                   size = 746) 
  
  saveWidget(g1, file.path(save_dir, paste0("SOM/SOM_site_",var,".html")), selfcontained = TRUE)
  html <- normalizePath(file.path(save_dir, paste0("SOM/SOM_site_",var,".html")))
  pdf  <- file.path(normalizePath(file.path(save_dir, "SOM")), paste0("SOM/SOM_site_",var,".pdf"))
  
  system2("chromium", c(
    "--headless", "--disable-gpu",
    shQuote(paste0("--print-to-pdf=", pdf)),
    "--no-pdf-header-footer",
    shQuote(paste0("file://", html))
  ))
}

################################################################################

g1 <- aweSOMplot(som = the.som.2, type = "Pie", data = plot.data, 
                 variables = "type",
                 superclass = som.hc, obsNames = plot.data[, "type"], 
                 palsc = "Set2",
                 legendFontsize = 20,
                 size = 746)

saveWidget(g1, file.path(save_dir, "SOM/SOM_site_type.html"), selfcontained = TRUE)
webshot(file.path(save_dir, "SOM/SOM_site_type.html"), file.path(save_dir, "SOM/SOM_site_type.pdf"))


################################################################################
# This part of the code is only for linux distro where                         #
# websocket is not supported                                                   #
################################################################################

html <- normalizePath(file.path(save_dir, "SOM/SOM_site_type.html"))
pdf  <- file.path(normalizePath(file.path(save_dir, "SOM")), "SOM_site_type.pdf")

system2("chromium", c(
  "--headless", "--disable-gpu",
  shQuote(paste0("--print-to-pdf=", pdf)),
  "--no-pdf-header-footer",
  shQuote(paste0("file://", html))
))

################################################################################

save(the.som.1, the.som.2, file = file.path(save_dir,"save/SOM.RData"))
rm(list=setdiff(ls(), c("save_dir", "periods")))

# 04 Statistical tests #########################################################
load(file.path(save_dir, "save/Pre-process_stats.RData"))

numVars <- c("TPI", "Iprod_actual", "Iprod_potential", "Road_dis", "SQI","Water_dis", "Prec", "Temp")
catVars <- c("Geology", "Palaeosol", "Geomorphology", "Geohydrology")

# 4.1 Basic combine plot for continuous data ===================================

# For presence vs. absence
x <- all_data[,c(numVars, "type")]
x <- x[x$type != "PA",]

gg1 <- ggpairs(x , aes(color = type))+ theme_bw()
for(i in 1:gg1$nrow) {
  for(j in 1:gg1$ncol){
    gg1[i,j] <- gg1[i,j] + 
      scale_fill_viridis_d()+
      scale_color_viridis_d()}
}

gg1
ggsave(file.path(save_dir, "Continuous_data_plot_type.png"), gg1, width = 16, height = 10, dpi = 600)
ggsave(file.path(save_dir, "Continuous_data_plot_type.pdf"), gg1, width = 16, height = 10)

# For presence per era
x <- all_data[,c(numVars, "era", "type")]
x <- x[x$type == "Site",]
x <- x[,-10]

gg1 <- ggpairs(x , aes(color = era))+ theme_bw()
for(i in 1:gg1$nrow) {
  for(j in 1:gg1$ncol){
    gg1[i,j] <- gg1[i,j] + 
      scale_fill_viridis_d()+
      scale_color_viridis_d()}
}

gg1
ggsave(file.path(save_dir, "Continuous_data_plot_era.png"), gg1, width = 16, height = 10, dpi = 600)
ggsave(file.path(save_dir, "Continuous_data_plot_era.pdf"), gg1, width = 16, height = 10)

# 4.2 Computer presence vs. presence for each period ===========================

# Create the t.test/student test function

t_assumption <- function(g1, g2, var_name = "variable") {

  results <- list(variable = var_name)
  
  test_normality <- function(x) {
    if (length(unique(x)) < 3) return(NA)
    pval <- tryCatch(shapiro.test(x)$p.value, error = function(e) NA)
    return(pval)
  }
  
  p1 <- test_normality(g1)
  p2 <- test_normality (g2)

  results$normal_before <- c(group1 = p1, group2 = p2)
  results$transform <- "none"
  
  transform_var <- function(x) {
    # If all value above 0 log transformation
    if (all(x > 0)) {
      x_log <- log(x)
      if (test_normality(x_log) > 0.05) return(list(data = x_log, method = "log"))
    }
    # Cubic transformation
    x_cube <- sign(x) * abs(x)^(1/3)
    if (test_normality(x_cube) > 0.05) return(list(data = x_cube, method = "cubert"))
    
    # Yeo-Johnson transformation
    yj <- yeojohnson(x)
    if (test_normality(yj$x.t) > 0.05) return(list(data = yj$x.t, method = "yeojohnson"))
    
    return(list(data = x, method = "not-possible"))

  }
  
  trans1 <- if (is.na(p1) || p1 <= 0.05) transform_var(g1) else list(data = g1, method = "none")
  trans2 <- if (is.na(p2) || p2 <= 0.05) transform_var(g2) else list(data = g2, method = "none")
  
  if ((trans1$method != "none" && trans1$method != "not-possible") ||
      (trans2$method != "none" && trans2$method != "not-possible")) {
    chosen_method <- if (trans2$method != "none" && trans2$method != "not-possible") trans2$method else trans1$method
    
    apply_trans <- function(x, method) {
      if (method == "log") {
        shift <- abs(min(x)) + 1
        return(log(x + shift))
      } else if (method == "cubert") {
        return(sign(x) * abs(x)^(1/3))
      } else if (method == "yeojohnson") {
        return(yeojohnson(x)$x.t)
      } else {
        return(x)
      }
    }
    
    g1_final <- apply_trans(g1, chosen_method)
    g2_final <- apply_trans(g2, chosen_method)
    results$transform <- chosen_method
    results$transform_g1 <- chosen_method
    results$transform_g2 <- chosen_method
    
  } else {

    message(paste0("[", var_name, "] No transformation possible orginal data."))
    g1_final <- g1
    g2_final <- g2
    results$transform_g1 <- "none"
    results$transform_g2 <- "none"
  }
  
  results$normal_after_g1 <- test_normality(g1_final)
  results$normal_after_g2 <- test_normality(g2_final)
  
  if (results$normal_after_g1 > 0.05 && results$normal_after_g2 > 0.05) {
    p_var <- bartlett.test(list(g1_final, g2_final))$p.value
    results$var_test <- "Bartlett"
  } else {
    grp <- factor(rep(1:2, c(length(g1_final), length(g2_final))))
    p_var <- leveneTest(c(g1_final, g2_final), grp)$`Pr(>F)`[1]
    results$var_test <- "Levene"
  }
  
  results$p_var <- p_var
  results$variance_equal <- p_var > 0.05
  results$normal_ok <- (results$normal_after_g1 > 0.05 && results$normal_after_g2 > 0.05)
  
  results$g1_values <- g1_final
  results$g2_values <- g2_final
  
  results$test_final <- t.test(results$g1_values, results$g2_values)
  return(results)
}

df <- all_data
df_presence <- all_data %>% filter(type == "Site")

compare_pairs <- list(c("EBA", "MBA"), c("MBA", "LBA"), c("LBA", "IA"))
res_period <- data.frame()
periods_figure_list <- list()
dir.create(file.path(save_dir, "test/"))

# Compute continuous variables
for (var in numVars) {
  for (pair in compare_pairs) {
    g1 <- df_presence %>% filter(era == pair[1]) %>% pull(!!sym(var))
    g2 <- df_presence %>% filter(era == pair[2]) %>% pull(!!sym(var))
    
    t_res <- t_assumption(g1, g2, var)
    
    res_period <- rbind(res_period, data.frame(
      variable = var, type = "continue", groupe1 = pair[1], groupe2 = pair[2],
      test = "t.test", stat = t_res$test_final$statistic, p.value = t_res$test_final$p.value, Transformation = t_res$transform,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    # Wilcoxon
    w_res <- wilcox.test(g1, g2)
    res_period <- rbind(res_period, data.frame(
      variable = var, type = "continue", groupe1 = pair[1], groupe2 = pair[2],
      test = "wilcox", stat = w_res$statistic, p.value = w_res$p.value, Transformation = NA,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    # Kolmogorov-Smirnov
    ks_res <- ks.test(g1, g2)
    res_period <- rbind(res_period, data.frame(
      variable = var, type = "continue", groupe1 = pair[1], groupe2 = pair[2],
      test = "ks", stat = ks_res$statistic, p.value = ks_res$p.value, Transformation = NA,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    gg1 <- ggpubr::ggqqplot(data.frame(val=c(g1,g2), Era=rep(pair, c(length(g1), length(g2)))), x="val", color="Era", 
                            title=paste(var, as.character(pair[1]), "vs", as.character(pair[2])))  + labs(color = NULL) +
      annotate("text", 
               x = -3.8, y = Inf, hjust = 0, vjust = 1.5, size = 3.5,
               label = paste0(
                 "Wilcox p = ", signif(w_res$p.value, 3), "\n",
                 "t-test p = ", signif(t_res$test_final$p.value, 3), "\n",
                 "KS p = ", signif(ks_res$p.value, 3)))
    ggsave(file.path(save_dir, paste0("test/",var ,"_statistical_plot_site_presence_of_",as.character(pair[1]) ,"_vs_",as.character(pair[2]) ,".png")), gg1, width = 8, height = 6, dpi = 600)
    ggsave(file.path(save_dir, paste0("test/",var ,"_statistical_plot_site_presence_of_",as.character(pair[1]) ,"_vs_",as.character(pair[2]) ,".pdf")), gg1, width = 8, height = 6)
    pair_name <- paste(pair[1], pair[2], sep = "_")
    periods_figure_list[[var]][[pair_name]] <- gg1
  }
}


for (var in catVars) {
  for (pair in compare_pairs) {
    g1 <- df_presence %>% filter(era == pair[1]) %>% pull(!!sym(var))
    g2 <- df_presence %>% filter(era == pair[2]) %>% pull(!!sym(var))
    
    w_res <- wilcox.test(as.numeric(as.factor(g1)), as.numeric(as.factor(g2)))
    res_period <- rbind(res_period, data.frame(variable = var, type = "discrete", groupe1 = pair[1], groupe2 = pair[2],
                                               test = "wilcox", stat = w_res$statistic, p.value = w_res$p.value, Transformation = NA,
                                               n1 = length(g1), n2 = length(g2), Normality = NA, Homoscedasticity = NA))
  }
}

# 4.3 Computer presence vs. absence per periods ================================

periods <- c(periods, "All")
df <- rbind(data_site, data_opposite)
res_presence_absence <- data.frame()
presence_figure_list <- list()
dir.create(file.path(save_dir, "ECDF"))

# Compute continuous variables
for (var in numVars) {
  for (period in periods) {
    g1 <- df %>% filter(era == period, type == "Site") %>% pull(!!sym(var))
    g2 <- df %>% filter(era == period, type == "Non-site") %>% pull(!!sym(var))
    
    if (length(g1) > 1 && length(g2) > 1) {
    t_res <- t_assumption(g1, g2, var)
    res_presence_absence <- rbind(res_presence_absence, data.frame(
      variable = var, type = "continue", era =  period,
      test = "t.test", stat = t_res$test_final$statistic, p.value = t_res$test_final$p.value, Transformation = t_res$transform,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    # Wilcoxon
    w_res <- wilcox.test(g1, g2)
    res_presence_absence <- rbind(res_presence_absence, data.frame(
      variable = var, type = "continue", era = period,
      test = "wilcox", stat = w_res$statistic, p.value = w_res$p.value, Transformation = NA,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    # Kolmogorov-Smirnov
    ks_res <- ks.test(g1, g2)
    res_presence_absence <- rbind(res_presence_absence, data.frame(
      variable = var, type = "continue", era = period, 
      test = "ks", stat = ks_res$statistic, p.value = ks_res$p.value, Transformation = NA,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
   gg1 <- ggpubr::ggqqplot(data.frame(val=c(g1,g2), Type=rep(c("Site", "Non-site"), c(length(g1), length(g2)))), 
                           x="val", color = "Type", title=paste(var, " for ", period)) + labs(color = NULL) +
      annotate("text", 
               x = -3.8, y = Inf, hjust = 0, vjust = 1.5, size = 3.5,
               label = paste0(
                 "Wilcox p = ", signif(w_res$p.value, 3), "\n",
                 "t-test p = ", signif(t_res$test_final$p.value, 3), "\n",
                 "KS p = ", signif(ks_res$p.value, 3)))
    
    ggsave(file.path(save_dir, paste0("test/",var ,"_statistical_plot_presence_vs_absence_for_",period, ".png")), gg1, width = 8, height = 6, dpi = 600)
    ggsave(file.path(save_dir, paste0("test/",var ,"_statistical_plot_presence_vs_absence_for_",period,".pdf")), gg1, width = 8, height = 6)
    presence_figure_list[[var]][[period]] <- gg1
    
    # ECDF only for all sites
    if (period == "All") {
      png(file = file.path(save_dir, paste0("ECDF/ECDF_", var, "_", period, ".png")), width = 800, height = 800, res = 120)
      x_vals <- sort(unique(c(g1 , g2)))  
      diffs <- abs(ecdf(g1)(x_vals) - ecdf(g2)(x_vals))  # Diff between two ecdfs
      D <- max(diffs)  
      D_x <- x_vals[which.max(diffs)]  
      plot(ecdf(g1), verticals = TRUE, do.points = FALSE, col.01line = NULL, col = "#00BFC4", xlab = "", main = paste("ECDFs of ",var ," for presence vs. absence site at", period))
      lines(ecdf(g2), verticals = TRUE, do.points = FALSE, col.01line = NULL, col = "#F8766D")
      
      lines(c(D_x, D_x), c(ecdf(g1)(D_x), ecdf(g2)(D_x)), col = "green4", lty = 2, lwd = 2)
      text(D_x, (ecdf(g1)(D_x) + ecdf(g2)(D_x)) / 2, paste("D =", round(D, 3)), pos = 4, col = "green4")
      
      legend("bottomright", inset = c(0, 0), xpd = TRUE,
             legend = c(paste0("Site ", period), paste0("Non-site ", period), "D max"),
             col = c("#00BFC4", "#F8766D", "green4"),
             lty = c(1, 1, 2), lwd = 2, cex = 0.8, bty = "n")
      
      dev.off()
      
      pdf(file = file.path(save_dir, paste0("ECDF/ECDF_", var, "_", period, ".pdf")))
      x_vals <- sort(unique(c(g1 , g2)))  
      diffs <- abs(ecdf(g1)(x_vals) - ecdf(g2)(x_vals))  # Diff between two ecdfs
      D <- max(diffs)  
      D_x <- x_vals[which.max(diffs)]  
      plot(ecdf(g1), verticals = TRUE, do.points = FALSE, col.01line = NULL, col = "#00BFC4", xlab = "", main = paste("ECDFs of ",var ," for presence vs. absence site at", period))
      lines(ecdf(g2), verticals = TRUE, do.points = FALSE, col.01line = NULL, col = "#F8766D")
      
      lines(c(D_x, D_x), c(ecdf(g1)(D_x), ecdf(g2)(D_x)), col = "green4", lty = 2, lwd = 2)
      text(D_x, (ecdf(g1)(D_x) + ecdf(g2)(D_x)) / 2, paste("D =", round(D, 3)), pos = 4, col = "green4")
      
      legend("bottomright", inset = c(0, 0), xpd = TRUE,
             legend = c(paste0("Site  ", period), paste0("Non-site ", period), "D max"),
             col = c("#00BFC4", "#F8766D", "green4"),
             lty = c(1, 1, 2), lwd = 2, cex = 0.8, bty = "n")
      
      dev.off()
      }
    
    }
  }
}

# Compute discrete variables
for (var in catVars) {
  for (period in periods) {
    g1 <- df %>% filter(era == period, type == "Site") %>% pull(!!sym(var))
    g2 <- df %>% filter(era == period, type == "Non-site") %>% pull(!!sym(var))
    
    if (length(g1) > 1 && length(g2) > 1) {
    
    w_res <- wilcox.test(as.numeric(as.factor(g1)), as.numeric(as.factor(g2)))
    res_presence_absence <- rbind(res_presence_absence, data.frame(variable = var, type = "discrete", era = period,
                                                                   test = "wilcox", stat = w_res$statistic, p.value = w_res$p.value, Transformation = NA,
                                                                   n1 = length(g1), n2 = length(g2), Normality = NA, Homoscedasticity = NA))
    }
  }
}


# 4.4 Summarize results and export =============================================

res_period_pval <- res_period %>%
  select(variable, test, groupe1, groupe2, p.value)

res_presence_absence_pval <- res_presence_absence %>%
  select(variable, test, era, p.value)

write.table(res_period, file.path(save_dir, "Statistics_presence_vs_presence.csv"), sep =";", row.names = FALSE)
write.table(res_presence_absence, file.path(save_dir,"Statistics_presence_vs_absence.csv"), sep =";", row.names = FALSE)
write.table(res_period_pval, file.path(save_dir,"Simplified_statistics_presence_vs_presence.csv"), sep =";", row.names = FALSE)
write.table(res_presence_absence_pval, file.path(save_dir,"Simplified_statistics_presence_vs_absence.csv"), sep =";", row.names = FALSE)
save(periods_figure_list, presence_figure_list, file = file.path(save_dir, "save/Figures.RData"))

# 4.5 Odds ratio for soil quality ==============================================

df <- rbind(data_site, data_opposite)
df$type <- as.numeric(df$type)
df$type <- ifelse(df$type == 1, 0,
                        ifelse(df$type == 3, 1, df$type))

df$SQI_scaled <- scale(df$SQI)
df$Iprod_actual_scaled <- scale(df$Iprod_actual)
df$Iprod_potential_scaled <- scale(df$Iprod_potential)
df <- df[df$Palaeosol != "Cambisol", ]
df$Palaeosol_scaled <- relevel(df$Palaeosol, ref = "Regosol") #This is the reference level because it has similar number of observation in both absence 33 and presence 47


model_multi <- glm(
  type ~ SQI_scaled + Iprod_actual_scaled + Iprod_potential_scaled + Palaeosol_scaled,
  family = binomial,
  data = df
)
summary(model_multi)
odds <- as.data.frame(exp(cbind(OR = coef(model_multi),
                                confint(model_multi))))

colnames(odds) <- c("OR", "IC_inf", "IC_sup")
odds

write.table(odds, file.path(save_dir, "Odds.txt"))

odds <- odds[-1,]
odds$categories <- c("SQI", "Iprod actual", "Iprod potential", "Leptosol", 
                        "Fluvisol", "Kastanozem", "Cambisol with \nminorvertisol")

odds$significant <- ifelse(odds$IC_inf > 1 | odds$IC_sup < 1, "Yes", "No")


gg1 <-ggplot(odds, aes(x = OR, y = categories, color = significant)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_point(size = 4) +
  geom_errorbarh(aes(xmin = IC_inf, xmax = IC_sup), height = 0.2) +
  scale_color_manual(values = c("No" = "gray60", "Yes" = "steelblue")) +
  labs(title = "Odds Ratios per categories",
       x = "Odds Ratio",
       y = "",
       color = "Significant") +
  theme_minimal()

gg1
ggsave(file.path(save_dir, "Odds.png"), gg1, width = 8, height = 6, dpi = 600)
ggsave(file.path(save_dir, "Odds.pdf"), gg1, width = 8, height = 6)

rm(list=setdiff(ls(), c("save_dir", "periods", "t_assumption")))

# 05 Target comparison #########################################################
load("./derived_data/03 - APM/save/Pre-process.RData")
zone <- st_read("./raw_data/shapefiles/Borders.gpkg", layer = "Survey_zones")
area_C <- zone[zone$Name == "C", ]
periods <- periods[-5]

# 5.1 Split between the two areas ==============================================
sites_area <- list()

for (era in periods) {
  sf <- st_as_sf(cov_sites[[era]], coords = c("X", "Y"), crs = 32638) 
  points <- st_within(sf, area_C, sparse = FALSE)
  sites_C <- sf[points, ]
  sites_others <- sf[!points, ]
  
  sites_C  <- st_drop_geometry(sites_C)
  sites_C$area <- "C"
  sites_others  <- st_drop_geometry(sites_others)
  sites_others$area <- "A.B"
  sites_area[[era]] <- rbind(sites_C, sites_others)
  sites_area[[era]]$era <- era 
  sites_area[[era]]$Palaeosol <- factor(sites_area[[era]]$Palaeosol, levels = c(2,3,5,7,10,13),
                                                             labels = c("Leptosol", "Regosol", "Fluvisol", "Kastanozem", "Cambisol", "Cambisol with \nminor vertisol"))
  sites_area[[era]] <- sites_area[[era]][c("Iprod_actual", "Iprod_potential", "SQI", "Water_dis", "Palaeosol", "area", "era")]
}

all_data <- do.call(rbind, sites_area)
all_data$era <- factor(all_data$era, levels = periods)

# 5.2 Visualisations ===========================================================

areas_plot <- list()

# Iprod potential
p1 <- ggplot(all_data[all_data$area == "C",], aes(x = era, y = Iprod_potential, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Iprod_potential), max(all_data$Iprod_potential))) +
  xlab("Silopi-Zakho Plain") +
  ylab("Iprod potential score") +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(all_data[all_data$area == "A.B",], aes(x = era, y = Iprod_potential, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Iprod_potential), max(all_data$Iprod_potential))) +
  xlab("Selevani Plain") +
  ylab("Iprod potential score") +
  theme_minimal() +
  theme(legend.position="none")


final_plot <- (p1 / p2) + 
  plot_annotation(title = "Iprod potential",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
areas_plot[["Iprod_potential"]] <- final_plot

dir.create(file.path(save_dir, "graphics/areas"))
ggsave(file.path(save_dir, "graphics/areas/Areas_Iprod_potential_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/areas/Areas_Iprod_potential_plot.pdf"), final_plot, width = 10, height = 9)

# Iprod actual
p1 <- ggplot(all_data[all_data$area == "C",], aes(x = era, y = Iprod_actual, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Iprod_actual), max(all_data$Iprod_actual))) +
  xlab("Silopi-Zakho Plain") +
  ylab("Iprod actual score") +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(all_data[all_data$area == "A.B",], aes(x = era, y = Iprod_actual, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Iprod_actual), max(all_data$Iprod_actual))) +
  xlab("Selevani Plain") +
  ylab("Iprod actual score") +
  theme_minimal() +
  theme(legend.position="none")


final_plot <- (p1 / p2) + 
  plot_annotation(title = "Iprod actual",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
areas_plot[["Iprod_actual"]] <- final_plot

ggsave(file.path(save_dir, "graphics/areas/Areas_Iprod_actual_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/areas/Areas_Iprod_actual_plot.pdf"), final_plot, width = 10, height = 9)


# Soil quality
p1 <- ggplot(all_data[all_data$area == "C",], aes(x = era, y = SQI, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$SQI), max(all_data$SQI))) +
  xlab("Silopi-Zakho Plain") +
  ylab("SQI") +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(all_data[all_data$area == "A.B",], aes(x = era, y = SQI, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$SQI), max(all_data$SQI))) +
  xlab("Selevani Plain") +
  ylab("SQI") +
  theme_minimal() +
  theme(legend.position="none")


final_plot <- (p1 / p2) + 
  plot_annotation(title = "SQI",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
areas_plot[["SQI"]] <- final_plot

ggsave(file.path(save_dir, "graphics/areas/Areas_SQI_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/areas/Areas_SQI_plot.pdf"), final_plot, width = 10, height = 9)

# Distance to rivers
p1 <- ggplot(all_data[all_data$area == "C",], aes(x = era, y = Water_dis, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Water_dis), max(all_data$Water_dis))) +
  xlab("Silopi-Zakho Plain") +
  ylab("Distance to rivers (m)") +
  theme_minimal() +
  theme(legend.position="none")


p2 <- ggplot(all_data[all_data$area == "A.B",], aes(x = era, y = Water_dis, fill = era)) +
  geom_violin() +
  scale_fill_viridis(discrete = TRUE) +
  geom_boxplot(fill="white", width=.1, size=0.1) +
  coord_cartesian(ylim = c(min(all_data$Water_dis), max(all_data$Water_dis))) +
  xlab("Selevani Plain") +
  ylab("Distance to rivers (m)") +
  theme_minimal() +
  theme(legend.position="none")


final_plot <- (p1 / p2) + 
  plot_annotation(title = "Distance to water",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))

final_plot
areas_plot[["Water_dis"]] <- final_plot

ggsave(file.path(save_dir, "graphics/areas/Areas_rivers_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/areas/Areas_rivers_plot.pdf"), final_plot, width = 10, height = 9)


# Palaeosol
Palaeosol_levels <- levels(factor(all_data$Palaeosol))
viridis_colors <- viridis(length(Palaeosol_levels), option = "D")

all_data$Palaeosol <- factor(all_data$Palaeosol, levels = Palaeosol_levels)

p1 <- ggplot(all_data[all_data$area == "C",], aes(x = era, fill = Palaeosol)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(values = setNames(viridis_colors, Palaeosol_levels), drop = FALSE, name = "Palaeosol" ) +
  xlab("Silopi-Zakho Plain") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "none") 

p2 <- ggplot(all_data[all_data$area == "A.B",], aes(x = era, fill = Palaeosol)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_fill_manual(values = setNames(viridis_colors, Palaeosol_levels), drop = FALSE, name = "Palaeosol" ) +
  xlab("Selevani Plain") +
  ylab("Proportion") +
  theme_minimal() +
  theme(legend.position = "bottom") +
  theme(legend.position = "none") 


final_plot <- (p1 / p2) +
  plot_annotation(title = "Palaeosol",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom") &
  guides(fill = guide_legend(
    byrow = TRUE,
    title.position = "top"
  ))

final_plot
areas_plot[["Palaeosol"]] <- final_plot

ggsave(file.path(save_dir, "graphics/areas/Areas_palaeosol_plot.png"), final_plot, width = 10, height = 9, dpi = 600)
ggsave(file.path(save_dir, "graphics/areas/Areas_palaeosol_plot.pdf"), final_plot, width = 10, height = 9)

# 5.3 Compute Periods for area C ===============================================

vars <- c("Iprod_actual", "Iprod_potential", "SQI", "Water_dis")
compare_pairs <- list(c("EBA", "MBA"), c("MBA", "LBA"), c("LBA", "IA"))
res_areas <- data.frame()
areas_figure_list <- list()
dir.create(file.path(save_dir, "test/areas"))

# Compute continuous variables
for (var in vars) {
  for (pair in compare_pairs) {
    g1 <- all_data[all_data$area == "C",] %>% filter(era == pair[1]) %>% pull(!!sym(var))
    g2 <- all_data[all_data$area == "C",] %>% filter(era == pair[2]) %>% pull(!!sym(var))
    
    t_res <- t_assumption(g1, g2, var)
    
    res_areas <- rbind(res_areas , data.frame(
      variable = var, type = "continue", area = "C", groupe1 = pair[1], groupe2 = pair[2],
      test = "t.test", stat = t_res$test_final$statistic, p.value = t_res$test_final$p.value, Transformation = t_res$transform,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    # Wilcoxon
    w_res <- wilcox.test(g1, g2)
    res_areas <- rbind(res_areas , data.frame(
      variable = var, type = "continue", area = "C", groupe1 = pair[1], groupe2 = pair[2],
      test = "wilcox", stat = w_res$statistic, p.value = w_res$p.value, Transformation = NA,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    # Kolmogorov-Smirnov
    ks_res <- ks.test(g1, g2)
    res_areas  <- rbind(res_areas, data.frame(
      variable = var, type = "continue", area = "C", groupe1 = pair[1], groupe2 = pair[2],
      test = "ks", stat = ks_res$statistic, p.value = ks_res$p.value, Transformation = NA,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    gg1 <- ggpubr::ggqqplot(data.frame(val=c(g1,g2), Era=rep(pair, c(length(g1), length(g2)))), x="val", color="Era", 
                            title=paste(var, as.character(pair[1]), "vs", as.character(pair[2])))  + labs(color = NULL) +
      annotate("text", 
               x = -3.8, y = Inf, hjust = 0, vjust = 1.5, size = 3.5,
               label = paste0(
                 "Wilcox p = ", signif(w_res$p.value, 3), "\n",
                 "t-test p = ", signif(t_res$test_final$p.value, 3), "\n",
                 "KS p = ", signif(ks_res$p.value, 3)))
    ggsave(file.path(save_dir, paste0("test/areas/",var ,"_area_C_statistical_plot_site_presence_of_",as.character(pair[1]) ,"_vs_",as.character(pair[2]) ,".png")), gg1, width = 8, height = 6, dpi = 600)
    ggsave(file.path(save_dir, paste0("test/areas/",var ,"_area_C_statistical_plot_site_presence_of_",as.character(pair[1]) ,"_vs_",as.character(pair[2]) ,".pdf")), gg1, width = 8, height = 6)
    pair_name <- paste(pair[1], pair[2], sep = "_")
    areas_figure_list[["Area.C"]][[var]][[pair_name]] <- gg1
  }
}

# Compute discrete variable
for (pair in compare_pairs) {
  g1 <- all_data[all_data$area == "C",]  %>% filter(era == pair[1]) %>% pull(!!sym("Palaeosol"))
  g2 <- all_data[all_data$area == "C",]  %>% filter(era == pair[2]) %>% pull(!!sym("Palaeosol"))
  
  w_res <- wilcox.test(as.numeric(as.factor(g1)), as.numeric(as.factor(g2)))
  res_areas  <- rbind(res_areas , data.frame(variable = "Palaeosol", type = "discrete", area = "C", groupe1 = pair[1], groupe2 = pair[2],
                                             test = "wilcox", stat = w_res$statistic, p.value = w_res$p.value, Transformation = NA,
                                             n1 = length(g1), n2 = length(g2), Normality = NA, Homoscedasticity = NA))
}

# 5.3 Compute Periods for area A and B =========================================

# Compute continuous variables
for (var in vars) {
  for (pair in compare_pairs) {
    g1 <- all_data[all_data$area == "A.B",] %>% filter(era == pair[1]) %>% pull(!!sym(var))
    g2 <- all_data[all_data$area == "A.B",] %>% filter(era == pair[2]) %>% pull(!!sym(var))
    
    t_res <- t_assumption(g1, g2, var)
    
    res_areas <- rbind(res_areas , data.frame(
      variable = var, type = "continue", area = "A and B", groupe1 = pair[1], groupe2 = pair[2],
      test = "t.test", stat = t_res$test_final$statistic, p.value = t_res$test_final$p.value, Transformation = t_res$transform,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    # Wilcoxon
    w_res <- wilcox.test(g1, g2)
    res_areas <- rbind(res_areas , data.frame(
      variable = var, type = "continue", area = "A and B", groupe1 = pair[1], groupe2 = pair[2],
      test = "wilcox", stat = w_res$statistic, p.value = w_res$p.value, Transformation = NA,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    # Kolmogorov-Smirnov
    ks_res <- ks.test(g1, g2)
    res_areas  <- rbind(res_areas, data.frame(
      variable = var, type = "continue", area = "A and B", groupe1 = pair[1], groupe2 = pair[2],
      test = "ks", stat = ks_res$statistic, p.value = ks_res$p.value, Transformation = NA,
      n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
    ))
    
    gg1 <- ggpubr::ggqqplot(data.frame(val=c(g1,g2), Era=rep(pair, c(length(g1), length(g2)))), x="val", color="Era", 
                            title=paste(var, as.character(pair[1]), "vs", as.character(pair[2])))  + labs(color = NULL) +
      annotate("text", 
               x = -3.8, y = Inf, hjust = 0, vjust = 1.5, size = 3.5,
               label = paste0(
                 "Wilcox p = ", signif(w_res$p.value, 3), "\n",
                 "t-test p = ", signif(t_res$test_final$p.value, 3), "\n",
                 "KS p = ", signif(ks_res$p.value, 3)))
    ggsave(file.path(save_dir, paste0("test/areas/",var ,"_area_A.B_statistical_plot_site_presence_of_",as.character(pair[1]) ,"_vs_",as.character(pair[2]) ,".png")), gg1, width = 8, height = 6, dpi = 600)
    ggsave(file.path(save_dir, paste0("test/areas/",var ,"_area_A.B_statistical_plot_site_presence_of_",as.character(pair[1]) ,"_vs_",as.character(pair[2]) ,".pdf")), gg1, width = 8, height = 6)
    pair_name <- paste(pair[1], pair[2], sep = "_")
    areas_figure_list[["Area.A.B"]][[var]][[pair_name]] <- gg1
  }
}

# Compute discrete varaible
for (pair in compare_pairs) {
  g1 <- all_data[all_data$area == "A.B",]  %>% filter(era == pair[1]) %>% pull(!!sym("Palaeosol"))
  g2 <- all_data[all_data$area == "A.B",]  %>% filter(era == pair[2]) %>% pull(!!sym("Palaeosol"))
  
  w_res <- wilcox.test(as.numeric(as.factor(g1)), as.numeric(as.factor(g2)))
  res_areas  <- rbind(res_areas , data.frame(variable = "Palaeosol", type = "discrete", area = "A and B", groupe1 = pair[1], groupe2 = pair[2],
                                             test = "wilcox", stat = w_res$statistic, p.value = w_res$p.value, Transformation = NA,
                                             n1 = length(g1), n2 = length(g2), Normality = NA, Homoscedasticity = NA))
}


# 5.4 Computer one are against the other =======================================

res_areas_diff <- data.frame()
areas_diff_figure_list <- list()
dir.create(file.path(save_dir, "ECDF/areas"))

# Compute continuous variables
for (var in vars) {
  for (period in periods) {
    g1 <- all_data %>% filter(era == period, area == "C") %>% pull(!!sym(var))
    g2 <- all_data %>% filter(era == period, area == "A.B") %>% pull(!!sym(var))
    
    if (length(g1) > 1 && length(g2) > 1) {
      t_res <- t_assumption(g1, g2, var)
      res_areas_diff <- rbind(res_areas_diff, data.frame(
        variable = var, type = "continue", era =  period,
        test = "t.test", stat = t_res$test_final$statistic, p.value = t_res$test_final$p.value, Transformation = t_res$transform,
        n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
      ))
      
      # Wilcoxon
      w_res <- wilcox.test(g1, g2)
      res_areas_diff <- rbind(res_areas_diff, data.frame(
        variable = var, type = "continue", era = period,
        test = "wilcox", stat = w_res$statistic, p.value = w_res$p.value, Transformation = NA,
        n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
      ))
      
      # Kolmogorov-Smirnov
      ks_res <- ks.test(g1, g2)
      res_areas_diff <- rbind(res_areas_diff, data.frame(
        variable = var, type = "continue", era = period, 
        test = "ks", stat = ks_res$statistic, p.value = ks_res$p.value, Transformation = NA,
        n1 = length(g1), n2 = length(g2), Normality = t_res$normal_ok, Homoscedasticity = t_res$variance_equal
      ))
      
      gg1 <- ggpubr::ggqqplot(data.frame(val=c(g1,g2), Type=rep(c("Area C", "Areas A & B"), c(length(g1), length(g2)))), 
                              x="val", color = "Type", title=paste(var, " for ", period)) + labs(color = NULL) +
        annotate("text", 
                 x = -3.8, y = Inf, hjust = 0, vjust = 1.5, size = 3.5,
                 label = paste0(
                   "Wilcox p = ", signif(w_res$p.value, 3), "\n",
                   "t-test p = ", signif(t_res$test_final$p.value, 3), "\n",
                   "KS p = ", signif(ks_res$p.value, 3)))
      
      ggsave(file.path(save_dir, paste0("test/areas/",var ,"_areas_statistical_plot_area_vs_area_for_",period, ".png")), gg1, width = 8, height = 6, dpi = 600)
      ggsave(file.path(save_dir, paste0("test/areas/",var ,"_areas_statistical_plot_area_vs_area_for_",period,".pdf")), gg1, width = 8, height = 6)
      areas_diff_figure_list[[var]][[period]] <- gg1
      
    
        png(file = file.path(save_dir, paste0("ECDF/areas/ECDF_", var, "_areas_", period, ".png")), width = 800, height = 800, res = 120)
        x_vals <- sort(unique(c(g1 , g2)))  
        diffs <- abs(ecdf(g1)(x_vals) - ecdf(g2)(x_vals))  # Diff between two ecdfs
        D <- max(diffs)  
        D_x <- x_vals[which.max(diffs)]  
        plot(ecdf(g1), verticals = TRUE, do.points = FALSE, col.01line = NULL, col = "#00BFC4", xlab = "", main = paste("ECDFs of ",var ," between at", period))
        lines(ecdf(g2), verticals = TRUE, do.points = FALSE, col.01line = NULL, col = "#F8766D")
        
        lines(c(D_x, D_x), c(ecdf(g1)(D_x), ecdf(g2)(D_x)), col = "green4", lty = 2, lwd = 2)
        text(D_x, (ecdf(g1)(D_x) + ecdf(g2)(D_x)) / 2, paste("D =", round(D, 3)), pos = 4, col = "green4")
        
        legend("bottomright", inset = c(0, 0), xpd = TRUE,
               legend = c(paste0("Area C ", period), paste0("Areas A and B ", period), "D max"),
               col = c("#00BFC4", "#F8766D", "green4"),
               lty = c(1, 1, 2), lwd = 2, cex = 0.8, bty = "n")
        
        dev.off()
        
        pdf(file = file.path(save_dir, paste0("ECDF/areas/ECDF_", var, "_areas_", period, ".pdf")))
        x_vals <- sort(unique(c(g1 , g2)))  
        diffs <- abs(ecdf(g1)(x_vals) - ecdf(g2)(x_vals))  # Diff between two ecdfs
        D <- max(diffs)  
        D_x <- x_vals[which.max(diffs)]  
        plot(ecdf(g1), verticals = TRUE, do.points = FALSE, col.01line = NULL, col = "#00BFC4", xlab = "", main = paste("ECDFs of ",var ," between areas at ", period))
        lines(ecdf(g2), verticals = TRUE, do.points = FALSE, col.01line = NULL, col = "#F8766D")
        
        lines(c(D_x, D_x), c(ecdf(g1)(D_x), ecdf(g2)(D_x)), col = "green4", lty = 2, lwd = 2)
        text(D_x, (ecdf(g1)(D_x) + ecdf(g2)(D_x)) / 2, paste("D =", round(D, 3)), pos = 4, col = "green4")
        
        legend("bottomright", inset = c(0, 0), xpd = TRUE,
               legend = c(paste0("Area C ", period), paste0("Areas A and B ", period), "D max"),
               col = c("#00BFC4", "#F8766D", "green4"),
               lty = c(1, 1, 2), lwd = 2, cex = 0.8, bty = "n")
        
        dev.off()
      
    }
  }
}

# Compute discrete variables

for (period in periods) {
  g1 <- all_data %>% filter(era == period, area == "C") %>% pull(!!sym("Palaeosol"))
  g2 <- all_data %>% filter(era == period, area == "A.B") %>% pull(!!sym("Palaeosol"))
  
  if (length(g1) > 1 && length(g2) > 1) {
    
    w_res <- wilcox.test(as.numeric(as.factor(g1)), as.numeric(as.factor(g2)))
    res_areas_diff<- rbind(res_areas_diff, data.frame(variable = "Palaeosol", type = "discrete", era = period,
                                                                   test = "wilcox", stat = w_res$statistic, p.value = w_res$p.value, Transformation = NA,
                                                                   n1 = length(g1), n2 = length(g2), Normality = NA, Homoscedasticity = NA))
  }
}



# 5.5 Summarize results and export =============================================

res_areas_pval <- res_areas %>%
  select(variable, test, groupe1, groupe2, p.value)

res_areas_diff_pval <- res_areas_diff %>%
  select(variable, test, era, p.value)

write.table(res_areas, file.path(save_dir, "Areas_statistics_presence_vs_presence.csv"), sep =";", row.names = FALSE)
write.table(res_areas_diff, file.path(save_dir,"Areas_statistics_areas_vs_areas.csv"), sep =";", row.names = FALSE)
write.table(res_areas_pval, file.path(save_dir,"Areas_simplified_statistics_presence_vs_presence.csv"), sep =";", row.names = FALSE)
write.table(res_areas_diff_pval, file.path(save_dir,"Areas_simplified_statistics_areas_vs_areas.csv"), sep =";", row.names = FALSE)
save(areas_plot, areas_figure_list, areas_diff_figure_list, file = file.path(save_dir, "save/Areas_figures.RData"))

# 5.6 Computer odds ratio per areas ============================================

all_data$type <- as.numeric(as.factor(all_data$area))
all_data$type <- ifelse(all_data$type == 1, 0,
                  ifelse(all_data$type == 2, 1, all_data$type))


all_data$SQI_scaled <- scale(all_data$SQI)
all_data$Iprod_actual_scaled <- scale(all_data$Iprod_actual)
all_data$Iprod_potential_scaled <- scale(all_data$Iprod_potential)
all_data$Water_dis_scaled <- scale(all_data$Water_dis)

model_multi <- glm(
  type ~ SQI_scaled + Iprod_actual_scaled + Iprod_potential_scaled + Water_dis_scaled,
  family = binomial,
  data = all_data
)
summary(model_multi)
odds <- as.data.frame(exp(cbind(OR = coef(model_multi),
          confint(model_multi))))

colnames(odds) <- c("OR", "IC_inf", "IC_sup")
odds

write.table(odds, file.path(save_dir, "Areas_odds.txt"))

odds <- odds[-1,]
odds$categories <- c("SQI", "Iprod actual", "Iprod potential", "Distance to water")


odds$significant <- ifelse(odds$IC_inf > 1 | odds$IC_sup < 1, "Yes", "No")


gg1 <-ggplot(odds, aes(x = OR, y = categories, color = significant)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_point(size = 4) +
  geom_errorbarh(aes(xmin = IC_inf, xmax = IC_sup), height = 0.2) +
  scale_color_manual(values = c("No" = "gray60", "Yes" = "steelblue")) +
  labs(title = "Odds Ratios between Selemani and\nSilopi-Zakho Plain",
       x = "Odds Ratio",
       y = "",
       color = "Significant") +
  theme_minimal()

gg1
ggsave(file.path(save_dir, "Areas_odds.png"), gg1, width = 8, height = 6, dpi = 600)
ggsave(file.path(save_dir, "Areas_odds.pdf"), gg1, width = 8, height = 6)
