################################################################################
##################### Mapping the samples into Peru  ###########################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 4/25/2025

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Load libraries
library(sf)
library(tidyverse)

# Read metadata and calculate sample proportion for each province
metadata_prov <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/processed_metadata.csv") |>
  mutate(province = toupper(province)) |> 
  # According to Luis Cabrera, the Atalaya was named as province incorrectly. 
  # This is actually Atalaya community in Maynas province..
  mutate(province = ifelse(province == "MARISCAL RAMÓN CASTILLA",
                                  "MARISCAL RAMON CASTILLA",
                                  province)) |> 
  group_by(province) |>
  tally() |>   # count samples per province
  ungroup() |>
  mutate(
    total_samples = sum(n),
    prop = n / total_samples)

# Read the shapefile provided by Zach Popkin-Hall to have the background
# of Peru map with the boundaries by regions.
peru_map_background <- st_read("pfhrp_deletion/South_America_project/Dionicia_samples/Data/gadm41_PER_shp/gadm41_PER_1.shp") 

# Read the most recent shape file, with geographic coordinates of the provinces
# we have in our study
provinces <- st_read("pfhrp_deletion/South_America_project/Dionicia_samples/Data/loreto censo 2017 inei geogpsperu/LORETO.shp") |>
  group_by(PROVINCIA) |> 
  summarise(geometry = st_union(geometry))

# Join metadata to province points
# Check your provinces shapefile to see the correct name field:
# names(provinces)

joined <- left_join(provinces, metadata_prov, by = c("PROVINCIA" = "province"))

# Group by province and summarize into one geometry ---
province_polygons <- joined |>
  filter(!is.na(prop))

# Calculating province centroids and extracting their coordinates
province_centroids <- province_polygons %>%
  st_centroid() %>%
  mutate(
    lon = st_coordinates(.)[, 1],
    lat = st_coordinates(.)[, 2]
  ) %>%
  arrange(desc(prop)) %>% 
  mutate(
    label_province = case_when(
      PROVINCIA == "MAYNAS" ~ 1,
      PROVINCIA == "LORETO" ~ 2,
      PROVINCIA == "ALTO AMAZONAS" ~ 3,
      PROVINCIA == "REQUENA" ~ 4,
      PROVINCIA == "DATEM DEL MARAÑON" ~ 5,
      PROVINCIA == "MARISCAL RAMON CASTILLA" ~ 6
    )
  )

# Plotting sampling locations with point area proportional to sample contribution
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/sample_sites_proportion.pdf",
    width = 4, height = 4)

ggplot() +
  geom_sf(data = peru_map_background, fill = "lightgrey", color = "grey33") +
  geom_point(data = province_centroids,
             aes(x = lon, y = lat, size = prop),
             color = "#D91023", alpha = 0.8) +
  geom_text(data = province_centroids,
            aes(x = lon, y = lat, label = label_province),
            vjust = -1, size = 3) +
  scale_size_area(
    name = "Proportion of samples",
    max_size = 15,
    breaks = c(0.001, 0.01, 0.05, 0.25, 0.50, 0.95),
    labels = scales::percent
  ) +
  theme_minimal() +
  coord_sf() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank()
  )

dev.off()

# Plotting number of samples per year
metadata <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/processed_metadata.csv") |>
  group_by(year) |>
  tally() 

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/sample_year_counts.pdf",
    width = 5, height = 3)

metadata |> 
  mutate(year = factor(year, levels = sort(year))) |> 
  ggplot(aes(x = year, y = n)) +
  scale_y_continuous(
    breaks = c(0, 50, 100, 150, 200, 250, 300)
    )  +
  geom_bar(stat = "identity", fill = "#D91023") +
  labs(x = "Year", y = "Number of samples") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()
  
  