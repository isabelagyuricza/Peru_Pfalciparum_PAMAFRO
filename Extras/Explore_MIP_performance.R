################################################################################
############## Compare MIP data from IBC2F and HRP panels ######################

# Isabela Gerdes Gyuricza - Parr Lab
# 6/21/2026

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Loading libraries 
library(tidyverse)

# Setting working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading medatata
metadata <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/processed_metadata.csv")

repool_ibc <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/IBC2F_MIPs/combined_data/repool_genome_Cayetano.csv") %>% 
  select(Sample.ID, sample_name, Read.Count, UMI.Count) %>% 
  rename(sample_ID = Sample.ID, 
         read_count = Read.Count, 
         umi_count = UMI.Count) %>% 
  # Getting rid of "NA" samples from the MIPs that came from empty DNA wells
  filter(!grepl("NA",sample_name)) %>% 
  filter(!grepl("3D7|NTC|NTP", sample_name)) %>% 
  # Fixing a typo in the MIP sheet (MDO should be MDP)
  mutate(sample_name = ifelse(grepl("^MDO", sample_name),
                              gsub("MDO","MDP",sample_name),
                              sample_name),
         sample_ID = ifelse(grepl("^MDO", sample_ID),
                            gsub("MDO","MDP",sample_ID),
                            sample_ID)) %>% 
  # Fixing a typo that Ablah and I had identified in the DNA plate maps
  mutate(sample_name = ifelse(sample_name == "MDP4496",
                              "MDP4996",
                              sample_name),
         sample_ID = ifelse(grepl("MDP4496", sample_ID),
                            gsub("MDP4496", "MDP4996", sample_ID),
                            sample_ID),
         umi_count = as.numeric(umi_count)) %>% 
  mutate(normalized_coverage = round(umi_count/2128,2),
         panel = "IBC2F") %>% 
  filter(!sample_name == "")

repool_hrp_new <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/repool_hrp_Cayetano.csv") %>% 
  select(Sample.ID, sample_name, Read.Count, UMI.Count) %>% 
  rename(sample_ID = Sample.ID, 
         read_count = Read.Count, 
         umi_count = UMI.Count) %>% 
  mutate(umi_count = as.numeric(umi_count)) %>% 
  filter(!grepl("3D7|HB3|DD2|NTC|NTP", sample_name))

repool_hrp_old <- rbind(
  read.csv("pfhrp_deletion/South_America_project/MIPs/Output/Repool_Analysis_v2/analysis_no_jupyter_HRP/repool_hrp_NAMRU.csv") %>% 
  select(Sample.ID, sample_name, Read.Count, Barcode.Count) %>% 
  rename(sample_ID = Sample.ID, 
         read_count = Read.Count, 
         umi_count = Barcode.Count) %>% 
  mutate(umi_count = as.numeric(umi_count)) %>% 
  filter(!grepl("3D7|HB3|DD2|NTC|NTP", sample_name)),
    read.csv("pfhrp_deletion/South_America_project/MIPs/Output/Repool_Analysis_v2/analysis_no_jupyter_HRPF/repool_hrpf_NAMRU.csv") %>% 
      select(Sample.ID, sample_name, Read.Count, Barcode.Count) %>% 
      rename(sample_ID = Sample.ID, 
             read_count = Read.Count, 
             umi_count = Barcode.Count) %>% 
      mutate(umi_count = as.numeric(umi_count)) %>% 
      filter(!grepl("3D7|HB3|DD2|NTC|NTP", sample_name))
  )  %>%
  group_by(sample_name) %>%
  slice_max(umi_count, n = 1, with_ties = FALSE) %>%
  ungroup()

common_samples <- intersect(repool_hrp_old$sample_name, repool_hrp_new$sample_name)

repool_hrp_new <- repool_hrp_new %>% 
  filter(!sample_name %in% common_samples)

repool_hrp <- rbind(
  repool_hrp_old, repool_hrp_new
) %>% 
  mutate(normalized_coverage = round(umi_count/273,2),
         panel = "HRP")

rm(repool_hrp_new, repool_hrp_old, common_samples)

# Combine both panels 

repool <- rbind(
  repool_ibc, 
  repool_hrp
) %>% 
  filter(!sample_name %in% c("563","651","669","102014016","102030016")) 
# Remove the duplicates for now

data_cor <- repool %>% 
  select(sample_name, umi_count, panel) %>% 
  pivot_wider(names_from = "panel", values_from = "umi_count") %>% 
  inner_join(metadata, by = c("sample_name" = "sample_code")) %>% 
  mutate(parasitemia_group = ifelse(parasitemia >= 0 & parasitemia <= 10, 
                                    "0-10",
                                    ifelse(parasitemia > 10 & parasitemia <= 100,
                                           "10-100",
                                           ifelse(parasitemia > 100 & parasitemia <= 1000,
                                                  "100-1K",
                                                  ifelse(parasitemia > 1000 & parasitemia <= 10000,
                                                         "1K-10K",
                                                         ifelse(parasitemia > 10000 ,
                                                                "> 10K",
                                                                NA)))))) %>% 
  mutate(parasitemia_group = factor(parasitemia_group, levels = c("0-10","10-100",
                                                                  "100-1K","1K-10K",
                                                                  "> 10K"))) %>% 
  mutate(project_name = factor(project_name, levels = c("artekin","pamafro","find",
                                                        "circulo estudio corto","NAMRU")))

# Is there a correlation between parasite density and year?
data_cor %>%
 filter(!is.na(parasitemia), parasitemia > 0) %>%
  ggplot(aes(factor(year), parasitemia)) +
  geom_boxplot() +
  scale_y_log10()

# Aside from 2015, years seem to have a median parasite density of 10,000. 

# What explains HRP coverage?
model_std <- lm(
  scale(log10(HRP + 0.001)) ~
    scale(log10(parasitemia + 1)) +
    scale(year),
  data = data_cor
)

summary(model_std)

# Exploring plots
ggplot(data_cor,
       aes(x = log10(parasitemia + 1),
           y = log10(HRP + 0.001))) +
  geom_point(alpha = 0.5) +
  labs(x = "log10(Parasite density)",
       y = "log10(Normalized HRP coverage)") +
  theme_bw()

ggplot(data_cor,
       aes(x = as.factor(year),
           y = log10(HRP + 0.001))) +
  geom_boxplot() +
  labs(x = "Year",
       y = "log10(Normalized HRP coverage)") +
  theme_bw()

# What explain IBC2F coverage?
model_std <- lm(
  scale(log10(IBC2F + 0.001)) ~
    scale(log10(parasitemia + 1)) +
    scale(year),
  data = data_cor
)

summary(model_std)

# Exploring plots
ggplot(data_cor,
       aes(x = log10(parasitemia + 1),
           y = log10(IBC2F + 0.001))) +
  geom_point(alpha = 0.5) +
  labs(x = "log10(Parasite density)",
       y = "log10(Normalized HRP coverage)") +
  theme_bw()

ggplot(data_cor,
       aes(x = as.factor(year),
           y = log10(IBC2F + 0.001))) +
  geom_boxplot() +
  labs(x = "Year",
       y = "log10(Normalized HRP coverage)") +
  theme_bw()