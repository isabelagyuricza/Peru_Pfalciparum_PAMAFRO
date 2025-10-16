################################################################################
########################### Deletions by year ##################################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 3/21/2025

################################################################################
# Updated on 4/29/25 to include new metadata with hrp23 calls

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries
library(tidyverse)
library(MIPanalyzer)


# Now, reading the metadata 
annot <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/processed_metadata.csv")

data_freq <- annot %>%
  mutate(Genotype = ifelse(is.na(Genotype),
                           "Indetermined",
                           Genotype)) %>% 
  select(sample_code, Genotype, year) %>%
  group_by(year, Genotype) %>%
  tally() %>% 
  mutate(Proportion = n/sum(n)) %>% 
  ungroup() %>% 
  mutate(Genotype = factor(Genotype, levels = c("Double deleted",
                                                "hrp2 deleted only",
                                                "hrp3 deleted only",
                                                "Wild-type",
                                                "Indetermined")))

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/genotype_by_year.pdf",
    width = 8, height = 8)

plot1 <- data_freq %>%
  mutate(year = factor(year, levels = sort(unique(year)))) %>% 
 ggplot(aes(x = year, y = Proportion, fill = Genotype)) +
  geom_bar(stat="identity") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("Double deleted" = "#810f7c",
                               "hrp2 deleted only" = "#fa9fb5",
                               "hrp3 deleted only" = "#3690c0",
                               "Wild-type" = "#CEB175",
                               "Indetermined" = "gray23"),
                    drop = FALSE) 

plot2 <- data_freq %>%
  ggplot(aes(x = year, y = Proportion, color = Genotype)) +
  geom_point(size = 3, alpha = 0.6) +
  geom_line(position = "identity", alpha = 0.5) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_color_manual(values = c("Double deleted" = "#810f7c",
                               "hrp2 deleted only" = "#fa9fb5",
                               "hrp3 deleted only" = "#3690c0",
                               "Wild-type" = "#CEB175",
                               "Indetermined" = "gray23"),
                    drop = FALSE) +
  scale_x_continuous(
    breaks = c(2003, 2004, 2005, 2006, 2007, 2008,
               2009, 2010, 2011, 2012, 2013, 2014,
               2015, 2016, 2017, 2018)
  ) 

cowplot::plot_grid(plot1, plot2, ncol = 1)

dev.off()

# For supplemental figure, how many of these samples of each genotype were captured
# by MIP sequencing? 
# Loading samples present in the genotype data 

genotype_data <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/extracted_genotype_table.csv") %>% 
  select(Indiv) %>% 
  unique() %>% 
  rename(sample_code = Indiv) %>% 
  mutate(captured = TRUE)

df <- annot %>% 
  mutate(Genotype = ifelse(is.na(Genotype),
                           "Indetermined",
                           Genotype)) %>% 
  filter(Genotype != "Indetermined") %>% 
  left_join(genotype_data) %>% 
  mutate(captured = ifelse(is.na(captured), FALSE, TRUE)) %>% 
  group_by(Genotype, year, captured) %>% 
  tally() %>% 
  mutate(Proportion = n/sum(n)) %>% 
  ungroup() %>% 
  mutate(Genotype = factor(Genotype, levels = c("Double deleted",
                                                "hrp2 deleted only",
                                                "hrp3 deleted only",
                                                "Wild-type")))

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/coverage_by_genotype.pdf",
    width = 6, height = 3.5)

df %>%
  mutate(year = factor(year, levels = sort(unique(year)))) %>% 
  ggplot(aes(x = year, y = Proportion, fill = captured)) +
  geom_bar(stat="identity") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~ Genotype, ncol = 2) +
  scale_fill_manual(values = c("#bababa","#404040"))

dev.off()
