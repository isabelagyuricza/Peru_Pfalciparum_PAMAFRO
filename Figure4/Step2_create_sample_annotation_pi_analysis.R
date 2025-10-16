################################################################################
############## Creating metadata for nucleotide diversity  #####################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 4/30/2025

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries 
library(tidyverse)

# Read metadata and calculate sample proportion for each province
metadata_final <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/processed_metadata.csv")

# Loading samples with enough coverage
kept <- read.table("pfhrp_deletion/South_America_project/Dionicia_samples/Results/samples_to_keep_IBC2F.txt",
                   header = FALSE)

annot <- metadata_final %>%
  select(sample_code, year) %>%
  # Adding this back to sample_code to match VCF
  mutate(sample_code = paste0(sample_code, "-Peru-NAMRU-Cayetano-1")) %>% 
  filter(sample_code %in% kept$V1) %>%
  unique() %>%
  # I need at least 18 samples per group (the lowest number we have that is 
  # closer to 20, which was what Parul Johri suggested, and so I am grouping the 
  # years that have fewer samples
  mutate(year_group = ifelse(year %in% c(2006, 2008, 2009, 2010),
                             "2006-2010",
                             ifelse(year %in% c(2011, 2012),
                                    "2011-2012",
                                    year))) %>%
  select(sample_code, year_group)

write.table(annot, "pfhrp_deletion/South_America_project/Dionicia_samples/Results/samples_per_year_group.tsv",
            row.names = FALSE,
            quote = FALSE, 
            sep = "\t",
            col.names = FALSE)

# # Now, let's keep only samples with enough coverage and then sample 18 random 
# samples of each year group to test keeping the sample size the same across 
# year groups

set.seed(2025)

annot <- annot %>%
  filter(sample_code %in% kept$V1) %>%
  group_by(year_group) %>%
  slice_sample(n = 18) %>%
  ungroup()

write.table(annot, "pfhrp_deletion/South_America_project/Dionicia_samples/Results/samples_per_year_group_subset.tsv",
            row.names = FALSE,
            quote = FALSE, 
            sep = "\t",
            col.names = FALSE)