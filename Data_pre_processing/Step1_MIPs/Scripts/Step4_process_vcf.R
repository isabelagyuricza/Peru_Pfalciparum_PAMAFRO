################################################################################
############### Processing IBC2F vcf data from MIPtools ########################
########### (documentation from the workshop in Ethiopia #######################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 3/13/2025

################################################################################
# Updated on 3/21/25 to include new metadata with hrp23 calls

################################################################################
# Updated on 4/29/25 to include new metadata with hrp23 calls

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries
library(vcfR)
library(tidyverse)

# First, reading and checking vcf file output from MIP analysis. 
vcf <- read.vcfR("pfhrp_deletion/South_America_project/Dionicia_samples/Results/IBC2F_MIPs/combined_data/processed_variants.vcf.gz")

# Now, reading the metadata 
annot <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/processed_metadata.csv")

loci <- vcf@fix[,1:2] %>%
  tibble::as_tibble() %>%
  dplyr::mutate(POS = as.numeric(POS),
                Key = 1:dplyr::n()) %>%
  dplyr::select(c("CHROM", "POS", "Key"))

# tidy up the data to long format
long <- vcf %>%
  vcfR::extract_gt_tidy()

# combine the loci information
long <- long %>% 
  full_join(loci, by = "Key") %>%
  # don't need Key anymore
  dplyr::select(-"Key")

# Combining genotype data with annotation
long_annot <- long %>% 
  mutate(gt_GT = ifelse(gt_GT == "0/0","0",
                        ifelse(gt_GT == "0/1","0.5",
                               ifelse(gt_GT == "1/1","1",
                                      NA)))) %>% 
  select(CHROM, POS, Indiv, gt_GT) %>% 
  mutate(Indiv = str_replace(Indiv, "-Peru-NAMRU-Cayetano-(\\d+)", "")) %>% 
  inner_join(annot, by = c("Indiv" = "sample_code"))

# Calculating NAs distribution across samples 
check_na <- long_annot %>% 
  group_by(Indiv) %>% 
  summarise(prop_missing = mean(is.na(gt_GT))) %>% 
  ungroup()

check_na %>% 
  filter(prop_missing > 0.5) %>% 
  select(Indiv) %>% 
  unlist()

# All the samples have data for more than 50% of the SNPs

# Saving processed genotype data
write.csv(long_annot, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/extracted_genotype_table.csv",
          row.names = FALSE)

# Generating WSAF data from genotype data

long_annot <- long_annot %>% 
  unite(col = "CHROM", CHROM, POS, sep = "_") %>% 
  select(CHROM, Indiv, gt_GT) %>% 
  # Change NAs to -1
  mutate(gt_GT = ifelse(is.na(gt_GT),-1, gt_GT)) %>% 
  pivot_wider(names_from = "CHROM", values_from = gt_GT) %>% 
  column_to_rownames("Indiv") %>% 
  as.matrix()

# extract coverage and counts matrices
coverage <- t(vcfR::extract.gt(vcf, element = "DP", 
                               as.numeric = TRUE))
counts_raw <- t(vcfR::extract.gt(vcf, 
                                 element = "AD"))
counts <- vcfR::masplit(counts_raw, 
                        record = 1, 
                        sort = FALSE,
                        decreasing = FALSE)

wsaf <- counts / coverage

rm(counts, coverage, counts_raw)

wsaf_new <- wsaf

wsaf_new <- wsaf_new %>% 
  data.frame() %>% 
  rownames_to_column("Sample") %>% 
  mutate(Sample = str_replace(Sample, "-Peru-NAMRU-Cayetano-(\\d+)", "")) %>% 
  # Keep only samples on the processed genotype data
  filter(Sample %in% rownames(long_annot)) %>% 
  column_to_rownames("Sample") %>% 
  as.matrix()

# Where allele is the homozygous reference (gt == 0), we have a within allele 
# frequency of 1 because all the reads came from the reference, whereas where 
# allele is homozygous alternative (gt == 1), we have an allele frequency of 0
# because none of the counts came from the reference
wsaf_new[(long_annot == 0)] <- 1
wsaf_new[(long_annot == 1)] <- 0

# Saving wsaf data 
write.csv(wsaf_new, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/wsaf_combined.csv",
          row.names = TRUE)
