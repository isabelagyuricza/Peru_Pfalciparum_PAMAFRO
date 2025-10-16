################################################################################
######### Processing the South America WGS + MIP IBC2F Peru VCF data ###########
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 5/22/2024

################ Updated on 10/03/2024 to include Guyana samples ###############

###### Updated on 10/31/2024 with update to the deletion calling method ########
# which considers now an additional threshold of 5 reads to map to the hrp2/3 region

###### Updated on 5/12/2025 to include the full Peruvian data from #############
#                         Cayetano + NAMRU (n = 1,215) 

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries
library(vcfR)
library(tidyverse)

# Loading metadata from genotype data for Peru MIPs
data_Peru <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/extracted_genotype_table.csv") %>% 
  select(Indiv, year, province) %>% 
  rename(Year = year,
         HealthCenter = province) %>% 
  mutate(Country = "Peru") %>% 
  unique()

# Now, mapping Guyana sample names to Guyana ENA values
ena_map <- read.csv("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Data/Guyana_SRA_metadata.csv") %>%
  select(Sample_accession, Sample)

metadata_Guy <- read.csv("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Data/Guyana_metadata.csv") %>% 
  filter(Species == "P. falciparum") %>% 
  select(Sample, Month.year.sampled, Location..level.1.) %>% 
  mutate(Sample = gsub("Pf_","",Sample)) %>% 
  
  inner_join(ena_map, by = "Sample") %>% 
  rename(Indiv = Sample, 
         Year = Month.year.sampled,
         HealthCenter = Location..level.1.,
         ENA = Sample_accession) %>% 
  mutate(Country = "Guyana") %>% 
  mutate(Year = str_split(Year, pattern = "/", simplify = TRUE)[,2]) %>% 
  # There are 5 samples with missing year info, excluding them
  filter(Year != "NA") %>% 
  select(Indiv, ENA, Country, HealthCenter, Year)

rm(ena_map)

# Now, reading the annotation from Pf7
annot_Pf7 <- read.csv("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Data/pf7_SA_metadata.csv") %>% 
  select(Sample, ENA, Country, Admin.level.1, Year) %>% 
  rename(Indiv = Sample, 
         HealthCenter = Admin.level.1)

# Combining genotype annotation
annot <- rbind(
  metadata_Guy, 
  annot_Pf7,
  data_Peru %>% 
    mutate(ENA = NA) %>% 
    select(Indiv, ENA, Country, HealthCenter, Year)
) 

# Loading Pf7 + Guyana processed vcf (previously merged with IBC2F MIPs).
vcf <- read.vcfR("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Data/Pf7_Guyana_Peru_final_processed.vcf.gz")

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
long <- long %>% 
  mutate(gt_GT = ifelse(gt_GT == "0/0","0",
                        ifelse(gt_GT == "0/1","0.5",
                               ifelse(gt_GT == "1/1","1",
                                      NA)))) %>% 
  mutate(Indiv = ifelse(grepl("-Peru-NAMRU-Cayetano-1",Indiv),
                        gsub("-Peru-NAMRU-Cayetano-1","",Indiv),
                        Indiv)) %>% 
  select(CHROM, POS, Indiv, gt_GT)

# Creating variable to be able to merge with genotype data
annot <- annot %>% 
  mutate(
    Indiv_temp = ifelse(
      Indiv %in% unique(long$Indiv), Indiv,
      ifelse(
        ENA %in% unique(long$Indiv), ENA,
        NA
      )))

long_annot <- long %>% 
  inner_join(
    annot,
    by = c('Indiv' = 'Indiv_temp')) %>% 
  select(CHROM, POS, Indiv.y, ENA, gt_GT, Country, HealthCenter, Year) %>% 
  rename(Indiv = Indiv.y)

# Counting the amount of NAs per sample in Pf7
long_annot %>% 
  group_by(Indiv) %>% 
  summarise(prop_missing = mean(is.na(gt_GT))) %>% 
  ungroup() %>% 
  arrange(desc(prop_missing)) 

# We don't see samples with more than 50% missingness overall, that's good. 

# Filtering to keep only SNPs with GT data for more than 50% of the samples

snps_to_keep <- long_annot %>% 
  mutate(SNP_pos = paste(CHROM, POS, sep = "_")) %>% 
  group_by(SNP_pos) %>% 
  summarise(prop_missing = mean(is.na(gt_GT))) %>% 
  filter(prop_missing < 0.5) %>% 
  select(SNP_pos) %>% 
  unlist()

long_annot <- long_annot %>% 
  mutate(SNP_pos = paste(CHROM, POS, sep = "_")) %>% 
  filter(SNP_pos %in% snps_to_keep) %>% 
  select(-SNP_pos)

snps_to_keep <- data.frame(
  CHROM = str_split(snps_to_keep, pattern = "_", simplify = TRUE)[,1],
  POS = str_split(snps_to_keep, pattern = "_", simplify = TRUE)[,2]
)

# Saving the extracted WGS + MIP data 
write.csv(long_annot, 
          file = "pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Results/SA_extracted_genotype_table.csv",
          row.names = FALSE)

# Filtering the vcf file

# Creating combined keys from VCF data
vcf_keys <- paste(vcf@fix[,1], vcf@fix[,2])

# Creating combined keys from positions to keep
positions_keys <- paste(snps_to_keep$CHROM, snps_to_keep$POS)

# Creating the filter
vcf_filter <- vcf_keys %in% positions_keys

filtered_vcf <- vcf[vcf_filter,]

rm(vcf_filter, vcf_keys, positions_keys)

# Renaming the samples to match the annotation
# Extract the sample names from the VCF file
sample_names <- colnames(filtered_vcf@gt)[-1]

annot <- annot %>% 
  mutate(Indiv_temp = ifelse(Country == "Peru" & 
                               !grepl("ERR|PP0", Indiv_temp),
                             paste0(Indiv_temp,"-Peru-NAMRU-Cayetano-1"),
                             Indiv_temp))

# Create a named vector for mapping old sample names to new sample names
name_mapping <- setNames(annot$Indiv, annot$Indiv_temp)

# Map the old sample names to new sample names
new_sample_names <- name_mapping[sample_names]

# Replace the old sample names with new sample names in the VCF
colnames(filtered_vcf@gt)[-1] <- new_sample_names

# Some of the names are NAs because they are not included in the annot. 
# Removing them since we only want data for which we have annotation

filtered_vcf@gt <- filtered_vcf@gt[, !is.na(colnames(filtered_vcf@gt))]

# Saving the new vcf
write.vcf(filtered_vcf,
          file = "pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Results/SA_final_filtered.vcf.gz")