#################################################################################
##################### Processing the final metadata  ###########################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 1/17/2025

################################################################################
# Updated on 1/29/25 to include changes on collection dates from the circulos
# project

################################################################################
# Updated on 3/08/25 to merge this metadata with metadata from previous NAMRU
# samples

################################################################################
# Updated on 3/21/25 to merge this metadata with metadata from previous NAMRU
# samples and include hrp23 calls

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries 
library(tidyverse)
library(lubridate)

# Load updated data sent by Luis Cabrera where collection dates from the circulos
# project were corrected. 

circulos <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/Samples_Parr_HRP_280125_updated.csv") %>% 
  filter(name_proy == "circulo estudio corto") %>% 
  select(-contains("X")) %>% 
  rename(sample_code = cod_mues, 
         project_name = name_proy,
         collection_date = fec_mues,
         parasitemia = par) %>% 
  mutate(changes_made = NA,
         note = NA)

metadata <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/Final_Samples_Parr_HRP_metadata.csv") %>% 
  rename(sample_code = cod_mues, 
         project_name = name_proy,
         collection_date = fec_mues,
         parasitemia = par,
         changes_made = Changes.Made,
         parasitemia = par,
         note = OG) %>% 
  filter(project_name != "circulo estudio corto")

metadata <- rbind(
  metadata,
  circulos
) %>% 
  # There is a province that is incorrectly assigned as Atalaya. This is actually
  # Atalaya COMMUNITY in the Maynas province. 
  mutate(province = ifelse(province == "Atalaya",
                           "Maynas",
                           province)
  )

metadata <- metadata %>% 
  mutate(sample_code = toupper(sample_code),
         collection_date = ifelse(sample_code == "16",
                                  "15/8/2003",
                                  collection_date)) %>% 
  # There are 2 collection dates in August for sample 16. Changing it to the latest
  # one to avoid duplicates. It shouldn't matter here because they are in the same
  # month but 2 weeks apart. 
  mutate(parasitemia = ifelse(parasitemia == "Negative" | parasitemia == "negative",
                              0, 
                              ifelse(parasitemia > 5e+06, # biologically, parasitemia cannot
                                     # be higher than 5 million (total number of red blood cells)
                                     NA,
                                     parasitemia))) %>% 
  mutate(parasitemia = as.numeric(parasitemia)) %>% 
  mutate(sample_code = ifelse(grepl("^PE03F02", sample_code), 
                              gsub("_","-", sample_code),
                              sample_code)) %>% 
  filter(sample_code != "MDP6282") %>% # This is vivax according to Hugo, exclude it.
  mutate(collection_date = dmy(collection_date)) %>% 
  arrange(year) %>% 
  unique() %>% 
  mutate(note = ifelse(sample_code == "16",
                       "Uncertain day of collection",
                       note)) # Adding info about sample 16 for record. 

# Load metadata for previous samples 
previous_metadata <- read.csv("pfhrp_deletion/South_America_project/Lab_Work/Results_6_29_23/qPCR_deletion_calls.csv") %>%
  # Have to use some data to keep only samples that we have sequencing data for
  select(Code) %>%
  unique() %>%
  inner_join(
    # This is the "full" metadata that include other samples as well
    read.csv("pfhrp_deletion/South_America_project/Comprehensive_metadata_Peru_MDP.csv") %>% 
      select(Jeffs_Code, Enrolment_date, HealthCenter, Asexual_parasitemia),
    by = c("Code" = "Jeffs_Code")) %>% 
  # Removing the samples that we already have annotation for
  filter(!Code %in% metadata$sample_code) %>%
  mutate(project_name = "NAMRU") %>% 
  rename(sample_code = Code) %>% 
  inner_join(
    # Including additional information from Hugo for these samples
    read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/metadata_from_Hugo.csv",
             na.strings = "")
  ) %>% 
  # Transforming annotation from Hugo into annotation from Luis
  mutate(collection_date = ifelse(is.na(collection_date), Enrolment_date, collection_date),
         community = ifelse(is.na(community), HealthCenter, community),
         parasitemia = Asexual_parasitemia) %>% 
  mutate(community = ifelse(community == "P.S. Padrecocha",
                            "Padrecocha",
                            ifelse(community == "HAI",
                                   "Hospital de Apoyo Iquitos",
                                   community))) %>% 
  mutate(region = "Loreto",
         province = "Maynas",
         district = ifelse(community == "Padrecocha",
                           "Punchana",
                           "Iquitos")) %>% 
  # Standardizing the dates
  mutate(dmy_parsed = dmy(collection_date),  # Parse as dmy
         mdy_parsed = mdy(collection_date)) %>% 
  mutate(collection_date = coalesce(dmy_parsed, mdy_parsed)) %>% 
  rename(HRP2 = HRP2.del, 
         HRP3 = HRP3.del) %>% 
  select(sample_code, project_name, collection_date, year, region, province, 
         district, community, parasitemia, hrp_genotyping, HRP2, HRP3) %>% 
  mutate(year = year(collection_date), 
         PF3D7_081700 = NA, 
         PF3D7_081900 = NA, 
         PF3D7_1372100 = NA, 
         PF3D7_1372400 = NA, 
         changes_made = NA, 
         note = NA)

# # Saving the above to paste into metadata and ask Hugo for the information
# write.csv(previous_metadata, file = "pfhrp_deletion/South_America_project/Dionicia_samples/Data/NAMRU_samples.csv",
#           row.names = FALSE)

# Now, saving these processed metadata with the previous NAMRU samples

metadata <- rbind(
  metadata, 
  previous_metadata
) %>% 
  arrange(year)

# Now, let's include deletion status based on qPCR data
deletion_status <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_qPCR/hrp_qpcr_calls.csv")

# Fixing some names to merge with metadata and removing samples with duplicated
# names

deletion_status <- deletion_status %>% 
  # These are duplicated samples that we do not want to keep in our dataset
  filter(!sample_name %in% c("563","651","669","102014016","102030016")) %>% 
  mutate(sample_name = ifelse(grepl("^PE03F02", sample_name), 
                              gsub("_","-", sample_name),
                              sample_name))

metadata <- metadata %>% 
  # Keeping all the samples that we have metadata for
  full_join(deletion_status %>% 
              select(sample_name, Final_genotype),
            by = c("sample_code" = "sample_name")) %>% 
  rename(qPCR_Genotype = Final_genotype) %>% 
  # Let's transform everything that was not reliable into NA
  mutate(qPCR_Genotype = ifelse(qPCR_Genotype
                                %in% 
                                  c("Invalid - insufficient DNA",
                                    "Possible deletion - manual review required",
                                    "CT < 15, possible artifact"),
                                NA,
                                qPCR_Genotype)) %>% 
  mutate(PCR_Genotype = ifelse(HRP2 == 1 & HRP3 == 1, 
                               "Wild-type",
                               ifelse(HRP2 == 0 & HRP3 == 1, 
                                      "hrp2 deleted only",
                                      ifelse(HRP2 == 1 & HRP3 == 0, 
                                             "hrp3 deleted only",
                                             ifelse(HRP2 == 0 & HRP3 == 0, 
                                                    "Double deleted",
                                                    NA))))) %>% 
  select(sample_code, project_name, collection_date, year, region, province, 
         district, community, parasitemia, hrp_genotyping, HRP2, HRP3, 
         qPCR_Genotype, PCR_Genotype) %>%   
  # There is a sample with no year info, for some reason
  filter(!is.na(year)) %>% 
  mutate(qPCR_data_present = ifelse(
    !is.na(qPCR_Genotype), TRUE, FALSE),
    PCR_data_present = ifelse(
      !is.na(PCR_Genotype), TRUE, FALSE),
    Data_match = ifelse(
      qPCR_Genotype == PCR_Genotype, TRUE, FALSE))

# We are using our qPCR results as gold standard, and so if the genotypes don't
# match, I am using my results to replace the PCR from Cayetano Peru. 
metadata <- metadata %>% 
  mutate(PCR_Genotype = ifelse(
    # If we were not able to genotype by qPCR at UNC, leave PCR genotype from Peru as is
    qPCR_data_present == FALSE,
    PCR_Genotype,
    ifelse(
      # If we do have valid genotype from qPCR UNC AND from PCR Peru AND they don't match
      # use qPCR genotype from UNC as gold standard.
      qPCR_data_present == TRUE & PCR_data_present == TRUE &
        Data_match == FALSE,
      qPCR_Genotype,
      PCR_Genotype
    )))

metadata_final <- metadata %>% 
  # Using either genotype to make calls now
  mutate(Genotype = coalesce(qPCR_Genotype, PCR_Genotype)) %>% 
  select(-qPCR_Genotype, -PCR_Genotype, 
         -qPCR_data_present, -PCR_data_present, 
         -Data_match)

# How many samples were succesfully genotyped?
metadata_final %>% filter(!is.na(Genotype)) %>% dim()
# 859 samples

# Saving the dataset
write.csv(metadata_final, "pfhrp_deletion/South_America_project/Dionicia_samples/Data/processed_metadata.csv",
          row.names = FALSE)