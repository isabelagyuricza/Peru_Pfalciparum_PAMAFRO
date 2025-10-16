################################################################################
################## Checking HRP2/3 qPCR genotyping results #####################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 3/19/2025

################################################################################
# Updated on 3/21/25 to use my new deletion calling function to define deletions

################################################################################
# Updated on 4/10/25 to add replicates of plates and see how concordant the 
# results are 

################################################################################
# Updated on 4/29/25 with new runs where all controls worked as expected
# (at least one replicate of the controls)


# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

library(tidyverse)

# Loading new (Cayetano) qPCR runs
qpcr_plates2_4 <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/Quantification/Peru_NAMRU_Cayetano_Plates2to4_4_03_25 -  Quantification Cq Results.csv") %>% 
  select(Well, Fluor, Cq) %>% 
  mutate(Target = ifelse(Fluor == "Cy5",
                         "humanbb",
                         ifelse(Fluor == "FAM",
                                "hrp2",
                                ifelse(Fluor == "HEX",
                                       "hrp3",
                                       "ldh")))) %>% 
  rename(mip_pcr_well = Well) %>% 
  select(-Fluor) %>% 
  mutate(Cq = ifelse(is.nan(Cq),NA,Cq)) %>% 
  pivot_wider(names_from = Target,
              values_from = Cq) %>% 
  left_join(
    read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/qpcr_plate_1_map.csv"),
    by = "mip_pcr_well"
  ) %>% 
  select(mip_pcr_well, sample_well, sample_plate, 
         sample_name, humanbb, hrp2, hrp3, ldh) %>% 
  mutate(qpcr_plate = "Plate1")

qpcr_plates5_7 <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/Quantification/Peru_NAMRU_Cayetano_Plates5to7_4_15_25 -  Quantification Cq Results.csv") %>% 
  select(Well, Fluor, Cq) %>% 
  mutate(Target = ifelse(Fluor == "Cy5",
                         "humanbb",
                         ifelse(Fluor == "FAM",
                                "hrp2",
                                ifelse(Fluor == "HEX",
                                       "hrp3",
                                       "ldh")))) %>% 
  rename(mip_pcr_well = Well) %>% 
  select(-Fluor) %>% 
  mutate(Cq = ifelse(is.nan(Cq),NA,Cq)) %>% 
  pivot_wider(names_from = Target,
              values_from = Cq) %>% 
  left_join(
    read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/qpcr_plate_2_map.csv"),
    by = "mip_pcr_well"
  ) %>% 
  select(mip_pcr_well, sample_well, sample_plate, 
         sample_name, humanbb, hrp2, hrp3, ldh) %>% 
  mutate(qpcr_plate = "Plate2")

# Plates 8 to 10 were run twiceand at both times the controls worked great. Using
# these data to check concordance between plates
qpcr_plates8_10 <- rbind(
  read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/Quantification/Peru_NAMRU_Cayetano_Plates8to10_3_13_25 -  Quantification Cq Results.csv") %>% 
  select(Well, Fluor, Cq) %>% 
  mutate(Target = ifelse(Fluor == "Cy5",
                         "humanbb",
                         ifelse(Fluor == "FAM",
                                "hrp2",
                                ifelse(Fluor == "HEX",
                                       "hrp3",
                                       "ldh")))) %>% 
  rename(mip_pcr_well = Well) %>% 
  select(-Fluor) %>% 
  mutate(Cq = ifelse(is.nan(Cq),NA,Cq)) %>% 
  pivot_wider(names_from = Target,
              values_from = Cq) %>% 
  left_join(
    read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/qpcr_plate_3_map.csv"),
    by = "mip_pcr_well"
  ) %>% 
  select(mip_pcr_well, sample_well, sample_plate, 
         sample_name, humanbb, hrp2, hrp3, ldh) %>% 
  mutate(qpcr_plate = "Plate3_run1"),
  
  read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/Quantification/Peru_NAMRU_Cayetano_Plates8to10_4_04_25 -  Quantification Cq Results.csv") %>% 
    select(Well, Fluor, Cq) %>% 
    mutate(Target = ifelse(Fluor == "Cy5",
                           "humanbb",
                           ifelse(Fluor == "FAM",
                                  "hrp2",
                                  ifelse(Fluor == "HEX",
                                         "hrp3",
                                         "ldh")))) %>% 
    rename(mip_pcr_well = Well) %>% 
    select(-Fluor) %>% 
    mutate(Cq = ifelse(is.nan(Cq),NA,Cq)) %>% 
    pivot_wider(names_from = Target,
                values_from = Cq) %>% 
    left_join(
      read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/qpcr_plate_3_map_run2.csv"),
      by = "mip_pcr_well"
    ) %>% 
    select(mip_pcr_well, sample_well, sample_plate, 
           sample_name, humanbb, hrp2, hrp3, ldh) %>% 
    mutate(qpcr_plate = "Plate3_run2")
)

qpcr_plates11_and_1 <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/Quantification/Peru_NAMRU_Cayetano_Plates11and1_4_24_25 -  Quantification Cq Results.csv") %>% 
  select(Well, Fluor, Cq) %>% 
  mutate(Target = ifelse(Fluor == "Cy5",
                         "humanbb",
                         ifelse(Fluor == "FAM",
                                "hrp2",
                                ifelse(Fluor == "HEX",
                                       "hrp3",
                                       "ldh")))) %>% 
  rename(mip_pcr_well = Well) %>% 
  select(-Fluor) %>% 
  mutate(Cq = ifelse(is.nan(Cq),NA,Cq)) %>% 
  pivot_wider(names_from = Target,
              values_from = Cq) %>% 
  left_join(
    read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/qpcr_plate_4_map.csv"),
    by = "mip_pcr_well"
  ) %>% 
  select(mip_pcr_well, sample_well, sample_plate, 
         sample_name, humanbb, hrp2, hrp3, ldh) %>% 
  mutate(qpcr_plate = "Plate4")

qpcr_plates12_and_13 <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/Quantification/Peru_NAMRU_Cayetano_Plates12and13_4_25_25 -  Quantification Cq Results.csv") %>% 
  select(Well, Fluor, Cq) %>% 
  mutate(Target = ifelse(Fluor == "Cy5",
                         "humanbb",
                         ifelse(Fluor == "FAM",
                                "hrp2",
                                ifelse(Fluor == "HEX",
                                       "hrp3",
                                       "ldh")))) %>% 
  rename(mip_pcr_well = Well) %>% 
  select(-Fluor) %>% 
  mutate(Cq = ifelse(is.nan(Cq),NA,Cq)) %>% 
  pivot_wider(names_from = Target,
              values_from = Cq) %>% 
  left_join(
    read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Lab_work/hrp23_qpcr/qpcr_plate_5_map.csv"),
    by = "mip_pcr_well"
  ) %>% 
  select(mip_pcr_well, sample_well, sample_plate, 
         sample_name, humanbb, hrp2, hrp3, ldh) %>% 
  mutate(qpcr_plate = "Plate5")

# Combining these new runs 
qpcr_results <- rbind(
  qpcr_plates2_4,
  qpcr_plates5_7,
  qpcr_plates8_10,
  qpcr_plates11_and_1,
  qpcr_plates12_and_13) %>% 
  filter(!is.na(sample_name))

# The 3rd plate did not have to be repeated because all the controls worked well
# for the first and second rounds. What is the concordance in genotype calls for
# this "good" plate?

# Let's first remove the controls from the data
qpcr_results_plate3 <- qpcr_plates8_10 %>% 
  filter(!is.na(sample_name)) %>% 
  filter(
    !grepl(
      c("3D7|DD2|HB3|HumanDNA|NTC"), sample_name)
  )

# Loading my hrp2/3 deletion call function
source("qpcr_deletion_calling_IGG.R")

qpcr_results_plate3 <- call_hrp_deletions(qpcr_results_plate3, 
                                           hrp2_col = "hrp2",
                                           hrp3_col = "hrp3",
                                           ldh_col =  "ldh",
                                           humbb_col = "humanbb")

deletion_compare <- qpcr_results_plate3 %>%
  select(sample_name, qpcr_plate, Final_genotype) %>%
  mutate(qpcr_plate = str_split(qpcr_plate, "_", simplify = TRUE)[,2]) %>% 
  pivot_wider(names_from = qpcr_plate, values_from = Final_genotype)

# How many instances the genotypes don't match
deletion_compare %>% filter(run1 != run2) %>% dim()
# 47 which is 16% of mismatch

deletion_compare %>% filter(run1 != run2) %>% 
  filter(run1 == "Invalid - insufficient DNA" | run2 == "Invalid - insufficient DNA" |
           run1 == "Possible deletion - manual review required" | run2 == "Possible deletion - manual review required" |
           run1 == "CT < 15, possible artifact" | run2 == "CT < 15, possible artifact") %>% 
  dim()
# 35 (75%) of these are either possible deletion or invalid results.

# Saving these data for reporting in the paper 

deletion_compare <- deletion_compare %>% 
  mutate(Concordant_between_runs = ifelse(run1 == run2,
                             TRUE,
                             FALSE),
         Undetermined_genotype = ifelse(run1 == "Invalid - insufficient DNA" | run2 == "Invalid - insufficient DNA" |
                                          run1 == "Possible deletion - manual review required" | run2 == "Possible deletion - manual review required" |
                                          run1 == "CT < 15, possible artifact" | run2 == "CT < 15, possible artifact",
                                        TRUE, FALSE)
  )

write.csv(deletion_compare, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_qPCR/concordance_plate3.csv",
          row.names = FALSE)

deletion_compare <- deletion_compare %>% 
  summarise(Number_of_samples = n(),
            Proportion_concordance = sum(Concordant_between_runs)/length(Concordant_between_runs),
            Undetermined_genotype = sum(Undetermined_genotype)/length(Undetermined_genotype)
  )

write.csv(deletion_compare, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_qPCR/concordance_summary_plate3.csv",
          row.names = FALSE)

# Now, generating deletions summary for the latest runs
qpcr_results <- qpcr_results %>% 
  filter(qpcr_plate != "Plate3_run1") %>% 
  mutate(qpcr_plate = ifelse(qpcr_plate == "Plate3_run2", "Plate3",qpcr_plate))

rm(qpcr_plates2_4,
   qpcr_plates5_7,
   qpcr_plates8_10,
   qpcr_plates11_and_1,
   qpcr_plates12_and_13,
   qpcr_results_plate3,
   deletion_compare)

# Load previous (NAMRU) run
qpcr_run_NAMRU <- read.csv("pfhrp_deletion/South_America_project/Lab_Work/Results_6_07_23/raw_qpcr_data.csv") %>% 
  rename(sample_name = Code,
         humanbb = HumanBB, 
         hrp2 = Pfhrp2, 
         hrp3 = Pfhrp3,
         ldh = Pfldh, 
         sample_well = Stock_well, 
         mip_pcr_well = Working_well) %>% 
  # For some reason, on the script before I transformed NaN from the run to 0, 
  # changing back to NA
  mutate(hrp2 = ifelse(hrp2 == 0, NA, hrp2),
        hrp3 = ifelse(hrp3 == 0, NA, hrp3), 
        ldh = ifelse(ldh == 0, NA, ldh), 
        humanbb = ifelse(humanbb == 0, NA, humanbb)) %>% 
  # Thi run was done in duplicates, and so, I have to take the CT median..
  group_by(sample_name, sample_well) %>% 
  summarise(humanbb = median(humanbb, na.rm = TRUE),
            hrp2 = median(hrp2, na.rm = TRUE), 
            hrp3 = median(hrp3, na.rm = TRUE),
            ldh = median(ldh, na.rm = TRUE)) %>% 
  ungroup() %>% 
  mutate(qpcr_plate = "Plate_NAMRU",
         mip_pcr_well = NA,
         sample_well = gsub("MDP_falciparum_","",sample_well)) %>% 
  separate(sample_well, into = c("sample_well","sample_plate"), sep = "_") %>% 
  mutate(sample_plate = paste0("Plate",sample_plate)) %>% 
  mutate(sample_name = ifelse(sample_well %in% c("3D7", "DD2", "HB3", "HumanDNA", "NTC"),
                              sample_well, 
                              sample_name)) %>% 
  filter(!grepl("LOG", sample_name)) %>% 
  select(mip_pcr_well, sample_well, sample_plate, 
         sample_name, humanbb, hrp2, hrp3, ldh, qpcr_plate)

# There are 76 samples that overlap between the new runs and this previous one. 
# Looking to see which performed better in terms of LDH amplification
# and then keeping just one of the data
prob_samples <- qpcr_run_NAMRU %>%
  filter(!sample_name %in% c("3D7", "DD2", "HB3", "HumanDNA", "NTC"),
         sample_name %in% qpcr_results$sample_name) %>%
  filter(is.na(ldh) | is.na(humanbb))

qpcr_results %>%
  filter(sample_name %in% prob_samples$sample_name) %>%
  filter(is.na(ldh) | is.na(humanbb))

rm(prob_samples)

# From 10 that did not amplify LDH on the first round, only 1 did not amplify again.
# And so, I'll keep data for the most recent run for these samples
qpcr_run_NAMRU <- qpcr_run_NAMRU %>%
  mutate(KEEP = ifelse(sample_name %in% c("3D7", "DD2", "HB3", "HumanDNA", "NTC") |
                            !sample_name %in% qpcr_results$sample_name,
                          TRUE,
                          FALSE)) %>%
  filter(KEEP) %>%
  select(-KEEP)

# Combining all data
qpcr_results <- rbind(
  qpcr_results, 
  qpcr_run_NAMRU
)

rm(qpcr_run_NAMRU)

# Saving the data for the controls
write.csv(
  qpcr_results %>% filter(
    grepl(
    c("3D7|DD2|HB3|HumanDNA|NTC"), sample_name)
    ) %>% 
    arrange(qpcr_plate, sample_name), 
  file = "pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_qPCR/hrp_qPCR_controls.csv",
  row.names = FALSE)

# Now, let's make calls for all of these samples (considering the repeats) and
# let's see if they agree. 

# Let's first remove the controls from the data
qpcr_results_samples <- qpcr_results %>% 
  filter(
    !grepl(
      c("3D7|DD2|HB3|HumanDNA|NTC"), sample_name)
  )

qpcr_results_samples <- call_hrp_deletions(qpcr_results_samples, 
                                           hrp2_col = "hrp2",
                                           hrp3_col = "hrp3",
                                           ldh_col =  "ldh",
                                           humbb_col = "humanbb")

# Finding the duplicated samples from the DNA plates
dup_samples <- qpcr_results_samples %>% 
  select(sample_name, qpcr_plate, Final_genotype) %>% 
  dplyr::summarise(n = dplyr::n(), .by = c(sample_name, qpcr_plate)) |>
  dplyr::filter(n > 1L) %>% 
  pull(sample_name)

qpcr_results_samples <- qpcr_results_samples %>%
  # Not making deletion calls for the duplicated samples.
  mutate(Final_genotype = ifelse(sample_name %in% dup_samples,
                                 "Invalid - insufficient DNA",
                                 Final_genotype))

rm(dup_samples)
# From the total, how many we could not make reliable hrp2/3 calls? 
qpcr_results_samples %>% filter(
  Final_genotype %in% c("Invalid - insufficient DNA",
                        "Possible deletion - manual review required",
                        "CT < 15, possible artifact")) %>% 
  dim()
# 413 samples

table(qpcr_results_samples$Final_genotype)
# CT < 15, possible artifact              Double deleted 
# 3                                        357 
# hrp2 deleted only                       hrp3 deleted only 
# 91                                      204 
# Invalid - insufficient DNA              Possible deletion - manual review required 
# 294                                     116 
# Wild-type 
# 138 

# Now that this accounts some duplicated samples that I need to exclude later:
# c("563","651","669","102014016","102030016")

# Saving these results
write.csv(qpcr_results_samples, 
          "pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_qPCR/hrp_qpcr_calls.csv",
          row.names = FALSE)






