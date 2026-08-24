################################################################################
###################### Addressing uneven sampling ##############################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 7/23/2026

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries
library(tidyverse)
library(broom)

# Now, reading the metadata 
annot <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/processed_metadata.csv") %>% 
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
                                                                NA))))))

# Creating new supplemental table
write_csv(annot %>%
            count(year, project_name) %>%
            group_by(year) %>%
            mutate(
              proportion = round(n / sum(n),2)
            ) %>%
            ungroup() %>%
            arrange(year, desc(proportion)),
          file = "pfhrp_deletion/South_America_project/Paper/Lancet_revision/project_count_year.csv")


# Load IBD lineage representation data (Supplemental Table 5)
annot_extra <- read_csv("pfhrp_deletion/South_America_project/Paper/Supplemental_files/Table5.csv") %>%
  select(name, lineage_id)

# Combine annotations
annot_comb <- annot_extra %>%
  left_join(annot, by = c("name" = "sample_code")) %>%
  mutate(parasitemia_group = ifelse(is.na(parasitemia_group), "Undetermined",parasitemia_group)) %>%
  mutate(parasitemia_group = factor(parasitemia_group, levels = c("Undetermined","0-10","10-100",
                                                                  "100-1K","1K-10K",
                                                                  "> 10K"))) %>%
  group_by(project_name, parasitemia_group) %>%
  tally() %>%
  mutate(Proportion = n/sum(n)) %>%
  ungroup()

# Plotting parasite density across projects
annot %>% 
  ggplot(aes(x = project_name, y = Proportion, fill = parasitemia_group)) +
  geom_bar(stat = "identity")

# Testing whether the proportion of lineage 1 differs by project within overlapping years
annot_extra <- read_csv("pfhrp_deletion/South_America_project/Paper/Supplemental_files/Table5.csv") %>%
  mutate(
    year = as.numeric(year),
    project_name = factor(project_name),
    lineage1 = lineage_id == 1
  )

# Using fisher's test to check for differences
fisher_lineage1 <- annot_extra %>%
  filter(year %in% c(2014, 2015, 2017)) %>%
  group_by(year) %>%
  filter(n_distinct(project_name) > 1) %>%
  group_split() %>%
  map_dfr(function(df_year) {
    
    tab <- table(df_year$project_name, df_year$lineage1)
    
    counts <- df_year %>%
      group_by(project_name) %>%
      summarise(
        total = n(),
        counts_lineage1 = sum(lineage1, na.rm = TRUE),
        proportion_lineage1 = round(counts_lineage1 / total,3),
        .groups = "drop"
      )
    
    counts %>%
      mutate(
        year = unique(df_year$year),
        p_value = round(fisher.test(tab)$p.value,3)
      )
  }) %>%
  select(year, project_name, total, counts_lineage1, 
         proportion_lineage1, p_value) %>%
  arrange(year, project_name)

# View results 
fisher_lineage1

#write_csv(fisher_lineage1, file = "pfhrp_deletion/South_America_project/Paper/Lancet_revision/fisher_test_lineage1.csv")