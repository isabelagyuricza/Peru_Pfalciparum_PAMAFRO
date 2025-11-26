################################################################################
############ Estimating complexity of infection by COIAF  ######################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 3/13/2025

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries
library(vcfR)
#devtools::install_github("bailey-lab/coiaf@v0.1.2")
library(coiaf)
library(tidyverse)

# Load WSAF data
wsaf_new <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/wsaf_combined.csv") %>% 
  mutate(across(-X, as.numeric)) %>% 
  column_to_rownames("X")

# There are some columns with too many NAs.
# Keeping only columns/variants with data for at least 50% of the samples. 
wsaf_new <- wsaf_new %>%
  select(where(~ mean(is.na(.)) <= 0.5))

plaf <- colMeans(wsaf_new, na.rm = TRUE)

input_data <- purrr::map(seq_len(nrow(wsaf_new)), function(i) {
  tibble::tibble(
    wsmaf = as.numeric(wsaf_new[i, ]),
    plmaf = plaf
  ) %>%
    dplyr::filter(!is.na(wsmaf) & !is.na(plmaf)) #If there are NAs for EITHER wsmaf
  # or plmaf, removes the entire row.
})

set.seed(2025)

COI_coaif_discrete <- purrr::map_dbl(input_data, 
                                     ~ optimize_coi(.x, data_type = "real"))

COI_coaif_discrete <- COI_coaif_discrete %>% round()

# COI is all 1...

# COI_coaif_discrete <- tibble(
#   Indiv = rownames(wsaf_new),
#   COI = as.numeric(COI_coaif_discrete),
# ) 
# 
# annot <- read.csv("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Results/Guyana/extracted_genotype_table.csv") %>% 
#   select(Indiv, Country) %>% 
#   unique()
# 
# COI_coaif_discrete <- COI_coaif_discrete %>% 
#   left_join(annot, by = "Indiv")
# 
# pdf("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Results/Guyana/Plots/COIAF_by_country.pdf",
#     width = 5, height = 3)
# 
# COI_coaif_discrete %>% 
#   ggplot(aes(x = Country, y = COI)) +
#   geom_point(aes(color = Country), 
#              position = position_jitter(width = 0.05, height = 0.05), 
#              alpha = 0.6) +
#   theme_bw() +
#   scale_color_manual(values = c("#FCD116","#009E49","#D91023","#00247D"))
# 
# dev.off()
