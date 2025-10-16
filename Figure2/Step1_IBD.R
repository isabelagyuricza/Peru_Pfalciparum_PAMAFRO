################################################################################
################ Estimating genetic relatedness by IBD-MLE #####################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 03/14/2025

################################################################################
# Updated on 3/21/25 to include new metadata with hrp23 calls

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries
library(tidyverse)
library(vcfR)
library(MIPanalyzer)
library(sf)
library(tidygraph)
library(ggraph)
library(cowplot)

# Loading datasets
vcf <- read.vcfR("pfhrp_deletion/South_America_project/Dionicia_samples/Results/IBC2F_MIPs/combined_data/processed_variants.vcf.gz")

# Transforming VCF into MIP object
mipvcf <- MIPanalyzer::vcf_to_mipanalyzer_biallelic(vcfR = vcf)

# Now, calculating IBD by Maximum likelihood estimator (MLE)

ibd <- MIPanalyzer::inbreeding_mle(x = mipvcf,
                                   f = seq(0.01, 0.99, 0.01),
                                   ignore_het = FALSE,
                                   report_progress = FALSE)

diag(ibd$mle) <- 1

colnames(ibd$mle) <- rownames(ibd$mle) <- mipvcf$samples$SAMPLE_ID

ibd_mle_long <- broom::tidy(
  as.dist(
    t(ibd$mle))) %>%
  # note, mipanalyzer returns upper triangle
  magrittr::set_colnames(c("p1", "p2", "malecotf")) %>% 
  mutate(p1 = str_replace(p1, "-Peru-NAMRU-Cayetano-(\\d+)", ""),
         p2 = str_replace(p2, "-Peru-NAMRU-Cayetano-(\\d+)", ""))

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/IBD_MLE_overall.pdf",
    width = 4, height = 2.7)

mainplot <- ibd_mle_long %>%
  ggplot() +
  geom_histogram(aes(x = malecotf, 
                     y = (..count../sum(..count..))*100),
                 color = "#000000", 
                 fill = "#d9d9d9") +
  xlab("IBD") + 
  ylab("Frequency (%)") +
  theme_classic()

insetplot <- ibd_mle_long %>%
  ggplot() +
  geom_histogram(aes(x = malecotf, 
                     y = (..count../sum(..count..))*100),
                 color = "#000000", 
                 fill = "#d9d9d9") +
  xlab("IBD") + 
  ylab("Frequency (%)") +
  theme_classic() +
  coord_cartesian(xlim = c(0.5,1), 
                  ylim = c(0,0.8)) +
  theme_bw() +
  theme(panel.background = element_rect(fill = "transparent"),
        plot.background = element_rect(fill = "transparent"))
# cowplot
cowplot::ggdraw() +
  cowplot::draw_plot(mainplot, 
                     x = 0, 
                     y = 0, 
                     width = 1, 
                     height = 1, 
                     scale = 1) +
  cowplot::draw_plot(insetplot, 
                     x = 0.35, 
                     y= 0.5, 
                     width = 0.5, 
                     height = 0.5)

dev.off()

rm(insetplot, mainplot)

# Now, let's include annotation data and look at IBD by country and year

# Reading the annotation 
annot <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/extracted_genotype_table.csv") %>% 
  select(Indiv, project_name, collection_date, year, region, province, district, Genotype) %>% 
  unique()

annot_x <- annot %>%
  dplyr::rename(p1 = Indiv)

annot_y <- annot %>%
  dplyr::rename(p2 = Indiv)

# Combining data
ibd_mle_long_annot <- ibd_mle_long %>% 
  left_join(annot_x, by = "p1") %>%
  left_join(., annot_y, by = "p2") %>%
  rename_with(., ~gsub(".x", "_p1", .x, fixed = TRUE)) %>%
  rename_with(., ~gsub(".y", "_p2", .x, fixed = TRUE))

ibd_mle_long_annot_y <- ibd_mle_long_annot %>% 
  filter(year_p1 == year_p2) 

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/IBD_MLE_by_Year.pdf",
    width = 9, height = 6)

ibd_mle_long_annot_y %>%
  ggplot() +
  geom_histogram(aes(x  =malecotf, 
                     y = (..count../sum(..count..))*100),
                 color = "#000000", 
                 fill = "#d9d9d9") +
  xlab("Within year IBD") + ylab("Frequency (%)") +
  theme_bw() +
  facet_wrap(~ year_p1, scales = "free_y") 

dev.off()

ibd_mle_long_annot_p <- ibd_mle_long_annot %>% 
  filter(project_name_p1 == project_name_p2) 

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/IBD_MLE_by_project.pdf",
    width = 6, height = 3)

ibd_mle_long_annot_y %>%
  ggplot() +
  geom_histogram(aes(x  =malecotf, 
                     y = (..count../sum(..count..))*100),
                 color = "#000000", 
                 fill = "#d9d9d9") +
  xlab("Within project IBD") + ylab("Frequency (%)") +
  theme_bw() +
  facet_wrap(~ project_name_p1, scales = "free_y") 

dev.off()

write.csv(ibd_mle_long, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/IBD_MLE_results.csv",
          row.names = FALSE)

write.csv(ibd_mle_long_annot, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/IBD_MLE_results_annot.csv",
          row.names = FALSE)