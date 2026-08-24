################################################################################
############ Generating PCA - Pf7, Guyana and our own Peruvian data ############
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 5/22/2024

################ Updated on 10/03/2024 to include Guyana samples ################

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
library(tidyverse)
library(MIPanalyzer)
library(vcfR)

# Setting seed
set.seed(2025)

# Load vcf data
vcf <- read.vcfR("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Results/SA_final_filtered.vcf.gz")

# Load already processed genotype data
gtmat <- read.csv("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Results/SA_extracted_genotype_table.csv")

gtmat <- gtmat %>% 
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
  # Keep only samples on the processed genotype data
  filter(Sample %in% rownames(gtmat)) %>% 
  column_to_rownames("Sample") %>% 
  as.matrix()

# Where allele is the homozygous reference (gt == 0), we have a within allele 
# frequency of 1 because all the reads came from the reference, whereas where 
# allele is homozygous alternative (gt == 1), we have an allele frequency of 0
# because none of the counts came from the reference
wsaf_new[(gtmat == 0)] <- 1
wsaf_new[(gtmat == 1)] <- 0

# Loading annotation
annot <- read.csv("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Results/SA_extracted_genotype_table.csv") %>% 
  select(Indiv, Year, Country, HealthCenter) %>% 
  unique()

# There are NAs in the wsaf data, and so, I'll try inputting data first. 
# Using the same method as "get_wsaf()" from MIPanalyzer.

# Calculating proportion of missingness 
n_missing <- sum(is.na(wsaf_new))
n_total <- nrow(wsaf_new) * ncol(wsaf_new)
prop_missing <- n_missing / n_total

prop_missing
prop_missing * 100

# Missingness per sample
sample_missing <- rowMeans(is.na(wsaf_new))

summary(sample_missing)

# Missingness per SNP/locus
locus_missing <- colMeans(is.na(wsaf_new))

summary(locus_missing)

locus_impute <- apply(wsaf_new, 2, median, na.rm = TRUE)

locus_impute <- outer(rep(1, nrow(wsaf_new)), locus_impute)

wsaf_new[is.na(wsaf_new)] <- locus_impute[is.na(wsaf_new)]

pca <- pca_wsaf(wsaf_new)

pca_data <- pca$x %>% 
  data.frame() %>% 
  rownames_to_column("Indiv") %>% 
  select(Indiv, PC1, PC2) %>% 
  left_join(annot)

# Getting the contributions of PC1 and PC2
nc <- min(length(colnames(pca$x)), 10)

# x has to be factored in order to preserve PC order
x <- factor(colnames(pca$x)[seq_len(nc)],
            levels = colnames(pca$x)[seq_len(nc)])

pca$var[seq_len(nc)][c(1,2)]

pdf("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Results/Plots/WSAF_PCA.pdf",
    width = 6, height = 6)

plot1 <- pca_data %>%
  ggplot(aes(x = PC1, y = PC2)) +
  # Plot Guyana points first
  geom_point(data = pca_data %>% filter(Country == "Guyana"), 
             aes(color = Country), alpha = 0.4, size = 2) +
  # Plot the other points on top
  geom_point(data = pca_data %>% filter(Country != "Guyana"), 
             aes(color = Country), alpha = 0.5, size = 2) +
  # Color scale for all points
  scale_color_manual(values = c("Colombia" = "#FCD116",
                                "Guyana" = "#009E49", 
                                "Peru" = "#D91023", 
                                "Venezuela" = "#00247D")) +
  labs(x = "PC1 (19.9% var)", y = "PC2 (13.5% var)") +
  theme_bw()

plot2 <- pca_data %>%
  ggplot(aes(x = PC1, y = PC2)) +
  geom_point(aes(color = Year), alpha = 0.5, size = 2) +
  scale_color_viridis_c(option = "D") +
  labs(x = "PC1 (19.9% var)", y = "PC2 (13.5% var)") +
  theme_bw()

cowplot::plot_grid(
  plot1, plot2,
  ncol = 1,
  rel_widths = c(1,1),
  rel_heights = c(1, 1),
  align = "hv",   
  axis = "tblr"        
)

dev.off()

# Making an extra figure, but coloring by PAMAFRO period instead of year
pdf("pfhrp_deletion/South_America_project/Pf7_WGS_analysis/Results/Plots/WSAF_PCA_pamafro.pdf",
    width = 6, height = 6)

plot1 <- pca_data %>%
  ggplot(aes(x = PC1, y = PC2)) +
  # Plot Guyana points first
  geom_point(data = pca_data %>% filter(Country == "Guyana"), 
             aes(color = Country), alpha = 0.4, size = 2) +
  # Plot the other points on top
  geom_point(data = pca_data %>% filter(Country != "Guyana"), 
             aes(color = Country), alpha = 0.5, size = 2) +
  # Color scale for all points
  scale_color_manual(values = c("Colombia" = "#FCD116",
                                "Guyana" = "#009E49", 
                                "Peru" = "#D91023", 
                                "Venezuela" = "#00247D")) +
  labs(x = "PC1 (19.9% var)", y = "PC2 (13.5% var)") +
  theme_bw()

plot2 <- pca_data %>%
  mutate(PAMAFRO = case_when(
      Year < 2006 ~ "Pre",
      Year >= 2006 & Year <= 2011 ~ "During",
      Year > 2011 ~ "Post")) %>% 
  mutate(PAMAFRO = factor(PAMAFRO, levels = c("Pre", "During", "Post"))) %>% 
  ggplot(aes(x = PC1, y = PC2)) +
  geom_point(aes(color = PAMAFRO), alpha = 0.5, size = 2) +
  scale_color_viridis_d(option = "D") +
  labs(x = "PC1 (19.9% var)", y = "PC2 (13.5% var)") +
  theme_bw()

cowplot::plot_grid(
  plot1, plot2,
  ncol = 1,
  rel_widths = c(1,1),
  rel_heights = c(1, 1),
  align = "hv",   
  axis = "tblr"        
)

dev.off()