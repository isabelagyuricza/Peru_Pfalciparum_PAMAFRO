########################## Admixture analysis using LEA ########################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 2025/05/13

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries needed
library(adegenet)
library(LEA)
library(vcfR)
library(ggnewscale)
library(tidyverse)

#---------------------------#
# Loading and converting VCF
#---------------------------#

# Setting the seed
set.seed(2025)

# Load VCF file
vcf <- read.vcfR("pfhrp_deletion/South_America_project/Dionicia_samples/Results/IBC2F_MIPs/combined_data/processed_variants.vcf.gz")

# Loading metadata
annot <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/extracted_genotype_table.csv") %>% 
  select(Indiv, year, province, Genotype) %>% 
  unique() %>% 
  mutate(Genotype = ifelse(is.na(Genotype),
                           "Indetermined",
                           Genotype))

# Convert VCF to geno format
vcf_tidy <- vcf %>% 
  extract_gt_tidy() %>% 
  select(VariantKey, gt_GT, Indiv) %>% 
  mutate(gt1 = str_split_fixed(gt_GT, "/", n = 2)[,1],
         gt2 = str_split_fixed(gt_GT, "/", n = 2)[,2],
         geno_code = case_when(
           # homozygous for reference allele = 0
           gt1 == 0 & gt2 == 0 ~ 0,
           # heterozygous = 1
           gt1 == 0 & gt2 == 1 ~ 1,
           gt1 == 1 & gt2 == 0 ~ 1,
           # homozygous for alternate allele = 2
           gt1 == 1 & gt2 == 1 ~ 2,
           # missing data = 9
           gt1 == "" | gt2 == "" ~ 9
         )) %>% 
  select(-gt_GT, -gt1, -gt2)

# Now we need to rotate the table so individuals are columns and genotypes are rows
geno <- vcf_tidy %>% 
  pivot_wider(names_from = Indiv, values_from = geno_code) %>% 
  select(-VariantKey)

# writing geno file to computer
write.table(geno, 
            "~/Desktop/processed_variants.geno",
            col.names = FALSE,
            row.names = FALSE,
            sep = "")

#---------------------------#
# Running sNMF (admixture) analysis
#---------------------------#

# Run sNMF for K = 1 to 10
snmf <- snmf(input.file = "~/Desktop/processed_variants.geno",
             K = 1:10,
             entropy = TRUE,
             repetitions = 5,
             project = "new",
             alpha = 100)

entropy_df <- data.frame(
  K = 1:10,
  CE = sapply(1:10, function(k) min(cross.entropy(snmf, K = k)))
)

# Plot to visualize
# ggplot(entropy_df, aes(x = K, y = CE)) +
#   geom_line() +
#   geom_point() +
#   labs(x = "K (Number of ancestral populations)",
#        y = "Cross-entropy",
#        title = "Cross-entropy vs K") +
#   theme_minimal()

# The model seems to stabilize after K = 5

# Identify best K based on lowest cross-entropy
ce <-  cross.entropy(snmf, K = 5)
best_run <- which.min(ce)
cat("Best K based on cross-entropy:", best_run, "\n")

#---------------------------#
# Extracting Q matrix and plotting
#---------------------------#

# Get Q matrix (ancestry proportions) for best K
q_mat <- LEA::Q(snmf, K = 5, run = best_run) 

colnames(q_mat) <- paste0("P", 1:5)

# Get actual sample names in the same order as used in the geno matrix
sample_names <- colnames(geno)  # Same order used in Q matrix

# Add sample names to Q matrix
q_df <- as.data.frame(q_mat)
q_df$Indiv <- sample_names  # match to annotation later

# Join with annotation
q_df_annot <- q_df %>%
  mutate(Indiv = gsub("-Peru-NAMRU-Cayetano-1", "", Indiv)) %>% 
  left_join(annot, by = "Indiv") %>% 
  filter(Genotype != "Indetermined") %>%
  mutate(year = as.numeric(year),
         Genotype = factor(Genotype, levels = c("Double deleted",
                                                "hrp2 deleted only",
                                                "hrp3 deleted only",
                                                "Wild-type"))) %>%
  arrange(Genotype, year, Indiv) %>%
  mutate(Indiv = factor(Indiv, levels = unique(Indiv)))

q_long <- q_df_annot %>%
  pivot_longer(cols = starts_with("P", ignore.case = FALSE),
               names_to = "Ancestry", values_to = "Proportion")

# Overall change over time for supplemental figure

# year_bar <- q_df_annot %>%
#   distinct(Indiv, year, Genotype) %>%
#   arrange(year) %>% 
#   mutate(Indiv = as.character(Indiv))
# 
# indiv_order <- year_bar$Indiv
# 
# year_bar <- year_bar %>% 
#   mutate(Indiv = factor(Indiv, levels = indiv_order))
# 
# pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/admixture_plot.pdf",
#     width = 9, height = 4)
# 
# ggplot() +
#   
#   # Year tile (first)
#   geom_tile(
#     data = year_bar,
#     aes(x = Indiv, y = -0.05, fill = year),  # <- year as numeric
#     height = 0.08,
#     width = 1,
#     show.legend = TRUE) +
#   scale_fill_viridis_c(
#     name = "Year",
#     option = "D",
#     guide = guide_colorbar(order = 2),
#     breaks = seq(2003, 2018, by = 3)) + 
#   
#   # Reset fill scale for ancestry
#   new_scale_fill() +
#   
#   # Admixture bars
#   geom_bar(data = q_long,
#            aes(x = Indiv, y = Proportion, fill = Ancestry),
#            stat = "identity") +
#   scale_fill_manual(
#     name = "Ancestry",
#     values = c('#8dd3c7','#ffffb3','#bebada','#fb8072','#80b1d3'),   
#     guide = guide_legend(order = 1)) +
#   labs(x = "Sample", y = "Ancestry proportion (K = 5)") +
#   theme_bw() +
#   theme(
#     axis.text.x = element_blank(),
#     axis.ticks.x = element_blank(),
#     legend.position = "right"
#   )
# 
# dev.off()

# Change by hrp2/3 genotype

# Create year bar data to match Indiv levels
year_bar <- q_df_annot %>%
  distinct(Indiv, year, Genotype) %>%
  mutate(Indiv = factor(Indiv, levels = levels(q_long$Indiv)))

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/admixture_plot_by_genotype.pdf",
    width = 9, height = 6)

ggplot() +
  
  # Year tile (first)
  geom_tile(
    data = year_bar,
    aes(x = Indiv, y = -0.05, fill = year),  # <- year as numeric
    height = 0.08,
    width = 1,
    show.legend = TRUE) +
  scale_fill_viridis_c(
    name = "Year",
    option = "D",
    guide = guide_colorbar(order = 2),
    breaks = seq(2003, 2018, by = 3)) + 
  
  # Reset fill scale for ancestry
  new_scale_fill() +
  
  # Admixture bars
  geom_bar(data = q_long,
           aes(x = Indiv, y = Proportion, fill = Ancestry),
           stat = "identity") +
  scale_fill_manual(
    name = "Ancestry",
    values = c('#8dd3c7','#ffffb3','#bebada','#fb8072','#80b1d3'),   
    guide = guide_legend(order = 1)) +
  facet_wrap(~ Genotype, ncol = 2, scales = "free_x") +
  labs(x = "Sample", y = "Ancestry proportion (K = 5)") +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "right"
  )

dev.off()

# Trying coloring by PAMAFRO period now (discrete)
year_bar <- q_df_annot %>%
  distinct(Indiv, year, Genotype) %>%
  mutate(
    PAMAFRO = case_when(
      year < 2006 ~ "Pre",
      year >= 2006 & year <= 2011 ~ "During",
      year > 2011 ~ "Post"
    ),
    PAMAFRO = factor(PAMAFRO, levels = c("Pre", "During", "Post")),
    Indiv = factor(Indiv, levels = levels(q_long$Indiv))
  )

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/admixture_plot_by_genotype_pamafro.pdf",
    width = 9, height = 6)

ggplot() +
  
  # PAMAFRO tile strip
  geom_tile(
    data = year_bar,
    aes(x = Indiv, y = -0.05, fill = PAMAFRO),
    height = 0.08,
    width = 1,
    show.legend = TRUE
  ) +
  scale_fill_viridis_d(
    name = "PAMAFRO",
    option = "D") + 
  
  # Reset fill scale for ancestry bars
  new_scale_fill() +
  
  # Admixture bars
  geom_bar(data = q_long,
           aes(x = Indiv, y = Proportion, fill = Ancestry),
           stat = "identity") +
  scale_fill_manual(
    name = "Ancestry",
    values = c('#8dd3c7','#ffffb3','#bebada','#fb8072','#80b1d3'),
    guide = guide_legend(order = 1)
  ) +
  
  facet_wrap(~ Genotype, ncol = 2, scales = "free") +
  labs(x = "Sample", y = "Ancestry proportion (K = 5)") +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "right"
  )

dev.off()


# Trying another visualization

# Creating consecutive sample positions within each genotype and period
sample_positions <- year_bar %>%
  distinct(Genotype, Indiv, PAMAFRO) %>%
  mutate(
    PAMAFRO = factor(
      PAMAFRO,
      levels = c("Pre", "During", "Post")
    )
  ) %>%
  arrange(Genotype, PAMAFRO, Indiv) %>%
  group_by(Genotype) %>%
  mutate(Sample_position = row_number()) %>%
  ungroup()

q_long_plot <- q_long %>%
  left_join(
    sample_positions,
    by = c("Genotype", "Indiv")
  )

# Ordering PAMAFRO periods while keeping the original values
year_bar_plot <- year_bar %>%
  left_join(
    sample_positions,
    by = c("Genotype", "Indiv", "PAMAFRO")) %>% 
  mutate(
    PAMAFRO = factor(
      PAMAFRO,
      levels = c("Pre", "During", "Post")
    )
  )


pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/admixture_plot_by_genotype_pamafro_v2.pdf",
    width = 11, height = 2.8)

ggplot() +
  
  # Plotting the PAMAFRO period below each sample
  geom_tile(
    data = year_bar_plot,
    aes(
      x = Sample_position,
      y = -0.05,
      fill = PAMAFRO
    ),
    height = 0.08,
    width = 1
  ) +
  scale_fill_viridis_d(
    name = "PAMAFRO period",
    option = "D",
    breaks = c("Pre", "During", "Post"),
    drop = FALSE
  ) +
  
  new_scale_fill() +
  
  # Plotting ancestry proportions for each sample
  geom_col(
    data = q_long_plot,
    aes(
      x = Sample_position,
      y = Proportion,
      fill = Ancestry
    ),
    width = 1
  ) +
  scale_fill_manual(
    name = "Ancestry",
    values = c(
      "#8dd3c7",
      "#ffffb3",
      "#bebada",
      "#fb8072",
      "#80b1d3"
    )
  ) +
  
  facet_grid(
    cols = vars(Genotype),
    scales = "free_x",
    space = "free_x",
  ) +
  scale_x_continuous(
    expand = expansion(mult = 0)
  ) +
  labs(
    x = "Sample",
    y = "Ancestry proportion (K = 5)"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "right",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  ) 

dev.off()