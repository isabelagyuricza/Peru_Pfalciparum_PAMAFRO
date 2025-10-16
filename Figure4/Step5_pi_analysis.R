################################################################################
######### Effective population size and nucleotide diversity analysis ##########
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 4/23/2025

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

library(tidyverse)

# Parameters
mu <- 1.7e-9
#pi_file <- "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/rarefied_pi.txt"
pi_file <- "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/full_pi.txt"
#sample <- "pfhrp_deletion/South_America_project/Dionicia_samples/Results/samples_per_year_group_subset.tsv"
sample <- "pfhrp_deletion/South_America_project/Dionicia_samples/Results/samples_per_year_group.tsv"
#prefix <- "rarefied"
prefix <- "full"

pi_summary <- read.table(pi_file, header = TRUE) %>%
  # Removing data where pi were not calculated because no variants were found
  filter(no_sites > 0) %>%
  group_by(pop) %>%
  summarise(
    total_diffs = sum(count_diffs),
    total_comparisons = sum(count_comparisons),
    mean_pi = total_diffs / total_comparisons,
    Ne = mean_pi / (4 * mu)
  ) %>% 
  ungroup()

  sample_count <- read.table(sample, header = TRUE, sep = "\t") %>% 
    group_by(year_group) %>% 
    tally() %>% 
    ungroup() %>% 
    rename(sample_count = n)
  
 pi_summary <- pi_summary %>% 
  inner_join(sample_count, by = c("pop" = "year_group")) %>% 
  arrange(pop)

# Save mean values
 write_csv(pi_summary, 
           file = paste0(
             "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/",
             prefix,"_mean_ne_summary.csv"))

# Plot the Ne and pi values
pdf(paste0(
  "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/",
  prefix,"_pi_overtime.pdf"),
    width = 6, height = 3)

pi_summary %>% 
  ggplot(aes(x = pop, y = mean_pi)) +
  geom_line(group = 1, color = "gray", size = 1) +
  geom_point(aes(size = sample_count)) +
  geom_label(aes(label = sample_count), 
             size = 3, 
             vjust = -0.5,
             fill = "white", 
             color = "black") +
  labs(x = "Year",
       y = expression("Mean " * pi),
       size = "Sample size") +
  scale_y_continuous(
    labels = scales::label_number(),
    expand = expansion(mult = c(0.1, 0.2))
  ) +
  theme_bw() +
  theme(axis.text = element_text(size = 10),
        axis.title = element_text(size = 12),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()

pdf(paste0(
  "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/",
  prefix,"_ne_overtime.pdf"),
    width = 6, height = 3)

pi_summary %>% 
  ggplot(aes(x = pop, y = Ne)) +
  geom_line(group = 1, color = "gray", size = 1) +
  geom_point(aes(size = sample_count)) +
  geom_label(aes(label = sample_count), 
             size = 3, 
             vjust = -0.5,
             fill = "white", 
             color = "black") +
  labs(x = "Year",
       y = "Effective population size",
       size = "Sample size") +
  scale_y_continuous(
    labels = scales::label_number(),
    expand = expansion(mult = c(0.1, 0.2))
  ) +
  theme_bw() +
  theme(axis.text = element_text(size = 10),
        axis.title = element_text(size = 12),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()

# Let's look at pi over time by chromosome
pi_full <- read.table(pi_file, header = TRUE)

pi_summary_by_chr <- pi_full %>%
  filter(count_comparisons > 0) %>%
  group_by(pop, chromosome) %>%
  summarise(
    mean_pi = sum(count_diffs) / sum(count_comparisons),
    .groups = "drop"
  )

pi_summary_by_chr <- pi_summary_by_chr %>%
  mutate(
    pop = factor(pop, levels = unique(pop)),
    chromosome = factor(chromosome, levels = paste0("chr", 1:14))
  )

max_pi <- max(pi_summary_by_chr$mean_pi, na.rm = TRUE)

# Plot the mean values by chromosome
pdf(paste0(
  "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/",
  prefix, "_pi_overtime_by_chromosome.pdf"),
    width = 6, height = 3.5)

ggplot(pi_summary_by_chr, 
       aes(x = pop, 
           y = mean_pi, 
           group = chromosome, color = chromosome)) +
  geom_line() +
  geom_point() +
  scale_color_viridis_d(option = "turbo") +
  scale_y_continuous(
    labels = scales::label_number(),
    breaks = scales::pretty_breaks(n = 5)(c(0, max_pi))
  ) +
  labs(x = "Year", y = expression("Mean " * pi), color = "Chromosome") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.key.size = unit(0.3, "cm"))

dev.off()