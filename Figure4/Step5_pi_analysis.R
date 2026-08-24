################################################################################
##################### Nucleotide diversity analysis ############################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 4/23/2025

################################################################################
# Updated on 6/24/2026 to include uncertainty estimates

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries needed
library(tidyverse)

# Parameters
n_boot <- 1000

pi_file <- "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/full_pi.txt"

pi_data <- read.table(pi_file, header = TRUE) %>%
  # Removing data where pi were not calculated because no variants were found
          filter(no_sites > 0)

############### Calculating pi over time by chromosome with SE #################

set.seed(2026)

# Calculating mean pi and SE from SD of the bootstrap
pi_summary <- pi_data %>% 
  group_by(pop) %>%
  group_modify(~ {
    
    boot_pi <- replicate(
      n_boot,
      {
        boot_data <- slice_sample(.x, n = nrow(.x), replace = TRUE)
        sum(boot_data$count_diffs) / sum(boot_data$count_comparisons)
      }
    )
    
    tibble(
      total_diffs = sum(.x$count_diffs),
      total_comparisons = sum(.x$count_comparisons),
      mean_pi = total_diffs / total_comparisons,
      pi_se = sd(boot_pi)
    )
  }) %>%
  ungroup()

# Calculating pi over time by chromosome with bootstrap standard error
pi_summary_by_chr <- pi_data %>%
  group_by(pop, chromosome) %>%
  group_modify(~ {
    
    boot_pi <- replicate(
      n_boot,
      {
        boot_data <- slice_sample(.x, n = nrow(.x), replace = TRUE)
        sum(boot_data$count_diffs) / sum(boot_data$count_comparisons)
      }
    )
    
    tibble(
      total_diffs = sum(.x$count_diffs),
      total_comparisons = sum(.x$count_comparisons),
      mean_pi = total_diffs / total_comparisons,
      pi_se = sd(boot_pi)
    )
  }) %>%
  ungroup()

max_pi <- max((pi_summary_by_chr$mean_pi + pi_summary_by_chr$pi_se), na.rm = TRUE)

# Defining chromosome colors with chr8 and chr13 highlighted
chr_levels <- paste0("chr", 1:14)

chr_colors <- setNames(
  rep("grey", length(chr_levels)),
  chr_levels
)

chr_colors["chr8"] <- "#CC79A7"
chr_colors["chr13"] <- "#3690c0"

# Plot the mean pi values by chromosome with SE for the genome-wide pi mean
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/full_pi_overtime_by_chromosome.pdf",
  width = 6, height = 3.5)

ggplot() +
  geom_line(
    data = pi_summary_by_chr %>% 
      filter(!chromosome %in% c("chr8", "chr13")),
    aes(x = pop, y = mean_pi, group = chromosome, color = chromosome),
    linewidth = 0.7,
    alpha = 0.5
  ) +
  
  geom_line(
    data = pi_summary_by_chr %>% 
      filter(chromosome %in% c("chr8", "chr13")),
    aes(x = pop, y = mean_pi, group = chromosome, color = chromosome),
    linewidth = 1
  ) +
  
  geom_line(
    data = pi_summary,
    aes(x = pop, y = mean_pi, group = 1),
    linewidth = 1,
    color = "black") +

  geom_point(
    data = pi_summary,
    aes(x = pop, y = mean_pi),
    size = 2,
    color = "black"
  ) +
  geom_errorbar(
    data = pi_summary,
      aes(
      x = pop,
      ymin = mean_pi - pi_se,
      ymax = mean_pi + pi_se
      ),
      color = "black",
    width = 0.15,
    linewidth = 0.7) +
  
  scale_color_manual(
    values = chr_colors,
    breaks = chr_levels,
    name = "Chromosome"
  ) +
  scale_y_continuous(
    labels = scales::label_number(),
    breaks = scales::pretty_breaks(n = 5)(c(0, max_pi))
  ) +
  labs(
    x = "Year",
    y = expression("Mean " * pi)
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.key.size = unit(0.3, "cm")
  )

dev.off()

# Saving the data
pi_summary_save <- pi_summary %>% 
  mutate(chromosome = "genome_average") %>% 
  select(pop, chromosome, total_diffs, total_comparisons, mean_pi, pi_se)

pi_summary_save <- rbind(
  pi_summary_save, 
  pi_summary_by_chr
) %>% 
  mutate(chromosome = factor(chromosome, levels = c("genome_average",
                                                    paste0("chr",seq(1:14))))) %>% 
  arrange(chromosome)

write_csv(pi_summary_save, 
          "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/pi_summary_SE.csv")

rm(chr_colors, chr_levels, max_pi, n_boot, pi_file)
############# Calculating overall pi over time with downsampling ###############

# Loading rarefied pi replicates. 
rarefied_folder <- "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/rarefied"

# Lading sample counts per year group
sample <- "pfhrp_deletion/South_America_project/Dionicia_samples/Results/samples_per_year_group.tsv"

# Identifying all rarefied pi files
rarefied_files <- list.files(
  path = rarefied_folder,
  pattern = "^rarefied_[0-9]+_pi\\.txt$",
  full.names = TRUE
)

# Loading and combining rarefied pi files
rarefied_pi <- rarefied_files %>%
  set_names() %>%
  map_dfr(
    ~ read.table(
      .x,
      header = TRUE,
      sep = "\t"
    ),
    .id = "file"
  ) %>%
  mutate(
    replicate = str_extract(basename(file), "[0-9]+"),
    replicate = as.integer(replicate)
  )

# Calculating genome-wide pi for each rarefied replicate and year group
rarefied_pi_summary <- rarefied_pi %>%
  group_by(replicate, pop) %>%
  summarise(
    total_diffs = sum(count_diffs, na.rm = TRUE),
    total_comparisons = sum(count_comparisons, na.rm = TRUE),
    mean_pi = total_diffs / total_comparisons,
    .groups = "drop"
  ) %>%
  mutate(
    pop = factor(pop, levels = unique(pi_summary$pop)),
    sample_count = 18
  ) %>%
  arrange(replicate, pop)

# Adding the sample size to the full-sample summary for labels
sample_count <- read.table(sample, header = TRUE, sep = "\t") %>% 
  group_by(year_group) %>% 
  tally() %>% 
  ungroup() %>% 
  rename(sample_count = n)

# Adding sample counts
pi_summary <- pi_summary %>% 
  inner_join(sample_count, by = c("pop" = "year_group")) %>% 
  arrange(pop)

# Plotting full-sample pi with rarefied trajectories in the background
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/full_pi_overtime_replicates.pdf",
    width = 7, height = 3.5)

ggplot() +
  geom_line(
    data = rarefied_pi_summary,
    aes(
      x = pop,
      y = mean_pi,
      group = replicate
    ),
    color = "gray",
    alpha = 0.5,
    linewidth = 0.4
  ) +
  geom_line(
    data = pi_summary,
    aes(
      x = pop,
      y = mean_pi,
      group = 1
    ),
    color = "black",
    linewidth = 1
  ) +
  geom_point(
    data = pi_summary,
    aes(
      x = pop,
      y = mean_pi,
      size = sample_count)
  ) +
  geom_label(
    data = pi_summary,
    aes(
      x = pop,
      y = mean_pi,
      label = sample_count
    ),
    size = 3,
    fill = "white",
    color = "black",
    vjust = -0.3,
    hjust = 0.5
  ) +
  labs(
    x = "Year",
    y = expression("Mean " * pi)
  ) +
  scale_y_continuous(
    labels = scales::label_number(),
    expand = expansion(mult = c(0.1, 0.2))
  ) +
  theme_bw() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

dev.off()