####################### Analyzing SLIM simulation results ######################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 2025/11/04

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries needed
library(tidyverse)

# Load 2018 double-deletion frequencies from 3 different human population sizes:
# - National level (all data from CDC)
# - Province level (Maynas only)
# - District level ("SAN JUAN BAUTISTA", PUNCHANA", "IQUITOS")

country_2018 <- read.table("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Results/new_version_Oct_2025/double_deletion_results/full_selection_scenarios_summary.tsv",
                     sep = "\t", header = TRUE) %>% 
  mutate(Population = "National")


maynas_2018 <- read.table("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Results/new_version_Oct_2025/double_deletion_results/Maynas_selection_scenarios_summary.tsv",
                          sep = "\t", header = TRUE) %>% 
  mutate(Population = "Province")


district_2018 <- read.table("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Results/new_version_Oct_2025/double_deletion_results/district_selection_scenarios_summary.tsv",
                          sep = "\t", header = TRUE) %>% 
  mutate(Population = "Districts")

data_2018 <- rbind(
  country_2018, 
  maynas_2018,
  district_2018
) %>% 
  pivot_longer(-Population, names_to = "s", values_to = "Frequency") %>% 
  mutate(s = case_when(s == "hrp2_0.0_hrp3_0.0" ~"0",
                       s == "hrp2_0.001_hrp3_0.001" ~ "0.001",
                       s == "hrp2_0.01_hrp3_0.01" ~ "0.01",
                       s == "hrp2_0.1_hrp3_0.1" ~ "0.1",
                       s == "hrp2_0.03_hrp3_0.03" ~ "0.03",
                       s == "hrp2_0.05_hrp3_0.05" ~ "0.05",
                       s == "hrp2_0.07_hrp3_0.07" ~ "0.07")) %>% 
  mutate(Population = factor(Population, levels = c("National","Province","Districts")))


rm(country_2018, maynas_2018, district_2018)

# Adding generational parasite population size data for each case

# Loading generation to year mapping
gen_year <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Data/PfalPeruSims_year_generation_samplesize.csv") 

country_pop <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pfalciparum_malaria_incidence.csv") %>% 
  mutate(Population = "Country") %>% 
  select(Year, Total.number.of.cases, Population)

province_pop <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pfalciparum_malaria_incidence_Maynas.csv") %>% 
  mutate(Population = "Province") %>% 
  select(Year, Total.number.of.cases, Population)

district_pop <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pfalciparum_malaria_incidence_districts.csv") %>% 
  mutate(Population = "Districts") %>% 
  select(Year, Total.number.of.cases, Population)

pop <- rbind(
  country_pop, 
  province_pop, 
  district_pop
) %>% 
  mutate(Year = ifelse(Year %in% c(2003,2004), "2003/2004",Year)) %>% 
  group_by(Year, Population) %>% 
  mutate(
    Total.number.of.cases = ifelse(
      Year == "2003/2004",
      mean(Total.number.of.cases[Year == "2003/2004"], na.rm = TRUE),
      Total.number.of.cases
    )
  ) %>% 
  ungroup() %>% 
  left_join(gen_year) %>% 
  mutate(pop_per_gen = round(Total.number.of.cases / 9)) %>% 
  mutate(Population = factor(Population, levels = c("National","Province","Districts")))

rm(country_pop, province_pop, district_pop)

# How many times double deletions reach > 75% frequency in each of these scenarios?
# data_summary <- data_2018 %>% 
#   group_by(Population, s) %>% 
#   summarise(
#     fix_sim_n = sum(Frequency > 0.75),
#     total_sim = n(),
#     prop_fix_sim = fix_sim_n / total_sim,
#     se = sqrt(prop_fix_sim * (1 - prop_fix_sim) / total_sim),
#     ci_lower = prop_fix_sim - 1.96 * se,
#     ci_upper = prop_fix_sim + 1.96 * se
#   ) %>%
#   ungroup() %>% 
#   mutate(Population = factor(Population, levels = c("Country","Province","Districts")))

# Adding the observed frequency of 2018
read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Data/deletion_freq_long.csv") %>% 
  select(year, Genotype, Proportion_genotype) %>% 
  filter(year == 2018,
         Genotype == "Double deleted") %>% 
  pull(Proportion_genotype)
# The value is 0.8918919

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Results/new_version_Oct_2025/sim_pop_size.pdf",
    width = 5, height = 2.5)

pop %>% 
  ggplot(aes(x = Generation_in_SLIM, y = pop_per_gen, color = Population, group = Population)) +
  geom_line(size = 1) +
  geom_point() +
  geom_rect(aes(xmin = 10, xmax = 64, ymin = -Inf, ymax = Inf),
            fill = "gray", alpha = 0.01, inherit.aes = FALSE) +
  geom_text(aes(x = 37, y = max(pop$pop_per_gen) * 1.05),
            label = "PAMAFRO", color = "gray30", size = 5) +
  scale_color_manual(values = c("#1b9e77", "#d95f02", "#7570b3")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_x_continuous(breaks = pop$Generation_in_SLIM) +
  labs(
    x = "Generation",
    y = "Parasite population size")

dev.off()

# plot2 <- data_summary %>% 
# ggplot(aes(x = s, y = prop_fix_sim, color = Population)) +
#   geom_point(size = 3) +
#   geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.1) +
#   geom_line(aes(group = Population)) +
#   scale_color_manual(values = c("#1b9e77", "#d95f02", "#7570b3")) +
#   theme_minimal() +
#   geom_hline(yintercept = 0.8918919, 
#              color = "black", 
#              linetype = "dashed") +
#   labs(x = "Selection coefficient (s)", 
#        y = "Fixation probability of \ndouble-deletions (±95% CI)")

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Results/new_version_Oct_2025/double_del_freq_2018.pdf",
    width = 8, height = 5)

data_2018 %>% 
  ggplot(aes(x = as.factor(s), y = Frequency, fill = Population)) +
  geom_violin(trim = TRUE, alpha = 0.8, scale = "width") +  
  # trim removes tails beyond data range
  facet_wrap(~ Population, ncol = 2) +
  scale_fill_manual(values = c("#1b9e77", "#d95f02", "#7570b3")) +
  scale_y_continuous(limits = c(0, 1)) +  
  geom_hline(yintercept = 0.8918919, 
             color = "black", 
             linetype = "dashed") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    x = "Selection coefficient (s)",
    y = "Simulated double-deletion frequency"
  ) 

dev.off()