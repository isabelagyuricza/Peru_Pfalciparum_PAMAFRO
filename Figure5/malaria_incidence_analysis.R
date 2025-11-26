################################################################################
###################### Malaria incidence in Peru ###############################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 5/08/2025

################################################################################
# Updated on 9/17/2025 to filter only data from the province and districts that 
# we have in our own data. 

################################################################################
# Updated on 10/10/2025 to filter only data from San Juan Bautista, Punchana y Iquitos
# like OJ's model.

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

library(tidyverse)

# Load metadata from our samples 
meta_dist <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/processed_metadata.csv") %>% 
  filter(province == "Maynas") %>% 
  pull(district) %>% 
  unique()

# Let's try with three populations: 
# 1) incidence in the whole country (national)
# 2) incidence in only the districts we have data for
# 3) incidence only in the province of Maynas

# Load data from 
# https://www.datosabiertos.gob.pe/dataset/vigilancia-epidemiol%C3%B3gica-de-malaria

############################# NATIONAL LEVEL ###################################

data_1 <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Data/datos_abiertos_vigilancia_malaria_2000_2008.csv")

data_2 <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Data/datos_abiertos_vigilancia_malaria_2009_2023.csv") 

data_2 <- data_2 %>% 
  mutate(vivax = ifelse(enfermedad == "MALARIA POR P. VIVAX",
                        TRUE,
                        FALSE),
         falciparum = ifelse(enfermedad == "MALARIA P. FALCIPARUM",
                             TRUE, 
                             FALSE)) %>% 
  group_by(ano) %>% 
  summarise(N_of_vivax = sum(vivax), 
            N_of_falciparum = sum(falciparum))

data_1 <- data_1 %>% 
  group_by(ano) %>% 
  summarise(N_of_vivax = sum(vivax), 
            N_of_falciparum = sum(falciparum))

data <- rbind(
  data_1, data_2
) %>% 
  rename(Year = ano) %>% 
  pivot_longer(-Year, names_to = "parasite", values_to = "Number_of_cases") %>% 
  rename(`Total number of cases` = Number_of_cases,
         `Parasite species` = parasite) %>% 
  mutate(`Parasite species` = ifelse(`Parasite species` == "N_of_vivax", "Plasmodium vivax",
                                     "Plasmodium falciparum"))

# Curious about vivax

data_v <- data %>% 
  filter(`Parasite species` == "Plasmodium vivax")

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pvivax_incidence_by_year.pdf",
    width = 8, height = 3)

data_v %>% 
  mutate(Year = factor(Year, levels = c(2000:2023))) %>% 
  ggplot(aes(x = Year, y = `Total number of cases`)) +
  geom_line(group = 1) +
  geom_point() +
  theme_bw() +
  scale_y_continuous(n.breaks = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()

rm(data_v)

# For now, let's just look into the falciparum data
data <- data %>% 
  filter(`Parasite species` == "Plasmodium falciparum")

# What is the mean incidence in the years pre-PAMAFRO (2003, 2004) because 2003 
# has very few samples
mean_value <- mean(data$`Total number of cases`[
  which(data$Year %in% c(2003, 2004))
]
)

# What is the magnitude of change of the data based on this "ancestral" incidence?
data_ref <- data %>% 
  filter(Year >= 2003 & Year <= 2018) %>% 
  mutate(Magnitude_change = ifelse(Year > 2004, 
                                   `Total number of cases`/mean_value, 
                                   NA))

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pfalciparum_incidence_by_year.pdf",
    width = 8, height = 3)

data %>% 
  mutate(Year = factor(Year, levels = c(2000:2023))) %>% 
  ggplot(aes(x = Year, y = `Total number of cases`)) +
  geom_line(group = 1) +
  geom_point() +
  theme_bw() +
  scale_y_continuous(n.breaks = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()


# Let's save the data 

write.csv(data_ref, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pfalciparum_malaria_incidence.csv",
          row.names = FALSE)

############################# DISTRICT LEVEL ###################################

data_1 <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Data/datos_abiertos_vigilancia_malaria_2000_2008.csv") %>% 
  filter(provincia == "MAYNAS") %>% 
  filter(distrito %in% c("SAN JUAN BAUTISTA",
                         "PUNCHANA",
                         "IQUITOS"))

data_2 <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Data/datos_abiertos_vigilancia_malaria_2009_2023.csv") %>% 
  filter(provincia == "MAYNAS") %>% 
  filter(distrito %in% c("SAN JUAN BAUTISTA",
                         "PUNCHANA",
                         "IQUITOS"))


data_2 <- data_2 %>% 
  mutate(vivax = ifelse(enfermedad == "MALARIA POR P. VIVAX",
                        TRUE,
                        FALSE),
         falciparum = ifelse(enfermedad == "MALARIA P. FALCIPARUM",
                             TRUE, 
                             FALSE)) %>% 
  group_by(ano) %>% 
  summarise(N_of_vivax = sum(vivax), 
         N_of_falciparum = sum(falciparum))

data_1 <- data_1 %>% 
  group_by(ano) %>% 
  summarise(N_of_vivax = sum(vivax), 
            N_of_falciparum = sum(falciparum))

data <- rbind(
  data_1, data_2
) %>% 
  rename(Year = ano) %>% 
  pivot_longer(-Year, names_to = "parasite", values_to = "Number_of_cases") %>% 
  rename(`Total number of cases` = Number_of_cases,
         `Parasite species` = parasite) %>% 
  mutate(`Parasite species` = ifelse(`Parasite species` == "N_of_vivax", "Plasmodium vivax",
                           "Plasmodium falciparum"))

# Curious about vivax

data_v <- data %>% 
  filter(`Parasite species` == "Plasmodium vivax")

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pvivax_incidence_by_year_districts.pdf",
    width = 8, height = 3)

data_v %>% 
  mutate(Year = factor(Year, levels = c(2000:2023))) %>% 
  ggplot(aes(x = Year, y = `Total number of cases`)) +
  geom_line(group = 1) +
  geom_point() +
  theme_bw() +
  scale_y_continuous(n.breaks = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()

rm(data_v)

# For now, let's just look into the falciparum data
data <- data %>% 
  filter(`Parasite species` == "Plasmodium falciparum")

# What is the mean incidence in the years pre-PAMAFRO (2003, 2004) because 2003 
# has very few samples
mean_value <- mean(data$`Total number of cases`[
  which(data$Year %in% c(2003, 2004))
        ]
)

# What is the magnitude of change of the data based on this "ancestral" incidence?
data_ref <- data %>% 
  filter(Year >= 2003 & Year <= 2018) %>% 
  mutate(Magnitude_change = ifelse(Year > 2004, 
                                   `Total number of cases`/mean_value, 
                                   NA))

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pfalciparum_incidence_by_year_districts.pdf",
    width = 8, height = 3)

data %>% 
  mutate(Year = factor(Year, levels = c(2000:2023))) %>% 
  ggplot(aes(x = Year, y = `Total number of cases`)) +
  geom_line(group = 1) +
  geom_point() +
  theme_bw() +
  scale_y_continuous(n.breaks = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()


# Let's save the data 

write.csv(data_ref, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pfalciparum_malaria_incidence_districts.csv",
          row.names = FALSE)

############################# PROVINCE LEVEL ###################################

data_1 <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Data/datos_abiertos_vigilancia_malaria_2000_2008.csv") %>% 
  filter(provincia == "MAYNAS")

data_2 <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Data/datos_abiertos_vigilancia_malaria_2009_2023.csv") %>% 
  filter(provincia == "MAYNAS")


data_2 <- data_2 %>% 
  mutate(vivax = ifelse(enfermedad == "MALARIA POR P. VIVAX",
                        TRUE,
                        FALSE),
         falciparum = ifelse(enfermedad == "MALARIA P. FALCIPARUM",
                             TRUE, 
                             FALSE)) %>% 
  group_by(ano) %>% 
  summarise(N_of_vivax = sum(vivax), 
            N_of_falciparum = sum(falciparum))

data_1 <- data_1 %>% 
  group_by(ano) %>% 
  summarise(N_of_vivax = sum(vivax), 
            N_of_falciparum = sum(falciparum))

data <- rbind(
  data_1, data_2
) %>% 
  rename(Year = ano) %>% 
  pivot_longer(-Year, names_to = "parasite", values_to = "Number_of_cases") %>% 
  rename(`Total number of cases` = Number_of_cases,
         `Parasite species` = parasite) %>% 
  mutate(`Parasite species` = ifelse(`Parasite species` == "N_of_vivax", "Plasmodium vivax",
                                     "Plasmodium falciparum"))

# Curious about vivax

data_v <- data %>% 
  filter(`Parasite species` == "Plasmodium vivax")

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pvivax_incidence_by_year_Maynas.pdf",
    width = 8, height = 3)

data_v %>% 
  mutate(Year = factor(Year, levels = c(2000:2023))) %>% 
  ggplot(aes(x = Year, y = `Total number of cases`)) +
  geom_line(group = 1) +
  geom_point() +
  theme_bw() +
  scale_y_continuous(n.breaks = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()

rm(data_v)

# For now, let's just look into the falciparum data
data <- data %>% 
  filter(`Parasite species` == "Plasmodium falciparum")

# What is the mean incidence in the years pre-PAMAFRO (2003, 2004) because 2003 
# has very few samples
mean_value <- mean(data$`Total number of cases`[
  which(data$Year %in% c(2003, 2004))
]
)

# What is the magnitude of change of the data based on this "ancestral" incidence?
data_ref <- data %>% 
  filter(Year >= 2003 & Year <= 2018) %>% 
  mutate(Magnitude_change = ifelse(Year > 2004, 
                                   `Total number of cases`/mean_value, 
                                   NA))

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pfalciparum_incidence_by_year_Maynas.pdf",
    width = 8, height = 3)

data %>% 
  mutate(Year = factor(Year, levels = c(2000:2023))) %>% 
  ggplot(aes(x = Year, y = `Total number of cases`)) +
  geom_line(group = 1) +
  geom_point() +
  theme_bw() +
  scale_y_continuous(n.breaks = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()


# Let's save the data 

write.csv(data_ref, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/SLIM/Pfalciparum_malaria_incidence_Maynas.csv",
          row.names = FALSE)