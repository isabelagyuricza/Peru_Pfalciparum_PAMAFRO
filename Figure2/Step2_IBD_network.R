################################################################################
########################## IBD network analysis ################################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 3/16/2025

################################################################################
# Updated on 3/21/25 to include new metadata with hrp23 calls

################################################################################
# Updated on 4/29/25 to include new metadata with hrp23 calls

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

library(tidyverse)
library(tidygraph)
library(ggraph)
library(gganimate)
library(ggalluvial)

# Loading IBD results
ibd <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/IBD_MLE_results.csv")

# Loading annotation
annot <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/extracted_genotype_table.csv") %>% 
  select(Indiv, project_name, collection_date, year, region, province, district, Genotype) %>% 
  unique() %>% 
  mutate(Genotype = ifelse(is.na(Genotype),
                           "Indetermined",
                           Genotype))

# How does IBD sharing change over time?
ibd_year <- ibd %>% 
  inner_join(annot %>% 
               select(Indiv, year),
             by = c("p1" = "Indiv")) %>% 
  rename(year_p1 = year) %>% 
  inner_join(annot %>% 
               select(Indiv, year),
             by = c("p2" = "Indiv")) %>% 
  rename(year_p2 = year) %>% 
  filter(year_p1 == year_p2) %>% 
  rename(year = year_p1) 

n_samples_per_year <- ibd_year %>%
  select(year, p1, p2) %>%
  pivot_longer(cols = c(p1, p2), values_to = "sample") %>%
  distinct(year, sample) %>%
  count(year, name = "n_samples")

# Join counts to the plotting data
ibd_year <- ibd_year %>%
  left_join(n_samples_per_year, by = "year")

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/IBD_by_year_heatmap.pdf",
    width = 14, height = 6)

ggplot(ibd_year, 
       aes(x = p1, y = p2, fill = malecotf)) +
  geom_tile() +
  scale_fill_viridis_c(option = "C", 
                       name = "IBD value", 
                       limits = c(0, 1)) +
  facet_wrap(~ year, 
             scales = "free",
             ncol = 7) +
  geom_label(aes(x = Inf, 
                 y = -Inf, 
                 label = paste0("n = ", n_samples)),
             hjust = 1.1, 
             vjust = -0.5, 
             fill = "white", 
             label.size = 0.3,
             label.r = unit(0.1, "lines"), 
             inherit.aes = FALSE, 
             size = 5) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    strip.text = element_text(size = 10)
  ) +
  labs(x = "Sample", y = "Sample")

dev.off()

# How does the proportion of identical clones change over time?
ibd_year_summary <- ibd_year %>%
  mutate(clonal = ifelse(malecotf >= 0.95, TRUE, FALSE)) %>% 
  group_by(year) %>%
  summarise(
    n_pairs = n(),
    n_clonal = sum(clonal),
    prop_clonal = n_clonal / n_pairs
  ) %>%
  mutate(year = factor(year)) 

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/IBD_clones_by_year.pdf",
    width = 5, height = 3)

ibd_year_summary %>% 
  ggplot(aes(x = year, y = prop_clonal)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    x = "Year",
    y = bquote("Proportion of clones (IBD" >= 0.95 ~ ")")
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()

# Now, let's focus on these clones (IBD >= 0.95)
rm(ibd_year, ibd_year_summary)

ibd_95 <- ibd %>% 
  filter(malecotf >= 0.95)

graph <- as_tbl_graph(ibd_95, directed = FALSE)

graph_c <- graph %>%
  activate(nodes) %>%
  inner_join(annot, 
             by = c("name" = "Indiv")) %>%
  mutate(PAMAFRO = ifelse(year %in% c(2003, 2004, 2005, 2006), "pre",
                          ifelse(year %in% c(2008, 2009, 2010, 2011), "during",
                                 "post"))) %>% 
  mutate(PAMAFRO = factor(PAMAFRO, 
                          levels = c("pre", "during", "post"))) %>% 
  # Let's exclude data where we don't have information about hrp2/3 genotype
  filter(Genotype != "Indetermined") %>% 
  mutate(Genotype = factor(Genotype, levels = c("Double deleted",
                                                "hrp2 deleted only",
                                                "hrp3 deleted only",
                                                "Wild-type")),
         # Create a lineage identifier
         lineage_id = group_components()) %>% 
  mutate(lineage_id = factor(lineage_id, levels = c(1:22)))

# Saving these data
save <- graph_c %>% 
  activate(nodes) %>% 
  data.frame() 

write.csv(save, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/IBD_clusters_per_sample.csv",
          row.names = FALSE)

# Trying to make a video that rolls on based on the years
set.seed(1)
 p <- ggraph(graph_c, layout = 'igraph', algorithm = 'fr') +
     geom_edge_link(color = "grey", alpha = 0.5) + 
     geom_node_point(color = "black") +
     scale_color_viridis_d(option = "magma") +
     ggtitle("IBD \u2265 0.95 - Year: {closest_state}") + 
     theme_void() +
     theme(plot.title = element_text(hjust = 0.5, size = 15)) +
     transition_states(year, transition_length = 0, state_length = 1) +  # Ensure one frame per year
     ease_aes('linear')  # Smooth transition
 
  # Save animation
animate(p, 
        width = 1600, 
        height = 1200,
        res = 150,  
        fps = 5, 
        duration = 20, 
        renderer = gifski_renderer("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/IBD_network_year.gif"))

# Coloring based on PAMAFRO
set.seed(1)
p <- ggraph(graph_c, layout = 'igraph', algorithm = 'fr') +
  geom_edge_link(color = "grey", alpha = 0.5) + 
  geom_node_point(aes(color = PAMAFRO), 
                  size = 2,
                  position = position_jitter(width = 0.1, height = 0.1, seed = 1)) +
  scale_color_viridis_d(option = "viridis") +
  ggtitle("IBD \u2265 0.95 - Year: {closest_state}") + 
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, size = 15)) +
  transition_states(year, transition_length = 0, state_length = 1) + # Ensure one frame per year
  ease_aes('linear')  # Smooth transition

# Save animation
animate(p, 
        width = 1600, 
        height = 1200,
        res = 150,  
        fps = 5, 
        duration = 20, 
        renderer = gifski_renderer("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/IBD_network_pamafro.gif"))

# Coloring based on hrp2/3 genotype
set.seed(1)
p <- ggraph(graph_c, layout = 'igraph', algorithm = 'fr') +
  geom_edge_link(color = "#d9d9d9", alpha = 0.6) + 
  geom_node_point(aes(color = Genotype), size = 2,
                  alpha = 0.6,
                  position = position_jitter(width = 0.1, height = 0.1, seed = 1)) +
  scale_color_manual(values = c("Double deleted" = "#810f7c",
                                "hrp2 deleted only" = "#fa9fb5",
                                "hrp3 deleted only" = "#3690c0",
                                "Wild-type" = "#CEB175")) +
  ggtitle("IBD \u2265 0.95 - Year: {closest_state}") + 
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, size = 30),
        legend.key.size = unit(1.5, "lines"),  
        legend.text = element_text(size = 15), 
        legend.title = element_text(size = 16)) +
  transition_states(year, transition_length = 0, state_length = 1) + # Ensure one frame per year
  ease_aes('linear')  # Smooth transition

# Save animation
animate(p, 
        width = 1600, 
        height = 1200,
        res = 150,  
        fps = 5, 
        duration = 20, 
        renderer = gifski_renderer("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/IBD_network_genotype.gif"))

############################### Now making static plots

# First, making a "template" plot for presentation, where all the nodes are the
# same color

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/095_IBD_MLE_network_blank.pdf",
    width = 8, height = 6)

set.seed(1)
ggraph(graph_c, layout='igraph',
       algorithm ='fr') +
  geom_edge_link(color = "grey") + 
  geom_node_point(color = "black", 
                  size = 2,
                  alpha = 0.4,
                  show.legend = TRUE,
                  position = position_jitter(width = 0.1,
                                             height = 0.1,
                                             seed = 1)) +
  ggtitle(paste0("IBD \u2265 0.95")) +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, size = 15))

dev.off()

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/095_IBD_MLE_network_by_pamafro.pdf",
    width = 8, height = 6)

set.seed(1)
ggraph(graph_c, layout='igraph',
       algorithm ='fr') +
  geom_edge_link(color = "grey") + 
  geom_node_point(aes(color = PAMAFRO), 
                  size = 2,
                  alpha = 0.6,
                  show.legend = TRUE,
                  position = position_jitter(width = 0.1,
                                             height = 0.1,
                                             seed = 1)) +
  ggtitle(paste0("IBD \u2265 0.95")) +
  scale_color_viridis_d(option = "viridis") + 
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, size = 15))

dev.off()

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/095_IBD_MLE_network_by_year.pdf",
    width = 8, height = 6)

set.seed(1)
ggraph(graph_c, layout='igraph',
       algorithm ='fr') +
  geom_edge_link(color = "grey") + 
   geom_node_point(aes(color = year), 
                   size = 2,
                  alpha = 0.6,
                  show.legend = TRUE,
                  position = position_jitter(width = 0.1,
                                             height = 0.1,
                                             seed = 1)) +
  ggtitle(paste0("IBD \u2265 0.95")) +
  scale_color_viridis_c(option = "plasma", breaks = c(2004, 2008, 2012, 2016)) +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, size = 15))

dev.off()

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/095_IBD_MLE_network_by_Genotype.pdf",
    width = 8, height = 6)

set.seed(1)
ggraph(graph_c,layout='igraph',
       algorithm ='fr') +
  geom_edge_link(color = "grey") +
  geom_node_point(aes(color = Genotype),
                  size = 2,
                  alpha = 0.6,
                  show.legend = TRUE,
                  position = position_jitter(width = 0.1,
                                             height = 0.1,
                                             seed = 1)) +
  ggtitle(paste0("IBD \u2265 0.95")) +
  scale_color_manual(values = c("Double deleted" = "#810f7c",
                                "hrp2 deleted only" = "#fa9fb5",
                                "hrp3 deleted only" = "#3690c0",
                                "Wild-type" = "#CEB175")) +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, size = 15))

dev.off()

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/095_IBD_MLE_network_by_Lineage.pdf",
    width = 8, height = 6)

set.seed(1)
ggraph(graph_c,layout='igraph',
       algorithm ='fr') +
  geom_edge_link(color = "grey") +
  geom_node_point(aes(color = lineage_id),
                  size = 2,
                  alpha = 0.6,
                  show.legend = TRUE,
                  position = position_jitter(width = 0.1,
                                             height = 0.1,
                                             seed = 1)) +
  ggtitle(paste0("IBD \u2265 0.95")) +
  scale_color_viridis_d(option = "turbo") +
  labs(color = "Lineage") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, size = 15))

dev.off()

# Count lineages over time
cluster_prop <- graph_c %>%
  as_tibble() %>% 
  group_by(year, lineage_id) %>% 
  tally() %>% 
  mutate(prop = n / sum(n)) %>%
  ungroup()

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/cluster_prop_per_year.pdf",
    width = 8, height = 4)

cluster_prop %>% 
  ggplot(aes(x = year, y = prop, drop = FALSE)) +
  geom_bar(stat = "identity", aes(fill = lineage_id)) +
  scale_fill_viridis_d(option = "turbo") +
  theme_bw() +
  scale_x_continuous(breaks = c(2003:2018), expand = c(0.01,0.01)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Year", y = "Proportion of samples", fill = "Lineage")

dev.off()

# cluster_counts_geno <- graph_c %>%
#   mutate(cluster = group_components()) %>%   # Create a cluster identifier
#   as_tibble() %>% 
#   group_by(Genotype, cluster) %>% 
#   tally() %>% 
#   ungroup()
# 
# pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/genotype_count_per_cluster.pdf",
#     width = 6, height = 3)
# 
# cluster_counts_geno %>% 
#   mutate(cluster = factor(cluster, levels = c(1:22))) %>% 
#   ggplot(aes(x = cluster, y = n)) +
#   geom_bar(stat = "identity", aes(fill = Genotype)) +
#   scale_fill_manual(values = c("Double deleted" = "#810f7c",
#                                 "hrp2 deleted only" = "#fa9fb5",
#                                 "hrp3 deleted only" = "#3690c0",
#                                 "Wild-type" = "#CEB175")) +
#   theme_bw() +
#   labs(x = "Cluster", y = "Number of samples in cluster")
# 
# dev.off()

# Use geom alluvial to see how clones are transmitted over time

# Extract sample-level data with cluster ID
node_data <- graph_c %>%
  activate(nodes) %>%
  as_tibble() %>%
  select(name, year, Genotype, lineage_id)

cluster_alluvial <- node_data %>%
  group_by(lineage_id, year) %>%
  summarise(n = n(),
            Genotype = names(sort(table(Genotype), decreasing = TRUE))[1]) %>%
  ungroup() %>%
  mutate(Genotype = factor(Genotype, levels = c("Double deleted",
                                                "hrp2 deleted only",
                                                "hrp3 deleted only",
                                                "Wild-type"))) %>% 
  mutate(year = as.numeric(year))

# pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/clusters_overtime_stream.pdf",
#     width = 6, height = 3)
# 
# ggplot(cluster_alluvial,
#        aes(x = year,
#            stratum = lineage_id,
#            alluvium = lineage_id,
#            y = n,
#            fill = Genotype,
#            label = lineage_id)) +
#   geom_flow(stat = "alluvium", lode.guidance = "forward", alpha = 0.6) +
#   geom_stratum(width = 0.2, color = "black", size = 0.1) +
#   scale_fill_manual(values = c("Double deleted" = "#810f7c",
#                                "hrp2 deleted only" = "#fa9fb5",
#                                "hrp3 deleted only" = "#3690c0",
#                                "Wild-type" = "#CEB175")) +
#   scale_x_continuous(
#     breaks = c(2003, 2004, 2005, 2006, 2007, 2008,
#                2009, 2010, 2011, 2012, 2013, 2014,
#                2015, 2016, 2017, 2018)
#   ) +
#   theme_minimal() +
#   labs(x = "Year", y = "Number of samples", fill = "Dominant Genotype") +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1),
#         legend.position = "right")
# 
# dev.off()

cluster_alluvial_prop <- cluster_alluvial %>%
  group_by(year) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>% 
  mutate(lineage_id = factor(lineage_id, levels = c(1:22)))

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/clusters_overtime_stream_prop.pdf",
    width = 7, height = 3)

ggplot(cluster_alluvial_prop,
       aes(x = year,
           stratum = lineage_id,
           alluvium = lineage_id,
           y = prop,
           fill = Genotype,
           label = lineage_id)) +
  geom_flow(stat = "alluvium", lode.guidance = "forward", alpha = 0.6) +
  geom_stratum(width = 0.2, color = "black", size = 0.1) +
  scale_fill_manual(values = c("Double deleted" = "#810f7c",
                               "hrp2 deleted only" = "#fa9fb5",
                               "hrp3 deleted only" = "#3690c0",
                               "Wild-type" = "#CEB175")) +
  scale_x_continuous(breaks = c(2003:2018)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_minimal() +
  labs(x = "Year", y = "Lineage representation", fill = "Genotype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")

dev.off()

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/clusters_overtime_stream_prop_lineage.pdf",
    width = 7, height = 3)

ggplot(cluster_alluvial_prop,
       aes(x = year,
           stratum = lineage_id,
           alluvium = lineage_id,
           y = prop,
           fill = lineage_id,
           label = lineage_id)) +
  geom_flow(stat = "alluvium", lode.guidance = "forward", alpha = 0.6) +
  geom_stratum(width = 0.2, color = "black", size = 0.1) +
  scale_fill_viridis_d(option = "turbo") +
  scale_x_continuous(breaks = c(2003:2018)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_minimal() +
  labs(x = "Year", y = "Lineage representation", fill = "Lineage") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")

dev.off()

# Which clusters are mixed?
# cluster_mixed_flag <- node_data %>%
#   group_by(year, lineage_id) %>%
#   summarise(
#     n_samples = n(),
#     n_unique_genotypes = n_distinct(Genotype)
#   ) %>%
#   mutate(mixed = n_unique_genotypes > 1) %>%
#   ungroup()

# What is the proportion of samples from each genotype for the mixed clusters?
# cluster_genotype_breakdown <- node_data %>%
#   group_by(lineage_id, Genotype) %>%
#   summarise(n_genotype = n(), .groups = "drop") %>%
#   group_by(lineage_id) %>%
#   mutate(prop_genotype = n_genotype / sum(n_genotype)) %>%
#   ungroup()
# 
# ggplot(cluster_alluvial_prop,
#        aes(x = year,
#            stratum = lineage_id,
#            alluvium = lineage_id,
#            y = prop,
#            fill = Genotype,
#            label = lineage_id)) +
#   geom_flow(stat = "alluvium", lode.guidance = "forward", alpha = 0.6) +
#   geom_stratum(width = 0.2, color = "black", size = 0.1) +
#   geom_text(stat = "stratum",
#             aes(label = lineage_id),
#             size = 2.5,
#             color = "black",
#             vjust = 1.5) +
#   scale_fill_manual(values = c("Double deleted" = "#810f7c",
#                                "hrp2 deleted only" = "#fa9fb5",
#                                "hrp3 deleted only" = "#3690c0",
#                                "Wild-type" = "#CEB175")) +
#   scale_x_continuous(
#     breaks = c(2003, 2004, 2005, 2006, 2007, 2008,
#                2009, 2010, 2011, 2012, 2013, 2014,
#                2015, 2016, 2017, 2018)
#   ) +
#   scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
#   theme_minimal() +
#   labs(x = "Year", y = "Cluster representation", fill = "Genotype") +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1),
#         legend.position = "right")

# # Another way to visualize the IBD cluster by genotype to we can better see the points
# pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/095_IBD_MLE_network_by_Genotype_v2.pdf",
#     width = 8, height = 6)
# 
# set.seed(1)
# ggraph(graph_c,layout='igraph',
#        algorithm ='kk') +
#   geom_edge_link(color = "lightgrey") +
#   geom_node_point(aes(color = Genotype),
#                   size = 3,
#                   alpha = 0.6,
#                   show.legend = TRUE,
#                   position = position_jitter(width = 0.1,
#                                              height = 0.1,
#                                              seed = 1)) +
#   ggtitle(paste0("IBD \u2265 0.95")) +
#   scale_color_manual(values = c("Double deleted" = "#810f7c",
#                                 "hrp2 deleted only" = "#fa9fb5",
#                                 "hrp3 deleted only" = "#3690c0",
#                                 "Wild-type" = "#CEB175")) +
#   theme_void() +
#   theme(plot.title = element_text(hjust = 0.5, size = 15))
# 
# dev.off()