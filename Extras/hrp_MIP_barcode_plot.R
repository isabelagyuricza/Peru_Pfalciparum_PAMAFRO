################################################################################
################ Plotting hrp2/3 MIP read depth by barcode  #####################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 06/13/2025

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries 
library(gplots)
library(tidyverse)

# Loading processed hrp2/3 MIP table
MIP_hrp <- read.csv("pfhrp_deletion/South_America_project/Data_analysis/Results/MIP_Peru_processed_counts_v2.csv") %>% 
  mutate(Sample = gsub("-UNC-Peru-pF-1","", Sample)) %>% 
  rename(sample_code = Sample) %>% 
  filter(Copy == "C0")

# Loading processed metadata
metadata <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Data/processed_metadata.csv")

# Loading metadata with IBD cluster information 
ibd_info <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/IBD_clusters_per_sample.csv") %>% 
  select(name, lineage_id) %>% 
  rename(sample_code = name)

# Merging these two datasets, keeping only data that we have hrp2/3 data for
data <- MIP_hrp %>% 
  left_join(metadata) %>% 
  left_join(ibd_info) %>% 
  mutate(Genotype = ifelse(grepl("3D7", sample_code), "Control", Genotype)) %>% 
  mutate(Genotype = ifelse(is.na(Genotype), "Indetermined", Genotype)) %>% 
  mutate(capture_midpoint = round(((capture_end - capture_start)/2) + capture_start))

# Calculating coverage across the flanking regions to filter for high-quality
# samples. 
coverage_chr8 <- data %>% 
  filter(chrom == "chr8",
         capture_midpoint <= 1367332) %>% 
  # Excluding everything after where the deletion starts to unbiase selection
  # of wild-type samples
  select(sample_code, MIP, Read_Count) %>% 
  unique()

# Count the number of unique probes on chromosome 8
num_probes <- coverage_chr8 %>% 
  distinct(MIP) %>% 
  nrow()

# Compute coverage based on number of reads divided by the number of probes
coverage_chr8 <- coverage_chr8 %>% 
  group_by(sample_code) %>% 
  summarise(total_reads = sum(Read_Count)) %>% 
  mutate(Normalized_coverage = round(total_reads / num_probes, 2)) %>% 
  mutate(Coverage = case_when(
    Normalized_coverage < 1 ~ "< 1X",
    Normalized_coverage >= 1 & Normalized_coverage < 5 ~ "1X-5X",
    Normalized_coverage >= 5 & Normalized_coverage <= 10 ~ "5X-10X",
    Normalized_coverage > 10 ~ "> 10X"
  )) %>% 
  filter(Coverage %in% c("5X-10X","> 10X")) %>% 
  pull(sample_code)

# Doing the same for chromosome 13
coverage_chr13 <- data %>% 
  filter(chrom == "chr13",
         capture_midpoint <= 2807022) %>% 
  # Excluding everything after where the deletion starts to unbiase selection
  # of wild-type samples
  select(sample_code, MIP, Read_Count) %>% 
  unique()

# Count the number of unique probes on chromosome 8
num_probes <- coverage_chr13 %>% 
  distinct(MIP) %>% 
  nrow()

# Compute coverage based on number of reads divided by the number of probes
coverage_chr13 <- coverage_chr13 %>% 
  group_by(sample_code) %>% 
  summarise(total_reads = sum(Read_Count)) %>% 
  mutate(Normalized_coverage = round(total_reads / num_probes, 2)) %>% 
  mutate(Coverage = case_when(
    Normalized_coverage < 1 ~ "< 1X",
    Normalized_coverage >= 1 & Normalized_coverage < 5 ~ "1X-5X",
    Normalized_coverage >= 5 & Normalized_coverage <= 10 ~ "5X-10X",
    Normalized_coverage > 10 ~ "> 10X"
  )) %>% 
  filter(Coverage %in% c("5X-10X","> 10X")) %>% 
  pull(sample_code)

# There are 2 samples that had enough coverage for chromosome 13 but not for 
# chromosome 8. Keeping only the common samples for both (123)

data <- data %>% 
  filter(sample_code %in% intersect(coverage_chr8, coverage_chr13))

# Saving the data 
write.csv(data, 
          file = "pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/hrp_coverage_annotated.csv", 
          row.names = FALSE)

rm(coverage_chr13, coverage_chr8, num_probes)

################### Making a heatmap of data on chr 8 (hrp2) ###################
data_chr8 <- data %>% 
  filter(chrom == "chr8") %>% 
  select(sample_code, capture_midpoint, Read_Count) %>% 
  mutate(Read_Count = as.numeric(Read_Count)) %>% 
  mutate(Read_Count = log10(Read_Count + 1)) %>% 
  # Log10 transforming
  arrange(capture_midpoint) %>% 
  # Making sure that positions are sorted 
  mutate(capture_midpoint = as.factor(capture_midpoint)) %>% 
  pivot_wider(names_from = capture_midpoint, values_from = Read_Count) %>% 
  # Transforming in heatmap data format
  column_to_rownames("sample_code") %>% 
  as.matrix() %>% 
  t()

# Labeling the position of hrp2 as colors in the plot
data_chr8_label <- data %>% 
  filter(chrom == "chr8") %>% 
  select(capture_midpoint) %>% 
  unique() %>%
  arrange(capture_midpoint) %>% 
  mutate(label_gene = ifelse(
    capture_midpoint > 1373212 & capture_midpoint < 1376988,
    "black",
    "white")) %>% 
  # Regions of HRP2 according to plasmoDB, which matches with our map annotation
  mutate(capture_midpoint = as.factor(capture_midpoint))

# Now I want to combine information about deletions based on genotype calls from
# the PCR results.
# First, since the heatmap function clusters the data (samples) for me, I will
# run the heatmap and save in an object, so I can use the cluster information
# to sorte my samples accordingly. 

pdf("example.pdf", width = 20, height = 20) # Saving just because it is too big
# to show on the screen

save <- heatmap.2(data_chr8,
                  Rowv = FALSE,
                  dendrogram = "column",
                  Colv = TRUE,
                  trace = "none",
                  margins = c(12,12),
                  col = RColorBrewer::brewer.pal(n = 7, name = "YlOrRd"),
                  colsep = c(1:123),
                  rowsep = c(1:97),
                  notecol = "black",
                  srtCol = 45,
                  keysize = 0.4,
                  cexRow = 1,
                  cexCol = 1)

dev.off()

# Saving clustered sample order
samples_order <- colnames(data_chr8[,save$colInd])

rm(save)

# Creating a color scheme
genotype_label <- data %>% 
  select(sample_code, Genotype, lineage_id) %>% 
  mutate(Color = case_when(Genotype == "Double deleted" ~ "#810f7c",
                           Genotype == "hrp2 deleted only" ~ "#fa9fb5",
                           Genotype == "hrp3 deleted only" ~ "#3690c0",
                           Genotype == "Wild-type" ~ "#CEB175",
                           Genotype == "Control" ~ "darkred"))

labels <- genotype_label$Color

names(labels) <- genotype_label$sample_code

# Making sure it is in the right clustered order
labels <- labels[samples_order]

# Saving the heatmap for chr 8
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/MIP_barcode_counts_chr8.pdf",
    width = 24, height = 18)

heatmap.2(data_chr8[,samples_order],
          Rowv = FALSE,
          dendrogram = "column",
          Colv = TRUE,
          trace = "none",
          margins = c(8,8),
          col = RColorBrewer::brewer.pal(n = 7, name = "YlOrRd"),
          colsep = c(1:123),
          rowsep = c(1:97),
          notecol = "black",
          srtCol = 45,
          RowSideColors = data_chr8_label$label_gene,
          ColSideColors = labels,
          keysize = 0.4,
          cexRow = 1,
          cexCol = 1)

legend("topleft", 
       legend = unique(genotype_label$Genotype), 
       fill = unique(genotype_label$Color),     
       border = FALSE, 
       bty = "n",
       y.intersp = 0.8,
       cex = 2)

dev.off()

# Get unique lineage_ids excluding NA
unique_lineages <- genotype_label %>%
  filter(!is.na(lineage_id)) %>%
  distinct(lineage_id) %>%
  arrange(lineage_id)

# Generate random colors from viridis palette
set.seed(123) # for reproducibility
random_colors <- sample(viridis::viridis(nrow(unique_lineages)))

# Create a named vector for color mapping
lineage_colors <- setNames(random_colors, unique_lineages$lineage_id)

# Now assign colors to your dataframe
lineage_label <- genotype_label %>%
  mutate(Color = if_else(is.na(lineage_id), 
                          "grey", 
                          lineage_colors[as.character(lineage_id)]))

rm(unique_lineages, random_colors, lineage_colors)

labels <- lineage_label$Color

names(labels) <- lineage_label$sample_code

# Making sure it is in the right clustered order
labels <- labels[samples_order]

# Saving the heatmap for chr 8
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/MIP_barcode_counts_chr8_lineages.pdf",
    width = 24, height = 18)

heatmap.2(data_chr8[,samples_order],
          Rowv = FALSE,
          dendrogram = "column",
          Colv = TRUE,
          trace = "none",
          margins = c(8,8),
          col = RColorBrewer::brewer.pal(n = 7, name = "YlOrRd"),
          colsep = c(1:123),
          rowsep = c(1:97),
          notecol = "black",
          srtCol = 45,
          RowSideColors = data_chr8_label$label_gene,
          ColSideColors = labels,
          keysize = 0.4,
          cexRow = 1,
          cexCol = 1)

legend("topleft", 
       legend = unique(lineage_label$lineage_id), 
       fill = unique(lineage_label$Color),     
       border = FALSE, 
       bty = "n",
       y.intersp = 0.8,
       cex = 2)

dev.off()

################## Making a heatmap of data on chr 13 (hrp3) ###################
rm(data_chr8_label, labels, samples_order)

data_chr13 <- data %>% 
  filter(chrom == "chr13") %>% 
  select(sample_code, capture_midpoint, Read_Count) %>% 
  mutate(Read_Count = as.numeric(Read_Count)) %>% 
  mutate(Read_Count = log10(Read_Count + 1)) %>% 
  # Log10 transforming
  arrange(capture_midpoint) %>% 
  # Making sure that positions are sorted 
  mutate(capture_midpoint = as.factor(capture_midpoint)) %>% 
  pivot_wider(names_from = capture_midpoint, values_from = Read_Count) %>% 
  # Transforming in heatmap data format
  column_to_rownames("sample_code") %>% 
  as.matrix() %>% 
  t()

# Labeling the position of hrp2 as colors in the plot
data_chr13_label <- data %>% 
  filter(chrom == "chr13") %>% 
  select(capture_midpoint) %>% 
  unique() %>%
  arrange(capture_midpoint) %>% 
  mutate(label_gene = ifelse(
    capture_midpoint > 2840236 & capture_midpoint < 2842840,
    "black",
    "white")) %>% 
  # Regions of HRP2 according to plasmoDB, which matches with our map annotation
  mutate(capture_midpoint = as.factor(capture_midpoint))

# Now I want to combine information about deletions based on genotype calls from
# the PCR results.
# First, since the heatmap function clusters the data (samples) for me, I will
# run the heatmap and save in an object, so I can use the cluster information
# to sorte my samples accordingly. 

pdf("example.pdf", width = 20, height = 20) # Saving just because it is too big
# to show on the screen
#par(mar=c(1, 1, 1, 1))
save <- heatmap.2(data_chr13,
                  Rowv = FALSE,
                  dendrogram = "column",
                  Colv = TRUE,
                  margins = c(20,20),
                  trace = "none",
                  col = RColorBrewer::brewer.pal(n = 7, name = "YlOrRd"),
                  colsep = c(1:123),
                  rowsep = c(1:144),
                  notecol = "black",
                  srtCol = 45,
                  keysize = 0.4,
                  cexRow = 1,
                  cexCol = 1)
dev.off()

# Saving clustered sample order
samples_order <- colnames(data_chr13[,save$colInd])

rm(save)

labels <- genotype_label$Color

names(labels) <- genotype_label$sample_code

# Making sure it is in the right clustered order
labels <- labels[samples_order]

# Saving the heatmap for chr 13
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/MIP_barcode_counts_chr13.pdf",
    width = 24, height = 24)

heatmap.2(data_chr13[,samples_order],
          Rowv = FALSE,
          dendrogram = "column",
          Colv = TRUE,
          trace = "none",
          margins = c(8,8),
          col = RColorBrewer::brewer.pal(n = 7, name = "YlOrRd"),
          colsep = c(1:123),
          rowsep = c(1:144),
          notecol = "black",
          srtCol = 45,
          RowSideColors = data_chr13_label$label_gene,
          ColSideColors = labels,
          keysize = 0.4,
          cexRow = 1,
          cexCol = 1)

legend("topleft", 
       legend = unique(genotype_label$Genotype), 
       fill = unique(genotype_label$Color),     
       border = FALSE, 
       bty = "n",
       y.intersp = 0.8,
       cex = 2)

dev.off()

labels <- lineage_label$Color

names(labels) <- lineage_label$sample_code

# Making sure it is in the right clustered order
labels <- labels[samples_order]

# Saving the heatmap for chr 8
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/MIP_barcode_counts_chr13_lineages.pdf",
    width = 24, height = 24)

heatmap.2(data_chr13[,samples_order],
          Rowv = FALSE,
          dendrogram = "column",
          Colv = TRUE,
          trace = "none",
          margins = c(8,8),
          col = RColorBrewer::brewer.pal(n = 7, name = "YlOrRd"),
          colsep = c(1:123),
          rowsep = c(1:144),
          notecol = "black",
          srtCol = 45,
          RowSideColors = data_chr13_label$label_gene,
          ColSideColors = labels,
          keysize = 0.4,
          cexRow = 1,
          cexCol = 1)

legend("topleft", 
       legend = unique(lineage_label$lineage_id), 
       fill = unique(lineage_label$Color),     
       border = FALSE, 
       bty = "n",
       x.intersp = 0.8,
       cex = 2)

dev.off()