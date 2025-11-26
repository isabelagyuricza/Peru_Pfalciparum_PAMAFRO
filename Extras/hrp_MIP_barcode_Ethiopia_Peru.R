################################################################################
################ Plotting UMI counts Ethiopia vs Peru  #########################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 6/30/2025

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries 
library(gplots)
library(tidyverse)

# Now, let's plot samples with deletions from Peru and Ethiopia to compare break
#-points. 

Peru_data <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/hrp_coverage_annotated.csv") %>% 
  filter(!grepl("3D7", sample_code)) %>% 
  select(sample_code, MIP, Read_Count, chrom, Gene, capture_midpoint, Genotype) %>% 
  mutate(Dataset = "Peru")

# Loading data from Ethiopia and adjusting sample names
MIPs_Ethiopia <- read.csv("pfhrp_deletion/South_America_project/Data_analysis/Feleke_data/MIPs/Output/MIP_Ethiopia_processed_counts.csv") %>% 
  mutate(Sample = str_split(Sample, "-HRP", simplify = TRUE)[,1]) %>% 
  mutate(capture_midpoint = round(((capture_end - capture_start)/2) + capture_start))

# Doing the same for Ethiopia. TO get information about PCR deletion status for 
# these samples I used a sample metadata that Oz sent me on October 4th 2023 to 
# be able to get lab IDs for the samples, and then merge with the pfhrp2/3 deletion
# status obtained from the supplemental material from Feleke et al 2021. 
sample_metadata_Ethiopia <- read.csv("pfhrp_deletion/South_America_project/Data_analysis/Feleke_data/sample_metadata_Oz.csv") %>% 
  select(Sample.ID, lab_ID) %>% 
  rename(Sample = Sample.ID) %>% 
  mutate(Sample = str_split(Sample, "-HRP", simplify = TRUE)[,1])

MIPs_Ethiopia <- MIPs_Ethiopia %>% 
  inner_join(sample_metadata_Ethiopia) #Keeping only samples that we have ID and 
# MIPs for = 375 samples. 

data_qpcr_Ethiopia <- read.csv("pfhrp_deletion/South_America_project/Data_analysis/Feleke_data/41564_2021_962_MOESM7_ESM.csv") %>% 
  select(lab_ID, hrp2_neg_final_f, hrp3_neg_final_f) %>% 
  mutate(Pfhrp2_deleted = ifelse(hrp2_neg_final_f == "pfhrp2-",TRUE,
                                 ifelse(hrp2_neg_final_f == "pfhrp2+",FALSE,
                                        NA))) %>% 
  mutate(Pfhrp3_deleted = ifelse(hrp3_neg_final_f == "pfhrp3-",TRUE,
                                 ifelse(hrp3_neg_final_f == "pfhrp3+",FALSE,
                                        NA))) %>% 
  select(lab_ID, Pfhrp2_deleted, Pfhrp3_deleted)

MIPs_Ethiopia <- MIPs_Ethiopia %>% 
  inner_join(data_qpcr_Ethiopia) %>% #Keeping only samples that we have PCR
  # data for 
  select(-lab_ID)
# 367 samples

# Now, let's filter by coverage for each chromosome
# Calculating coverage across the flanking regions to filter for high-quality
# samples. 
coverage_chr8 <- MIPs_Ethiopia %>% 
  filter(chrom == "chr8",
         capture_midpoint <= 1367332) %>% 
  # Excluding everything after near where the deletion starts to unbiase selection
  # of wild-type samples
  select(Sample, MIP, Read_Count) %>% 
  unique()

# Count the number of unique probes on chromosome 8
num_probes <- coverage_chr8 %>% 
  distinct(MIP) %>% 
  nrow()

# Compute coverage based on number of reads divided by the number of probes
coverage_chr8 <- coverage_chr8 %>% 
  group_by(Sample) %>% 
  summarise(total_reads = sum(Read_Count)) %>% 
  mutate(Normalized_coverage = round(total_reads / num_probes, 2)) %>% 
  mutate(Coverage = case_when(
    Normalized_coverage < 1 ~ "< 1X",
    Normalized_coverage >= 1 & Normalized_coverage < 5 ~ "1X-5X",
    Normalized_coverage >= 5 & Normalized_coverage <= 10 ~ "5X-10X",
    Normalized_coverage > 10 ~ "> 10X"
  )) %>% 
  filter(Coverage %in% c("5X-10X","> 10X")) %>% 
  pull(Sample)

# Doing the same for chromosome 13
coverage_chr13 <- MIPs_Ethiopia %>% 
  filter(chrom == "chr13",
         capture_midpoint <= 2807022) %>% 
  # Excluding everything after where near the deletion starts to unbiase selection
  # of wild-type samples
  select(Sample, MIP, Read_Count) %>% 
  unique()

# Count the number of unique probes on chromosome 8
num_probes <- coverage_chr13 %>% 
  distinct(MIP) %>% 
  nrow()

# Compute coverage based on number of reads divided by the number of probes
coverage_chr13 <- coverage_chr13 %>% 
  group_by(Sample) %>% 
  summarise(total_reads = sum(Read_Count)) %>% 
  mutate(Normalized_coverage = round(total_reads / num_probes, 2)) %>% 
  mutate(Coverage = case_when(
    Normalized_coverage < 1 ~ "< 1X",
    Normalized_coverage >= 1 & Normalized_coverage < 5 ~ "1X-5X",
    Normalized_coverage >= 5 & Normalized_coverage <= 10 ~ "5X-10X",
    Normalized_coverage > 10 ~ "> 10X"
  )) %>% 
  filter(Coverage %in% c("5X-10X","> 10X")) %>% 
  pull(Sample)

# Keeping only the common samples for both (123)
Ethiopia_data <- MIPs_Ethiopia %>% 
  filter(Sample %in% intersect(coverage_chr8, coverage_chr13)) %>% 
  filter(Pfhrp2_deleted == TRUE | Pfhrp3_deleted == TRUE) %>% 
# There are too many samples, keeping only samples that are deleted for either
  rename(sample_code = Sample) %>% 
  mutate(Genotype = case_when(Pfhrp2_deleted == TRUE & Pfhrp3_deleted == TRUE ~ "Double deleted",
                              Pfhrp2_deleted == TRUE & Pfhrp3_deleted == FALSE ~ "hrp2 deleted only",
                              Pfhrp2_deleted == FALSE & Pfhrp3_deleted == TRUE ~ "hrp3 deleted only",
                              Pfhrp2_deleted == FALSE & Pfhrp3_deleted == FALSE ~ "Wild-type")) %>% 
  select(sample_code, MIP, Read_Count, chrom, Gene, capture_midpoint, Genotype) %>% 
  mutate(Dataset = "Ethiopia")

rm(coverage_chr13, coverage_chr8, num_probes, sample_metadata_Ethiopia)

# Keep only probes that were captured by both datasets
common_probes <- intersect(
                  unique(Peru_data$MIP),
                    unique(Ethiopia_data$MIP))

# Merging datasets
merged_data <- rbind(
  Ethiopia_data,
  Peru_data
) %>% 
  mutate(Read_Count = log10(Read_Count + 1)) %>% 
  filter(MIP %in% common_probes)

################### Making a heatmap of data on chr 8 (hrp2) ###################
data_chr8 <- merged_data %>% 
  filter(chrom == "chr8",
         Genotype %in% c("Double deleted", "hrp2 deleted only")) %>% 
  select(sample_code, capture_midpoint, Dataset, Read_Count) %>% 
  arrange(capture_midpoint) %>% 
  # Making sure that positions are sorted 
  mutate(capture_midpoint = as.factor(capture_midpoint)) %>% 
  pivot_wider(names_from = capture_midpoint, values_from = Read_Count) %>% 
  # Transforming in heatmap data format
  column_to_rownames("sample_code") %>% 
  select(-Dataset) %>% 
  as.matrix() %>% 
  t()

# Labeling the position of hrp2 as colors in the plot
data_chr8_label <- merged_data %>% 
  filter(chrom == "chr8",
         Genotype %in% c("Double deleted", "hrp2 deleted only")) %>% 
  select(capture_midpoint) %>% 
  unique() %>%
  arrange(capture_midpoint) %>% 
  mutate(label_gene = ifelse(
    capture_midpoint > 1373212 & capture_midpoint < 1376988,
    "black",
    "white")) %>% 
  # Regions of HRP2 according to plasmoDB, which matches with our map annotation
  mutate(capture_midpoint = as.factor(capture_midpoint))

# Creating info about Peru or Ethiopian samples to color on the heatmap. 
data_samples_label <- merged_data %>% 
  filter(chrom == "chr8",
         Genotype %in% c("Double deleted", "hrp2 deleted only")) %>% 
  # Using the midpoint of the capture as position (just like Feleke et al 2021)
  select(sample_code, capture_midpoint, Dataset, Read_Count) %>% 
  arrange(capture_midpoint) %>% 
  # Making sure that positions are sorted 
  mutate(capture_midpoint = as.factor(capture_midpoint)) %>% 
  pivot_wider(names_from = capture_midpoint, values_from = Read_Count) %>% 
  mutate(Color = ifelse(Dataset == "Peru", "#D91023","#078930")) %>% 
  arrange(Dataset)

#Saving the heatmap for chr 8
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/MIP_barcode_counts_chr8_Ethiopia_Peru.pdf",
    width = 24, height = 18)

heatmap.2(data_chr8[,data_samples_label$sample_code],
          Rowv = FALSE,
          dendrogram = "none",
          Colv = FALSE,
          trace = "none",
          margins = c(8,8),
          col = RColorBrewer::brewer.pal(n = 7, name = "YlOrRd"),
          colsep = c(1:236),
          rowsep = c(1:94),
          notecol = "black",
          srtCol = 90,
          RowSideColors = data_chr8_label$label_gene,
          ColSideColors = data_samples_label$Color,
          keysize = 0.4,
          cexRow = 1,
          cexCol = 1)

legend("topleft", 
       legend = unique(data_samples_label$Dataset), 
       fill = unique(data_samples_label$Color),     
       border = FALSE, 
       bty = "n",
       y.intersp = 0.8,
       cex = 4)

dev.off()

# Now, let's focus in closer detail to where the deletion starts. By looking at 
# the plots. I'm going to set an arbitrary value to zoom into the deletion 
# keeping everything from 1367098 until 1383962

data_chr8 <- merged_data %>% 
  filter(chrom == "chr8",
         Genotype %in% c("Double deleted", "hrp2 deleted only")) %>%
  filter(capture_midpoint >= 1367098 & capture_midpoint <= 1383962) %>% 
  arrange(capture_midpoint) %>% 
  # Making sure that positions are sorted 
  mutate(Gene_position = paste0(Gene, "_", capture_midpoint)) %>% 
  # Now, I want to include the names of the genes in addition to position
  select(sample_code, Gene_position, Dataset, Read_Count) %>% 
  pivot_wider(names_from = Gene_position, values_from = Read_Count) %>% 
  # Transforming in heatmap data format
  column_to_rownames("sample_code") %>% 
  select(-Dataset) %>% 
  as.matrix() %>% 
  t()

# Creating info about Peru or Ethiopian samples to color on the heatmap. 
data_samples_label <- merged_data %>% 
  filter(chrom == "chr8",
         Genotype %in% c("Double deleted", "hrp2 deleted only")) %>%
  filter(capture_midpoint >= 1367098 & capture_midpoint <= 1383962) %>% 
  arrange(capture_midpoint) %>% 
  # Making sure that positions are sorted 
  mutate(Gene_position = paste0(Gene, "_", capture_midpoint)) %>% 
  # Now, I want to include the names of the genes in addition to position
  select(sample_code, Gene_position, Dataset, Read_Count) %>% 
  pivot_wider(names_from = Gene_position, values_from = Read_Count) %>% 
  mutate(Color = ifelse(Dataset == "Peru", "#D91023","#078930")) %>% 
  arrange(Dataset)

# Saving the heatmap for zoomed chr 8
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/MIP_barcode_counts_chr8_Ethiopia_Peru_ZOOMED.pdf",
    width = 42, height = 20)

heatmap.2(data_chr8[,data_samples_label$sample_code],
          Rowv = FALSE,
          dendrogram = "none",
          Colv = FALSE,
          trace = "none",
          margins = c(8,40),
          col = RColorBrewer::brewer.pal(n = 7, name = "YlOrRd"),
          colsep = c(1:193),
          rowsep = c(1:24),
          notecol = "black",
          srtCol = 90,
          ColSideColors = data_samples_label$Color,
          keysize = 0.4,
          cexRow = 3,
          cexCol = 1)

legend("topleft", 
       legend = unique(data_samples_label$Dataset), 
       fill = unique(data_samples_label$Color),     
       border = FALSE, 
       bty = "n",
       y.intersp = 0.8,
       cex = 4)

dev.off()

################### Making a heatmap of data on chr 13 (hrp3) ###################
data_chr13 <- merged_data %>% 
  filter(chrom == "chr13",
         Genotype %in% c("Double deleted", "hrp2 deleted only")) %>%
  select(sample_code, capture_midpoint, Dataset, Read_Count) %>% 
  arrange(capture_midpoint) %>% 
  # Making sure that positions are sorted 
  mutate(capture_midpoint = as.factor(capture_midpoint)) %>% 
  pivot_wider(names_from = capture_midpoint, values_from = Read_Count) %>% 
  # Transforming in heatmap data format
  column_to_rownames("sample_code") %>% 
  select(-Dataset) %>% 
  as.matrix() %>% 
  t()

# Labeling the position of hrp3 as colors in the plot
data_chr13_label <- merged_data %>% 
  filter(chrom == "chr13",
         Genotype %in% c("Double deleted", "hrp2 deleted only")) %>%  
  select(capture_midpoint) %>% 
  unique() %>%
  arrange(capture_midpoint) %>% 
  mutate(label_gene = ifelse(
    capture_midpoint > 2840236 & capture_midpoint < 2842840,
    "black",
    "white")) %>% 
  # Regions of HRP3 according to plasmoDB, which matches with our map annotation
  mutate(capture_midpoint = as.factor(capture_midpoint))

# Creating info about Peru or Ethiopian samples to color on the heatmap. 
data_samples_label <- merged_data %>% 
  filter(chrom == "chr13",
         Genotype %in% c("Double deleted", "hrp2 deleted only")) %>%
  select(sample_code, capture_midpoint, Dataset, Read_Count) %>% 
  arrange(capture_midpoint) %>% 
  # Making sure that positions are sorted 
  mutate(capture_midpoint = as.factor(capture_midpoint)) %>% 
  pivot_wider(names_from = capture_midpoint, values_from = Read_Count) %>% 
  mutate(Color = ifelse(Dataset == "Peru", "#D91023","#078930")) %>% 
  arrange(Dataset)

# Saving the heatmap for chr 13
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/MIP_barcode_counts_chr13_Ethiopia_Peru.pdf",
    width = 24, height = 18)

heatmap.2(data_chr13[,data_samples_label$sample_code],
          Rowv = FALSE,
          dendrogram = "none",
          Colv = FALSE,
          trace = "none",
          margins = c(8,8),
          col = RColorBrewer::brewer.pal(n = 7, name = "YlOrRd"),
          colsep = c(1:193),
          rowsep = c(1:144),
          notecol = "black",
          srtCol = 90,
          RowSideColors = data_chr13_label$label_gene,
          ColSideColors = data_samples_label$Color,
          keysize = 0.4,
          cexRow = 1,
          cexCol = 1)

legend("topleft", 
       legend = unique(data_samples_label$Dataset), 
       fill = unique(data_samples_label$Color),     
       border = FALSE, 
       bty = "n",
       y.intersp = 0.8,
       cex = 4)

dev.off()

# Now, let's focus in closer detail to where the deletion starts. By looking at 
# the plots. I'm going to set an arbitrary value to zoom into the deletion 
# keeping everything from 2832986

data_chr13 <- merged_data %>% 
  filter(chrom == "chr13",
         Genotype %in% c("Double deleted", "hrp2 deleted only")) %>%
  filter(capture_midpoint >= 2832986) %>% 
  arrange(capture_midpoint) %>% 
  # Making sure that positions are sorted 
  mutate(Gene_position = paste0(Gene, "_", capture_midpoint)) %>% 
  # Now, I want to include the names of the genes in addition to position
  select(sample_code, Gene_position, Dataset, Read_Count) %>% 
  pivot_wider(names_from = Gene_position, values_from = Read_Count) %>% 
  # Transforming in heatmap data format
  column_to_rownames("sample_code") %>% 
  select(-Dataset) %>% 
  as.matrix() %>% 
  t()

# Creating info about Peru or Ethiopian samples to color on the heatmap. 
data_samples_label <- merged_data %>% 
  filter(chrom == "chr13",
         Genotype %in% c("Double deleted", "hrp2 deleted only")) %>%
  filter(capture_midpoint >= 2832986) %>% 
  arrange(capture_midpoint) %>% 
  # Making sure that positions are sorted 
  mutate(Gene_position = paste0(Gene, "_", capture_midpoint)) %>% 
  # Now, I want to include the names of the genes in addition to position
  select(sample_code, Gene_position, Dataset, Read_Count) %>% 
  pivot_wider(names_from = Gene_position, values_from = Read_Count) %>% 
  mutate(Color = ifelse(Dataset == "Peru", "#D91023","#078930")) %>% 
  arrange(Dataset)

# Saving the heatmap for zoomed chr 13
pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/HRP_MIPs/MIP_barcode_counts_chr13_Ethiopia_Peru_ZOOMED.pdf",
    width = 44, height = 24)

heatmap.2(data_chr13[,data_samples_label$sample_code],
          Rowv = FALSE,
          dendrogram = "none",
          Colv = FALSE,
          trace = "none",
          margins = c(8,40),
          col = RColorBrewer::brewer.pal(n = 7, name = "YlOrRd"),
          colsep = c(1:193),
          rowsep = c(1:41),
          notecol = "black",
          srtCol = 90,
          ColSideColors = data_samples_label$Color,
          keysize = 0.4,
          cexRow = 4,
          cexCol = 1)

dev.off()