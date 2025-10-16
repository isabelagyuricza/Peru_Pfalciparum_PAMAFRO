################################################################################
###################### Allele frequency spectrum  ##############################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 4/14/2025

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Load libraries
library(vcfR)
library(ggridges)
library(tidyverse)

# Load processed VCF with only synonymous mutations to focus on neutral loci
# changes over time
vcf <- read.vcfR("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/syn.vcf.gz")

# Load metadata with year group information 
group <- read.csv("pfhrp_deletion/South_America_project/Dionicia_samples/Results/samples_per_year_group.tsv",
                  sep = "\t")

# Let's start by calculating ALTERNATIVE allele frequency
# all_af <- list()
# 
# for (grp in unique(group$year_group)) {
#   
#   # Samples for this group
#   grp_samples <- group %>% filter(year_group == grp) %>% pull(sample_code)
#   
#   # Subset VCF
#   vcf_sub <- vcf[, c("FORMAT", grp_samples)]
#   
#   # Extract GT matrix
#   gt <- extract.gt(vcf_sub, element = "GT")
#   
#   # Function to convert GT to ALT allele counts
#   get_alt_allele_count <- function(gt_vec) {
#     gt_vec[gt_vec %in% c("./.", ".|.")] <- NA
#     sapply(gt_vec, function(g) {
#       if (is.na(g)) return(NA)
#       alleles <- unlist(strsplit(g, "[/|]"))
#       sum(as.numeric(alleles))
#     })
#   }
#   
#   # Apply to all variants
#   alt_counts <- apply(gt, 1, get_alt_allele_count)
#   if (nrow(alt_counts) != nrow(gt)) {
#     alt_counts <- t(alt_counts)
#   }
#   
#   # Calculate ALT allele frequency per site
#   n_called <- rowSums(!is.na(alt_counts))
#   af <- rowSums(alt_counts, na.rm = TRUE) / (2 * n_called)
#   
#   # Store with group label
#   af_df <- tibble(freq = af, year_group = grp) %>% filter(!is.na(freq))
#   all_af[[grp]] <- af_df
# }
# rm(grp_samples, gt, grp, alt_counts, n_called, af_df, af)
# 
# # Combine into one dataframe
# af_all_groups <- bind_rows(all_af)
# 
# rm(all_af)
# 
# # Plot: Histogram + Density by Year Group
# 
# pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/AF_ALT_per_year_group.pdf",
#     width = 12, height = 6)
# 
# ggplot(af_all_groups, aes(x = freq)) +
#   geom_histogram(aes(x = freq), 
#                  bins = 50) +
#   facet_wrap(~ year_group, scales = "free_y") +
#   theme_bw() +
#   labs(
#     x = "ALT allele frequency",
#     y = "Count"
#   ) +
#   theme(axis.text = element_text(size = 10),
#         axis.title = element_text(size = 12),
#         strip.text = element_text(size = 12),
#         axis.text.x = element_text(angle = 45, hjust = 1))
# 
# dev.off()
# 
# 
# pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/AF_ALT_per_year_group_curves.pdf",
#     width = 7, height = 4)
# 
# af_all_groups %>%
# ggplot(aes(x = freq, color = year_group, fill = year_group)) +
#   geom_density(alpha = 0.1, size = 1.2, adjust = 1.2) +
#   scale_color_viridis_d(option = "D") +
#   scale_fill_viridis_d(option = "D") +
#   theme_bw() +
#   labs(
#     x = "ALT allele frequency",
#     y = "Density",
#     color = "Year",
#     fill = "Year"
#   ) +
#   theme(
#     axis.text = element_text(size = 10),
#     axis.title = element_text(size = 12),
#     strip.text = element_text(size = 12),
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     legend.position = "right"
#   )

# dev.off()


# Now, let's compute MINOR ALLELE FREQUENCY (MAF)
all_af <- list()

for (grp in unique(group$year_group)) {
  
  # Samples for this group
  grp_samples <- group %>% filter(year_group == grp) %>% pull(sample_code)
  
  # Subset VCF
  vcf_sub <- vcf[, c("FORMAT", grp_samples)]
  
  # Extract GT matrix
  gt <- extract.gt(vcf_sub, element = "GT")
  
  # Function to convert GT to ALT allele counts
  get_alt_allele_count <- function(gt_vec) {
    gt_vec[gt_vec %in% c("./.", ".|.")] <- NA
    sapply(gt_vec, function(g) {
      if (is.na(g)) return(NA)
      alleles <- unlist(strsplit(g, "[/|]"))
      sum(as.numeric(alleles))
    })
  }
  
  # Apply to all variants
  alt_counts <- apply(gt, 1, get_alt_allele_count)
  if (nrow(alt_counts) != nrow(gt)) {
    alt_counts <- t(alt_counts)
  }
  
  # Total number of called alleles per variant (diploid: 2 per sample)
  n_called <- rowSums(!is.na(alt_counts))
  total_alleles <- 2 * n_called
  
  # Sum of ALT alleles
  alt_sum <- rowSums(alt_counts, na.rm = TRUE)
  
  # Calculate ALT allele frequency
  af <- alt_sum / total_alleles
  
  # Calculate MAF (minimum between ALT and REF frequency). It compares af (allele
  # frequency of the alternative) to the allele frequency of reference (1-af) and
  # grabs the minor one
  maf <- pmin(af, 1 - af)
  
  # Store with group label
  af_df <- tibble(freq = maf, year_group = grp) %>% filter(!is.na(freq))
  all_af[[grp]] <- af_df
}

rm(grp_samples, gt, grp, alt_counts, n_called, 
   total_alleles, alt_sum, af_df, af, maf)

# Combine into one dataframe
af_all_groups <- bind_rows(all_af)

rm(all_af)

# Plotting histograms of proportion of SNPs by their allele frequency

pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/AF_MAF_per_year_group.pdf",
    width = 12, height = 6)

ggplot(af_all_groups, aes(x = freq)) +
  geom_histogram(aes(x = freq), 
                 bins = 50) +
  facet_wrap(~ year_group, scales = "free_y") +
  theme_bw() +
  labs(
    x = "MAF",
    y = "Count"
  ) +
  theme(axis.text = element_text(size = 10),
        axis.title = element_text(size = 12),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()


pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/AF_MAF_per_year_group_binned.pdf",
    width = 7, height = 4)

af_all_groups %>%
  mutate(maf_bin = cut(freq, 
                       breaks = seq(0, 0.5, by = 0.05), 
                       include.lowest = TRUE)) %>%
  count(year_group, maf_bin) %>%
  group_by(year_group) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>% 
  ggplot(aes(x = maf_bin, y = prop, fill = year_group)) +
  geom_col(position = "dodge") +
  scale_fill_viridis_d(option = "D") +
  theme_bw() +
  labs(
    x = "MAF (binned)",
    y = "Proportion of SNPs",
    fill = "Year"
  ) +
  scale_y_continuous(limits = c(0,1)) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12)
  )

dev.off()

# # Let's plot MAF spectrum per chromosome.. 
# 
# # Extracting chromosome info
# chrom_vec <- vcf@fix[, "CHROM"]
# 
# # List to collect MAF data
# all_maf <- list()
# 
# for (grp in unique(group$year_group)) {
#   
#   # Subset samples for the group
#   grp_samples <- group %>% filter(year_group == grp) %>% pull(sample_code)
#   
#   # Subset VCF to those samples
#   vcf_sub <- vcf[, c("FORMAT", grp_samples)]
#   
#   # Extract GT matrix
#   gt <- extract.gt(vcf_sub, element = "GT")
#   
#   # ALT allele count function
#   get_alt_allele_count <- function(gt_vec) {
#     gt_vec[gt_vec %in% c("./.", ".|.")] <- NA
#     sapply(gt_vec, function(g) {
#       if (is.na(g)) return(NA)
#       alleles <- unlist(strsplit(g, "[/|]"))
#       sum(as.numeric(alleles))
#     })
#   }
#   
#   # Apply to GT matrix
#   alt_counts <- apply(gt, 1, get_alt_allele_count)
#   if (nrow(alt_counts) != nrow(gt)) {
#     alt_counts <- t(alt_counts)
#   }
#   
#   # Calculate allele stats
#   n_called <- rowSums(!is.na(alt_counts))
#   total_alleles <- 2 * n_called
#   alt_sum <- rowSums(alt_counts, na.rm = TRUE)
#   af <- alt_sum / total_alleles
#   maf <- pmin(af, 1 - af)
#   
#   # Save with chromosome, position, and year info
#   snp_info <- rownames(alt_counts) %>%
#     strsplit("_") %>%
#     do.call(rbind, .) %>%
#     as.data.frame(stringsAsFactors = FALSE)
#   colnames(snp_info) <- c("chrom", "pos")
#   snp_info$pos <- as.numeric(snp_info$pos)
#   
#   maf_df <- tibble(
#     chrom = snp_info$chrom,
#     position = snp_info$pos,
#     maf = maf,
#     year_group = grp
#   ) %>% filter(!is.na(maf))
#   
#   all_maf[[grp]] <- maf_df
# }
# rm(grp_samples, gt, grp, alt_counts, n_called, 
#    total_alleles, alt_sum, af, maf, snp_info, maf_df,
#    chrom_vec)
# 
# # Combine all groups
# maf_all <- bind_rows(all_maf) %>% 
#   mutate(chrom = factor(chrom, levels = paste0("chr", seq(1:14)))) %>% 
#   mutate(year_group = factor(year_group, levels = rev(sort(unique(year_group)))))
# 
# rm(all_maf)
# 
# # MAF Density per Chromosome
# pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/MAF_by_chromosome_and_year.pdf",
#     width = 18, height = 8)
# 
# ggplot(maf_all, aes(x = maf, 
#                     y = year_group, 
#                     fill = year_group,
#                     color = year_group)) +
#   geom_density_ridges(alpha = 0.6, 
#                       scale = 2, 
#                       rel_min_height = 0.01) +
#   scale_x_continuous(limits = c(0, 0.5)) +
#   scale_color_manual(values = viridis::viridis(11, option = "D")) +
#   scale_fill_manual(values = viridis::viridis(11, option = "D")) +
#   facet_wrap(~ chrom, scales = "fixed", ncol = 7, strip.position = "top") +
#   theme_bw() +
#   theme_ridges(center_axis_labels = TRUE) +
#   theme(legend.position = "none",
#         axis.text = element_text(size = 16),
#         axis.title = element_text(size = 18),
#         strip.text = element_text(size = 18)) +
#   labs(
#     x = "MAF",
#     y = "Year Group"
#   )
# 
# dev.off()
# 
# # Overall....
# 
# pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/MAF_by_year.pdf",
#     width = 5, height = 4)
# 
# # Ensure year_group is an ordered factor
# maf_all <- maf_all %>%
#   mutate(year_group = factor(year_group, levels = rev(sort(unique(year_group)))))
# 
# ggplot(maf_all, aes(x = maf, 
#                     y = year_group, 
#                     fill = year_group,
#                     color = year_group)) +
#   geom_density_ridges(alpha = 0.6, 
#                       scale = 2, 
#                       rel_min_height = 0.01) +
#   scale_x_continuous(limits = c(0, 0.5)) +
#   scale_color_manual(values = viridis::viridis(11, option = "D")) +
#   scale_fill_manual(values = viridis::viridis(11, option = "D")) +
#   theme_bw() +
#   theme_ridges(center_axis_labels = TRUE) +
#   theme(legend.position = "none",
#         axis.text = element_text(size = 10),
#         axis.title = element_text(size = 12),
#         strip.text = element_text(size = 12)) +
#   labs(
#     x = "MAF",
#     y = "Year Group"
#   )
# 
# dev.off()
# 
# # What is the allele trajectory for specifically chromosome 8 and 13?
# 
# maf_chr8 <- maf_all %>%
#   filter(chrom == "chr8")
# 
# maf_chr8 <- maf_chr8 %>%
#   mutate(
#     year_group = factor(year_group, levels = sort(unique(year_group))),
#     position = as.numeric(position)
#   )
# 
# # Define window size
# window_size <- 10000  # 10 kb
# 
# # Filter to chromosome 8 and bin positions
# maf_chr8_binned <- maf_all %>%
#   filter(chrom == "chr8") %>%
#   mutate(
#     year_group = factor(year_group, levels = rev(sort(unique(year_group)))),
#     position = as.numeric(position),
#     window = floor(position / window_size) * window_size) %>%
#   group_by(year_group, window) %>%
#   summarise(median_maf = median(maf, na.rm = TRUE), .groups = "drop") %>% 
#   mutate(
#     window_label = paste0(window / 1000, "–", (window + window_size) / 1000, "kb"),
#     window_label = factor(window_label, levels = rev(unique(window_label))))
# 
# pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/MAF_chromosome8.pdf",
#     width = 10, height = 8)
# 
# maf_chr8_binned %>% 
# ggplot(aes(x = year_group, y = window_label, fill = median_maf)) +
#   geom_tile() +
#   scale_fill_viridis(
#     name = "Median MAF",
#     option = "F",
#     limits = c(0, 0.5),
#     na.value = "white"
#   ) +
#   theme_bw() +
#   labs(
#     x = "Year group",
#     y = "Position on chromosome 8 (10kb bins)") +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     axis.text = element_text(size = 9),
#     axis.title = element_text(size = 11)
#   )
# 
# dev.off()
# 
# rm(maf_chr8, maf_chr8_binned)
# 
# maf_chr13 <- maf_all %>%
#   filter(chrom == "chr13")
# 
# maf_chr13 <- maf_chr13 %>%
#   mutate(
#     year_group = factor(year_group, levels = sort(unique(year_group))),
#     position = as.numeric(position)
#   )
# 
# # Define window size
# window_size <- 10000  # 10 kb
# 
# # Filter to chromosome 13 and bin positions
# maf_chr13_binned <- maf_all %>%
#   filter(chrom == "chr13") %>%
#   mutate(
#     year_group = factor(year_group, levels = rev(sort(unique(year_group)))),
#     position = as.numeric(position),
#     window = floor(position / window_size) * window_size) %>%
#   group_by(year_group, window) %>%
#   summarise(median_maf = median(maf, na.rm = TRUE), .groups = "drop") %>% 
#   mutate(
#     window_label = paste0(window / 1000, "–", (window + window_size) / 1000, "kb"),
#     window_label = factor(window_label, levels = rev(unique(window_label))))
# 
# pdf("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Plots/MAF_chromosome13.pdf",
#     width = 10, height = 8)
# 
# maf_chr13_binned %>% 
#   ggplot(aes(x = year_group, y = window_label, fill = median_maf)) +
#   geom_tile() +
#   scale_fill_viridis(
#     name = "Median MAF",
#     option = "F",
#     limits = c(0, 0.5),
#     na.value = "white"
#   ) +
#   theme_bw() +
#   labs(
#     x = "Year group",
#     y = "Position on chromosome 13 (10kb bins)") +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     axis.text = element_text(size = 9),
#     axis.title = element_text(size = 11)
#   )
# 
# dev.off()