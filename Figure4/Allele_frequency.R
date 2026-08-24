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