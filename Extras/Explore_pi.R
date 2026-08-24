################## Nucleotide diversity analysis by region  ####################
################################################################################

# Isabela Gerdes Gyuricza - Parr Lab
# 7/23/2026

# Cleaning up workspace
rm(list = ls())
pacman::p_unload(pacman::p_loaded(), character.only = TRUE)

# Setting up working directory
setwd("/Users/isabelagyuricza/OneDrive - University of North Carolina at Chapel Hill/IDEEL_PhD")

# Loading libraries needed
library(tidyverse)

# Loading nucleotide diversity
pi <- read.table("pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/full_pi.txt", header = TRUE)

pi_plot <- pi %>%
  mutate(
    pop = factor(pop,
                 levels = c("2003", "2004", "2005", "2006-2010",
                            "2011-2012", "2013", "2014", "2015",
                            "2016", "2017", "2018")),
    chromosome = factor(chromosome,
                        levels = paste0("chr", 1:14)),
    window_mid = (window_pos_1 + window_pos_2) / 2,
    window_mid_mb = window_mid / 1e6
  ) %>%
  filter(!is.na(avg_pi),
         no_sites > 0)

# Plotting nucleotide diversity across each chromosome, faceted by year
# pi_plot %>%
#   ggplot(aes(x = window_mid_mb, y = avg_pi)) +
#   geom_line(linewidth = 0.4, alpha = 0.8) +
#   facet_grid(pop ~ chromosome, scales = "free_x", space = "free_x") +
#   labs(
#     x = "Genomic position (Mb)",
#     y = expression(pi)
#   ) +
#   theme_bw() +
#   theme(
#     strip.text.x = element_text(size = 8),
#     strip.text.y = element_text(size = 8),
#     axis.text.x = element_text(size = 6, angle = 45, hjust = 1),
#     axis.text.y = element_text(size = 6),
#     panel.spacing = unit(0.1, "lines")
#   )
# 
# ggsave(
#   "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/pi_by_window_facet_year_chromosome.pdf",
#   width = 18,
#   height = 12
# )

# Highlighting regions of the genome with the greatest change between 2003 and 2018

# Remove invariant or unusable sites
df <- pi %>%
  filter(!is.na(avg_pi)) %>%
  filter(no_sites > 0)

# Keep only 2003 and 2018
df2 <- df %>%
  mutate(pop = as.character(pop)) %>%
  filter(pop %in% c("2003", "2018"))

# Reshape to compare 2003 and 2018
wide <- df2 %>%
  select(chromosome, window_pos_1, window_pos_2, pop, avg_pi) %>%
  pivot_wider(
    names_from = pop,
    values_from = avg_pi
  )

# Compute change per window
change_df <- wide %>%
  filter(!is.na(`2003`) & !is.na(`2018`)) %>%
  mutate(
    pi_change = `2018` - `2003`,
    abs_change = abs(pi_change),
    mid_pos = (window_pos_1 + window_pos_2) / 2
  )

# Force chromosome order from chr1 to chr14
change_df <- change_df %>%
  mutate(
    chromosome = factor(
      chromosome,
      levels = paste0("chr", 1:14)
    )
  )

# Build cumulative genome positions
chr_order <- change_df %>%
  distinct(chromosome) %>%
  arrange(chromosome) %>%
  mutate(chr_index = row_number())

chr_starts <- change_df %>%
  left_join(chr_order, by = "chromosome") %>%
  group_by(chromosome, chr_index) %>%
  summarise(
    chr_len = max(window_pos_2, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(chr_index) %>%
  mutate(
    chr_start = lag(cumsum(chr_len), default = 0),
    chr_end = chr_start + chr_len
  )

plot_df <- change_df %>%
  left_join(
    chr_starts %>%
      select(chromosome, chr_index, chr_start),
    by = "chromosome"
  ) %>%
  mutate(genome_pos = mid_pos + chr_start)

# Set chromosome labels at chromosome centers
axis_df <- chr_starts %>%
  mutate(center = chr_start + chr_len / 2)

# Add drug-resistance gene positions
gene_positions <- tibble(
  gene = c("pfdhfr", "pfdhps", "pfmdr1", "pfcrt", "k13"),
  chromosome = factor(
    c("chr4", "chr8", "chr5", "chr7", "chr13"),
    levels = paste0("chr", 1:14)
  ),
  gene_start = c(747897, 547896, 955955, 402385, 1724600),
  gene_end = c(750065, 551057, 963095, 406341, 1727877)
) %>%
  mutate(gene_mid = (gene_start + gene_end) / 2) %>%
  left_join(
    chr_starts %>%
      select(chromosome, chr_start),
    by = "chromosome"
  ) %>%
  mutate(genome_pos = gene_mid + chr_start)

# Highlight windows with the largest changes
plot_df <- plot_df %>%
  mutate(
    highlight = pi_change > 0.005 |
      pi_change < -0.006
  )

# Plot nucleotide diversity change
pdf(
  "pfhrp_deletion/South_America_project/Dionicia_samples/Results/Downstream_analysis/Nucleotide_diversity/manhattan_plot.pdf",
  width = 8,
  height = 3.5
)

ggplot() +
  geom_rect(
    data = chr_starts,
    inherit.aes = FALSE,
    aes(
      xmin = chr_start,
      xmax = chr_end,
      ymin = -Inf,
      ymax = Inf,
      fill = factor(chr_index %% 2)
    ),
    alpha = 0.25,
    color = NA
  ) +
  geom_point(
    data = plot_df,
    aes(
      x = genome_pos,
      y = pi_change,
      color = factor(chr_index %% 2)
    ),
    alpha = 0.7,
    size = 1
  ) +
  geom_point(
    data = plot_df %>%
      filter(highlight),
    aes(
      x = genome_pos,
      y = pi_change
    ),
    color = "red",
    size = 1.8
  ) +
  geom_vline(
    data = gene_positions,
    aes(xintercept = genome_pos),
    color = "black",
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_text(
    data = gene_positions,
    aes(
      x = genome_pos,
      y = Inf,
      label = gene
    ),
    angle = 90,
    vjust = -0.4,
    hjust = 1.1,
    size = 3,
    fontface = "italic"
  ) +
  scale_color_manual(
    values = c(
      "0" = "steelblue4",
      "1" = "gray50"
    )
  ) +
  scale_fill_manual(
    values = c(
      "0" = "steelblue4",
      "1" = "gray50"
    )
  ) +
  scale_x_continuous(
    breaks = axis_df$center,
    labels = as.character(axis_df$chromosome),
    expand = c(0, 0)
  ) +
  labs(
    x = "Chromosome",
    y = "Change in nucleotide diversity\nbetween 2018 and 2003"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid.major.x = element_blank()
  )

dev.off()

# Finding interesting genes in the highlighted region

# Loading data
gff <- read_tsv(
  "pfhrp_deletion/South_America_project/Dionicia_samples/Data/Pf3D7.gff",
  comment = "#",
  col_names = c(
    "chromosome", "source", "feature", "start", "end",
    "score", "strand", "phase", "attributes"
  ),
  show_col_types = FALSE
)

windows <- plot_df %>% filter(highlight)

# Keeping only genes
genes <- gff %>%
  filter(feature == "protein_coding_gene") %>%
  mutate(
    chromosome = str_replace(chromosome, "Pf3D7_0?", "chr"),
    chromosome = str_remove(chromosome, "_v3"),
    gene_id = str_extract(attributes, "(?<=ID=)[^;]+"),
    gene_name = str_extract(attributes, "(?<=Name=)[^;]+"),
    description = str_extract(attributes, "(?<=description=)[^;]+")
  ) %>%
  select(chromosome, gene_id, gene_name, description, start, end)

# Finding genes overlapping each genomic window
genes_in_windows <- windows %>%
  left_join(genes, by = "chromosome") %>%
  filter(
    start <= window_pos_2,
    end >= window_pos_1
  ) %>%
  arrange(chromosome, window_pos_1, start)

# Viewing results
genes_in_windows