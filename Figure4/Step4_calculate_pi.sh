#!/bin/bash
set -euo pipefail

# Create pixy environment
#mamba env create -f pixy.yaml

# Load pixy environment
source /gpfs/home/igyuricz/mambaforge/etc/profile.d/conda.sh
conda activate /gpfs/home/igyuricz/mambaforge/envs/snakemake/envs/pixy

# Variables
vcf="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/downstream_analysis/Nucleotide_diversity/Output/final.vcf.gz"
group_list="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/downstream_analysis/Nucleotide_diversity/samples_per_year_group.tsv"
output_folder="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/downstream_analysis/Nucleotide_diversity/Output"
output_prefix="full"

# Run pixy
pixy --vcf $vcf \
     --populations $group_list \
     --window_size 5000 \
     --n_cores 4 \
     --output_folder $output_folder \
     --output_prefix $output_prefix \
     --stats pi

echo "pixy analysis complete."