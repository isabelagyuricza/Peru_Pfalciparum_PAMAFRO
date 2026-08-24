#!/bin/bash
set -euo pipefail

# This script runs pixy using all samples and 100 reproducible datasets downsampled to the smallest year-group sample size.

source /gpfs/home/igyuricz/mambaforge/etc/profile.d/conda.sh
conda activate /gpfs/home/igyuricz/mambaforge/envs/snakemake/envs/pixy

# Variables
vcf="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/downstream_analysis/Nucleotide_diversity/Output/final.vcf.gz"
group_list="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/downstream_analysis/Nucleotide_diversity/samples_per_year_group.tsv"
output_folder="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/downstream_analysis/Nucleotide_diversity/Output"
rarefied_folder="${output_folder}/rarefied"
population_folder="${rarefied_folder}/population_files"

n_replicates=100
seed=12345

mkdir -p "$output_folder"
mkdir -p "$rarefied_folder"
mkdir -p "$population_folder"

# Run pixy using all available samples
pixy --vcf "$vcf" \
     --populations "$group_list" \
     --window_size 5000 \
     --n_cores 4 \
     --output_folder "$output_folder" \
     --output_prefix "full" \
     --stats pi

# This is the mininum number of samples I have across all year groups..
minimum_sample_size=18

echo "Rarefying each year group to ${minimum_sample_size} samples."

# Extract all year groups
mapfile -t year_groups < <(
    awk -F'\t' '{print $2}' "$group_list" | sort -u
)

# Run 100 reproducible rarefied pixy analyses
for replicate in $(seq 1 "$n_replicates"); do

    replicate_number=$(printf "%03d" "$replicate")
    replicate_file="${population_folder}/population_${replicate_number}.tsv"

    > "$replicate_file"

    for year_group in "${year_groups[@]}"; do

        random_source_seed="${seed}_${replicate_number}_${year_group}"

        awk -F'\t' -v group="$year_group" '$2 == group' "$group_list" |
            shuf \
                --random-source=<(openssl enc -aes-256-ctr \
                    -pass pass:"$random_source_seed" \
                    -nosalt \
                    </dev/zero 2>/dev/null) \
                -n "$minimum_sample_size" \
            >> "$replicate_file"

    done

    pixy --vcf "$vcf" \
         --populations "$replicate_file" \
         --window_size 5000 \
         --n_cores 4 \
         --output_folder "$rarefied_folder" \
         --output_prefix "rarefied_${replicate_number}" \
         --stats pi

done

echo "Full and rarefied pixy analyses complete."