#!/bin/bash

# Creating a list of samples with the paths to the VCFs for each chromosome
input_dir="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4"
output_dir="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/VCFs"

# 7 samples failed to generate VCFs because there was something off with their BAM headers.
# Excluding them for now
exclude_list=("ERR114340" "ERR123900" "ERR123901" "ERR123902" "ERR123903" "ERR2496568" "ERR2496594")

# Loop through each line in the samples file
while IFS= read -r line; do
# Check if $line is NOT in the exclude list
    exclude=false
    for exclude_item in "${exclude_list[@]}"; do
        if [[ "$line" == "$exclude_item" ]]; then
            exclude=true
            break
        fi
    done
     # If the line is not in the exclude list, add it to the output file
    if [[ "$exclude" == false ]]; then
        echo $line
        # Create one file for each chromosome
        for chr in 1 2 3 4 5 6 7 8 9 10 11 12 13 14
        do 
    # For each line, write it to the TSV file with other columns
            path=$(ls $input_dir/gVCFs/chr${chr}/${line}.chr${chr}.g.vcf)
            echo -e "${line}\t${path}" >> $output_dir/gvcf_chr${chr}_list.tsv
        done
    fi
done < $input_dir/sample_list.tsv