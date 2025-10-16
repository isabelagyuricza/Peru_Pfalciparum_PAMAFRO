#!/bin/bash

# This script process the combined vcf file for downstream analysis.
# Isabela Gerdes Gyuricza - 9/12/2024

# Setting up input and output folders
input_folder='/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output'
output_folder='/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output'

# Loading libraries
module load samtools vcftools bcftools tabix

# Creating temporary directory
mkdir -p ${output_folder}/tmp

# Removing INDELs
echo "Removing INDELs"
vcftools --gzvcf ${input_folder}/Pf7_Guyana_Peru_merged.vcf.gz --remove-indels --recode --recode-INFO-all \
    --out ${output_folder}/tmp/variants_SNPs_only

# Keeping only biallelic
echo "Removing non-biallelic"
 vcftools --vcf ${output_folder}/tmp/variants_SNPs_only.recode.vcf --min-alleles 2 --max-alleles 2 \
    --out ${output_folder}/tmp/variants_biallelic_only --recode

# Filtering based on SNP missingness and minQ (You can use different thresholds based on your data and research questions)
echo "Filtering based on quality and SNP missingness"
vcftools --vcf ${output_folder}/tmp/variants_biallelic_only.recode.vcf --max-missing 0.5  --minQ 30 --recode --recode-INFO-all \
    --out ${output_folder}/tmp/variants_biallelic_only_p05q30

# Filtering based on sample missingness
vcftools --vcf ${output_folder}/tmp/variants_biallelic_only_p05q30.recode.vcf --missing-indv

# Move the missing file to output directory
mv out.imiss ${output_folder}/tmp/out.imiss

awk '!/IN/' ${output_folder}/tmp/out.imiss | cut -f5 > ${output_folder}/tmp/totalmissing
# 50% missingness based on the data and check how many samples remaining 
awk '$5 > 0.5' ${output_folder}/tmp/out.imiss | cut -f1 > ${output_folder}/tmp/low50DP.indv

# Remove samples with a lot of missingness based on the threshold
echo "Filtering based on sample missingness"
vcftools --vcf ${output_folder}/tmp/variants_biallelic_only_p05q30.recode.vcf --remove ${output_folder}/tmp/low50DP.indv --recode --recode-INFO-all \
    --out ${output_folder}/tmp/variants_biallelic_only_p05q30sample05

# Compressing final file
echo "Compressing final output"
bgzip -c ${output_folder}/tmp/variants_biallelic_only_p05q30sample05.recode.vcf > ${output_folder}/Pf7_Guyana_Peru_final_processed.vcf.gz

# Index
bcftools index --csi ${output_folder}/Pf7_Guyana_Peru_final_processed.vcf.gz
tabix -p vcf ${output_folder}/Pf7_Guyana_Peru_final_processed.vcf.gz

# Clean up temporary files
echo "Removing temporary files"
rm -r ${output_folder}/tmp

echo "All done!"