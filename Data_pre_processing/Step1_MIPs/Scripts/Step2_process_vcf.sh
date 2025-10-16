# This script processes and filters VCF files for downstream analysis. 
# This is an adaptation from Abebe Fola's script 
# Isabela Gerdes Gyuricza - 2/19/2025

# Setting up input and output folders
input_folder='/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/Stats_and_variant_calling'
output_folder='/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/processed_vcf'

# Sample list file to keep based on at least 5X coverage
sample_list='/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/samples_to_keep_IBC2F.txt'

# Loading libraries
module load samtools vcftools bcftools tabix

# Creating directory if does not exist
mkdir -p ${output_folder}

# Subset VCF to retain only samples in the provided list
bcftools view -S ${sample_list} --force-samples ${input_folder}/variants.vcf.gz -Oz -o ${output_folder}/subset_variants.vcf.gz

# Removing INDELs
vcftools --gzvcf ${output_folder}/subset_variants.vcf.gz --remove-indels --recode --recode-INFO-all \
--out ${output_folder}/variants_SNPs_only

# Keeping only biallelic SNPs
vcftools --vcf ${output_folder}/variants_SNPs_only.recode.vcf --min-alleles 2 --max-alleles 2 \
--out ${output_folder}/variants_biallelic_only --recode

# Filtering based on SNP missingness and minQ (You can use different thresholds based on your data and research questions)
vcftools --vcf  ${output_folder}/variants_biallelic_only.recode.vcf --max-missing 0.5  --minQ 30 --recode --recode-INFO-all \
--out ${output_folder}/variants_biallelic_only_p05q30

# Filtering based on sample missingness
vcftools --vcf ${output_folder}/variants_biallelic_only_p05q30.recode.vcf --missing-indv --out ${output_folder}/missingness_stats
# Extract missingness values
awk '!/IN/' ${output_folder}/missingness_stats.imiss | cut -f5 > ${output_folder}/totalmissing
# Identify samples with >50% missing data
awk '$5 > 0.5' ${output_folder}/missingness_stats.imiss | cut -f1 > ${output_folder}/low50DP.indv # Remove samples with high missingness
vcftools --vcf ${output_folder}/variants_biallelic_only_p05q30.recode.vcf --remove ${output_folder}/low50DP.indv --recode --recode-INFO-all \
--out ${output_folder}/variants_biallelic_only_p05q30sample05

# Compressing final vcf
bgzip -c ${output_folder}/variants_biallelic_only_p05q30sample05.recode.vcf > ${output_folder}/processed_variants.vcf.gz

# Indexing the final VCF
bcftools index -c ${output_folder}/processed_variants.vcf.gz
tabix -p vcf ${output_folder}/processed_variants.vcf.gz