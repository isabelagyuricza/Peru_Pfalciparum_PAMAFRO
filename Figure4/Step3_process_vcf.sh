#!/bin/bash
set -euo pipefail

# Load snpEff environment
source /gpfs/home/igyuricz/mambaforge/etc/profile.d/conda.sh
conda activate /gpfs/home/igyuricz/mambaforge/envs/snakemake/envs/snpeff-env
module load samtools vcftools bcftools tabix

# -------------------- VARIABLES --------------------
vcf_file="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/Stats_and_variant_calling_monomorphic/variants.vcf.gz"
sample_list="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/samples_to_keep_IBC2F.txt"
snpeff_genome="Pf3D7_snpEff"
snpeff_dir="/gpfs/home/igyuricz/mambaforge/envs/snakemake/envs/snpeff-env/share/snpeff-5.2-1"
output_folder="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/downstream_analysis/Nucleotide_diversity/Output"

mkdir -p ${output_folder}/tmp

# -------------------- STEP 1: Subset VCF --------------------
echo "Subsetting VCF to good coverage samples"
bcftools view -S ${sample_list} --force-samples ${vcf_file} -Oz \
    -o ${output_folder}/tmp/subset.vcf.gz
tabix -p vcf ${output_folder}/tmp/subset.vcf.gz

# -------------------- STEP 2: Annotate --------------------
echo "Annotating VCF"
java -Xmx4g -jar ${snpeff_dir}/snpEff.jar ${snpeff_genome} ${output_folder}/tmp/subset.vcf.gz > ${output_folder}/tmp/annotated.vcf
bgzip -f ${output_folder}/tmp/annotated.vcf
tabix -p vcf ${output_folder}/tmp/annotated.vcf.gz

# -------------------- STEP 3: Filtering --------------------

# Filter for max 2 alleles
echo "Filtering sites to max 2 alleles"
bcftools view -M2 ${output_folder}/tmp/annotated.vcf.gz -Oz -o ${output_folder}/tmp/max2.vcf.gz
tabix -p vcf ${output_folder}/tmp/max2.vcf.gz

# Fill tags
echo "Filling missing INFO tags"
bcftools +fill-tags ${output_folder}/tmp/max2.vcf.gz -Oz -o ${output_folder}/tmp/max2_filled.vcf.gz -- -t AC,AF,AN,NS
tabix -p vcf ${output_folder}/tmp/max2_filled.vcf.gz

# -------------------- STEP 4: Monomorphic --------------------
echo "Identifying monomorphic variants"
bcftools view ${output_folder}/tmp/max2_filled.vcf.gz | \
    awk 'BEGIN {OFS="\t"} /^#/ {print; next} ($5 == "." || $5 == $4)' | \
    bgzip -c > ${output_folder}/tmp/mono_unfiltered.vcf.gz
tabix -p vcf ${output_folder}/tmp/mono_unfiltered.vcf.gz

echo "Filtering high-quality monomorphic variants"
bcftools view -i 'F_MISSING <= 0.5 && INFO/DP > 10' ${output_folder}/tmp/mono_unfiltered.vcf.gz -Oz \
    -o ${output_folder}/mono_filtered.vcf.gz
tabix -p vcf ${output_folder}/mono_filtered.vcf.gz
count=$(bcftools view -H ${output_folder}/mono_filtered.vcf.gz | wc -l)
echo "Monomorphic count (filtered): $count"

# Apply quality and missingness filters
echo "Filtering high-quality variants"
bcftools view -i 'F_MISSING <= 0.5 && QUAL >= 30' ${output_folder}/tmp/max2_filled.vcf.gz -Oz \
    -o ${output_folder}/tmp/filtered.vcf.gz
tabix -p vcf ${output_folder}/tmp/filtered.vcf.gz

# -------------------- STEP 5: Synonymous Variants --------------------
echo "Filtering biallelic SNPs"
bcftools view -m2 -M2 -v snps ${output_folder}/tmp/filtered.vcf.gz -Oz \
    -o ${output_folder}/tmp/bi.vcf.gz
tabix -p vcf ${output_folder}/tmp/bi.vcf.gz

echo "Filtering synonymous variants"
bcftools view -i 'INFO/ANN ~ "synonymous_variant"' ${output_folder}/tmp/bi.vcf.gz -Oz \
    -o ${output_folder}/syn.vcf.gz
tabix -p vcf ${output_folder}/syn.vcf.gz
count=$(bcftools view -H ${output_folder}/syn.vcf.gz | wc -l)
echo "Synonymous count: $count"

# -------------------- STEP 6: Combine --------------------
echo "Concatenating synonymous and monomorphic variants"
bcftools concat --allow-overlaps ${output_folder}/syn.vcf.gz \
    ${output_folder}/mono_filtered.vcf.gz -Oz -o ${output_folder}/final.vcf.gz
tabix -p vcf ${output_folder}/final.vcf.gz

count=$(bcftools view -H ${output_folder}/final.vcf.gz | wc -l)
echo "Final variant count: $count"

# -------------------- STEP 7: Clean up --------------------
#rm -rf ${output_folder}/tmp

# -------------------- DONE --------------------
echo "VCF preparation completed."