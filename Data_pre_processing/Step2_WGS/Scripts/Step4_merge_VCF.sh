#!/bin/bash

# Concatenate South America VCFs (by optimized GATK4) and MIP Peru VCFs
# Isabela Gerdes Gyuricza - 5/12/2025

# Setting up input and output folders
gatk_vcf_dir='/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/VCFs'
ibc2_vcf_dir='/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/IBC2F_MIPs_Peru_NAMRU_Cayetano/Output/merged_files_run2/Stats_and_variant_calling'
output_folder='/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output'

# Loading libraries
module load samtools vcftools bcftools tabix gatk

# Creating output folder if does not exist 
mkdir -p $output_folder/tmp

############################## Starting with GATK VCF ##################################
echo 'Processing GATK VCF'

# Rename the chromosomes so they match the MIP VCF
echo "Changing chromosome names from ..."
bcftools query --format '%CHROM\n' $gatk_vcf_dir/final_merged_annotated.vcf.gz | uniq

bcftools annotate $gatk_vcf_dir/final_merged_annotated.vcf.gz \
    --rename-chrs /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/rename_vcf_chrs.txt \
    --output-type v -o $output_folder/tmp/gatk_renamed.vcf

echo "... to:"
bcftools query --format '%CHROM\n' $output_folder/tmp/gatk_renamed.vcf | uniq

# Compressing and indexing the temporary vcf so we can filter based on the SNP file
bgzip -c $output_folder/tmp/gatk_renamed.vcf > $output_folder/tmp/gatk_renamed.vcf.gz
bcftools index --csi $output_folder/tmp/gatk_renamed.vcf.gz
tabix -p vcf $output_folder/tmp/gatk_renamed.vcf.gz

# Creating a file with the positions of SNPs in the MIP VCF
bcftools query -f '%CHROM\t%POS\n' $ibc2_vcf_dir/variants.vcf.gz > $output_folder/tmp/MIP_positions.txt 

# Filtering GATK VCF to only the SNPs positions in the final MIP IBC2F VCF
echo "Filtering based on SNPs present in the IBC2F MIP VCF"
bcftools view $output_folder/tmp/gatk_renamed.vcf.gz --targets-file $output_folder/tmp/MIP_positions.txt \
    --output-type v -o $output_folder/tmp/gatk_renamed_filtered.vcf 

# Compressing and indexing the temporary vcf so we can merge
bgzip -c $output_folder/tmp/gatk_renamed_filtered.vcf > $output_folder/tmp/gatk_renamed_filtered.vcf.gz
bcftools index --csi $output_folder/tmp/gatk_renamed_filtered.vcf.gz
tabix -p vcf $output_folder/tmp/gatk_renamed_filtered.vcf.gz

############################## Merging... ##################################
echo 'Merging the two VCFs...'

# Now, merging this file with the IBC2F MIP VCF data
bcftools merge $output_folder/tmp/gatk_renamed_filtered.vcf.gz $ibc2_vcf_dir/variants.vcf.gz  \
    --output-type v -o ${output_folder}/tmp/Pf7_Guyana_Peru_merged.vcf

# Compressing final file
bgzip -c ${output_folder}/tmp/Pf7_Guyana_Peru_merged.vcf > $output_folder/Pf7_Guyana_Peru_merged.vcf.gz

# Index
bcftools index --csi $output_folder/Pf7_Guyana_Peru_merged.vcf.gz
tabix -p vcf $output_folder/Pf7_Guyana_Peru_merged.vcf.gz

# Clean up temporary files
echo "Removing temporary files"
rm -r $output_folder/tmp

echo 'All done!'
