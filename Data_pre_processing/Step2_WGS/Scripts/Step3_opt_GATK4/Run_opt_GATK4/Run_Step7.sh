#!/bin/bash
#SBATCH -J Annotation_VCFs
#SBATCH -t 24:00:00
#SBATCH -c 8
#SBATCH --mem=60g

###### Loading modules
module load tabix

# Define variables
running_dir="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4"

# Create list of final VCFs
ls $running_dir/VCFs/Chr*.pass.merged.vcf.gz | xargs -n 1 basename | sed 's/\.vcf\.gz//' > $running_dir/vcf_list.txt

sh $running_dir/Step7_Annotating_VCFs.sh -i $running_dir/vcf_list.txt -v $running_dir/VCFs