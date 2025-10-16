#!/bin/bash
#SBATCH -J Merging_VCFs
#SBATCH -t 24:00:00
#SBATCH -c 8
#SBATCH --mem=60g

###### Loading modules
module load gatk

# Define variables
running_dir="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/VCFs"

# Create list of final annotated VCFs
ls $running_dir/Chr*.pass.merged.annotated.vcf.gz  | xargs -n 1 basename | sort -V > $running_dir/annotated_vcfs.list

cd $running_dir

gatk MergeVcfs -I annotated_vcfs.list -O final_merged_annotated.vcf.gz



