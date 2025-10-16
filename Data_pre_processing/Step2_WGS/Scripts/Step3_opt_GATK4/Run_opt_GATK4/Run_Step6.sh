#!/bin/bash
#SBATCH -J Gather_and_Filter_VCFs
#SBATCH -t 24:00:00
#SBATCH -c 8
#SBATCH --mem-per-cpu=60g

###### Creating arguments
module load tabix gatk bcftools/1.13-76jesdj
module load r/4.3.1-lmofgb4

# Define variables
running_dir="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4"

sh $running_dir/Step6_Gather_and_Filter_VCFs.sh -ms 4 -v $running_dir/VCFs -mi 4