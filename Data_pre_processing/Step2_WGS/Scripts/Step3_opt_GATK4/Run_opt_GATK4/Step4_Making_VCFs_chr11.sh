#!/bin/bash
#SBATCH -J Making_VCFs_chr11
#SBATCH -t 24:00:00
#SBATCH -c 1
#SBATCH --mem-per-cpu=10g
#SBATCH --output=/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/Logs/Step4_chr11.out

# Define variables
analysis="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4"
container="/nfs/jbailey5/baileyweb/bailey_share/bin/opti_gatk4_230825.sif"
ref_dir="/oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/Data_WGS_UNC"

# Run the command using the specific chunk of samples
singularity exec -B $analysis:/opt/input -B $ref_dir:/opt/ref $container \
MakingVCFs -c 11 \
-v /opt/input/VCFs \
-t /opt/ref/core_chr11.list