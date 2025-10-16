#!/bin/bash
#SBATCH -J Making_gVCFs_chr13
#SBATCH -t 12:00:00
#SBATCH -c 8
#SBATCH --mem-per-cpu=10g
#SBATCH --array=0-42
#SBATCH --output=/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/Logs/Step2_chr13_%a.out

# Define variables
running_dir="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4"
container="/nfs/jbailey5/baileyweb/bailey_share/bin/opti_gatk4_230825.sif"

# Run the command using the specific chunk of samples. Using the sample list that was generated in Step1. 
singularity exec -B $running_dir:/opt/input $container \
MakingGVCFs -i $running_dir/sample_list_${SLURM_ARRAY_TASK_ID}.tsv \
-c 13 \
-b /opt/input/bam \
-g /opt/input/gVCFs