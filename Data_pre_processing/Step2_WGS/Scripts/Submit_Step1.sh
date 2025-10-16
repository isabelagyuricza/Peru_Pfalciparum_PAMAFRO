#!/bin/bash

# Job submission script for Slurm job array

#SBATCH --job-name=chr_filter_samples
#SBATCH -o /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Logs/filter_samples_chr_%A_%a.out
#SBATCH --array=1-14           
#SBATCH -t 48:00:00        
#SBATCH --mem=32G             
#SBATCH -N 1             

# Create log directory 
mkdir -p /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Logs

# Pass the chromosome number to the processing script
./Step1_filter_samples.sh $SLURM_ARRAY_TASK_ID