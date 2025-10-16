#!/bin/bash
#SBATCH -J Generate_BAM
#SBATCH -t 24:00:00
#SBATCH -c 8
#SBATCH --mem-per-cpu=10g
#SBATCH --array=0-42
#SBATCH --output=/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/Logs/Step1_%a.out

###### Loading libraries
module load bwa tabix blast-plus vcftools bcftools/1.13-76jesdj plink/1.9-beta6.27-nvy4vrx gatk sratoolkit samtools trimmomatic datamash
module load gsl zlib 
module load bedtools2

# Define variables
fastq_dir="/oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/South_America_fastq"
sample_list="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/sample_list.tsv"
running_dir="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4"
chunk_size=20
start=$((SLURM_ARRAY_TASK_ID * chunk_size + 1))
end=$((start + chunk_size - 1))

# Adjust the end value for the last chunk
if [ $SLURM_ARRAY_TASK_ID -eq 42 ]; then
  end=848
fi

# Extract the chunk of samples for this job
sed -n "${start},${end}p" $sample_list > $running_dir/sample_list_${SLURM_ARRAY_TASK_ID}.tsv

# Show the chunk being processed
echo "Processing samples from line $start to $end"

sh $running_dir/Step1_generate_BAM.sh \
-i $running_dir/sample_list_${SLURM_ARRAY_TASK_ID}.tsv \
-b $running_dir/bam -f $fastq_dir -u $running_dir/unpaired_fastq \
-s $running_dir/stats -k /oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/Data_WGS_UNC/TruSeq3-PE.fa \
-r run${SLURM_ARRAY_TASK_ID}