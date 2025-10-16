#!/bin/bash

#SBATCH --job-name=download_fastq
#SBATCH --output=/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Logs/download_fastq_Guyana_run5.out
#SBATCH --error=/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Logs/download_fastq_Guyana_run5.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=72:00:00

# Before running these, I setup the path where I wanted the fastq files to be by 
# running on the command line:
# > vdb-config -i --interactive-mode textual
# > 4
# > /oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/South_America_fastq
# > Y

module load sratoolkit

mkdir -p /oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/South_America_fastq
cd /oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/South_America_fastq

cat /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Guyana_SRA_list.txt | while read line
    do 
        echo $line
        fastq1="/oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/South_America_fastq/${line}_1.fastq.gz"
        fastq2="/oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/South_America_fastq/${line}_2.fastq.gz"
        # Check if the output files already exist
        if [ -e "$fastq1" ] && [ -e "$fastq2" ]; then
            echo "Files for $line already exist, skipping."
        else
            fasterq-dump --threads 8 --progress $line
            gzip *.fastq
        fi
    done