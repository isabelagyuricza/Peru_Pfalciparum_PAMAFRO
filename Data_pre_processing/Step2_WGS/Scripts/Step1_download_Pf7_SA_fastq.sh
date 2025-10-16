#!/bin/bash

#SBATCH --job-name=download_fastq
#SBATCH --output=/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Logs/download_fastq_Pf7.out
#SBATCH --error=/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Logs/download_fastq_Pf7.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=72:00:00

# Before running these, I setup the path where I wanted the fastq files to be by 
# running on the command line:
# > module load sratoolkit
# > vdb-config -i --interactive-mode textual
# > 4
# > /oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/South_America_fastq
# > Y

output_dir="/oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/South_America_fastq"
metadata_file="/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/pf7_SA_metadata.csv"

module load sratoolkit

mkdir -p $output_dir
cd $output_dir

# Create list of accession numbers from the Pf7 metadata for South America that I have.
# Accession numbers are on the 10th columns, but some have several split by commas. 
awk -F ',' '{print $10, $11, $12, $13}' $metadata_file | \
    tr -d '"' | tr ' ' '\n' | grep '^ER'  > /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/AN_Pf7_SouthAmerica.txt

cat /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/AN_Pf7_SouthAmerica.txt | while read line
    do 
        echo $line
        fastq1="/oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/Pf7/South_America_fastq/${line}_1.fastq.gz"
        fastq2="/oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/Pf7/South_America_fastq/${line}_2.fastq.gz"
        # Check if the output files already exist
        if [ -e "$fastq1" ] && [ -e "$fastq2" ]; then
            echo "Files for $line already exist, skipping."
        else
            fasterq-dump --threads 8 --progress $line
            gzip *.fastq
        fi
    done