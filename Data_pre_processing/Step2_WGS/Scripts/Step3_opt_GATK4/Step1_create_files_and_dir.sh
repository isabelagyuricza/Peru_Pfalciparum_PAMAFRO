# I have SRA numbers from Guyana files (Dan Neafsey group) and other
# South America countries from Pf7. I need to create an unique
# sample list to run GATK4. 
cat /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Guyana_SRA_list.txt \
/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/AN_Pf7_SouthAmerica.txt \
    > /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/South_America_sample_list.txt

# Copying to output folder
cp /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/South_America_sample_list.txt \
/nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/sample_list.tsv

# Also, creating output directories for GATK4 output
mkdir /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/bam
mkdir /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/stats
mkdir /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/unpaired_fastq
mkdir /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/gVCFs
mkdir /nfs/jbailey5/baileyweb/igyuricz/pfhrp_deletion_project/Pf7_WGS_analysis/Output/opt_GATK4/VCFs

# Also, Karamoko's pipeline looks for files that have a pattern of *_R1 and *_R2. 
# Pf7 fastq files show up as *_1 and *_2. Changing that..
cd /oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/IDEEL_Pf6K_vcfs/South_America_fastq

for file in *_1.fastq.gz; do 
    new_name="${file/_1.fastq.gz/_R1.fastq.gz}"
    echo "Renaming $file to $new_name"
    mv "$file" "$new_name"
done

for file in *_2.fastq.gz; do 
    new_name="${file/_2.fastq.gz/_R2.fastq.gz}"
    echo "Renaming $file to $new_name"
    mv "$file" "$new_name"
done




