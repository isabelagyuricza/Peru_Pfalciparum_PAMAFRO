#!/bin/bash
#SBATCH -J Generate_BAMs
#SBATCH -t 24:00:00
#SBATCH -c 8
#SBATCH --mem-per-cpu=10g

###### Setting arguments
usage() { echo -e "Usage: $0 [-i <input list>] [-f <fastq directory>] [-b <bam directory>] [-u <unpaired directory>] [-s <stat directory>] [-k <kit name>]" 2>&1
 echo -e "-i : list of sample IDs in a text file "
 echo -e "-f: full path to the fastq files"
 echo -e "-u: directory to keep unpaired fastqs after trimming "
 echo -e "-s: directory to keep QC stats"
 echo -e "-k: name of the library prep kit (Ex.: TruSeq3-PE.fa, /opt/data/Nextera-PE.fa)"
 echo -e "-r: run name (Ex: run1), useful if you run the pipeline on separate samplesets simultaneously"
 exit 1
}

if [[ ! $@ =~ ^\-.+ ]]
then
  usage
fi


while getopts i:f:b:u:s:k:r: flag
do
    case "${flag}" in
        i) input=${OPTARG};;
        f) fastq_dir=${OPTARG};;
        b) bam_dir=${OPTARG};;
        u) unpaired_dir=${OPTARG};;
        s) stat_dir=${OPTARG};;
        k) lib_kit=${OPTARG};;
        r) run_name=${OPTARG};;
    esac
done

ref_dir="/oscar/data/jbailey5/shared/WGS_works_Karamoko/scripts/Data_WGS_UNC"

#### Fastq trimming, reads mapping onto the reference genome, bam processing, subsampling human and Plasmodium falciparum specific bams
cd $bam_dir
for i in $(cat $input)
  do
  cd $fastq_dir
    trimmomatic PE "$i"_R1*.fastq.gz  "$i"_R2*.fastq.gz $unpaired_dir/"$i"_R1_paired.fq.gz $unpaired_dir/"$i"_R1_unpaired.fq.gz $unpaired_dir/"$i"_R2_paired.fq.gz $unpaired_dir/"$i"_R2_unpaired.fq.gz  ILLUMINACLIP:$lib_kit:2:30:10 LEADING:3 TRAILING:3 MINLEN:36  SLIDINGWINDOW:5:20 -threads 12
    mv "$i"*_R*_unpaired.fq.gz $unpaired_dir
    cd $bam_dir
    bwa mem -t 20 -M -R "@RG\tID:'$i'\tLB:'$i'\tPL:illumina\tSM:'$i'\tPU:'$i'" $ref_dir/Pf3D7_human.fa $fastq_dir/"$i"_R1_paired.fq.gz $fastq_dir/"$i"_R2_paired.fq.gz > "$i".sam
    gatk --java-options "-Xmx40g -Xms40g" SamFormatConverter -R $ref_dir/Pf3D7_human.fa -I "$i".sam -O "$i".bam
    gatk --java-options "-Xmx40g -Xms40g" CleanSam -R $ref_dir/Pf3D7_human.fa -I "$i".bam -O "$i".clean.bam
    gatk --java-options "-Xmx40g -Xms40g" SortSam -R $ref_dir/Pf3D7_human.fa -I "$i".clean.bam -O "$i".sorted.bam -SO coordinate --CREATE_INDEX true
    gatk --java-options "-Xmx40g -Xms40g" MarkDuplicates -R $ref_dir/Pf3D7_human.fa -I "$i".sorted.bam -O "$i".sorted.dup.bam -M "$i"_dup_metrics.tsv
    samtools view -b -h "$i".sorted.dup.bam -T $ref_dir/Pf3D7.fasta -L $ref_dir/Pf3D7_core.bed > "$i".sorted.dup.pf.bam
    samtools view -b -h "$i".sorted.dup.bam -T $ref_dir/genome.fa -L $ref_dir/human.bed > "$i".sorted.dup.hs.bam
    samtools index -bc "$i".sorted.dup.pf.bam
    rm "$i".sam
 done 