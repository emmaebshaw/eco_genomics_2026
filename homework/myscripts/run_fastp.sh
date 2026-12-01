#!/bin/bash
#SBATCH --job-name=run_fastp
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --output=./slurmOutput/%x.%A_%a.out
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --array=1-43
#SBATCH --mail-type=all
#SBATCH --mail-user=Emma.Shaw@uvm.edu

#load modules
module load gcc
module load fastp

##change path to where raw reads live
RAW_READS=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/mydata/raw

##comment out once done 
mkdir -p $RAW_READS
##change path to trimmed
OUTDIR=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/fastp
mkdir -p $OUTDIR

# Get list of R1 files
R1_LIST=($(ls $RAW_READS/*_1.fq.gz | sort))
R1=${R1_LIST[$SLURM_ARRAY_TASK_ID-1]}

# Derive R2
R2=${R1/_1.fq.gz/_2.fq.gz}

# Extract sample name
SAMPLE=$(basename $R1 _1.fq.gz)

echo "Processing sample: $SAMPLE"
echo "R1: $R1"
echo "R2: $R2"

fastp \
    -w 4 \
    -i $R1 \
    -I $R2 \
    -o $OUTDIR/${SAMPLE}_R1_fastp_trimmed.fastq.gz \
    -O $OUTDIR/${SAMPLE}_R2_fastp_trimmed.fastq.gz \
    --html /users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/fastp/${SAMPLE}.html \
    --json $OUTDIR/${SAMPLE}fastp.json
    