#!/bin/bash
#SBATCH --job-name=STAR_map
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --output=./slurmOutput/%x.%A_%a.out
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=80G
#SBATCH --array=1-43
#SBATCH --mail-type=all
#SBATCH --mail-user=Emma.Shaw@uvm.edu

## change to directory
cd /users/e/s/eshaw7/projects/eco_genomics__2026/homework/mydata/genome/genomeIndex
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export TMPDIR=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/star/tmp
mkdir -p "$TMPDIR"


## load software
module load gcc
module load star
module load samtools

READS=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/fastp
OUT=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/star
mkdir -p $OUT

# Get list of R1 files
R1_LIST=($(ls $READS/*R1_fastp_trimmed.fastq.gz | sort))
R1=${R1_LIST[$SLURM_ARRAY_TASK_ID-1]}

# Derive R2
R2=${R1/R1_fastp_trimmed.fastq.gz/R2_fastp_trimmed.fastq.gz}

# Extract sample name
SAMPLE=$(basename $R1 R1_fastp_trimmed.fastq.gz)


STAR --genomeDir . \
--runThreadN $SLURM_CPUS_PER_TASK \
--readFilesCommand gunzip -c \
--readFilesIn "${R1}" "${R2}" \
--outFileNamePrefix "${OUT}/${SAMPLE}" \
--outSAMtype SAM \
--outStd SAM \
--outSAMunmapped Within \
--outSAMattributes Standard \
--quantMode GeneCounts \
| samtools sort -@ $SLURM_CPUS_PER_TASK \
-o "${OUT}/${SAMPLE}.bam" \
-T "${TMPDIR}/${SAMPLE}tmp" -