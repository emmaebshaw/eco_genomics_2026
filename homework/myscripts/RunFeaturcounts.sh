#!/bin/bash
#SBATCH --job-name=featureCounts
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --output=./slurmOutput/%x.%j.out
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=80G
#SBATCH --mail-type=all
#SBATCH --mail-user=Emma.Shaw@uvm.edu


# Load modules 
module load subread/2.0.8

# Define directories
BAM_DIR=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/star
GTF=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/mydata/genome/genomic.gtf

OUT_DIR=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/counts
mkdir -p $OUT_DIR

featureCounts \
    -T 4 \
    -p --countReadPairs \
    -s 0 \
    -a $GTF \
    -o $OUT_DIR/gene_counts.txt \
    $BAM_DIR/*.bam