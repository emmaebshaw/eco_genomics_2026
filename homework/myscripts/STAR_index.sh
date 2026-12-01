#!/bin/bash
#SBATCH --job-name=STAR_index
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --output=./slurmOutput/%x.%j.out
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=80G
#SBATCH --mail-type=all
#SBATCH --mail-user=Emma.Shaw@uvm.edu


## change to directory
cd /users/e/s/eshaw7/projects/eco_genomics__2026/homework/mydata/genome
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export TMPDIR="$LOCAL_SCRATCH"

mkdir -p genomeIndex

## load software
module load gcc
module load star

## run STAR
STAR \
--runMode genomeGenerate \
--genomeDir genomeIndex \
--genomeFastaFiles GCF_052040795.2_GRCz13ab_genomic.fna \
--runThreadN 8 \
--sjdbGTFfile genomic.gff \
--sjdbGTFtagExonParentTranscript Parent

