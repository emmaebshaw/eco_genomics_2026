# Final Project Notebook

## Emma Shaw

## Intro to Ecological Genomics Fall 2026

------------------------------------------------------------------------

### Personal Workflow Overview:

Raw reads files were filtered using fastp v0.23.4. Quality control was conducted using multiqc v1.15. STAR v2.7.11a was then used to create a genome index before being used to align trimmed reads to reference genome. SAMtools v 1.19.2 was used to convert STAR output to BAM files. Then, featureCounts v2.0.8 was used to generate a counts.txt file. The counts.txt file was reformatted to match DESeq required input. A metadata file was created. DESeq2 v1.48.2was used to conduct differential expression analyses with a \~treatment setup. TopGO v2.60.1was used to perform signed GO analyses for all within size treatment and within immune treatment comparisons. TopGO v2.60.1 was then used to perform GO analyses on differential expressed module eigengenes identified in WGCNA. UpSet and Volcano polts were then generated to visualize differential expression results.

------------------------------------------------------------------------

### Fastp:

Trim adapter sequences from raw reads files, generate trimmed fastq.gz files for each forward and backward read.

``` bash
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

# make directory for raw reads if it doesn't already exist
mkdir -p $RAW_READS

##set out directory to deisred location for trimmed read & make directory if needed
OUTDIR=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/fastp
mkdir -p $OUTDIR

# Get list of R1 files (forward reads)
R1_LIST=($(ls $RAW_READS/*_1.fq.gz | sort))
R1=${R1_LIST[$SLURM_ARRAY_TASK_ID-1]}

# Match R2 files to R1 files 
R2=${R1/_1.fq.gz/_2.fq.gz}

# Extract base sample name from file names
SAMPLE=$(basename $R1 _1.fq.gz)

# Tell the computer how to communicate what it's working on
echo "Processing sample: $SAMPLE"
echo "R1: $R1"
echo "R2: $R2"

###run fastp
# -w = sets number of worker threads
# -i= sets forward read input
# -I= sets backward read input
# -o = creates output trimmed forward read fastq.gz file
# -O = creates output trimmed backward read fastq.gz file
# --html = creates html reports for eah sample
# --json = creates individual json files for each sample
fastp \
    -w 4 \
    -i $R1 \
    -I $R2 \
    -o $OUTDIR/${SAMPLE}_R1_fastp_trimmed.fastq.gz \ 
    -O $OUTDIR/${SAMPLE}_R2_fastp_trimmed.fastq.gz \
    --html /users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/fastp/${SAMPLE}.html \
    --json $OUTDIR/${SAMPLE}fastp.json
    
```

------------------------------------------------------------------------

### Multi QC:

``` bash
# Change directory to folder where fastqc results folder lives
cd /users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults

# load multiqc modules
module load gcc
module load py-multiqc

# set data dir to where trimmed reads live
DATA_DIR=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/fastp/json

# make folder for multiqc report and set it to out dir
mkdir -p multiqc
OUT_DIR=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/multiqc

# run multiqc on fastqc_raw files
multiqc -v $DATA_DIR -o $OUT_DIR

#see what is in 
ls multiqc

# download html locally
```

------------------------------------------------------------------------

### STar Index:

create genome index for mapping using STAR

``` bash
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
# --runMode genomeGenerate = tells star to build an index
#--genomeDir genomeIndex = defines output directory for index files
#--genomeFastaFiles GCF_052040795.2_GRCz13ab_genomic.fna = provide ref genome
#--runThreadN 8 = set threads to 8
#--sjdbGTFfile genomic.gff = provide annotation file
#--sjdbGTFtagExonParentTranscript Parent = tell star how to read GFF file


STAR \
--runMode genomeGenerate \
--genomeDir genomeIndex \
--genomeFastaFiles GCF_052040795.2_GRCz13ab_genomic.fna \
--runThreadN 8 \
--sjdbGTFfile genomic.gff \
--sjdbGTFtagExonParentTranscript Parent
```

------------------------------------------------------------------------

### STAR map & SAMTools:

Create mapped BAM files using STAR

``` bash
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

###Run STAR
# --genomeDir . = sets genome directory to current working directory
# --runThreadN $SLURM_CPUS_PER_TASK = sets threads to number requested in slurm job
# --readFilesCommand gunzip -c = unzips input files
# --readFilesIn "${R1}" "${R2}" = points to input fastq files
# --outFileNamePrefix "${OUT}/${SAMPLE}" = creates output files
# --outSAMtype SAM = sets output file type to SAM
# --quantMode GeneCounts = tell star to count reads per gene while aligning
# | samtools sort -@ $SLURM_CPUS_PER_TASK \ = pipe to samtools to convert sam files to bam files
#-o "${OUT}/${SAMPLE}.bam" \
#-T "${TMPDIR}/${SAMPLE}tmp" -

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
```

------------------------------------------------------------------------

### FeatureCounts :

create counts.txt file -\> \# of transcripts for every gene in every sample

``` bash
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

###Run featurecounts
# -T = sets threads to 4
# -p = tells featurecounts that ther are paired end reads
# -s = denotes library is unstarnded
# -a = points to GTF annotation file
# -o = creates output files

featureCounts \
    -T 4 \
    -p --countReadPairs \
    -s 0 \
    -a $GTF \
    -o $OUT_DIR/gene_counts.txt \
    $BAM_DIR/*.bam
```

------------------------------------------------------------------------

### DESeq2:

Conduct differential expression analyses, save deseq output as .rds file.

``` r
library(DESeq2)

# Load the featureCounts text file

fc_output <- read.table("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/counts/gene_counts.txt", header = TRUE, sep = "\t", skip = 1, row.names = 1)



##################################################################################################
# Extract only the sample count columns (Column 6 onwards)
fc_output <- as.matrix(fc_output[, 6:ncol(fc_output)])

# Clean sample names (remove file paths/extensions from BAM headers)
colnames(fc_output) <- gsub(".*\\.star\\.","", colnames(fc_output))
colnames(fc_output) <- sub("_trim.*", "", colnames(fc_output))

# remove partial files. Merged versions already exist in matrix
drop <- c("F_7_1", "F_7_2", "F_32_1", "F_32_2", "F_33_1", "F_33_2")
fc_output <- fc_output[, !(colnames(fc_output) %in% drop)]

# create metadata
meta <- read.delim("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/mydata/Metadata/sampleTable.txt")
meta$sampleName <- sub(".*_(F_.*)\\.counts$", "\\1", meta$sampleName)

num <- as.numeric(gsub("\\D", "", meta$sampleName))
isdup <- grepl("dup", meta$sampleName)
meta <- meta[order(num, isdup), ]

# make metadata sampleName the rowname in metadata
meta$sampleName <- sub("F_22_dup" , "F_22dup", meta$sampleName)
rownames(meta) <- meta$sampleName
fc_output <- fc_output[, rownames(meta)]
all(meta$sampleName == colnames(fc_output))

#make column in meta called treatment, combining condition and type
meta$treatment <- paste(meta$type, meta$condition, sep = "_")
head(meta)

#look into counts distriburtion
colSums(fc_output)
mean(colSums(fc_output))
range(colSums(fc_output))

# make Deseq object
dds <- DESeqDataSetFromMatrix(countData = fc_output, colData=meta, 
                              design= ~ treatment)
# Filter out genes with too few reads - remove all genes with counts < 15 in more than 75% of samples, so ~28)
dds <- dds[rowSums(counts(dds) >= 15) >= 28,]
nrow(dds) 
dds <- DESeq(dds)
resultsNames(dds)

#save dds
saveRDS(dds, file = "dds.rds")
```

------------------------------------------------------------------------

### Signed TopGO:

Perform gene ontology anlyses on upregulated and downregulated genes for each comaprison

``` r
# Install TopGO package 
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("topGO")

# Install genome wide annotation for zebrafish
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("org.Dr.eg.db")

# Load packages
library(tidyverse)
library(topGO)
library(org.Dr.eg.db)
library(DESeq2)

# Load deseq object
dds <- readRDS("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/deseq/dds.rds")

# pull out each comaprison of interest
res_LSvsRS_C <- results(dds, contrast = c("treatment", "LS_Saline", "RS_Saline"))
res_SSvsRS_C <- results(dds, contrast = c("treatment", "SS_Saline", "RS_Saline"))
res_LSvsRS_LPS <- results(dds, contrast = c("treatment", "LS_LPS", "RS_LPS"))
res_SSvsRS_LPS <- results(dds, contrast = c("treatment", "SS_LPS", "RS_LPS"))
res_LS_LPSvsC <- results(dds, contrast = c("treatment", "LS_LPS", "LS_Saline"))
res_RS_LPSvsC <- results(dds, contrast = c("treatment", "RS_LPS", "RS_Saline"))
res_SS_LPSvsC <- results(dds, contrast = c("treatment", "SS_LPS", "SS_Saline"))

# write csvs for each of these results
res_list <- list(
  LSvsRS_C = res_LSvsRS_C,
  SSvsRS_C = res_SSvsRS_C,
  LSvsRS_LPS = res_LSvsRS_LPS,
  SSvsRS_LPS = res_SSvsRS_LPS,
  LS_LPSvsC = res_LS_LPSvsC,
  RS_LPSvsC = res_RS_LPSvsC,
  SS_LPSvsC = res_SS_LPSvsC
)

for (nm in names(res_list)) {
  df <- as.data.frame(res_list[[nm]])
  df$shortID <- rownames(df)
  df <- df[, c("shortID", setdiff(colnames(df), "shortID"))]
  write.csv(df, file.path("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/deseq", 
                          paste0(nm, "_deseq.csv")),
            row.names = FALSE)
}

# make reusable signed topGO function
run_topGO_contrast <- function(
    infile,
    outfile,
    direction = c("up", "down"),
    ontology = "BP",
    padj.cutoff = 0.05){
  
  direction <- match.arg(direction)
  
  deseq <- read.csv(
    infile,
    stringsAsFactors = FALSE
  )
  
  deseq <- subset(
    deseq,
    !is.na(padj) & !is.na(log2FoldChange)
  )
  
  right_sign <- if (direction == "up") {
    deseq$log2FoldChange > 1
  } else {
    deseq$log2FoldChange < -1
  }
  
  is_sig <- deseq$padj <= padj.cutoff & right_sign
  
  geneList <- factor(
    as.integer(is_sig), levels = c(0,1)
  )
  
  names(geneList) <- deseq$shortID
  
  cat("\nDirection:",
      direction)
  
  cat("\nGenes tested:",
      length(geneList))
  
  cat("\nSignificant genes:",
      sum(geneList == 1),
      "\n")
  
  GOdata <- new(
    "topGOdata",
    ontology = ontology,
    allGenes = geneList,
    geneSelectionFun = function(x) x == 1,
    mapping = "org.Dr.eg.db",
    annot = annFUN.org,
    ID = "symbol"
  )
  
  resultWeight <- runTest(
    GOdata,
    algorithm = "weight01",
    statistic = "fisher"
  )
  
  GOresults <- GenTable(
    GOdata,
    weightFisher = resultWeight,
    orderBy = "weightFisher",
    topNodes = 100,
    numChar = 1000
  )
  
  GOresults$direction <- direction  
  
  write.csv(
    GOresults,
    outfile,
    row.names = FALSE
  )
  
  return(GOresults)
}

## Run topGO function on each comparison for up and down
setwd("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/deseq")
# Define OUT_DIR
OUT_DIR <- "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/signed_topGO"

# for LSvsRS_C
GO_LSvsRS_C_up <- run_topGO_contrast(
  infile = "LSvsRS_C_deseq.csv",
  outfile = paste0(OUT_DIR, "/LSvsRS_C_GO_up.csv"),
  direction = "up"
)

GO_LSvsRS_C_down <- run_topGO_contrast(
  infile = "LSvsRS_C_deseq.csv",
  outfile = paste0(OUT_DIR, "/LSvsRS_C_GO_down.csv"),
  direction = "down"
)

# for SSvsRS_C
GO_SSvsRS_C_up <- run_topGO_contrast(
  infile = "SSvsRS_C_deseq.csv",
  outfile = paste0(OUT_DIR, "/SSvsRS_C_GO_up.csv"),
  direction = "up"
)

GO_SSvsRS_C_down <- run_topGO_contrast(
  infile = "SSvsRS_C_deseq.csv",
  outfile = paste0(OUT_DIR, "/SSvsRS_C_GO_down.csv"),
  direction = "down"
)
# for LSvsRS_LPS
GO_LSvsRS_LPS_up <- run_topGO_contrast(
  infile = "LSvsRS_LPS_deseq.csv",
  outfile = paste0(OUT_DIR, "/LSvsRS_LPS_GO_up.csv"),
  direction = "up"
)

GO_LSvsRS_LPS_down <- run_topGO_contrast(
  infile = "LSvsRS_LPS_deseq.csv",
  outfile = paste0(OUT_DIR, "/LSvsRS_LPS_GO_down.csv"),
  direction = "down"
)
# for SSvsRS_LPS
GO_SSvsRS_LPS_up <- run_topGO_contrast(
  infile = "SSvsRS_LPS_deseq.csv",
  outfile = paste0(OUT_DIR, "/SSvsRS_LPS_GO_up.csv"),
  direction = "up"
)

GO_SSvsRS_LPS_down <- run_topGO_contrast(
  infile = "SSvsRS_LPS_deseq.csv",
  outfile = paste0(OUT_DIR, "/SSvsRS_LPS_GO_down.csv"),
  direction = "down"
)

# for LS_LPSvsC up
GO_LS_LPSvsC_up <- run_topGO_contrast(
  infile = "LS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/LS_LPSvsC_GO_up.csv"),
  direction = "up"
)

GO_LS_LPSvsC_down <- run_topGO_contrast(
  infile = "LS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/LS_LPSvsC_GO_down.csv"),
  direction = "down"
)
# for RS_LPSvsC
GO_RS_LPSvsC_up <- run_topGO_contrast(
  infile = "RS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/RS_LPSvsC_GO_up.csv"),
  direction = "up"
)

GO_RS_LPSvsC_down <- run_topGO_contrast(
  infile = "RS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/RS_LPSvsC_GO_down.csv"),
  direction = "down"
)
# for SS_LPSvsC
GO_SS_LPSvsC_up <- run_topGO_contrast(
  infile = "SS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/SS_LPSvsC_GO_up.csv"),
  direction = "up"
)

GO_SS_LPSvsC_down <- run_topGO_contrast(
  infile = "SS_LPSvsC_deseq.csv",
  outfile = paste0(OUT_DIR, "/SS_LPSvsC_GO_down.csv"),
  direction = "down"
)
```

### Visualization:

Create bubble plots for each topGO outputs.

``` r
library(dplyr)
library(ggplot2)
setwd("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/signed_topGO")

# make list of comaprisons
comparisons <- c("LSvsRS_C", "SSvsRS_C", "LSvsRS_LPS", "SSvsRS_LPS",
                 "LS_LPSvsC", "RS_LPSvsC", "SS_LPSvsC")

#  Make label for each comaparison of interest 
labels <- c(LSvsRS_C = "LS vs RS Saline", SSvsRS_C = "SS vs RS Saline",
            LSvsRS_LPS = "LS vs RS LPS", SSvsRS_LPS = "SS vs RS LPS",
            LS_LPSvsC = "LS LPS vs C", RS_LPSvsC = "RS LPS vs C",
            SS_LPSvsC = "SS LPS vs C")

for (comp in comparisons) {
  for (dir in c("up", "down")) {
    go <- read.csv(paste0(comp, "_GO_", dir, ".csv"), stringsAsFactors = FALSE)

    go$weightFisher <- as.numeric(gsub("^<\\s*", "", go$weightFisher))
    go$Significant  <- as.numeric(go$Significant)
    go$minusLogP    <- -log10(go$weightFisher)

    go_top10 <- go %>% arrange(weightFisher) %>% dplyr::slice_head(n = 10)
    go_top10$Term <- factor(go_top10$Term, levels = rev(go_top10$Term))

    p <- ggplot(go_top10, aes(x = minusLogP, y = Term)) +
      geom_point(aes(size = Significant, color = minusLogP)) +
      scale_color_viridis_c() +
      theme_bw(base_size = 14) +
      labs(title = paste0("Top GO Terms: ",
                          ifelse(dir == "up", "Upregulated ", "Downregulated "),
                          labels[comp]),
           x = expression(-logp), y = "GO Term",
           color = expression(-logp), size = "Significant\nGenes")

    ggsave(paste0(comp, "_", dir, "_bubble2.png"), plot = p,
           width = 12, height = 6, units = "in", dpi = 300)
  }
}
```

------------------------------------------------------------------------

### WGCNA topGO:

perform gene ontology analyses on modules

``` r
# Load libraries
library(tidyverse)
library(topGO)
library(org.Dr.eg.db)

# load each differentially expressed module
pink <- read.csv("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/wgcna/pink_module_genes.csv")
tan <- read.csv("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/wgcna/tan_module_genes.csv")
midnightblue<- read.csv("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/wgcna/midnightblue_module_genes.csv")
lightyellow <- read.csv("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/wgcna/lightyellow_module_genes.csv")
lightgreen <- read.csv("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/wgcna/lightgreen_module_genes.csv")

#load entire WGCNA output
bwnet <- readRDS("/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/rds/bwnet.rds")

#set universe to all genes in WGCNA
universe   <- unique(as.character(names(bwnet$colors)))

# pull gene names out of each module
pink_genes <- unique(as.character(pink$shortID))   
tan_genes <- unique(as.character(tan$shortID))
midnightblue_genes <- unique(as.character(midnightblue$shortID))
lightyellow_genes <-unique(as.character(lightyellow$shortID))
lightgreen_genes <-unique(as.character(lightgreen$shortID))

### Run TopGO for each module
#pink
geneList <- factor(as.integer(universe %in% pink_genes), levels = c(0, 1))
names(geneList) <- universe
table(geneList)                               

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSel  = function(x) x == 1,
              annot    = annFUN.org,
              mapping  = "org.Dr.eg.db",
              ID       = "symbol",              
              nodeSize = 10)
GOdata

result_pink <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
result_pink

res_pink <- GenTable(GOdata, weight01 = result_pink, orderBy = "weight01",
                topNodes = 50, numChar = 1000)

write.csv(res_pink,
          "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO/pink_topGO_BP.csv",
          row.names = FALSE)
         
         
#tan
geneList <- factor(as.integer(universe %in% tan_genes), levels = c(0, 1))
names(geneList) <- universe
table(geneList)                               

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSel  = function(x) x == 1,
              annot    = annFUN.org,
              mapping  = "org.Dr.eg.db",
              ID       = "symbol",              
              nodeSize = 10)
GOdata

result_tan <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
result_tan

res_tan <- GenTable(GOdata, weight01 = result_tan, orderBy = "weight01",
                topNodes = 50, numChar = 1000)

write.csv(res_tan,
          "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO/tan_topGO_BP.csv",
          row.names = FALSE)
          
#midnightblue
geneList <- factor(as.integer(universe %in% midnightblue_genes), levels = c(0, 1))
names(geneList) <- universe
table(geneList)                               

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSel  = function(x) x == 1,
              annot    = annFUN.org,
              mapping  = "org.Dr.eg.db",
              ID       = "symbol",              
              nodeSize = 10)
GOdata

result_midnightblue <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
result_midnightblue

res_midnightblue <- GenTable(GOdata, weight01 = result_midnightblue, orderBy = "weight01",
                topNodes = 50, numChar = 1000)

write.csv(res_midnightblue,
          "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO/midnightblue_topGO_BP.csv",
          row.names = FALSE)
          
#lightyellow
geneList <- factor(as.integer(universe %in% lightyellow_genes), levels = c(0, 1))
names(geneList) <- universe
table(geneList)                               

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSel  = function(x) x == 1,
              annot    = annFUN.org,
              mapping  = "org.Dr.eg.db",
              ID       = "symbol",              
              nodeSize = 10)
GOdata

result_lightyellow <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
result_lightyellow

res_lightyellow <- GenTable(GOdata, weight01 = result_lightyellow, orderBy = "weight01",
                topNodes = 50, numChar = 1000)

write.csv(res_lightyellow,
          "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO/lightyellow_topGO_BP.csv",
          row.names = FALSE)
          
#lightgreen
geneList <- factor(as.integer(universe %in% lightgreen_genes), levels = c(0, 1))
names(geneList) <- universe
table(geneList)                               

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSel  = function(x) x == 1,
              annot    = annFUN.org,
              mapping  = "org.Dr.eg.db",
              ID       = "symbol",              
              nodeSize = 10)
GOdata

result_lightgreen <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
result_lightgreen

res_lightgreen <- GenTable(GOdata, weight01 = result_lightgreen, orderBy = "weight01",
                topNodes = 50, numChar = 1000)

write.csv(res_lightgreen,
          "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO/lightgreen_topGO_BP.csv",
          row.names = FALSE)
```

### Visualization:

create bubble plots for each GO result

``` r
setwd("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/wgna_GO")

library("ggplot2")
library("dplyr")


# for pink
go <- read.csv(
  "pink_topGO_BP.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weight01 <- gsub("^<\\s*", "", go$weight01)

go$weight01 <- as.numeric(go$weight01)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weight01)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weight01) %>%
  dplyr::slice(1:10)


# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Pink Module",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("pink_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)

#tan
go <- read.csv(
  "tan_topGO_BP.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weight01 <- gsub("^<\\s*", "", go$weight01)

go$weight01 <- as.numeric(go$weight01)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weight01)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weight01) %>%
  dplyr::slice(1:10)


# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Tan Module",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("tan_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)

#midnightblue
go <- read.csv(
  "midnightblue_topGO_BP.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weight01 <- gsub("^<\\s*", "", go$weight01)

go$weight01 <- as.numeric(go$weight01)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weight01)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weight01) %>%
  dplyr::slice(1:10)


# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Midnight Blue Module",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("midnightblue_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)
#lightyellow
go <- read.csv(
  "lightyellow_topGO_BP.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weight01 <- gsub("^<\\s*", "", go$weight01)

go$weight01 <- as.numeric(go$weight01)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weight01)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weight01) %>%
  dplyr::slice(1:10)


# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Light Yellow Module",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("lightyellow_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)
#lightyellow
go <- read.csv(
  "lightgreen_topGO_BP.csv",
  stringsAsFactors = FALSE
)

# Convert p-values to numeric
go$weight01 <- gsub("^<\\s*", "", go$weight01)

go$weight01 <- as.numeric(go$weight01)

# Convert counts to numeric
go$Significant <- as.numeric(go$Significant)

# Create -log10(p)
go$minusLogP <- -log10(go$weight01)

# Keep top 10 GO terms
go_top10 <- go %>%
  arrange(weight01) %>%
  dplyr::slice(1:10)


# Order terms for plotting
go_top10$Term <- factor(
  go_top10$Term,
  levels = rev(go_top10$Term)
)

# Create a Bubble plot to visualize results, adjust 
ggplot(
  go_top10,
  aes(
    x = minusLogP,
    y = Term
  )
) +
  geom_point(
    aes(
      size = Significant/Annotated,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: Light Green Module",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Proportion Significant\nGenes"
  )
ggsave("lightgreen_bubble.png",
       width    = 12,
       height   = 6,
       units    = "in",
       dpi      = 300
)
```

------------------------------------------------------------------------

### UpSet plots:

create upset plots for genomic and immune treatment comparison

``` r
library(DESeq2)
library(pheatmap)
# Load DESeq object
dds <- readRDS("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/deseq/dds.rds")


# pull out each comaprison of interest, sort by padj, and make a list of DEGs for each
res_LSvsRS_C <- results(dds, contrast = c("treatment", "LS_Saline", "RS_Saline"), alpha=0.05)
res_LSvsRS_C <- res_LSvsRS_C[order(res_LSvsRS_C$padj),]
degs_LSvsRS_C  <- row.names(res_LSvsRS_C[which(res_LSvsRS_C$padj < 0.05),])

res_SSvsRS_C <- results(dds, contrast = c("treatment", "SS_Saline", "RS_Saline"), alpha=0.05)
res_SSvsRS_C <- res_SSvsRS_C[order(res_SSvsRS_C$padj),]
degs_SSvsRS_C  <- row.names(res_SSvsRS_C[which(res_SSvsRS_C$padj < 0.05),])

res_LSvsRS_LPS <- results(dds, contrast = c("treatment", "LS_LPS", "RS_LPS"), alpha=0.05)
res_LSvsRS_LPS <- res_LSvsRS_LPS[order(res_LSvsRS_LPS$padj),]
degs_LSvsRS_LPS  <- row.names(res_LSvsRS_LPS[which(res_LSvsRS_LPS$padj < 0.05),])

res_SSvsRS_LPS <- results(dds, contrast = c("treatment", "SS_LPS", "RS_LPS"), alpha=0.05)
res_SSvsRS_LPS <- res_SSvsRS_LPS[order(res_SSvsRS_LPS$padj),]
degs_SSvsRS_LPS  <- row.names(res_SSvsRS_LPS[which(res_SSvsRS_LPS$padj < 0.05),])

res_LS_LPSvsC <- results(dds, contrast = c("treatment", "LS_LPS", "LS_Saline"), alpha=0.05)
res_LS_LPSvsC <- res_LS_LPSvsC[order(res_LS_LPSvsC$padj),]
degs_LS_LPSvsC  <- row.names(res_LS_LPSvsC[which(res_LS_LPSvsC$padj < 0.05),])

res_RS_LPSvsC <- results(dds, contrast = c("treatment", "RS_LPS", "RS_Saline"), alpha=0.05)
res_RS_LPSvsC <- res_RS_LPSvsC[order(res_RS_LPSvsC$padj),]
degs_RS_LPSvsC  <- row.names(res_RS_LPSvsC[which(res_RS_LPSvsC$padj < 0.05),])

res_SS_LPSvsC <- results(dds, contrast = c("treatment", "SS_LPS", "SS_Saline"), alpha=0.05)
res_SS_LPSvsC <- res_SS_LPSvsC[order(res_SS_LPSvsC$padj),]
degs_SS_LPSvsC  <- row.names(res_SS_LPSvsC[which(res_SS_LPSvsC$padj < 0.05),])

#view summaries for each comaprison
summary(res_LSvsRS_C)
summary(res_SSvsRS_C)
summary(res_LSvsRS_LPS)
summary(res_SSvsRS_LPS)
summary(res_LS_LPSvsC)
summary(res_RS_LPSvsC)
summary(res_SS_LPSvsC)

#make upset plot

install.packages("UpSetR")
library(UpSetR)
outdir <- "/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/upset_plots"

all_genes <- unique(c(
  degs_LSvsRS_C,
  degs_SSvsRS_C,
  degs_LSvsRS_LPS,
  degs_SSvsRS_LPS,
  degs_SS_LPSvsC,
  degs_LS_LPSvsC,
  degs_RS_LPSvsC
))


# for genotype comparisons
deg.list_genotype <- list(
  LSvsRS_Saline = degs_LSvsRS_C,
  SSvsRS_Saline = degs_SSvsRS_C,
  LSvsRS_LPS    = degs_LSvsRS_LPS,
  SSvsRS_LPS    = degs_SSvsRS_LPS
)

png(paste0(outdir, "upset_genotype.png"), width = 2400, height = 1500, res = 300)
print(upset(
  fromList(deg.list_genotype),
  order.by = "freq",
  mainbar.y.label = "Number of DEGs",
  sets.x.label = "Total DEGs"
))
dev.off()

# for immune treatment comaprison

deg.list_treatment <- list(
  LS_LPSvsSaline = degs_LS_LPSvsC,
  RS_LPSvsSaline = degs_RS_LPSvsC,
  SS_LPSvsSaline = degs_SS_LPSvsC
  
)

png(paste0(outdir, "upset_treatment.png"), width = 2400, height = 1500, res = 300)
print(upset(
  fromList(deg.list_treatment),
  order.by = "freq",
  mainbar.y.label = "Number of DEGs",
  sets.x.label = "Total DEGs"
))
dev.off()
####################### A bit prettier




data.
upset(
  fromList(deg.list),
  order.by = "freq",
  main.bar.color = "grey30",
  sets.bar.color = c("#00A08A", "#CC3333", "#F2AD00"), # had to manually adjust the order
  mainbar.y.label = "Number of DEGs",
  sets.x.label = "Total DEGs"
)
```

------------------------------------------------------------------------

### Volcano Plots:

Make volcano plots for each comparison of interest

``` r
#Visualize data
library(EnhancedVolcano)
library(DESeq2)



# Load deseq object
dds <- readRDS("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/deseq/dds.rds")

# pull out each comaprison of interest
res_LSvsRS_C <- results(dds, contrast = c("treatment", "LS_Saline", "RS_Saline"))
res_SSvsRS_C <- results(dds, contrast = c("treatment", "SS_Saline", "RS_Saline"))
res_LSvsRS_LPS <- results(dds, contrast = c("treatment", "LS_LPS", "RS_LPS"))
res_SSvsRS_LPS <- results(dds, contrast = c("treatment", "SS_LPS", "RS_LPS"))
res_LS_LPSvsC <- results(dds, contrast = c("treatment", "LS_LPS", "LS_Saline"))
res_RS_LPSvsC <- results(dds, contrast = c("treatment", "RS_LPS", "RS_Saline"))
res_SS_LPSvsC <- results(dds, contrast = c("treatment", "SS_LPS", "SS_Saline"))


p1 <- EnhancedVolcano((res_LSvsRS_C), lab=rownames(res_LSvsRS_C), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_LSvsRS_C.png", plot = p1, width = 8, height = 6, dpi = 300)

p2 <- EnhancedVolcano((res_SSvsRS_C), lab=rownames(res_SSvsRS_C), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_SSvsRS_C.png", plot = p2, width = 8, height = 6, dpi = 300)

p3 <- EnhancedVolcano((res_LSvsRS_LPS), lab=rownames(res_LSvsRS_LPS), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_LSvsRS_LPS.png", plot = p3, width = 8, height = 6, dpi = 300)

p4 <- EnhancedVolcano((res_SSvsRS_LPS), lab=rownames(res_SSvsRS_LPS), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_SSvsRS_LPS.png", plot = p4, width = 8, height = 6, dpi = 300)

p5 <- EnhancedVolcano((res_LS_LPSvsC), lab=rownames(res_LS_LPSvsC), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_LS_LPSvsC.png", plot = p5, width = 8, height = 6, dpi = 300)

p6 <- EnhancedVolcano((res_RS_LPSvsC), lab=rownames(res_RS_LPSvsC), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_RS_LPSvsC.png", plot = p6, width = 8, height = 6, dpi = 300)

p7 <- EnhancedVolcano((res_SS_LPSvsC), lab=rownames(res_SS_LPSvsC), x='log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1)
ggsave("/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/volcano/volcano_SS_LPSvsC.png", plot = p7, width = 8, height = 6, dpi = 300)
```
