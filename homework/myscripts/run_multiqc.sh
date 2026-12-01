# Change directory to folder where fastqc results folder lives
cd /users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults

# load multiqc modules
module load gcc
module load py-multiqc

DATA_DIR=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/fastp/json

# make folder for multiqc report
mkdir -p multiqc

OUT_DIR=/users/e/s/eshaw7/projects/eco_genomics__2026/homework/myresults/multiqc

# run multiqc on fastqc_raw files
multiqc -v $DATA_DIR -o $OUT_DIR

#see what is in 
ls multiqc

# download html locally