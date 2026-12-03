#!/bin/bash
#SBATCH --partition=long
#SBATCH --output=macse_align.out
#SBATCH --error=macse_align.err
#SBATCH --mem=16G #Max memory
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4 #Total available threads for all jobs
#SBATCH --job-name=macse_align
#SBATCH --mail-user=user@domain.etc.etc
#SBATCH --mail-type=END,FAIL
#SBATCH --no-requeue

source activate macse

# Path to Nextflow
NXF=/path/to/nextflow      #You can check this whith which nextflow

# Run MACSE pipeline with reporting
$NXF run P_enrichAlignment_dsl2.nf \
    --refAlign barcode.fasta \
    --seqToAlign input.fasta \
    --geneticCode 5 \
    --outPrefix barcodes_aligned \
    --chunkSize 2000 \
    -with-report report.html \
    -with-trace trace.txt \
    -with-timeline timeline.html \
    -with-dag flowchart.png \
    -resume \
    -c nextflow.config
