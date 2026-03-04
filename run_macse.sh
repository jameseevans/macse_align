#!/bin/bash
#SBATCH --partition=long
#SBATCH --output=macse_align.out
#SBATCH --error=macse_align.err
#SBATCH --mem=16G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4 #Total available threads for all jobs
#SBATCH --job-name=macse_align
#SBATCH --mail-user=james.evans@nhm.ac.uk
#SBATCH --mail-type=END,FAIL
#SBATCH --no-requeue

source activate macse

# Path to Nextflow
NXF=/mnt/apps/users/jevans/conda/envs/macse/bin/nextflow

# Run MACSE pipeline with reporting
$NXF run P_enrichAlignment.nf \
    --refAlign barcode.fasta \
    --seqToAlign ChinaCranes.fasta \
    --geneticCode 5 \
    --outPrefix barcodes_aligned \
    -with-report report.html \
    -with-trace trace.txt \
    -with-timeline timeline.html \
    -with-dag flowchart.png \
    -c nextflow.config
