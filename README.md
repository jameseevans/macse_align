# macse_align

This pipeline is adapted from https://github.com/ranwez/MACSE_V2_PIPELINES/tree/master/MACSE_BARCODE.

#Create a new conda environment called macse
conda create -n macse

#Activate the environment
conda activate macse

#Install nextflow and macse
conda install bioconda::nextflow
conda install bioconda::macse

#Download the run_macse.sh script, the P
#Ensure all paths in the .sh slurm script are correct, specifically paths to input and output files, and to the nextflow installation.
#Also ensure memory (mem in .sh and memory in .config) and cpus/concurrent arrays (cpus-per-task in .sh and queueSize in .config) are consistent.

#Run pipeline
sbatch run_macse.sh
