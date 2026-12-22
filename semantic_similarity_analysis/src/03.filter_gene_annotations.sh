#!/bin/bash

source R_enviroment

sbatch --error=err_slurm.txt --output=log_slurm.txt --time=0-00:20:00 \
--cpus-per-task=1 --mem-per-cpu=8000 --array=1-496 \
--wrap="Rscript 03.filter_gene_annotation.R \$SLURM_ARRAY_TASK_ID"