#!/bin/bash

source R_environment

job_arrays_file="../results/combined_networks/network_edges_job_arrays.tsv"
#job_arrays_file="../results/selected_mapk_cdgs/network_edges_job_arrays.tsv"
x=$(tail -n 1 $job_arrays_file)
IFS="	"
read -a strarray <<< "$x"
max_value="${strarray[4]}"
echo $max_value

sbatch --error=err_slurm.txt --output=log_slurm.txt --time=0-05:00:00 \
--cpus-per-task=1 --mem-per-cpu=8000 --array=1-500 \
--wrap="Rscript 22.calculate_sem_similarities.R \$SLURM_ARRAY_TASK_ID"

#sbatch --error=err_slurm.txt --output=log_slurm.txt --time=0-05:00:00 \
#--cpus-per-task=1 --mem-per-cpu=8000 --array=1-250 \
#--wrap="Rscript 02.calculate_sem_similarities.R \$SLURM_ARRAY_TASK_ID"