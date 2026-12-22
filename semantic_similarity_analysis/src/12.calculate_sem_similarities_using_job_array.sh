#!/bin/bash

source R_environment

job_arrays_file="../results/increased/network_edges_job_arrays.tsv"
#job_arrays_file="../results/decreased/network_edges_job_arrays.tsv"
x=$(tail -n 1 $job_arrays_file)
IFS="	"
read -a strarray <<< "$x"
max_value="${strarray[4]}"
echo $max_value

sbatch --error=err_slurm.txt --output=log_slurm.txt --time=0-05:00:00 \
--cpus-per-task=1 --mem-per-cpu=8000 --array=1-500 \
--wrap="Rscript 12.calculate_semantic_similarities_using_job_array.R \$SLURM_ARRAY_TASK_ID"
