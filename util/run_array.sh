#!/bin/bash
# USAGE: bash run_array.sh command_file_list
# DESCRIPTION: Runs any bash file who's path is in the array file.
######################
# Set variables
######################
command_file_list=$1
######################
# Get array #
######################
run=$(cat ${command_file_list} | head -n${SLURM_ARRAY_TASK_ID}  | tail -n1)
bash ${run}
