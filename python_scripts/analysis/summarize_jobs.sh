#!/bin/bash
#SBATCH -J match_job_fu
#SBATCH -t 06:00:00
#SBATCH --mail-type=ALL

# Change to the working directory
cd /home/msg74/palmer_scratch/aim1_baseline_final

# Activate the conda environment
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate python_analysis

# Run the Python script
python /home/msg74/palmer_scratch/aim1_baseline_final/summarize_jobs.py basic interxn uni lassos combo
