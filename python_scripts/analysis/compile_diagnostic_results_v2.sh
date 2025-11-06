#!/bin/bash
#SBATCH -J model_diagnostics
#SBATCH -t 02:00:00
#SBATCH --mail-type=ALL

# Change to the working directory
cd /home/msg74/palmer_scratch/aim1_baseline_final


# Load the python analysis env and compile the CSVs and HTMLS
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate python_analysis

# Run the Python script (for only a few specific models rn)
python /home/msg74/palmer_scratch/aim1_baseline_final/compile_diagnostic_results_v2.py student_t life_stripped; 