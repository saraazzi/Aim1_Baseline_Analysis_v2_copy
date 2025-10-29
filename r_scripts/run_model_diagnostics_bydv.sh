#!/bin/bash
#SBATCH -J model_diagnostics
#SBATCH -t 02:00:00
#SBATCH --mail-type=ALL

# Change to the working directory
cd /home/msg74/palmer_scratch/aim1_baseline_final

# Load R
module load Eigen/3.3.9-GCCcore-10.2.0 ; module load R/4.2.0-foss-2020b;

# Run the R script
Rscript model_diagnostics_bydv.r student_t life_stripped; Rscript model_diagnostics_bydv.r gaussian_norm life_stripped

# Load the python analysis env and compile the CSVs and HTMLS
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate python_analysis

# Run the Python script
python /home/msg74/palmer_scratch/aim1_baseline_final/compile_diagnostic_results.py student_t life_stripped; python /home/msg74/palmer_scratch/aim1_baseline_final/compile_diagnostic_results.py gaussian_norm life_stripped