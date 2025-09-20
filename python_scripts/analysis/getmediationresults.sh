#!/bin/bash
#SBATCH -J getmediationresults
#SBATCH -t 06:00:00
#SBATCH --mail-type=ALL

# Change to the working directory
cd /vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses

# Activate the conda environment
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate python_analysis

# Run the Python script
python GetMediationResults.py
