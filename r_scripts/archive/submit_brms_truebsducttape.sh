#!/bin/bash

#SBATCH --job-name=bmrs_sobp
#SBATCH --output=bmrs_terminal_output.txt
#SBATCH --mail-type=ALL
#SBATCH --cpus-per-task 6
#SBATCH --mem 100G
#SBATCH --time 24:00:00
#SBATCH --partition day
#SBATCH --mail-user=maximillian.greenwald@yale.edu

module load Eigen/3.3.9-GCCcore-10.2.0
module load R/4.2.0-foss-2020b
Rscript /home/msg74/aim1brms_mccleary_ducttapefinishtherest.R

