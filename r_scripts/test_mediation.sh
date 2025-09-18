#!/bin/bash
#SBATCH -J test_mediation
#SBATCH -t 06:00:00
#SBATCH --mail-type=ALL

# Change to the working directory
cd /vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses

module load Eigen/3.3.9-GCCcore-10.2.0 ; module load R/4.2.0-foss-2020b; Rscript aim1_multivariate_mediation_test.R gaussian_norm life_stripped lshs_total NA vch_nu_normalized 10000 "race_v2 + raven_total + motivation_2.0 + highest_education_3level_final + motivation_4.0 + psycheduse_life_nomic + ses_employ_3level + motivation_3.0 + sex_v2 + age_v2" "race_v2 + raven_total + motivation_2.0 + highest_education_3level_final + vch_nu_normalized + motivation_4.0 + psycheduse_life_nomic + ses_employ_3level + motivation_3.0 + sex_v2 + age_v2" "jobs so far: 1" gaussian_norm psycheduse_life_nomic

