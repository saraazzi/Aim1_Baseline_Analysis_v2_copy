module load Eigen/3.3.9-GCCcore-10.2.0 ; module load R/4.2.0-foss-2020b


settings="gaussian_norm"
dat <- read.csv(paste0("/home/msg74/sobp_brms/covariate_dfs/df_covariateslife_dose.csv"))
var_names <- c("total_trials_0", "total_trials_25", "total_trials_50", "total_trials_75", 
"total_vch_trials_0", "total_vch_trials_25", "total_vch_trials_50", "total_vch_trials_75")
cleaned_column_names <- setdiff(var_names, NA)
df_new <- dat %>% select(-all_of(cleaned_column_names))


dataframe=df_new
dv="ffmq_total_bl"
yes_trials=NA
total_trials=NA
iter=6000
sp_and_covs="life_exposure_nomic + chat_ah_tot + sex_v2 + raven_total + motivation_3.0 + motivation_4.0 + atypicals_life + motivation_2.0 + ses_employ_3level + age_v2 + chat_vh_tot + highest_education_3level_final + motivation_6.0 + psych_spectrum_v2" 
xlabel=assign_xlab("covariateslife_dose")
ylabel="Trait Mindfulness (FFMQ)"
covs="covariateslife_dose"
spvar=assign_spvar("covariateslife_dose")