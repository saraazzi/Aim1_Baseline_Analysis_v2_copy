############################################################################################################################################################################################################################
### Can we Overfit a Model? Or Nah? 
### Thoroughly investigate vch_nu_log_fit.RData -- try spline, heteroskedasticity, varying slopes, additional covariates, etc.
############################################################################################################################################################################################################################

############################################################################################################################################################################################################################
### Load Libraries & set working directory, 
setwd('/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/r_scripts')
library(brms)
library(dplyr)
library(ggplot2)
library(glue)
library(tidyr)
library(zoo)
library(bayesplot)

# #get it to stop asking to show the next plot GD it
# options(device.ask.default = FALSE)

### set BMRS constants
seed = 5124
warmup = 1000
chains = 4


### Load data
output_path = "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/r_scripts/overfitting_attempts/"

load(paste0(output_path,"vch_nu_log_fit.RData"))

df = fit1$data

og_formula = fit1$formula
print(og_formula)

spvar = "psycheduse_life_nomic"
############################################################################################################################################################################################################################

############################################################################################################################################################################################################################
### Try Estimating Variance (Model Heteroskedasticity)
############################################################################################################################################################################################################################
sigma_formula = bf(
    vch_nu_log ~ age_v2 + motivation_4.0 + sex_v2 + race_v2 +
      motivation_3.0 + ses_employ_3level + psycheduse_life_nomic +
      raven_total + motivation_2.0 + highest_education_3level_final,
    
    sigma ~ age_v2 + motivation_4.0 + sex_v2 + race_v2 +
      motivation_3.0 + ses_employ_3level + psycheduse_life_nomic +
      raven_total + motivation_2.0 + highest_education_3level_final
  )

# Fit or just run load("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/r_scripts/overfitting_attempts/sigma_fit.RData")
fit_sigma <- brm(
  sigma_formula,
  data = df,
  family = student(link="identity"),
  seed = seed, 
  warmup = warmup, 
  iter = 10000, 
  chains = chains,
  cores=4)

# Save the result
save(fit1, file = paste0(output_path,"sigma_fit.RData"))

# Print the results
summarized <- summarize(fit_sigma)

# Check convergence
print("checking rhat...")
rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])

if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
  print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
  
  }

# Save posterior predictive check
posterior_predictive_check <- pp_check(fit_sigma)
  ggsave(paste0(output_path,"sigma_posterior_check_plot.png"), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)

# Save the residuals plot
residual_y = pp_check(fit_sigma,type="error_scatter_avg")
  ggsave(paste0(output_path,"sigma_residual_error.png"), plot = residual_y, width = 10, height = 8, dpi = 800)


# How does this fit compare to the last one?
loo1 = loo(fit1)
loo_sigma = loo(fit_sigma, moment_match=TRUE)
loo_compare(loo1,loo_sigma) # fit_sigma has elpd_diff of -6 (se 4.4) so actually overfitting if anything. 

############################################################################################################################################################################################################################
### Try Adding a Spline on psycheduse_life_nomic
############################################################################################################################################################################################################################
# Add spline to vch_nu_log ~ age_v2 + motivation_4.0 + sex_v2 + race_v2 + motivation_3.0 + ses_employ_3level + psycheduse_life_nomic + raven_total + motivation_2.0 + highest_education_3level_final 
spline_formula = bf(
    vch_nu_log ~ age_v2 + motivation_4.0 + sex_v2 + race_v2 +
      motivation_3.0 + ses_employ_3level + s(psycheduse_life_nomic) +
      raven_total + motivation_2.0 + highest_education_3level_final
  )

# Use update to rerun model with new formula
fit_spline <- update(fit1, formula = spline_formula)

# Save the result
save(fit_spline, file = paste0(output_path,"spline_fit.RData"))

# Print the results
summarized <- summarize(fit_spline)
print(summarized)

# Check convergence
print("checking rhat...")
rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])

if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
  print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
  }

# Save posterior predictive check
posterior_predictive_check <- pp_check(fit_spline)
  ggsave(paste0(output_path,"spline_posterior_check_plot.png"), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)

# Save the residuals plot
residual_y = pp_check(fit_spline,type="error_scatter_avg")
  ggsave(paste0(output_path,"spline_residual_error.png"), plot = residual_y, width = 10, height = 8, dpi = 800)
# How does this fit compare to the others?
loo_spline = loo(fit_spline, moment_match=TRUE) # , moment_match=TRUE
loo_compare(loo1,loo_spline,loo_sigma) # fit_spline has elpd_diff of

############################################################################################################################################################################################################################
### Try Adding additional Covariates
############################################################################################################################################################################################################################