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
save(fit_sigma, file = paste0(output_path,"sigma_fit.RData"))

# Print the results
summarized <- summary(fit_sigma)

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
fit_spline <- update(fit1, 
                     formula = spline_formula,
                     iter = 10000,
                     warmup = 5000,
                     control = list(adapt_delta = 0.99))

# Save the result
save(fit_spline, file = paste0(output_path,"spline_fit.RData"))

# Print the results
summarized <- summary(fit_spline)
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
loo_spline = loo(fit_spline) # , moment_match=TRUE
loo_compare(loo1,loo_spline,loo_sigma) # fit_spline has elpd_diff of

# Visualize that shit
g <- plot(conditional_effects(fit_spline),ask=F)
g <- g[[spvar]]
ggsave(paste0(output_path,"spline_plot.png"), plot = g, width = 10, height = 8, dpi = 800)

############################################################################################################################################################################################################################
### Try Adding additional Covariates
############################################################################################################################################################################################################################
extracov_formula <- bf(vch_nu_log ~ highest_education_3level_final + age_v2 + motivation_4.0 + alc_6month + chat_vh_tot + sex_v2 + race_v2 + chat_ah_tot + motivation_3.0 + ses_employ_3level + mj_6month + atypicals_life + psycheduse_life_nomic + psych_spectrum_v2 + raven_total + motivation_2.0 + stimulants_6month)

# Need to load in a df that has the necessary columns :/ 
covariatesdf <- read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/r_scripts/overfitting_attempts/df_covariateslife.csv")
print(nrow(covariatesdf))
print(nrow(df))


fit_covs <- update(fit1, 
                     formula = extracov_formula,
                     newdata = covariatesdf,
                     iter = 10000)


# Save the result
save(fit_covs, file = paste0(output_path,"xtra_covariates_fit.RData"))

# Print the results
summarized <- summary(fit_covs)
print(summarized)

# Check convergence
print("checking rhat...")
rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])

if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
  print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
}

# Save posterior predictive check
posterior_predictive_check <- pp_check(fit_covs)
ggsave(paste0(output_path,"xtra_covariates_posterior_check_plot.png"), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)

# Save the residuals plot
residual_y = pp_check(fit_covs,type="error_scatter_avg")
ggsave(paste0(output_path,"xtra_covariates_residual_error.png"), plot = residual_y, width = 10, height = 8, dpi = 800)

# How does this fit compare to the others?
loo_xtra_covariates = loo(fit_covs) 
loo_compare(loo1,loo_sigma,loo_spline,loo_xtra_covariates) # fit_covs has elpd_diff of
df_covs = fit_covs$data
print(paste0("^^^ Keep in mind, it is ",identical(df$record_id, df_covs$record_id),"that the df with many covariates contains the same amount of info as df from life_stripped."))

# Visualize that shit
g <- plot(conditional_effects(fit_covs),ask=F)
g <- g[[spvar]]
ggsave(paste0(output_path,"xtra_covariates_plot.png"), plot = g, width = 10, height = 8, dpi = 800)


############################################################################################################################################################################################################################
### OK... what if we spline for two groups -- those before and after 0.5 SDs above mean SP use??? (could also look at the difference between 0 and 1 use...)
############################################################################################################################################################################################################################
covariatesdf$low_vs_high <- as.factor(covariatesdf$psycheduse_life_nomic < 0.5)

split_spline_formula <- bf(
  vch_nu_log ~ age_v2 + motivation_4.0 + sex_v2 + race_v2 +
    motivation_3.0 + ses_employ_3level + s(psycheduse_life_nomic, by = low_vs_high) +
    raven_total + motivation_2.0 + highest_education_3level_final
)

# Re-fit! 
fit_super_spline <- update(fit_spline,
                           split_spline_formula,
                           newdata=covariatesdf)

# Save the result
save(fit_super_spline, file = paste0(output_path,"super_spline_fit.RData"))

# Print the results
summarized <- summary(fit_super_spline)
print(summarized)

# Check convergence
print("checking rhat...")
rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])

if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
  print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
}

# Save posterior predictive check
posterior_predictive_check <- pp_check(fit_super_spline)
ggsave(paste0(output_path,"super_spline_posterior_check_plot.png"), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)

# Save the residuals plot
residual_y = pp_check(fit_super_spline,type="error_scatter_avg")
ggsave(paste0(output_path,"super_spline_residual_error.png"), plot = residual_y, width = 10, height = 8, dpi = 800)
# How does this fit compare to the others?
loo_super_spline = loo(fit_super_spline,moment_match=TRUE) # , moment_match=TRUE
loo_compare(loo1,loo_super_spline,loo_sigma) # fit_super_spline has elpd_diff of

# Visualize that shit
g <- plot(conditional_effects(fit_super_spline),ask=F)
g <- g[[spvar]]
ggsave(paste0(output_path,"super_spline_plot.png"), plot = g, width = 10, height = 8, dpi = 800)

############################################################################################################################################################################################################################
### Now do one spline with a "knot" at 0.5 SDs above mean SP use?
############################################################################################################################################################################################################################

# Re-fit with "knots" argument telling it to change slop at 0.5
fit_spline_knotted <- update(fit_spline,
                             spline_formula,
                             newdata=covariatesdf, 
                             knots = list(psycheduse_life_nomic = 0.5))

# Save the result
save(fit_spline_knotted, file = paste0(output_path,"spline_knotted_fit.RData"))

# Print the results
summarized <- summary(fit_spline_knotted)
print(summarized)

# Check convergence
print("checking rhat...")
rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])

if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
  print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
}

# Save posterior predictive check
posterior_predictive_check <- pp_check(fit_spline_knotted)
ggsave(paste0(output_path,"spline_knotted_posterior_check_plot.png"), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)

# Save the residuals plot
residual_y = pp_check(fit_spline_knotted,type="error_scatter_avg")
ggsave(paste0(output_path,"spline_knotted_residual_error.png"), plot = residual_y, width = 10, height = 8, dpi = 800)
# How does this fit compare to the others?
loo_spline_knotted = loo(fit_spline_knotted) # , moment_match=TRUE
loo_compare(loo1,loo_spline_knotted,loo_sigma) # fit_spline_knotted has elpd_diff of

# Visualize that shit
g <- plot(conditional_effects(fit_spline_knotted),ask=F)
g <- g[[spvar]]
ggsave(paste0(output_path,"spline_knotted_plot.png"), plot = g, width = 10, height = 8, dpi = 800)


############################################################################################################################################################################################################################
### Try Adding even more covariates???? PDI? 
############################################################################################################################################################################################################################
extracovpluspdi_formula  <- bf(vch_nu_log ~ psycheduse_life_nomic  + age_v2 + sex_v2 + race_v2 + raven_total 
                        + highest_education_3level_final + ses_employ_3level
                        + chat_vh_tot + chat_ah_tot + psych_spectrum_v2
                        + stimulants_6month + atypicals_life + alc_6month + mj_6month
                        + motivation_4.0 + motivation_3.0 + motivation_2.0
                        + pdi_total)

# Need to load in a df that has the necessary columns :/ 
covariatesdf <- read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/r_scripts/overfitting_attempts/df_covariateslife.csv")
print(nrow(covariatesdf))
print(nrow(df))


fit_xtra_covariates_pluspdi <- update(fit1, 
                                      formula = extracovpluspdi_formula,
                                      newdata = covariatesdf,
                                      iter = 10000)


# Save the result
save(fit_xtra_covariates_pluspdi, file = paste0(output_path,"xtra_covariates_pluspdi_fit.RData"))

# Print the results
summarized <- summary(fit_xtra_covariates_pluspdi)
print(summarized)

# Check convergence
print("checking rhat...")
rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])

if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
  print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
}

# Save posterior predictive check
posterior_predictive_check <- pp_check(fit_xtra_covariates_pluspdi)
ggsave(paste0(output_path,"xtra_covariates_pluspdi_posterior_check_plot.png"), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)

# Save the residuals plot
residual_y = pp_check(fit_xtra_covariates_pluspdi,type="error_scatter_avg")
ggsave(paste0(output_path,"xtra_covariates_pluspdi_residual_error.png"), plot = residual_y, width = 10, height = 8, dpi = 800)

# How does this fit compare to the others?
loo_xtra_covariates_pluspdi = loo(fit_xtra_covariates_pluspdi) 
loo_compare(loo1,loo_sigma,loo_spline,loo_xtra_covariates_pluspdi) # fit_xtra_covariates_pluspdi has elpd_diff of
df_covs = fit_xtra_covariates_pluspdi$data
print(paste0("^^^ Keep in mind, it is ",identical(df$record_id, df_covs$record_id),"that the df with many covariates contains the same amount of info as df from life_stripped."))

# Visualize that shit
g <- plot(conditional_effects(fit_xtra_covariates_pluspdi),ask=F)
g <- g[[spvar]]
ggsave(paste0(output_path,"xtra_covariates_pluspdi_plot.png"), plot = g, width = 10, height = 8, dpi = 800)

############################################################################################################################################################################################################################
### OK nothing seems to work -- try doing univariate 
############################################################################################################################################################################################################################
univariate_formula  <- bf(vch_nu_log ~ psycheduse_life_nomic)

# Make sure we use the life_stripped df so that we have the same number of observations
fit_univariate <- update(fit1, 
                         formula = univariate_formula,
                         newdata = df,
                         iter = 10000)


# Save the result
save(fit_univariate, file = paste0(output_path,"univariate_fit.RData"))

# Print the results
summarized <- summary(fit_univariate)
print(summarized)

# Check convergence
print("checking rhat...")
rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])

if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
  print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
}

# Save posterior predictive check
posterior_predictive_check <- pp_check(fit_univariate)
ggsave(paste0(output_path,"univariate_posterior_check_plot.png"), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)

# Save the residuals plot
residual_y = pp_check(fit_univariate,type="error_scatter_avg")
ggsave(paste0(output_path,"univariate_residual_error.png"), plot = residual_y, width = 10, height = 8, dpi = 800)

# How does this fit compare to the others?
loo_univariate = loo(fit_univariate) 
loo_compare(loo1,loo_sigma,loo_spline,loo_univariate,loo_xtra_covariates,loo_spline_knotted,loo_xtra_covariates_pluspdi) # fit_univariate has elpd_diff of
df_covs = fit_univariate$data
print(paste0("^^^ Keep in mind, it is ",identical(df$record_id, df_covs$record_id),"that the df with many covariates contains the same amount of info as df from life_stripped."))

# Visualize that shit
g <- plot(conditional_effects(fit_univariate),ask=F)
g <- g[[spvar]]
ggsave(paste0(output_path,"univariate_plot.png"), plot = g, width = 10, height = 8, dpi = 800)

############################################################################################################################################################################################################################
### OK univariate so far is best balance between complexity & predictive ower... does adding in moderation effects for PDI avg conviction and/or recency improve things? 
############################################################################################################################################################################################################################
pdi_con_moderation_formula  <- bf(vch_nu_log ~ age_v2 + motivation_4.0 + sex_v2 + race_v2 +
                                        motivation_3.0 + ses_employ_3level + psycheduse_life_nomic +
                                        raven_total + motivation_2.0 + highest_education_3level_final +
                                    psycheduse_life_nomic:pdi_conviction_avg + pdi_conviction_avg)

# Need to load in a df that has the necessary columns -- and we will need to limit 
covariatesdf <- read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/r_scripts/overfitting_attempts/df_covariateslife.csv")
print(nrow(covariatesdf))
print(nrow(df))

# Set PDI conviction avg to 0 where observations are missing so that we keep same N (plus this is appropriate -- 0 endorsed delusions = 0 conviction)
print(nrow(covariatesdf[is.na(covariatesdf$pdi_conviction_avg),]))

covariatesdf <- covariatesdf %>% mutate(pdi_conviction_avg = replace_na(pdi_conviction_avg, 0))

print(nrow(covariatesdf[is.na(covariatesdf$pdi_conviction_avg),]))
# Make sure we use the life_stripped df so that we have the same number of observations
fit_pdi_con_moderation <- update(fit1, 
                                 formula = pdi_con_moderation_formula,
                                 newdata = covariatesdf,
                                 iter = 10000)


# Save the result
save(fit_pdi_con_moderation, file = paste0(output_path,"pdi_con_moderation_fit.RData"))

# Print the results
summarized <- summary(fit_pdi_con_moderation)
print(summarized)

# Check convergence
print("checking rhat...")
rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])

if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
  print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
}

# Save posterior predictive check
posterior_predictive_check <- pp_check(fit_pdi_con_moderation)
ggsave(paste0(output_path,"pdi_con_moderation_posterior_check_plot.png"), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)

# Save the residuals plot
residual_y = pp_check(fit_pdi_con_moderation,type="error_scatter_avg")
ggsave(paste0(output_path,"pdi_con_moderation_residual_error.png"), plot = residual_y, width = 10, height = 8, dpi = 800)

print(nrow(fit_pdi_con_moderation$data))
print(nrow(fit1$data))


# How does this fit compare to the others?
loo_pdi_con_moderation = loo(fit_pdi_con_moderation,moment_match=TRUE) 
loo_compare(loo1,loo_sigma,loo_spline,loo_pdi_con_moderation,loo_xtra_covariates,loo_spline_knotted,loo_xtra_covariates_pluspdi) # fit_pdi_con_moderation has elpd_diff of

df_covs = fit_pdi_con_moderation$data
print(paste0("^^^ Keep in mind, it is ",identical(df$record_id, df_covs$record_id),"that the df with many covariates contains the same amount of info as df from life_stripped."))

# Visualize that shit
g <- plot(conditional_effects(fit_pdi_con_moderation),ask=F)
g <- g[[spvar]]
ggsave(paste0(output_path,"pdi_con_moderation_plot.png"), plot = g, width = 10, height = 8, dpi = 800)

