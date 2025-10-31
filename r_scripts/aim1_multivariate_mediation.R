####################################################################################################################################################################
####################################################################################################################################################################
######################## Script for running multivariate BRMS models for 2 underlying distribution types (gaussian and binomial) ###################################
################################################ Built for parallelization in job array on HPC #####################################################################
### To run: supply list of dvs, how many to bundle into a job, etc. to /Users/msg74/Desktop/powers_lab/Analysis/mccleary_stuff/jobarray_generator.ipynb ############
######## Drop the job array .txt on mccleary in directory wiht the dataframes and the different model type directories (eg. gaussian_hierarchicial) ################ 
########################   module load dSQ; dsq --job-file ***.TXT NAME HERE*** --mem-per-cpu 4g -t ***MINUTES PER TASK***:00 --mail-type ALL######################## 
####################################################################################################################################################################
####################################################################################################################################################################

.libPaths(c("~/R/4.2", .libPaths())) # Allows R to fall back to my personal lib for dependencies mccleary doesnt have

args = commandArgs(trailingOnly = TRUE) # Get all the arguments left in terminal after calling the script
print(args[9])
print("Script called!")



# Load libraries
library(tidyverse)
library(brms)
library(glue)
library(tidyr)
library(zoo)
library(bayesplot)
library(rstan)
library(posterior)


### set BMRS constants
seed = 5124
warmup = 1000
chains = 4

### load the data 
print("Here are the arugments I have:")
for (i in 1:length(args)) {
  print(paste0("beginarg",i," ",args[i]," ","endarg",i))
}

print("OK before we start lets see if we are able to remove all total trial variables (since they have only 1-level) unless 'total_trials' is in the list... ")

print("first we now need to read in the dataframe before the call...")

# # If it's a task related variable, use the long df for participants (variable should be all nan for rows we don't want)
# if (args[12] == "long"){
#   df_new <- read.csv(file.path(args[5],"covariate_dfs", paste0("ch_master_",args[2],".csv")))
  
# } else {
#   dat <- read.csv(file.path(args[5],"covariate_dfs", paste0("df_",args[2],".csv")))
#   var_names <- c("total_trials_0", "total_trials_25", "total_trials_50", "total_trials_75", 
#                  "total_vch_trials_0", "total_vch_trials_25", "total_vch_trials_50", "total_vch_trials_75")
  
#   print("dropping total_trials from list...")
#   cleaned_column_names <- setdiff(var_names, args[5])
  
#   print("now drop all the columns in the list from the dataframe... ")
#   df_new <- dat %>% select(-all_of(cleaned_column_names))
  
#   print("if we got here we did it")
# }

df_new <- read.csv(file.path(args[5],"covariate_dfs", paste0("df_",args[2],".csv")))

mediate_and_save <- function (settings, mediator, settings_mediator, dataframe, dv=NA, yes_trials=NA, iter=4000, sp_and_covs,sp_and_covs_and_mediator,covs,spvar) {

  #Define the formula string, family, and link function based on settings in function call
  if (settings == "binomial_hierarchial"){
    formula_str <- paste0(yes_trials,"| trials(", total_trials, ") ~ ",sp_and_covs_and_mediator," + (1|record_id)")
    
    fam_to_use = binomial(link = "logit")

    # Get the total_trials based on type of yes_trials
    if (yes_trials == "total_ch_trials"){
        total_trials <- "total_trials_0"
    } else if (yes_trials == "total_vch_trials"){
        total_trials <- "total_vch_trials_0"
    } else if (yes_trials == "hits_75"){
        total_trials <- "total_trials_75"
    } else if (yes_trials == "vch_hits_75"){
        total_trials <- "total_vch_trials_75"
    }
    
    dataframe <- dataframe[complete.cases(dataframe[[total_trials]], dataframe[[yes_trials]]),]
  } else if (settings == "binomial_norm"){
    formula_str <- paste0(yes_trials,"| trials(", total_trials, ") ~ ",sp_and_covs_and_mediator)
    fam_to_use = binomial(link = "logit")
    
    dataframe <- dataframe[complete.cases(dataframe[[total_trials]], dataframe[[yes_trials]]),]
  } else if (settings == "lognormal_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator," + (1|record_id)")
    fam_to_use = lognormal()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "lognormal_norm"){
    print("We found the lognormal_norm!")
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
    fam_to_use = lognormal()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    dataframe[[dv]] <- abs(dataframe[[dv]])
    
  } else if (settings == "ordinal"){
    print("oooh lets run w special ordinal fam!")
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
    fam_to_use = cumulative()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    # Convert to ordered factor for ordinals family
    ordinal_levels <- min(dataframe[[dv]], na.rm=TRUE):max(dataframe[[dv]], na.rm=TRUE)
    dataframe[[dv]] <- factor(dataframe[[dv]], levels=ordinal_levels, ordered=TRUE)    
  } else if (settings == "gaussian_norm"){
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
    fam_to_use = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "gaussian_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator," + (1|record_id)")
    fam_to_use = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "student_t"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = student(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "student_t_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = student(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "student_t_lognormal_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = student(link = "identity")
    # log transform dv after dropping 0s
    dataframe <- dataframe[dataframe[[dv]] > 0, ]

    dataframe[[dv]] <- log(dataframe[[dv]])
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "student_t_lognormal_norm"){
    print("We found the lognormal_student_norm!")
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = student(link = "identity")
    # log transform dv after dropping 0s
    dataframe <- dataframe[dataframe[[dv]] > 0, ]
    dataframe[[dv]] <- log(dataframe[[dv]])
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    dataframe[[dv]] <- abs(dataframe[[dv]])
} else if (settings == "negbinomial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = negbinomial()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
} else if (settings == "zero_inflated_poisson"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = zero_inflated_poisson()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
} else if (settings == "logistic"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = bernoulli(link="logit")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "zero_inflated_beta"){
      formula_str <- paste0(dv," ~ ",sp_and_covs)
      fam_to_use = zero_inflated_beta()
      dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    } else if (settings == "zero_inflated_beta_hierarchial"){
      formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
      fam_to_use = zero_inflated_beta()
      dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    }
    
    outcome_model <- bf(as.formula(formula_str),family = fam_to_use)

  ###### MEDIATOR FORMULA -- mediator ~ x
  if (settings_mediator == "lognormal_hierarchial"){
    formula_str_mediator <- paste0(mediator," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use_mediator = lognormal()
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
  } else if (settings_mediator == "lognormal_norm"){
    print("We found the lognormal_norm!")
    formula_str_mediator <- paste0(mediator," ~ ",sp_and_covs)
    fam_to_use_mediator = lognormal()
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
    dataframe[[mediator]] <- abs(dataframe[[mediator]])
    
  } else if (settings_mediator == "ordinal"){
    print("oooh lets run w special ordinal fam!")
    formula_str_mediator <- paste0(mediator," ~ ",sp_and_covs)
    fam_to_use_mediator = cumulative()
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
    # Convert to ordered factor for ordinals family
    ordinal_levels <- min(dataframe[[mediator]], na.rm=TRUE):max(dataframe[[mediator]], na.rm=TRUE)
    dataframe[[mediator]] <- factor(dataframe[[mediator]], levels=ordinal_levels, ordered=TRUE)    
  } else if (settings_mediator == "gaussian_norm"){
    formula_str_mediator <- paste0(mediator," ~ ",sp_and_covs)
    fam_to_use_mediator = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
  } else if (settings_mediator == "gaussian_hierarchial"){
    formula_str_mediator <- paste0(mediator," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use_mediator = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
  } else if (settings_mediator == "student_t"){
    formula_str_mediator <- paste0(mediator," ~ ",sp_and_covs)
    fam_to_use_mediator = student(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
  } else if (settings_mediator == "student_t_hierarchial"){
    formula_str_mediator <-  paste0(mediator," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use_mediator = student(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
  } else if (settings_mediator == "student_t_lognormal_hierarchial"){
    formula_str_mediator <-  paste0(mediator," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use_mediator = student(link = "identity")
    # log transform dv after dropping 0s
    dataframe <- dataframe[dataframe[[mediator]] > 0, ]
    dataframe[[mediator]] <- log(dataframe[[mediator]])
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
  } else if (settings_mediator == "student_t_lognormal_norm"){
    print("We found the lognormal_student_norm!")
    formula_str_mediator <-  paste0(mediator," ~ ",sp_and_covs)
    fam_to_use_mediator = student(link = "identity")
    # log transform dv after dropping 0s
    dataframe <- dataframe[dataframe[[mediator]] > 0, ]
    dataframe[[mediator]] <- log(dataframe[[mediator]])
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
    dataframe[[mediator]] <- abs(dataframe[[mediator]])
} else if (settings_mediator == "negbinomial"){
    formula_str_mediator <-  paste0(mediator," ~ ",sp_and_covs)
    fam_to_use_mediator = negbinomial()
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
} else if (settings_mediator == "zero_inflated_poisson"){
    formula_str_mediator <-  paste0(mediator," ~ ",sp_and_covs)
    fam_to_use_mediator = zero_inflated_poisson()
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
} else if (settings_mediator == "logistic"){
    formula_str_mediator <-  paste0(mediator," ~ ",sp_and_covs)
    fam_to_use_mediator = bernoulli(link="logit")
    dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
  } else if (settings_mediator == "zero_inflated_beta"){
      formula_str_mediator <-  paste0(mediator," ~ ",sp_and_covs)
      fam_to_use_mediator = zero_inflated_beta()
      dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
    } else if (settings_mediator == "zero_inflated_beta_hierarchial"){
      formula_str_mediator <-  paste0(mediator," ~ ",sp_and_covs," + (1|record_id)")
      fam_to_use_mediator = zero_inflated_beta()
      dataframe <- dataframe[complete.cases(dataframe[[mediator]]), ]
    }
  
  mediator_model <- bf(as.formula(formula_str_mediator),family=fam_to_use_mediator)

  fit1 <- brm(outcome_model + mediator_model + set_rescor(FALSE), 
              data = dataframe, 
              seed = seed, 
              warmup = warmup, 
              iter = iter, 
              chains = chains,
              cores = 4,
              control = list(adapt_delta = 0.9, max_treedepth = 12)) #default adapt_delta is 0.8 and max treedepth is 10. Max tried is 0.995 and 15
  
  # Define relative paths
  fit_dir <- file.path("results", "fits")
  convergence_dir <- file.path("convergence_tests")
  pp_dir <- file.path("pp_checks")
  summary_dir <- file.path("results", "summary_dfs")

  # Create directories if they do not exist
  dir.create(file.path(mediator, covs, fit_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(mediator, covs, convergence_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(mediator, covs, pp_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(mediator, covs, summary_dir), recursive = TRUE, showWarnings = FALSE)


  ### Save the model fit object
  print("saving the fit...")
  save(fit1, file = file.path(mediator, covs, fit_dir, paste0(dv,"_fit.RData")))

#   ### Check for chain convergence!
#   print("running convergence test...")
#   convergence_test <- plot(fit1, variable = spvar, regex = TRUE)[[1]]
  
  ### Calculate rhat, check if any are unstisfactory, and save them. 
  print("checking rhat...")
  summarized <- summary(fit1)
  rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])
  
  if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
    print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
    
  }
  
  save(rhat_combined, file = file.path(mediator, covs, convergence_dir, paste0(dv,"_rhat_combined.RData")))
  
  ### Do a posteiror predictive check!
  print("aaaand PP check for DV...")
    print("Get the dv name for fit...")
  dv_withoutunderscore <- gsub("_", "", dv)
  posterior_predictive_check <- pp_check(fit1, resp = dv_withoutunderscore)
  ggsave(file.path(mediator, covs, pp_dir, paste0(dv,"_posterior_check_plot.png")), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)  
  print("Now the name of the mediator...")
  mediator_wo_underscore = gsub("_","",mediator)
  print("and the pp check")
  posterior_predictive_check_mediator <- pp_check(fit1, resp = mediator_wo_underscore)
  ggsave(file.path(mediator, covs, pp_dir, paste0(mediator,"_posterior_check_plot.png")), plot = posterior_predictive_check_mediator, width = 10, height = 8, dpi = 800)


  ##### Last step: Calculate the direct and indirect effects
  # (based on https://bookdown.org/ajkurz/recoding_Hayes_2018/the-simple-mediation-model.html#example-with-dichotomous-x-the-influence-of-presumed-media-influence)
  # Get posterior draws and save it
  print("Get the posterior draws...")
  posterior_draws <- as_draws_df(x=fit1)#, variable=spvar)
  write.csv(posterior_draws, file = file.path(mediator, covs, summary_dir, paste0(dv,"_posterior_draws.csv")), row.names = FALSE)

  
  # First, the DIRECT effect of spvar on dv is just the posterior draws for the coefficient of spvar on dv controlling for mediator aka outcome_model
  directeffectname <- paste0("b_",dv_withoutunderscore,"_",spvar)
  print("Get the direct effect...")
  direct_effect <- posterior_draws[[directeffectname]]
  direct_effect_prob_above_0 <- mean(direct_effect>0)
  direct_effect_prob_below_0 <- mean(direct_effect<0)

  # Relatedly, what's the effect of the mediator on dv?
  mediatoreffectname <- paste0("b_",mediator_wo_underscore,"_",spvar)
  print("and now the mediator effect")
  mediator_effect <- posterior_draws[[mediatoreffectname]]
  mediator_effect_prob_above_0 <- mean(mediator_effect>0)
  mediator_effect_prob_below_0 <- mean(mediator_effect<0)

  # Finally, the INDIRECT effect of spvar on dv through mediator is the product of:
  # 1) the effect of spvar on mediator (from mediator_model)
  # 2) the effect of mediator on dv (from outcome_model)
  print("Multiply to get indirect effect!")
  indirect_effect <- direct_effect * mediator_effect
  indirect_effect_prob_above_0 <- mean(indirect_effect>0)
  indirect_effect_prob_below_0 <- mean(indirect_effect<0)

  # Save the indirect an direct effects into a results dataframe in similar format to aim1_brms_masterfunction_wlong.R
  print("make our lil dataframe")
  results_df <- summarized$fixed
  results_df$var <- rownames(results_df)


  # Add these columns to result_df:
  results_df$dv <- dv
  results_df$covariates <- covs
  results_df$mediator <- mediator
  results_df$num_divergents <- get_num_divergent(fit1$fit)
  results_df$N <- nobs(fit1)
  # results_df$spvar <- spvar
  # results_df$direct_effect_mean <- mean(direct_effect)
  # results_df$direct_effect_lower <- quantile(direct_effect, 0.025)
  # results_df$direct_effect_upper <- quantile(direct_effect, 0.975)
  # results_df$direct_effect_prob_above_0 <- direct_effect_prob_above_0
  # results_df$direct_effect_prob_below_0 <- direct_effect_prob_below_0
  # results_df$mediator_effect_mean <- mean(mediator_effect)
  # results_df$mediator_effect_lower <- quantile(mediator_effect, 0.025)
  # results_df$mediator_effect_upper <- quantile(mediator_effect, 0.975)
  # results_df$mediator_effect_prob_above_0 <- mediator_effect_prob_above_0
  # results_df$mediator_effect_prob_below_0 <- mediator_effect_prob_below_0
  # results_df$indirect_effect_mean <- mean(indirect_effect)
  # results_df$indirect_effect_lower <- quantile(indirect_effect, 0.025)
  # results_df$indirect_effect_upper <- quantile(indirect_effect, 0.975)
  # results_df$indirect_effect_prob_above_0 <- indirect_effect_prob_above_0
  # results_df$indirect_effect_prob_below_0 <- indirect_effect_prob_below_0


  print("and save it!")
  # Save the results dataframe
  write.csv(results_df, file = file.path(mediator, covs, summary_dir, paste0(dv,"_mediation_results.csv")), row.names = FALSE)

  print("thank you very much, ladies and gentleman")

  
}
########################################################################################################################################################################################################################################################################
########################################################################################
########################################################################################
####### Now call the function, taking the arguments left in the terminal!
########################################################################################
########################################################################################

print("Lets DO THIS THING!")
mediate_and_save(
            settings=args[1], 
            dataframe=df_new, 
             dv=args[3], 
             yes_trials=args[4], 
             mediator=args[5], 
             iter=args[6], 
             sp_and_covs=args[7], 
             settings_mediator=args[10], 
             sp_and_covs_and_mediator=args[8], 
             covs=args[2], 
             spvar=args[11]
)