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
library(performance)
library(DHARMa)
library(DHARMa.helpers)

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

df_new <- read.csv(file.path(args[5],"covariate_dfs", paste0("df_",args[2],".csv")))

mediate_and_save <- function (settings, mediator, settings_mediator, dataframe, dv=NA, yes_trials=NA, iter=4000, sp_and_covs,sp_and_covs_and_mediator,covs,spvar,args=NULL) {
    
    
    mediator_non_normalized <- if(!is.null(args) && length(args) >= 13) args[13] else mediator
    print(paste0("Mediator formula DV is: ", mediator_non_normalized))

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
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
    fam_to_use = student(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "student_t_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator," + (1|record_id)")
    fam_to_use = student(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "student_t_lognormal_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator," + (1|record_id)")
    fam_to_use = student(link = "identity")
    # log transform dv after dropping 0s
    dataframe <- dataframe[dataframe[[dv]] > 0, ]

    dataframe[[dv]] <- log(dataframe[[dv]])
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "student_t_lognormal_norm"){
    print("We found the lognormal_student_norm!")
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
    fam_to_use = student(link = "identity")
    # log transform dv after dropping 0s
    dataframe <- dataframe[dataframe[[dv]] > 0, ]
    dataframe[[dv]] <- log(dataframe[[dv]])
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    dataframe[[dv]] <- abs(dataframe[[dv]])
} else if (settings == "negbinomial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
    fam_to_use = negbinomial()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
} else if (settings == "zero_poisson"){
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
    fam_to_use = zero_inflated_poisson()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
} else if (settings == "logistic"){
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
    fam_to_use = bernoulli(link="logit")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "zero_inflated_beta"){
      formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
      fam_to_use = zero_inflated_beta()
      dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    } else if (settings == "zero_inflated_beta_hierarchial"){
      formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator," + (1|record_id)")
      fam_to_use = zero_inflated_beta()
      dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    } else if (settings == "beta"){

      formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
      fam_to_use = Beta()
      # divide by 5 so all values are between 0 and 1
      dataframe[[dv]] <- dataframe[[dv]] / 5
      dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    } else if (settings == "beta_hierarchial"){
      formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator," + (1|record_id)")
      fam_to_use = Beta()
      dataframe[[dv]] <- dataframe[[dv]] / 5
      dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    }   else if (settings == "zero_negbinomial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs_and_mediator)
    fam_to_use = zero_inflated_negbinomial()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
    
    outcome_model <- bf(as.formula(formula_str),family = fam_to_use)

  ###### MEDIATOR FORMULA -- mediator ~ x
  if (settings_mediator == "lognormal_hierarchial"){
    formula_str_mediator <- paste0(mediator_non_normalized," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use_mediator = lognormal()
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
  } else if (settings_mediator == "lognormal_norm"){
    print("We found the lognormal_norm!")
    formula_str_mediator <- paste0(mediator_non_normalized," ~ ",sp_and_covs)
    fam_to_use_mediator = lognormal()
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
    dataframe[[mediator]] <- abs(dataframe[[mediator_non_normalized]])
    
  } else if (settings_mediator == "ordinal"){
    print("oooh lets run w special ordinal fam!")
    formula_str_mediator <- paste0(mediator_non_normalized," ~ ",sp_and_covs)
    fam_to_use_mediator = cumulative()
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
    # Convert to ordered factor for ordinals family
    ordinal_levels <- min(dataframe[[mediator]], na.rm=TRUE):max(dataframe[[mediator]], na.rm=TRUE)
    dataframe[[mediator]] <- factor(dataframe[[mediator]], levels=ordinal_levels, ordered=TRUE)    
  } else if (settings_mediator == "gaussian_norm"){
    formula_str_mediator <- paste0(mediator_non_normalized," ~ ",sp_and_covs)
    fam_to_use_mediator = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
  } else if (settings_mediator == "gaussian_hierarchial"){
    formula_str_mediator <- paste0(mediator_non_normalized," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use_mediator = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
  } else if (settings_mediator == "student_t"){
    formula_str_mediator <- paste0(mediator_non_normalized," ~ ",sp_and_covs)
    fam_to_use_mediator = student(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
  } else if (settings_mediator == "student_t_hierarchial"){
    formula_str_mediator <-  paste0(mediator_non_normalized," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use_mediator = student(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
  } else if (settings_mediator == "student_t_lognormal_hierarchial"){
    formula_str_mediator <-  paste0(mediator_non_normalized," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use_mediator = student(link = "identity")
    # log transform dv after dropping 0s
    dataframe <- dataframe[dataframe[[mediator]] > 0, ]
    dataframe[[mediator]] <- log(dataframe[[mediator]])
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
  } else if (settings_mediator == "student_t_lognormal_norm"){
    print("We found the lognormal_student_norm!")
    formula_str_mediator <-  paste0(mediator_non_normalized," ~ ",sp_and_covs)
    fam_to_use_mediator = student(link = "identity")
    # log transform dv after dropping 0s
    dataframe <- dataframe[dataframe[[mediator_non_normalized]] > 0, ]
    dataframe[[mediator]] <- log(dataframe[[mediator_non_normalized]])
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
    dataframe[[mediator]] <- abs(dataframe[[mediator_non_normalized]])
} else if (settings_mediator == "negbinomial"){
    formula_str_mediator <-  paste0(mediator_non_normalized," ~ ",sp_and_covs)
    fam_to_use_mediator = negbinomial()
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
} else if (settings_mediator == "zero_poisson"){
    formula_str_mediator <-  paste0(mediator_non_normalized," ~ ",sp_and_covs)
    fam_to_use_mediator = zero_inflated_poisson()
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
} else if (settings_mediator == "logistic"){
    formula_str_mediator <-  paste0(mediator_non_normalized," ~ ",sp_and_covs)
    fam_to_use_mediator = bernoulli(link="logit")
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
  } else if (settings_mediator == "zero_inflated_beta"){
      formula_str_mediator <-  paste0(mediator_non_normalized," ~ ",sp_and_covs)
      fam_to_use_mediator = zero_inflated_beta()
      dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
    } else if (settings_mediator == "zero_inflated_beta_hierarchial"){
      formula_str_mediator <-  paste0(mediator_non_normalized," ~ ",sp_and_covs," + (1|record_id)")
      fam_to_use_mediator = zero_inflated_beta()
      dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
    } else if (settings_mediator == "beta"){
      formula_str_mediator <- paste0(mediator_non_normalized," ~ ",sp_and_covs)
      fam_to_use_mediator = Beta()
      # divide by 5 so all values are between 0 and 1
      dataframe[[mediator_non_normalized]] <- dataframe[[mediator_non_normalized]] / 5
      dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
    } else if (settings_mediator == "beta_hierarchial"){
      formula_str_mediator <- paste0(mediator_non_normalized," ~ ",sp_and_covs," + (1|record_id)")
      fam_to_use_mediator = Beta()
      dataframe[[mediator_non_normalized]] <- dataframe[[mediator_non_normalized]] / 5
      dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
    } else if (settings_mediator == "zero_negbinomial"){
    formula_str_mediator <- paste0(mediator_non_normalized," ~ ",sp_and_covs)
    fam_to_use_mediator = zero_inflated_negbinomial()
    dataframe <- dataframe[complete.cases(dataframe[[mediator_non_normalized]]), ]
    }
  
  mediator_model <- bf(as.formula(formula_str_mediator),family=fam_to_use_mediator)

  
  ### Fit multivariate mediation model based on https://bookdown.org/ajkurz/recoding_Hayes_2018/the-simple-mediation-model.html#the-simple-mediation-model-1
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
  diagnostic_dir <- file.path("results", "diagnostics")

  # Create directories if they do not exist
  dir.create(file.path(mediator, covs, fit_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(mediator, covs, convergence_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(mediator, covs, pp_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(mediator, covs, summary_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(mediator, covs, diagnostic_dir), recursive = TRUE, showWarnings = FALSE)

  ### Save the model fit object
  print("saving the fit...")
  save(fit1, file = file.path(mediator, covs, fit_dir, paste0(dv,"_fit.RData")))

  # Get posterior draws and save it
  posterior_draws <- as_draws_df(fit1)
  write.csv(posterior_draws, file = file.path(mediator, covs, summary_dir, paste0(dv,"_posterior_draws.csv")))

  ### Calculate rhat, check if any are unstisfactory, and save them. 
  print("checking rhat...")
  summarized <- summary(fit1)
  rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])
  
  if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
    print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
  }
  
  save(rhat_combined, file = file.path(mediator, covs, convergence_dir, paste0(dv,"_rhat_combined.RData")))
  
  ### Do a posterior predictive check!
  print("aaaand PP check for DV...")
  print("Get the dv name for fit...")
  dv_withoutunderscore <- gsub("_", "", dv)
  posterior_predictive_check <- pp_check(fit1, resp = dv_withoutunderscore)
  ggsave(file.path(mediator, covs, pp_dir, paste0(dv,"_posterior_check_plot.png")), 
         plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)  
  
  print("Now the name of the mediator...")
  # mediator_wo_underscore = gsub("_","",mediator)
  mediator_wo_underscore = gsub("_","",mediator_non_normalized)  # Change this line


  print("and the pp check")
  posterior_predictive_check_mediator <- pp_check(fit1, resp = mediator_wo_underscore)
  ggsave(file.path(mediator, covs, pp_dir, paste0(mediator,"_posterior_check_plot.png")), 
         plot = posterior_predictive_check_mediator, width = 10, height = 8, dpi = 800)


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

  print("and save it!")
  # Save the results dataframe
  write.csv(results_df, file = file.path(mediator, covs, summary_dir, paste0(dv,"_mediation_results.csv")), row.names = FALSE)

  ##################### 
  ### DIAGNOSTICS
  ##################### 
  
  print("OK lets calculate model diagnostics for both DV and mediator...")
  
  # Initialize diagnostics lists for both DV and mediator
  diagnostics_list_dv <- list()
  diagnostics_list_dv$response <- dv
  diagnostics_list_dv$model <- settings
  diagnostics_list_dv$covariates <- covs
  diagnostics_list_dv$N <- nobs(fit1)
  diagnostics_list_dv$spvar <- spvar
  diagnostics_list_dv$mediator <- mediator
  
  diagnostics_list_mediator <- list()
  diagnostics_list_mediator$response <- mediator
  diagnostics_list_mediator$model <- settings_mediator
  diagnostics_list_mediator$covariates <- covs
  diagnostics_list_mediator$N <- nobs(fit1)
  diagnostics_list_mediator$spvar <- spvar
  diagnostics_list_mediator$mediator <- NA
  
  # Create DHARMa residuals objects for both responses
  print("Creating DHARMa residuals objects...")
  sim_residuals_dv <- NULL
  sim_residuals_mediator <- NULL
  
  tryCatch({
    sim_residuals_dv <- dh_check_brms(fit1, resp = dv_withoutunderscore)
    print("DHARMa residuals object created successfully for DV")
  }, error = function(e) {
    print(paste0("Failed to create DHARMa residuals for DV: ", e$message))
  })
  
  tryCatch({
    sim_residuals_mediator <- dh_check_brms(fit1, resp = mediator_wo_underscore)
    print("DHARMa residuals object created successfully for mediator")
  }, error = function(e) {
    print(paste0("Failed to create DHARMa residuals for mediator: ", e$message))
  })
  
  #####################
  ### DV DIAGNOSTICS
  #####################
  
  print("Running diagnostics for DV...")
  
  # DHARMa tests for DV
  if (!is.null(sim_residuals_dv)) {
    # Heteroscedasticity (quantile regression vs. predictor variable) -- SP use first, then mediator
    tryCatch({
      hetero_test <- testDispersion(sim_residuals_dv, plot = FALSE)
      hetero_test <- testQuantiles(sim_residuals_dv, fit1$data[[spvar]])
      diagnostics_list_dv$dharma_heteroscedasticity_pval <- hetero_test$p.value
      print(paste0("DV DHARMa heteroscedasticity p-value: ", round(hetero_test$p.value, 3)))
    }, error = function(e) {
      diagnostics_list_dv$dharma_heteroscedasticity_pval <- NA
    })

  # Heteroscedasticity check plot for DV
  tryCatch({
    if (!is.null(sim_residuals_dv)) {
      png(file.path(mediator, covs, diagnostic_dir, paste0(dv,"_",spvar,"_heteroscedasticity_check.png")), 
          width = 2200, height = 1700, res = 300)
      plotResiduals(sim_residuals_dv, fit1$data[[spvar]])
      dev.off()
    }
  }, error = function(e) {
    print(paste0("Heteroscedasticity plot failed for DV x ", spvar, ": ", e$message))
  })

  # Heteroscedasticity (quantile regression vs. mediator variable)
    tryCatch({
      hetero_test_mediator <- testDispersion(sim_residuals_dv, plot = FALSE)
      hetero_test_mediator <- testQuantiles(sim_residuals_dv, fit1$data[[mediator]])
      diagnostics_list_dv$dharma_heteroscedasticity_pval_mediator <- hetero_test_mediator$p.value
      print(paste0("DV DHARMa heteroscedasticity p-value (mediator): ", round(hetero_test_mediator$p.value, 3)))
    }, error = function(e) {
      diagnostics_list_dv$dharma_heteroscedasticity_pval_mediator <- NA
    })

  # Heteroscedasticity check plot for DV vs mediator
  tryCatch({
    if (!is.null(sim_residuals_dv)) {
      png(file.path(mediator, covs, diagnostic_dir, paste0(dv,"_",mediator,"_heteroscedasticity_check.png")), 
          width = 2200, height  = 1700, res = 300)
      plotResiduals(sim_residuals_dv, fit1$data[[mediator]])
      dev.off()
    }
  }, error = function(e) {
    print(paste0("Heteroscedasticity plot failed for DV x mediator: ", e$message))
  })
  
    
    # Uniformity test
    tryCatch({
      uniformity_test <- testUniformity(sim_residuals_dv, plot = FALSE)
      diagnostics_list_dv$dharma_uniformity_pval <- uniformity_test$p.value
    }, error = function(e) {
      diagnostics_list_dv$dharma_uniformity_pval <- NA
    })
    
    # KS test (Kolmogorov-Smirnov)
    tryCatch({
      ks_test <- testUniformity(sim_residuals_dv, plot = FALSE, alternative = "two.sided")
      diagnostics_list_dv$ks_test_pval <- ks_test$p.value
      diagnostics_list_dv$ks_test_statistic <- ks_test$statistic
      print(paste0("DV KS test p-value: ", round(ks_test$p.value, 3)))
    }, error = function(e) {
      diagnostics_list_dv$ks_test_pval <- NA
      diagnostics_list_dv$ks_test_statistic <- NA
    })
    
    # Dispersion test
    tryCatch({
      dispersion_test <- testDispersion(sim_residuals_dv, plot = FALSE)
      diagnostics_list_dv$dharma_dispersion_pval <- dispersion_test$p.value
    }, error = function(e) {
      diagnostics_list_dv$dharma_dispersion_pval <- NA
    })
    
    # Outlier test
    tryCatch({
      outlier_test <- testOutliers(sim_residuals_dv, plot = FALSE)
      diagnostics_list_dv$dharma_outlier_pval <- outlier_test$p.value
    }, error = function(e) {
      diagnostics_list_dv$dharma_outlier_pval <- NA
    })
    
    # Save comprehensive DHARMa diagnostic plot
    tryCatch({
      png(file.path(mediator, covs, diagnostic_dir, paste0(dv,"_dharma_diagnostics.png")), 
          width = 3300, height = 2550, res = 300)
      plot(sim_residuals_dv)
      dev.off()
    }, error = function(e) {
      print(paste0("Failed to save DHARMa plot for DV: ", e$message))
    })
    
  } else {
    diagnostics_list_dv$dharma_heteroscedasticity_pval <- NA
    diagnostics_list_dv$dharma_uniformity_pval <- NA
    diagnostics_list_dv$ks_test_pval <- NA
    diagnostics_list_dv$ks_test_statistic <- NA
    diagnostics_list_dv$dharma_dispersion_pval <- NA
    diagnostics_list_dv$dharma_outlier_pval <- NA
  }
  
  # Error scatter vs X (spvar) for DV
  tryCatch({
    errors_x_dv <- pp_check(fit1, type = "error_scatter_avg_vs_x", size = 1.1, x = spvar, resp = dv_withoutunderscore)
    errors_x_data <- errors_x_dv$data
    
    if ("x" %in% names(errors_x_data) && "y" %in% names(errors_x_data)) {
      cor_x <- cor(errors_x_data$x, errors_x_data$y, use = "complete.obs")
      if (!is.na(cor_x) && is.finite(cor_x)) {
        diagnostics_list_dv$error_scatter_avg_vs_x_cor <- abs(cor_x)
      } else {
        diagnostics_list_dv$error_scatter_avg_vs_x_cor <- NA
      }
    } else {
      diagnostics_list_dv$error_scatter_avg_vs_x_cor <- NA
    }
    
    # Save plot
    errors_x_plot <- errors_x_dv + 
      labs(title = paste("DV Error Scatter vs", spvar),
           subtitle = paste("Response:", dv))
    ggsave(file.path(mediator, covs, diagnostic_dir, paste0(dv,"_error_scatter_vs_x.png")),
           plot = errors_x_plot, width = 8, height = 6, dpi = 300)
    
  }, error = function(e) {
    print(paste0("Error scatter vs X failed for DV: ", e$message))
    diagnostics_list_dv$error_scatter_avg_vs_x_cor <- NA
  })
  
  # Error scatter vs Y for DV
  tryCatch({
    errors_y_dv <- pp_check(fit1, type = "error_scatter_avg", resp = dv_withoutunderscore)
    
    y <- fit1$data[[dv]]
    epred <- posterior_epred(fit1, ndraws = 100, resp = dv_withoutunderscore)
    avg_pred <- colMeans(epred)
    avg_error <- avg_pred - y
    
    cor_y <- cor(y, avg_error, use = "complete.obs")
    if (!is.na(cor_y) && is.finite(cor_y)) {
      diagnostics_list_dv$error_scatter_avg_vs_y_cor <- abs(cor_y)
    } else {
      diagnostics_list_dv$error_scatter_avg_vs_y_cor <- NA
    }
    
    # Save plot
    errors_y_plot <- errors_y_dv + 
      labs(title = "DV Error Scatter vs Observed Y",
           subtitle = paste("Response:", dv))
    ggsave(file.path(mediator, covs, diagnostic_dir, paste0(dv,"_error_scatter_vs_y.png")),
           plot = errors_y_plot, width = 8, height = 6, dpi = 300)
    
  }, error = function(e) {
    print(paste0("Error scatter vs Y failed for DV: ", e$message))
    diagnostics_list_dv$error_scatter_avg_vs_y_cor <- NA
  })
  
  # Linearity check for DV
  tryCatch({
    # Marginal model plot function
    mmp_brm <- function(object, x = NULL, resp = NULL, prob = 0.95, size = 0.8, 
                        plot_pi = FALSE, jitter = FALSE, smooth_method = "auto") {
      dat <- object$data
      post_mu <- fitted(object, scale = "response", resp = resp)
      colnames(post_mu) <- c("mu", "mu_se", "lwr_ci", "upr_ci")
      df_plot <- cbind(dat, post_mu)
      
      if (is.null(x)) {
        lin_pred <- fitted(object, scale = "linear", resp = resp)
        df_plot$lin_pred <- lin_pred[ , 1]
        x <- "lin_pred"
      }
      
      x_sd <- sd(df_plot[[x]])
      response_name <- if (!is.null(resp)) resp else names(dat)[1]
      
      p <- ggplot(aes_string(x = paste0("`", x, "`"), 
                             y = paste0("`", response_name, "`")), data = df_plot) + 
        geom_ribbon(aes(ymin = predict(loess(as.formula(paste("lwr_ci ~", x)), 
                                             data = df_plot)), 
                        ymax = predict(loess(as.formula(paste("upr_ci ~", x)), 
                                             data = df_plot))), 
                    fill = "skyblue", alpha = 0.3) + 
        geom_smooth(aes(y = mu, col = "Model"), se = FALSE, method = smooth_method) + 
        geom_smooth(aes(col = "Data"), se = FALSE, linetype = "dashed", method = smooth_method) + 
        theme_minimal() +
        theme(legend.position = "bottom") + 
        scale_color_manual(values = c("red", "blue"), name = "") +
        labs(title = paste0("Marginal Model Plot: ", response_name),
             subtitle = "Comparing model predictions (solid) to data smooth (dashed)")
      
      if (jitter) {
        p <- p + geom_jitter(size = size, width = x_sd * .1, height = .02)
      } else {
        p <- p + geom_point(size = size, alpha = 0.3)
      }
      
      if (plot_pi) {
        pi <- predictive_interval(object, prob = prob, resp = resp)
        colnames(pi) <- c("lwr_pi", "upr_pi")
        df_plot <- cbind(df_plot, pi)
        p <- p + geom_smooth(aes(y = upr_pi), data = df_plot, linetype = "longdash", 
                             se = FALSE, size = 0.5, col = "green", method = smooth_method) + 
          geom_smooth(aes(y = lwr_pi), data = df_plot, linetype = "longdash", 
                      se = FALSE, size = 0.5, col = "green", method = smooth_method)
      }
      p
    }
    
    linearity_plot_dv <- mmp_brm(fit1, x = spvar, resp = dv_withoutunderscore, size = 0.8, jitter = FALSE)
    ggsave(file.path(mediator, covs, diagnostic_dir, paste0(dv,"_linearity_check.png")), 
           plot = linearity_plot_dv, width = 10, height = 8, dpi = 800)
    
    # Calculate linearity metric
    dat <- fit1$data
    post_mu <- fitted(fit1, scale = "response", resp = dv_withoutunderscore)
    df_check <- data.frame(
      x = dat[[spvar]],
      y = dat[[dv]],
      mu = post_mu[, "Estimate"]
    )
    
    model_smooth <- predict(loess(mu ~ x, data = df_check))
    data_smooth <- predict(loess(y ~ x, data = df_check))
    linearity_cor <- cor(model_smooth, data_smooth, use = "complete.obs")
    
    if (!is.na(linearity_cor) && is.finite(linearity_cor)) {
      diagnostics_list_dv$linearity_check_cor <- linearity_cor
    } else {
      diagnostics_list_dv$linearity_check_cor <- NA
    }
    
  }, error = function(e) {
    print(paste0("Linearity check failed for DV: ", e$message))
    diagnostics_list_dv$linearity_check_cor <- NA
  })
  
  # Posterior correlations for DV
  tryCatch({
    spvar_name_dv <- paste0("b_", dv_withoutunderscore, "_", spvar)
    fixed_names <- grep("^b_", names(posterior_draws), value = TRUE)
    
    if (spvar_name_dv %in% fixed_names) {
      # Get DV-specific parameters only
      dv_params <- grep(paste0("^b_", dv_withoutunderscore, "_"), fixed_names, value = TRUE)
      other_vars <- setdiff(dv_params, spvar_name_dv)
      
      correlated_vars <- c()
      
      for (var in other_vars) {
        r <- cor(posterior_draws[[spvar_name_dv]], posterior_draws[[var]], use = "complete.obs")
        
        if (!is.na(r) && abs(r) > 0.7) {
          var_clean <- gsub(paste0("^b_", dv_withoutunderscore, "_"), "", var)
          correlated_vars <- c(correlated_vars, paste0(var_clean, "(", round(r, 2), ")"))
        }
      }
      
      if (length(correlated_vars) > 0) {
        diagnostics_list_dv$correlated_variables <- paste(correlated_vars, collapse = "; ")
      } else {
        diagnostics_list_dv$correlated_variables <- ""
      }
    } else {
      diagnostics_list_dv$correlated_variables <- NA
    }
  }, error = function(e) {
    print(paste0("Posterior correlations failed for DV: ", e$message))
    diagnostics_list_dv$correlated_variables <- NA
  })
  
  #####################
  ### MEDIATOR DIAGNOSTICS
  #####################
  
  print("Running diagnostics for mediator...")
  
  # DHARMa tests for mediator
  if (!is.null(sim_residuals_mediator)) {
    # Heteroscedasticity (dispersion test)
    tryCatch({
      hetero_test <- testDispersion(sim_residuals_mediator, plot = FALSE)
      diagnostics_list_mediator$dharma_heteroscedasticity_pval <- hetero_test$p.value
      print(paste0("Mediator DHARMa heteroscedasticity p-value: ", round(hetero_test$p.value, 3)))
    }, error = function(e) {
      diagnostics_list_mediator$dharma_heteroscedasticity_pval <- NA
    })
    
    # Uniformity test
    tryCatch({
      uniformity_test <- testUniformity(sim_residuals_mediator, plot = FALSE)
      diagnostics_list_mediator$dharma_uniformity_pval <- uniformity_test$p.value
    }, error = function(e) {
      diagnostics_list_mediator$dharma_uniformity_pval <- NA
    })
    
    # KS test
    tryCatch({
      ks_test <- testUniformity(sim_residuals_mediator, plot = FALSE, alternative = "two.sided")
      diagnostics_list_mediator$ks_test_pval <- ks_test$p.value
      diagnostics_list_mediator$ks_test_statistic <- ks_test$statistic
      print(paste0("Mediator KS test p-value: ", round(ks_test$p.value, 3)))
    }, error = function(e) {
      diagnostics_list_mediator$ks_test_pval <- NA
      diagnostics_list_mediator$ks_test_statistic <- NA
    })
    
    # Dispersion test
    tryCatch({
      dispersion_test <- testDispersion(sim_residuals_mediator, plot = FALSE)
      diagnostics_list_mediator$dharma_dispersion_pval <- dispersion_test$p.value
    }, error = function(e) {
      diagnostics_list_mediator$dharma_dispersion_pval <- NA
    })
    
    # Outlier test
    tryCatch({
      outlier_test <- testOutliers(sim_residuals_mediator, plot = FALSE)
      diagnostics_list_mediator$dharma_outlier_pval <- outlier_test$p.value
    }, error = function(e) {
      diagnostics_list_mediator$dharma_outlier_pval <- NA
    })
    
    # Save comprehensive DHARMa diagnostic plot
    tryCatch({
      png(file.path(mediator, covs, diagnostic_dir, paste0(mediator,"_dharma_diagnostics.png")), 
          width = 3300, height = 2550, res = 300)
      plot(sim_residuals_mediator)
      dev.off()
    }, error = function(e) {
      print(paste0("Failed to save DHARMa plot for mediator: ", e$message))
    })
    
  } else {
    diagnostics_list_mediator$dharma_heteroscedasticity_pval <- NA
    diagnostics_list_mediator$dharma_uniformity_pval <- NA
    diagnostics_list_mediator$ks_test_pval <- NA
    diagnostics_list_mediator$ks_test_statistic <- NA
    diagnostics_list_mediator$dharma_dispersion_pval <- NA
    diagnostics_list_mediator$dharma_outlier_pval <- NA
  }
  
  # Error scatter vs X for mediator
  tryCatch({
    errors_x_med <- pp_check(fit1, type = "error_scatter_avg_vs_x", size = 1.1, x = spvar, resp = mediator_wo_underscore)
    errors_x_data <- errors_x_med$data
    
    if ("x" %in% names(errors_x_data) && "y" %in% names(errors_x_data)) {
      cor_x <- cor(errors_x_data$x, errors_x_data$y, use = "complete.obs")
      if (!is.na(cor_x) && is.finite(cor_x)) {
        diagnostics_list_mediator$error_scatter_avg_vs_x_cor <- abs(cor_x)
      } else {
        diagnostics_list_mediator$error_scatter_avg_vs_x_cor <- NA
      }
    } else {
      diagnostics_list_mediator$error_scatter_avg_vs_x_cor <- NA
    }
    
    # Save plot
    errors_x_plot <- errors_x_med + 
      labs(title = paste("Mediator Error Scatter vs", spvar),
           subtitle = paste("Response:", mediator))
    ggsave(file.path(mediator, covs, diagnostic_dir, paste0(mediator,"_error_scatter_vs_x.png")),
           plot = errors_x_plot, width = 8, height = 6, dpi = 300)
    
  }, error = function(e) {
    print(paste0("Error scatter vs X failed for mediator: ", e$message))
    diagnostics_list_mediator$error_scatter_avg_vs_x_cor <- NA
  })
  
  # Error scatter vs Y for mediator
  tryCatch({
    errors_y_med <- pp_check(fit1, type = "error_scatter_avg", resp = mediator_wo_underscore)
    
    y <- fit1$data[[mediator_non_normalized]]
    epred <- posterior_epred(fit1, ndraws = 100, resp = mediator_wo_underscore)
    avg_pred <- colMeans(epred)
    avg_error <- avg_pred - y
    
    cor_y <- cor(y, avg_error, use = "complete.obs")
    if (!is.na(cor_y) && is.finite(cor_y)) {
      diagnostics_list_mediator$error_scatter_avg_vs_y_cor <- abs(cor_y)
    } else {
      diagnostics_list_mediator$error_scatter_avg_vs_y_cor <- NA
    }
    
    # Save plot
    errors_y_plot <- errors_y_med + 
      labs(title = "Mediator Error Scatter vs Observed Y",
           subtitle = paste("Response:", mediator))
    ggsave(file.path(mediator, covs, diagnostic_dir, paste0(mediator,"_error_scatter_vs_y.png")),
           plot = errors_y_plot, width = 8, height = 6, dpi = 300)
    
  }, error = function(e) {
    print(paste0("Error scatter vs Y failed for mediator: ", e$message))
    diagnostics_list_mediator$error_scatter_avg_vs_y_cor <- NA
  })
  
  # Linearity check for mediator
  tryCatch({
    linearity_plot_med <- mmp_brm(fit1, x = spvar, resp = mediator_wo_underscore, size = 0.8, jitter = FALSE)
    ggsave(file.path(mediator, covs, diagnostic_dir, paste0(mediator,"_linearity_check.png")), 
           plot = linearity_plot_med, width = 10, height = 8, dpi = 800)
    
    # Calculate linearity metric
    dat <- fit1$data
    post_mu <- fitted(fit1, scale = "response", resp = mediator_wo_underscore)
    df_check <- data.frame(
      x = dat[[spvar]],
      # y = dat[[mediator]],
      y = dat[[mediator_non_normalized]],
      mu = post_mu[, "Estimate"]
    )
    
    model_smooth <- predict(loess(mu ~ x, data = df_check))
    data_smooth <- predict(loess(y ~ x, data = df_check))
    linearity_cor <- cor(model_smooth, data_smooth, use = "complete.obs")
    
    if (!is.na(linearity_cor) && is.finite(linearity_cor)) {
      diagnostics_list_mediator$linearity_check_cor <- linearity_cor
    } else {
      diagnostics_list_mediator$linearity_check_cor <- NA
    }
    
  }, error = function(e) {
    print(paste0("Linearity check failed for mediator: ", e$message))
    diagnostics_list_mediator$linearity_check_cor <- NA
  })
  
  # Heteroscedasticity check plot for mediator
  tryCatch({
    if (!is.null(sim_residuals_mediator)) {
      png(file.path(mediator, covs, diagnostic_dir, paste0(mediator,"_heteroscedasticity_check.png")), 
          width = 2200, height = 1700, res = 300)
      plotResiduals(sim_residuals_mediator, quantreg = TRUE)
      dev.off()
    }
  }, error = function(e) {
    print(paste0("Heteroscedasticity plot failed for mediator: ", e$message))
  })
  
  # Posterior correlations for mediator
  tryCatch({
    spvar_name_med <- paste0("b_", mediator_wo_underscore, "_", spvar)
    fixed_names <- grep("^b_", names(posterior_draws), value = TRUE)
    
    if (spvar_name_med %in% fixed_names) {
      # Get mediator-specific parameters only
      med_params <- grep(paste0("^b_", mediator_wo_underscore, "_"), fixed_names, value = TRUE)
      other_vars <- setdiff(med_params, spvar_name_med)
      
      correlated_vars <- c()
      
      for (var in other_vars) {
        r <- cor(posterior_draws[[spvar_name_med]], posterior_draws[[var]], use = "complete.obs")
        
        if (!is.na(r) && abs(r) > 0.7) {
          var_clean <- gsub(paste0("^b_", mediator_wo_underscore, "_"), "", var)
          correlated_vars <- c(correlated_vars, paste0(var_clean, "(", round(r, 2), ")"))
        }
      }
      
      if (length(correlated_vars) > 0) {
        diagnostics_list_mediator$correlated_variables <- paste(correlated_vars, collapse = "; ")
      } else {
        diagnostics_list_mediator$correlated_variables <- ""
      }
    } else {
      diagnostics_list_mediator$correlated_variables <- NA
    }
  }, error = function(e) {
    print(paste0("Posterior correlations failed for mediator: ", e$message))
    diagnostics_list_mediator$correlated_variables <- NA
  })
  
  #####################
  ### MODEL COMPARISON METRICS (whole model, not response-specific)
  #####################
  
  # Try WAIC
  print("Attempting WAIC calculation...")
  waic_result <- tryCatch({
    waic_calc <- waic(fit1)
    list(
      elpd_waic = waic_calc$estimates["elpd_waic", "Estimate"],
      elpd_waic_se = waic_calc$estimates["elpd_waic", "SE"],
      p_waic = waic_calc$estimates["p_waic", "Estimate"],
      p_waic_se = waic_calc$estimates["p_waic", "SE"],
      waic = waic_calc$estimates["waic", "Estimate"],
      waic_se = waic_calc$estimates["waic", "SE"]
    )
  }, error = function(e) {
    print(paste0("WAIC failed: ", e$message))
    list(
      elpd_waic = NA,
      elpd_waic_se = NA,
      p_waic = NA,
      p_waic_se = NA,
      waic = NA,
      waic_se = NA
    )
  })
  
  # Add WAIC to both diagnostics lists
  diagnostics_list_dv <- c(diagnostics_list_dv, waic_result)
  diagnostics_list_mediator <- c(diagnostics_list_mediator, waic_result)
  
  # Try LOO
  print("Attempting LOO calculation...")
  loo_result <- tryCatch({
    loo_calc <- loo(fit1)
    
    # Save pareto k values
    print("LOO worked -- lets get the pareto-k values")
    pareto_k_values <- loo_calc$diagnostics$pareto_k
    write.csv(pareto_k_values, 
              file = file.path(mediator, covs, diagnostic_dir, paste0(dv,"_pareto_k_values.csv")), 
              row.names = FALSE)
    
    list(
      elpd_loo = loo_calc$estimates["elpd_loo", "Estimate"],
      elpd_loo_se = loo_calc$estimates["elpd_loo", "SE"],
      p_loo = loo_calc$estimates["p_loo", "Estimate"],
      p_loo_se = loo_calc$estimates["p_loo", "SE"],
      looic = loo_calc$estimates["looic", "Estimate"],
      looic_se = loo_calc$estimates["looic", "SE"]
    )
  }, error = function(e) {
    print(paste0("LOO failed: ", e$message))
    list(
      elpd_loo = NA,
      elpd_loo_se = NA,
      p_loo = NA,
      p_loo_se = NA,
      looic = NA,
      looic_se = NA
    )
  })
  
  # Add LOO to both diagnostics lists
  diagnostics_list_dv <- c(diagnostics_list_dv, loo_result)
  diagnostics_list_mediator <- c(diagnostics_list_mediator, loo_result)
  
  # Try k-fold CV
  print("Attempting k-fold cross-validation...")
  kfold_result <- tryCatch({
    kfold_calc <- kfold(fit1, K = 10)
    list(
      elpd_kfold = kfold_calc$estimates["elpd_kfold", "Estimate"],
      elpd_kfold_se = kfold_calc$estimates["elpd_kfold", "SE"],
      kfoldic = kfold_calc$estimates["kfoldic", "Estimate"],
      kfoldic_se = kfold_calc$estimates["kfoldic", "SE"]
    )
  }, error = function(e) {
    print(paste0("k-fold failed: ", e$message))
    list(
      elpd_kfold = NA,
      elpd_kfold_se = NA,
      kfoldic = NA,
      kfoldic_se = NA
    )
  })
  
  # Add k-fold to both diagnostics lists
  diagnostics_list_dv <- c(diagnostics_list_dv, kfold_result)
  diagnostics_list_mediator <- c(diagnostics_list_mediator, kfold_result)
  
  # Save diagnostics dataframes
  print("Creating diagnostics dataframes...")
  diagnostics_df_dv <- as.data.frame(diagnostics_list_dv, stringsAsFactors = FALSE)
  diagnostics_df_mediator <- as.data.frame(diagnostics_list_mediator, stringsAsFactors = FALSE)
  
  write.csv(diagnostics_df_dv, 
            file = file.path(mediator, covs, diagnostic_dir, paste0(dv,'_diagnostics.csv')), 
            row.names = FALSE)
  print(paste0("DV diagnostics saved for ", dv))
  
  write.csv(diagnostics_df_mediator, 
            file = file.path(mediator, covs, diagnostic_dir, paste0(mediator,'_diagnostics.csv')), 
            row.names = FALSE)
  print(paste0("Mediator diagnostics saved for ", mediator))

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
             spvar=args[11],
             args=args
)