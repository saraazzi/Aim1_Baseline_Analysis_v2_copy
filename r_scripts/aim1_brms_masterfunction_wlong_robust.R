####################################################################################################################################################################
####################################################################################################################################################################
######################## Script for running multivariate BRMS models for 2 underlying distribution types (gaussian and binomial) ###################################
################################################ Built for parallelization in job array on HPC #####################################################################
### To run: supply list of dvs, how many to bundle into a job, etc. to /Users/msg74/Desktop/powers_lab/Analysis/mccleary_stuff/jobarray_generator.ipynb ############
######## Drop the job array .txt on mccleary in directory wiht the dataframes and the different model type directories (eg. gaussian_hierarchicial) ################ 
########################   module load dSQ; dsq --job-file ***.TXT NAME HERE*** --mem-per-cpu 4g -t ***MINUTES PER TASK***:00 --mail-type ALL######################## 
####################################################################################################################################################################
####################################################################################################################################################################

# .libPaths(c("~/R/4.2", .libPaths())) # Allows R to fall back to my personal lib for dependencies mccleary doesnt have

args = commandArgs(trailingOnly = TRUE) # Get all the arguments left in terminal after calling the script
print(args[9])
print("Script called!")
library(tidyverse)
library(brms)
# library(dplyr)
# library(ggplot2)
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


brms_master <- function (settings, dataframe, dv=NA, yes_trials=NA, total_trials=NA, iter=4000, sp_and_covs,xlabel, ylabel,covs,spvar) {

  # #Drop NA rows
  #dataframe <- dataframe[complete.cases(dataframe[[total_trials]], dataframe[[yes_trials]]), ]  
  #Define the formula string, family, and link function based on settings in function call
  if (settings == "binomial_hierarchial"){
    formula_str <- paste0(yes_trials,"| trials(", total_trials, ") ~ ",sp_and_covs," + (1|record_id)")
    
    fam_to_use = binomial(link = "logit")
    
    dataframe <- dataframe[complete.cases(dataframe[[total_trials]], dataframe[[yes_trials]]),]
  }

  else if (settings == "binomial_norm"){
    formula_str <- paste0(yes_trials,"| trials(", total_trials, ") ~ ",sp_and_covs)
    fam_to_use = binomial(link = "logit")
    
    dataframe <- dataframe[complete.cases(dataframe[[total_trials]], dataframe[[yes_trials]]),]
  }
  
  else if (settings == "lognormal_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = lognormal()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "lognormal_norm"){
    print("We found the lognormal_norm!")
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = lognormal()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    dataframe[[dv]] <- abs(dataframe[[dv]])
    
  } else if (settings == "ordinal"){
    print("oooh lets run w special ordinal fam!")
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = cumulative()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    # Convert to ordered factor for ordinals family
    ordinal_levels <- min(dataframe[[dv]], na.rm=TRUE):max(dataframe[[dv]], na.rm=TRUE)
    dataframe[[dv]] <- factor(dataframe[[dv]], levels=ordinal_levels, ordered=TRUE)    
  }
  
  else if (settings == "gaussian_norm"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  
  else if (settings == "gaussian_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }

    else if (settings == "student_t"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = student(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  
  else if (settings == "student_t_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = student(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }

  else if (settings == "student_t_lognormal_hierarchial"){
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
  }
  else if (settings == "negbinomial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = negbinomial()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  else if (settings == "zero_inflated_poisson"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = zero_inflated_poisson()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  else if (settings == "logistic"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = bernoulli(link="logit")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  
  model_formula <- bf(as.formula(formula_str))

  ### fit the model!
  fit1 <- brm(model_formula, 
              data = dataframe, 
              family = fam_to_use, 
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
  vis_dir <- file.path("results", "visualizations")
  summary_dir <- file.path("results", "summary_dfs")
  posterior_draws_dir <- file.path("results", "posterior_draws") 
  diagnostic_dir <- file.path("results", "diagnostics") 



  # Create directories if they do not exist
  dir.create(file.path(settings, covs, fit_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(settings, covs, convergence_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(settings, covs, pp_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(settings, covs, vis_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(settings, covs, summary_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(settings, covs, posterior_draws_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(settings, covs, diagnostic_dir), recursive = TRUE, showWarnings = FALSE)

  print("saving posterior draws dataframe...")
  draws <- as_draws_df(fit1)
  write_csv(draws, file.path(settings, covs, posterior_draws_dir, paste0(dv, "_draws.csv")))

  print("saving the fit...")
  save(fit1, file = file.path(settings, covs, fit_dir, paste0(dv,"_fit.RData")))

  print("nabbing summary...")
  summarized <- summary(fit1)
  
  
  ### Check for chain convergence!
  print("running convergence test...")
  convergence_test <- plot(fit1, variable = spvar, regex = TRUE)[[1]]
  
  #Save the convergence test visual
  ggsave(file.path(settings, covs, convergence_dir, paste0(dv,"_convergence_plot.png")), convergence_test, width = 10, height = 8, dpi = 800)
  
  # # calculate rhat, check if any are unstisfactory, and save them. 
  print("checking rhat...")
  rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])
  
  if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
    print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
    
  }
  
  save(rhat_combined, file = file.path(settings, covs, convergence_dir, paste0(dv,"_rhat_combined.RData")))
  
  ### Do a posteiror predictive check!
  print("aaaand PP check...")
  posterior_predictive_check <- pp_check(fit1)
  ggsave(file.path(settings, covs, pp_dir, paste0(dv,"_posterior_check_plot.png")), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)

  print("Lets save the x and y residuals plots too...")
  print("x residuals...")
  x_residuals_plot <- pp_check(fit1, type = "error_scatter_avg_vs_x", size = 1.1, x = spvar)
  ggsave(file.path(settings, covs, diagnostic_dir, paste0(dv,"_error_scatter_vs_x.png")), plot = x_residuals_plot, width = 10, height = 8, dpi = 800)

  print("y residuals...")
  y_residuals_plot <- pp_check(fit1, type = "error_scatter_avg", size = 1.1, y = spvar)
  ggsave(file.path(settings, covs, diagnostic_dir, paste0(dv,"_error_scatter_vs_y.png")), plot = y_residuals_plot, width = 10, height = 8, dpi = 800)

  # ### Plot the actual effect --

  # # ugh I'm lazy so only plot if it's something that we know will work
  # if (settings!="lognormal_hierarchial" & settings!="gaussian_hierarchial" & settings != 'lognormal_norm' & settings!= 'ordinal' & settings!= 'negbinomial'  & settings!= 'zero_inflated_poisson'){
  #   print("Now we're plotting!")
    
  #         g <- plot(conditional_effects(fit1),ask=F)
  #         g <- g[[spvar]]
          
          
  #         #Need to calculate detection probability and/or convert string into column vector for graph
          
  #         if (settings == 'binomial_hierarchial' | settings == 'binomial_norm'){
  #           dataframe$detection_prob <- (dataframe[[yes_trials]]/dataframe[[total_trials]])
            
  #         } else if (settings == 'gaussian_hierarchial' | settings == 'gaussian_norm' | settings == 'lognormal_norm'| settings == 'student_t'){
  #           print(paste0("Settings are ",settings," and dv is ",dv," so we assign the column to detection_prob"))
  #           dataframe$detection_prob <- dataframe[[dv]]
            
  #         }
          
  #         dataframe$this_spvar <- dataframe[[spvar]]
          
  #         g <- g + 
  #           geom_point(data = dataframe, aes(x = this_spvar, y = detection_prob), 
  #                      color = "red", size = 2,inherit.aes = FALSE) +
  #           labs(x = xlabel, y = ylabel)
          
          
          
  #         ggsave(file.path(settings, covs, vis_dir, paste0(dv,'_plot.png')), plot = g, width = 8, height = 6, units = "in", dpi = 600)
          
          
  #         }

  
  ##### Second to last step: save basic results and a summary df and record whether it was "significant"
  # Extract the regression coefficients and confidence intervals
  print("Great! Now we just need to get a results df...")
  result_df <- summarized$fixed
  
  result_df$var <- rownames(result_df) 
  
  result_df$model <- settings
  
  result_df$covariates <- covs
  
  result_df$N <- nobs(fit1)
  
  result_df$num_divergents <- get_num_divergent(fit1$fit)
  
  # Extract fixed effects names (remove 'b_' prefix)
  fixed_effects <- grep("^b_", variables(fit1), value = TRUE) %>%
    str_remove("^b_")

  # Extract posterior draws
  draws <- as_draws_df(fit1)

  # Calculate probabilities for each fixed effect
  results <- map_df(fixed_effects, ~ {
    coef_name <- paste0("b_", .x)
    samples <- draws[[coef_name]]
    data.frame(
      var = .x,
      prob_below_0 = mean(samples < 0), # mean of boolean array = mean of 1s and 0s = what % of total sample is true? (sum of 1s over # of samples)
      prob_above_0 = mean(samples > 0)
    )
  })
  
  
  # Merge with result_df
  result_df <- left_join(result_df, results, by = "var")


  # And save it
  print("here comes your results!")
    
  write.csv(result_df, file.path(settings, covs, summary_dir, paste0(dv,'.csv')), row.names = FALSE)
  
  ##### Almost done!!! Lets calculate some overall model comparison metrics:

    
  ##### Almost done!!! Lets calculate some overall model comparison metrics:
  print("OK lets calculate model comparison metrics... ")
  
  # Initialize diagnostics list
  diagnostics_list <- list()
  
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
    NULL
  })
  
  if (!is.null(waic_result)) {
    diagnostics_list <- c(diagnostics_list, waic_result)
  }
  
  # Try LOO
  print("Attempting LOO calculation...")
  loo_result <- tryCatch({
    loo_calc <- loo(fit1)
    
    # Save pareto k values
    pareto_k_values <- loo_calc$diagnostics$pareto_k
    write.csv(pareto_k_values, 
              file = file.path(settings, covs, convergence_dir, paste0(dv,"_pareto_k_values.csv")), 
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
    NULL
  })
  
  if (!is.null(loo_result)) {
    diagnostics_list <- c(diagnostics_list, loo_result)
  }
  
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
    NULL
  })
  
  if (!is.null(kfold_result)) {
    diagnostics_list <- c(diagnostics_list, kfold_result)
  }
  
  # Create diagnostics dataframe from whatever succeeded
  if (length(diagnostics_list) > 0) {
    diagnostics_df <- as.data.frame(diagnostics_list)
    diagnostics_df$dv <- dv
    diagnostics_df$model <- settings
    diagnostics_df$covariates <- covs
    diagnostics_df$N <- nobs(fit1)
    
    # Save diagnostics separately
    write.csv(diagnostics_df, 
              file = file.path(settings, covs, diagnostic_dir, paste0(dv,'_diagnostics.csv')), 
              row.names = FALSE)
    print(paste0("Diagnostics saved for ", dv))
  } else {
    print("WARNING: All model comparison metrics failed!")
  }
    
  
  # ### Save the df also to one master file where we could potentially rapidly concatenate everything
  # write.csv(result_df,paste('  /home/msg74/sobp_brms/brms_final_results/',dv,"_",settings,"_",covs,'.csv',sep=""),row.names = FALSE)
  
  return(result_df)
}
########################################################################################################################################################################################################################################################################
########################################################################################
########################################################################################
####### Now call the function, taking the arguments left in the terminal!
########################################################################################
########################################################################################

# print("Lets run the analysis using the following:")
# debug_string <- paste0(
#   'brms_master(\n',
#   '    settings="', args[1], '", \n',
#   '    dataframe=read.csv(paste0("/home/msg74/sobp_brms/df_","', args[2], '",".csv")), \n',
#   '    dv="', args[3], '", \n',
#   '    yes_trials=', ifelse(is.na(args[4]), "NA", args[4]), ', \n',
#   '    total_trials=', ifelse(is.na(args[5]), "NA", args[5]), ', \n',
#   '    iter=', args[6], ', \n',
#   '    sp_and_covs="', args[7], '", \n',
#   '    xlabel=assign_xlab("', args[2], '"), \n',
#   '    ylabel="', args[8], '", \n',
#   '    covs="', args[2], '", \n',
#   '    spvar=assign_spvar("', args[2], '")\n',
#   ')')
# 
# # Print the debug string
# print(debug_string)
print("Here are the arugments I have:")
for (i in 1:length(args)) {
  print(paste0("beginarg",i," ",args[i]," ","endarg",i))
}

print("OK before we start lets see if we are able to remove all total trial variables (since they have only 1-level) unless 'total_trials' is in the list... ")

print("first we now need to read in the dataframe before the call...")

# If it's a task related variable, use the long df for participants (variable should be all nan for rows we don't want)
if (args[12] == "long"){

  if (grepl("ach|vch", args[3], ignore.case = TRUE)) {
    df_new <- read.csv(file.path("covariate_dfs", paste0("ch_master_", args[2], ".csv")))
  } else {
    df_new <- read.csv(file.path("covariate_dfs", paste0("df_prl_", args[2], ".csv")))
  }
  
} else {
  df_new <- read.csv(file.path("covariate_dfs", paste0("df_",args[2],".csv")))
  # dat <- read.csv(file.path("covariate_dfs", paste0("df_",args[2],".csv")))
  # var_names <- c("total_trials_0", "total_trials_25", "total_trials_50", "total_trials_75", 
  #                "total_vch_trials_0", "total_vch_trials_25", "total_vch_trials_50", "total_vch_trials_75")
  # 
  # print("dropping total_trials from list...")
  # cleaned_column_names <- setdiff(var_names, args[5])
  # 
  # print("now drop all the columns in the list from the dataframe... ")
  # df_new <- dat %>% select(-all_of(cleaned_column_names))
  
  print("if we got here we did it")
}




print("Lets DO THIS THING!")
brms_master(
            settings=args[1], 
            dataframe=df_new, 
             dv=args[3], 
             yes_trials=args[4], 
             total_trials=args[5], 
             iter=args[6], 
             sp_and_covs=args[7], 
             xlabel=args[10], 
             ylabel=args[8], 
             covs=args[2], 
             spvar=args[11]
            )

print("FINISHED")
print(args[3])
print(args[2])
print(args[1])


