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



print("Here are the arugments I have:")
for (i in 1:length(args)) {
  print(paste0("beginarg",i," ",args[i]," ","endarg",i))
}

print("OK before we start lets see if we are able to remove all total trial variables (since they have only 1-level) unless 'total_trials' is in the list... ")

print("first we now need to read in the dataframe before the call...")

# If it's a task related variable, use the long df for participants (variable should be all nan for rows we don't want)
if (args[12] == "long"){
  df_new <- read.csv(file.path(args[13],"covariate_dfs", paste0("ch_master_",args[2],".csv")))
  
} else {
  dat <- read.csv(file.path(args[13],"covariate_dfs", paste0("df_",args[2],".csv")))
  var_names <- c("total_trials_0", "total_trials_25", "total_trials_50", "total_trials_75", 
                 "total_vch_trials_0", "total_vch_trials_25", "total_vch_trials_50", "total_vch_trials_75")
  
  print("dropping total_trials from list...")
  cleaned_column_names <- setdiff(var_names, args[5])
  
  print("now drop all the columns in the list from the dataframe... ")
  df_new <- dat %>% select(-all_of(cleaned_column_names))
  
  print("if we got here we did it")
}


brms_master <- function (settings, dataframe, dv=NA, yes_trials=NA, total_trials=NA, iter=4000, sp_and_covs,xlabel, ylabel,covs,spvar,moderator,factororno) {
  

  
  
  # If we have a moderator that's a factor, keep it as a factor in the dataframe
  if (factororno == "factor") {
    print("She's a FACTOR!")
    dataframe[[moderator]] <- as.factor(dataframe[[moderator]])}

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
  posterior_draws_dir <- file.path("results", "posterior_draws") # <-- new directory


  # Create directories if they do not exist
  dir.create(file.path(moderator, settings, covs, fit_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(moderator, settings, covs, convergence_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(moderator, settings, covs, pp_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(moderator, settings, covs, vis_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(moderator, settings, covs, summary_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(moderator, settings, covs, posterior_draws_dir), recursive = TRUE, showWarnings = FALSE)

  print("saving posterior draws dataframe...")
  draws <- as_draws_df(fit1)
  write_csv(draws, file.path(moderator, settings, covs, posterior_draws_dir, paste0(dv, "_draws.csv")))

  print("saving the fit...")
  save(fit1, file = file.path(moderator, settings, covs, fit_dir, paste0(dv,"_fit.RData")))

  print("nabbing summary...")
  summarized <- summary(fit1)
  
  
  ### Check for chain convergence!
  print("running convergence test...")
  convergence_test <- plot(fit1, variable = spvar, regex = TRUE)[[1]]
  
  #Save the convergence test visual
  ggsave(file.path(moderator, settings, covs, convergence_dir, paste0(dv,"_convergence_plot.png")), convergence_test, width = 10, height = 8, dpi = 800)
  
  # # calculate rhat, check if any are unstisfactory, and save them. 
  print("checking rhat...")
  rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])
  
  if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
    print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
    
  }
  
  save(rhat_combined, file = file.path(moderator, settings, covs, convergence_dir, paste0(dv,"_rhat_combined.RData")))
  
  ### Do a posteiror predictive check!
  print("aaaand PP check...")
  posterior_predictive_check <- pp_check(fit1)
  ggsave(file.path(moderator, settings, covs, pp_dir, paste0(dv,"_posterior_check_plot.png")), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)
  
  
  ### Plot the actual effect -- 
  
  # ugh I'm lazy so only plot if it's something that we know will work
  if (settings!="lognormal_hierarchial" & settings!="gaussian_hierarchial" & settings != 'lognormal_norm' & settings!= 'ordinal'){
    print("Now we're plotting!")
    
          g <- plot(conditional_effects(fit1),ask=F)
          g <- g[[spvar]]
          
          
          #Need to calculate detection probability and/or convert string into column vector for graph
          
          if (settings == 'binomial_hierarchial' | settings == 'binomial_norm'){
            dataframe$detection_prob <- (dataframe[[yes_trials]]/dataframe[[total_trials]])
            
          } else if (settings == 'gaussian_hierarchial' | settings == 'gaussian_norm' | settings == 'lognormal_norm'){
            print(paste0("Settings are ",settings," and dv is ",dv," so we assign the column to detection_prob"))
            dataframe$detection_prob <- dataframe[[dv]]
            
          }
          
          dataframe$this_spvar <- dataframe[[spvar]]
          
          g <- g + 
            geom_point(data = dataframe, aes(x = this_spvar, y = detection_prob), 
                       color = "red", size = 2,inherit.aes = FALSE) +
            labs(x = xlabel, y = ylabel)
          
          
          
          ggsave(file.path(moderator, settings, covs, vis_dir, paste0(dv,'_plot.png')), plot = g, width = 8, height = 6, units = "in", dpi = 600)
          
          
          }
  
  ##### Last step: save basic results and a summary df and record whether it was "significant"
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
  
  result_df <- left_join(result_df, results, by = "var")



  # --------------------------
  # Conditional effects of moderator
  # --------------------------
  
  if (moderator!="NA") {
    
    message("Moderator specified: ", moderator, " | Factor flag: ", factororno)
    
    # helper function to safely get interaction draws
    get_interaction_draws <- function(spvar, moderator, draws, factororno, dataframe) {
      # For factors, we need to account for the factor levels in the coefficient names
      if (factororno == "factor") {
        levels_mod <- levels(dataframe[[moderator]])
        # Try to find interaction with any factor level
        cand_names <- c()
        for (lev in levels_mod) {
          cand_names <- c(cand_names,
                         paste0("b_", spvar, ":", moderator, lev),
                         paste0("b_", moderator, lev, ":", spvar))
        }
      } else {
        # For continuous moderators, use the original logic
        cand_names <- c(
          paste0("b_", spvar, ":", moderator),
          paste0("b_", moderator, ":", spvar)
        )
      }
      
      found <- cand_names[cand_names %in% names(draws)]
      if (length(found) == 0) {
        message("⚠️ No interaction term found between ", spvar, " and ", moderator, ". Using main effect only.")
        message("Available coefficients: ", paste(names(draws)[grepl("^b_", names(draws))], collapse = ", "))
        return(rep(0, nrow(draws)))
      } else if (length(found) > 1) {
        message("⚠️ Multiple naming conventions found: ", paste(found, collapse = ", "),
                ". Using the first: ", found[1])
      }
      message("✅ Found interaction term: ", found[1])
      return(draws[[found[1]]])
    }
    
    # Always grab main effect draws for spvar
    coef_main <- paste0("b_", spvar)
    if (!(coef_main %in% names(draws))) {
      stop("❌ Could not find main effect coefficient for spvar: ", coef_main)
    }
    main_draws <- draws[[coef_main]]
    
    if (factororno == "factor") {
      levels_mod <- levels(dataframe[[moderator]])
      message("Factor levels detected for moderator ", moderator, ": ",
              paste(levels_mod, collapse = ", "))
      
      cond_results <- map_df(seq_along(levels_mod), function(i) {
        lev <- levels_mod[i]
        # For factors, brms creates interaction terms for each level (except reference level)
        # The reference level (usually the first) doesn't get an interaction term
        if (i == 1) {
          # Reference level - just main effect
          slope_draws <- main_draws
        } else {
          # Other levels - main effect + interaction with this level
          coef_int_name <- paste0("b_", spvar, ":", moderator, lev)
          if (coef_int_name %in% names(draws)) {
            slope_draws <- main_draws + draws[[coef_int_name]]
          } else {
            # Try alternative naming convention
            coef_int_name_alt <- paste0("b_", moderator, lev, ":", spvar)
            if (coef_int_name_alt %in% names(draws)) {
              slope_draws <- main_draws + draws[[coef_int_name_alt]]
            } else {
              message("⚠️ No interaction term found for level ", lev, ". Using main effect only.")
              slope_draws <- main_draws
            }
          }
        }
        
        data.frame(
          var = paste0(spvar, "_", moderator, "_level_", i-1),
          prob_below_0 = mean(slope_draws < 0),
          prob_above_0 = mean(slope_draws > 0)
        )
      })
      
    } else {
      quints <- quantile(dataframe[[moderator]], probs = seq(0, 1, length.out = 5), na.rm = TRUE)
      message("Numeric moderator quintiles (", moderator, "): ",
              paste(round(quints, 3), collapse = ", "))
      
      int_draws <- get_interaction_draws(spvar, moderator, draws, factororno, dataframe)
      
      cond_results <- map_df(seq_along(quints), function(i) {
        qval <- quints[i]
        slope_draws <- main_draws + int_draws * qval
        
        data.frame(
          var = paste0(spvar, "_", moderator, "_level_", i-1),
          prob_below_0 = mean(slope_draws < 0),
          prob_above_0 = mean(slope_draws > 0)
        )
      })
    }
    
    # Function for merging dfs so that we reduce risk of getting an error here
    safe_bind_rows <- function(df1, df2) {
      all_cols <- union(names(df1), names(df2))
      print("mutating!")
      df1 <- df1 %>% mutate(across(setdiff(all_cols, names(.)), ~ NA))
      df2 <- df2 %>% mutate(across(setdiff(all_cols, names(.)), ~ NA))
      print("Lets bind some rows!!!!")
      bind_rows(df1, df2)[, all_cols]
    }
    
    # Merge into results tibble
    print("Using safe_bind_rows!")
    results <- safe_bind_rows(results, cond_results)
  }
  
  # Merge with result_df
  # Add debugging before the left_join()
  print("=== DEBUGGING JOIN ===")
  print("result_df$var:")
  print(result_df$var)
  print("results$var:")
  print(results$var)
  print("Conditional results that should be added:")
  print(cond_results$var)

  # Merge with result_df - simpler approach
  result_df <- result_df %>%
    right_join(results, by = "var") %>%
    # Fill in the metadata columns for the conditional effects rows
    mutate(
      model = coalesce(model, settings),
      covariates = coalesce(covariates, covs),
      N = coalesce(N, first(N[!is.na(N)])),
      num_divergents = coalesce(num_divergents, first(num_divergents[!is.na(num_divergents)]))
    )

  # # Use right_join to keep all rows from results, or bind_rows approach
  # result_df <- results %>%
  #   left_join(result_df, by = "var") %>%
  #   # Fill in the metadata columns for the conditional effects rows
  #   mutate(
  #     model = coalesce(model, settings),
  #     covariates = coalesce(covariates, covs),
  #     N = coalesce(N, first(N[!is.na(N)])),
  #     num_divergents = coalesce(num_divergents, first(num_divergents[!is.na(num_divergents)]))
  #   )
  # # # Merge with result_df
  # # result_df <- left_join(result_df, results, by = "var")
  

  # # Clean up any duplicate probability columns if they exist
  # if ("prob_below_0.x" %in% names(result_df)) {
  #   result_df <- result_df %>%
  #     mutate(
  #       prob_below_0 = coalesce(prob_below_0.x, prob_below_0.y, prob_below_0),
  #       prob_above_0 = coalesce(prob_above_0.x, prob_above_0.y, prob_above_0)
  #     ) %>%
  #     select(-contains(".x"), -contains(".y"))
  # }
  
  ##### Almost done!!! Lets calculate some overall model comparison metrics:
  print("OK lets calculate model comparison metrics... ")
  if (settings!="lognormal_hierarchial" & settings!="gaussian_hierarchial" & settings!= 'ordinal'){
                  waic_result1 <- waic(fit1)
                  loo_result1 <- loo(fit1)
                  
                  # Try k-fold CV, but catch factor level errors
                  kfold_result1 <- tryCatch({
                    # First try with fewer folds to reduce chance of missing factor levels
                    kfold(fit1, K = 5)
                  }, error = function(e) {
                    message("5-fold CV failed, trying with 3 folds: ", e$message)
                    tryCatch({
                      kfold(fit1, K = 3)
                    }, error = function(e2) {
                      message("K-fold CV failed entirely (likely due to factor level issues): ", e2$message)
                      message("Skipping k-fold CV for this model.")
                      NULL
                    })
                  })
              
              
                # Assign estimates and SEs for WAIC
                result_df$elpd_waic <- waic_result1$estimates["elpd_waic", "Estimate"]
                result_df$elpd_waic_se <- waic_result1$estimates["elpd_waic", "SE"]
                result_df$p_waic <- waic_result1$estimates["p_waic", "Estimate"]
                result_df$p_waic_se <- waic_result1$estimates["p_waic", "SE"]
                result_df$waic <- waic_result1$estimates["waic", "Estimate"]
                result_df$waic_se <- waic_result1$estimates["waic", "SE"]
              
                # Assign estimates and SEs for LOO
                result_df$elpd_loo <- loo_result1$estimates["elpd_loo", "Estimate"]
                result_df$elpd_loo_se <- loo_result1$estimates["elpd_loo", "SE"]
                result_df$p_loo <- loo_result1$estimates["p_loo", "Estimate"]
                result_df$p_loo_se <- loo_result1$estimates["p_loo", "SE"]
                result_df$looic <- loo_result1$estimates["looic", "Estimate"]
                result_df$looic_se <- loo_result1$estimates["looic", "SE"]
              
                # Assign estimates and SEs for k-fold CV
                if (!is.null(kfold_result1)) {
                  result_df$elpd_kfold <- kfold_result1$estimates["elpd_kfold", "Estimate"]
                  result_df$elpd_kfold_se <- kfold_result1$estimates["elpd_kfold", "SE"]
                  result_df$kfoldic <- kfold_result1$estimates["kfoldic", "Estimate"]
                  result_df$kfoldic_se <- kfold_result1$estimates["kfoldic", "SE"]
                } else {
                  # Set to NA if k-fold failed
                  result_df$elpd_kfold <- NA
                  result_df$elpd_kfold_se <- NA
                  result_df$kfoldic <- NA
                  result_df$kfoldic_se <- NA
                }
                  }
  print("here comes your results!")
    
  write.csv(result_df, file.path(moderator, settings, covs, summary_dir, paste0(dv,'.csv')), row.names = FALSE)
  
  

  return(result_df)
}
########################################################################################################################################################################################################################################################################
########################################################################################
########################################################################################
####### Now call the function, taking the arguments left in the terminal!
########################################################################################
########################################################################################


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
             spvar=args[11],
            moderator=args[13],
            factororno=args[14]
            )

print("FINISHED")
print(args[3])
print(args[2])
print(args[1])


