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

.libPaths(c("~/R/4.2", .libPaths())) # Allows R to fall back to my personal lib for dependencies mccleary doesnt have
library(performance)
library(DHARMa)
library(DHARMa.helpers) # to install need to install.packages("remotes") and then remotes::install_github("Pakillo/DHARMa.helpers")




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
  else if (settings == "beta"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = Beta()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    # Divide by 3 to keep in beta space
    dataframe[[dv]] <- dataframe[[dv]]/5
  }
  else if (settings == "zero_inflated_beta"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = zero_inflated_beta()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    # Divide by 3 to keep in beta space    }
  }
  else if (settings == "beta_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = Beta()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  else if (settings == "zero_inflated_beta_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = zero_inflated_beta()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  else if (settings == "zero_negbinomial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = zero_inflated_negbinomial()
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
  y_residuals_plot <- pp_check(fit1, type = "error_scatter_avg", size = 1.1)
  ggsave(file.path(settings, covs, diagnostic_dir, paste0(dv,"_error_scatter_vs_y.png")), plot = y_residuals_plot, width = 10, height = 8, dpi = 800)

  # ### Plot the actual effect --
  print("making and mcmc_plot!")
  interval_plot <- mcmc_plot(fit1)

  # Save it tothe plotting path
  ggsave(file.path(settings, covs, vis_dir, paste0(dv,'_plot.png')), plot = interval_plot, width = 8, height = 6, units = "in", dpi = 600)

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
  print("OK lets calculate model comparison metrics and diagnostics... ")
  
  # Initialize diagnostics list
  diagnostics_list <- list()
  diagnostics_list$dv <- dv
  diagnostics_list$model <- settings
  diagnostics_list$covariates <- covs
  diagnostics_list$N <- nobs(fit1)
  diagnostics_list$spvar <- spvar
  
  # Create DHARMa residuals object once (we'll use it for multiple tests). See https://frodriguezsanchez.net/post/using-dharma-to-check-bayesian-models-fitted-with-brms/ for 
  # using DHARMa with brms
  # DHARMa generates residuals by simulating many new datasets using the fitted model parameterss poster samples depending on your setup.
  # For each observed data point, DHARMa simulates predicted outcomes under the fitted model, then calculates the proportion of simulated outcomes that are less than or equal to the actual observed value. 
  # This proportion becomes the scaled (quantile) residual for each observation, and DHARMa summarizes these residuals to assess overall model fit and potential problems.
  print("Creating DHARMa residuals object...")
  sim_residuals <- NULL
  tryCatch({
    sim_residuals <- dh_check_brms(fit1)
    print("DHARMa residuals object created successfully")
  }, error = function(e) {
    print(paste0("Failed to create DHARMa residuals: ", e$message))
  })
  
  # Calculate heteroscedasticity using DHARMa (preferred method)
  print("Checking heteroscedasticity with DHARMa...")
  if (!is.null(sim_residuals)) {
    tryCatch({
      # Test for heteroscedasticity against fitted values
      png(file.path(settings, covs, diagnostic_dir, paste0(dv,"_heteroscedasticity_check.png")), 
                    width = 10, height = 8, units = "in", res = 800)
      hetero_test <- testQuantiles(sim_residuals, fit1$data[[spvar]])
      dev.off() # Close the PNG device
      diagnostics_list$dharma_heteroscedasticity_pval <- hetero_test$p.value
      print(paste0("DHARMa heteroscedasticity p-value: ", round(hetero_test$p.value, 3)))
      
      if (hetero_test$p.value < 0.05) {
        print("WARNING: Potential heteroscedasticity detected (p < 0.05)!")
      }
    }, error = function(e) {
      print(paste0("DHARMa heteroscedasticity test failed: ", e$message))
      diagnostics_list$dharma_heteroscedasticity_pval <- NA
    })
  } else {
    diagnostics_list$dharma_heteroscedasticity_pval <- NA
  }
  
  # Also try performance package heteroscedasticity as backup
  print("Checking heteroscedasticity with performance package...")
  tryCatch({
    scedasticity_results <- check_heteroscedasticity(fit1)
    scedasticity_str <- capture.output(print(scedasticity_results))
    scedasticity_str <- paste(scedasticity_str, collapse = " ")
    
    # Check if the test actually ran (vs. just saying it doesn't work)
    if (grepl("currently only works", scedasticity_str, ignore.case = TRUE)) {
      print("Performance heteroscedasticity test not available for this family")
      diagnostics_list$performance_heteroscedasticity_pval <- NA
    } else {
      # Extract p-value between "p = " and ")"
      p_match <- regmatches(scedasticity_str, regexpr("p = [0-9.e-]+", scedasticity_str))
      if (length(p_match) > 0) {
        p_val <- as.numeric(sub("p = ", "", p_match))
        diagnostics_list$performance_heteroscedasticity_pval <- p_val
      } else {
        diagnostics_list$performance_heteroscedasticity_pval <- NA
      }
    }
  }, error = function(e) {
    print(paste0("Performance heteroscedasticity check failed: ", e$message))
    diagnostics_list$performance_heteroscedasticity_pval <- NA
  })
  
  # Calculate error scatter vs X (spvar) correlation
  print("Calculating error scatter vs X correlation...")
  tryCatch({
    errors_x <- pp_check(fit1, type = "error_scatter_avg_vs_x", size = 1.1, x = spvar)
    errors_x_data <- errors_x$data
    
    if ("x" %in% names(errors_x_data) && "y" %in% names(errors_x_data)) {
      cor_x <- cor(errors_x_data$x, errors_x_data$y, use = "complete.obs")
      if (!is.na(cor_x) && is.finite(cor_x)) {
        diagnostics_list$error_scatter_avg_vs_x_cor <- abs(cor_x)
      } else {
        diagnostics_list$error_scatter_avg_vs_x_cor <- NA
      }
    } else {
      diagnostics_list$error_scatter_avg_vs_x_cor <- NA
    }
  }, error = function(e) {
    print(paste0("Error scatter vs X failed: ", e$message))
    diagnostics_list$error_scatter_avg_vs_x_cor <- NA
  })
  
  # Calculate error scatter vs Y correlation
  print("Calculating error scatter vs Y correlation...")
  tryCatch({
    y <- fit1$data[[dv]]
    epred <- posterior_epred(fit1, ndraws = 100)
    avg_pred <- colMeans(epred)
    avg_error <- avg_pred - y
    
    cor_y <- cor(y, avg_error, use = "complete.obs")
    if (!is.na(cor_y) && is.finite(cor_y)) {
      diagnostics_list$error_scatter_avg_vs_y_cor <- abs(cor_y)
    } else {
      diagnostics_list$error_scatter_avg_vs_y_cor <- NA
    }
  }, error = function(e) {
    print(paste0("Error scatter vs Y failed: ", e$message))
    diagnostics_list$error_scatter_avg_vs_y_cor <- NA
  })
  
  # Calculate posterior correlations with spvar
  print("Computing posterior correlations with spvar...")
  tryCatch({
    # Extract posterior draws (already done above, but included here for clarity)
    draws <- as_draws_df(fit1)
    
    # Get spvar name with b_ prefix
    spvar_name <- paste0("b_", spvar)
    
    # Get all fixed effect names
    fixed_names <- grep("^b_", names(draws), value = TRUE)
    
    if (spvar_name %in% fixed_names) {
      other_vars <- setdiff(fixed_names, spvar_name)
      
      # Track correlated variables (|r| > 0.7)
      correlated_vars <- c()
      
      for (var in other_vars) {
        # Calculate Pearson's r
        r <- cor(draws[[spvar_name]], draws[[var]], use = "complete.obs")
        
        # Track if highly correlated
        if (!is.na(r) && abs(r) > 0.7) {
          var_clean <- gsub("^b_", "", var)
          correlated_vars <- c(correlated_vars, paste0(var_clean, "(", round(r, 2), ")"))
        }
      }
      
      # Store correlated variables
      if (length(correlated_vars) > 0) {
        diagnostics_list$correlated_variables <- paste(correlated_vars, collapse = "; ")
      } else {
        diagnostics_list$correlated_variables <- ""
      }
    } else {
      diagnostics_list$correlated_variables <- NA
    }
  }, error = function(e) {
    print(paste0("Posterior correlations failed: ", e$message))
    diagnostics_list$correlated_variables <- NA
  })
  
  # Check linearity assumption using marginal model plot -- based on https://github.com/marklhc/usc-psyc621-notes/blob/master/mmp_brm.R
  print("Checking linearity assumption...")
  tryCatch({
    # Define the marginal model plot function
    mmp_brm <- function(object, x = NULL, prob = 0.95, size = 0.8, 
                        plot_pi = FALSE, jitter = FALSE, 
                        smooth_method = "auto") {
      dat <- object$data
      post_mu <- fitted(object, scale = "response")
      colnames(post_mu) <- c("mu", "mu_se", "lwr_ci", "upr_ci")
      df_plot <- cbind(dat, post_mu)
      if (is.null(x)) {
        lin_pred <- fitted(object, scale = "linear")
        df_plot$lin_pred <- lin_pred[ , 1]
        x <- "lin_pred"
      }
      x_sd <- sd(df_plot[[x]])
      p <- ggplot(aes_string(x = paste0("`", x, "`"), 
                             y = paste0("`", names(dat)[1], "`")), data = df_plot) + 
        # Add a layer of predictive intervals
        geom_ribbon(aes(ymin = predict(loess(as.formula(paste("lwr_ci ~", x)), 
                                             data = df_plot)), 
                        ymax = predict(loess(as.formula(paste("upr_ci ~", x)), 
                                             data = df_plot))), 
                    fill = "skyblue", alpha = 0.3) + 
        geom_smooth(aes(y = mu, col = "Model"), se = FALSE, 
                    method = smooth_method) + 
        geom_smooth(aes(col = "Data"), se = FALSE, linetype = "dashed", 
                    method = smooth_method) + 
        theme_minimal() +
        theme(legend.position = "bottom") + 
        scale_color_manual(values = c("red", "blue"), name = "") +
        labs(title = paste0("Marginal Model Plot: ", dv),
             subtitle = "Comparing model predictions (solid) to data smooth (dashed)")
      if (jitter) {
        p <- p + geom_jitter(size = size, width = x_sd * .1, height = .02)
      } else {
        p <- p + geom_point(size = size, alpha = 0.3)
      }
      if (plot_pi) {
        pi <- predictive_interval(object, prob = prob)
        colnames(pi) <- c("lwr_pi", "upr_pi")
        df_plot <- cbind(df_plot, pi)
        p <- p + geom_smooth(aes(y = upr_pi), data = df_plot, linetype = "longdash", 
                             se = FALSE, size = 0.5, col = "green", 
                             method = smooth_method) + 
          geom_smooth(aes(y = lwr_pi), data = df_plot, linetype = "longdash", 
                      se = FALSE, size = 0.5, col = "green", 
                      method = smooth_method)
      }
      p
    }
    
    # Create the marginal model plot using spvar as predictor
    linearity_plot <- mmp_brm(fit1, x = spvar, size = 0.8, jitter = FALSE)
    
    # Save the plot
    ggsave(file.path(settings, covs, diagnostic_dir, paste0(dv,"_linearity_check.png")), 
           plot = linearity_plot, width = 10, height = 8, dpi = 800)
    
    # Calculate correlation between model predictions and data smooth as a metric
    dat <- fit1$data
    post_mu <- fitted(fit1, scale = "response")
    df_check <- data.frame(
      x = dat[[spvar]],
      y = dat[[dv]],
      mu = post_mu[, "Estimate"]
    )
    
    # Get smooths
    model_smooth <- predict(loess(mu ~ x, data = df_check))
    data_smooth <- predict(loess(y ~ x, data = df_check))
    
    linearity_cor <- cor(model_smooth, data_smooth, use = "complete.obs")
    
    if (!is.na(linearity_cor) && is.finite(linearity_cor)) {
      diagnostics_list$linearity_check_cor <- linearity_cor
      print(paste0("Linearity check correlation: ", round(linearity_cor, 3)))
      if (linearity_cor < 0.95) {
        print("WARNING: Low correlation between model and data smooth - possible nonlinearity!")
      }
    } else {
      diagnostics_list$linearity_check_cor <- NA
    }
    
  }, error = function(e) {
    print(paste0("Linearity check failed: ", e$message))
    diagnostics_list$linearity_check_cor <- NA
  })

  # Check distributional assumption with DHARMa
  print("Checking distributional assumption with DHARMa...")
  if (!is.null(sim_residuals)) {
    tryCatch({
      # Create and save QQ plot using DHARMa's built-in function
      png(file.path(settings, covs, diagnostic_dir, paste0(dv,"_dharma_diagnostics.png")), 
          width = 10, height = 8, units = "in", res = 800)
      residuals_results <-testResiduals(sim_residuals)
      dev.off()
      
      # Store test results
      
      diagnostics_list$dharma_uniformity_pval <- residuals_results$uniformity$p.value
      diagnostics_list$dharma_dispersion_pval <- residuals_results$dispersion$p.value
      diagnostics_list$dharma_outlier_pval <- residuals_results$outliers$p.value

      print(paste0("DHARMa uniformity test p-value: ", round(residuals_results$uniformity$p.value, 3)))
      print(paste0("DHARMa dispersion test p-value: ", round(residuals_results$dispersion$p.value, 3)))
      
      if (residuals_results$uniformity$p.value < 0.05) {  # Changed from uniformity_test
        print("WARNING: Residuals deviate from expected distribution (uniformity test p < 0.05)!")
      }
      if (residuals_results$dispersion$p.value < 0.05) {  # Changed from dispersion_test
        print("WARNING: Potential over/under-dispersion detected (p < 0.05)!")
      }
      
    }, error = function(e) {
      print(paste0("DHARMa diagnostics failed: ", e$message))
      diagnostics_list$dharma_uniformity_pval <- NA
      diagnostics_list$dharma_dispersion_pval <- NA
      diagnostics_list$dharma_outlier_pval <- NA
    })
  } else {
    diagnostics_list$dharma_uniformity_pval <- NA
    diagnostics_list$dharma_dispersion_pval <- NA
    diagnostics_list$dharma_outlier_pval <- NA
  }
  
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
  
  diagnostics_list <- c(diagnostics_list, waic_result)
  
  # Try LOO
  print("Attempting LOO calculation...")
  loo_result <- tryCatch({
    loo_calc <- loo(fit1)
    
    # Save pareto k values
    print("LOO worked -- lets get the pareto-k values")
    pareto_k_values <- loo_calc$diagnostics$pareto_k
    write.csv(pareto_k_values, 
              file = file.path(settings, covs, diagnostic_dir, paste0(dv,"_pareto_k_values.csv")), 
              row.names = FALSE)
    
    # Count problematic pareto k values
    n_pareto_above_0.5 <- sum(pareto_k_values > 0.5, na.rm = TRUE)
    n_pareto_above_0.7 <- sum(pareto_k_values > 0.7, na.rm = TRUE)
    
    print(paste0("Number of Pareto k > 0.5: ", n_pareto_above_0.5))
    print(paste0("Number of Pareto k > 0.7: ", n_pareto_above_0.7))
    
    if (n_pareto_above_0.7 > 0) {
      print(paste0("WARNING: ", n_pareto_above_0.7, " observations have Pareto k > 0.7 (unreliable LOO estimates)!"))
    }
    
    list(
      elpd_loo = loo_calc$estimates["elpd_loo", "Estimate"],
      elpd_loo_se = loo_calc$estimates["elpd_loo", "SE"],
      p_loo = loo_calc$estimates["p_loo", "Estimate"],
      p_loo_se = loo_calc$estimates["p_loo", "SE"],
      looic = loo_calc$estimates["looic", "Estimate"],
      looic_se = loo_calc$estimates["looic", "SE"],
      n_pareto_k_above_0.5 = n_pareto_above_0.5,
      n_pareto_k_above_0.7 = n_pareto_above_0.7
    )
  }, error = function(e) {
    print(paste0("LOO failed: ", e$message))
    list(
      elpd_loo = NA,
      elpd_loo_se = NA,
      p_loo = NA,
      p_loo_se = NA,
      looic = NA,
      looic_se = NA,
      n_pareto_k_above_0.5 = NA,
      n_pareto_k_above_0.7 = NA
    )
  })
  
  diagnostics_list <- c(diagnostics_list, loo_result)
  
  # # Try k-fold CV
  print("Skipping k-fold cross-validation for now...")
  # print("Attempting k-fold cross-validation...")
  # kfold_result <- tryCatch({
  #   kfold_calc <- kfold(fit1, K = 10)
  #   list(
  #     elpd_kfold = kfold_calc$estimates["elpd_kfold", "Estimate"],
  #     elpd_kfold_se = kfold_calc$estimates["elpd_kfold", "SE"],
  #     kfoldic = kfold_calc$estimates["kfoldic", "Estimate"],
  #     kfoldic_se = kfold_calc$estimates["kfoldic", "SE"]
  #   )
  # }, error = function(e) {
  #   print(paste0("k-fold failed: ", e$message))
  #   list(
  #     elpd_kfold = NA,
  #     elpd_kfold_se = NA,
  #     kfoldic = NA,
  #     kfoldic_se = NA
  #   )
  # })
  
  # diagnostics_list <- c(diagnostics_list, kfold_result)
  
  # Create diagnostics dataframe from whatever succeeded
  print("Creating diagnostics dataframe...")
  diagnostics_df <- as.data.frame(diagnostics_list, stringsAsFactors = FALSE)
  
  # Save diagnostics separately
  write.csv(diagnostics_df, 
            file = file.path(settings, covs, diagnostic_dir, paste0(dv,'_diagnostics.csv')), 
            row.names = FALSE)
  print(paste0("Diagnostics saved for ", dv))
  print(paste0("Diagnostics columns: ", paste(names(diagnostics_df), collapse = ", ")))
  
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


