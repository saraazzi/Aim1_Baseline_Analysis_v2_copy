### Load Libraries & set working directory, 
setwd('/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/r_scripts/experimenting')
library(tidyverse)
library(brms)
library(glue)
library(zoo)
library(bayesplot)
library(rstan)
library(DHARMa)
library(DHARMa.helpers) # to install need to install.packages("remotes") and then remotes::install_github("Pakillo/DHARMa.helpers")
# #get it to stop asking to show the next plot GD it
# options(device.ask.default = FALSE)
library(bayestestR)
library(mediation)

### set BMRS constants
seed = 5124
warmup = 1000
chains = 4


############################################################################################################################################################################################################################
### BRMS Master Function
############################################################################################################################################################################################################################
brms_master <- function (settings, dataframe, dv=NA, iter=4000, sp_and_covs, covs, spvar) {
  
  #Define the formula string, family, and link function based on settings in function call
  if (settings == "lognormal_hierarchial"){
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
  }  else if (settings == "hurdle_ordinal"){
    print("oooh lets run w special ordinal fam!")
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = hurdle_cumulative()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    # Convert to ordered factor for ordinals family
    ordinal_levels <- min(dataframe[[dv]], na.rm=TRUE):max(dataframe[[dv]], na.rm=TRUE)
    dataframe[[dv]] <- factor(dataframe[[dv]], levels=ordinal_levels, ordered=TRUE)    
  }else if (settings == "gaussian_norm"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "gaussian_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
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
  } else if (settings == "zero_negbinomial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = zero_inflated_negbinomial()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  } else if (settings == "beta"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = Beta()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    dataframe[[dv]] <- dataframe[[dv]]/5
  } else if (settings == "hurdle_negbinomial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = hurdle_negbinomial()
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
  
  # Define relative paths - NOW USING SPVAR INSTEAD OF SETTINGS
  fit_dir <- file.path("results", "fits")
  convergence_dir <- file.path("convergence_tests")
  pp_dir <- file.path("pp_checks")
  vis_dir <- file.path("results", "visualizations")
  summary_dir <- file.path("results", "summary_dfs")
  posterior_draws_dir <- file.path("results", "posterior_draws") 
  diagnostic_dir <- file.path("results", "diagnostics")
  
  # Create directories if they do not exist - NOW USING SPVAR/COVS
  dir.create(file.path(spvar, covs, fit_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(spvar, covs, convergence_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(spvar, covs, pp_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(spvar, covs, vis_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(spvar, covs, summary_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(spvar, covs, posterior_draws_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(spvar, covs, diagnostic_dir), recursive = TRUE, showWarnings = FALSE)
  
  print("saving posterior draws dataframe...")
  draws <- as_draws_df(fit1)
  write_csv(draws, file.path(spvar, covs, posterior_draws_dir, paste0(dv, "_draws.csv")))
  
  print("saving the fit...")
  save(fit1, file = file.path(spvar, covs, fit_dir, paste0(dv,"_fit.RData")))
  
  print("nabbing summary...")
  summarized <- summary(fit1)
  
  ### Check for chain convergence!
  print("running convergence test...")
  convergence_test <- plot(fit1, variable = spvar, regex = TRUE)[[1]]
  
  #Save the convergence test visual
  ggsave(file.path(spvar, covs, convergence_dir, paste0(dv,"_convergence_plot.png")), convergence_test, width = 10, height = 8, dpi = 800)
  
  # calculate rhat, check if any are unsatisfactory, and save them. 
  print("checking rhat...")
  rhat_combined <- c(summarized$fixed[, "Rhat"], summarized$random$record_id[, "Rhat"])
  
  if (length(rhat_combined[abs(1 - rhat_combined) > 0.1]) > 0){
    print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
  }
  
  save(rhat_combined, file = file.path(spvar, covs, convergence_dir, paste0(dv,"_rhat_combined.RData")))
  
  ### Do a posterior predictive check!
  print("aaaand PP check...")
  posterior_predictive_check <- pp_check(fit1)
  ggsave(file.path(spvar, covs, pp_dir, paste0(dv,"_posterior_check_plot.png")), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)
  
  print("Lets save the x and y residuals plots too...")
  print("x residuals...")
  x_residuals_plot <- pp_check(fit1, type = "error_scatter_avg_vs_x", size = 1.1, x = spvar)
  ggsave(file.path(spvar, covs, diagnostic_dir, paste0(dv,"_error_scatter_vs_x.png")), plot = x_residuals_plot, width = 10, height = 8, dpi = 800)
  
  print("y residuals...")
  y_residuals_plot <- pp_check(fit1, type = "error_scatter_avg", size = 1.1)
  ggsave(file.path(spvar, covs, diagnostic_dir, paste0(dv,"_error_scatter_vs_y.png")), plot = y_residuals_plot, width = 10, height = 8, dpi = 800)
  
  ### Plot the actual effect
  print("making an mcmc_plot!")
  interval_plot <- mcmc_plot(fit1)
  
  # Save it to the plotting path
  ggsave(file.path(spvar, covs, vis_dir, paste0(dv,'_plot.png')), plot = interval_plot, width = 8, height = 6, units = "in", dpi = 600)
  
  ##### Second to last step: save basic results and a summary df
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
      prob_below_0 = mean(samples < 0),
      prob_above_0 = mean(samples > 0)
    )
  })
  
  # Merge with result_df
  result_df <- left_join(result_df, results, by = "var")
  
  # Save results
  print("here comes your results!")
  write.csv(result_df, file.path(spvar, covs, summary_dir, paste0(dv,'.csv')), row.names = FALSE)
  
  ##### Almost done!!! Lets calculate some overall model comparison metrics and diagnostics:
  print("OK lets calculate model comparison metrics and diagnostics... ")
  
  # Initialize diagnostics list
  diagnostics_list <- list()
  diagnostics_list$dv <- dv
  diagnostics_list$model <- settings
  diagnostics_list$covariates <- covs
  diagnostics_list$N <- nobs(fit1)
  diagnostics_list$spvar <- spvar
  
  # Create DHARMa residuals object once (we'll use it for multiple tests)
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
      png(file.path(spvar, covs, diagnostic_dir, paste0(dv,"_heteroscedasticity_check.png")), 
          width = 10, height = 8, units = "in", res = 800)
      hetero_test <- testQuantiles(sim_residuals, fit1$data[[spvar]])
      dev.off()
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
    
    # Check if the test actually ran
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
    # Extract posterior draws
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
  
  # Check linearity assumption using marginal model plot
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
                             se = FALSE, size = 0.5, col = "green", method = smooth_method) + 
          geom_smooth(aes(y = lwr_pi), data = df_plot, linetype = "longdash", 
                      se = FALSE, size = 0.5, col = "green", method = smooth_method)
      }
      p
    }
    
    # Create the marginal model plot using spvar as predictor
    linearity_plot <- mmp_brm(fit1, x = spvar, size = 0.8, jitter = FALSE)
    
    # Save the plot
    ggsave(file.path(spvar, covs, diagnostic_dir, paste0(dv,"_linearity_check.png")), 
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
      # Create and save comprehensive DHARMa diagnostic plot
      png(file.path(spvar, covs, diagnostic_dir, paste0(dv,"_dharma_diagnostics.png")), 
          width = 10, height = 8, units = "in", res = 800)
      residuals_results <- testResiduals(sim_residuals)
      dev.off()
      
      # Store test results
      diagnostics_list$dharma_uniformity_pval <- residuals_results$uniformity$p.value
      diagnostics_list$dharma_dispersion_pval <- residuals_results$dispersion$p.value
      diagnostics_list$dharma_outlier_pval <- residuals_results$outliers$p.value
      
      # KS test (Kolmogorov-Smirnov) - extract from uniformity test
      diagnostics_list$ks_test_pval <- residuals_results$uniformity$p.value
      diagnostics_list$ks_test_statistic <- residuals_results$uniformity$statistic
      
      print(paste0("DHARMa uniformity test p-value: ", round(residuals_results$uniformity$p.value, 3)))
      print(paste0("DHARMa dispersion test p-value: ", round(residuals_results$dispersion$p.value, 3)))
      print(paste0("KS test p-value: ", round(residuals_results$uniformity$p.value, 3)))
      
      if (residuals_results$uniformity$p.value < 0.05) {
        print("WARNING: Residuals deviate from expected distribution (uniformity test p < 0.05)!")
      }
      if (residuals_results$dispersion$p.value < 0.05) {
        print("WARNING: Potential over/under-dispersion detected (p < 0.05)!")
      }
      
    }, error = function(e) {
      print(paste0("DHARMa diagnostics failed: ", e$message))
      diagnostics_list$dharma_uniformity_pval <- NA
      diagnostics_list$dharma_dispersion_pval <- NA
      diagnostics_list$dharma_outlier_pval <- NA
      diagnostics_list$ks_test_pval <- NA
      diagnostics_list$ks_test_statistic <- NA
    })
  } else {
    diagnostics_list$dharma_uniformity_pval <- NA
    diagnostics_list$dharma_dispersion_pval <- NA
    diagnostics_list$dharma_outlier_pval <- NA
    diagnostics_list$ks_test_pval <- NA
    diagnostics_list$ks_test_statistic <- NA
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
              file = file.path(spvar, covs, diagnostic_dir, paste0(dv,"_pareto_k_values.csv")), 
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
  
  # Skip k-fold for now
  print("Skipping k-fold cross-validation...")
  
  # Create diagnostics dataframe from whatever succeeded
  print("Creating diagnostics dataframe...")
  diagnostics_df <- as.data.frame(diagnostics_list, stringsAsFactors = FALSE)
  
  # Save diagnostics separately
  write.csv(diagnostics_df, 
            file = file.path(spvar, covs, diagnostic_dir, paste0(dv,'_diagnostics.csv')), 
            row.names = FALSE)
  print(paste0("Diagnostics saved for ", dv))
  print(paste0("Diagnostics columns: ", paste(names(diagnostics_df), collapse = ", ")))
  
  return(fit1)
}

############################################################################################################################################################################################################################
### CAPS Vision as moderator? 
############################################################################################################################################################################################################################

df <- read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/mediation_analyses/vch_nu_normalized/covariate_dfs/df_life_stripped.csv")

df$caps_vision_scaled <- (df$caps_vision - mean(df$caps_vision, na.rm = TRUE)) / (2 * sd(df$caps_vision, na.rm = TRUE))

fit_caps_vis <- brms_master(settings="beta", 
                            dataframe=df, 
                            dv='vch_nu', 
                            iter=4000, 
                            sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic:caps_vision_scaled + psycheduse_life_nomic", 
                            covs="caps_vision_moderator", 
                            spvar="psycheduse_life_nomic")

############################################################################################################################################################################################################################
### CAPS Vision as a "spline by" term?
############################################################################################################################################################################################################################

newformula = "race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + s(psycheduse_life_nomic,by=caps_vision_scaled,k=5)"

fit_caps_vis_spline <- brms_master(settings="student_t", 
                            dataframe=df, 
                            dv='vch_nu_log', 
                            iter=4000, 
                            sp_and_covs=newformula, 
                            covs="caps_vision_spline", 
                            spvar="psycheduse_life_nomic")

g <- plot(conditional_effects(fit_caps_vis_spline),ask=F)


############################################################################################################################################################################################################################
### CAPS Vision as moderator of VCH RATE effect??? 
############################################################################################################################################################################################################################

df <- read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/mediation_analyses/vch_nu_normalized/covariate_dfs/df_life_stripped.csv")

df$caps_vision_scaled <- (df$caps_vision - mean(df$caps_vision, na.rm = TRUE)) / (2 * sd(df$caps_vision, na.rm = TRUE))

fit_caps_vis_vchrate <- brms_master(settings="zero_inflated_beta", 
                            dataframe=df, 
                            dv='vch_bl_yes_0', 
                            iter=4000, 
                            sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic:caps_vision_scaled + psycheduse_life_nomic", 
                            covs="caps_vision_moderator_vchrate", 
                            spvar="psycheduse_life_nomic")

g <- plot(conditional_effects(fit_caps_vis_vchrate),ask=F)

# ############################################################################################################################################################################################################################
# ### Should we be fitting vch nu with zero inflated beta? 
# ############################################################################################################################################################################################################################
# 
# df <- read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/mediation_analyses/vch_nu_normalized/covariate_dfs/df_life_stripped.csv")
# 
# # Need to divide by 3 so that all responses are less than 1
# df$vch_nu_betafied <- df$vch_nu/3
# 
# fit_zero_inflated_beta <- brms_master(settings="zero_inflated_beta", 
#                             dataframe=df, 
#                             dv='vch_nu_betafied', 
#                             iter=4000, 
#                             sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic", #psycheduse_life_nomic:caps_vision_scaled +
#                             covs="zero_inflated_beta", 
#                             spvar="psycheduse_life_nomic")
# 
# summary(fit_zero_inflated_beta)
# 
# loo_zero_log <- loo(fit_zero_inflated_beta)
# 
# g_zerolog <- plot(conditional_effects(fit_zero_inflated_beta),ask=F)

############################################################################################################################################################################################################################
### Or just a beta? (YES definitely this one.)
############################################################################################################################################################################################################################

fit_beta <- brms_master(settings="beta", 
                                      dataframe=df, 
                                      dv='vch_nu_betafied', 
                                      iter=4000, 
                                      sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic", #psycheduse_life_nomic:caps_vision_scaled +
                                      covs="beta", 
                                      spvar="psycheduse_life_nomic")

summary(fit_beta)

loo_beta <- loo(fit_beta)

g_beta <- plot(conditional_effects(fit_beta),ask=F)

############################################################################################################################################################################################################################
### Just realized hurdle models are a thing... should we use that for baggot_total_yn??? # Looks to be reasonably good
############################################################################################################################################################################################################################

fit_hurdle <- brms_master(settings="hurdle_negbinomial", 
                        dataframe=df, 
                        dv='baggot_total', 
                        iter=4000, 
                        sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic", #psycheduse_life_nomic:caps_vision_scaled +
                        covs="baggot_hurdle_negbinomial", 
                        spvar="psycheduse_life_nomic")

summary(fit_hurdle)

loo_beta <- loo(fit_hurdle)

g_beta <- plot(conditional_effects(fit_hurdle),ask=F)

# ############################################################################################################################################################################################################################
# ### Does this hurdle model help us with vch_nu and negbinomial? 
# ############################################################################################################################################################################################################################
# 
# fit_hurdle_vch <- brms_master(settings="hurdle_negbinomial", 
#                           dataframe=df, 
#                           dv='baggot_total', 
#                           iter=4000, 
#                           sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + vch_nu_normalized", #psycheduse_life_nomic:caps_vision_scaled +
#                           covs="baggot_hurdle_vch", 
#                           spvar="vch_nu_normalized")
# 
# summary(fit_hurdle_vch)
# 
# loo_vch_hurdle <- loo(fit_hurdle_vch)
# 
# g_vch_hurdle <- plot(conditional_effects(fit_hurdle_vch),ask=F)

############################################################################################################################################################################################################################
### Does VCH Nu predict lshs? Answer is yes. 
############################################################################################################################################################################################################################
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_life_stripped.csv")

fit_lshs_vch <- brms_master(settings="student_t", 
                              dataframe=df, 
                              dv='lshs_total', 
                              iter=4000, 
                              sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + vch_nu_normalized", #psycheduse_life_nomic:caps_vision_scaled +
                              covs="life_stripped", 
                              spvar="vch_nu_normalized")

summary(fit_lshs_vch)

loo_vch_lshs <- loo(fit_lshs_vch)

g_vch_lshs <- plot(conditional_effects(fit_lshs_vch),ask=F)

### Hmmmmm try making prior 1% better by telling the model that you can't get below 0. 
sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic"

dv='lshs_total'

fitlshswprior <- brm(bf(as.formula(paste0(dv," ~ ",sp_and_covs))),
                     data= df,
                    family = student(),
                    chains=4,
                    cores=4,
                    warmup=2000,
                    iter=6000,
                    seed=seed,
                    prior = prior(student_t(3, 0, 8), class = "b", lb = 0) # default SD is 10 so 8 shifts a leetle to recognize that mean is p close to 0
                    )
pp_check(fitlshswprior)

# Looks better -- lets try tightening the prior cuz we still are going over
fitlshs_new <- update(fitlshswprior,prior=prior(student_t(3, 0, 4), class = "b", lb = 0))
pp_check(fitlshs_new)

loo_compare(loo(fitlshs_new),loo(fitlshswprior)) # yeah confirms that this is better

# TIGHTEN MORE
fitlshs_new_new <- update(fitlshswprior,prior=prior(student_t(3, 0, 2), class = "b", lb = 0))
pp_check(fitlshs_new_new)

loo_compare(loo(fitlshs_new),loo(fitlshswprior),loo(fitlshs_new_new)) # wow that's way better


############################################################################################################################################################################################################################
### Mmmmmkay back to this annoying de-linearization business. Recency x Exposure moderation. 
############################################################################################################################################################################################################################

df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_life_stripped_recency.csv")

fit_life_recency <- brms_master(settings="beta", 
                            dataframe=df, 
                            dv='vch_nu', 
                            iter=4000, 
                            sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic*psych_dayslastuse_nomicro", 
                            covs="recency_moderated", 
                            spvar="psycheduse_life_nomic")


summary(fit_life_recency)

loo_mod_recency <- loo(fit_life_recency)

g_mod_recency <- plot(conditional_effects(fit_life_recency),ask=F)


############################################################################################################################################################################################################################
### Does VCH threshold moderate the effects? 
############################################################################################################################################################################################################################

fit_threshold_mod <- brms_master(settings="ordinal", 
                             dataframe=df, 
                             dv='caps_vision', 
                             iter=4000, 
                             sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic:vch_threshold + psycheduse_life_nomic", 
                             covs="threshold_moderation", 
                             spvar="psycheduse_life_nomic")


summary(fit_threshold_mod)

loo_thresholdmod <- loo(fit_threshold_mod)

g_mod_thresholdmod <- plot(conditional_effects(fit_threshold_mod),ask=F)

############################################################################################################################################################################################################################
### wait is vch threshold like a ridiculously strong predictor of visual abnormalities?
############################################################################################################################################################################################################################

fit_thresholdonly <- brms_master(settings="ordinal", 
                             dataframe=df, 
                             dv='caps_vision', 
                             iter=6000, 
                             sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + vch_threshold", 
                             covs="threshold_solo_ordinal", 
                             spvar="vch_threshold")


summary(fit_thresholdonly)

loo_thresholdonly <- loo(fit_thresholdonly)

g_mod_thresholdonly <- plot(conditional_effects(fit_thresholdonly,categorical=TRUE),ask=F)


#Can we get Dharma standardized residuals?>
# 1. Extract predictions and response used by brms
predictions <- posterior_predict(fit_thresholdonly)
obs_full <- fit_thresholdonly$data$caps_vision

# 2. Keep only the non-missing responses
keep <- !is.na(obs_full)
obs <- as.numeric(as.character(obs_full[keep]))   # convert ordered factor to numeric
predictions <- predictions[, keep, drop = FALSE]  # keep same observations

# 3. Check everything lines up
dim(predictions)   # e.g. 20000 x 149
length(obs)        # should be 149

# 4. Now run DHARMa
library(DHARMa)
sim_res <- createDHARMa(
  simulatedResponse = t(predictions),
  observedResponse  = obs,
  integerResponse   = TRUE
)

# 5. Run tests
plot(sim_res)
testUniformity(sim_res)
testDispersion(sim_res)
testOutliers(sim_res)

pp_check(fit_thresholdonly)

pp_check(fit_thresholdonly,type="error_scatter_avg")
pp_check(fit_thresholdonly, type = "error_scatter_avg_vs_x", size = 1.1, x = "vch_threshold", resp = "caps_vision")



############################################################################################################################################################################################################################
### No diagnostics for ordinal... Dispersion, Uniformity, and Heteroscedasticity all looking quite bad with negbinomial...
############################################################################################################################################################################################################################

fit_thresholdonly_binom <- brms_master(settings="zero_negbinomial", 
                                 dataframe=df, 
                                 dv='caps_vision', 
                                 iter=6000, 
                                 sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + vch_threshold", 
                                 covs="threshold_solo_negbinomial", 
                                 spvar="vch_threshold")


summary(fit_thresholdonly_binom)

loo_thresholdonlybinom <- loo(fit_thresholdonly_binom)

g_mod_thresholdonlybinom <- plot(conditional_effects(fit_thresholdonly_binom),ask=F)$vch_threshold

= TRUE
)


df$vch_threshold <- (df$caps_vision - mean(df$vch_threshold, na.rm = TRUE)) / (2 * sd(df$vch_threshold, na.rm = TRUE))


############################################################################################################################################################################################################################
### Lets try the hurdle model with caps_vision? THIS IS NOT GOOD!
############################################################################################################################################################################################################################
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_life_stripped.csv")
df$vch_threshold <- (df$vch_threshold - mean(df$vch_threshold, na.rm = TRUE)) / (2 * sd(df$vch_threshold, na.rm = TRUE))


fit_thresholdonly_hurdle <- brms_master(settings="hurdle_negbinomial", 
                                 dataframe=df, 
                                 dv='caps_vision', 
                                 iter=6000, 
                                 sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + vch_threshold", 
                                 covs="threshold_solo_hurdle_negbinomial", 
                                 spvar="vch_threshold")


summary(fit_thresholdonly_hurdle)

loo_thresholdonly_hurdle <- loo(fit_thresholdonly_hurdle)

g_mod_thresholdonly <- plot(conditional_effects(fit_thresholdonly_hurdle,categorical=TRUE),ask=F)

############################################################################################################################################################################################################################
### Lets try the zero inflated poisson for caps_vision?
############################################################################################################################################################################################################################
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_life_stripped.csv")
df$vch_threshold <- (df$vch_threshold - mean(df$vch_threshold, na.rm = TRUE)) / (2 * sd(df$vch_threshold, na.rm = TRUE))


fit_thresholdonly_poisson <- brms_master(settings="zero_inflated_poisson", 
                                        dataframe=df, 
                                        dv='caps_vision', 
                                        iter=6000, 
                                        sp_and_covs="race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + vch_threshold", 
                                        covs="threshold_solo_zero_poisson", 
                                        spvar="vch_threshold")


summary(fit_thresholdonly_poisson)

loo_thresholdonly_hurdle <- loo(fit_thresholdonly_poisson)

g_mod_thresholdonly <- plot(conditional_effects(fit_thresholdonly_poisson),ask=F)


############################################################################################################################################################################################################################
### Does moderating by "motivation" improve vch_nu or vch rate effects?
############################################################################################################################################################################################################################

# Read in new DF (we will need to normalize variables that matter)
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")
df$psycheduse_life_nomic <- (df$psycheduse_life_nomic - mean(df$psycheduse_life_nomic, na.rm = TRUE)) / (2 * sd(df$psycheduse_life_nomic, na.rm = TRUE))

# Make motivation into a factor variable
df$motivation <- as.factor(df$motivation)




fit_motivation_mod <- brms_master(settings="beta", 
                                        dataframe=df, 
                                        dv='vch_nu', 
                                        iter=6000, 
                                        sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + psycheduse_life_nomic*motivation", 
                                        covs="motivation_moderation", 
                                        spvar="psycheduse_life_nomic")


summary(fit_motivation_mod)

loo_motivation_mod <- loo(fit_motivation_mod)

g_motive_mod <- plot(conditional_effects(fit_motivation_mod),ask=F)

############################################################################################################################################################################################################################
### How does our new SP primary component fare against vch rate/nu? 
############################################################################################################################################################################################################################

# Read in new DF (we will need to normalize variables that matter)
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")

# rename and normalize
df$psychedelic_primary_component <- (df$sp_primary_component - mean(df$sp_primary_component, na.rm = TRUE)) / (2 * sd(df$sp_primary_component, na.rm = TRUE))

# Make motivation into a factor variable
df$motivation <- as.factor(df$motivation)

### FIRST lets just raw dog it. 
fit_nu_pc1 <- brms_master(settings="beta", 
                                      dataframe=df, 
                                      dv='vch_nu', 
                                      iter=6000, 
                                      sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + psychedelic_primary_component + motivation", 
                                      covs="life_stripped", 
                                      spvar="psychedelic_primary_component")


summary(fit_nu_pc1)

loo_nu_pc1 <- loo(fit_nu_pc1)

g_nu_pc1 <- plot(conditional_effects(fit_nu_pc1),ask=F)

print("Probability of effects:")
p_direction( as_draws_df(fit_nu_pc1))

######## . 

# drop uh... negatives? I guess?
dftouse <- df[df$vch_bl_yes_0>0,]

fit_vchrate_pc1 <- brms_master(settings="beta", 
                          dataframe=dftouse, 
                          dv='vch_bl_yes_0', 
                          iter=6000, 
                          sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + psychedelic_primary_component + motivation", 
                          covs="life_stripped", 
                          spvar="psychedelic_primary_component")


summary(fit_vchrate_pc1)

loo_vchrate_pc1 <- loo(fit_vchrate_pc1)

g_vchrate_pc1 <- plot(conditional_effects(fit_vchrate_pc1),ask=F)

print("Probability of effects:")
p_direction( as_draws_df(fit_vchrate_pc1))

############################################################################################################################################################################################################################
### Can we do a multivariate mediation model here? (starting with neg binomial cuz it did well with plain SP use in the past)
############################################################################################################################################################################################################################

# SPs vs. threshold + caps_vision vs. SPs + threshold (mediation model
mediator_formula <- bf(vch_threshold ~ race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic,family = student_t())

dv_formula <- bf(caps_vision ~ race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic + vch_threshold,family=zero_inflated_negbinomial())


fit_threshold_mediation <- brm(mediator_formula + dv_formula + set_rescor(FALSE), 
                              data = df, 
                              iter = 10000, 
                              warmup = 4000,
                              chains = 4, 
                              cores = 4,
                              control = list(adapt_delta = 0.95, max_treedepth = 15))


summary(fit_threshold_mediation)

mediationppcheck <- pp_check(fit_threshold_mediation, resp = "caps_vision")
mediationppcheck2 <- pp_check(fit_threshold_mediation, resp = "vch_threshold")


loo_threshold_mediation <- loo(fit_threshold_mediation)

g_mod_threshold_mediation <- plot(conditional_effects(fit_threshold_mediation),ask=F)



############################################################################################################################################################################################################################
### Trying multivariate mediation model here? (neg binomial rly only kiiiiinda fits)
############################################################################################################################################################################################################################

# load the life_stripped df and normalize vch_threshold
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_life_stripped.csv")
df$vch_threshold <- (df$caps_vision - mean(df$vch_threshold, na.rm = TRUE)) / (2 * sd(df$vch_threshold, na.rm = TRUE))

dv = "caps_vision"
settings = "ordinal"
settings_mediator = "student_t"
mediator = "vch_threshold"
spvar = "psycheduse_life_nomic"
sp_and_covs = "race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic"
sp_and_covs_and_mediator = paste0(sp_and_covs, " + ", mediator)
covs = paste0(dv,"_mediation_test")

mediate_and_save <- function (settings, mediator, settings_mediator, dataframe, dv=NA, yes_trials=NA, iter=10000, sp_and_covs,sp_and_covs_and_mediator,covs,spvar) {
  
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
              warmup = 4000, 
              iter = iter, 
              chains = chains,
              cores = 4,
              control = list(adapt_delta = 0.995, max_treedepth = 15)) #default adapt_delta is 0.8 and max treedepth is 10. Max tried is 0.995 and 15
  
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
  mediator_wo_underscore = gsub("_","",mediator)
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
    # Heteroscedasticity (dispersion test)
    tryCatch({
      hetero_test <- testDispersion(sim_residuals_dv, plot = FALSE)
      diagnostics_list_dv$dharma_heteroscedasticity_pval <- hetero_test$p.value
      print(paste0("DV DHARMa heteroscedasticity p-value: ", round(hetero_test$p.value, 3)))
    }, error = function(e) {
      diagnostics_list_dv$dharma_heteroscedasticity_pval <- NA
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
  
  # Heteroscedasticity check plot for DV
  tryCatch({
    if (!is.null(sim_residuals_dv)) {
      png(file.path(mediator, covs, diagnostic_dir, paste0(dv,"_heteroscedasticity_check.png")), 
          width = 2200, height = 1700, res = 300)
      plotResiduals(sim_residuals_dv, quantreg = TRUE)
      dev.off()
    }
  }, error = function(e) {
    print(paste0("Heteroscedasticity plot failed for DV: ", e$message))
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
    
    y <- fit1$data[[mediator]]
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
      y = dat[[mediator]],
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
  
  # # Try k-fold CV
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
  # 
  # # Add k-fold to both diagnostics lists
  # diagnostics_list_dv <- c(diagnostics_list_dv, kfold_result)
  # diagnostics_list_mediator <- c(diagnostics_list_mediator, kfold_result)
  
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
  return(fit1)
}


fit_thresh_mediated <- mediate_and_save(settings=settings, 
                 mediator=mediator, 
                 settings_mediator=settings_mediator, 
                 dataframe=df, 
                 dv=dv, 
                 iter=10000, 
                 sp_and_covs=sp_and_covs,
                 sp_and_covs_and_mediator=sp_and_covs_and_mediator,
                 covs=covs,
                 spvar=spvar)

# # Also set caps_vision to be an ordinal variable so that we can use the ordinal family
# ordinal_levels <- min(df[[dv]], na.rm=TRUE):max(df[[dv]], na.rm=TRUE)
# df[[dv]] <- factor(df[[dv]], levels=ordinal_levels, ordered=TRUE)    

# # SPs vs. threshold + caps_vision vs. SPs + threshold (mediation model
# mediator_formula <- bf(vch_threshold ~ race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic,family = student())

# dv_formula <- bf(caps_vision ~ race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + psycheduse_life_nomic + vch_threshold,family=cumulative())


# fit_threshold_mediation <- brm(mediator_formula + dv_formula + set_rescor(FALSE), 
#                                data = df, 
#                                iter = 10000, 
#                                warmup = 4000,
#                                chains = 4, 
#                                cores = 4,
#                                control = list(adapt_delta = 0.95, max_treedepth = 15))


# summary(fit_threshold_mediation)
# ### Calculate the mediated effect
dv_withoutunderscore = gsub("_", "", "caps_vision")
mediator_wo_underscore = gsub("_", "", "vch_threshold")
spvar = "psycheduse_life_nomic"


posterior_draws <- as_draws_df(x=fit_thresh_mediated)
# # First, the DIRECT effect of spvar on dv is just the posterior draws for the coefficient of spvar on dv controlling for mediator aka outcome_model
directeffectname <- paste0("b_",dv_withoutunderscore,"_",spvar)
# print("Get the direct effect...")
direct_effect <- posterior_draws[[directeffectname]]
direct_effect_prob_above_0 <- mean(direct_effect>0)
direct_effect_prob_below_0 <- mean(direct_effect<0)

# # Relatedly, what's the effect of the mediator on dv?
dv_med = paste0("b_",dv_withoutunderscore,"_",mediator)
dv_med_effect <- posterior_draws[[dv_med]]
dv_med_effect_prob_above_0 <- mean(dv_med_effect>0)
dv_med_effect_prob_below_0 <- mean(dv_med_effect<0)

# Finally, the effect of SP on the mediator
mediatoreffectname <- paste0("b_",mediator_wo_underscore,"_",spvar)
# print("and now the mediator effect")
mediator_effect <- posterior_draws[[mediatoreffectname]]
mediator_effect_prob_above_0 <- mean(mediator_effect>0)
mediator_effect_prob_below_0 <- mean(mediator_effect<0)

# # Finally, the INDIRECT effect of spvar on dv through mediator is the product of:
# # 1) the effect of spvar on mediator (from mediator_model)
# # 2) the effect of mediator on dv (from outcome_model)
# print("Multiply to get indirect effect!")
indirect_effect <- dv_med_effect * mediator_effect
indirect_effect_prob_above_0 <- mean(indirect_effect>0)
indirect_effect_prob_below_0 <- mean(indirect_effect<0)

# mediationppcheck <- pp_check(fit_threshold_mediation, resp = dv_withoutunderscore)
# mediationppcheck2 <- pp_check(fit_threshold_mediation, resp = mediator_wo_underscore)


# loo_threshold_mediation <- loo(fit_threshold_mediation)

# g_mod_threshold_mediation <- plot(conditional_effects(fit_threshold_mediation),ask=F)



# #### Fit a model for al realq uick
# cannabisdf <- read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Cannabis_Paper/Data/final/df_full_cope_postqc.csv")
# 
# 
# cannabisfit <- brm(bf(auditory_percent_yes_0 ~ mo(ausdusc)),
#                    data=cannabisdf,
#                   family=zero_inflated_beta(),
#                   seed=124,
#                   warmup=2000,
#                   iter=6000,
#                   chains=4,
#                   cores=4,
#                   control = list(adapt_delta = 0.9, max_treedepth = 12)) 
# 
# pp_check(cannabisfit)
# 
# summary(cannabisfit)
# 
# 
# 
# # load the life_stripped df and normalize vch_threshold
# df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_covariateslife.csv")
# 
# 
# sp_and_covs = bf(as.formula("vch_bl_yes_0 ~ race_v2 + raven_total + motivation_2.0 + motivation_3.0 + age_v2 + highest_education_3level_final + sex_v2 + motivation_4.0 + ses_employ_3level + mj_6month"))
# 
# better_cb_fit <- brm(sp_and_covs,
#                    data=df,
#                    family=zero_inflated_beta(),
#                    seed=124,
#                    warmup=2000,
#                    iter=6000,
#                    chains=4,
#                    cores=4,
#                    control = list(adapt_delta = 0.9, max_treedepth = 12)) 


