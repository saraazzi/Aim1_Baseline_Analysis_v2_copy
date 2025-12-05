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
### OK but is this effect imoprtant to account for when considering aaq and phq9? 
############################################################################################################################################################################################################################

# Read in new DF (we will need to normalize variables that matter)
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")
df$psycheduse_life_nomic <- (df$psycheduse_life_nomic - mean(df$psycheduse_life_nomic, na.rm = TRUE)) / (2 * sd(df$psycheduse_life_nomic, na.rm = TRUE))

# Make motivation into a factor variable
df$motivation <- as.factor(df$motivation)


# First fit without motivation as a moderator
fit_aaq <- brms_master(settings="student_t", 
                                 dataframe=df, 
                                 dv='phq9_tot', 
                                 iter=6000, 
                                 sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + psycheduse_life_nomic + motivation", 
                                 covs="motivation_moderation", 
                                 spvar="psycheduse_life_nomic")

loo_aaq <- loo(fit_aaq)

print("Probability of effects (no moderation):")
p_direction( as_draws_df(fit_aaq))

fit_motiv_mod_aaq <- brms_master(settings="student_t", 
                                  dataframe=df, 
                                  dv='phq9_tot', 
                                  iter=6000, 
                                  sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + psycheduse_life_nomic*motivation", 
                                  covs="motivation_moderation", 
                                  spvar="psycheduse_life_nomic")


summary(fit_motiv_mod_aaq)

loo_motiv_mod_aaq<- loo(fit_motiv_mod_aaq)

g_motiv_mod_aaq <- plot(conditional_effects(fit_motiv_mod_aaq),ask=F)

loo_compare(loo_motiv_mod_aaq,loo_aaq)

print("Probability of effects (moderated by motivation):")
p_direction( as_draws_df(fit_motiv_mod_aaq))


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
### Does the ordinal psychedelic use life variable predict vch threshold?
############################################################################################################################################################################################################################

# Read in new DF (we will need to normalize variables that matter)
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")
df$psycheduse_life_binned <- (df$psycheduse_life_binned - mean(df$psycheduse_life_binned, na.rm = TRUE)) / (2 * sd(df$psycheduse_life_binned, na.rm = TRUE))

# Make motivation into a factor variable
df$motivation <- as.factor(df$motivation)


# First fit without motivation as a moderator
fit_thresh_binned <- brms_master(settings="student_t", 
                       dataframe=df, 
                       dv='vch_threshold', 
                       iter=6000, 
                       sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + psycheduse_life_binned + motivation", 
                       covs="life_stripped", 
                       spvar="psycheduse_life_binned")

loo_thresh_binned <- loo(fit_thresh_binned)

p_direction( as_draws_df(fit_thresh_binned))

g_mod_thresh_binned  <- plot(conditional_effects(fit_thresh_binned ),ask=F)

###### REPEAT USING MONOTONIC ANALYSIS ###########
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")
# Convert to ordered factor
df$psycheduse_life_binned <- factor(df$psycheduse_life_binned, 
                                    levels = c(0, 1, 2, 3, 4),
                                    ordered = TRUE)
# Verify the conversion
str(df$psycheduse_life_binned)
levels(df$psycheduse_life_binned)

# Make motivation into a factor variable
df$motivation <- as.factor(df$motivation)


# First fit without motivation as a moderator
fit_thresh_binned_mo <- brms_master(settings="student_t", 
                       dataframe=df, 
                       dv='vch_threshold', 
                       iter=6000, 
                       sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + mo(psycheduse_life_binned) + motivation", 
                       covs="life_stripped_monotonic", 
                       spvar="psycheduse_life_binned")

loo_thresh_binned_mo <- loo(fit_thresh_binned_mo)

p_direction(as_draws_df(fit_thresh_binned_mo))

g_mod_thresh_binned_mo <- plot(conditional_effects(fit_thresh_binned_mo),ask=F)

loo_compare(fit_thresh_binned,fit_thresh_binned_mo)


# First fit without motivation as a moderator
df$psychedelic_experience <- df$sp_experience

                                       
fit_thresh_spexp_mo <- brms_master(settings="student_t", 
                                    dataframe=df, 
                                    dv='vch_threshold', 
                                    iter=6000, 
                                    sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + mo(psychedelic_experience) + motivation", 
                                    covs="life_stripped_monotonic", 
                                    spvar="psychedelic_experience")

loo_thresh_spexp_mo <- loo(fit_thresh_spexp_mo)

p_direction(as_draws_df(fit_thresh_spexp_mo))

g_mod_thresh_spexp_mo <- plot(conditional_effects(fit_thresh_spexp_mo),ask=F)

loo_compare(fit_thresh_binned,fit_thresh_binned_mo,fit_thresh_spexp_mo)

############################################################################################################################################################################################################################
### Does univariate analysis explain Y we see no lifetime sp effects on threshold? 
############################################################################################################################################################################################################################

# Read in new DF (we will need to normalize variables that matter)
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")
df$psycheduse_life_nomic <- (df$psycheduse_life_nomic - mean(df$psycheduse_life_nomic, na.rm = TRUE)) / (2 * sd(df$psycheduse_life_nomic, na.rm = TRUE))

# Make motivation into a factor variable
df$motivation <- as.factor(df$motivation)


fit_thresh_nomic <- brms_master(settings="student_t", 
                                dataframe=df, 
                                dv='vch_threshold', 
                                iter=6000, 
                                sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + psycheduse_life_nomic + motivation", 
                                covs="life_univariate", 
                                spvar="psycheduse_life_nomic")

loo_thresh_nomic <- loo(fit_thresh_nomic)

p_direction( as_draws_df(fit_thresh_nomic))

g_mod_thresh_nomic  <- plot(conditional_effects(fit_thresh_nomic ),ask=F)

######## Covariates
fit_thresh_nomic_stripped <- brms_master(settings="student_t", 
                                dataframe=df, 
                                dv='vch_threshold', 
                                iter=6000, 
                                sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + psycheduse_life_nomic + motivation", 
                                covs="life_stripped", 
                                spvar="psycheduse_life_nomic")

loo_thresh_nomic_stripped <- loo(fit_thresh_nomic_stripped)

p_direction( as_draws_df(fit_thresh_nomic_stripped))

g_mod_thresh_nomic  <- plot(conditional_effects(fit_thresh_nomic_stripped ),ask=F)

loo_compare(loo_thresh_nomic_stripped,loo_thresh_nomic)

############################################################################################################################################################################################################################
### OK... what if we look at SP age effects on vch_threshold and VCH rate controlling for age IN SP USERS ONLY
############################################################################################################################################################################################################################

# Read in new DF (we will need to normalize variables that matter)
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_psychedelic_age_stripped.csv")
print(nrow(df))

# Remove non SP losers
df <- df[df$psycheduse_yn=='Yes',]
print(nrow(df))


fit_thresh_age<- brms_master(settings="student_t", 
                                dataframe=df, 
                                dv='vch_threshold', 
                                iter=6000, 
                                sp_and_covs="race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + psychedelic_age + motivation_2.0 + motivation_3.0 + motivation_4.0", 
                                covs="life_stripped", 
                                spvar="psychedelic_age")

print(nrow(fit_thresh_age$data))

loo_thresh_age <- loo(fit_thresh_age)

p_direction( as_draws_df(fit_thresh_age))

g_mod_thresh_age  <- plot(conditional_effects(fit_thresh_age,effects="psychedelic_age",points=TRUE,rug=TRUE),ask=F)

### Does the effect remain even if we ONLY include age and psychedelic age? (answer is just barely no -- 94.56% :/)
fit_thresh_age_uni<- update(fit_thresh_age,
                            formula = bf("vch_threshold ~ age_v2 + psychedelic_age")
                            )

print(nrow(fit_thresh_age_uni$data))

loo_thresh_age_uni <- loo(fit_thresh_age_uni)

p_direction( as_draws_df(fit_thresh_age_uni))

g_mod_thresh_age_uni  <- plot(conditional_effects(fit_thresh_age_uni,effects="psychedelic_age",points=TRUE,rug=TRUE),ask=F)

loo_compare(loo_thresh_age,loo_thresh_age_uni) #slightly tho negligibly better elpd 4.8 se 2.6

##### What about VCH rate?!
fit_vchrate_age<- update(fit_thresh_age,
                         newdata=df,
                         family=zero_inflated_beta(),
                         formula = bf("vch_bl_yes_0 ~ race_v2 + raven_total + age_v2 + highest_education_3level_final + sex_v2 + ses_employ_3level + psychedelic_age + motivation_2.0 + motivation_3.0 + motivation_4.0")
)

print(nrow(fit_vchrate_age$data))

loo_vchrate_age <- loo(fit_vchrate_age)

p_direction( as_draws_df(fit_vchrate_age))

g_mod_vchrate_age  <- plot(conditional_effects(fit_vchrate_age,effects="psychedelic_age",points=TRUE,rug=TRUE),ask=F)

# Now compare to univariate
fit_vchrate_age_uni<- update(fit_vchrate_age,
                             newdata=df,
                             formula = bf("vch_bl_yes_0 ~ age_v2 + psychedelic_age")
)

print(nrow(fit_vchrate_age_uni$data))

loo_vchrate_age_uni <- loo(fit_vchrate_age_uni)

p_direction( as_draws_df(fit_vchrate_age_uni))

g_mod_vchrate_age_uni  <- plot(conditional_effects(fit_vchrate_age_uni,effects="psychedelic_age",points=TRUE,rug=TRUE),ask=F)

loo_compare(loo_vchrate_age,loo_vchrate_age_uni) 


############################################################################################################################################################################################################################
### Does average life dose or # of uses interact w age to cause threshld changes?? (eg. only young ppl??)
############################################################################################################################################################################################################################

# Read in new DF (we will need to normalize variables that matter)
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")
print(nrow(df))
# Remove non SP losers
df <- df[df$psycheduse_life_nomic>0,]
print(nrow(df))
# Normalize lifetime uses, raven, race, 
df$psycheduse_life_nomic <- (df$psycheduse_life_nomic - mean(df$psycheduse_life_nomic, na.rm = TRUE)) / (2 * sd(df$psycheduse_life_nomic, na.rm = TRUE))
df$age_v2 <- (df$age_v2 - mean(df$age_v2, na.rm = TRUE)) / (2 * sd(df$age_v2, na.rm = TRUE))
df$raven_total <- (df$raven_total - mean(df$raven_total, na.rm = TRUE)) / (2 * sd(df$raven_total, na.rm = TRUE))

# Make motivation, highest_education_3level_final, ses_employ_3level, ravce  into a factor variable
df$motivation <- as.factor(df$motivation)
df$race_v2 <- as.factor(df$race_v2)
df$ses_employ_3level <- as.factor(df$ses_employ_3level)
df$highest_education_3level_final <- as.factor(df$highest_education_3level_final)

### Check # of uses as interaction
fit_thresh_uses_interxn<- brms_master(settings="student_t", 
                             dataframe=df, 
                             dv='vch_threshold', 
                             iter=6000, 
                             sp_and_covs="race_v2 + raven_total + highest_education_3level_final + sex_v2 + ses_employ_3level + psycheduse_life_nomic*age_v2 + motivation", 
                             covs="age_moderation", 
                             spvar="psycheduse_life_nomic")

loo_thresh_use_interxn <- loo(fit_thresh_uses_interxn,moment_match=TRUE,reloo=TRUE)

p_direction( as_draws_df(fit_thresh_uses_interxn))

g_mod_thresh_use_interxn  <- plot(conditional_effects(fit_thresh_uses_interxn ),ask=F)

# Calculate the moderated effect at lowest tercile 
low_age <- quantile(fit1$data$age_v2, probs = 1/3)
draws <- as_draws_df(fit1)
draws$psycheduse_life_youngins <- 
  draws$b_psycheduse_life_nomic + 
  draws$`b_psycheduse_life_nomic:age_v2` * low_age

p_direction(draws)



# What is the effect for the lowest tercile?

### Check avg dose

# Normalize lifetime avgdose
df$avg_life_dose <- (df$avg_life_dose - mean(df$avg_life_dose, na.rm = TRUE)) / (2 * sd(df$avg_life_dose, na.rm = TRUE))

# Fit!
fit_thresh_avgdose_interxn<- brms_master(settings="student_t", 
                                         dataframe=df, 
                                         dv='vch_threshold', 
                                         iter=6000, 
                                         sp_and_covs="race_v2 + raven_total + highest_education_3level_final + sex_v2 + ses_employ_3level + avg_life_dose*age_v2 + motivation", 
                                         covs="age_moderation", 
                                         spvar="avg_life_dose")

# Get results ready for mod comparision
loo_thresh_dose_interxn <- loo(fit_thresh_avgdose_interxn)
p_direction( as_draws_df(fit_thresh_avgdose_interxn))
g_mod_thresh_avgdose_interxn  <- plot(conditional_effects(fit_thresh_avgdose_interxn ),ask=F)


### Check vas_dose_bl (last dose strength)

# Normalize lifetime vasdose_bl
df$vasdose_bl <- (df$vasdose_bl - mean(df$vasdose_bl, na.rm = TRUE)) / (2 * sd(df$vasdose_bl, na.rm = TRUE))

# Fit!
fit_thresh_vasdose_bl_interxn<- brms_master(settings="student_t", 
                                            dataframe=df, 
                                            dv='vch_threshold', 
                                            iter=6000, 
                                            sp_and_covs="race_v2 + raven_total + highest_education_3level_final + sex_v2 + ses_employ_3level + vasdose_bl*age_v2 + motivation", 
                                            covs="age_moderation", 
                                            spvar="vasdose_bl")

# Get results ready for mod comparision
loo_vasdose_bl_interxn <- loo(fit_thresh_vasdose_bl_interxn)
p_direction( as_draws_df(fit_thresh_vasdose_bl_interxn))
g_mod_thresh_vasdose_bl_interxn  <- plot(conditional_effects(fit_thresh_vasdose_bl_interxn ),ask=F)

### Check the normal model w/o interxn for model comparison. 

# Fit!
fit_thresh_psycheduse_life_nomic_norm<- brms_master(settings="student_t", 
                                                       dataframe=df, 
                                                       dv='vch_threshold', 
                                                       iter=6000, 
                                                       sp_and_covs="race_v2 + raven_total + highest_education_3level_final + sex_v2 + ses_employ_3level + psycheduse_life_nomic + age_v2 + motivation", 
                                                       covs="life_stripped", 
                                                       spvar="psycheduse_life_nomic")

# Get results ready for mod comparision
loo_psycheduse_life_nomic_norm <- loo(fit_thresh_psycheduse_life_nomic_norm,moment_match=TRUE,reloo=TRUE)
p_direction( as_draws_df(fit_thresh_psycheduse_life_nomic_interxn))
g_mod_thresh_psycheduse_life_nomic_interxn  <- plot(conditional_effects(fit_thresh_psycheduse_life_nomic_interxn ),ask=F)


### Compare interxn to norm 
loo_compare(loo_psycheduse_life_nomic_norm,loo_thresh_use_interxn)

### High pareto -k values. Which records? 
bad_indexes <- which(loo_psycheduse_life_nomic_norm$diagnostics$pareto_k > 0.7)
print(bad_indexes)

bad_indexes_interxn <- which(loo_thresh_use_interxn$diagnostics$pareto_k > 0.7)
print(bad_indexes_interxn) # It's the same ID

# print the record_id
modeldf = fit_thresh_psycheduse_life_nomic_interxn$data
badrec = modeldf[bad_indexes_interxn,"record_id"]
print(badrec)
############################################################################################################################################################################################################################
### Tentatively looks like there is indeed a strong interaction effect between # uses and age -- but should repeat without high pareto-k observations
############################################################################################################################################################################################################################

# Interxn first
fit_thresh_uses_interxn_nobadparetos <- update(fit_thresh_uses_interxn,
                                               newdata=fit_thresh_uses_interxn$data[-bad_indexes_interxn,])

thresh_uses_interxn_draws <- as_draws_df(fit_thresh_uses_interxn_nobadparetos)
p_direction(thresh_uses_interxn_draws)
lower_95 = quantile(direct_effect, 0.025)
upper_95 = quantile(direct_effect, 0.975)
loo_interxn_nobadparetos <- loo(fit_thresh_uses_interxn_nobadparetos)



# Normie 2nd
fit_thresh_uses_nobadparetos <- update(fit_thresh_psycheduse_life_nomic_norm,
                                               newdata=fit_thresh_psycheduse_life_nomic_norm$data[-bad_indexes_interxn,])
p_direction( as_draws_df(fit_thresh_uses_nobadparetos))
loo_nobadparetos <- loo(fit_thresh_uses_nobadparetos)

loo_compare(loo_nobadparetos,loo_interxn_nobadparetos)


# oh fuck try with life_stripped cuz maybe i fucked up by not centering everything :( 
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_life_stripped.csv")
df2 = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")
df <- left_join(df, df2[, c("record_id", "motivation")], by = "record_id")
df$motivation <- as.factor(df$motivation)


# Remove non SP losers
df <- read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_life_stripped.csv")
df <- df[df$psycheduse_life_nomic>0,]
print(nrow(df))

fit_thresh_uses_interxn_nobadparetos <- update(fit_thresh_uses_interxn_nobadparetos,
                                               newdata=df)
p_direction( as_draws_df(fit_thresh_uses_interxn_nobadparetos))
loo_interxn_nobadparetos <- loo(fit_thresh_uses_interxn_nobadparetos)

############################################################################################################################################################################################################################
### Does # of uses interact w age to cause VCH RATE changes?? (eg. only young ppl??)
############################################################################################################################################################################################################################

# Read in new DF (we will need to normalize variables that matter)
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_life_stripped.csv")
print(nrow(df))

# Remove non SP losers
df <- df[df$psycheduse_yn=="Yes",]

### Check # of uses as interaction
fit_vchrate_uses_interxn<- brms_master(settings="zero_inflated_beta", 
                                       dataframe=df, 
                                       dv='vch_bl_yes_0',
                                       iter=6000, 
                                       sp_and_covs="psycheduse_life_nomic*age_v2 + race_v2 + raven_total + highest_education_3level_final + sex_v2 + ses_employ_3level + motivation_2.0 + motivation_3.0 + motivation_4.0", 
                                       covs="age_moderation", 
                                       spvar="psycheduse_life_nomic")

loo_vchrate_use_interxn <- loo(fit_vchrate_uses_interxn,moment_match=TRUE,reloo=TRUE)

p_direction( as_draws_df(fit_vchrate_uses_interxn))

g_mod_vchrate_use_interxn  <- plot(conditional_effects(fit_vchrate_uses_interxn ),ask=F)

############################################################################################################################################################################################################################
### Does age interact with psychedelic age??? (no)
############################################################################################################################################################################################################################
fit_thresh_age_interxn <- update(fit_thresh_age,
                                 formula = bf("vch_threshold ~ race_v2 + raven_total + highest_education_3level_final + sex_v2 + ses_employ_3level + psychedelic_age*age_v2 + motivation")
                                )
p_direction( as_draws_df(fit_thresh_age_interxn))

############################################################################################################################################################################################################################
### OK lets do a full ass mediation model to see if the SP*age on threshold effect is mediated or nah. 
############################################################################################################################################################################################################################
# Read in new DF (we will need to normalize variables that matter)
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")
print(nrow(df))
# Remove non SP losers
df <- df[df$psycheduse_life_nomic>0,]
print(nrow(df))
# Normalize lifetime uses, raven, race, vch_threshold
df$psycheduse_life_nomic <- (df$psycheduse_life_nomic - mean(df$psycheduse_life_nomic, na.rm = TRUE)) / (2 * sd(df$psycheduse_life_nomic, na.rm = TRUE))
df$age_v2 <- (df$age_v2 - mean(df$age_v2, na.rm = TRUE)) / (2 * sd(df$age_v2, na.rm = TRUE))
df$raven_total <- (df$raven_total - mean(df$raven_total, na.rm = TRUE)) / (2 * sd(df$raven_total, na.rm = TRUE))
df$vch_threshold <- (df$vch_threshold - mean(df$vch_threshold, na.rm = TRUE)) / (2 * sd(df$vch_threshold, na.rm = TRUE))


# Make motivation, highest_education_3level_final, ses_employ_3level into a factor variables
df$motivation <- as.factor(df$motivation)
df$race_v2 <- as.factor(df$race_v2)
df$ses_employ_3level <- as.factor(df$ses_employ_3level)
df$highest_education_3level_final <- as.factor(df$highest_education_3level_final)
main_formula = bf(persist_vis_yn ~ race_v2 + raven_total + highest_education_3level_final + sex_v2 + ses_employ_3level + psycheduse_life_nomic + age_v2 + vch_threshold + motivation,
                  family = bernoulli("logit"))
mediator_formula = bf(vch_threshold ~ race_v2 + raven_total + highest_education_3level_final + sex_v2 + ses_employ_3level + psycheduse_life_nomic*age_v2 + motivation,
                       family=student())

life_age_interxn_thresh_med <- brm(main_formula + mediator_formula + set_rescor(FALSE),
                                   data=df,
                                    cores = 4, 
                                    chains = 4,
                                    warmup=6000, 
                                    iter = 8000,
                                    control = list(adapt_delta = 0.98,max_treedepth=14)
                                  )


# # Calculate mediated effect
# draws = as_draws_df(life_age_interxn_thresh_med)
# a_path <- draws$b_vchthreshold_psycheduse_life_nomic
# b_path <- draws$b_persistvisyn_vch_threshold
# indirect <- a_path * b_path
# quantile(indirect, c(.025, .5, .975))
# mean(indirect < 0)    # probability mediated effect is negative
# mean(indirect > 0)

# Calculate mediated effect
draws <- as_draws_df(life_age_interxn_thresh_med)

# 1) lowest tercile of age in the data used to fit the model
age_tercile_raw <- quantile(life_age_interxn_thresh_med$data$age_v2, probs = 1/3, na.rm = TRUE)

# 2) check that parameter names exist (stop with informative error if not)
if(!all(c("b_vchthreshold_psycheduse_life_nomic", "b_vchthreshold_psycheduse_life_nomic:age_v2",
          "b_persistvisyn_vch_threshold",
          "b_persistvisyn_psycheduse_life_nomic") %in% names(draws))) {
  stop("One or more expected parameter names not found in draws. Use names(draws) to inspect.")
}
# 
# for (name in c(
#   "b_vchthreshold_psycheduse_life_nomic",
#   "b_vchthreshold_psycheduse_life_nomic:age_v2",
#   "b_persistvisyn_vch_threshold",
#   "b_persistvisyn_psycheduse_life_nomic",
#   "b_persistvisyn_psycheduse_life_nomic:age_v2"
# )) {
#   if (!name %in% names(draws)) {
#     print(name)
#   }
# }

# 3) compute a(age) and b(age) posterior draws

# SP*age -> VCH effect for young people
a0 <- draws$b_vchthreshold_psycheduse_life_nomic
a1 <- draws$`b_vchthreshold_psycheduse_life_nomic:age_v2`
a_at_low <- a0 + a1 * as.numeric(age_tercile_raw)   # conditional a-path at lowest tercile

# Mediator effect (NOT an interaction)
b0 <- draws$b_persistvisyn_vch_threshold
b1_name <- "b_persistvisyn_vch_threshold:age_v2"
b_at_low <- if(b1_name %in% names(draws)) {
  b0 + draws[[b1_name]] * as.numeric(age_tercile_raw)
} else {
  b0  # if you did not include vch_threshold:age_v2, b is age-invariant
}

# 4) indirect effect at low age
indirect_low <- a_at_low * b_at_low

# summaries
summary_indirect_low <- c(
  median = median(indirect_low),
  mean   = mean(indirect_low),
  `2.5%` = quantile(indirect_low, 0.025),
  `97.5%`= quantile(indirect_low, 0.975)
)
prob_neg <- mean(indirect_low < 0)
prob_pos <- mean(indirect_low > 0)

list(
  age_tercile_raw = as.numeric(age_tercile_raw),
  indirect_summary = summary_indirect_low,
  prob_negative = prob_neg,
  prob_positive = prob_pos
)

# 5) optional: proportion mediated at that age
# total effect at age (c(age)) = c0 + c1 * age  (if you included psyche*age in outcome)
c0 <- draws$b_persistvisyn_psycheduse_life_nomic
c1_name <- "b_persistvisyn_psycheduse_life_nomic:age_v2"
c_at_low <- if(c1_name %in% names(draws)) {
  c0 + draws[[c1_name]] * as.numeric(age_tercile_raw)
} else {
  c0
}

prop_med_low <- indirect_low / c_at_low   # note: may be unstable if c_at_low near zero; inspect draws
quantile(prop_med_low, c(0.025, 0.5, 0.975), na.rm = TRUE)
mean(prop_med_low < 0)  # proportion draws where PM negative
mean(prop_med_low > 0)  # proportion draws where PM negative


##### LETS CHECK THE DIAGNOSTICS BEFORE WE GET TOO EXCITED
library(brms)
library(DHARMa)
library(ggplot2)


#-----------------------------------------------------------
# Main function
#-----------------------------------------------------------
run_diagnostics <- function(fit, resp, spvar = NULL, ndraws = 200) {
  
  message("===== BASIC CONVERGENCE METRICS =====")
  s <- summary(fit)
  rhats <- s$fixed[, "Rhat"]
  print(rhats)
  message("Any Rhat > 1.01?  ", any(rhats > 1.01))
  
  message("\n===== POSTERIOR PREDICTIVE CHECK =====")
  print(pp_check(fit, resp = resp))
  
  message("\n===== DHARMa RESIDUALS =====")
  sim <- dh_check_brms(fit, resp = resp)
  plot(sim)
  
  # Individual DHARMa tests
  message("Heteroscedasticity p-value: ", testDispersion(sim)$p.value)
  message("Uniformity p-value: ", testUniformity(sim)$p.value)
  message("Outliers p-value: ", testOutliers(sim)$p.value)
  message("Zero-inflation p-value: ", testZeroInflation(sim)$p.value)
  message("Overall residual test: ", testResiduals(sim)$p.value)
  
  # For categorical predictors
  if (!is.null(spvar) && is.factor(fit$data[[spvar]])) {
    testCategorical(sim, catPred = fit$data[[spvar]])
  }
  
  out <- list()
  
  if (!is.null(spvar)) {
    message("\n===== Error Scatter vs X =====")
    p <- pp_check(fit, type = "error_scatter_avg_vs_x", x = spvar, resp = resp)
    print(p)
    
    d <- p$data
    if (all(c("x", "y") %in% names(d))) {
      cor_x <- cor(d$x, d$y, use = "complete.obs")
      out$error_scatter_cor_x <- cor_x
      message("Correlation(error, ", spvar, ") = ", round(cor_x, 3))
    }
  }
  
  #---------------------------------------------------------
  # ERROR SCATTER VS OBSERVED Y (FIXED FOR BINARY)
  #---------------------------------------------------------
  message("\n===== Error Scatter vs Y =====")
  y_obs <- fit$data[[resp]]
  
  # Convert to numeric if factor/binary
  if (is.factor(y_obs) || is.character(y_obs)) {
    y_obs_numeric <- as.numeric(as.character(y_obs))
    message("Note: Response variable was factor/character, converted to numeric")
  } else {
    y_obs_numeric <- y_obs
  }
  
  mu <- posterior_epred(fit, ndraws = ndraws, resp = resp)
  avg_pred <- colMeans(mu)
  avg_error <- avg_pred - y_obs_numeric
  
  # Only calculate correlation if we have numeric data
  if (is.numeric(y_obs_numeric) && is.numeric(avg_error)) {
    cor_y <- cor(y_obs_numeric, avg_error, use = "complete.obs")
    out$error_scatter_cor_y <- cor_y
    message("Correlation(error, Y) = ", round(cor_y, 3))
  } else {
    message("Could not calculate correlation - non-numeric data")
    out$error_scatter_cor_y <- NA
  }
  
  
  #---------------------------------------------------------
  # LINEARITY CHECK (SKIP FOR BINARY OUTCOMES)
  #---------------------------------------------------------
  #---------------------------------------------------------
  # LINEARITY CHECK (MODIFIED FOR BINARY VS CONTINUOUS)
  #---------------------------------------------------------
  if (all(fit$data[[resp]] %in% c(0, 1))) {
    # Binary outcome: check log-odds linearity
    message("\n===== Linearity Check (Log-Odds) =====")
    
    fitted_probs <- fitted(fit, scale = "response", resp = resp)[, 1]
    log_odds <- qlogis(fitted_probs)
    
    df_plot <- data.frame(
      x = fit$data[[spvar]],
      log_odds = log_odds
    )
    
    p_lin <- ggplot(df_plot, aes(x = x, y = log_odds)) +
      geom_point(alpha = 0.4) +
      geom_smooth(method = "loess", color = "red") +
      geom_smooth(method = "lm", color = "blue", linetype = "dashed") +
      labs(
        title = paste("Log-Odds Linearity:", resp),
        x = spvar,
        y = "Log-Odds",
        subtitle = "Red = loess, Blue = linear. Should overlap for linear log-odds."
      )
    print(p_lin)
    
  } else {
    # Continuous outcome: check fitted values linearity
    message("\n===== Linearity Check (Fitted Values) =====")
    
    df <- cbind(
      fit$data,
      est = fitted(fit, scale = "response", resp = resp)[, 1]
    )
    
    p_lin <- ggplot(df, aes_string(x = spvar, y = "est")) +
      geom_point(alpha = 0.4) +
      geom_smooth(method = "loess", color = "red") +
      geom_smooth(method = "lm", color = "blue", linetype = "dashed") +
      labs(
        title = paste("Linearity:", resp),
        x = spvar,
        y = "Fitted Values",
        subtitle = "Red = loess, Blue = linear. Should overlap for linearity."
      )
    print(p_lin)
  }
  invisible(out)
}


run_diagnostics(life_age_interxn_thresh_med, resp = "persistvisyn", spvar = "psycheduse_life_nomic:age_v2")

run_diagnostics(life_age_interxn_thresh_med, resp = "vchthreshold", spvar = "psycheduse_life_nomic")


############################################################################################################################################################################################################################
### Considering life_exposure seems to correlate more with vch_threshold than # of uses... check the interaction & moderation models for that bad boy
############################################################################################################################################################################################################################
# Read in new DF (we will need to normalize variables that matter)
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")
print(nrow(df))
# Remove non SP losers
df <- df[df$psycheduse_life_nomic>0,]
print(nrow(df))
# Normalize lifetime uses, raven, race, 
df$psycheduse_life_nomic <- (df$psycheduse_life_nomic - mean(df$psycheduse_life_nomic, na.rm = TRUE)) / (2 * sd(df$psycheduse_life_nomic, na.rm = TRUE))
df$life_exposure <- (df$life_exposure - mean(df$life_exposure, na.rm = TRUE)) / (2 * sd(df$life_exposure, na.rm = TRUE))
df$age_v2 <- (df$age_v2 - mean(df$age_v2, na.rm = TRUE)) / (2 * sd(df$age_v2, na.rm = TRUE))
df$raven_total <- (df$raven_total - mean(df$raven_total, na.rm = TRUE)) / (2 * sd(df$raven_total, na.rm = TRUE))

# Make motivation, highest_education_3level_final, ses_employ_3level, ravce  into a factor variable
df$motivation <- as.factor(df$motivation)
df$race_v2 <- as.factor(df$race_v2)
df$ses_employ_3level <- as.factor(df$ses_employ_3level)
df$highest_education_3level_final <- as.factor(df$highest_education_3level_final)

### Check # of uses as interaction
fit_thresh_doses_interxn<- brms_master(settings="student_t", 
                                      dataframe=df, 
                                      dv='vch_threshold', 
                                      iter=6000, 
                                      sp_and_covs="race_v2 + raven_total + highest_education_3level_final + sex_v2 + ses_employ_3level + life_exposure*age_v2 + motivation", 
                                      covs="age_moderation", 
                                      spvar="life_exposure")


loo_thresh_dose_interxn <- loo(fit_thresh_doses_interxn,moment_match=TRUE,reloo=TRUE)

p_direction( as_draws_df(fit_thresh_doses_interxn))

g_mod_thresh_dose_interxn  <- plot(conditional_effects(fit_thresh_doses_interxn ),ask=F)

### wait does it work as a plain old effect? 
fit_thresh_doses <- brms_master(settings="student_t", 
                                       dataframe=df, 
                                       dv='vch_threshold', 
                                       iter=6000, 
                                       sp_and_covs="race_v2 + raven_total + highest_education_3level_final + sex_v2 + ses_employ_3level + life_exposure + age_v2 + motivation", 
                                       covs="life_stripped", 
                                       spvar="life_exposure")

loo_thresh_dose <- loo(fit_thresh_doses,moment_match=TRUE,reloo=TRUE)

p_direction( as_draws_df(fit_thresh_doses))

g_mod_thresh_dose <- plot(conditional_effects(fit_thresh_doses),ask=F)

loo_compare(loo_thresh_dose,loo_thresh_dose_interxn)

### darn it. is the effect clearer when looking only at age and life_exposure? 
fit_thresh_doses_uni <- brms_master(settings="student_t", 
                                dataframe=df, 
                                dv='vch_threshold', 
                                iter=6000, 
                                sp_and_covs="life_exposure + age_v2", 
                                covs="age_only", 
                                spvar="life_exposure")

loo_thresh_dose_uni <- loo(fit_thresh_doses_uni,moment_match=TRUE,reloo=TRUE)

p_direction( as_draws_df(fit_thresh_doses_uni))

g_mod_thresh_dose_uni <- plot(conditional_effects(fit_thresh_doses_uni),ask=F)

loo_compare(loo_thresh_dose,loo_thresh_dose_interxn,loo_thresh_dose_uni)

### what if it's literally univariate?
fit_thresh_doses_uni_true <- brms_master(settings="student_t", 
                                    dataframe=df, 
                                    dv='vch_threshold', 
                                    iter=6000, 
                                    sp_and_covs="life_exposure", 
                                    covs="age_only", 
                                    spvar="life_exposure")

loo_thresh_dose_uni_true <- loo(fit_thresh_doses_uni_true,moment_match=TRUE,reloo=TRUE)

p_direction( as_draws_df(fit_thresh_doses_uni_true))

g_mod_thresh_dose_uni <- plot(conditional_effects(fit_thresh_doses_uni_true),ask=F)

loo_compare(loo_thresh_dose,loo_thresh_dose_interxn,loo_thresh_dose_uni,loo_thresh_dose_uni_true)


### Check with full dataset
newdf = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/df_w_pc.csv")

newdf$psycheduse_life_nomic <- (newdf$psycheduse_life_nomic - mean(newdf$psycheduse_life_nomic, na.rm = TRUE)) / (2 * sd(newdf$psycheduse_life_nomic, na.rm = TRUE))
newdf$life_exposure <- (newdf$life_exposure - mean(newdf$life_exposure, na.rm = TRUE)) / (2 * sd(newdf$life_exposure, na.rm = TRUE))
newdf$age_v2 <- (newdf$age_v2 - mean(newdf$age_v2, na.rm = TRUE)) / (2 * sd(newdf$age_v2, na.rm = TRUE))
newdf$raven_total <- (newdf$raven_total - mean(newdf$raven_total, na.rm = TRUE)) / (2 * sd(newdf$raven_total, na.rm = TRUE))

newdf$motivation <- as.factor(newdf$motivation)
newdf$race_v2 <- as.factor(newdf$race_v2)
newdf$ses_employ_3level <- as.factor(newdf$ses_employ_3level)
newdf$highest_education_3level_final <- as.factor(newdf$highest_education_3level_final)

fit_uni_full <- update(fit_thresh_doses_uni,
       newdata=newdf)
p_direction(fit_uni_full)

