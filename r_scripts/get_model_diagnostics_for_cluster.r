# Load libs
library(tidyverse)
library(brms)
library(glue)
library(tidyr)
library(zoo)
library(bayesplot)
library(rstan)
library(posterior)
library(performance) # for using performance() functions for heteroscedasticity etc. 
library(htmltools)
library(gridExtra)  # For combining plots
library(grid)       # For textGrob, grid.text, grid.newpage, viewport

basepath = "/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/gaussian_norm/"

# Define models to loop over
models <- c("life_stripped", "recency_stripped")  # Add all your model names here

# Initialize master results list
all_results <- list()

# Loop over models
for (model in models) {
  
  cat("\n", paste0(rep("=", 80), collapse = ""), "\n")
  cat("PROCESSING MODEL:", model, "\n")
  cat(paste0(rep("=", 80), collapse = ""), "\n\n")
  
  # Load dataframe for this model
  df <- read.csv(paste0("/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/covariate_dfs/df_", model, ".csv"))
  
  # Identify spvar based on model name (covs)
  covs <- model
  if (grepl("life_dose|life_recency_dose|lifedose", covs)) {
    spvar <- "life_exposure_nomic"
  } else if (grepl("life", covs)) {
    spvar <- "psycheduse_life_nomic"
  } else if (grepl("year", covs)) {
    spvar <- "psycheduse_year_nomic"
  } else if (grepl("6month|sixmonth", covs)) {
    spvar <- "psycheduse_6month_nomic"
  } else if (grepl("month", covs)) {
    spvar <- "psycheduse_month_nomic"
  } else if (grepl("combo", covs)) {
    spvar <- "psycheduse_month_nomic"
  } else {
    spvar <- "psych_dayslastuse_nomicro"
  }
  
  spvar_name <- paste0("b_", spvar)  
  if (is.na(spvar)) {
    cat("WARNING: Could not identify spvar for model", model, ". Skipping.\n")
    next
  }
  
  cat("Identified spvar:", spvar, "\n\n")
  
  # Get list of DVs from fits directory
  fits_dir <- paste0(basepath, model, "/results/fits/")
  dv_files <- list.files(fits_dir, pattern = "_fit\\.RData$", full.names = FALSE)
  dvs <- gsub("_fit\\.RData$", "", dv_files)
  
  cat("Found", length(dvs), "DVs to process\n\n")
  
  # Create diagnostics directory
  diagnosticpath <- paste0(basepath, model, "/results/diagnostics")
  dir.create(diagnosticpath, recursive = TRUE, showWarnings = FALSE)
  
  # Initialize results dataframe for this model
  model_results <- data.frame(
    model = character(),
    dv = character(),
    spvar = character(),
    heteroscedasticity_pval = numeric(),
    error_scatter_avg_vs_x_cor = numeric(),
    error_scatter_avg_vs_y_cor = numeric(),
    correlated_variables = character(),
    stringsAsFactors = FALSE
  )
  
  # Initialize PDF files for plot compilation
  pdf(pdf_check_model, width = 11, height = 8.5)
  dev_check_model <- dev.cur()  # Store the device NUMBER
  
  pdf(pdf_errors_x, width = 8, height = 6)
  dev_errors_x <- dev.cur()
  
  pdf(pdf_errors_y, width = 8, height = 6)
  dev_errors_y <- dev.cur()
  
  pdf(pdf_pairplots, width = 7, height = 7)
  dev_pairplots <- dev.cur()
  
  # Load libs
library(tidyverse)
library(brms)
library(glue)
library(tidyr)
library(zoo)
library(bayesplot)
library(rstan)
library(posterior)
library(performance) # for using performance() functions for heteroscedasticity etc. 
library(htmltools)
library(gridExtra)  # For combining plots
library(grid)       # For textGrob, grid.text, grid.newpage, viewport

basepath = "/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/gaussian_norm/"

# Define models to loop over
models <- c("life_stripped", "recency_stripped")  # Add all your model names here

# Initialize master results list
all_results <- list()

# Loop over models
for (model in models) {
  
  cat("\n", paste0(rep("=", 80), collapse = ""), "\n")
  cat("PROCESSING MODEL:", model, "\n")
  cat(paste0(rep("=", 80), collapse = ""), "\n\n")
  
  # Load dataframe for this model
  df <- read.csv(paste0("/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/covariate_dfs/df_", model, ".csv"))
  
  # Identify spvar based on model name (covs)
  covs <- model
  if (grepl("life_dose|life_recency_dose|lifedose", covs)) {
    spvar <- "life_exposure_nomic"
  } else if (grepl("life", covs)) {
    spvar <- "psycheduse_life_nomic"
  } else if (grepl("year", covs)) {
    spvar <- "psycheduse_year_nomic"
  } else if (grepl("6month|sixmonth", covs)) {
    spvar <- "psycheduse_6month_nomic"
  } else if (grepl("month", covs)) {
    spvar <- "psycheduse_month_nomic"
  } else if (grepl("combo", covs)) {
    spvar <- "psycheduse_month_nomic"
  } else {
    spvar <- "psych_dayslastuse_nomicro"
  }
  
  spvar_name <- paste0("b_", spvar)  
  if (is.na(spvar)) {
    cat("WARNING: Could not identify spvar for model", model, ". Skipping.\n")
    next
  }
  
  cat("Identified spvar:", spvar, "\n\n")
  
  # Get list of DVs from fits directory
  fits_dir <- paste0(basepath, model, "/results/fits/")
  dv_files <- list.files(fits_dir, pattern = "_fit\\.RData$", full.names = FALSE)
  dvs <- gsub("_fit\\.RData$", "", dv_files)
  
  cat("Found", length(dvs), "DVs to process\n\n")
  
  # Create diagnostics directory
  diagnosticpath <- paste0(basepath, model, "/results/diagnostics")
  dir.create(diagnosticpath, recursive = TRUE, showWarnings = FALSE)
  
  # Define PDF paths
  pdf_check_model <- paste0(diagnosticpath, "/check_model_diagnostics.pdf")
  pdf_errors_x <- paste0(diagnosticpath, "/error_scatter_vs_x.pdf")
  pdf_errors_y <- paste0(diagnosticpath, "/error_scatter_vs_y.pdf")
  pdf_pairplots <- paste0(diagnosticpath, "/posterior_correlations.pdf")
  
  # Initialize results dataframe for this model
  model_results <- data.frame(
    model = character(),
    dv = character(),
    spvar = character(),
    heteroscedasticity_pval = numeric(),
    error_scatter_avg_vs_x_cor = numeric(),
    error_scatter_avg_vs_y_cor = numeric(),
    correlated_variables = character(),
    stringsAsFactors = FALSE
  )
  
  # Initialize PDF files for plot compilation
  pdf(pdf_check_model, width = 11, height = 8.5)
  dev_check_model <- dev.cur()  # Store the device NUMBER
  
  pdf(pdf_errors_x, width = 8, height = 6)
  dev_errors_x <- dev.cur()
  
  pdf(pdf_errors_y, width = 8, height = 6)
  dev_errors_y <- dev.cur()
  
  pdf(pdf_pairplots, width = 7, height = 7)
  dev_pairplots <- dev.cur()

  
  # Loop over DVs
  for (dv in dvs) {
    
    cat("  Processing DV:", dv, "\n")
    
    # Load fit
    fit_dir <- paste0(basepath, model, "/results/fits/", dv, "_fit.RData")
    
    tryCatch({
      load(fit_dir)
      
      # DEBUG: Check what variables are actually in the model data
      cat("    Available variables in fit1$data:\n")
      cat("   ", paste(names(fit1$data), collapse = ", "), "\n")
      cat("    Looking for spvar:", spvar, "\n")
      
      # Check if spvar exists in the data
      if (!spvar %in% names(fit1$data)) {
        cat("    WARNING: spvar", spvar, "not found in data. Skipping this DV.\n")
        next
      }
      
      # Initialize row for this DV
      dv_row <- data.frame(
        model = model,
        dv = dv,
        spvar = spvar,
        heteroscedasticity_pval = NA,
        error_scatter_avg_vs_x_cor = NA,
        error_scatter_avg_vs_y_cor = NA,
        correlated_variables = "",
        stringsAsFactors = FALSE
      )
      
      ##################### 
      ### HETEROSCEDASTICITY
      ##################### 
      
      # Calculate heteroscedasticity
      scedasticity_results <- check_heteroscedasticity(fit1)
      scedasticity_str <- capture.output(print(scedasticity_results))
      scedasticity_str <- paste(scedasticity_str, collapse = " ")
      
      # Extract p-value (between "p = " and ")")
      p_match <- regmatches(scedasticity_str, regexpr("p = [0-9.e-]+", scedasticity_str))
      if (length(p_match) > 0) {
        p_val <- as.numeric(sub("p = ", "", p_match))
        dv_row$heteroscedasticity_pval <- p_val
      }
      
      ##################### 
      ### ERROR SCATTER VS X (spvar)
      ##################### 
      
      # Plot Average posterior residual minus residual error across main predictor
      errors_x <- pp_check(fit1, type = "error_scatter_avg_vs_x", size = 1.1, x = spvar)
      
      # Extract data from the plot to calculate correlation
      errors_x_data <- errors_x$data
      if ("x" %in% names(errors_x_data) && "y" %in% names(errors_x_data)) {
        cor_x <- cor(errors_x_data$x, errors_x_data$y, use = "complete.obs")
        dv_row$error_scatter_avg_vs_x_cor <- abs(cor_x)
      }
      
      # Add to compiled PDF with label
      grid.arrange(
        textGrob(paste("DV:", dv), gp = gpar(fontsize = 14, fontface = "bold")),
        errors_x,
        ncol = 1,
        heights = c(0.1, 0.9)
      )
      
      ##################### 
      ### ERROR SCATTER VS Y
      ##################### 
      
      cat("    Starting ERROR SCATTER VS Y...\n")
      cat("    DV name:", dv, "\n")
      cat("    DV in fit1$data?", dv %in% names(fit1$data), "\n")
      
      errors_y <- pp_check(fit1, type = "error_scatter_avg")
      
      # Calculate correlation
      cat("    Attempting to extract DV values...\n")
      y <- fit1$data[[dv]]
      cat("    Length of y:", length(y), "\n")
      
      epred <- posterior_epred(fit1, n_draws = 10)
      cat("    Dimensions of epred:", dim(epred), "\n")
      
      avg_pred <- colMeans(epred)
      cat("    Length of avg_pred:", length(avg_pred), "\n")
      
      avg_error <- avg_pred - y
      cat("    Length of avg_error:", length(avg_error), "\n")
      
      cor_y <- cor(y, avg_error, use = "complete.obs")
      cat("    Correlation computed:", cor_y, "\n")
      
      dv_row$error_scatter_avg_vs_y_cor <- abs(cor_y)
      
      # Add to compiled PDF with label
      cat("    Adding to PDF...\n")
      dev.set(dev.list()[3])  # errors_y is the 3rd PDF opened
      grid.arrange(
        textGrob(paste("DV:", dv), gp = gpar(fontsize = 14, fontface = "bold")),
        errors_y,
        ncol = 1,
        heights = c(0.1, 0.9)
      )
      cat("    ERROR SCATTER VS Y complete.\n")
      
      ##################### 
      ### CHECK MODEL
      ##################### 
      print("\nMade it to check_model()")
      
      tryCatch({
        print("made it to tryCatch")
        p <- check_model(fit1)
        print("ran check_model()")
        
        # Add to compiled PDF with label
        dev.set(dev_check_model)
        grid.newpage()
        grid.text(paste("DV:", dv), y = 0.98, gp = gpar(fontsize = 14, fontface = "bold"))
        print(p, newpage = FALSE, vp = viewport(y = 0.5, height = 0.9))
      }, error = function(e) {
        cat("    WARNING: check_model() failed for", dv, "- skipping this diagnostic\n")
        
        # Add a blank page with error message to PDF
        cat("\nNow we are gonna dev.set")
        dev.set(dev_check_model)
        cat("\nok now we will grid.newpage")
        grid.newpage()
        cat("\nCool -- now grid.text")
        grid.text(paste("DV:", dv, "\n\ncheck_model() failed - model could not be converted"), 
                  gp = gpar(fontsize = 12))
      })
      
      ##################### 
      ### POSTERIOR CORRELATIONS
      ##################### 
      
      cat("    Starting POSTERIOR CORRELATIONS...\n")
      
      tryCatch({
        # Extract posterior draws
        cat("    Extracting posterior draws...\n")
        draws <- as_draws_df(fit1)
        cat("    Number of draws:", nrow(draws), "\n")
        cat("    Draw column names:", paste(head(names(draws), 20), collapse = ", "), "\n")
        
        # Get all fixed effect names
        fixed_names <- grep("^b_", names(draws), value = TRUE)
        cat("    Fixed effect names found:", paste(fixed_names, collapse = ", "), "\n")
        cat("    Number of fixed effects:", length(fixed_names), "\n")
        
        spvar_name <- paste0("b_", spvar)
        cat("    Looking for spvar_name:", spvar_name, "\n")
        cat("    Is spvar_name in fixed_names?", spvar_name %in% fixed_names, "\n")
        
        if (!spvar_name %in% fixed_names) {
          cat("    WARNING: spvar_name not found in posterior draws. Skipping posterior correlations.\n")
        } else {
          other_vars <- setdiff(fixed_names, spvar_name)
          cat("    Number of other variables to correlate:", length(other_vars), "\n")
          
          # Track correlated variables (|r| > 0.7 as threshold)
          correlated_vars <- c()
          
          cat("    Switching to pairplots PDF device...\n")
          dev.set(dev_pairplots)
          cat("    Current device:", dev.cur(), "\n")
          
          # Add DV label at top
          cat("    Creating new page with DV label...\n")
          grid.newpage()
          grid.text(paste("DV:", dv), gp = gpar(fontsize = 14, fontface = "bold"))
          
          cat("    Looping over", length(other_vars), "other variables...\n")
          for (i in seq_along(other_vars)) {
            x <- other_vars[i]
            cat("      Processing variable", i, "of", length(other_vars), ":", x, "\n")
            
            # Calculate Pearson's r
            r <- cor(draws[[spvar_name]], draws[[x]], use = "complete.obs")
            cat("        Correlation:", r, "\n")
            
            # Track if highly correlated
            if (abs(r) > 0.7) {
              var_clean <- gsub("^b_", "", x)
              correlated_vars <- c(correlated_vars, paste0(var_clean, "(", round(r, 2), ")"))
              cat("        HIGH CORRELATION DETECTED!\n")
            }
            
            # Make scatterplot
            cat("        Creating scatterplot...\n")
            p <- ggplot(draws, aes_string(x = spvar_name, y = x)) +
              geom_point(alpha = 0.2, size = 0.5) +
              theme_minimal() +
              labs(
                title = paste0(spvar_name, " vs ", x),
                subtitle = sprintf("Pearson's r = %.3f", r),
                x = spvar_name,
                y = x
              )
            print(p)
            cat("        Plot printed.\n")
          }
          
          # Store correlated variables
          if (length(correlated_vars) > 0) {
            cat("    Found", length(correlated_vars), "highly correlated variables\n")
            dv_row$correlated_variables <- paste(correlated_vars, collapse = "; ")
          } else {
            cat("    No highly correlated variables found\n")
          }
        }
        
        cat("    POSTERIOR CORRELATIONS complete.\n")
        
      }, error = function(e) {
        cat("    ERROR in POSTERIOR CORRELATIONS:", conditionMessage(e), "\n")
        cat("    Stack trace:\n")
        print(sys.calls())
      })
      
      # Add row to results
      model_results <- rbind(model_results, dv_row)
      
    }, error = function(e) {
      cat("    ERROR processing", dv, ":", conditionMessage(e), "\n")
    })
  }
  
  # Close all PDF devices
  dev.off()  # pairplots
  dev.off()  # errors_y
  dev.off()  # errors_x
  dev.off()  # check_model
  
  # Save results for this model
  write.csv(model_results, paste0(diagnosticpath, "/diagnostics_summary.csv"), row.names = FALSE)
  
  # Store in master list
  all_results[[model]] <- model_results
  
  cat("\nCompleted model:", model, "\n")
  cat("Results saved to:", paste0(diagnosticpath, "/diagnostics_summary.csv"), "\n\n")
}

##################### 
### PRINT SUMMARY ACROSS ALL MODELS
##################### 

cat("\n", paste0(rep("=", 80), collapse = ""), "\n")
cat("OVERALL SUMMARY ACROSS ALL MODELS\n")
cat(paste0(rep("=", 80), collapse = ""), "\n\n")

# Combine all results
combined_results <- bind_rows(all_results)

# Summary: Heteroscedasticity
cat("### HETEROSCEDASTICITY (p < 0.05 indicates problem) ###\n")
het_problem <- combined_results %>% filter(heteroscedasticity_pval < 0.05)
pct_het <- round(nrow(het_problem) / nrow(combined_results) * 100, 1)
cat(sprintf("%d / %d DVs (%.1f%%) show heteroscedasticity\n", nrow(het_problem), nrow(combined_results), pct_het))
if (nrow(het_problem) > 0 && nrow(het_problem) < nrow(combined_results)) {
  cat("Affected DVs:\n")
  print(het_problem %>% select(model, dv, heteroscedasticity_pval))
}
cat("\n")

# Summary: Error scatter vs X correlation
cat("### ERROR SCATTER VS X (|r| > 0.3 indicates potential issue) ###\n")
err_x_problem <- combined_results %>% filter(abs(error_scatter_avg_vs_x_cor) > 0.3)
pct_err_x <- round(nrow(err_x_problem) / nrow(combined_results) * 100, 1)
cat(sprintf("%d / %d DVs (%.1f%%) show strong residual-predictor correlation\n", nrow(err_x_problem), nrow(combined_results), pct_err_x))
if (nrow(err_x_problem) > 0 && nrow(err_x_problem) < nrow(combined_results)) {
  cat("Affected DVs:\n")
  print(err_x_problem %>% select(model, dv, error_scatter_avg_vs_x_cor))
}
cat("\n")

# Summary: Error scatter vs Y correlation
cat("### ERROR SCATTER VS Y (|r| > 0.3 indicates systematic bias) ###\n")
err_y_problem <- combined_results %>% filter(abs(error_scatter_avg_vs_y_cor) > 0.3)
pct_err_y <- round(nrow(err_y_problem) / nrow(combined_results) * 100, 1)
cat(sprintf("%d / %d DVs (%.1f%%) show systematic prediction bias\n", nrow(err_y_problem), nrow(combined_results), pct_err_y))
if (nrow(err_y_problem) > 0 && nrow(err_y_problem) < nrow(combined_results)) {
  cat("Affected DVs:\n")
  print(err_y_problem %>% select(model, dv, error_scatter_avg_vs_y_cor))
}
cat("\n")

# Summary: Correlated variables
cat("### POSTERIOR CORRELATIONS (|r| > 0.7) ###\n")
corr_problem <- combined_results %>% filter(correlated_variables != "")
pct_corr <- round(nrow(corr_problem) / nrow(combined_results) * 100, 1)
cat(sprintf("%d / %d DVs (%.1f%%) have highly correlated posterior draws\n", nrow(corr_problem), nrow(combined_results), pct_corr))
if (nrow(corr_problem) > 0 && nrow(corr_problem) < nrow(combined_results)) {
  cat("Affected DVs:\n")
  print(corr_problem %>% select(model, dv, correlated_variables))
}
cat("\n")

cat(paste0(rep("=", 80), collapse = ""), "\n")
cat("DIAGNOSTICS COMPLETE!\n")
cat(paste0(rep("=", 80), collapse = ""), "\n")
}

  
  # Loop over DVs
  for (dv in dvs) {
    
    cat("  Processing DV:", dv, "\n")
    
    # Load fit
    fit_dir <- paste0(basepath, model, "/results/fits/", dv, "_fit.RData")
    
    tryCatch({
      load(fit_dir)
      
      # DEBUG: Check what variables are actually in the model data
      cat("    Available variables in fit1$data:\n")
      cat("   ", paste(names(fit1$data), collapse = ", "), "\n")
      cat("    Looking for spvar:", spvar, "\n")
      
      # Check if spvar exists in the data
      if (!spvar %in% names(fit1$data)) {
        cat("    WARNING: spvar", spvar, "not found in data. Skipping this DV.\n")
        next
      }
      
      # Initialize row for this DV
      dv_row <- data.frame(
        model = model,
        dv = dv,
        spvar = spvar,
        heteroscedasticity_pval = NA,
        error_scatter_avg_vs_x_cor = NA,
        error_scatter_avg_vs_y_cor = NA,
        correlated_variables = "",
        stringsAsFactors = FALSE
      )
      
      ##################### 
      ### HETEROSCEDASTICITY
      ##################### 
      
      # Calculate heteroscedasticity
      scedasticity_results <- check_heteroscedasticity(fit1)
      scedasticity_str <- capture.output(print(scedasticity_results))
      scedasticity_str <- paste(scedasticity_str, collapse = " ")
      
      # Extract p-value (between "p = " and ")")
      p_match <- regmatches(scedasticity_str, regexpr("p = [0-9.e-]+", scedasticity_str))
      if (length(p_match) > 0) {
        p_val <- as.numeric(sub("p = ", "", p_match))
        dv_row$heteroscedasticity_pval <- p_val
      }
      
      ##################### 
      ### ERROR SCATTER VS X (spvar)
      ##################### 
      
      # Plot Average posterior residual minus residual error across main predictor
      errors_x <- pp_check(fit1, type = "error_scatter_avg_vs_x", size = 1.1, x = spvar)
      
      # Extract data from the plot to calculate correlation
      errors_x_data <- errors_x$data
      if ("x" %in% names(errors_x_data) && "y" %in% names(errors_x_data)) {
        cor_x <- cor(errors_x_data$x, errors_x_data$y, use = "complete.obs")
        dv_row$error_scatter_avg_vs_x_cor <- abs(cor_x)
      }
      
      # Add to compiled PDF with label
      grid.arrange(
        textGrob(paste("DV:", dv), gp = gpar(fontsize = 14, fontface = "bold")),
        errors_x,
        ncol = 1,
        heights = c(0.1, 0.9)
      )
      
      ##################### 
      ### ERROR SCATTER VS Y
      ##################### 
      
      cat("    Starting ERROR SCATTER VS Y...\n")
      cat("    DV name:", dv, "\n")
      cat("    DV in fit1$data?", dv %in% names(fit1$data), "\n")
      
      errors_y <- pp_check(fit1, type = "error_scatter_avg")
      
      # Calculate correlation
      cat("    Attempting to extract DV values...\n")
      y <- fit1$data[[dv]]
      cat("    Length of y:", length(y), "\n")
      
      epred <- posterior_epred(fit1, n_draws = 10)
      cat("    Dimensions of epred:", dim(epred), "\n")
      
      avg_pred <- colMeans(epred)
      cat("    Length of avg_pred:", length(avg_pred), "\n")
      
      avg_error <- avg_pred - y
      cat("    Length of avg_error:", length(avg_error), "\n")
      
      cor_y <- cor(y, avg_error, use = "complete.obs")
      cat("    Correlation computed:", cor_y, "\n")
      
      dv_row$error_scatter_avg_vs_y_cor <- abs(cor_y)
      
      # Add to compiled PDF with label
      cat("    Adding to PDF...\n")
      dev.set(dev.list()[3])  # errors_y is the 3rd PDF opened
      grid.arrange(
        textGrob(paste("DV:", dv), gp = gpar(fontsize = 14, fontface = "bold")),
        errors_y,
        ncol = 1,
        heights = c(0.1, 0.9)
      )
      cat("    ERROR SCATTER VS Y complete.\n")
      
      ##################### 
      ### CHECK MODEL
      ##################### 
      cat("\nMade it to check_model()")
      
      tryCatch({
        print("made it to tryCatch")
        p <- check_model(fit1)
        print("ran check_model()")
        
        # Add to compiled PDF with label
        dev.set(dev_check_model)
        grid.newpage()
        grid.text(paste("DV:", dv), y = 0.98, gp = gpar(fontsize = 14, fontface = "bold"))
        print(p, newpage = FALSE, vp = viewport(y = 0.5, height = 0.9))
      }, error = function(e) {
        cat("    WARNING: check_model() failed for", dv, "- skipping this diagnostic\n")
        
        # Add a blank page with error message to PDF
        cat("\nNow we are gonna dev.set")
        dev.set(dev_check_model)
        cat("\nok now we will grid.newpage")
        grid.newpage()
        cat("\nCool -- now grid.text")
        grid.text(paste("DV:", dv, "\n\ncheck_model() failed - model could not be converted"), 
                  gp = gpar(fontsize = 12))
      })
      
      ##################### 
      ### POSTERIOR CORRELATIONS
      ##################### 
      
      cat("    Starting POSTERIOR CORRELATIONS...\n")
      
      tryCatch({
        # Extract posterior draws
        cat("    Extracting posterior draws...\n")
        draws <- as_draws_df(fit1)
        cat("    Number of draws:", nrow(draws), "\n")
        cat("    Draw column names:", paste(head(names(draws), 20), collapse = ", "), "\n")
        
        # Get all fixed effect names
        fixed_names <- grep("^b_", names(draws), value = TRUE)
        cat("    Fixed effect names found:", paste(fixed_names, collapse = ", "), "\n")
        cat("    Number of fixed effects:", length(fixed_names), "\n")
        
        spvar_name <- paste0("b_", spvar)
        cat("    Looking for spvar_name:", spvar_name, "\n")
        cat("    Is spvar_name in fixed_names?", spvar_name %in% fixed_names, "\n")
        
        if (!spvar_name %in% fixed_names) {
          cat("    WARNING: spvar_name not found in posterior draws. Skipping posterior correlations.\n")
        } else {
          other_vars <- setdiff(fixed_names, spvar_name)
          cat("    Number of other variables to correlate:", length(other_vars), "\n")
          
          # Track correlated variables (|r| > 0.7 as threshold)
          correlated_vars <- c()
          
          cat("    Switching to pairplots PDF device...\n")
          dev.set(dev_pairplots)
          cat("    Current device:", dev.cur(), "\n")
          
          # Add DV label at top
          cat("    Creating new page with DV label...\n")
          grid.newpage()
          grid.text(paste("DV:", dv), gp = gpar(fontsize = 14, fontface = "bold"))
          
          cat("    Looping over", length(other_vars), "other variables...\n")
          for (i in seq_along(other_vars)) {
            x <- other_vars[i]
            cat("      Processing variable", i, "of", length(other_vars), ":", x, "\n")
            
            # Calculate Pearson's r
            r <- cor(draws[[spvar_name]], draws[[x]], use = "complete.obs")
            cat("        Correlation:", r, "\n")
            
            # Track if highly correlated
            if (abs(r) > 0.7) {
              var_clean <- gsub("^b_", "", x)
              correlated_vars <- c(correlated_vars, paste0(var_clean, "(", round(r, 2), ")"))
              cat("        HIGH CORRELATION DETECTED!\n")
            }
            
            # Make scatterplot
            cat("        Creating scatterplot...\n")
            p <- ggplot(draws, aes_string(x = spvar_name, y = x)) +
              geom_point(alpha = 0.2, size = 0.5) +
              theme_minimal() +
              labs(
                title = paste0(spvar_name, " vs ", x),
                subtitle = sprintf("Pearson's r = %.3f", r),
                x = spvar_name,
                y = x
              )
            print(p)
            cat("        Plot printed.\n")
          }
          
          # Store correlated variables
          if (length(correlated_vars) > 0) {
            cat("    Found", length(correlated_vars), "highly correlated variables\n")
            dv_row$correlated_variables <- paste(correlated_vars, collapse = "; ")
          } else {
            cat("    No highly correlated variables found\n")
          }
        }
        
        cat("    POSTERIOR CORRELATIONS complete.\n")
        
      }, error = function(e) {
        cat("    ERROR in POSTERIOR CORRELATIONS:", conditionMessage(e), "\n")
        cat("    Stack trace:\n")
        print(sys.calls())
      })
      
      # Add row to results
      model_results <- rbind(model_results, dv_row)
      
    }, error = function(e) {
      cat("    ERROR processing", dv, ":", conditionMessage(e), "\n")
    })
  }
  
  # Close all PDF devices
  dev.off()  # pairplots
  dev.off()  # errors_y
  dev.off()  # errors_x
  dev.off()  # check_model
  
  # Save results for this model
  write.csv(model_results, paste0(diagnosticpath, "/diagnostics_summary.csv"), row.names = FALSE)
  
  # Store in master list
  all_results[[model]] <- model_results
  
  cat("\nCompleted model:", model, "\n")
  cat("Results saved to:", paste0(diagnosticpath, "/diagnostics_summary.csv"), "\n\n")
}

##################### 
### PRINT SUMMARY ACROSS ALL MODELS
##################### 

cat("\n", paste0(rep("=", 80), collapse = ""), "\n")
cat("OVERALL SUMMARY ACROSS ALL MODELS\n")
cat(paste0(rep("=", 80), collapse = ""), "\n\n")

# Combine all results
combined_results <- bind_rows(all_results)

# Summary: Heteroscedasticity
cat("### HETEROSCEDASTICITY (p < 0.05 indicates problem) ###\n")
het_problem <- combined_results %>% filter(heteroscedasticity_pval < 0.05)
pct_het <- round(nrow(het_problem) / nrow(combined_results) * 100, 1)
cat(sprintf("%d / %d DVs (%.1f%%) show heteroscedasticity\n", nrow(het_problem), nrow(combined_results), pct_het))
if (nrow(het_problem) > 0 && nrow(het_problem) < nrow(combined_results)) {
  cat("Affected DVs:\n")
  print(het_problem %>% select(model, dv, heteroscedasticity_pval))
}
cat("\n")

# Summary: Error scatter vs X correlation
cat("### ERROR SCATTER VS X (|r| > 0.3 indicates potential issue) ###\n")
err_x_problem <- combined_results %>% filter(abs(error_scatter_avg_vs_x_cor) > 0.3)
pct_err_x <- round(nrow(err_x_problem) / nrow(combined_results) * 100, 1)
cat(sprintf("%d / %d DVs (%.1f%%) show strong residual-predictor correlation\n", nrow(err_x_problem), nrow(combined_results), pct_err_x))
if (nrow(err_x_problem) > 0 && nrow(err_x_problem) < nrow(combined_results)) {
  cat("Affected DVs:\n")
  print(err_x_problem %>% select(model, dv, error_scatter_avg_vs_x_cor))
}
cat("\n")

# Summary: Error scatter vs Y correlation
cat("### ERROR SCATTER VS Y (|r| > 0.3 indicates systematic bias) ###\n")
err_y_problem <- combined_results %>% filter(abs(error_scatter_avg_vs_y_cor) > 0.3)
pct_err_y <- round(nrow(err_y_problem) / nrow(combined_results) * 100, 1)
cat(sprintf("%d / %d DVs (%.1f%%) show systematic prediction bias\n", nrow(err_y_problem), nrow(combined_results), pct_err_y))
if (nrow(err_y_problem) > 0 && nrow(err_y_problem) < nrow(combined_results)) {
  cat("Affected DVs:\n")
  print(err_y_problem %>% select(model, dv, error_scatter_avg_vs_y_cor))
}
cat("\n")

# Summary: Correlated variables
cat("### POSTERIOR CORRELATIONS (|r| > 0.7) ###\n")
corr_problem <- combined_results %>% filter(correlated_variables != "")
pct_corr <- round(nrow(corr_problem) / nrow(combined_results) * 100, 1)
cat(sprintf("%d / %d DVs (%.1f%%) have highly correlated posterior draws\n", nrow(corr_problem), nrow(combined_results), pct_corr))
if (nrow(corr_problem) > 0 && nrow(corr_problem) < nrow(combined_results)) {
  cat("Affected DVs:\n")
  print(corr_problem %>% select(model, dv, correlated_variables))
}
cat("\n")

cat(paste0(rep("=", 80), collapse = ""), "\n")
cat("DIAGNOSTICS COMPLETE!\n")
cat(paste0(rep("=", 80), collapse = ""), "\n")
}