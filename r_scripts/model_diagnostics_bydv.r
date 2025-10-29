# Load libs
.libPaths(c("~/R/4.2", .libPaths()))
library(tidyverse)
library(brms)
library(glue)
library(tidyr)
library(zoo)
library(bayesplot)
library(rstan)
library(posterior)
library(performance)
library(htmltools)
library(gridExtra)
library(grid)

##################### 
### SETUP
##################### 
args = commandArgs(trailingOnly = TRUE)

basepath <- paste0("/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/", args[1], "/")
model <- args[2]  # Change this to process different models

cat("\n", paste0(rep("=", 80), collapse = ""), "\n")
cat("PROCESSING MODEL:", model, "\n")
cat(paste0(rep("=", 80), collapse = ""), "\n\n")

# Load dataframe for this model
df <- read.csv(paste0("/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/covariate_dfs/df_", model, ".csv"))

# Identify spvar based on model name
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

cat("Identified spvar:", spvar, "\n\n")

# Get list of DVs from fits directory
fits_dir <- paste0(basepath, model, "/results/fits/")
dv_files <- list.files(fits_dir, pattern = "_fit\\.RData$", full.names = FALSE)
dvs <- gsub("_fit\\.RData$", "", dv_files)

cat("Found", length(dvs), "DVs to process\n\n")

# Create diagnostics directory
diagnosticpath <- paste0(basepath, model, "/results/diagnostics")
dir.create(diagnosticpath, recursive = TRUE, showWarnings = FALSE)

##################### 
### LOOP OVER DVS
##################### 

for (i in seq_along(dvs)) {
  dv <- dvs[i]
  
  cat(sprintf("  Processing DV %d/%d: %s\n", i, length(dvs), dv))
  
  # Load fit
  fit_file <- paste0(fits_dir, dv, "_fit.RData")
  
  tryCatch({
    load(fit_file)
    
    # Check if spvar exists in the data
    if (!spvar %in% names(fit1$data)) {
      cat("    WARNING: spvar", spvar, "not found in data. Skipping.\n")
      next
    }
    
    # Initialize diagnostics data frame for this DV
    dv_diagnostics <- data.frame(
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
    
    cat("    Computing heteroscedasticity...\n")
    scedasticity_results <- check_heteroscedasticity(fit1)
    scedasticity_str <- capture.output(print(scedasticity_results))
    scedasticity_str <- paste(scedasticity_str, collapse = " ")
    
    # Extract p-value
    p_match <- regmatches(scedasticity_str, regexpr("p = [0-9.e-]+", scedasticity_str))
    if (length(p_match) > 0) {
      p_val <- as.numeric(sub("p = ", "", p_match))
      dv_diagnostics$heteroscedasticity_pval <- p_val
    }
    
    ##################### 
    ### ERROR SCATTER VS X (spvar)
    ##################### 
    
    cat("    Generating error scatter vs X...\n")
    errors_x <- pp_check(fit1, type = "error_scatter_avg_vs_x", size = 1.1, x = spvar)
    
    # Calculate correlation
    errors_x_data <- errors_x$data
    if ("x" %in% names(errors_x_data) && "y" %in% names(errors_x_data)) {
      cor_x <- cor(errors_x_data$x, errors_x_data$y, use = "complete.obs")
      if (!is.na(cor_x) && is.finite(cor_x)) {
        dv_diagnostics$error_scatter_avg_vs_x_cor <- abs(cor_x)
      }
    }
    
    # Save plot
    errors_x_plot <- errors_x + 
      labs(title = paste("Error Scatter vs", spvar),
           subtitle = paste("DV:", dv))
    
    ggsave(
      filename = paste0(diagnosticpath, "/", dv, "_error_scatter_vs_x.png"),
      plot = errors_x_plot,
      width = 8,
      height = 6,
      dpi = 300
    )
    
    ##################### 
    ### ERROR SCATTER VS Y
    ##################### 
    
    cat("    Generating error scatter vs Y...\n")
    errors_y <- pp_check(fit1, type = "error_scatter_avg")
    
    # Calculate correlation
    y <- fit1$data[[dv]]
    epred <- posterior_epred(fit1, ndraws = 100)
    avg_pred <- colMeans(epred)
    avg_error <- avg_pred - y
    
    cor_y <- cor(y, avg_error, use = "complete.obs")
    if (!is.na(cor_y) && is.finite(cor_y)) {
      dv_diagnostics$error_scatter_avg_vs_y_cor <- abs(cor_y)
    }
    
    # Save plot
    errors_y_plot <- errors_y + 
      labs(title = "Error Scatter vs Observed Y",
           subtitle = paste("DV:", dv))
    
    ggsave(
      filename = paste0(diagnosticpath, "/", dv, "_error_scatter_vs_y.png"),
      plot = errors_y_plot,
      width = 8,
      height = 6,
      dpi = 300
    )
    
    ##################### 
    ### CHECK MODEL
    ##################### 
    
    cat("    Running check_model()...\n")
    
    tryCatch({
      check_result <- check_model(fit1)
      
      # Save as PNG using png() device since check_model doesn't return ggplot
      png(
        filename = paste0(diagnosticpath, "/", dv, "_check_model.png"),
        width = 3300,
        height = 2550,
        res = 300
      )
      plot(check_result)
      dev.off()
      
      cat("    check_model() complete.\n")
      
    }, error = function(e) {
      cat("    WARNING: check_model() failed:", conditionMessage(e), "\n")
    })
    
    ##################### 
    ### POSTERIOR CORRELATIONS
    ##################### 
    
    cat("    Computing posterior correlations...\n")
    
    tryCatch({
      # Extract posterior draws
      draws <- as_draws_df(fit1)
      
      # Get all fixed effect names
      fixed_names <- grep("^b_", names(draws), value = TRUE)
      
      if (!spvar_name %in% fixed_names) {
        cat("    WARNING: spvar not found in posterior draws. Skipping correlations.\n")
      } else {
        other_vars <- setdiff(fixed_names, spvar_name)
        
        # Track correlated variables (|r| > 0.7)
        correlated_vars <- c()
        
        # Create correlation plots
        for (var in other_vars) {
          # Calculate Pearson's r
          r <- cor(draws[[spvar_name]], draws[[var]], use = "complete.obs")
          
          # Track if highly correlated
          if (abs(r) > 0.7) {
            var_clean <- gsub("^b_", "", var)
            correlated_vars <- c(correlated_vars, paste0(var_clean, "(", round(r, 2), ")"))
          }
          
          # Make scatterplot
          p <- ggplot(draws, aes_string(x = spvar_name, y = var)) +
            geom_point(alpha = 0.2, size = 0.5) +
            theme_minimal() +
            labs(
              title = paste("Posterior Correlation:", spvar_name, "vs", var),
              subtitle = sprintf("DV: %s | Pearson's r = %.3f", dv, r),
              x = spvar_name,
              y = var
            )
          
          # Clean variable name for filename
          var_clean_filename <- gsub("^b_", "", var)
          var_clean_filename <- gsub("[^A-Za-z0-9_]", "_", var_clean_filename)
          
          ggsave(
            filename = paste0(diagnosticpath, "/", dv, "_posterior_corr_", var_clean_filename, ".png"),
            plot = p,
            width = 7,
            height = 7,
            dpi = 300
          )
        }
        
        # Store correlated variables
        if (length(correlated_vars) > 0) {
          dv_diagnostics$correlated_variables <- paste(correlated_vars, collapse = "; ")
        }
      }
      
      cat("    Posterior correlations complete.\n")
      
    }, error = function(e) {
      cat("    ERROR in posterior correlations:", conditionMessage(e), "\n")
    })
    
    ##################### 
    ### SAVE DIAGNOSTICS CSV
    ##################### 
    
    write.csv(
      dv_diagnostics,
      paste0(diagnosticpath, "/", dv, "_diagnostics.csv"),
      row.names = FALSE
    )
    
    cat("    Diagnostics saved for", dv, "\n\n")
    
  }, error = function(e) {
    cat("    ERROR processing", dv, ":", conditionMessage(e), "\n\n")
  })
}

cat(paste0(rep("=", 80), collapse = ""), "\n")
cat("DIAGNOSTICS COMPLETE FOR MODEL:", model, "\n")
cat(paste0(rep("=", 80), collapse = ""), "\n")