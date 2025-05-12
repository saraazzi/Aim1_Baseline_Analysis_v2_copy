library(jtools)
library(interactions)
library(dplyr)
library(purrr)

# Define variables
dvs <- c('pdi_conviction', 'absorption_tot_bl', 'lshs_total', 'phq9_tot', 'perseverative_errors', 
         'total_vch_trials', 'total_ch_trials', 'ach_task_short_baseline_nu', 'vch_short_psychedelic_bl_nu', 
         'ffmq_total_bl', 'asi_tot', 'regressive_errors', 'x3_median_ach', 'x3_median_vch', 
         'ach_task_short_baseline_x2_change', 'vch_short_psychedelic_bl_x2_change', 
         'ach_task_short_baseline_x3_change', 'vch_short_psychedelic_bl_x3_change')

modeltypes <- c("gaussian_norm", "binomial_hierarchial")
times <- c('life', 'month')
modvars <- c("chat_ah_tot", "chat_vh_tot", "psych_spectrum_v2")

# Initialize results dataframe
results_df <- tibble(
  dv = character(),
  time = character(),
  modeltype = character(),
  moderator = character(),
  slope0 = numeric(),
  slope1 = numeric(),
  slope2 = numeric()
)

safe_slope_extraction <- function(model, pred, modx, data, dv_name) {
  tryCatch({
    # First try terciles
    ss <- sim_slopes(model, pred = pred, modx = modx, modx.values = "terciles")
    
    # Get actual values used (important for fallbacks)
    mod_vals <- ss$modx.values
    
    list(
      slopes = ss$slopes$Est.,
      mod_values = mod_vals,
      method = "terciles"
    )
  }, error = function(e) {
    if (grepl("'names' attribute \\[3\\] must be the same length as the vector \\[2\\]", e$message)) {
      tryCatch({
        # Try quartiles
        q1 <- quantile(data[[modx]], 0.25, na.rm = TRUE)
        q3 <- quantile(data[[modx]], 0.75, na.rm = TRUE)
        ss <- sim_slopes(model, pred = pred, modx = modx, modx.values = c(q1, q3))
        
        list(
          slopes = c(ss$slopes$Est., NA),  # Pad with NA for 3 columns
          mod_values = c(q1, q3, NA),
          method = "quartiles"
        )
      }, error = function(e) {
        # Fallback to mean ± SD
        ss <- sim_slopes(model, pred = pred, modx = modx, modx.values = "mean-sd")
        
        list(
          slopes = ss$slopes$Est.,
          mod_values = ss$modx.values,
          method = "mean-sd"
        )
      })
    } else {
      message("General error: ", e$message)
      return(list(slopes = rep(NA, 3), mod_values = rep(NA, 3), method = "error"))
    }
  })
}

# Main analysis loop
for (modeltype in modeltypes) {
  for (time in times) {
    for (dv in dvs) {
      # File loading code remains the same
      rdata_file <- sprintf(
        "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_psychosisinterxn/results/fits/%s_fit.RData",
        modeltype, time, dv
      )
      
      if (!file.exists(rdata_file)) next
      load(rdata_file)
      if (!exists("fit1")) next
      
      model_data <- fit1$data
      if (is.null(model_data)) model_data <- model.frame(fit1)
      
      predictor <- paste0("psycheduse_", time, "_nomic")
      
      for (mod in modvars) {
        if (!mod %in% colnames(model_data)) next
        
        # Get slopes and plot data
        slope_data <- safe_slope_extraction(fit1, predictor, mod, model_data, dv)
        
        # Create plot using the actual values used
        tryCatch({
          plt <- interact_plot(
            model = fit1,
            pred = !!predictor,
            modx = !!mod,
            modx.values = slope_data$mod_values,
            partial.residuals = TRUE,
            plot.points = TRUE,
            jitter = 0.1
          )
          
          # Save plot (your existing code)
        }, error = function(e) message("Plot failed: ", e$message))
        
        # Store results
        results_df <- results_df %>%
          add_row(
            dv = dv,
            time = time,
            modeltype = modeltype,
            moderator = mod,
            slope0 = slope_data$slopes[1],
            slope1 = slope_data$slopes[2],
            slope2 = slope_data$slopes[3]
          )
      }
      rm(fit1)
    }
  }
}

# Save results
write_csv(
  results_df,
  "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/interaction_slopes.csv"
)