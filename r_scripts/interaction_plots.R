
library(jtools)
library(ggplot2)
library(brms)
library(interactions)

# Define variables
dvs <- c('pdi_conviction', 'absorption_tot_bl', 'lshs_total', 'phq9_tot', 'perseverative_errors', 
         'total_vch_trials', 'total_ch_trials', 'ach_task_short_baseline_nu', 'vch_short_psychedelic_bl_nu', 
         'ffmq_total_bl', 'asi_tot', 'regressive_errors', 'x3_median_ach', 'x3_median_vch', 
         'ach_task_short_baseline_x2_change', 'vch_short_psychedelic_bl_x2_change', 
         'ach_task_short_baseline_x3_change', 'vch_short_psychedelic_bl_x3_change')

modeltypes <- c("gaussian_norm", "binomial_hierarchial")
times <- c('life', 'month')
# modvars <- c("asi_tot", "chat_ah_tot", "chat_vh_tot")
modvars <- c("chat_ah_tot", "chat_vh_tot")#,"psych_spectrum_v2")

# Function to safely create interaction plot
safe_interact_plot <- function(model, pred, modx, data, dv_name) {
  # First attempt with terciles
  tryCatch({
    interact_plot(
      model = model,
      pred = !!pred,
      modx = !!modx,
      partial.residuals = TRUE,
      plot.points = TRUE,
      jitter = 0.1,
      point.shape = TRUE,
      modx.values = "terciles"
    )
  }, error = function(e) {
    # Handle specific names attribute error
    if (grepl("'names' attribute \\[3\\] must be the same length as the vector \\[2\\]", e$message)) {
      message("Falling back to median-based plotting for ", modx, " in ", dv_name)
      
      # Calculate median values
      mod_values <- data[[modx]]
      med <- median(mod_values, na.rm = TRUE)
      q1 <- quantile(mod_values, 0.25, na.rm = TRUE)
      q3 <- quantile(mod_values, 0.75, na.rm = TRUE)
      
      # Try different median-based approaches
      tryCatch({
        interact_plot(
          model = model,
          pred = !!pred,
          modx = !!modx,
          partial.residuals = TRUE,
          plot.points = TRUE,
          jitter = 0.1,
          point.shape = TRUE,
          modx.values = c(q1, q3),
          modx.labels = c("25th Percentile", "75th Percentile")
        )
      }, error = function(e) {
        message("Median-based attempt failed, trying mean ± SD for ", modx, " in ", dv_name)
        interact_plot(
          model = model,
          pred = !!pred,
          modx = !!modx,
          partial.residuals = TRUE,
          plot.points = TRUE,
          jitter = 0.1,
          point.shape = TRUE,
          modx.values = "mean-sd"
        )
      })
    } else {
      message("General error for ", dv_name, " with moderator ", modx, ": ", e$message)
      return(NULL)
    }
  })
}


# Main loop
for (modeltype in modeltypes) {
  for (time in times) {
    for (dv in dvs) {
      # Construct file paths
      rdata_file <- sprintf(
        # "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_asi_psychosisinterxn/results/fits/%s_fit.RData",
        "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_psychosisinterxn/results/fits/%s_fit.RData",
        modeltype, time, dv
      )
      
      if (!file.exists(rdata_file)) {
        message("File not found: ", rdata_file)
        next
      }
      
      # Load model fit
      load(rdata_file)  # Object should be named fit1
      
      # Verify fit1 exists
      if (!exists("fit1")) {
        message("fit1 object not found in: ", rdata_file)
        next
      }
      
      # Get model data
      model_data <- fit1$data
      if (is.null(model_data)) {
        model_data <- model.frame(fit1)
      }
      
      for (mod in modvars) {
        # Skip if moderator not in model
        if (!mod %in% colnames(model_data)) {
          message("Moderator ", mod, " not found in model for DV: ", dv)
          next
        }
        
        predictor <- paste0("psycheduse_", time, "_nomic")
        
        # Generate plot
        plt <- safe_interact_plot(
          model = fit1,
          pred = predictor,
          modx = mod,
          data = model_data,
          dv_name = dv
        )
        
        if (!is.null(plt)) {
          # Create output directory
          output_dir <- sprintf(
            "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_psychosisinterxn/results/visualizations",
            modeltype, time
          )
          if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
          
          # Save plot
          output_file <- file.path(output_dir, sprintf("interxn_%s_%s.png", mod, dv))
          ggsave(output_file, plt, width = 8, height = 6, dpi = 300)
        }
      }
      
      # Clean up fit1 to avoid conflicts in next iteration
      rm(fit1)
    }
  }
}
# # Define variables
# dvs <- c('pdi_conviction', 'absorption_tot_bl', 'lshs_total', 'phq9_tot', 'perseverative_errors', 
#          'total_vch_trials', 'total_ch_trials', 'ach_task_short_baseline_nu', 'vch_short_psychedelic_bl_nu', 
#          'ffmq_total_bl', 'regressive_errors', 'x3_median_ach', 'x3_median_vch', 
#          'ach_task_short_baseline_x2_change', 'vch_short_psychedelic_bl_x2_change', 
#          'ach_task_short_baseline_x3_change', 'vch_short_psychedelic_bl_x3_change')
# 
# modeltypes <- c("gaussian_norm", "binomial_hierarchial")
# times <- c('life', 'month')
# modvars <- c("asi_tot", "chat_ah_tot", "chat_vh_tot")
# 
# # Main loop
# for (modeltype in modeltypes) {
#   for (time in times) {
#     for (dv in dvs) {
#       # Construct file paths
#       rdata_file <- sprintf(
#         "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_asi_psychosisinterxn/results/fits/%s_fit.RData",
#         modeltype, time, dv
#       )
#       
#       if (!file.exists(rdata_file)) {
#         message("File not found: ", rdata_file)
#         next
#       }
#       
#       # Load model fit
#       load(rdata_file)  # Object should be named fit1
#       
#       # Verify fit1 exists
#       if (!exists("fit1")) {
#         message("fit1 object not found in: ", rdata_file)
#         next
#       }
#       
#       for (mod in modvars) {
#         # Generate plot
#         predictor <- paste0("psycheduse_", time, "_nomic")
#         
#         tryCatch({
#           plt <- interact_plot(
#             model = fit1,
#             pred = !!predictor,
#             modx = !!mod,
#             partial.residuals = TRUE,
#             plot.points = TRUE,
#             jitter = 0.1,
#             point.shape = TRUE,
#             modx.values = "terciles"
#           )
#           
#           # Create output directory
#           output_dir <- sprintf(
#             "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_asi_psychosisinterxn/results/visualizations",
#             modeltype, time
#           )
#           if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
#           
#           # Save plot
#           output_file <- file.path(output_dir, sprintf("interxn_%s_%s.png", mod, dv))
#           ggsave(output_file, plt, width = 8, height = 6, dpi = 300)
#           
#         }, error = function(e) {
#           message("Error generating plot for:\n",
#                   "DV: ", dv, "\n",
#                   "Model: ", modeltype, "\n",
#                   "Time: ", time, "\n",
#                   "Moderator: ", mod, "\n",
#                   "Error: ", e$message)
#         })
#       }
#     }
#   }
# }