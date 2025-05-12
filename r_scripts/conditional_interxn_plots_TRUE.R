library(brms)
library(ggplot2)
library(dplyr)

# Define variables
dv_list <- c('pdi_conviction', 'absorption_tot_bl', 'lshs_total', 'phq9_tot',
             'perseverative_errors', 'total_vch_trials', 'total_ch_trials',
             'ach_task_short_baseline_nu', 'vch_short_psychedelic_bl_nu',
             'ffmq_total_bl', 'asi_tot', 'regressive_errors', 'x3_median_ach',
             'x3_median_vch', 'ach_task_short_baseline_x2_change',
             'vch_short_psychedelic_bl_x2_change', 'ach_task_short_baseline_x3_change',
             'vch_short_psychedelic_bl_x3_change')

modeltype_list <- c("gaussian_norm", "binomial_hierarchial")
time_list <- c('life', 'month')

modvar_specs <- list(
  chat_ah_tot = list(medians = c(-0.539, 0.289, 1.118), n_slopes = 3),
  chat_vh_tot = list(medians = c(-0.56, 0.837), n_slopes = 2)
)

# Initialize results dataframe
results_df <- data.frame(
  dv = character(),
  modeltype = character(),
  time = character(),
  chat_ah_tot_slope0 = numeric(),
  chat_ah_tot_slope1 = numeric(),
  chat_ah_tot_slope2 = numeric(),
  chat_vh_tot_slope0 = numeric(),
  chat_vh_tot_slope1 = numeric(),
  stringsAsFactors = FALSE
)

for (dv in dv_list) {
  for (modeltype in modeltype_list) {
    for (time in time_list) {
      # Construct file paths
      base_path <- file.path(
        "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim",
        modeltype,
        paste0("covariates", time, "_psychosisinterxn")
      )
      
      fit_path <- file.path(base_path, "results/fits", paste0(dv, "_fit.RData"))
      
      # Load model fit
      if (!file.exists(fit_path)) {
        warning(paste("File not found:", fit_path))
        next
      }
      
      load(fit_path)  # Loads fit1
      
      # Process each moderator variable
      slopes_list <- list()
      
      for (modvar in names(modvar_specs)) {
        spec <- modvar_specs[[modvar]]
        predictor <- paste0("psycheduse_", time, "_nomic")
        
        # Check interaction term order
        interaction_term <- paste0(predictor, ":", modvar)
        reverse_interaction <- paste0(modvar, ":", predictor)
        
        # Verify terms exist with fallback
        if (!interaction_term %in% rownames(fixef(fit1))) {
          if (reverse_interaction %in% rownames(fixef(fit1))) {
            interaction_term <- reverse_interaction
            message(paste("Using reverse interaction term for", dv, modeltype, time))
          } else {
            warning(paste("Both interaction terms missing for", dv, modeltype, time,
                          "- Skipping. Missing terms:", interaction_term, "and", reverse_interaction))
            next
          }
        }
        
        required_terms <- c(predictor, modvar, interaction_term)
        if (!all(required_terms %in% rownames(fixef(fit1)))) {
          warning(paste("Missing terms in", dv, modeltype, time, "- Skipping. Missing:",
                        paste(setdiff(required_terms, rownames(fixef(fit1))), collapse = ", ")))
          next
        }
        
        print("All the terms are in the model -- lets calculate slopes!")
        
        # Calculate slopes
        main_eff <- fixef(fit1)[predictor, "Estimate"]
        int_eff <- fixef(fit1)[interaction_term, "Estimate"]
        slopes <- main_eff + int_eff * spec$medians
        
        print("Slopes calculated -- store em!")
        # Store slopes
        slope_names <- paste0(modvar, "_slope", 0:(spec$n_slopes-1))
        slopes_list[slope_names] <- as.list(slopes)
        
        print("Time to plot!")
        # Create custom plot data
        pred_data <- fit1$data %>%
          select(all_of(c(predictor, modvar))) %>%
          na.omit()
        
        x_range <- seq(min(pred_data[[predictor]]), 
                       max(pred_data[[predictor]]), 
                       length.out = 100)
        
        plot_data <- data.frame()
        for (i in seq_along(spec$medians)) {
          mod_value <- spec$medians[i]
          y_hat <- fixef(fit1)[1, "Estimate"] + 
            main_eff * x_range +
            fixef(fit1)[modvar, "Estimate"] * mod_value +
            int_eff * x_range * mod_value
          
          plot_data <- rbind(plot_data,
                             data.frame(
                               x = x_range,
                               y = y_hat,
                               Tercile = factor(i),
                               Moderator = mod_value
                             ))
        }
        
        # Create plot
        p <- ggplot() +
          geom_point(data = fit1$data,
                     aes(x = .data[[predictor]], 
                         y = .data[[dv]]),
                     alpha = 0.2) +
          geom_line(data = plot_data,
                    aes(x = x, y = y, color = Tercile),
                    size = 1.5) +
          scale_color_manual(
            values = c("#E41A1C", "#377EB8", "#4DAF4A")[1:spec$n_slopes],
            labels = paste("Tercile", 1:spec$n_slopes, 
                           "\n(", round(spec$medians, 2), ")")
          ) +
          labs(title = paste(dv, "~", predictor, "*", modvar),
               subtitle = paste("Model:", modeltype, "| Time:", time),
               x = predictor,
               y = dv,
               color = "Moderator") +
          theme_bw()
        
        print("printed the plot!")
        
        # Save plot
        vis_path <- file.path(base_path, "results/visualizations")
        if (!dir.exists(vis_path)) dir.create(vis_path, recursive = TRUE)
        
        ggsave(
          filename = file.path(vis_path, paste0("interxn_", modvar, "_", dv, ".png")),
          plot = p,
          width = 8,
          height = 6
        )
      }
      
      # Add results to dataframe
      if (length(slopes_list) > 0) {
        results_df <- results_df %>%
          add_row(
            dv = dv,
            modeltype = modeltype,
            time = time,
            !!!slopes_list
          )
        print("did it!")
      }
    }
  }
}

# Create output directory if needed
output_dir <- "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Save results
write.csv(
  results_df,
  file = file.path(output_dir, "interaction_slopes_results.csv"),
  row.names = FALSE
)