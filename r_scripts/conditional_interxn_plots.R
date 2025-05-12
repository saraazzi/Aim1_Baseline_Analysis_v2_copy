library(brms)
library(ggplot2)
library(tidyverse)


# Define variables
dvs <- c('pdi_conviction', 'absorption_tot_bl', 'lshs_total', 'phq9_tot', 'perseverative_errors', 
         'total_vch_trials', 'total_ch_trials', 'ach_task_short_baseline_nu', 'vch_short_psychedelic_bl_nu', 
         'ffmq_total_bl', 'asi_tot', 'regressive_errors', 'x3_median_ach', 'x3_median_vch', 
         'ach_task_short_baseline_x2_change', 'vch_short_psychedelic_bl_x2_change', 
         'ach_task_short_baseline_x3_change', 'vch_short_psychedelic_bl_x3_change')

modeltypes <- c("gaussian_norm", "binomial_hierarchial")
times <- c('life', 'month')
modvars <- c("chat_ah_tot", "chat_vh_tot", "psych_spectrum_v2")
cutoffs <- list(
  chat_ah_tot = 0.291697,
  chat_vh_tot = 0.788198,
  psych_spectrum_v2 = NULL # Binary
)

# Initialize results dataframe
results_df <- tibble(
  dv = character(),
  time = character(),
  modeltype = character(),
  moderator = character(),
  group = character(),
  slope = numeric(),
  stringsAsFactors = FALSE
)

# Main analysis loop
for (modeltype in modeltypes) {
  for (time in times) {
    for (dv in dvs) {
      # Construct file path
      rdata_file <- sprintf(
        "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_psychosisinterxn/results/fits/%s_fit.RData",
        modeltype, time, dv
      )
      
      if (!file.exists(rdata_file)) {
        message("File not found: ", rdata_file)
        next
      }
      
      # Load model
      load(rdata_file)
      if (!exists("fit1")) {
        message("fit1 object not found in: ", rdata_file)
        next
      }
      
      # Get model data
      model_data <- fit1$data %||% model.frame(fit1)
      
      # Get predictor name
      predictor <- paste0("psycheduse_", time, "_nomic")
      
      # Process each moderator
      for (mod in modvars) {
        if (!mod %in% colnames(model_data)) {
          message("Moderator ", mod, " not found in model for DV: ", dv)
          next
        }
        
        # Create grouping factor

        if (mod == "psych_spectrum_v2") {
          # Binary variable
          model_data$mod_group <- factor(model_data[[mod]], levels = c(0, 1))
        }
        # else if (mod %in% c("chat_ah_tot", "chat_vh_tot")) {
        #     cutoff <- cutoffs[[mod]]
        #     model_data$mod_group <- cut(
        #       model_data[[mod]],
        #       breaks = c(-Inf, cutoff - 0.001, cutoff + 0.001, Inf),
        #       labels = c("Low", "At_Cutoff", "High"),
        #       include.lowest = TRUE
        #     )
        #     
        #     # Verify group counts
        #     print(table(model_data$mod_group, useNA = "always"))
        #   }
        else{
          # Continuous variables with custom cutoffs
          cutoff <- cutoffs[[mod]]
          model_data$mod_group <- cut(model_data[[mod]],
                                      breaks = c(-Inf, cutoff, Inf),
                                      labels = c("Low", "High"))
        }

        
        # Get coefficients
        fe <- brms::fixef(fit1)
        int_term <- grep(paste0(predictor, ":", mod, "|", mod, ":", predictor),
                         rownames(fe), value = TRUE)
        
        if (length(int_term) == 0) {
          message("No interaction term found for ", predictor, " * ", mod)
          next
        }
        
        # Calculate slopes for each group
        slopes <- model_data %>%
          group_by(mod_group) %>%
          summarise(
            slope = fe[predictor, "Estimate"] + fe[int_term, "Estimate"] * mean(.data[[mod]]),
            .groups = "drop"
          )
        
        # Store results
        results_df <- results_df %>%
          bind_rows(
            slopes %>%
              mutate(
                dv = dv,
                time = time,
                modeltype = modeltype,
                moderator = mod
              ) %>%
              select(dv, time, modeltype, moderator, group = mod_group, slope)
          )
        
        # Create plot
        plt <- ggplot(model_data, aes(x = .data[[predictor]], y = .data[[dv]])) +
          geom_point(aes(color = mod_group), alpha = 0.5) +
          geom_smooth(aes(color = mod_group), method = "lm", se = FALSE) +
          labs(title = paste("DV:", dv, "| Moderator:", mod),
               x = predictor,
               color = "Moderator Group") +
          theme_bw()
        
        # Save plot
        output_dir <- sprintf(
          "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_psychosisinterxn/results/visualizations",
          modeltype, time
        )
        if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
        
        output_file <- file.path(output_dir, sprintf("interxn_%s_%s.png", mod, dv))
        ggsave(output_file, plt, width = 8, height = 6, dpi = 300)
      }
      
      rm(fit1)
      gc()
    }
  }
}

# Save results
write_csv(
  results_df,
  "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/interxn_slopes.csv"
)


# ## Code for dividing into 3 variables:         if (mod %in% c("chat_ah_tot", "chat_vh_tot")) {
# cutoff <- cutoffs[[mod]]
# model_data$mod_group <- case_when(
#   model_data[[mod]] < cutoff - 0.01 ~ "Low",
#   model_data[[mod]] > cutoff + 0.01 ~ "High",
#   TRUE ~ "At_Cutoff"  # Values within ±0.01 of cutoff
# ) %>% factor(levels = c("Low", "Mild", "High"))
# 
# # For psych_spectrum_v2 (binary)
# } else {
#   model_data$mod_group <- factor(model_data[[mod]], levels = c(0, 1), labels = c("No", "Yes"))
# }