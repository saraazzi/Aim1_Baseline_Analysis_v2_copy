library(brms)
library(ggplot2)
library(dplyr)
library(posterior)

# Define analysis parameters
dv_list <- c(
  'pdi_conviction', 'absorption_tot_bl', 'lshs_total', 'phq9_tot',
  'perseverative_errors', 'total_vch_trials', 'total_ch_trials',
  'ach_task_short_baseline_nu', 'vch_short_psychedelic_bl_nu',
  'ffmq_total_bl', 'asi_tot', 'regressive_errors', 'x3_median_ach',
  'x3_median_vch', 'ach_task_short_baseline_x2_change',
  'vch_short_psychedelic_bl_x2_change', 'ach_task_short_baseline_x3_change',
  'vch_short_psychedelic_bl_x3_change'
)

modeltype_list <- c("gaussian_norm", "binomial_hierarchial")
time_list <- c('life', 'month')
modvars <- c("chat_ah_tot")#,"chat_vh_tot")
n_slopes = 3
modvar_specs <- list(
  chat_ah_tot = list(medians = c(-0.539, 0.289, 1.118), n_slopes = 3),
  chat_vh_tot = list(medians = c(-0.56, 0.837), n_slopes = 2)
)

# Initialize results dataframe
results_df <- tibble(
  dv = character(),
  modeltype = character(),
  time = character(),
  modvar = character(),
  slope0 = numeric(),
  slope1 = numeric(),
  slope2 = numeric(),
  prob_above0 = numeric(),
  prob_above1 = numeric(),
  prob_above2 = numeric(),
  prob_below0 = numeric(),
  prob_below1 = numeric(),
  prob_below2 = numeric()
)

for (dv in dv_list) {
  for (modeltype in modeltype_list) {
    for (time in time_list) {
      # Construct file path
      fit_path <- sprintf(
        "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_psychosisinterxn/results/fits/%s_fit.RData",
        modeltype, time, dv
      )
      
      if (!file.exists(fit_path)) next
      
      load(fit_path)  # Loads fit1
#       
#       for (modvar in names(modvar_specs)) {
#         spec <- modvar_specs[[modvar]]
#         predictor <- paste0("psycheduse_", time, "_nomic")
#         
#         # Find interaction term
#         interaction_term <- paste0("b_", modvar, ":", predictor)
#         model_terms <- rownames(fixef(fit1))
#         
#         if (!interaction_term %in% model_terms) {
#           print()
#           # Try reverse order
#           interaction_term <- paste0("b_", predictor, ":", modvar)
#           if (!interaction_term %in% model_terms) next
#         }
# 
# # Verify all terms exist
# required_terms <- c(paste0("b_", predictor), interaction_term)
# if (!all(required_terms %in% model_terms)) next

# Extract posterior samples
draws <- as_draws_df(fit1)

for (modvar in modvars) {
  predictor <- paste0("psycheduse_", time, "_nomic")

interaction_term = paste0("b_",modvar,":",predictor)

print("interaction term")
print(interaction_term)

# Calculate slopes and probabilities
slopes <- list()
for (i in 1:spec$n_slopes) {
  z <- spec$medians[i]
  slope_samples <- draws[[paste0("b_", predictor)]] + 
    draws[[interaction_term]] * z
  
  slopes[[paste0("slope", i-1)]] <- median(slope_samples)
  slopes[[paste0("prob_above", i-1)]] <- mean(slope_samples > 0)
  slopes[[paste0("prob_below", i-1)]] <- mean(slope_samples < 0)
}
print("Here are the slopes:")
print(slopes)

# Add to results
results_df <- results_df %>%
  add_row(
    dv = dv,
    modeltype = modeltype,
    time = time,
    modvar = modvar,
    slope0 = slopes$slope0,
    slope1 = if (spec$n_slopes >= 2) slopes$slope1 else NA,
    slope2 = if (spec$n_slopes >= 3) slopes$slope2 else NA,
    prob_above0 = slopes$prob_above0,
    prob_above1 = if (spec$n_slopes >= 2) slopes$prob_above1 else NA,
    prob_above2 = if (spec$n_slopes >= 3) slopes$prob_above2 else NA,
    prob_below0 = slopes$prob_below0,
    prob_below1 = if (spec$n_slopes >= 2) slopes$prob_below1 else NA,
    prob_below2 = if (spec$n_slopes >= 3) slopes$prob_below2 else NA
  )

# # Create conditional effects plot
# conditions <- data.frame(temp = spec$medians)
# colnames(conditions) <- modvar
# 
# ce <- conditional_effects(
#   fit1,
#   effects = predictor,
#   conditions = conditions,
#   re_formula = NA,
#   plot = FALSE
# )
# 
# p <- plot(ce, plot = FALSE)[[1]] +
#   geom_point(data = fit1$data, 
#              aes(x = .data[[predictor]], y = .data[[dv]]), 
#              alpha = 0.2) +
#   labs(title = paste("DV:", dv, "| Model:", modeltype, "| Time:", time),
#        x = predictor,
#        y = "Outcome") +
#   theme_bw()
# 
# # Save plot
# vis_dir <- sprintf(
#   "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_psychosisinterxn/results/visualizations",
#   modeltype, time
# )
# if (!dir.exists(vis_dir)) dir.create(vis_dir, recursive = TRUE)
# 
# ggsave(
#   file.path(vis_dir, paste0("interxn_", modvar, "_", dv, ".png")),
#   p,
#   width = 8,
#   height = 6
# )
      }
    }
  }
}

# Save results
write.csv(
  results_df,
  "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/interaction_results_ahonly.csv",
  row.names = FALSE
)