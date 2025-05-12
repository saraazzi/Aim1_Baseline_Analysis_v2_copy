library(brms)
library(posterior)


# Define parameters
dv = "pdi_conviction" #pdi_conviction #lshs_total #ach_task_short_baseline_x2_change
time = "month" #life
modvar <- "chat_ah_tot"
mod_values <- c(-0.539, 0.289, 1.118) # Tercile medians

# 1. Load the first model
load(paste0("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/gaussian_norm/covariates",time,"_psychosisinterxn/results/fits/",dv,"_fit.RData"))

# 3. Extract posterior samples
draws <- as_draws_df(fit1)

predictor = paste0("psycheduse_",time,"_nomic")
reverse_interaction = paste0(modvar, ":", predictor)

# 4. Calculate slopes for each tercile
results <- lapply(mod_values, function(z) {
  slopes <- draws[[paste0("b_",predictor)]] + (draws[[paste0("b_",reverse_interaction)]] * z)
  data.frame(
    mod_value = z,
    slope = median(slopes),
    prob_above = mean(slopes > 0),
    prob_below = mean(slopes < 0)
  )
})

# 5. Combine results
result_df <- do.call(rbind, results)

# 6. Transform the data
df_wide <- result_df %>%
  mutate(level = c("low", "med", "high")) %>%
  select(-mod_value) %>%
  pivot_longer(-level, names_to = "variable", values_to = "value") %>%
  mutate(new_col = paste(variable, modvar, level, sep = "_")) %>%
  select(-variable, -level) %>%
  pivot_wider(names_from = new_col, values_from = value)

df_wide