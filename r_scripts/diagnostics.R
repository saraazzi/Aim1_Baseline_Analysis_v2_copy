# Load libs
library(tidyverse)
library(brms)
# library(dplyr)
# library(ggplot2)
library(glue)
library(tidyr)
library(zoo)
library(bayesplot)
library(rstan)
library(posterior)
library(performance) # for using performance() functions for heteroscedasticity etc. 

### For testing
dv = "baggot_total"
spvar = "psycheduse_life_nomic"
model = "life_stripped"
df = read.csv(paste0("/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/covariate_dfs/df_",model,".csv"))

# Load fit
fit_dir = paste0("/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/gaussian_norm/life_stripped/results/fits/",dv,"_fit.RData")
load(fit_dir)


### MAIN RESIDUALS CHECK: Average posterior residual minus residual error across main predictor (from https://bookdown.org/marklhc/notes_bookdown/model-diagnostics.html)
errors_x <- pp_check(fit1, type = "error_scatter_avg_vs_x", size = 1.1, 
                     x = "psycheduse_life_nomic")
print(errors_x)

# Calculate heteroscedasticity:
scedasticity_results <- check_heteroscedasticity(fit1)
print(scedasticity_results)

# Now plot average residual error vs. response (also hoping there will NOT be a relationship) Posterior predictive check comparing observed responses (y-axis) with the predictive residuals (x-axis)
errors_y = pp_check(fit1,type ="error_scatter_avg")
print(errors_y)
# And quantify:
yrep <- posterior_predict(fit1)
resid_mean <- apply(yrep, 2, mean) - fit1$data[[dv]]
cor.test(resid_mean, fit1$data[[dv]])
plot

plot(fit1$data[[dv]], resid_mean); lines(lowess(fit1$data[[dv]], resid_mean))




#### Look at Pareto values
loo1 <- loo(fit1)
plot(loo1, label_points = TRUE)
# Get bad pareto-k indices
bad_pareto_indices <- which(loo1$diagnostics$pareto_k > 0.7)
print(bad_pareto_indices)

# Look at influence of bad pareto-k values. 
resids <- residuals(fit1, type = "ordinary")[, "Estimate"]
fits <- fitted(fit1)[, "Estimate"]

library(ggplot2)
data_indices <- 1:length(resids)
influential <- data_indices == bad_pareto_indices

ggplot(data = data.frame(fits, resids, influential)) +
  geom_point(aes(x = fits, y = resids, color = influential), size = 2) +
  scale_color_manual(values = c("black", "red")) +
  theme_minimal() +
  labs(title = "Residuals vs Fitted Values",
       color = "Bad pareto k values")


# # Histograms of residual errors for 10 draws
# pp_check(fit1, type = "error_hist")





# Histogram of residual errors -- should be a bell curve around 0 
pp_check(fit1, type = "error_hist")

#### ASSESS FOR NONLINEARITY
conditional_effects(fit1, "psycheduse_life_nomic", method = "posterior_epred")





# Get posterior predictions
epred <- posterior_epred(fit1)          # matrix: draws x observations
mean_epred <- colMeans(epred)           # mean prediction for each observation
mean_resids <- y - mean_epred           # mean residual for each observation

# Calculate & plot correlation
correlation <- cor(y, mean_resids)


# # Linearity and Homoscedasticity Diagnostics from posterior residuals
# res <- residuals(fit1,type="ordinary")
# fit <- fitted(fit1)
# plot(fit[, "Estimate"], res[, "Estimate"], xlab="Fitted values", ylab="Residuals")
# abline(h=0, col="red")


# # Marginal model plot
# me <- marginal_effects(fit1, effects = spvar)
# me_dat <- as.data.frame(me$spvar)
# library(ggplot2)
# ggplot() +
#   # Model prediction and CI
#   geom_line(data = me_dat, aes(x = spvar, y = estimate__)) +
#   geom_ribbon(data = me_dat, aes(x = spvar, ymin = lower__, ymax = upper__), alpha = 0.2) +
#   # Raw data nonparametric smoother
#   geom_smooth(data = df, aes(x = spvar, y = outcome), method = "loess", se = FALSE, color = "red")


### Manually plot 
# Ordinary residuals
resids <- residuals(fit1, type = "ordinary")[, "Estimate"]

# Observed values (replace 'y' with your actual response variable name)
y <- fit1$data[[dv]]   # Or use your original data vector for y

# Calculate correlation
correlation <- cor(y, resids)
plot(y,resids)


# From chatGPT: Differences between predicted DVs and raw DVs for a bunch of draws to get uncertainty about the residuals (manual posterior predictive residual diagnostic)
resid_draws <- posterior_predict(fit1) - fit1$data[[dv]]
plot(fit1$data$psycheduse_life_nomic, apply(resid_draws, 2, mean))

cor.test(apply(resid_draws, 2, mean), fit1$data$psycheduse_life_nomic)

