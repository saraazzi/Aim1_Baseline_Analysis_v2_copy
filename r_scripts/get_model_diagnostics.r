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
basepath = "/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/gaussian_norm/"

### For testing
dv = "baggot_total"
spvar = "psycheduse_life_nomic"
model = "life_stripped"
df = read.csv(paste0("/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/covariate_dfs/df_",model,".csv"))

# Load fit  
fit_dir = paste0(basepath,model,"/results/fits/",dv,"_fit.RData")
load(fit_dir)

# Create directory to save shit into
diagnosticpath = paste0(basepath,model,"/results/diagnostics")
dir.create(diagnosticpath, recursive = TRUE, showWarnings = FALSE)

##################### 
### MAIN RESIDUALS CHECK: 
##################### 

### Heteroskedasticity 
# Plot Average posterior residual minus residual error across main predictor (from https://bookdown.org/marklhc/notes_bookdown/model-diagnostics.html)
errors_x <- pp_check(fit1, type = "error_scatter_avg_vs_x", size = 1.1, 
         x = "psycheduse_life_nomic")
# print(errors_x)

# Calculate heteroscedasticity:
scedasticity_results <- check_heteroscedasticity(fit1)
# print(scedasticity_results)

### Assess for systematic bias across y in residuals (does model under/overestimate y?)
# Plot average residual error vs. response (also hoping there will NOT be a relationship) Posterior predictive check comparing observed responses (y-axis) with the predictive residuals (x-axis)
errors_y = pp_check(fit1,type ="error_scatter_avg")
print(errors_y)

# And quantify:
y <- fit1$data[[dv]] # Get the data used in the model
epred <- posterior_epred(fit1,n_draws=10)  # returns matrix: n_draws x n_observations
avg_pred <- colMeans(epred)  # vector of averaged predictions, length = n_observations
avg_error <- avg_pred - y
correlation <- cor(y, avg_error)

##################### 
### Check linearity (using performance() in R) along with other useful stuff
p <- check_model(fit1)
##################### 


##################### 
### Check for posterior correlations
##################### 
pairplot <- pairs(fit1,c("b_psycheduse_life_nomic","b_race_v2"))
print(pairplot)

#ggsave(plotpath, plot = pairplot, width = 10, height = 8, dpi = 800

# Your vector of specific variables
spvar <- c("psycheduse_life_nomic")  # You can add more variable names as needed

# Your output location for the PDF file
plotpath <- paste0(diagnosticpath, "/", dv, "_pairplots.pdf")  # Changed HTML extension to PDF


# Extract posterior draws as a data frame
draws <- as_draws_df(fit1)

# Get all fixed effect names
fixed_names <- grep("^b_", names(draws), value = TRUE)
spvar_name <- paste0("b_", spvar)
other_vars <- setdiff(fixed_names, spvar_name)

# Store correlations
corr_table <- data.frame(var = character(), pearson_r = numeric(), stringsAsFactors = FALSE)

# Open PDF device
pdf(plotpath, width = 7, height = 7)

for (x in other_vars) {
  # Calculate Pearson's r
  r <- cor(draws[[spvar_name]], draws[[x]])
  # Store result
  corr_table <- rbind(corr_table, data.frame(var = x, pearson_r = r))
  
  # Make nice scatterplot
  p <- ggplot(draws, aes_string(x = spvar_name, y = x)) +
    geom_point(alpha = 0.2, size = 0.5) +
    theme_minimal() +
    labs(
      title = paste0("Posterior draws: ", spvar_name, " vs ", x),
      subtitle = sprintf("Pearson's r = %.3f", r),
      x = spvar_name,
      y = x
    )
  print(p)
}

dev.off()


cat("All pairwise draw-plots and correlation values saved to:\n", plotpath, "\n")






