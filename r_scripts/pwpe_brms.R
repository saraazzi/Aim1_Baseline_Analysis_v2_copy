####################################################################################################################################################################
####################################################################################################################################################################
######################## Script for running multivariate BRMS models for 2 underlying distribution types (gaussian and binomial) ###################################
################################################ Built for parallelization in job array on HPC #####################################################################
### To run: supply list of dvs, how many to bundle into a job, etc. to /Users/msg74/Desktop/powers_lab/Analysis/mccleary_stuff/jobarray_generator.ipynb ############
######## Drop the job array .txt on mccleary in directory wiht the dataframes and the different model type directories (eg. gaussian_hierarchicial) ################ 
########################   module load dSQ; dsq --job-file ***.TXT NAME HERE*** --mem-per-cpu 4g -t ***MINUTES PER TASK***:00 --mail-type ALL######################## 
####################################################################################################################################################################
####################################################################################################################################################################

.libPaths(c("~/R/4.2", .libPaths())) # Allows R to fall back to my personal lib for dependencies mccleary doesnt have

# args = commandArgs(trailingOnly = TRUE) # Get all the arguments left in terminal after calling the script
# print(args[9])
print("Script called!")

library(brms)
library(dplyr)
library(ggplot2)
library(glue)
library(tidyr)
library(zoo)
library(bayesplot)
library(rstan)
library(posterior)
library(tidyverse)


### set BMRS constants
seed = 5124
warmup = 1000
chains = 4


ch_master <- read.csv("/vast/palmer/scratch/al_powers/msg74/testing/ch_master_withstates_08-29-2025.csv")

df = ch_master[(ch_master$modality=='ach') & (ch_master$pwPE>0),]

formula_str = "pwPE ~ 1 + psycheduse_life_nomic + (1 | record_id)"

model_formula <- bf(as.formula(formula_str))


# Fit the model
fit1 <- brm(
  formula = model_formula,
  data = df,  # Replace with your dataframe name
  family = lognormal(),  # Lognormal likelihood
  chains = chains,         # Number of MCMC chains
  cores = 4,          # Use parallel processing
  iter = 6000,        # Iterations per chain
  warmup = warmup,      
  seed = seed          
)

print("saving posterior draws dataframe...")
draws <- as_draws_df(fit1)
write_csv(draws, "/vast/palmer/scratch/al_powers/msg74/testing/draws.csv")

print("saving the fit...")
save(fit1, file ="/vast/palmer/scratch/al_powers/msg74/testing/fit.RData")

print("nabbing summary...")
summarized <- summary(fit1)


### Check for chain convergence!
print("running convergence test...")
convergence_test <- plot(fit1, variable = spvar, regex = TRUE)[[1]]

#Save the convergence test visual
ggsave("/vast/palmer/scratch/al_powers/msg74/testing/convergence_plot.png", convergence_test, width = 10, height = 8, dpi = 800)

### Do a posteiror predictive check!
print("aaaand PP check...")
posterior_predictive_check <- pp_check(fit1)
ggsave("/vast/palmer/scratch/al_powers/msg74/testing/posterior_check_plot.png", plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)


# # calculate rhat, check if any are unstisfactory, and save them. 
print("checking rhat...")
rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])

if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
  print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
  
}

save(rhat_combined, file = "/vast/palmer/scratch/al_powers/msg74/testing/rhat_combined.RData")
