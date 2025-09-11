setwd('/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/r_scripts')
library(brms)
library(dplyr)
library(ggplot2)
library(glue)
library(tidyr)
library(zoo)
library(bayesplot)

# #get it to stop asking to show the next plot GD it
# options(device.ask.default = FALSE)

### set BMRS constants
seed = 5124
warmup = 1000
chains = 4


### Load data

# ch_master <- read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/r_practice_ch_master.csv")
df = read.csv("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/final/covariate_dfs/df_life_univariate.csv")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Create levels of the ordinal response from the minimum to maximum where each level is an integer
dv = "caps_intensity"
ordinal_levels <- min(df[[dv]], na.rm=TRUE):max(df[[dv]], na.rm=TRUE)

df[[dv]] <- factor(df[[dv]], levels=ordinal_levels, ordered=TRUE)

formula_str = paste0(dv," ~ psycheduse_life_nomic")

model_formula <- bf(as.formula(formula_str))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Fit the model
model <- brm(
  formula = model_formula,
  data = df,  # Replace with your dataframe name
  family = cumulative(),  # cumulative likelihood
  chains = chains,         # Number of MCMC chains
  cores = 4,          # Use parallel processing
  iter = 2000,        # Iterations per chain
  warmup = warmup,      
  seed = seed          
)

# Check summary
summary(model)