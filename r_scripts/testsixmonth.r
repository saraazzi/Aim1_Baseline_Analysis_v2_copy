module load Eigen/3.3.9-GCCcore-10.2.0 ; module load R/4.2.0-foss-2020b;
ibrary(brms)
library(dplyr)
library(ggplot2)
library(glue)
library(tidyr)
library(zoo)
library(bayesplot)
library(rstan)

### set BMRS constants
seed = 5124
warmup = 1000
chains = 4

# function to get the xlab based on model type
assign_xlab <- function(var) {
  if (grepl("life", var)) {
    return("Lifetime SP Uses")
  } else if (grepl("year", var)) {
    return("Past Year SP Uses")
  } else if (grepl("6month", var)) {
    return("Past 6 Month SP Uses")
  } else if (grep1("sixmonth",var)){
    return("Past 6 Month SP Uses")
  }else if (grepl("month", var)) {
    return("Past Month SP Uses")
  } else {
    return("Days since last SP")
  }
}

assign_spvar <- function(var) {
  if (grepl("life", var)) {
    return("psycheduse_life_nomic")
  } else if (grepl("year", var)) {
    return("psycheduse_year_nomic")
  } else if (grepl("6month", var)) {
    return("psycheduse_6month_nomic")
  } else if (grepl("sixmonth", var)) {
    return("psycheduse_6month_nomic")
  } else if (grepl("month", var)) {
    return("psycheduse_month_nomic")
  } else {
    return("psych_dayslastuse_nomicro")
  }
}

settings = "gaussian_norm"
dat <- read.csv(paste0("/home/msg74/sobp_brms/covariate_dfs/df_","sixmonth_cov_stripped",".csv"))
var_names <- c("total_trials_0", "total_trials_25", "total_trials_50", "total_trials_75", 
"total_vch_trials_0", "total_vch_trials_25", "total_vch_trials_50", "total_vch_trials_75")

print("dropping total_trials from list...")
cleaned_column_names <- setdiff(var_names, args[5])

print("now drop all the columns in the list from the dataframe... ")
df_new <- dat %>% select(-all_of(cleaned_column_names))

print("if we got here we did it")
dataframe = df_new

dv = "ffmq_total_bl"
yes_trials = NA
total_trials = NA
iter = 6000
sp_and_covs = "PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + age_v2 + atypicals_6month + mj_6month + psych_spectrum_v2 + psycheduse_6month_nomic + stimulants_6month + PC1"
xlabel = assign_xlab("sixmonth_cov_stripped")
ylabel = "Trait Mindfulness (FFMQ)"
covs = "sixmonth_cov_stripped"
spvar = assign_spvar("sixmonth_cov_stripped")