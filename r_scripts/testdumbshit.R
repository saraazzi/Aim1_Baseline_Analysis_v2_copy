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

# Interactive argument definitions for testing
# settings      <- "lognormal_hierarchial"
# dataframe     <- NULL  # Replace with your actual dataframe, e.g. read.csv("yourfile.csv")
# dv            <- "ach_pwPE_negative"
# yes_trials    <- NA
# total_trials  <- NA
# iter          <- 10000
# sp_and_covs   <- "mj_6month + stimulants_6month + race_v2 + chat_vh_tot + psych_spectrum_v2 + psycheduse_life_nomic + age_v2 + raven_total + motivation_2.0 + sex_v2 + atypicals_life + alc_6month + highest_education_3level_final + chat_ah_tot + motivation_3.0 + ses_employ_3level + motivation_4.0"
# xlabel        <- "pwPEs (negative)"
# ylabel        <- "Runs in this job so far: 1"
# covs          <- "Lifetime SP Uses"
# spvar         <- "psycheduse_life_nomic"
# mode          <- "long"

settings      <- "gaussian_hierarchial"
dataframe     <- NULL  # Replace with your actual dataframe, e.g. read.csv("yourfile.csv")
dv            <- "vch_xbin_75"
yes_trials    <- NA
total_trials  <- NA
iter          <- 10000
sp_and_covs   <- "mj_6month + stimulants_6month + race_v2 + chat_vh_tot + psych_spectrum_v2 + psycheduse_life_nomic + age_v2 + raven_total + motivation_2.0 + sex_v2 + atypicals_life + alc_6month + highest_education_3level_final + chat_ah_tot + motivation_3.0 + ses_employ_3level + motivation_4.0"
xlabel        <- "Lifetime SP Uses"
ylabel        <- "Contingency belief (target 75%)"
covs          <- "covariateslife"
spvar         <- "psycheduse_life_nomic"
mode          <- "long"

args <- c(
  "gaussian_hierarchial",                # 1
  "covariateslife",                      # 2
  "vch_xbin_75",                         # 3
  NA,                                    # 4
  NA,                                    # 5
  10000,                                 # 6
  "mj_6month + stimulants_6month + race_v2 + chat_vh_tot + psych_spectrum_v2 + psycheduse_life_nomic + age_v2 + raven_total + motivation_2.0 + sex_v2 + atypicals_life + alc_6month + highest_education_3level_final + chat_ah_tot + motivation_3.0 + ses_employ_3level + motivation_4.0", # 7
  "Contingency belief (target 75%)",     # 8
  "Runs in this job so far: 1",          # 9
  "Lifetime SP Uses",                    # 10
  "psycheduse_life_nomic",               # 11
  "long"                                 # 12
)


brms_master <- function (settings, dataframe, dv=NA, yes_trials=NA, total_trials=NA, iter=4000, sp_and_covs,xlabel, ylabel,covs,spvar) {

  # #Drop NA rows
  #dataframe <- dataframe[complete.cases(dataframe[[total_trials]], dataframe[[yes_trials]]), ]  
  #Define the formula string, family, and link function based on settings in function call
  if (settings == "binomial_hierarchial"){
    formula_str <- paste0(yes_trials,"| trials(", total_trials, ") ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = binomial(link = "logit")
    dataframe <- dataframe[complete.cases(dataframe[[total_trials]], dataframe[[yes_trials]]),]
  }

  else if (settings == "binomial_norm"){
    formula_str <- paste0(yes_trials,"| trials(", total_trials, ") ~ ",sp_and_covs)
    fam_to_use = binomial(link = "logit")
    
    dataframe <- dataframe[complete.cases(dataframe[[total_trials]], dataframe[[yes_trials]]),]
  }
  
  else if (settings == "lognormal_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = lognormal()
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  
  else if (settings == "gaussian_norm"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  
  else if (settings == "gaussian_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
    print("yaaay")
  }
  
  
  model_formula <- bf(as.formula(formula_str))

  print(formula_str)

  
  # ugh I'm lazy so only plot if it's something that we know will work
  if (settings!="lognormal_hierarchial" & settings!="gaussian_hierachial"){print("I'm a dumbass")}

          print("Now we are done")
  return
}

print("Here are the arugments I have:")
for (i in 1:length(args)) {
  print(paste0("beginarg",i," ",args[i]," ","endarg",i))
}

print("OK before we start lets see if we are able to remove all total trial variables (since they have only 1-level) unless 'total_trials' is in the list... ")

print("first we now need to read in the dataframe before the call...")

# If it's a task related variable, use the long df for participants (variable should be all nan for rows we don't want)
if (args[12] == "long"){
  df_new <- read.csv(file.path("covariate_dfs", paste0("ch_master_",args[2],".csv")))
  
} else {
  dat <- read.csv(file.path("covariate_dfs", paste0("df_",args[2],".csv")))
  var_names <- c("total_trials_0", "total_trials_25", "total_trials_50", "total_trials_75", 
                 "total_vch_trials_0", "total_vch_trials_25", "total_vch_trials_50", "total_vch_trials_75")
  
  print("dropping total_trials from list...")
  cleaned_column_names <- setdiff(var_names, args[5])
  
  print("now drop all the columns in the list from the dataframe... ")
  df_new <- dat %>% select(-all_of(cleaned_column_names))
  
  print("if we got here we did it")
}




print("Lets DO THIS THING!")
brms_master(
            settings=args[1], 
            dataframe=df_new, 
             dv=args[3], 
             yes_trials=args[4], 
             total_trials=args[5], 
             iter=args[6], 
             sp_and_covs=args[7], 
             xlabel=args[10], 
             ylabel=args[8], 
             covs=args[2], 
             spvar=args[11]
            )

print("FINISHED")
print(args[3])
print(args[2])
print(args[1])






  # #Drop NA rows
  #dataframe <- dataframe[complete.cases(dataframe[[total_trials]], dataframe[[yes_trials]]), ]  
  #Define the formula string, family, and link function based on settings in function call
  if (settings == "binomial_hierarchial"){
    print("piss")
  } else if (settings == "binomial_norm"){
    print("binom")
  } else if (settings == "lognormal_hierarchial"){
    print("lognorm")
  } else if (settings == "gaussian_norm"){
print("norm")
  } else if (settings == "gaussian_hierarchial"){
    print("yaaay")
  }
  