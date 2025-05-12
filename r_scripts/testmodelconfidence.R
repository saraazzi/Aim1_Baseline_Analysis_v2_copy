####################################################################################################################################################################
####################################################################################################################################################################
######################## Script for running multivariate BRMS models for 2 underlying distribution types (gaussian and binomial) ###################################
################################################ Built for parallelization in job array on HPC #####################################################################
### To run: supply list of dvs, how many to bundle into a job, etc. to /Users/msg74/Desktop/powers_lab/Analysis/mccleary_stuff/jobarray_generator.ipynb ############
######## Drop the job array .txt on mccleary in directory wiht the dataframes and the different model type directories (eg. gaussian_hierarchicial) ################ 
########################   module load dSQ; dsq --job-file ***.TXT NAME HERE*** --mem-per-cpu 4g -t ***MINUTES PER TASK***:00 --mail-type ALL######################## 
####################################################################################################################################################################
####################################################################################################################################################################
args = commandArgs(trailingOnly = TRUE)
print(args[9])
print("Script called!")

library(brms)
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


brms_master <- function (settings, dataframe, dv=NA, yes_trials=NA, total_trials=NA, iter=4000, sp_and_covs,xlabel, ylabel,covs,spvar) {
  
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
  
  else if (settings == "gaussian_norm"){
    formula_str <- paste0(dv," ~ ",sp_and_covs)
    fam_to_use = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  
  else if (settings == "gaussian_hierarchial"){
    formula_str <- paste0(dv," ~ ",sp_and_covs," + (1|record_id)")
    fam_to_use = gaussian(link = "identity")
    dataframe <- dataframe[complete.cases(dataframe[[dv]]), ]
  }
  
  
  model_formula <- bf(as.formula(formula_str))

  ### fit the model!
  fit1 <- brm(model_formula, 
              data = dataframe, 
              family = fam_to_use, 
              seed = seed, 
              warmup = warmup, 
              iter = iter, 
              chains = chains,
              cores = 4,
              control = list(adapt_delta = 0.995, max_treedepth = 15)) #default adapt_delta is 0.8 and max treedepth is 10
  
  
  save(fit1, file = paste0("/home/msg74/sobp_brms/",settings,"/",covs,"/results/fits/",dv,"_fit.RData"))
  
  summarized <- summary(fit1)
  
  
  ### Check for chain convergence!
  convergence_test <- plot(fit1, variable = spvar, regex = TRUE)[[1]]
  
  #Save the convergence test visual
  
  ggsave(paste("/home/msg74/sobp_brms/",settings,"/",covs,"/convergence_tests/",dv,"_convergence_plot.png", sep=""),convergence_test, width = 10, height = 8, dpi = 800)
  
  # # calculate rhat, check if any are unstisfactory, and save them. 
  
  rhat_combined <- c(summarized$fixed[, "Rhat"],summarized$random$record_id[, "Rhat"])
  
  if (length(rhat_combined[abs(1 - rhat_combined) > 0.1])>0){
    print("UH OH! One of the fixed or random parameters has an rhat more than 0.1 from 1!!!")
    
  }
  
  
  
  save(rhat_combined, file = paste0("/home/msg74/sobp_brms/",settings,"/",covs,"/convergence_tests/",dv,"_rhat_combined.RData"))
  
  ### Do a posteiror predictive check!
  posterior_predictive_check <- pp_check(fit1)
  
  #Save the posterior predictive check
  ggsave(paste("/home/msg74/sobp_brms/",settings,"/",covs,"/pp_checks/",dv,"_posterior_check_plot.png",sep=""), plot = posterior_predictive_check, width = 10, height = 8, dpi = 800)
  
  
  ### Plot the actual effect -- 
  g <- plot(conditional_effects(fit1),ask=F)
  g <- g[[spvar]]
  
  
  #Need to calculate detection probability and/or convert string into column vector for graph
  
  if (settings == 'binomial_hierarchial' | settings == 'binomial_norm'){
    dataframe$detection_prob <- (dataframe[[yes_trials]]/dataframe[[total_trials]])
    
  } else if (settings == 'gaussian_hierarchial' | settings == 'gaussian_norm'){
    print(paste0("Settings are ",settings," and dv is ",dv," so we assign the column to detection_prob"))
    dataframe$detection_prob <- dataframe[[dv]]
    
  }
  
  dataframe$this_spvar <- dataframe[[spvar]]
  
  g <- g + 
    geom_point(data = dataframe, aes(x = this_spvar, y = detection_prob), 
               color = "red", size = 2,inherit.aes = FALSE) +
    labs(x = xlabel, y = ylabel)
  
  
  
  ggsave(paste('/home/msg74/sobp_brms/',settings,"/",covs,'/results/visualizations/',dv,'_plot.png',sep=""), plot = g, width = 8, height = 6, units = "in", dpi = 600)
  
  ##### Almost done!!! Lets calculate some overall model comparison metrics:
  waic_result1 <- waic(fit1)
  loo_result1 <- loo(fit1)
  kfold_result1 <- kfold(fit1, K = 10)
  
  
  
  
  ##### Last step: save basic results and a summary df and record whether it was "significant"
  # Extract the regression coefficients and confidence intervals
  result_df <- summarized$fixed
  
  result_df$var <- rownames(result_df) 
  
  result_df$model <- settings
  
  result_df$covariates <- covs
  
  result_df$N <- nobs(fit1)
  
  result_df$num_divergents <- get_num_divergent(fit1$fit)
  
  # Assign estimates and SEs for WAIC
  result_df$elpd_waic <- waic_result1$estimates["elpd_waic", "Estimate"]
  result_df$elpd_waic_se <- waic_result1$estimates["elpd_waic", "SE"]
  result_df$p_waic <- waic_result1$estimates["p_waic", "Estimate"]
  result_df$p_waic_se <- waic_result1$estimates["p_waic", "SE"]
  result_df$waic <- waic_result1$estimates["waic", "Estimate"]
  result_df$waic_se <- waic_result1$estimates["waic", "SE"]
  
  # Assign estimates and SEs for LOO
  result_df$elpd_loo <- loo_result1$estimates["elpd_loo", "Estimate"]
  result_df$elpd_loo_se <- loo_result1$estimates["elpd_loo", "SE"]
  result_df$p_loo <- loo_result1$estimates["p_loo", "Estimate"]
  result_df$p_loo_se <- loo_result1$estimates["p_loo", "SE"]
  result_df$looic <- loo_result1$estimates["looic", "Estimate"]
  result_df$looic_se <- loo_result1$estimates["looic", "SE"]
  
  # Assign estimates and SEs for k-fold CV
  result_df$elpd_kfold <- kfold_result1$estimates["elpd_kfold", "Estimate"]
  result_df$elpd_kfold_se <- kfold_result1$estimates["elpd_kfold", "SE"]
  result_df$kfoldic <- kfold_result1$estimates["kfoldic", "Estimate"]
  result_df$kfoldic_se <- kfold_result1$estimates["kfoldic", "SE"]
  
  print("here comes your results!")
    
  write.csv(result_df,paste('/home/msg74/sobp_brms/',settings,"/",covs,'/results/summary_dfs/',dv,'.csv',sep=""),row.names = FALSE)
  
  
  # ### Save the df also to one master file where we could potentially rapidly concatenate everything
  # write.csv(result_df,paste('  /home/msg74/sobp_brms/brms_final_results/',dv,"_",settings,"_",covs,'.csv',sep=""),row.names = FALSE)
  
  return(result_df)
}
########################################################################################################################################################################################################################################################################
########################################################################################
########################################################################################
####### Now call the function, taking the arguments left in the terminal!
########################################################################################
########################################################################################

# print("Lets run the analysis using the following:")
# debug_string <- paste0(
#   'brms_master(\n',
#   '    settings="', args[1], '", \n',
#   '    dataframe=read.csv(paste0("/home/msg74/sobp_brms/df_","', args[2], '",".csv")), \n',
#   '    dv="', args[3], '", \n',
#   '    yes_trials=', ifelse(is.na(args[4]), "NA", args[4]), ', \n',
#   '    total_trials=', ifelse(is.na(args[5]), "NA", args[5]), ', \n',
#   '    iter=', args[6], ', \n',
#   '    sp_and_covs="', args[7], '", \n',
#   '    xlabel=assign_xlab("', args[2], '"), \n',
#   '    ylabel="', args[8], '", \n',
#   '    covs="', args[2], '", \n',
#   '    spvar=assign_spvar("', args[2], '")\n',
#   ')')
# 
# # Print the debug string
# print(debug_string)
print("Here are the arugments I have:")
for (i in 1:length(args)) {
  print(paste0("beginarg",i," ",args[i]," ","endarg",i))
}

print("OK before we start lets see if we are able to remove all total trial variables (since they have only 1-level) unless 'total_trials' is in the list... ")

print("first we now need to read in the dataframe before the call...")
dat <- read.csv(paste0("/home/msg74/sobp_brms/covariate_dfs/df_",args[2],".csv"))

var_names <- c("total_trials_0", "total_trials_25", "total_trials_50", "total_trials_75", 
"total_vch_trials_0", "total_vch_trials_25", "total_vch_trials_50", "total_vch_trials_75")

print("dropping total_trials from list...")
cleaned_column_names <- setdiff(var_names, args[5])

print("now drop all the columns in the list from the dataframe... ")
df_new <- dat %>% select(-all_of(cleaned_column_names))

print("if we got here we did it")



brms_master(
            settings=args[1], 
            dataframe=df_new, 
             dv=args[3], 
             yes_trials=args[4], 
             total_trials=args[5], 
             iter=args[6], 
             sp_and_covs=args[7], 
             xlabel=assign_xlab(args[2]), 
             ylabel=args[8], 
             covs=args[2], 
             spvar=assign_spvar(args[2])
            )

print("FINISHED")
print(args[3])
print(args[2])
print(args[1])

            
