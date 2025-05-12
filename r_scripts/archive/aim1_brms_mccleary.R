# packages <- c("brms", "dplyr", "ggplot2", "glue", "tidyr", "zoo", "bayesplot")
# 
# install.packages(packages)

library(brms)
library(dplyr)
library(ggplot2)
library(glue)
library(tidyr)
library(zoo)
library(bayesplot)

### set BMRS constants
seed = 5124
warmup = 1000
chains = 4

### Load data
modeltypes <- c('covariateslife', 'covariatesyear', 'covariates6month','covariatesmonth', 'covariatesrecency',
                'life_cov_stripped', 'year_cov_stripped', "sixmonth_cov_stripped",'month_cov_stripped', 'recency_cov_stripped',
                'life_cov_stripped_chat', 'year_cov_stripped_chat', "sixmonth_cov_stripped_chat",'month_cov_stripped_chat',
                'recency_cov_stripped_chat', 'life_cov_stripped_sp', 'year_cov_stripped_sp',"sixmonth_cov_stripped_sp",'month_cov_stripped_sp', 'recency_cov_stripped_sp')


# Initialize empty lists for model dataframes and covariate strings
model_dfs <- list()
cov_strs <- list()

# Load data and covariate vectors
for (name in modeltypes) {
  model_dfs[[name]] <- read.csv(paste0("/home/msg74/sobp_brms/df_",name,".csv"))
  
  namesdf <- read.csv(paste0("/home/msg74/sobp_brms/covariate_vectors/",name,"_cov_vec.csv"), 
                      header = FALSE, stringsAsFactors = FALSE)
  covariates <- namesdf[[1]]  # Extract values from the first column
  covariates <- covariates[covariates != "motivation_5.0"]  # Remove "motivation_5.0"
  covariate_str <- paste(covariates, collapse = " + ")
  
  cov_strs[[name]] <- covariate_str
}

# Initialize vectors for analysis tracking
failed_analyses <- as.list(rep(NaN, 2000))

precious_ps <- as.list(rep(NaN, 2000))
# List of all the results dataframes
allresults <- as.list(rep(NaN, 2000))

#Keep tracker of where we are in dataframes
tracker <- 1

##################################################################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################


brms_covar <- function (settings, dataframe, dv=NA, yes_trials=NA, total_trials=NA, iter=4000, sp_and_covs,xlabel, ylabel,covs,spvar) {
  
  assign_spvar <- function(var) {
    if (grepl("life", var)) {
      return("psycheduse_life_nomic")
    } else if (grepl("year", var)) {
      return("psycheduse_year_nomic")
    } else if (grepl("6month", var)) {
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
  
  
  fit1 <- brm(model_formula, 
              data = dataframe, family = fam_to_use, 
              seed = seed, warmup = warmup, iter = iter, chains = chains,cores=4)
  
  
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
    
    #Add failed analyses to growing list of failed analyses if rhat outside 0.1 range of 0
    this_analysis_deets = paste0(settings,sp_and_covs,dv)
    
    failed_analyses[tracker] <- this_analysis_deets
    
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
  
  ##### Last step: save basic results and a summary df and record whether it was "significant"
  # Extract the regression coefficients and confidence intervals
  result_df <- summarized$fixed
  
  result_df$var <- rownames(result_df) 
  
  result_df$model <- settings
  
  result_df$covariates <- covs
  
  result_df$N <- nobs(fit1)
  
  print("here comes your results!")
    
  write.csv(result_df,paste('/home/msg74/sobp_brms/',settings,"/",covs,'/results/summary_dfs/',dv,'.csv',sep=""),row.names = FALSE)
  
  # Keep track of significant and non significant analyses:
  coefs = summarized$fixed
  if (((coefs[spvar,3]<0) & (coefs[spvar,4]<0)) | ((coefs[spvar,3]>0) & (coefs[spvar,4]>0))){
    # precious_ps <- append(precious_ps,this_analysis_deets)
    # allresults <- append()
    precious_ps[tracker] <- this_analysis_deets
    
  }
  
  save(failed_analyses,file="/home/msg74/sobp_brms/failed_analyses.RData")
  save(precious_ps,file="/home/msg74/sobp_brms/sig_analyses.RData")
  allresults[tracker] <- result_df
  
  return(result_df)
}


##################################################################################################################################################################
##################################################################################################################################################################
###################################. BINOMIALS ###############################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################


# List of all the model types minus 6 month ones
# modeltypes <- c('covariateslife', 'covariatesyear', 'covariatesmonth', 'covariatesrecency', 'life_cov_stripped', 'year_cov_stripped', 'month_cov_stripped', 'recency_cov_stripped', 'life_cov_stripped_chat', 'year_cov_stripped_chat', 'month_cov_stripped_chat', 'recency_cov_stripped_chat', 'life_cov_stripped_sp', 'year_cov_stripped_sp', 'month_cov_stripped_sp', 'recency_cov_stripped_sp')
# No month:
modeltypes <- c('covariateslife', 'covariates6month', 'covariatesrecency',
                'life_cov_stripped', "sixmonth_cov_stripped", 'recency_cov_stripped',
                'life_cov_stripped_chat', "sixmonth_cov_stripped_chat", 'recency_cov_stripped_chat',
                'life_cov_stripped_sp', "sixmonth_cov_stripped_sp", 'recency_cov_stripped_sp')


# function to get the xlab based on model type
assign_xlab <- function(var) {
  if (grepl("life", var)) {
    return("Lifetime SP Uses")
  } else if (grepl("year", var)) {
    return("Past Year SP Uses")
  } else if (grepl("6month", var)) {
    return("Past 6 Month SP Uses")
  } else if (grepl("month", var)) {
    return("Past Month SP Uses")
  } else {
    return("Days since last SP")
  }
}


# function to get the spvar based on model type
assign_spvar <- function(var) {
  if (grepl("life", var)) {
    return("psycheduse_life_nomic")
  } else if (grepl("year", var)) {
    return("psycheduse_year_nomic")
  } else if (grepl("6month", var)) {
    return("psycheduse_6month_nomic")
  } else if (grepl("month", var)) {
    return("psycheduse_month_nomic")
  } else {
    return("psych_dayslastuse_nomicro")
  }
}


for (name in modeltypes){

  ### For-Loop for going through all the different detection probabilities for each stimulus intensity
  detection_vars <- c('total_ch_trials', 'hits_75', 'total_vch_trials', 'vch_hits_75')
  trial_vars <- c('total_trials_0', 'total_trials_75', 'total_vch_trials_0', 'total_vch_trials_75')
  ylabs <- c('CH Rate', '75% Detection Probability', 'VCH Rate', '75% Detection Probability')

  for (x in 1:length(detection_vars)){

    for (setting in c('binomial_hierarchial','binomial_norm')){

      ### ####For testing this fucking bullshit:
      # thisfit <- brms_covar(dataframe=model_dfs[[name]] , dv=detection_vars[x], settings=setting, yes_trials=detection_vars[x], total_trials=trial_vars[x], iter=4000, sp_and_covs=cov_strs[[name]] , xlabel=assign_xlab(name), ylabel=ylabs[x],covs=name,spvar=assign_spvar(name))

      tryCatch({
        thisfit <- brms_covar(dataframe=model_dfs[[name]] , dv=detection_vars[x], settings=setting, yes_trials=detection_vars[x], total_trials=trial_vars[x], iter=10000, sp_and_covs=cov_strs[[name]] , xlabel=assign_xlab(name), ylabel=ylabs[x],covs=name,spvar=assign_spvar(name))
      }, error = function(e) {
        print(paste0("Error with ", detection_vars[x], " the error: ", e))
      },
      finally = {
        print(paste0("Finished analysis for ", detection_vars[x]))
      })

    }

  }
}






##################################################################################################################################################################
##################################################################################################################################################################
########################################### Gaussian HGF ##########################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################
# function to get the spvar based on model type
assign_spvar <- function(var) {
  if (grepl("life", var)) {
    return("psycheduse_life_nomic")
  } else if (grepl("year", var)) {
    return("psycheduse_year_nomic")
  } else if (grepl("6month", var)) {
    return("psycheduse_6month_nomic")
  } else if (grepl("month", var)) {
    return("psycheduse_month_nomic")
  } else {
    return("psych_dayslastuse_nomicro")
  }
}
modeltypes <- c('covariateslife', 'covariates6month', 'covariatesrecency',
                'life_cov_stripped', "sixmonth_cov_stripped", 'recency_cov_stripped',
                'life_cov_stripped_chat', "sixmonth_cov_stripped_chat", 'recency_cov_stripped_chat',
                'life_cov_stripped_sp', "sixmonth_cov_stripped_sp", 'recency_cov_stripped_sp')

for (name in modeltypes) {

  dvs <- c('pws1_median_ach', 'pws2_median_ach', 'x1_median_ach', 'x2_median_ach', 'pws1_median_vch', 'pws2_median_vch', 'x1_median_vch', 'x2_median_vch')

  ylabs <-c('PE Precision Weighting (Auditory; 1st level)','PE Precision Weighting (Auditory; 2nd level)','Tone:Image Contingency Belief (X2)','Tone:Image Contingency Belief Volatility (X3)','PE Precision Weighting (Visual; 1st level)','PE Precision Weighting (Visual; 2nd level)','Image:Tone Contingency Belief (X2)','Image:Tone Contingency Belief Volatility (X3)')


  for (x in 1:length(dvs)){

    for (setting in c('gaussian_hierarchial','gaussian_norm')){

      tryCatch({
        thisfit <- brms_covar(dataframe=model_dfs[[name]] , dv=dvs[x], settings=setting, yes_trials=NA, total_trials=NA, iter=10000, sp_and_covs=cov_strs[[name]] , xlabel=assign_xlab(name), ylabel=ylabs[x],covs=name,spvar=assign_spvar(name))
      }, error = function(e) {
        print(paste0("Error with ", dvs[x], " the error: ", e))
      },
      finally = {
        print(paste0("Finished analysis for ",name,": ", dvs[x]))
      })

    }

  }
}



##################################################################################################################################################################
##################################################################################################################################################################
######################################. GAUSSIAN ############################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################

#### ALL MODEL TYPES (Not doing cuz we did get through _stripped)
modeltypes <- c('covariateslife', 'covariates6month', 'covariatesrecency',
                'life_cov_stripped', "sixmonth_cov_stripped", 'recency_cov_stripped',
                'life_cov_stripped_chat', "sixmonth_cov_stripped_chat", 'recency_cov_stripped_chat',
                'life_cov_stripped_sp', "sixmonth_cov_stripped_sp", 'recency_cov_stripped_sp')

# function to get the xlab based on model type
assign_xlab <- function(var) {
  if (grepl("life", var)) {
    return("Lifetime SP Uses")
  } else if (grepl("year", var)) {
    return("Past Year SP Uses")
  } else if (grepl("6month", var)) {
    return("Past 6 Month SP Uses")
  } else if (grepl("month", var)) {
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
  } else if (grepl("month", var)) {
    return("psycheduse_month_nomic")
  } else {
    return("psych_dayslastuse_nomicro")
  }
}


for (name in modeltypes) {
  
  ### For-Loop for going through all the different detection probabilities for each stimulus intensity
  dvs <- c('ffmq_total_bl',
           'asi_tot',
           'absorption_tot_bl',
           'phq9_tot',
           'pdi_total',
           'lshs_total', 
           'win_stay_percent', 
           'win_switch_percent', 
           'lose_switch_percent', 
           'lose_stay_percent', 
           'correct_errors',
           'perseverative_errors',
           'regressive_errors',
           'jtc_errors', 
           'correct_fisher', 
           'perseveration_errors',"ach_task_short_baseline_nu","ach_task_short_baseline_nu_log","ach_task_short_baseline_omega2",
           "ach_task_short_baseline_omega3",
           "ach_task_short_baseline_beta",
           "vch_short_psychedelic_bl_nu","vch_short_psychedelic_bl_nu_log",
           "vch_short_psychedelic_bl_omega2",
           "vch_short_psychedelic_bl_omega3",
           "vch_short_psychedelic_bl_beta")
  
  
  ylabs <- c('Trait Mindfulness (FFMQ)',
             'Aberrant Salience (ASI)',
             'Absorption (ETAS)',
             'Depressive Symptoms (PHQ9)',
             'Delusional Ideation (PDI)',
             'Trait Hallucinatory Predisposition (LSHS)',
             'PRL % Win Stay',
             'PRL % Win Switch',
             'PRL % Lose Switch',
             'PRL % Lose Stay',
             'PRL Accuracy',
             'PRL Perseverative Errors',
             'PRL JTC Errors',
             'Fisher Task JTC Errors', 
             'Fisher Task Accuracy', 
             'Fisher Task Perseverative Errors',"ACH Nu","ACH Nu (log)","ACH Omega (2)",
             "ACH Omega (3)",
             "ACH Beta",
             "VCH Nu","VCH Nu (log)",
             "VCH Omega (2)",
             "VCH Omega (3)",
             "VCH Beta")
  
  
  
  for (x in 1:length(dvs)){
    
    for (setting in c('gaussian_hierarchial','gaussian_norm')){
      
      tryCatch({       
        thisfit <- brms_covar(dataframe=model_dfs[[name]] , dv=dvs[x], settings=setting, yes_trials=NA, total_trials=NA, iter=10000, sp_and_covs=cov_strs[[name]] , xlabel=assign_xlab(name), ylabel=ylabs[x],covs=name,spvar=assign_spvar(name))
      }, error = function(e) {
        print(paste0("Error with ", dvs[x], " the error: ", e))
      },
      finally = {
        print(paste0("Finished analysis for ",name,": ", dvs[x]))
      })
      
    }
    
  }
}


#Save list of dataframes
save(allresults,  file= "/home/msg74/sobp_brms/allresults.RData")

superresults <- bind_rows(allresults)

write.csv(superresults,paste('/home/msg74/sobp_brms/allresults_prelim.csv',sep=""),row.names = FALSE)













##################################################################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################








##################################################################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################
##################################################################################################################################################################