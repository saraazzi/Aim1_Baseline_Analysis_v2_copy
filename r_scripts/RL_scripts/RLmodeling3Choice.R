library(rstan)
library(Rcpp)
library(RcppEigen)
library(StanHeaders)
library(BH)
library(inline)
library(plyr)
library(loo)


setwd('C:/Users/maxsu/DataAnalysis')

rstan_options(auto_write = TRUE)
options(mc.cores = 2) #parallel::detectCores())


samples_per_chain=4000

#read in data
df_prl <- read.csv("C:/Users/maxsu/DataAnalysis/df_prl_rl_2024-04-02.csv")

# #remove any rows with missing data
# df_prl <- df_prl[!apply(df_prl == -999, 1, any), ]

#split data set & assign variables
# gain_data=use_data[use_data[,3]==1,]
# choice_gain=gain_data[,7]
# out_gain=gain_data[,6];
# block_gain=gain_data[,2];
# subj_gain=gain_data[,1];
S <- length(unique(df_prl$record_id))
            
data_list <- list(
  trial = nrow(df_prl),
  choice = df_prl$choice,
  outcome = df_prl$outcome,
  block_num = df_prl$block,
  record_id = as.numeric(factor(df_prl$record_id)),
  S = S
)

#run stan models
print("running stan model!")
RLfit_3choice=stan(file = 'C:/Users/maxsu/DataAnalysis/RLmodeling3Choice.stan', data=data_list, verbose=TRUE, iter=samples_per_chain, chains = 4, control = list(max_treedepth = 15), refresh = 100)

summary_RLfit_3choice=summary(RLfit_3choice,probs=c(0.025,0.05,0.1,.25,.5,.75,.9,.95,0.975)) #These quantiles correspond to the boundaries of credible intervals

write.table(summary_RLfit_3choice, file=paste("./RL_summary",Sys.Date(),".csv",sep="_"),sep=",")

all_fit=extract(RLfit_3choice,permuted=TRUE,inc_warmup=FALSE)
save(all_fit,file=paste(".RLfit_",Sys.Date(),".rda"))


