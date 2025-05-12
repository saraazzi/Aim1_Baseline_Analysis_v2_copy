library(rstan)
library(Rcpp)
library(RcppEigen)
library(StanHeaders)
library(BH)
library(inline)
library(plyr)
library(loo)

rstan_options(auto_write = TRUE)
options(mc.cores = 2) #parallel::detectCores())

#read in data & select for subjects
setwd("/Users/brownv/Dropbox/rewpunLunL/Vanessa/stan")
#define subjects for analysis
included=cbind(13043,13044,13046,13048,13051,13053,13057,13059,13065,13069,13076,
               13081,13087,13095,13100,13103,13104,13125,13126,13127,13128,13133,
               13137,13143,13147,13149,13162,13171,13175,13214,13314,13335,6041,
               8000,8002,8012,12025,13000,13001,13002,13003,13005,13006,13012,13013,13016,
               13017,13019,13023,13026,13028,13033,13034,13035,13038,13039,13047,13049,
               13066,13073,13088,13106,13113,13114,13118,13123,13130,13142,13154,
               13156,13194,13197,13204,13212,13218,13219,13221,13227,13230,13231,13236,
               13239,13256,13260,13263,13264,13266,13267,13275,13279,13301,13305,
               13309,13316,13318,13323,13324,13327,13328,13343,13344) #all imaging n=101

group='all_imaging_T1_n101'
# included=cbind(6041,8000,8002,8012,12025,13000,13001,13002,13003,13005,13006,13012,13013,13016,
#                13017,13019,13023,13026,13028,13033,13034,13035,13038,13039,13047,13049,
#                13066,13073,13088,13106,13113,13114,13118,13123,13130,13142,13154,
#                13156,13194,13197,13204,13212,13218,13219,13221,13227,13230,13231,13236,
#                13239,13256,13260,13263,13264,13266,13267,13275,13279,13301,13305,
#                13309,13316,13318,13323,13324,13327,13328,13343,13344)
# group='MDD_imaging_T1_n69'
samples_per_chain=4000

#read in data
all_data=read.csv('/Users/brownv/Dropbox/rewpunLunL/Vanessa/stan/dataOut_forR.csv',header=FALSE,sep=',')
demo_all=read.csv('/Users/brownv/Dropbox/rewpunLunL/Vanessa/stan/demographics.csv',header=TRUE,sep=',')
demo_all[demo_all==99999]=NA

#define variables
demo_int=cbind(demo_all[,1],demo_all$MASQ_anhedonia,demo_all$MASQ_arousal,demo_all$MASQ_distress)
col_demo=c("Subjects","MASQ_anhedonia","MASQ_arousal","MASQ_distress")

demo_var=demo_int[!is.na(demo_int[,2]),]
subj_demo=demo_var[,1]
included_demo=included[included %in% subj_demo]
use_data=all_data[all_data[,1] %in% included_demo,]
demo_use=demo_var[demo_var[,1] %in% included_demo,]
demo_use_sort=demo_use[order(demo_use[,1]),]
subjects=unique(use_data[,1])
totalNumPlayers = length(subjects)
demo_1_temp=scale(demo_use_sort[,2],center=TRUE,scale=TRUE)
demo_1=array(demo_1_temp, dim=length(demo_1_temp))
demo_2_temp=scale(demo_use_sort[,3],center=TRUE,scale=TRUE)
demo_2=array(demo_2_temp, dim=length(demo_2_temp))
demo_3_temp=scale(demo_use_sort[,4],center=TRUE,scale=TRUE)
demo_3=array(demo_3_temp, dim=length(demo_3_temp))

#split data set & assign variables
gain_data=use_data[use_data[,3]==1,]
T_gain=nrow(gain_data)
choice_gain=gain_data[,7]
out_gain=gain_data[,6];
block_gain=gain_data[,2];
subj_gain=gain_data[,1];

loss_data=use_data[use_data[,3]==-1,]
T_loss=nrow(loss_data)
choice_loss=loss_data[,7]
out_loss=loss_data[,6];
block_loss=loss_data[,2];
subj_loss=loss_data[,1];

RL_gain=list("T_gain" = T_gain, "S"=totalNumPlayers, "choice"=choice_gain, "out_gain"=out_gain, "block_gain"=block_gain, "subj_gain"=subj_gain, "demo_1"=demo_1, "demo_2"=demo_2, "demo_3"=demo_3)
RL_loss=list("T_loss" = T_loss, "S"=totalNumPlayers, "choice"=choice_loss, "out_loss"=out_loss, "block_loss"=block_loss, "subj_loss"=subj_loss, "demo_1"=demo_1, "demo_2"=demo_2, "demo_3"=demo_3)

#run stan models
print("running LR + RS + RA models")
RLfit_gain_LRRSRA=stan(file = '/Users/brownv/Dropbox/rewpunLunL/Vanessa/stan/gain_dist_2LR2Rm2Ra_contLRRSRA3.stan', data=RL_gain, verbose=FALSE, iter=samples_per_chain)
summary_RLfit_gain_LRRSRA=summary(RLfit_gain_LRRSRA,probs=c(0.025,0.05,0.1,.25,.5,.75,.9,.95,0.975))
write.table(summary_RLfit_gain_LRRSRA,
  file=paste("output/summary_gain_",group,"_2LR2Rm2Ra_LRRSRA_iter",samples_per_chain,"_",col_demo[2],"_",col_demo[3],"_",col_demo[4],"_",Sys.Date(),".csv",sep=""),sep=",")
all_fit=extract(RLfit_gain_LRRSRA,permuted=TRUE,inc_warmup=FALSE)
save(all_fit,file=paste0("/Users/brownv/Box Sync/personal/MDDrewpun/RLfit_gain_",group,"_2LR2Rm2Ra_LRRSRA_iter",samples_per_chain,"_",col_demo[2],"_",col_demo[3],"_",col_demo[4],"_",Sys.Date(),".rda"))

RLfit_loss_LRRSRA=stan(file = '/Users/brownv/Dropbox/rewpunLunL/Vanessa/stan/loss_dist_2LR2Rm2Ra_contLRRSRA3.stan', data=RL_loss, verbose=FALSE, iter=samples_per_chain)
summary_RLfit_loss_LRRSRA=summary(RLfit_loss_LRRSRA,probs=c(0.025,0.05,0.1,.25,.5,.75,.9,.95,0.975))
write.table(summary_RLfit_loss_LRRSRA,
  file=paste("output/summary_loss_",group,"_2LR2Rm2Ra_LRRSRA_iter",samples_per_chain,"_",col_demo[2],"_",col_demo[3],"_",col_demo[4],"_",Sys.Date(),".csv",sep=""),sep=",")
all_fit=extract(RLfit_loss_LRRSRA,permuted=TRUE,inc_warmup=FALSE)
save(all_fit,file=paste0("/Users/brownv/Box Sync/personal/MDDrewpun/RLfit_loss_",group,"_2LR2Rm2Ra_LRRSRA_iter",samples_per_chain,"_",col_demo[2],"_",col_demo[3],"_",col_demo[4],"_",Sys.Date(),".rda"))

