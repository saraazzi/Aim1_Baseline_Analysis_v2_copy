data {
  int<lower=1> trial; //number of trials; int<lower=1> is stan language for T-gain's lower bound is 1 and it's an integer
  int<lower=1,upper=3> choice[trial]; //choice of 1,2, or 3 for selected image
  vector[trial] outcome; //outcome is the outcome amount (0 vs. 1)
  vector[trial] block_num; //block_num is the block number (1 to total number of blocks)
  vector[trial] record_id; //record_id is the numerical ID. -- the "vector[trial]" makes it a vector of length trial
  int<lower=1> S;
  //in Vanessa Brown's code because she modified each parameter by MASQ_anhedonia, MASQ_arousal, and MASQ_distress, respectively 
  //vector[S] demo_1; //this line defines "demo_1" as a vector of length S
  //vector[S] demo_2;
  //vector[S] demo_3;
}

parameters { //"real" means it's a continuus variable
  real alpha_m; 		//mean of beta dist for LR
  real<lower=0> alpha_s; 			//variance of beta dist for LR
  real ra_m; 				          //mean of norm dist for outcome shift tau
  real<lower=0> ra_s; 				//variance of norm dist for outcome shift tau
  real<lower=0> rho_m; 				//mean of norm dist for reward sensitivity
  real<lower=0> rho_s; 				//variance of norm dist for reward sensitivity
  
  //real rho_demo_1;
  //real alpha_demo_1;
  //real ra_demo_1;
  //real rho_demo_2;
  //real alpha_demo_2;
  //real ra_demo_2;
  //real rho_demo_3;
  //real alpha_demo_3;
  //real ra_demo_3;
  
  vector[S] rho_raw;
  vector[S] ra_raw;
  vector[S] alpha_raw;
  //Could also include a Beta inverse decision noise
  //Could also include an Omega decision perseveration
}

transformed parameters {
  vector[S] rho;             //inverse temp param
  vector[S] ra;
  vector[S] ones;
  vector<lower=0,upper=1>[S] alpha;
  //vector[S] alpha_normal;
  //alpha_normal = alpha_m + (alpha_demo_1*demo_1 + alpha_demo_2*demo_2 + alpha_demo_3*demo_3) + alpha_s*alpha_raw;
  // // initial code modified alpha based on demographic variables for each participant so simplifying to the below

  vector[S] alpha_normal = alpha_m + alpha_s * alpha_raw;
  
  ones = rep_vector(1,S);
  alpha = ones ./ (1+exp(-alpha_normal));
  //rho = rho_m + (rho_demo_1*demo_1) + (rho_demo_2*demo_2) + (rho_demo_3*demo_3) + rho_s*rho_raw;   
  //ra = ra_m + ra_demo_1*demo_1 + (ra_demo_2*demo_2) + (ra_demo_3*demo_3) + ra_s*ra_raw; 
  rho = rho_m + rho_s * rho_raw; // Simplified
  ra = ra_m + ra_s * ra_raw; // Simplified
}

model {

  vector[trial] Q1;
  vector[trial] Q2;
  vector[trial] Q3; // Q-values for the third choice
  vector[trial] out_mod;
  
  vector[3] choice_log_odds; //vector needed for storing each Q value for decision model

  

  alpha_m ~ normal(0,2.5);
  alpha_s ~ cauchy(0,2);
  rho_raw ~ normal(0,1);
  rho_s ~ cauchy(0,2.5);
  rho_m ~ normal(0,10); 
  ra_m ~ normal(0,10);
  ra_s ~ cauchy(0,2.5);
  ra_raw ~ normal(0,1);
  alpha_raw ~ normal(0,1);
  
  // //No longer need demographic-adjusted parameters
  //rho_demo_1 ~ normal(0,1);
  //ra_demo_1 ~ normal(0,1);
  //alpha_demo_1 ~ normal(0,1);
  //rho_demo_2 ~ normal(0,1);
  //ra_demo_2 ~ normal(0,1);
  //alpha_demo_2 ~ normal(0,1);
  //rho_demo_3 ~ normal(0,1);
  //ra_demo_3 ~ normal(0,1);
  //alpha_demo_3 ~ normal(0,1);


  {
    int s;
    s = 1;
    
    Q1[1] = 0;
    Q2[1] = 0;
    Q3[1] = 0;
    
    //Make choice based on which of the 3 Q-value is highest
    choice_log_odds[1] = 7 * Q1[1]; // Scale Q1 value
    choice_log_odds[2] = 7 * Q2[1]; // Scale Q2 value
    choice_log_odds[3] = 7 * Q3[1]; // Scale Q3 value
    //Initial code for two-armed bandit binary decision was just "choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));""
    choice[1] ~ categorical_logit(choice_log_odds);

//If there is a win (outcome > 0.5), change the outcome to out_mod based on sensitivity (rho) and outcome shift (ra) -- otherwise just modify by ra
//Use out_mod for subsequent Q determination
    if (outcome[1] > .5)
      out_mod[1] = rho[1]*outcome[1]+ra[1];
    else
      out_mod[1] = outcome[1]+ra[1];
    if (choice[1]==1) {
      Q1[2] = Q1[1] + alpha[1]*(out_mod[1]-Q1[1]);
      Q2[2] = Q2[1];//*ret[1];
      Q3[2] = Q3[1];
    }
    else if (choice[1]==2) {
      Q2[2] = Q2[1] + alpha[1]*(out_mod[1]-Q2[1]);
      Q1[2] = Q1[1];//*ret[1];
      Q3[2] = Q3[1];
    }
    else if (choice[1] == 3) {
          Q3[2] = Q3[1] + alpha[1] * (out_mod[1] - Q3[1]);
          Q1[2] = Q1[1];
          Q2[2] = Q2[1];
          // Keep Q1 and Q2 at t+1 the same as at t
    }
    

    for (t in 2:trial) {
      if (record_id[t]!=record_id[t-1]) {
        s = s+1;

        Q1[t] = 0;
        Q2[t] = 0;
        Q3[t] = 0;
        
        //Make choice based on which of the 3 Q-value is highest
        choice_log_odds[1] = 7 * Q1[t]; // Scale Q1 value
        choice_log_odds[2] = 7 * Q2[t]; // Scale Q2 value
        choice_log_odds[3] = 7 * Q3[t]; // Scale Q3 value
        //Initial code for two-armed bandit binary decision was just "choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));""
        choice[t] ~ categorical_logit(choice_log_odds);

        if (outcome[t] > .5) //if reward...
         out_mod[t] = rho[s]*outcome[t]+ra[s]; //multiply the outcome prior to value calc by rho (rew sensitiivty)
        else
          out_mod[t] = outcome[t]+ra[s]; // otherwise just add the outcome shift
          
        //For whatever image is picked, update its value but keep the others the same
        if (choice[t]==1) {
          Q1[t+1] = Q1[t] + alpha[s]*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];//*ret[S];
          Q3[t+1] = Q3[t];
        }
        else if (choice[t]==2) {
          Q2[t+1] = Q2[t] + alpha[s]*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];//*ret[S];
          Q3[t+1] = Q3[t];
        }
        else if (choice[t] == 3) {
          Q3[t+1] = Q3[t] + alpha[s] * (out_mod[t] - Q3[t]);
          Q1[t+1] = Q1[t];
          Q2[t+1] = Q2[t];
        } // Keep Q1 and Q2 at t+1 the same as at t
      }
    
    //
      else if (t==trial) {
        //Make choice based on which of the 3 Q-value is highest
        choice_log_odds[1] = 7 * Q1[t]; // Scale Q1 value
        choice_log_odds[2] = 7 * Q2[t]; // Scale Q2 value
        choice_log_odds[3] = 7 * Q3[t]; // Scale Q3 value
        //Initial code for two-armed bandit binary decision was just "choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));""
        choice[t] ~ categorical_logit(choice_log_odds);
      }
    
      else if (block_num[t] != block_num[t-1]) {
        Q1[t] = 0;
        Q2[t] = 0;
        Q3[t] = 0;
        
        //Make choice based on which of the 3 Q-value is highest
        choice_log_odds[1] = 7 * Q1[t]; // Scale Q1 value
        choice_log_odds[2] = 7 * Q2[t]; // Scale Q2 value
        choice_log_odds[3] = 7 * Q3[t]; // Scale Q3 value
        //Initial code for two-armed bandit binary decision was just "choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));""
        choice[t] ~ categorical_logit(choice_log_odds);

        if (outcome[t] > .5)
          out_mod[t] = rho[s]*outcome[t]+ra[s];
        else
          out_mod[t] = outcome[t]+ra[s];
        if (choice[t]==1) {
          Q1[t+1] = Q1[t] + alpha[s]*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];//*ret[S];
          Q3[t+1] = Q3[t];
        }
        else if (choice[t]==2) {
          Q2[t+1] = Q2[t] + alpha[s]*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];//*ret[S];
          Q3[t+1] = Q3[t];
        }
        else if (choice[t] == 3) {
          Q3[t+1] = Q3[t] + alpha[s] * (out_mod[t] - Q3[t]);
          Q1[t+1] = Q1[t];
          Q2[t+1] = Q2[t];
        }
      }
    
      else {
        //Make choice based on which of the 3 Q-value is highest
        choice_log_odds[1] = 7 * Q1[t]; // Scale Q1 value
        choice_log_odds[2] = 7 * Q2[t]; // Scale Q2 value
        choice_log_odds[3] = 7 * Q3[t]; // Scale Q3 value
        //Initial code for two-armed bandit binary decision was just "choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));""
        choice[t] ~ categorical_logit(choice_log_odds);

        if (outcome[t] > .5)
          out_mod[t] = rho[s]*outcome[t]+ra[s];
        else
          out_mod[t] = outcome[t]+ra[s];
        if (choice[t]==1) {
          Q1[t+1] = Q1[t] + alpha[s]*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];//*ret[S];
          Q3[t+1] = Q3[t];
        }
        else if (choice[t]==2) {
          Q2[t+1] = Q2[t] + alpha[s]*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];//*ret[S];
          Q3[t+1] = Q3[t];
        }
        else if (choice[t] == 3) {
          Q3[t+1] = Q3[t] + alpha[s] * (out_mod[t] - Q3[t]);
          Q1[t+1] = Q1[t];
          Q2[t+1] = Q2[t];
        }
      }
    }  
  }
}
