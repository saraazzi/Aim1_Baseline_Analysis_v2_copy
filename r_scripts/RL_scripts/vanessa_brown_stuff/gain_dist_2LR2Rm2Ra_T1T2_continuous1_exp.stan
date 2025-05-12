data {
  int<lower=1> T_gain;
  int<lower=0,upper=1> choice[T_gain];
  vector[T_gain] out_gain;
  vector[T_gain] block_gain;
  int subj_gain[T_gain];
  int T2_ind[T_gain];
  vector[T_gain] visit_gain;
  int<lower=1> S;
  int<lower=1> S_T2;
  int subj_count[T_gain];
  int subj_count_T2[T_gain];
  vector[S] demo_1;
  vector[S_T2] demo_4;
}

parameters {
  real alpha_m; 		          //mean of LR (alpha)
  real ra_m; 				          //mean of outcome shift (ra)
  real<lower=0> rho_m; 				//mean of rew sens (rho)
  
  real rho_visit_m;  		      //mean change with visit
  real alpha_visit_m;
  real ra_visit_m;
  
  real rho_demo_1; 		        //T1 relationship w/demographic variable (covariate)
  real alpha_demo_1;
  real ra_demo_1;
  
  real rho_int_4_m; 		      //change with change in demographic variable
  real alpha_int_4_m;
  real ra_int_4_m;
  
  real<lower=0> alpha_s; 			//variance of LR
  real<lower=0> ra_s; 				//variance of outcome shift
  real<lower=0> rho_s; 				//variance of rew sens
  
  real<lower=0> rho_visit_s;
  real<lower=0> alpha_visit_s;
  real<lower=0> ra_visit_s;
  
  real<lower=0> rho_int_4_s;
  real<lower=0> alpha_int_4_s;
  real<lower=0> ra_int_4_s;
  
  vector[S] rho_visit_raw;
  vector[S] alpha_visit_raw;
  vector[S] ra_visit_raw;
  
  vector[S] rho_int_4_raw;
  vector[S] alpha_int_4_raw;
  vector[S] ra_int_4_raw;
  
  vector[S] rho_raw;
  vector[S] ra_raw;
  vector[S] alpha_raw;
}

transformed parameters {
  vector[T_gain] rho;             
  vector[T_gain] ra;
  vector[T_gain] ones;
  vector<lower=0,upper=1>[T_gain] alpha;
  vector[T_gain] alpha_normal;
  
  for (trial in 1:T_gain) {
    if (T2_ind[trial]==1) { //if subj has data for 2nd visit (T2)
    //param = mean + visit (f T2) + relationship w/covariate + change with covariate (if T2)
    alpha_normal[trial] = alpha_m
    +(alpha_visit_m+alpha_visit_s*alpha_visit_raw[subj_count[trial]])
      *visit_gain[trial]
    +alpha_demo_1*demo_1[subj_count[trial]]
    +(alpha_int_4_m+alpha_int_4_s*alpha_int_4_raw[subj_count[trial]])
      *demo_4[subj_count_T2[trial]]*visit_gain[trial]
    +alpha_s*alpha_raw[subj_count[trial]];

    rho[trial] =  rho_m
    +(rho_visit_m+rho_visit_s*rho_visit_raw[subj_count[trial]])*visit_gain[trial]
    +rho_demo_1*demo_1[subj_count[trial]]
    +(rho_int_4_m+rho_int_4_s*rho_int_4_raw[subj_count[trial]])*demo_4[subj_count_T2[trial]]*visit_gain[trial]
    +rho_s*rho_raw[subj_count[trial]];  
   
    ra[trial] =  ra_m
    +(ra_visit_m+ra_visit_s*ra_visit_raw[subj_count[trial]])*visit_gain[trial]
    +ra_demo_1*demo_1[subj_count[trial]]
    +(ra_int_4_m+ra_int_4_s*ra_int_4_raw[subj_count[trial]])*demo_4[subj_count_T2[trial]]*visit_gain[trial]
    +ra_s*ra_raw[subj_count[trial]];
    } else { //if subj does not have data for 2nd visit (T2)
    //param = mean + relationship w/covariate
    alpha_normal[trial] = alpha_m
    +alpha_demo_1*demo_1[subj_count[trial]]
    +alpha_s*alpha_raw[subj_count[trial]];

    rho[trial] = rho_m
    +rho_demo_1*demo_1[subj_count[trial]]
    +rho_s*rho_raw[subj_count[trial]];  
   
    ra[trial] = ra_m
    +ra_demo_1*demo_1[subj_count[trial]]
    +ra_s*ra_raw[subj_count[trial]]; 
    }
  }
  ones = rep_vector(1,T_gain);
  alpha = ones ./ (1+exp(-alpha_normal));
}

model {

  vector[T_gain] Q1;
  vector[T_gain] Q2;
  vector[T_gain] out_mod;

  alpha_m ~ normal(0,2.5);
  rho_m ~ normal(0,10); 
  ra_m ~ normal(0,10);
  rho_visit_m ~ normal(0,1);
  ra_visit_m ~ normal(0,1);
  alpha_visit_m ~ normal(0,1);
  rho_demo_1 ~ normal(0,1);
  ra_demo_1 ~ normal(0,1);
  alpha_demo_1 ~ normal(0,1);
  rho_int_4_m ~ normal(0,1);
  ra_int_4_m ~ normal(0,1);
  alpha_int_4_m ~ normal(0,1);
  
  alpha_s ~ cauchy(0,2);
  rho_s ~ cauchy(0,2.5);
  ra_s ~ cauchy(0,2.5);
  rho_visit_s ~ cauchy(0,2);
  ra_visit_s ~ cauchy(0,2);
  alpha_visit_s ~ cauchy(0,2);
  rho_int_4_s ~ cauchy(0,2);
  ra_int_4_s ~ cauchy(0,2);
  alpha_int_4_s ~ cauchy(0,2);
  
  rho_raw ~ normal(0,1);
  ra_raw ~ normal(0,1);
  alpha_raw ~ normal(0,1);
  rho_visit_raw ~ normal(0,1);
  ra_visit_raw ~ normal(0,1);
  alpha_visit_raw ~ normal(0,1);
  rho_int_4_raw ~ normal(0,1);
  ra_int_4_raw ~ normal(0,1);
  alpha_int_4_raw ~ normal(0,1);

  {
    
    Q1[1] = 0;
    Q2[1] = 0;
    choice[1]~bernoulli_logit(7*(Q2[1] - Q1[1]));

    if (out_gain[1] > .5)
      out_mod[1] = (rho[1])*out_gain[1]+(ra[1]);
    else
      out_mod[1] = out_gain[1]+(ra[1]);
    if (choice[1]==0) {
      Q1[2] = Q1[1] + (alpha[1])*(out_mod[1]-Q1[1]);
      Q2[2] = Q2[1];
    }
    else if (choice[1]==1) {
      Q2[2] = Q2[1] + (alpha[1])*(out_mod[1]-Q2[1]);
      Q1[2] = Q1[1];
    }

    for (t in 2:T_gain) {
      if (subj_gain[t]!=subj_gain[t-1]) { //new subject

        Q1[t] = 0;
        Q2[t] = 0;
        choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));

        if (out_gain[t] > .5)
         out_mod[t] = (rho[t])*out_gain[t]+(ra[t]);
        else
          out_mod[t] = out_gain[t]+(ra[t]);
        if (choice[t]==0) {
          Q1[t+1] = Q1[t] + (alpha[t])*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];
        }
        else if (choice[t]==1) {
          Q2[t+1] = Q2[t] + (alpha[t])*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];
        }
      }
    
      else if (t==T_gain) { //last trial
        choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));
      }
    
      else if (block_gain[t] != block_gain[t-1]) { //new block
        Q1[t] = 0;
        Q2[t] = 0;
        choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));

        if (out_gain[t] > .5)
          out_mod[t] = (rho[t])*out_gain[t]+(ra[t]);
        else
          out_mod[t] = out_gain[t]+(ra[t]);
        if (choice[t]==0) {
          Q1[t+1] = Q1[t] + (alpha[t])*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];
        }
        else if (choice[t]==1) {
          Q2[t+1] = Q2[t] + (alpha[t])*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];
        }
      }
    
      else { //all other trials
        choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));

        if (out_gain[t] > .5)
          out_mod[t] = (rho[t])*out_gain[t]+(ra[t]);
        else
          out_mod[t] = out_gain[t]+(ra[t]);
        if (choice[t]==0) {
          Q1[t+1] = Q1[t] + (alpha[t])*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];
        }
        else if (choice[t]==1) {
          Q2[t+1] = Q2[t] + (alpha[t])*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];
        }
      }
    }  
  }
}

generated quantities {
  vector[T_gain] Q1;
  vector[T_gain] Q2;
  vector[T_gain] out_mod;
  vector[T_gain] log_lik;
  {
    Q1[1] = 0;
    Q2[1] = 0;
    log_lik[1] = bernoulli_logit_lpmf(choice[1]|7*(Q2[1]-Q1[1]));

    if (out_gain[1] > .5)
      out_mod[1] = rho[1]*out_gain[1]+ra[1];
    else
      out_mod[1] = out_gain[1]+ra[1];
    if (choice[1]==0) {
      Q1[2] = Q1[1] + alpha[1]*(out_mod[1]-Q1[1]);
      Q2[2] = Q2[1];
    }
    else if (choice[1]==1) {
      Q2[2] = Q2[1] + alpha[1]*(out_mod[1]-Q2[1]);
      Q1[2] = Q1[1];
    }
  for (t in 2:T_gain) {
      if (subj_gain[t]!=subj_gain[t-1]) {

        Q1[t] = 0;
        Q2[t] = 0;
        log_lik[t] = bernoulli_logit_lpmf(choice[t]|7*(Q2[t]-Q1[t]));

        if (out_gain[t] > .5)
          out_mod[t] = rho[t]*out_gain[t]+ra[t];
        else
          out_mod[t] = out_gain[t]+ra[t];
        if (choice[t]==0) {
          Q1[t+1] = Q1[t] + alpha[t]*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];
        }
        else if (choice[t]==1) {
          Q2[t+1] = Q2[t] + alpha[t]*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];
        }
      }

      else if (t==T_gain) {
        if (out_gain[t] > .5)
          out_mod[t] = rho[t]*out_gain[t]+ra[t];
        else
          out_mod[t] = out_gain[t]+ra[t];
        log_lik[t] = bernoulli_logit_lpmf(choice[t]|7*(Q2[t]-Q1[t]));
      }

      else if (block_gain[t] != block_gain[t-1]) {
        Q1[t] = 0;
        Q2[t] = 0;
        log_lik[t] = bernoulli_logit_lpmf(choice[t]|7*(Q2[t]-Q1[t]));

        if (out_gain[t] > .5)
          out_mod[t] = rho[t]*out_gain[t]+ra[t];
        else
          out_mod[t] = out_gain[t]+ra[t];
        if (choice[t]==0) {
          Q1[t+1] = Q1[t] + alpha[t]*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];
        }
        else if (choice[t]==1) {
          Q2[t+1] = Q2[t] + alpha[t]*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];
        }
      }

      else {
        log_lik[t] = bernoulli_logit_lpmf(choice[t]|7*(Q2[t]-Q1[t]));

        if (out_gain[t] > .5)
          out_mod[t] = rho[t]*out_gain[t]+ra[t];
        else
          out_mod[t] = out_gain[t]+ra[t];
        if (choice[t]==0) {
          Q1[t+1] = Q1[t] + alpha[t]*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];
        }
        else if (choice[t]==1) {
          Q2[t+1] = Q2[t] + alpha[t]*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];
        }
      }
    }
  }
}
