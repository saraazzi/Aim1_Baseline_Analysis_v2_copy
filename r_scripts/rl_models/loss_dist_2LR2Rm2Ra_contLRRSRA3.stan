data {
  int<lower=1> T_loss;
  int<lower=0,upper=1> choice[T_loss];
  vector[T_loss] out_loss;
  vector[T_loss] block_loss;
  vector[T_loss] subj_loss;
  int<lower=1> S;
  vector[S] demo_1;
  vector[S] demo_2;
  vector[S] demo_3;
}

parameters {
  real alpha_m; 		//mean of beta dist for LR
  real<lower=0> alpha_s; 			//variance of beta dist for LR
  real<lower=0> rho_m; 				//mean of norm dist for rew sens/IT
  real<lower=0> rho_s; 				//variance of norm dist for rew sens/IT
  real ra_m; 				//mean of norm dist for outcome shift
  real<lower=0> ra_s; 				//variance of norm dist for outcome shift
  real rho_demo_1;
  real alpha_demo_1;
  real ra_demo_1;
  real rho_demo_2;
  real alpha_demo_2;
  real ra_demo_2;
  real rho_demo_3;
  real alpha_demo_3;
  real ra_demo_3;
  vector[S] rho_raw; 
  vector[S] ra_raw;
  vector[S] alpha_raw;
}

transformed parameters {
  vector[S] rho;             //inverse temp param
  vector[S] ra;
  vector[S] ones;
  vector<lower=0,upper=1>[S] alpha;
  vector[S] alpha_normal;
    
  alpha_normal = (alpha_m + (alpha_demo_1*demo_1) + (alpha_demo_2*demo_2) + (alpha_demo_3*demo_3)) + alpha_s*alpha_raw;
  //alpha_normal = (alpha_m) + alpha_s*alpha_raw;
  ones = rep_vector(1,S);
  alpha = ones ./ (1+exp(-alpha_normal));
  rho = rho_m + (rho_demo_1*demo_1) + (rho_demo_2*demo_2) + (rho_demo_3*demo_3) + rho_s*rho_raw;   
  //rho = rho_m + rho_s*rho_raw;   
  //ra = ra_m + ra_s*ra_raw;   
  ra = ra_m + ra_demo_1*demo_1 + (ra_demo_2*demo_2) + (ra_demo_3*demo_3) + ra_s*ra_raw; 
}

model {

  vector[T_loss] Q1;
  vector[T_loss] Q2;
  vector[T_loss] out_mod;

  //alpha_m ~ normal(0,1);						//top level priors- v.wide
  //alpha_s ~ cauchy(0,2.5);
  //alpha_m ~ beta(1,1);
  //alpha_s ~ pareto(0.1,1.5);
  alpha_m ~ normal(0,2.5);
  alpha_s ~ cauchy(0,2);
  rho_raw ~ normal(0,1);
  rho_s ~ cauchy(0,2.5);
  rho_m ~ normal(0,10); 
  ra_m ~ normal(0,10);
  ra_s ~ cauchy(0,2.5);
  ra_raw ~ normal(0,1);
  alpha_raw ~ normal(0,1);
  rho_demo_1 ~ normal(0,1);
  ra_demo_1 ~ normal(0,1);
  alpha_demo_1 ~ normal(0,1);
  rho_demo_2 ~ normal(0,1);
  ra_demo_2 ~ normal(0,1);
  alpha_demo_2 ~ normal(0,1);
  rho_demo_3 ~ normal(0,1);
  ra_demo_3 ~ normal(0,1);
  alpha_demo_3 ~ normal(0,1);
  

  //alpha~beta(alpha_1,alpha_2);
  //rho~normal((rho_m + (rho_grp*grp_beta)),rho_s); 

  {
    int s;
    s = 1;
    Q1[1] = 0;
    Q2[1] = 0;
    choice[1]~bernoulli_logit(7*(Q2[1] - Q1[1]));

    if (out_loss[1] < -.5)
      out_mod[1] = rho[1]*out_loss[1]+ra[1];
    else
      out_mod[1] = out_loss[1]+ra[1];
    if (choice[1]==0) {
      Q1[2] = Q1[1] + alpha[1]*(out_mod[1]-Q1[1]);
      Q2[2] = Q2[1];//*ret[1];
    }
    else if (choice[1]==1) {
      Q2[2] = Q2[1] + alpha[1]*(out_mod[1]-Q2[1]);
      Q1[2] = Q1[1];//*ret[1];
    }

    for (t in 2:T_loss) {
      if (subj_loss[t]!=subj_loss[t-1]) {
        s = s+1;

        Q1[t] = 0;
        Q2[t] = 0;
        choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));

        if (out_loss[t] < -.5)
          out_mod[t] = rho[s]*out_loss[t]+ra[s];
        else
          out_mod[t] = out_loss[t]+ra[s];
        if (choice[t]==0) {
          Q1[t+1] = Q1[t] + alpha[s]*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];//*ret[S];
        }
        else if (choice[t]==1) {
          Q2[t+1] = Q2[t] + alpha[s]*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];//*ret[S];
        }
      }
    
      else if (t==T_loss) {
        choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));
      }
    
      else if (block_loss[t] != block_loss[t-1]) {
        Q1[t] = 0;
        Q2[t] = 0;
        choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));

        if (out_loss[t] < -.5)
          out_mod[t] = rho[s]*out_loss[t]+ra[s];
        else
          out_mod[t] = out_loss[t]+ra[s];
        if (choice[t]==0) {
          Q1[t+1] = Q1[t] + alpha[s]*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];//*ret[S];
        }
        else if (choice[t]==1) {
          Q2[t+1] = Q2[t] + alpha[s]*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];//*ret[S];
        }
      }
    
      else {
        choice[t]~bernoulli_logit(7*(Q2[t]-Q1[t]));

        if (out_loss[t] < -.5)
          out_mod[t] = rho[s]*out_loss[t]+ra[s];
        else
          out_mod[t] = out_loss[t]+ra[s];
        if (choice[t]==0) {
          Q1[t+1] = Q1[t] + alpha[s]*(out_mod[t]-Q1[t]);
          Q2[t+1] = Q2[t];//*ret[S];
        }
        else if (choice[t]==1) {
          Q2[t+1] = Q2[t] + alpha[s]*(out_mod[t]-Q2[t]);
          Q1[t+1] = Q1[t];//*ret[S];
        }
      }
    }  
  }
}


