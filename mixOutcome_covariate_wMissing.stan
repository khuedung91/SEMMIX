//
// This Stan program defines a simple model, with a
// vector of values 'y' modeled as normally distributed
// with mean 'mu' and standard deviation 'sigma'.
//
// Learn more about model development with Stan at:
//
//    http://mc-stan.org/users/interfaces/rstan.html
//    https://github.com/stan-dev/rstan/wiki/RStan-Getting-Started
//

// The input data is a vector 'y' of length 'N'.
// At the moment the code only accepts 2 mixture components
data {
  int<lower=0> N; // number of ppl
  int<lower=0> M; // number of items
  int H[M]; // number of mixture component for each outcome
  int<lower = 0> Hmax; // maximum number of mixture component
  vector[M] y[N]; // Y matrix of M items for N ppl
  real mu_lambda; //prior for lambda
  real<lower = 0> sig_lambda; // prior for lambda
  real alpha_psi2[M]; // prior for Psi
  real beta_psi2[M]; // prior for Psi
  real alpha_sig2; // prior for Sigma2
  real beta_sig2; // prior for Sigma2
  int<lower = 0> p; // number of covariates
  real mu_beta; // prior for beta
  real<lower =0> Sigma_beta; // prior for beta 
  matrix[N,p] X; // covariates
  vector[sum(H)] mu_mu;
  real<lower = 0> sig_mu;
  vector[sum(H)] alpha_w; // prior for w
  int startpos[M];
  int endpos[M];
  //real<lower=0> sigma;
  // info for missing data
  int indAvailMat[M,N];
  int nAvail[M];
}
parameters {
 // vector[N] eta_norm; // normalized eta for each person
  vector[N] eta;
  vector<lower = 0>[M-1] lambday; // loading item k, fixing the first to be 1
  real<lower =0> sigma2;    //var of the factor
  vector[p] beta;
  vector[sum(H)] muvector; // m
  vector<lower =0>[sum(H)] psi2vector; // s
  vector<lower = 0>[sum(H)] weightvec; // weight matrix
}
transformed parameters{
 // vector[N] eta;
  vector<lower =0>[sum(H)] psivector; // s
  real<lower = 0> sigma;
  sigma = sqrt(sigma2);
  psivector = sqrt(psi2vector);
  //eta = X*beta + sigma*eta_norm; // eta ~ N(x^Tbeta,sigma2)
}

// The model to be estimated. 
model {
  vector[M] lambda;
  beta ~ normal(mu_beta,Sigma_beta);
  eta ~ normal(X*beta,sigma);
 // eta_norm ~ normal(0,1) ;
  lambda[1] = 1;
  lambda[2:M] = lambday;
  
  sigma2 ~ inv_gamma(alpha_sig2,beta_sig2);
  for(j in 1:M){
    for(h in startpos[j]:endpos[j]){
      psi2vector[h] ~ inv_gamma(alpha_psi2[j],beta_psi2[j]);
      muvector[h] ~ normal(mu_mu[h],sig_mu);
    }
  }
  for(k in 1:(M-1) ){
      lambday[k] ~ normal(mu_lambda,sig_lambda);
  }
  
 // int pos = 1;
  for(j in 1:M){
    vector[H[j]] pie = segment(weightvec, startpos[j], H[j]); 
    //Return the vector consisting of the n elements of v starting at i; 
    //i.e., elements i through through i + n - 1.
    pie = pie / sum(pie); // simplex
    
   //
    //log(weightvec[startpos[j]:endpos[j]]);
    for(i in 1:nAvail[j]){
      vector[H[j]] lps = log(pie);
      for(k in 1:H[j]){
        lps[k] += normal_lpdf(y[indAvailMat[j,i],j] | muvector[startpos[j]+ k-1] + lambda[j]*eta[indAvailMat[j,i]], psivector[startpos[j]+ k-1]);
      } // end mix component
      target += log_sum_exp(lps);
    } // end i loop
  //  pos = pos + H[j];
   } // end j loop
   target += gamma_lpdf(weightvec | alpha_w, 1);
}