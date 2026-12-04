# example

# SEMMIX with MAR outcomes

rm(list = ls())
library(mixtools)
library(cubature)
library(ks)
library(invgamma)
library(mclust)
library(matrixStats)
library(dirmult)
library(MASS)
# library(tidyverse)
library(rstan) # comment this if you don't need to run MCMC
library(coda)
# 


source("functions_ms.R")

# Set number of outcomes and observations per outcome:
M <- 4
N <- 1000
# mean and sigma for mixture component
H <- c(1,2,2,1)
Hmax = max(H)
wMat <- matrix(NA,M,Hmax,byrow=T)
wMat[1,1] <- 1
wMat[2,1:H[2]] <- c(0.3,0.7)
wMat[3,1:H[3]] <- c(0.2,0.8)
wMat[4,1]<- 1
muMat <- array(NA,dim = c(M,Hmax))#matrix(rep(c(-5,3),M),M,Hmax,byrow=T)
muMat[1,1] <- c(-10); 
muMat[2,1:2] <- c(-15,3)
muMat[3,1:2] <- c(-10,4)
muMat[4,1] <- 4
psiMat <- array(NA,dim = c(M,Hmax))
psiMat[1,1]<- 2
psiMat[2,]<- c(1.2,1.5)
psiMat[3,]<- c(1.8,2.3)
psiMat[4,1]<- 1
psisqMat <- psiMat^2   ;  

muVec = psisqVec = NULL
for(j in 1:M){
  muVec = c(muVec,muMat[j,1:H[j]])
  psisqVec = c(psisqVec,psisqMat[j,1:H[j]])
}

lambda <- c(1,0.8,0.5,0.2)#,0.4,0.7,0.3); 
sigma <- 1.5
p <- 2
beta1True <- 1 ; beta2True <- 2
betaTrue <- c(beta1True,beta2True)



# how many parameters are we checking?
nLambda <- length(lambda)
nBeta <- p
nMu <- sum(H)
nPsi <- sum(H)
nSigma <- 1
nPar <- nLambda + nBeta + nMu + nPsi + nSigma 
parTrue <- c(lambda,beta1True,beta2True,muVec,psisqVec,sigma^2)


# Prior specification
mu.lambda <- 1; sigsq.lambda <- 1
alpha.psisq <- 2.390625; beta.psisq <- 8.691406
alpha.sigsq <- 1; beta.sigsq <- 1
mu.beta <- rep(0,p); Sigma.beta <- diag(p)*10^2; Sigma.beta.inv <- solve(Sigma.beta)

mu.mu <- array(0,dim = c(M,Hmax)); sigsq.mu <- 100; 
alpha.w = 10

set.seed(12345)

x1 <- rnorm(N,3,2)
x2 <- runif(N,0,5)
X <- cbind(x1,x2) # Note: X is keep fixed here

f <- beta1True*x1 + beta2True*x2 + sigma*rnorm(N) 

y <- array(NA,dim=c(N,m=M))
# generate data
for(j in 1:M){
  #y[,j] <- f*lambda[j] + psi[j]*rnormmix(N,lambda=wMat[j,],mu=mMat[j,],sigma=sMat[j,])
  for(i in 1:N){
    y[i,j] <-  rnormmix(1,lambda=wMat[j,1:H[j]],mu=f[i]*lambda[j] +muMat[j,1:H[j]],
                        sigma=psiMat[j,1:H[j]])
  }
}

colnames(y) <- paste0('y',seq(1:M))


# randomly removing observations
# The probability of missingness on the X3, X4 depended on the quartiles of the sum of X1 X2
sumy1y2 <- y[,1]+y[,2]
thres <- quantile(sumy1y2, probs = c(0.3))
tmpid <- which(sumy1y2 < thres)
nRemove3 <- tmpid[rbinom(length(tmpid),1,0.1)==1] #sample(tmpid,round(length(tmpid)*0.1))
nRemove4 <- tmpid[rbinom(length(tmpid),1,0.23)==1]#sample(tmpid,round(length(tmpid)*0.23))
y[nRemove3,3] <- -999
y[nRemove4,4] <- -999

tmpid <- which(sumy1y2 > thres)
nRemove3 <- tmpid[rbinom(length(tmpid),1,0.3)==1]#sample(tmpid,round(length(tmpid)*0.3))
nRemove4 <- tmpid[rbinom(length(tmpid),1,0.15)==1]#sample(tmpid,round(length(tmpid)*0.15))
y[nRemove3,3] <- -999
y[nRemove4,4] <- -999

#--------------_#

ifObservedMat = array(1,dim = c(N,M))
for(i in 1:N){
  for(j in 1:M){
    if(y[i,j]==-999){
      ifObservedMat[i,j] = 0
    }
  }
}
sum(y==-999)
N*M - sum(ifObservedMat)
indAvail <- vector('list',M)
for(j in 1:M){
  indAvail[[j]] <- which(ifObservedMat[,j]==1,)
}

outAvail <- vector('list',N)
for(i in 1:N){
  outAvail[[i]] <- which(ifObservedMat[i,]==1)
}

#----------------------------------#
# SEMMIX
MFVB_model1 <- MFVBforMixtureOutcomes(y,N,M,H,X,p= p,mu.lambda=mu.lambda,sigsq.lambda=sigsq.lambda,
                                      alpha.psisq = alpha.psisq, beta.psisq = beta.psisq, 
                                      alpha.sigsq = alpha.sigsq, beta.sigsq = beta.sigsq, 
                                      mu.beta = mu.beta, Sigma.beta = Sigma.beta, 
                                      alpha.w = alpha.w, mu.mu = mu.mu, sigsq.mu = sigsq.mu, 
                                      indAvail, outAvail, wMat, tolVal=0.001,maxIter=2000,convChk=FALSE)

#-----------------------------------#
# test model with no mixture
MFVB_noMix <- MFVBforMixtureOutcomes(y,N,M,H= rep(1,M),X,p= 2,mu.lambda=mu.lambda,sigsq.lambda=sigsq.lambda,
                                     alpha.psisq = alpha.psisq, beta.psisq = beta.psisq, 
                                     alpha.sigsq = alpha.sigsq, beta.sigsq = beta.sigsq, 
                                     mu.beta = rep(0,2), Sigma.beta = Sigma.beta, 
                                     alpha.w = alpha.w, mu.mu = mu.mu, sigsq.mu = sigsq.mu, 
                                     indAvail, outAvail, wMat, tolVal=0.001,maxIter=10000,convChk=FALSE)

#----------------------_#
# mixture of Gaussian for the latent variables - 2 components
K = 2
mu.nu <- rep(0,M); 
sigsq.nu <- rep(100^2,M); 

MFVB_model2 <- MFVBforMixtureLatent(y,N,M,K=K,X,p=2,
                                     mu.lambda=mu.lambda,
                                     sigsq.lambda=sigsq.lambda,
                                     alpha.psisq = alpha.psisq, beta.psisq = beta.psisq, 
                                     alpha.sigsq = rep(alpha.sigsq,K), beta.sigsq = rep(beta.sigsq,K), 
                                     mu.beta = rep(0,p), Sigma.beta = Sigma.beta, 
                                     alpha.w = alpha.w, mu.nu = mu.nu, sigsq.nu = sigsq.nu, 
                                     indAvail, outAvail)

#----------_#
# estimated coefficients
MFVB_model1$mu.q.beta.MFVB
MFVB_noMix$mu.q.beta.MFVB
MFVB_model2$mu.q.beta.MFVB

#------------#
# mixing proportion
MFVB_model1$alpha.q.w.MFVB
MFVB_model2$alpha.q.w.MFVB/sum(MFVB_model2$alpha.q.w.MFVB)

#--------------#
# bootstrap and obtain VDIC and VAIC

library(doParallel)
library(foreach)
library(ranger)
n.cores <- 6
my.cluster <- makeCluster(
  n.cores,
  type = "FORK"
)

registerDoParallel(cl = my.cluster)


# For SEMMIX

nBootstrap = 100
myList_M1 <- getBootLLH_model1(MFVB_model1,y,X,H,mu.mu,wMat,outAvail,nBootstrap)

# get VDIC and VWAIC
vaic_list_M1_Boot <- VAIC_model1_Boot(
  MFVB_model1,y,H,
  myList_M1[,(ncol(myList_M1)-N+1):ncol(myList_M1)],
  getWAIC = TRUE)

# Get boostrapped 95% CI
# apply(myList2[,1:(ncol(myList2)-N)],2,sd)[17:18]
CI_M1 <- constructCI(MFVB_model1,M,p,H,K=0,modelOption = 1)
deltaMat = sweep(myList_M1[,1:(ncol(myList_M1)-N )],2,CI_M1$CI[,2])
quantileMat = apply(deltaMat,2,quantile,prob = c(0.025,0.975)) # 
percentile_CI_mfvb = rbind(CI_M1$CI[,2]+ quantileMat[1,],
                           CI_M1$CI[,2],
                           CI_M1$CI[,2]+ quantileMat[2,])# 

percentile_CI_mfvb

#-------------_#
# model without mixture
myList_M0 <- getBootLLH_model1(MFVB_noMix,y,X,rep(1,M),array(1,dim = c(M,1)),
                               array(1,dim = c(M,1)),
                               outAvail,nBootstrap)

# get VDIC and VWAIC
vaic_list_M0_Boot <- VAIC_model1_Boot(
  MFVB_noMix,y,rep(1,M),
  myList_M0[,(ncol(myList_M0)-N+1):ncol(myList_M0)],
  getWAIC = TRUE)

#------------------#
# bootstrap for mixture of latent variable model
myList_M2 <- foreach(
  b = 1:nBootstrap, .combine = 'rbind', .packages=c("ks","invgamma","MASS","dirmult",'matrixStats','mixtools'),
  .multicombine = TRUE, .maxcombine = nBootstrap) %dopar% {
    set.seed(b+ 10000)
    newidx <- sample(N,N,replace=T)
    yboot <- y[newidx,]
    Xboot <- X[newidx,]
    
    ifObservedMatBoot = array(1,dim = c(N,M))
    for(i in 1:N){
      for(j in 1:M){
        if(yboot[i,j]==-999){
          ifObservedMatBoot[i,j] = 0
        }
      }
    }
    indAvailBoot <- vector('list',M)
    for(j in 1:M){
      indAvailBoot[[j]] <- which(ifObservedMatBoot[,j]==1,)
    }
    
    outAvailBoot <- vector('list',N)
    for(i in 1:N){
      outAvailBoot[[i]] <- which(ifObservedMatBoot[i,]==1)
    }
    
    MFVB_tmp <-MFVBforMixtureLatent(yboot,N,M,K=K,Xboot,p=2,
                                    mu.lambda=mu.lambda,
                                    sigsq.lambda=sigsq.lambda,
                                    alpha.psisq = alpha.psisq, beta.psisq = beta.psisq,
                                    alpha.sigsq = rep(alpha.sigsq,K), beta.sigsq = rep(beta.sigsq,K),
                                    mu.beta = rep(0,p), Sigma.beta = Sigma.beta,
                                    alpha.w = alpha.w, mu.nu = mu.nu, sigsq.nu = sigsq.nu,
                                    indAvailBoot, outAvailBoot,getParOnly = FALSE)
    
    nuEst <- MFVB_tmp$mu.q.nu.MFVB
    psi2Est<- MFVB_tmp$beta.q.psisq.MFVB/(MFVB_tmp$alpha.q.psisq.MFVB-1)
    sig2Est <- MFVB_tmp$beta.q.sigsq.MFVB/(MFVB_tmp$alpha.q.sigsq.MFVB-1)
    
    # parOrd is which parameter is used to order the columns of mu.q.beta
    o2 <- order(MFVB_tmp$mu.q.beta.MFVB[2,])
    betaEstMat <- MFVB_tmp$mu.q.beta.MFVB[,o2]
    #order is lambda,beta,nu,psi,sig2, w
    meanVec <- c(MFVB_tmp$mu.q.lambda.MFVB,c(betaEstMat),nuEst,psi2Est,
                 sig2Est[o2], MFVB_tmp$alpha.q.w.MFVB[o2]/sum(MFVB_tmp$alpha.q.w.MFVB[o2]))
    
    
    tmp_llh <- rep(NA,N)
    
    psiTemp <- sqrt(MFVB_tmp$beta.q.psisq.MFVB/(MFVB_tmp$alpha.q.psisq.MFVB-1))
    wTemp <- MFVB_tmp$alpha.q.w.MFVB/sum(MFVB_tmp$alpha.q.w.MFVB)
 
    for(i in 1:N){
      refid <- which(newidx==i)
      
      if(length(refid)==0){
        etaTemp <- rnorm(1,mean = MFVB_model2$mu.q.eta.MFVB[i],
                         sd = sqrt(MFVB_model2$sigsq.q.eta.MFVB[i]))
      }else{
        etaTemp <- mean(MFVB_tmp$mu.q.eta.MFVB[refid])
      }
      
      tmp_llh[i] <-  loglike.Model2(matrix(y[i,outAvail[[i]]],nrow = 1),
                                    MFVB_tmp$mu.q.nu.MFVB[outAvail[[i]]],
                                    MFVB_tmp$mu.q.lambda.MFVB[outAvail[[i]]],
                                    etaTemp,
                                    psiTemp[outAvail[[i]]],
                                    rep(1,length(outAvail[[i]])))
    }
    c(meanVec,tmp_llh)
  }

vaic_list_M2_Boot <- VAIC_model2_Boot(
  MFVB_model2,y,K,myList_M2[,(ncol(myList_M2)-N+1):ncol(myList_M2)],
  getWAIC = TRUE)

# 95% CI
CI_M2 = constructCI(MFVB_model2,M,p,H,K=K,modelOption = 2)

# bootstrapped CI
deltaMat2 = sweep(myList_M2[,1:(ncol(myList_M2)-N-2 )],2,CI_M2$CI[,2])
quantileMat_2 = apply(deltaMat2,2,quantile,prob = c(0.025,0.975)) #
percentile_CI_mfvb_M2 = rbind(CI_M2$CI[,2]+ quantileMat_2[1,],
                              CI_M2$CI[,2],
                              CI_M2$CI[,2]+ quantileMat_2[2,])# 


#-----------------_#
# run MCMC for SEMMIX and obtain CI
indAvailMat <- array(-999,dim = c(M,N))
nAvailOutcome <- rep(NA,M)
for(j in 1:M){
  nAvailOutcome[j] <- length(indAvail[[j]])
  indAvailMat[j,1:nAvailOutcome[j]] <- indAvail[[j]]
}
MCMCdata <- list(N=N,M=M,H = H, Hmax = max(H),y=y,mu_lambda=mu.lambda,sig_lambda=sqrt(sigsq.lambda),
                 alpha_psi2=rep(alpha.psisq,M),beta_psi2 =rep(beta.psisq,M),
                 alpha_sig2=alpha.sigsq,beta_sig2 = beta.sigsq,
                 Sigma_beta = sqrt(Sigma.beta[1,1]),  mu_beta = mu.beta[1], 
                 mu_mu = rep(0,sum(H)),sig_mu=sqrt(sigsq.mu), X= X,p = p,
                 alpha_w = rep(alpha.w,sum(H)),
                 startpos = c(1,2,4,6), endpos = c(1,3,5,6),
                 indAvailMat = indAvailMat, nAvail = nAvailOutcome)

HMCresults <- stan(file='mixOutcome_covariate_wMissing.stan',
                   data=MCMCdata,iter=20000,warmup=10000,
                   chains=1,algorithm='NUTS')

MCMC_Time_M1 <- sum(get_elapsed_time(HMCresults))

# Compute mcmc CI 
# order is lambda, beta, mu, psi, sigma
mcmc_CI <- array(NA,dim = c(nPar,3))
lambdaMCMC <- as.matrix(As.mcmc.list(HMCresults,pars = 'lambday'))
mcmc_CI[1,] <- rep(1,3)
mcmc_CI[2:nLambda,1] <- apply(lambdaMCMC,2,quantile, prob = 0.025)
mcmc_CI[2:nLambda,2] <- colMeans(lambdaMCMC)
mcmc_CI[2:nLambda,3] <- apply(lambdaMCMC,2,quantile, prob = 0.975)

betaMCMC <- as.matrix(As.mcmc.list(HMCresults,pars = 'beta'))
mcmc_CI[(nLambda+1):(nLambda+nBeta),1] <- apply(betaMCMC,2,quantile, prob = 0.025)
mcmc_CI[(nLambda+1):(nLambda+nBeta),2] <- colMeans(betaMCMC)
mcmc_CI[(nLambda+1):(nLambda+nBeta),3] <- apply(betaMCMC,2,quantile, prob = 0.975)

#mu and psi
muMCMC <- as.matrix(As.mcmc.list(HMCresults,pars = 'muvector'))
psiMCMC <- as.matrix(As.mcmc.list(HMCresults,pars = 'psi2vector'))
pos = 1
for(j in 1:M){
  tmpMu <- muMCMC[,pos:(pos+H[j]-1)]
  tmpPsi <- psiMCMC[,pos:(pos+H[j]-1)]
  if(H[j]==1){
    mcmc_CI[(nLambda+nBeta+pos),2] <- mean(tmpMu)
    mcmc_CI[(nLambda+nBeta+pos),c(1,3)] <- quantile(tmpMu,prob = c(0.025,0.975))
    
    mcmc_CI[(nLambda+nBeta+nMu+pos),2] <- mean(tmpPsi)
    mcmc_CI[(nLambda+nBeta+nMu+pos),c(1,3)] <- quantile(tmpPsi,prob = c(0.025,0.975))
  }else{
    meanTmp <- colMeans(tmpMu)
    ordermu <- order(meanTmp)
    mcmc_CI[(nLambda+nBeta+pos):(nLambda+nBeta+pos+H[j]-1),2] <- meanTmp[ordermu]
    mcmc_CI[(nLambda+nBeta+pos):(nLambda+nBeta+pos+H[j]-1),1] <- apply(tmpMu[,ordermu],2,quantile, prob = 0.025)
    mcmc_CI[(nLambda+nBeta+pos):(nLambda+nBeta+pos+H[j]-1),3] <- apply(tmpMu[,ordermu],2,quantile, prob = 0.975)
    
    mcmc_CI[(nLambda+nBeta+nMu+pos):(nLambda+nBeta+nMu+pos+H[j]-1),2] <- colMeans(tmpPsi)[ordermu]
    mcmc_CI[(nLambda+nBeta+nMu+pos):(nLambda+nBeta+nMu+pos+H[j]-1),1] <- apply(tmpPsi[,ordermu],2,quantile, prob = 0.025)
    mcmc_CI[(nLambda+nBeta+nMu+pos):(nLambda+nBeta+nMu+pos+H[j]-1),3] <- apply(tmpPsi[,ordermu],2,quantile, prob = 0.975)
  }
  pos = pos + H[j]
}
# sig2
sig2MCMC <- as.matrix(As.mcmc.list(HMCresults,pars = 'sigma2'))
mcmc_CI[nPar,2] <- mean(sig2MCMC)
mcmc_CI[nPar,c(1,3)] <- quantile(sig2MCMC,prob = c(0.025,0.975))

mcmc_CI = t(mcmc_CI)

library(sessioninfo)
sessioninfo::session_info()

# ─ Session info ───────────────────────────────────────────────────────────────────────────────────
# setting  value
# version  R version 4.5.1 (2025-06-13)
# os       macOS Tahoe 26.7.3
# system   aarch64, darwin20
# ui       RStudio
# language (EN)
# collate  en_US.UTF-8
# ctype    en_US.UTF-8
# tz       Australia/Perth
# date     2026-12-04
# rstudio  2024.12.0+467 Kousa Dogwood (desktop)
# pandoc   NA
# quarto   1.5.57 @ /Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto
# 
# ─ Packages ───────────────────────────────────────────────────────────────────────────────────────
# package      * version  date (UTC) lib source
# callr          3.7.6    2024-03-25 [2] CRAN (R 4.5.0)
# cli            3.6.5    2025-04-23 [2] CRAN (R 4.5.0)
# coda         * 0.19-4.1 2024-01-31 [2] CRAN (R 4.5.0)
# codetools      0.2-20   2024-03-31 [2] CRAN (R 4.5.1)
# colorspace     2.1-2    2025-09-22 [2] CRAN (R 4.5.0)
# cubature     * 2.1.4    2025-06-02 [2] CRAN (R 4.5.0)
# data.table     1.17.8   2025-07-10 [2] CRAN (R 4.5.0)
# digest         0.6.37   2024-08-19 [2] CRAN (R 4.5.0)
# dirmult      * 0.1.3-5  2022-03-21 [2] CRAN (R 4.5.0)
# doParallel   * 1.0.17   2022-02-07 [2] CRAN (R 4.5.0)
# dplyr          1.2.1    2026-04-03 [1] CRAN (R 4.5.2)
# farver         2.1.2    2024-05-13 [2] CRAN (R 4.5.0)
# fastmap        1.2.0    2024-05-15 [2] CRAN (R 4.5.0)
# foreach      * 1.5.2    2022-02-02 [2] CRAN (R 4.5.0)
# generics       0.1.4    2025-05-09 [2] CRAN (R 4.5.0)
# ggplot2        4.0.0    2025-09-11 [2] CRAN (R 4.5.0)
# glue           1.8.0    2024-09-30 [2] CRAN (R 4.5.0)
# gridExtra      2.3      2017-09-09 [2] CRAN (R 4.5.0)
# gtable         0.3.6    2024-10-25 [2] CRAN (R 4.5.0)
# htmltools      0.5.8.1  2024-04-04 [2] CRAN (R 4.5.0)
# htmlwidgets    1.6.4    2023-12-06 [2] CRAN (R 4.5.0)
# httr           1.4.7    2023-08-15 [2] CRAN (R 4.5.0)
# inline         0.3.21   2025-01-09 [2] CRAN (R 4.5.0)
# invgamma     * 1.2      2025-07-02 [2] CRAN (R 4.5.0)
# iterators    * 1.0.14   2022-02-05 [2] CRAN (R 4.5.0)
# jsonlite       2.0.0    2025-03-27 [2] CRAN (R 4.5.0)
# kernlab        0.9-33   2024-08-13 [2] CRAN (R 4.5.0)
# KernSmooth     2.23-26  2025-01-01 [2] CRAN (R 4.5.1)
# ks           * 1.15.1   2025-05-04 [2] CRAN (R 4.5.0)
# lattice        0.22-7   2025-04-02 [2] CRAN (R 4.5.1)
# lazyeval       0.2.2    2019-03-15 [2] CRAN (R 4.5.0)
# lifecycle      1.0.5    2026-01-08 [1] CRAN (R 4.5.2)
# loo            2.8.0    2024-07-03 [2] CRAN (R 4.5.0)
# magrittr       2.0.4    2025-09-12 [2] CRAN (R 4.5.0)
# MASS         * 7.3-65   2025-02-28 [2] CRAN (R 4.5.1)
# Matrix         1.7-3    2025-03-11 [2] CRAN (R 4.5.1)
# matrixStats  * 1.5.0    2025-01-07 [2] CRAN (R 4.5.0)
# mclust       * 6.1.1    2024-04-29 [2] CRAN (R 4.5.0)
# mixtools     * 2.0.0.1  2025-03-08 [2] CRAN (R 4.5.0)
# mvtnorm        1.3-3    2025-01-10 [2] CRAN (R 4.5.0)
# nlme           3.1-168  2025-03-31 [2] CRAN (R 4.5.1)
# pillar         1.11.1   2025-09-17 [2] CRAN (R 4.5.0)
# pkgbuild       1.4.8    2025-05-26 [2] CRAN (R 4.5.0)
# pkgconfig      2.0.3    2019-09-22 [2] CRAN (R 4.5.0)
# plotly         4.11.0   2025-06-19 [2] CRAN (R 4.5.0)
# pracma         2.4.4    2023-11-10 [2] CRAN (R 4.5.0)
# processx       3.8.6    2025-02-21 [2] CRAN (R 4.5.0)
# ps             1.9.1    2025-04-12 [2] CRAN (R 4.5.0)
# purrr          1.1.0    2025-07-10 [2] CRAN (R 4.5.0)
# QuickJSR       1.8.1    2025-09-20 [2] CRAN (R 4.5.0)
# R6             2.6.1    2025-02-15 [2] CRAN (R 4.5.0)
# ranger       * 0.17.0   2024-11-08 [2] CRAN (R 4.5.0)
# RColorBrewer   1.1-3    2022-04-03 [2] CRAN (R 4.5.0)
# Rcpp           1.1.2    2026-07-05 [2] CRAN (R 4.5.2)
# RcppParallel   5.1.11-1 2025-08-27 [2] CRAN (R 4.5.0)
# rlang          1.3.0    2026-07-05 [1] CRAN (R 4.5.2)
# rstan        * 2.32.7   2025-03-10 [2] CRAN (R 4.5.0)
# rstudioapi     0.17.1   2024-10-22 [2] CRAN (R 4.5.0)
# S7             0.2.0    2024-11-07 [2] CRAN (R 4.5.0)
# scales         1.4.0    2025-04-24 [2] CRAN (R 4.5.0)
# segmented      2.1-4    2025-02-28 [2] CRAN (R 4.5.0)
# sessioninfo  * 1.2.4    2026-06-04 [2] CRAN (R 4.5.2)
# StanHeaders  * 2.32.10  2024-07-15 [2] CRAN (R 4.5.0)
# survival       3.8-3    2024-12-17 [2] CRAN (R 4.5.1)
# tibble         3.3.0    2025-06-08 [2] CRAN (R 4.5.0)
# tidyr          1.3.2    2025-12-19 [1] CRAN (R 4.5.2)
# tidyselect     1.2.1    2024-03-11 [2] CRAN (R 4.5.0)
# vctrs          0.7.3    2026-04-11 [1] CRAN (R 4.5.2)
# viridisLite    0.4.2    2023-05-02 [2] CRAN (R 4.5.0)
# 
# * ── Packages attached to the search path.
# 
# ──────────────────────────────────────────────────────────────────────────────────────────────────

