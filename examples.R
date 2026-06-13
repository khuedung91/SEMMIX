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
# library(rstan)
# library(coda)
# 
# library(doParallel)
# library(foreach)
# library(ranger)
# n.cores <- 6
# my.cluster <- makeCluster(
#   n.cores, 
#   type = "FORK"
# )
# 
# registerDoParallel(cl = my.cluster)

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

mu.lambda <- 1; sigsq.lambda <- 1
alpha.psisq <- 2.390625; beta.psisq <- 8.691406
alpha.sigsq <- 1; beta.sigsq <- 1
mu.beta <- rep(0,p); Sigma.beta <- diag(p)*10^2; Sigma.beta.inv <- solve(Sigma.beta)

# suggestion: use mclust to set mu.mu for each outcome- doesn't seems to help with this sample size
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
# mixture of gaussian for the latent variables - 2 components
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
# coefficients
MFVB_model1$mu.q.beta.MFVB
MFVB_noMix$mu.q.beta.MFVB
MFVB_model2$mu.q.beta.MFVB

#------------#
# mixing proportion
MFVB_model1$alpha.q.w.MFVB
MFVB_model2$alpha.q.w.MFVB/sum(MFVB_model2$alpha.q.w.MFVB)
