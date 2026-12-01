# Functions needed to implement SEMMIX 
# and the mixture of latent variables model
GVMP_v2 <- function(tmpMat, solvevecinvv2_v1, Q, r, s)
{
  
  # Compute and return required quantity:
  sumTerm <- sum(diag(Q%*%tmpMat)) + sum(r*solvevecinvv2_v1) + s
  
  return(-0.5*sumTerm)
}
#--------------------#
GVMP <- function(v,Q,r,s)
{
  # Set up is.wholenumber():
  
  is.wholenumber <- function(x,tol=sqrt(.Machine$double.eps))
    return(abs(x-round(x))<tol)
  
  # Check that v has valid length:
  
  dmn <- (sqrt(4*length(v) + 1) - 1)/2
  if(!is.wholenumber(dmn)) stop("Length of v not valid.")
  
  # Break up v into v1 and v2:
  
  v1 <- v[1:dmn]   ;   v2 <- v[-(1:dmn)]
  
  # Compute and return required quantity:
  
  vecinvv2 <- invvec(v2)
  tmpMat <- 0.25*solve(vecinvv2,(t(solve(vecinvv2,tcrossprod(v1)))-2*diag(dmn)))
  sumTerm <- sum(diag(Q%*%tmpMat)) + sum(r*solve(vecinvv2,v1)) + s
  
  return(-0.5*sumTerm)
}

#--------------------------------#
MFVBforMixtureOutcomes <- function(y,N,M,H,X,p,
                                   mu.lambda = 0, sigsq.lambda = 1, 
                                   alpha.psisq = 1, beta.psisq = 1,
                                   alpha.sigsq = 1, beta.sigsq = 1, 
                                   mu.beta = 0, Sigma.beta = 100,
                                   alpha.w = 10, mu.mu = 0, sigsq.mu = 100, 
                                   indAvail, outAvail, wMat,
                                   tolVal = 1e-2, maxIter = 1000,
                                   convChk = TRUE, getParOnly = FALSE) {
  ysq = y^2
  myouter <- function(x){
    return(outer(x,x))
  }
  XXt <- apply(X,1,myouter,simplify = TRUE)
  XXt <- rowSums(XXt)
  XXt <- matrix(XXt,p,p)
  
  
  Hmax <- max(H)
  if(p==1){
    Sigma.beta.inv <-1/Sigma.beta
  }else{
    Sigma.beta.inv <- solve(Sigma.beta)
  }
  # initialize
  mu.q.log.psisq <- array(0,c(M,Hmax))
  mu.q.recip.psisq <- array(1,c(M,Hmax))
  mu.q.lambdasq <- sigsq.q.lambda <- rep(1,M) # first lambda fixed to 1
  sigsq.q.lambda[1] <- 0 #
  mu.q.lambda <- rnorm(M,1,0.5); mu.q.lambda[1] = 1;
  mu.q.eta <- (X%*%mu.beta) [,1]#
  mu.q.etasq <- mu.q.eta^2 
  mu.q.recip.sigsq <- 100 
  alpha.q.psisq <- beta.q.psisq <- array(NA,c(M,Hmax))
  sigsq.q.eta <- rep(NA,N)
  mu.q.beta <- rep(0,p)
  mu.q.mu <-  mu.q.musq <- array(NA,c(M,Hmax))
  for(j in 1:M){
    mu.q.mu[j,1:H[j]] <-  0
    mu.q.musq[j,1:H[j]] <-  0
  }
  sigsq.q.mu <- array(NA,c(M,Hmax))
  mu.q.log.w <- array(NA, dim = c(M,Hmax)) 
  # initialize 
  for(j in 1:M){
    mu.q.log.w[j,1:H[j]] <- log(wMat[j,1:H[j]])
  }
  alpha.q.w <- array(NA,dim = c(M,Hmax))
  # Set MFVB fixed parameters:
  
  alpha.q.sigsq <- 0.5*(N + 2*alpha.sigsq)
  sigmasqStar <- 1 
  # Initialize other useful quantities:
  
  mu.q.a <- array(0, dim = c(N,M,Hmax))
  
  #-----------_#
  # run MFVB
  
  converged <- FALSE  
  itNum <- 0
  MFVBstartTime <- Sys.time()
  while (!converged)
  {
    itNum <- itNum + 1 
    
    # Do the updates for the a auxiliary variables:
    for(j in 1:M)
    {
      tauMat <- matrix(NA,N,H[j])
      for(h in 1:H[j])
      {
         
        tauMat[indAvail[[j]],h] <- (mu.q.log.w[j,h] - 0.5*mu.q.log.psisq[j,h] - 0.5*log(2*pi)
                                    - 0.5*mu.q.recip.psisq[j,h]*(ysq[indAvail[[j]],j] + mu.q.musq[j,h] 
                                                                 + mu.q.lambdasq[j]*mu.q.etasq[indAvail[[j]]] - 2*y[indAvail[[j]],j]*mu.q.mu[j,h]
                                                                 - 2*y[indAvail[[j]],j]*mu.q.lambda[j]*mu.q.eta[indAvail[[j]]] 
                                                                 + 2*mu.q.mu[j,h]*mu.q.lambda[j]*mu.q.eta[indAvail[[j]]]) )
      }
      
      # https://gregorygundersen.com/blog/2020/02/09/log-sum-exp/
      # attempt to solve the numerical issue
      rowmax <- apply(tauMat,1,max)
      tauMat <- tauMat - rowmax
      sumExpTau <- rowSums(exp(tauMat))
      for(h in 1:H[j]){ 
       
        mu.q.a[indAvail[[j]], j, h] <- exp(tauMat[indAvail[[j]], h]) / sumExpTau[indAvail[[j]]]
      }
      
      # Updates for lambda and psi:
      sigsq.q.lambda.Arg <- 1/sigsq.lambda
      mu.q.lambda.Arg <- mu.lambda/sigsq.lambda
      
      if(j>1)
      {
        for(h in 1:H[j]){
          sigsq.q.lambda.Arg <- sigsq.q.lambda.Arg + sum(mu.q.a[indAvail[[j]],j,h]*mu.q.etasq[indAvail[[j]]]*mu.q.recip.psisq[j,h],na.rm = TRUE)
          mu.q.lambda.Arg <- mu.q.lambda.Arg + sum(mu.q.a[indAvail[[j]],j,h]*mu.q.eta[indAvail[[j]]]*mu.q.recip.psisq[j,h]*(y[indAvail[[j]],j]- mu.q.mu[j,h]),na.rm = TRUE)
        }

        # Updates for lambda:
        sigsq.q.lambda[j] <- 1/sigsq.q.lambda.Arg
        mu.q.lambda[j] <- max(0,sigsq.q.lambda[j]*mu.q.lambda.Arg)
        mu.q.lambdasq[j] <- sigsq.q.lambda[j] + (mu.q.lambda[j])^2
      }
      
      for (h in 1:H[j]){
        # compute sum for mu
        sigsq.q.mu[j,h] = 1/( sum(mu.q.a[indAvail[[j]],j,h])*mu.q.recip.psisq[j,h] + 1/sigsq.mu)
        muMuArg = mu.mu[j,h]/sigsq.mu + sum(mu.q.a[indAvail[[j]],j,h]*mu.q.recip.psisq[j,h]*(y[indAvail[[j]],j]- mu.q.lambda[j]*mu.q.eta[indAvail[[j]]]),na.rm = TRUE)
        
        
        # update mu
        mu.q.mu[j,h] = sigsq.q.mu[j,h]*muMuArg
        mu.q.musq[j,h] = sigsq.q.mu[j,h]+ mu.q.mu[j,h]^2
        
        # # update psi
        alpha.q.psisq[j,h] <- 0.5*sum(mu.q.a[indAvail[[j]],j,h]) + alpha.psisq
        beta.q.psisq[j,h] <- beta.psisq + sum(0.5*mu.q.a[indAvail[[j]],j,h]*(ysq[indAvail[[j]],j] + mu.q.musq[j,h] 
                                                                             + mu.q.lambdasq[j]*mu.q.etasq[indAvail[[j]]]
                                                                             - 2*y[indAvail[[j]],j]*mu.q.mu[j,h] 
                                                                             - 2*y[indAvail[[j]],j]*mu.q.lambda[j]*mu.q.eta[indAvail[[j]]]
                                                                             + 2*mu.q.mu[j,h]*mu.q.lambda[j]*mu.q.eta[indAvail[[j]]]),na.rm =TRUE  )
 
        mu.q.log.psisq[j,h] <- log(beta.q.psisq[j,h]) - digamma(alpha.q.psisq[j,h])
        mu.q.recip.psisq[j,h] <- alpha.q.psisq[j,h]/beta.q.psisq[j,h]
      } # end loop H
      # now update w
      if(H[j]>1){
        alpha.q.w[j,1:H[j]] <- colSums(mu.q.a[indAvail[[j]],j,1:H[j]]) + alpha.w
        alpha.w.sum <- sum(alpha.q.w[j,1:H[j]])
        for(h in 1:H[j]){
          mu.q.log.w[j,h] <- digamma(alpha.q.w[j,h]) - digamma(alpha.w.sum)
        } 
      }
      
    } # end of j loop
    
    # Do the updates for eta:
    mu.q.eta.Arg <- mu.q.recip.sigsq * (X %*% mu.q.beta)
    for(i in 1:N)
    {
      sigsq.q.eta.inv <- mu.q.recip.sigsq + sum(mu.q.a[i,outAvail[[i]],]*mu.q.lambdasq[outAvail[[i]]]*mu.q.recip.psisq[outAvail[[i]],] ) 
      tmp_quant <- mu.q.a[i,outAvail[[i]],]*mu.q.lambda[outAvail[[i]]]*mu.q.recip.psisq[outAvail[[i]],]*(y[i,outAvail[[i]]]- mu.q.mu[outAvail[[i]],])
      mu.q.eta.Arg[i] <- mu.q.eta.Arg[i] + sum(tmp_quant[is.finite(tmp_quant)])
      rm(tmp_quant)
      
      
      sigsq.q.eta[i] <- 1/sigsq.q.eta.inv
      mu.q.eta[i] <- sigsq.q.eta[i]*mu.q.eta.Arg[i]
      mu.q.etasq[i] <- sigsq.q.eta[i] + mu.q.eta[i]^2
    }
    
    # Do the updates for beta:
    Sigma.q.beta <- solve(mu.q.recip.sigsq*XXt + Sigma.beta.inv)
    mu.q.beta <- tcrossprod(Sigma.q.beta, mu.q.recip.sigsq*colSums(mu.q.eta*X) + mu.beta%*%Sigma.beta.inv)
    Sigma.q.beta.inv <- solve(Sigma.q.beta)
    etaMuQbeta <- c(Sigma.q.beta.inv%*%mu.q.beta,-0.5*vec(Sigma.q.beta.inv))
    dmn <- (sqrt(4*length(etaMuQbeta) + 1) - 1)/2
    
    # Do the updates for sigma^2:
    Goutput <- 0
    v1 <- etaMuQbeta[1:dmn]
    v2 <- etaMuQbeta[-(1:dmn)]
    vecinvv2 <- invvec(v2)
    tmpMat <- 0.25 * solve(vecinvv2, (t(solve(vecinvv2,tcrossprod(v1))) - 2*diag(dmn)))
    solvevecinvv2_v1 <- solve(vecinvv2, v1)
    
    # Faster evaluation of GVMP by constructing quantities that are independent of i outside of the function
    for(i in 1:N) 
      Goutput <- Goutput - GVMP_v2(tmpMat = tmpMat,
                                   solvevecinvv2_v1 = solvevecinvv2_v1,
                                   Q = tcrossprod(X[i,]),
                                   r = mu.q.eta[i]*X[i,],
                                   s = mu.q.etasq[i])
    mu.q.recip.sigsq <- alpha.q.sigsq/(Goutput + beta.sigsq)
    rm(v1, v2, vecinvv2, tmpMat, solvevecinvv2_v1)
    
    # Check for convergence:
    parVecHat <- c(mu.q.lambda,mu.q.eta,vec(mu.q.recip.psisq),mu.q.beta,vec(Sigma.q.beta))
    
    if (itNum>1)
    {
      relErrTemp <- abs((parVecHat - parVecHatPrev)/parVecHatPrev)
      relErrTemp[is.nan(relErrTemp)] <- 0
      relErr <- max(relErrTemp)
      if(convChk == TRUE) 
        cat("Iteration number:",itNum,";","MFVB relative error:",signif(relErr,5),"\n")
      if (relErr<tolVal)
        converged <- TRUE
    }
    if (itNum>=maxIter)
    {
      converged <- TRUE
      warning("Maximum number of MFVB iterations exceeded.\n")
    }
    
    parVecHatPrev <- parVecHat
  }
  
  MFVBendTime <- Sys.time()
  MFVBtime <- MFVBendTime - MFVBstartTime
  print(paste('Algorithm converged after',itNum,'iterations'))
  
  # check and swap order of component if needed
  for(j in 1:M){
    if(H[j]>1){
      ordermu <- order(mu.q.mu[j,])
      mu.q.mu[j,] <- mu.q.mu[j,ordermu]
      alpha.q.psisq[j,] <- alpha.q.psisq[j,ordermu]
      beta.q.psisq[j,] <- beta.q.psisq[j,ordermu]
      mu.q.recip.psisq[j,] <- mu.q.recip.psisq[j,ordermu]
      alpha.q.w[j,] <- alpha.q.w[j,ordermu]
      mu.q.log.w[j,] <- mu.q.log.w[j,ordermu]
      mu.q.a[,j,]<- mu.q.a[,j,ordermu]
    }
  }
  
  # Save results:
  beta.q.psisq <- array(NA,dim = c(M,Hmax))
  for(j in 1:M){
    beta.q.psisq[j,1:H[j]] <- alpha.q.psisq[j,1:H[j]]/mu.q.recip.psisq[j,1:H[j]]
  }
  
  if(getParOnly){
    lambdaEst <- mu.q.lambda
    betaEst <- mu.q.beta
    sigma2Est <- (alpha.q.sigsq/mu.q.recip.sigsq)/(alpha.q.sigsq-1)
    
    #vectorise
    muEst <- na.omit(c(t(mu.q.mu)))
    psi2Est <- na.omit(c(t(beta.q.psisq/(alpha.q.psisq-1) ) ) )
    
    # order is lambda, beta, mu, psi, sigma
    meanVec <- c(lambdaEst,betaEst,muEst,psi2Est,sigma2Est)
    
    tmp_llh <- array(NA,N)
    psiEst<- sqrt(beta.q.psisq/(alpha.q.psisq-1))
    wTemp<- matrix(NA,nrow = M, ncol = max(H))#array(NA,dim = c(M,max(H)))
    for(j in 1:M){
      if(H[j]>1){
        alpha.w.sum <- sum(alpha.q.w[j,1:H[j]])
        wTemp[j,1:H[j]] <- alpha.q.w[j,1:H[j]]/alpha.w.sum
      }else{
        wTemp[j,1] <- 1
      }
    }
    
    return(meanVec)
  }else{
    MFVBoutput <- list()
    MFVBoutput$"mu.q.beta.MFVB" <- mu.q.beta
    MFVBoutput$"Sigma.q.beta.MFVB" <- Sigma.q.beta
    MFVBoutput$"mu.q.eta.MFVB" <- mu.q.eta
    MFVBoutput$"sigsq.q.eta.MFVB" <- sigsq.q.eta
    MFVBoutput$"mu.q.lambda.MFVB" <- mu.q.lambda
    MFVBoutput$"sigsq.q.lambda.MFVB" <- sigsq.q.lambda
    MFVBoutput$"mu.q.log.psisq.MFVB" <- mu.q.log.psisq
    MFVBoutput$"mu.q.recip.psisq.MFVB" <- mu.q.recip.psisq
    MFVBoutput$"alpha.q.psisq.MFVB" <- alpha.q.psisq
    MFVBoutput$"beta.q.psisq.MFVB" <- beta.q.psisq
    MFVBoutput$"mu.q.recip.sigsq.MFVB" <- mu.q.recip.sigsq
    MFVBoutput$"alpha.q.sigsq.MFVB" <- alpha.q.sigsq
    MFVBoutput$"beta.q.sigsq.MFVB" <- alpha.q.sigsq/mu.q.recip.sigsq
    MFVBoutput$"mu.q.mu.MFVB" <- mu.q.mu
    MFVBoutput$"sigsq.q.mu.MFVB" <- sigsq.q.mu
    MFVBoutput$"mu.q.log.w.MFVB" <- mu.q.log.w
    MFVBoutput$"alpha.q.w.MFVB" <- alpha.q.w
    MFVBoutput$"runTime" <- difftime(MFVBendTime, MFVBstartTime, units="secs")
    MFVBoutput$"mu.q.a.MFVB" <- mu.q.a
    
    return(MFVBoutput)
  }
}



#------------------------------------------#

MFVBforMixtureLatent <- function(y,N,M,K,X,p,mu.lambda=0,sigsq.lambda=1,alpha.psisq = 1, beta.psisq = 1,
                                 alpha.sigsq = rep(1,K), beta.sigsq = rep(1,K), mu.beta = 0, Sigma.beta = 100,
                                 alpha.w, mu.nu = 0, sigsq.nu = 100, indAvail, outAvail,rannumseed = 12345,
                                 do_initial_fit=NULL,
                                 tolVal=1e-2,maxIter=1000,convChk=TRUE,getParOnly = FALSE,parOrd= 2){
  
  ##---------------------
  #' ## Initial set up
  ##---------------------
  set.seed(rannumseed)
  if(is.null(do_initial_fit)){
    do_initial_fit <- regmixEM(y[indAvail[[1]],1], x = X[indAvail[[1]],], k = K, maxit = 10000) # Fix a mixture to the first response and then use this as initial values to try and enforce constraints
    do_initial_fit <- lapply(1:ncol(y), function(k0) regmixEM(y[indAvail[[k0]],k0], x = X[indAvail[[k0]],], k = K, maxit = 10000, lambda = do_initial_fit$lambda))
  }
  
  myouter <- function(x){
    return(outer(x,x))
  }
  XXt <- apply(X,1,myouter,simplify = TRUE)
  ysq = y^2
  
  
  # initialize
  
  mu.q.eta <- rep(NA,N)
  Sigma.beta.inv <- solve(Sigma.beta)
  mu.q.eta <- rnorm(N)#rep(0,N)
  
  wstart <- rowMeans(sapply(do_initial_fit, function(x) x$lambda))
  mu.q.log.w <- log(wstart)
  alpha.q.w <- rep(NA, K)
  
  mu.q.beta <- do_initial_fit[[1]]$beta[-1,]
  Sigma.q.beta <- vector('list', K) # store all Sigma.q.beta in 1 list
  
  mu.q.nu <-  colMeans(sapply(do_initial_fit, function(x) x$beta[1,]))
  mu.q.nusq <- mu.q.nu^2
  sigsq.q.nu <- rep(NA, M)
  
  mu.q.lambda <- colMeans(sapply(do_initial_fit, function(x) x$beta[-1,]/do_initial_fit[[1]]$beta[-1,]))
  mu.q.lambdasq <- mu.q.lambda^2 
  sigsq.q.lambda <- rep(1,M); sigsq.q.lambda[1] <- 0
  sigsq.q.lambdasq <- sigsq.q.lambda^2
  
  if(length(indAvail[[1]]) < N){
    mu.q.a <- array(1/K,dim=c(N,K))
    
    mu.q.a[indAvail[[1]],] <- do_initial_fit[[1]]$posterior
    mu.q.recip.psisq<- rep(NA,M)
    for(j in 1:M){
      tmppsi <- y[,j] - mu.q.nu[j]
      - rowSums(mu.q.a[indAvail[[j]],] * X[indAvail[[j]],] %*% mu.q.beta) * mu.q.lambda[j]
      mu.q.recip.psisq[j] <- 1/var(tmppsi)
    }
  }else{
    mu.q.a <- do_initial_fit[[1]]$posterior
    mu.q.recip.psisq <- 1/apply(y - matrix(mu.q.nu, nrow = nrow(X), ncol = M, byrow = TRUE) 
                                - rowSums(mu.q.a * X %*% mu.q.beta) * matrix(mu.q.lambda, nrow = nrow(X), ncol = M, byrow = TRUE),
                                2, var) # Method of moments estimator
  }
  
  alpha.q.psisq <- rep(NA, M)
  for(j in 1:M){
    alpha.q.psisq[j] <- length(indAvail[[j]])/2 + alpha.psisq
  }
  mu.q.log.sigsq <- rep(NA, K)
  mu.q.recip.sigsq <- rep(1, K)
  alpha.q.sigsq <- rep(NA, K)
  beta.q.sigsq <- rep(NA, K)
  
  mu.q.etagivena <- as.matrix(X %*% mu.q.beta)
  sigsq.q.etagivena <- matrix(1, nrow = nrow(X), ncol = K)
  mu.q.eta <- rowSums(mu.q.a * mu.q.etagivena)
  mu.q.etasq <- rowSums(mu.q.a * (mu.q.etagivena^2 + sigsq.q.etagivena))
  sigsq.q.eta <- rep(NA,N)
  
  
  # Set MFVB fixed parameters
  
  # Initialize other useful quantities:
  tauMat <- array(NA,dim = c(N,K))
  etaMuQbeta <- array(NA,dim = c(p+p^2,K))
  Goutput<- array(NA, dim =c(N,K))
  # Perform MFVB iterations:
  
  converged <- FALSE  
  itNum <- 0
  MFVBstartTime <- Sys.time()
  while (!converged) {
    itNum <- itNum + 1 
    # update beta, sigsq and related quantities
    for(k in 1:K){
      aXXt <- sweep(XXt,2,mu.q.a[,k],FUN = "*")
      aXXt <- rowSums(aXXt)
      aXXt <- matrix(aXXt,p,p)
      Sigma.q.beta.inv <- mu.q.recip.sigsq[k]*aXXt + Sigma.beta.inv
      Sigma.q.beta[[k]] <- solve(Sigma.q.beta.inv )
      mu.q.beta[,k] <- Sigma.q.beta[[k]]%*%t(mu.q.recip.sigsq[k]*colSums(mu.q.a[,k]*mu.q.eta*X) + mu.beta%*%Sigma.beta.inv)
      etaMuQbeta[,k] <- c(Sigma.q.beta.inv%*%mu.q.beta[,k],-0.5*vec(Sigma.q.beta.inv))
      for(i in 1:N){
        Goutput[i,k] <- GVMP(etaMuQbeta[,k],X[i,]%*%t(X[i,]),mu.q.eta[i]*X[i,],(mu.q.etasq[i]))
      }
      alpha.q.sigsq[k] <- 0.5*sum(mu.q.a[,k]) + alpha.sigsq[k]
      beta.q.sigsq[k] <- -sum(mu.q.a[,k]*Goutput[,k]) + beta.sigsq[k]
      mu.q.log.sigsq[k] <- log(beta.q.sigsq[k]) - digamma(alpha.q.sigsq[k])
      mu.q.recip.sigsq[k] <- alpha.q.sigsq[k]/beta.q.sigsq[k]
      if(K>1){
        alpha.q.w[k] <- sum(mu.q.a[,k]) + alpha.w
      }
    } # end k loop
    
    # update w
    if(K>1){
      alpha.w.sum <- sum(alpha.q.w)
      for(k in 1:K){
        mu.q.log.w[k] <- digamma(alpha.q.w[k]) - digamma(alpha.w.sum)
      } 
    }
    
    # update a
    for(i in 1:N){
      for(k in 1:K){
        tauMat[i,k] <- (mu.q.log.w[k] - 0.5*mu.q.log.sigsq[k] - 0.5*log(2*pi)
                        + mu.q.recip.sigsq[k]*(Goutput[i,k]) )
      }
    }
    rowmax <- apply(tauMat,1,max)
    tauMat <- tauMat - rowmax
    sumExpTau <- rowSums(exp(tauMat))
    for (i in 1:N){
      mu.q.a[i,] <- exp(tauMat[i,])/sumExpTau[i]
    }
    
    # update eta
    for(i in 1:N){
      sigsq.q.eta.inv <- sum(mu.q.a[i,]*mu.q.recip.sigsq) + sum(mu.q.lambdasq[outAvail[[i]]]*mu.q.recip.psisq[outAvail[[i]]])
      mu.q.eta.Arg <- (sum(mu.q.a[i,]*mu.q.recip.sigsq*crossprod(X[i,],mu.q.beta)) 
                       + sum(mu.q.lambda[outAvail[[i]]]*mu.q.recip.psisq[outAvail[[i]]]*(y[i,outAvail[[i]]]- mu.q.nu[outAvail[[i]]])) )
      
      
      sigsq.q.eta[i] <- 1/sigsq.q.eta.inv
      mu.q.eta[i] <- sigsq.q.eta[i]*mu.q.eta.Arg
      mu.q.etasq[i] <- sigsq.q.eta[i] + mu.q.eta[i]^2
    }# end i loop
    
    # update lambda, nu, psi
    for(j in 1:M){
      # update lambda
      if(j>1)
      {
        sigsq.q.lambda.Arg <- 1/sigsq.lambda + sum(mu.q.etasq[indAvail[[j]]]*mu.q.recip.psisq[j])
        mu.q.lambda.Arg <- (mu.lambda/sigsq.lambda 
                            + sum(mu.q.eta[indAvail[[j]]]*mu.q.recip.psisq[j]*(y[indAvail[[j]],j]- mu.q.nu[j])) )
        
        # Updates for lambda:
        sigsq.q.lambda[j] <- 1/sigsq.q.lambda.Arg
        mu.q.lambda[j] <- max(0,sigsq.q.lambda[j]*mu.q.lambda.Arg)
        mu.q.lambdasq[j] <- sigsq.q.lambda[j] + (mu.q.lambda[j])^2
      } 
      # update for nu
      sigsq.q.nu[j] = 1/( mu.q.recip.psisq[j]*length(indAvail[[j]]) + 1/sigsq.nu[j])
      
      muNuArg = mu.nu[j]/sigsq.nu[j] + sum(mu.q.recip.psisq[j]*(y[indAvail[[j]],j]- mu.q.lambda[j]*mu.q.eta[indAvail[[j]]]))
      
      mu.q.nu[j] <- sigsq.q.nu[j]*muNuArg
      mu.q.nusq[j] <- sigsq.q.nu[j] + (mu.q.nu[j])^2
      
      # update for psisq
      betaPsiArg <- beta.psisq + 0.5*sum(ysq[indAvail[[j]],j] + mu.q.nusq[j] + mu.q.lambdasq[j]*mu.q.etasq[indAvail[[j]]]
                                         - 2*y[indAvail[[j]],j]*mu.q.nu[j]- 2*y[indAvail[[j]],j]*mu.q.lambda[j]*mu.q.eta[indAvail[[j]]]
                                         + 2*mu.q.nu[j]*mu.q.lambda[j]*mu.q.eta[indAvail[[j]]])
      
      mu.q.recip.psisq[j] <- alpha.q.psisq[j]/betaPsiArg
    } # end j loop
    
    # Check for convergence:
    parVecHat <- c(mu.q.lambda,mu.q.eta,vec(mu.q.recip.psisq),vec(mu.q.beta))
    
    if (itNum>1)
    {
      relErrTemp <- abs((parVecHat - parVecHatPrev)/parVecHatPrev)
      relErrTemp[is.nan(relErrTemp)] <- 0
      relErr <- max(relErrTemp)
      # print(colMeans(mu.q.a))
      if(convChk==TRUE) cat("Iteration number:",itNum,";","MFVB relative error:",signif(relErr,5),"\n")
      if (relErr<tolVal)
        converged <- TRUE
    }
    if (itNum>=maxIter)
    {
      converged <- TRUE
      warning("Maximum number of MFVB iterations exceeded.\n")
    }
    
    parVecHatPrev <- parVecHat
  }
  
  MFVBendTime <- Sys.time()
  MFVBtime <- MFVBendTime - MFVBstartTime
  print(paste('Algorithm converged after',itNum,'iterations'))
  
  beta.q.psisq <- alpha.q.psisq/mu.q.recip.psisq
  
  if(getParOnly){
    nuEst <- mu.q.nu
    nuSig <- sqrt(sigsq.q.nu)
    psi2Est<- beta.q.psisq/(alpha.q.psisq-1)
    sig2Est <- beta.q.sigsq/(alpha.q.sigsq-1)
    
    # parOrd is which parameter is used to order the columns of mu.q.beta
    o2 <- order(mu.q.beta[parOrd,])
    betaEstMat <- mu.q.beta[,o2]
    #order is lambda,beta,nu,psi,sig2
    meanVec <- c(mu.q.lambda,c(betaEstMat),nuEst,psi2Est,sig2Est[o2])
    
    return(meanVec)
    
  }else{
    MFVBoutput <- list()
    MFVBoutput$"mu.q.beta.MFVB" <- mu.q.beta
    MFVBoutput$"Sigma.q.beta.MFVB" <- Sigma.q.beta
    MFVBoutput$"mu.q.eta.MFVB" <- mu.q.eta
    MFVBoutput$"sigsq.q.eta.MFVB" <- sigsq.q.eta
    MFVBoutput$"mu.q.lambda.MFVB" <- mu.q.lambda
    MFVBoutput$"sigsq.q.lambda.MFVB" <- sigsq.q.lambda
    MFVBoutput$"mu.q.recip.psisq.MFVB" <- mu.q.recip.psisq
    MFVBoutput$"mu.q.recip.sigsq.MFVB" <- mu.q.recip.sigsq
    MFVBoutput$"alpha.q.psisq.MFVB" <- alpha.q.psisq
    MFVBoutput$"beta.q.psisq.MFVB" <- beta.q.psisq #MFVBoutput$"alpha.q.psisq.MFVB"/MFVBoutput$"mu.q.recip.psisq.MFVB"
    MFVBoutput$"alpha.q.sigsq.MFVB" <- alpha.q.sigsq
    MFVBoutput$"beta.q.sigsq.MFVB" <- beta.q.sigsq
    MFVBoutput$"mu.q.nu.MFVB" <- mu.q.nu
    MFVBoutput$"sigsq.q.nu.MFVB" <- sigsq.q.nu
    MFVBoutput$"mu.q.log.w.MFVB" <- mu.q.log.w
    MFVBoutput$"alpha.q.w.MFVB" <- alpha.q.w
    MFVBoutput$"mu.q.a.MFVB" <- mu.q.a
    MFVBoutput$"alpha.w" <- alpha.w
    MFVBoutput$"runTime" <- difftime(MFVBendTime, MFVBstartTime, units="secs")
    return(MFVBoutput)
  }
}

#------------------------------------#
# functions for CI and likelihood
constructCI <- function(MFVB_object,M,p, H = NULL, K = NULL,modelOption = 1,parOrd= 2){
  # default is model 1
  nLambda = M
  if(modelOption==1){
    
    mfvb_CI <- array(NA,dim = c(nLambda+p+sum(H)+sum(H)+1,3))
    wEst_temp <- array(0, dim = c(M,max(H)))
    if(sum(H==1)>0){
      wEst_temp[which(H==1),1] <- 1
    }
    
    # check and swap order of component if needed
    for(j in 1:M){
      if(H[j]>1){
        ordermu <- order(MFVB_object$mu.q.mu.MFVB[j,])
        MFVB_object$mu.q.mu.MFVB[j,] <- MFVB_object$mu.q.mu.MFVB[j,ordermu]
        MFVB_object$alpha.q.psisq.MFVB[j,] <- MFVB_object$alpha.q.psisq.MFVB[j,ordermu]
        MFVB_object$beta.q.psisq.MFVB[j,] <- MFVB_object$beta.q.psisq.MFVB[j,ordermu]
        wEst_temp[j,] <-  MFVB_object$alpha.q.w.MFVB[j,ordermu]/sum(MFVB_object$alpha.q.w.MFVB[j,])
        
      }
    }
    
    muEst <- as.vector(t(MFVB_object$mu.q.mu.MFVB))
    muEst <- muEst[!is.na(muEst)]
    muSig <- as.vector(t(sqrt(MFVB_object$sigsq.q.mu.MFVB)))
    muSig <- muSig[!is.na(muSig)]
    
    psi2Alpha <- as.vector(t(MFVB_object$alpha.q.psisq.MFVB))
    psi2Alpha <- psi2Alpha[!is.na(psi2Alpha)]
    psi2Beta <- as.vector(t(MFVB_object$beta.q.psisq.MFVB))
    psi2Beta <- psi2Beta[!is.na(psi2Beta)]
    psi2Est<- psi2Beta/(psi2Alpha-1)
    sig2Est <- MFVB_object$beta.q.sigsq.MFVB/(MFVB_object$alpha.q.sigsq.MFVB-1)
    mfvb_CI[,2] = c(MFVB_object$mu.q.lambda.MFVB,MFVB_object$mu.q.beta.MFVB,muEst,psi2Est,sig2Est)
    mfvb_CI[1:nLambda,1] = MFVB_object$mu.q.lambda.MFVB-qnorm(0.975)*sqrt(MFVB_object$sigsq.q.lambda.MFVB)
    mfvb_CI[1:nLambda,3] = MFVB_object$mu.q.lambda.MFVB+qnorm(0.975)*sqrt(MFVB_object$sigsq.q.lambda.MFVB)
    mfvb_CI[(nLambda+1):(nLambda+p),1] = MFVB_object$mu.q.beta.MFVB-qnorm(0.975)*sqrt(diag(MFVB_object$Sigma.q.beta.MFVB))
    mfvb_CI[(nLambda+1):(nLambda+p),3] = MFVB_object$mu.q.beta.MFVB+qnorm(0.975)*sqrt(diag(MFVB_object$Sigma.q.beta.MFVB))
    mfvb_CI[(nLambda+p+1):(nLambda+p+ sum(H)),1] = muEst-qnorm(0.975)*muSig
    mfvb_CI[(nLambda+p+1):(nLambda+p+ sum(H)),3] = muEst+qnorm(0.975)*muSig
    for(j in 1:sum(H)){
      mfvb_CI[(nLambda+p+ sum(H)+j),c(1,3)] <- qinvgamma(c(0.025,0.975),shape = psi2Alpha[j],rate = psi2Beta[j])
    }
    mfvb_CI[(nLambda+p+ sum(H)+ sum(H)+1),c(1,3)] <- qinvgamma(c(0.025,0.975),shape = MFVB_object$alpha.q.sigsq.MFVB,rate = MFVB_object$beta.q.sigsq.MFVB)
  }else{
    mfvb_CI <- array(NA,dim = c((K*p+K+M*3),3))
    nuEst <- MFVB_object$mu.q.nu.MFVB
    nuSig <- sqrt(MFVB_object$sigsq.q.nu.MFVB)
    psi2Est<- MFVB_object$beta.q.psisq.MFVB/(MFVB_object$alpha.q.psisq.MFVB-1)
    sig2Est <- MFVB_object$beta.q.sigsq.MFVB/(MFVB_object$alpha.q.sigsq.MFVB-1)
    
    # parOrd is which parameter is used to order the columns of mu.q.beta
    o2 <- order(MFVB_object$mu.q.beta.MFVB[parOrd,])
    betaEstMat <- MFVB_object$mu.q.beta.MFVB[,o2]
    
    mfvb_CI[,2] = c(MFVB_object$mu.q.lambda.MFVB,c(betaEstMat),nuEst,psi2Est,sig2Est[o2])
    mfvb_CI[1:nLambda,1] = MFVB_object$mu.q.lambda.MFVB-qnorm(0.975)*sqrt(MFVB_object$sigsq.q.lambda.MFVB)
    mfvb_CI[1:nLambda,3] = MFVB_object$mu.q.lambda.MFVB+qnorm(0.975)*sqrt(MFVB_object$sigsq.q.lambda.MFVB)
    
    # fill by component
    for(k in 1:K){
      mfvb_CI[(nLambda+1+(k-1)*p):(nLambda+p+(k-1)*p),1] = betaEstMat[,k]-qnorm(0.975)*sqrt(diag(MFVB_object$Sigma.q.beta.MFVB[[o2[k]]]))
      mfvb_CI[(nLambda+1+(k-1)*p):(nLambda+p+(k-1)*p),3] = betaEstMat[,k]+qnorm(0.975)*sqrt(diag(MFVB_object$Sigma.q.beta.MFVB[[o2[k]]]))
    }
    
    mfvb_CI[(nLambda+K*p+1):(nLambda+K*p+ M),1] = nuEst-qnorm(0.975)*nuSig
    mfvb_CI[(nLambda+K*p+1):(nLambda+K*p+ M),3] = nuEst+qnorm(0.975)*nuSig
    for(j in 1:M){
      mfvb_CI[(nLambda+K*p+ M+j),c(1,3)] <- qinvgamma(c(0.025,0.975),shape = MFVB_object$alpha.q.psisq.MFVB[j],rate = MFVB_object$beta.q.psisq.MFVB[j])
    }
    for(k in 1:K){
      mfvb_CI[(nLambda+K*p+ M+ M +k),c(1,3)] <- qinvgamma(c(0.025,0.975),shape = MFVB_object$alpha.q.sigsq.MFVB[o2[k]],rate = MFVB_object$beta.q.sigsq.MFVB[o2[k]])
    }
    wEst_temp <- MFVB_object$alpha.q.w.MFVB[o2]/sum(MFVB_object$alpha.q.w.MFVB)
  }
  return(list(CI = mfvb_CI, wEst = wEst_temp))
}

loglike.Model1 <- function(y,mu,lambda,eta,psi,H,w,indAvail){
  # this function take value of nu, lambda, eta, psi and y and compute the loglikelihood for a set of parameters
  # if(is.vector(y)){
  #   N =1; M = length(y)
  # }else{
  #   N = dim(y)[1]
  #   M = dim(y)[2]
  # }
  N = dim(y)[1]
  M = dim(y)[2]
  
  loglike = 0
  for(j in 1:M){
    if(H[j]==1){
      loglike = loglike + sum(dnorm(y[indAvail[[j]],j], mu[j,1] + lambda[j]*eta[indAvail[[j]]], psi[j,1], log = TRUE ))
    }else{
      wTemp <- w[j,1:H[j]]
      for(i in indAvail[[j]]){
        tmp = log(wTemp) + dnorm(y[i,j], mu[j,1:H[j]] + lambda[j]*eta[i],psi[j,1:H[j]], log = TRUE)
        loglike = loglike + logSumExp(tmp)
      }
    }
  }
  return(loglike)
}

loglike.Model2 <- function(y,nu,lambda,eta,psi,indAvail){
  # this function take value of nu, lambda, eta, psi and y and compute the loglikelihood for a set of parameters
  N = dim(y)[1]
  M = dim(y)[2]
  loglike = 0
  for(j in 1:M){
    loglike = loglike + sum(dnorm(y[indAvail[[j]],j], nu[j] + lambda[j]*eta[indAvail[[j]]], psi[j], log = TRUE ))
  }
  return(loglike)
}


#------------------------------------_#
# function to do bootstrap and obtain VDIC, VWAIC
getBootLLH_model1 <- function(MFVBObj,y,X,H,muMat,wMat,outAvailList,nBootstrap){
  N = nrow(y)
  M = ncol(y)
  outList <- foreach(
    b = 1:nBootstrap, .combine = 'rbind',.packages=c("ks","invgamma","MASS","dirmult",'matrixStats'),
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
      
      MFVBTemp <- MFVBforMixtureOutcomes(yboot,N,M,H,Xboot,p= 2,mu.lambda=mu.lambda,sigsq.lambda=sigsq.lambda,
                                         alpha.psisq = alpha.psisq, beta.psisq = beta.psisq, 
                                         alpha.sigsq = alpha.sigsq, beta.sigsq = beta.sigsq, 
                                         mu.beta = rep(0,2), Sigma.beta = diag(p)*10^2, 
                                         alpha.w = alpha.w,mu.mu = muMat, sigsq.mu = sigsq.mu, 
                                         indAvailBoot, outAvailBoot, wMat, tolVal=0.0001,maxIter=2000,
                                         convChk=FALSE,getParOnly = FALSE)
      
      lambdaEst <- MFVBTemp$mu.q.lambda.MFVB
      betaEst <- MFVBTemp$mu.q.beta.MFVB
      sigma2Est <- (MFVBTemp$alpha.q.sigsq.MFVB/MFVBTemp$mu.q.recip.sigsq.MFVB)/(MFVBTemp$alpha.q.sigsq.MFVB-1)
      
      #vectorise
      muEst <- na.omit(c(t(MFVBTemp$mu.q.mu.MFVB)))
      psi2Est <- na.omit(c(t(MFVBTemp$beta.q.psisq.MFVB/(MFVBTemp$alpha.q.psisq.MFVB-1)  ) ) )
      
      # order is lambda, beta, mu, psi, sigma
      meanVec <- c(lambdaEst,betaEst,muEst,psi2Est,sigma2Est)
      
      
      tmp_llh <- array(NA,N)
      psiEst<- sqrt(MFVBTemp$beta.q.psisq.MFVB/(MFVBTemp$alpha.q.psisq.MFVB-1))
      wTemp<- array(NA,dim = c(M,max(H)))
      for(j in 1:M){
        if(H[j]>1){
          alpha.w.sum <- sum(MFVBTemp$alpha.q.w.MFVB[j,1:H[j]])
          wTemp[j,1:H[j]] <- MFVBTemp$alpha.q.w.MFVB[j,1:H[j]]/alpha.w.sum
        }else{
          wTemp[j,1] <- 1
        }
      }
      # betaEst <- MFVBTemp$mu.q.beta.MFVB
      # sigma2Est <- (MFVBTemp$beta.q.sigsq.MFVB)/(MFVBTemp$alpha.q.sigsq.MFVB-1)
      
      
      for(i in 1:N){
        # generating eta from its approximated posterior
        refid <- which(newidx==i)
        
        if(length(refid)==0){
          etaTemp <- rnorm(1,mean = MFVBObj$mu.q.eta.MFVB[i],
                           sd = sqrt(MFVBObj$sigsq.q.eta.MFVB[i]) )
        }else{
          etaTemp <- mean(MFVBTemp$mu.q.eta.MFVB[refid])
        }
        # consider updating to using
        # PsiEst[outAvail[[i]], , drop = FALSE] - so it works well when length(outAvail[[i]])=1
        
        tmp_llh[i] <- loglike.Model1(matrix(y[i,outAvail[[i]]],nrow = 1),
                                     as.matrix(MFVBTemp$mu.q.mu.MFVB[outAvail[[i]],]),
                                     MFVBTemp$mu.q.lambda.MFVB[outAvail[[i]]],
                                     etaTemp,
                                     as.matrix(psiEst[outAvail[[i]],]),
                                     H[outAvail[[i]]],as.matrix(wTemp[outAvail[[i]],]),
                                     rep(1,length(outAvail[[i]])))
      }
      c(meanVec,tmp_llh)
    }
  return(outList)
}


VAIC_model2_Boot <- function(modelObj,y,K,llh_Boot, getWAIC = TRUE){
  N = dim(y)[1]
  M = dim(y)[2]
  R = dim(llh_Boot)[1]
  
  if(getWAIC){
    # logllh_var_M2 <- apply(tmp_llh,2,var)
    # pwaic_M2 <- sum(logllh_var_M2)
    # lppd_M2  <- -N*log(R) + sum(apply(tmp_llh,2,logSumExp))
    # waic_M2 <- -2*(lppd_M2-pwaic_M2) 
    lppd_M2  <- -N*log(R) + sum(apply(llh_Boot,2,logSumExp))
    waic_M2 <- 2*(lppd_M2 - 2*sum(apply(llh_Boot,2,mean)))#-2*(lppd_M2-pwaic_M2) 
  }
  
  
  #------------_#
  # compute p(y|\theta*)
  lambdaTemp <- modelObj$mu.q.lambda.MFVB
  nuTemp <- modelObj$mu.q.nu.MFVB
  psiTemp <- sqrt(modelObj$beta.q.psisq.MFVB/(modelObj$alpha.q.psisq.MFVB-1))
  
  wTemp <- modelObj$alpha.q.w.MFVB/sum(modelObj$alpha.q.w.MFVB)
  # betaTemp <- array(NA,dim = c(p,K))
  # sigmaVec <- rep(NA,K)
  
  etaTemp = modelObj$mu.q.eta.MFVB
  loglike_est_M2 <-loglike.Model2(y,nuTemp,lambdaTemp,etaTemp,psiTemp,indAvail)
  
  vaic <- 2*(loglike_est_M2-2*mean(rowSums(llh_Boot)))
  
  if(getWAIC){
    out <- list("WAIC" = waic_M2, "VAIC" = vaic)
  }else{
    out <- list("VAIC" = vaic)
  }
  return(out)
}

VAIC_model1_Boot <- function(modelObj,y,H, llh_Boot ,getWAIC = TRUE){
  N = dim(y)[1]
  M = dim(y)[2]
  
  R = dim(llh_Boot)[1]
  if(getWAIC){
    # logllh_var_M1 <- apply(tmp_llh,2,var)
    # pwaic_M1 <- sum(logllh_var_M1)
    # lppd_M1  <- -N*log(R) + sum(apply(tmp_llh,2,logSumExp))
    # waic_M1 <- -2*(lppd_M1-pwaic_M1) 
    lppd_M1  <- -N*log(R) + sum(apply(llh_Boot,2,logSumExp))
    waic_M1 <- 2*(lppd_M1 - 2*sum(apply(llh_Boot,2,mean)))#-2*(lppd_M1-pwaic_M1) 
  }
  
  #----------------------_#
  # compute p(y||theta*)
  
  lambdaTemp <-  modelObj$mu.q.lambda.MFVB
  psiTemp  = array(NA,dim = c(M,max(H)))
  wTemp<- array(NA,dim = c(M,max(H)))
  muTemp <- modelObj$mu.q.mu.MFVB
  for(j in 1:M){
    for(h in 1:H[j]){
      psiTemp[j,h] =  sqrt(modelObj$beta.q.psisq.MFVB[j,h]/(modelObj$alpha.q.psisq.MFVB[j,h]-1))
    }
    if(H[j]>1){
      alpha.w.sum <- sum(modelObj$alpha.q.w.MFVB[j,1:H[j]])
      wTemp[j,1:H[j]] <- modelObj$alpha.q.w.MFVB[j,1:H[j]]/alpha.w.sum
    }
  } # end j loop
  
  etaTemp = modelObj$mu.q.eta.MFVB
  loglike_est_M1 <- loglike.Model1(y,muTemp,lambdaTemp,etaTemp,psiTemp,H,wTemp,indAvail)
  
  vaic <- 2*(loglike_est_M1-2*mean(rowSums(llh_Boot)))
  
  if(getWAIC){
    out <- list("WAIC" = waic_M1, "VAIC" = vaic)
  }else{
    out <- list("VAIC" = vaic)
  }
  return(out)
}

