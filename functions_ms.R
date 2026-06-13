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
        #' FKCH: Now vectorized over indAvail...I think this still works?! 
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
        #' FKCH: Now vectorized over indAvail...I think this still works?!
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
        # for(i in indAvail[[j]]){
        #   for(h in 1:H[j]){
        #     sigsq.q.lambda.Arg <- sigsq.q.lambda.Arg + mu.q.a[i,j,h]*mu.q.etasq[i]*mu.q.recip.psisq[j,h]
        #     mu.q.lambda.Arg <- mu.q.lambda.Arg + mu.q.a[i,j,h]*mu.q.eta[i]*mu.q.recip.psisq[j,h]*(y[i,j]- mu.q.mu[j,h])
        #   }
        # }
        # Updates for lambda:
        sigsq.q.lambda[j] <- 1/sigsq.q.lambda.Arg
        mu.q.lambda[j] <- max(0,sigsq.q.lambda[j]*mu.q.lambda.Arg)
        mu.q.lambdasq[j] <- sigsq.q.lambda[j] + (mu.q.lambda[j])^2
      }
      
      for (h in 1:H[j]){
        # compute sum for mu
        sigsq.q.mu[j,h] = 1/( sum(mu.q.a[indAvail[[j]],j,h])*mu.q.recip.psisq[j,h] + 1/sigsq.mu)
        muMuArg = mu.mu[j,h]/sigsq.mu + sum(mu.q.a[indAvail[[j]],j,h]*mu.q.recip.psisq[j,h]*(y[indAvail[[j]],j]- mu.q.lambda[j]*mu.q.eta[indAvail[[j]]]),na.rm = TRUE)
        
        # for(i in indAvail[[j]]){
        #   muMuArg = muMuArg + mu.q.a[i,j,h]*mu.q.recip.psisq[j,h]*(y[i,j]- mu.q.lambda[j]*mu.q.eta[i])
        # }
        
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
        # for(i in indAvail[[j]]){
        #   beta.q.psisq[j,h] =(beta.q.psisq[j,h]
        #                       + 0.5*mu.q.a[i,j,h]*(ysq[i,j] + mu.q.musq[j,h] 
        #                                            + mu.q.lambdasq[j]*mu.q.etasq[i]
        #                                            - 2*y[i,j]*mu.q.mu[j,h] - 2*y[i,j]*mu.q.lambda[j]*mu.q.eta[i]
        #                                            + 2*mu.q.mu[j,h]*mu.q.lambda[j]*mu.q.eta[i])   )
        # }
        
        mu.q.log.psisq[j,h] <- log(beta.q.psisq[j,h]) - digamma(alpha.q.psisq[j,h])
        mu.q.recip.psisq[j,h] <- alpha.q.psisq[j,h]/beta.q.psisq[j,h]
      } # end loop H
      # now update w
      if(H[j]>1){
        alpha.q.w[j,1:H[j]] <- colSums(mu.q.a[indAvail[[j]],j,1:H[j]]) + alpha.w
        # for(h in 1:H[j]){
        #   alpha.q.w[j,h] <- sum(mu.q.a[indAvail[[j]],j,h]) + alpha.w
        # }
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
      # # FKCH: This vectorization over outAvail[[i]] should work because the elements of mu.q.a that correspond to mixture components which do not actually are initialized and always stay at zero
      sigsq.q.eta.inv <- mu.q.recip.sigsq + sum(mu.q.a[i,outAvail[[i]],]*mu.q.lambdasq[outAvail[[i]]]*mu.q.recip.psisq[outAvail[[i]],] ) 
      tmp_quant <- mu.q.a[i,outAvail[[i]],]*mu.q.lambda[outAvail[[i]]]*mu.q.recip.psisq[outAvail[[i]],]*(y[i,outAvail[[i]]]- mu.q.mu[outAvail[[i]],])
      mu.q.eta.Arg[i] <- mu.q.eta.Arg[i] + sum(tmp_quant[is.finite(tmp_quant)])
      rm(tmp_quant)
      # sigsq.q.eta.inv <- mu.q.recip.sigsq
      # for(j in outAvail[[i]]) {
      #     sigsq.q.eta.inv <- sigsq.q.eta.inv + sum(mu.q.a[i,j,1:H[j]]*mu.q.lambdasq[j]*mu.q.recip.psisq[j,1:H[j]] )
      #     mu.q.eta.Arg[i] <- mu.q.eta.Arg[i] + sum(mu.q.a[i,j,1:H[j]]*mu.q.lambda[j]*mu.q.recip.psisq[j,1:H[j]]*(y[i,j]- mu.q.mu[j,1:H[j]]) )
      # }
      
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
    
    #' FKCH: Faster evaluation of GVMP by constructing quantities that are independent of i outside of the function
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
  #KD's note: result seems to be sensitive to H
  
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
    # muEst <- psi2Est <- rep(NA,sum(H))
    # pos = 1
    # for(j in 1:M){
    #   tmpMu <- mu.q.mu[j,1:H[j]]
    #   muEst[pos:(pos +H[j]-1)] <- tmpMu
    #   # ordermu <- order(tmpMu)
    #   # muEst[pos:(pos +H[j]-1)] <- tmpMu[ordermu]
    #   tmpPsi2 <- beta.q.psisq[j,1:H[j]]/(alpha.q.psisq[j,1:H[j]]-1)
    #   psi2Est[pos:(pos +H[j]-1)]  <- tmpPsi2
    #   # psi2Est[pos:(pos +H[j]-1)]  <- tmpPsi2[ordermu]
    #   pos = pos+H[j]
    # }
    
    # order is lambda, beta, mu, psi, sigma
    meanVec <- c(lambdaEst,betaEst,muEst,psi2Est,sigma2Est)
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
  
  #array(0,dim = c(p,K))
  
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
    #parVecHat <- c(mu.q.lambda,mu.q.eta,vec(mu.q.recip.psisq),mu.q.beta,vec(Sigma.q.beta))
    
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
