#fix the problem with nmax and ntot!!



gamma_posterior_s <- function(rcum, nmax,ncum, plo, phi){#the assumption is here that the r and n are vectors that are 1 by k
  #calculate the probability of p >= phi
  #if this probability is greater than 90, then it will stop the stratum
  #also I will consider that nmax is a vector each representing the total number of patients in each strata
  alpha = 1+plo*(nmax - ncum) + rcum
  beta = 1+(1-plo)*(nmax - ncum) + (ncum - rcum)
  prob90 = 1 - pbeta(plo,alpha,beta)
  prob90
}

gamma_posterior_f <- function(rcum, nmax,ncum, plo, phi){#the assumption is here that the r and n are vectors that are 1 by k
  #calculate the probability of p >= phi
  #if this probability is greater than 90, then it will stop the stratum
  #also I will consider that nmax is a vector each representing the total number of patients in each strata
  alpha = 1+plo*(nmax - ncum) + rcum
  beta = 1+(1-plo)*(nmax - ncum) + (ncum - rcum)
  prob90 = 1 - pbeta(phi,alpha,beta)
  prob90
}


#producing table 2
find_postk <- function(lambda, gamma, r, n, plo, phi){#the assumption is here that the r and n are vectors that are 1 by k
  ## P0
  P0.num <- prod((1-gamma)*dbinom(r, n, plo)) #if the probability is low, then the drug is not active and thats why we have (1 - gamma)
  P0.deno <- prod(gamma*dbinom(r, n, phi)) # this denotes the probability that all the strata are active
  P0 <- 1/(1 + (P0.num/P0.deno))#The probability that all the strata are active/ (all strata active + all strata inactive)
  # the output in this part is scalar
  
  
  ## Pk_ind
  Pk.num <- gamma*dbinom(r, n, phi)
  Pk.deno <- gamma*dbinom(r, n, phi) + (1-gamma)*dbinom(r, n, plo) # I think there should be more terms here since there are more combination than just all active and all inactive
  Pk <- Pk.num/Pk.deno
  # the output for this part is a vector
  # PK denotes the probability of each strata to be active/ that strata being active + inactive
  
  
  pi1.num <- (1-lambda)*prod(gamma*dbinom(r, n, phi)  + (1-gamma)*dbinom(r, n, plo))
  # probability that they are not correlated and all active + all stratum not active
  
  pi1.deno <- lambda*(gamma*prod(dbinom(r, n, phi)) + (1-gamma)*prod(dbinom(r, n, plo)))
  # probability that all the active strata are correlated + all stratum not correlated
  pi1 <- 1/(1+(pi1.num/pi1.deno))
  
  ## Finally, post prob of activity in each strata
  postk <- P0*pi1 + Pk*(1 - pi1)
  postk
}


samplesize <- function(lambda, plo, phi, kk, nrep, ntot, nblock, prev=rep(1,kk), delta) {
  errate <- matrix(0,nrow=kk+1,ncol=7)
  
  for (npos in 0:kk) {  ### for each number of active strata: 0, 1, 2, ... or all kk active
    truepos <- falsepos <- falseneg <- trueneg <- 0
    ess <- 0	### expected sample size
    fpAtAllNeg <- 0	### To calculate P[no FPs | all strata -ve]
    expDiscovery <- 0	### To calculate expected no. of discoveries
    indeter <- 0  ### To calculate expected no. of indeterminate strata
    #print(npos)     
    for (irep in seq(nrep)) {	### simulate for number of 'nrep' reps
      pval <- plo + 0*seq(kk)	### all inactive strata
      if (npos > 0) {
        ind <- seq(npos)
        pval[ind]<- pval[ind]+(phi-plo)	### 1:npos active strata
      }
      kknow <-  kk
      activevec <- activevecnew <- 1+0*seq(kk)  ### All strata open initially
      finalprob <- rep(NA,kk)  ## Post prob for all strata initialized to missing 
      finalprob_0 <- rep(NA,kk)
      ncum <- rcum <-  0*seq(kk)	### evaluables and responders initialized to zero
      prevnew <- prev
      for (npat in seq(nblock,ntot,nblock)) {	### each interim analysis after 5 evaluable subjects
        n <- rmultinom(1, nblock, prevnew)      ### simulate number of evaluables in each strata    
        ncum <- ncum + n 
        #we have total number of 5 patients, however, we do not know how many patients exist in each strata, that is why we need n
        r <- rbinom(kk, n, pval) 	### simulate number of responses in each strata (shd it be kknow?) (kk also ok..)
        r[activevec==0] <- 0
        rcum <- rcum + r 
        gamma = gamma_posterior_f(rcum = r, nmax = nmax,ncum = n, plo, phi)
        gamma_0 = gamma_posterior_s(rcum = r, nmax = nmax,ncum = n, plo, phi)
        val <- find_postk(lambda, gamma, rcum, ncum, plo, phi)
        val_0 <- find_postk(lambda, gamma_0, rcum, ncum, plo, phi)
        activevecnew <- activevec * (val < delta) * (val_0 > 1-delta)	### strata getting closed (> d or < 1-d) will become 0
        ind <- (activevec == 1 & activevecnew == 0)	### strata getting closed in this iteration
        finalprob[ind] <- val[ind]
        finalprob_0[ind] <- val_0[ind]
        #print(finalprob)
        kknow <- sum(activevecnew)	### current number of active strata
        activevec <- activevecnew 	### new activevec
        prevnew[activevec==0] <- 0
        if (kknow == 0) break
      }                               
      if (npos > 0) {
        truepos <- truepos + sum(finalprob[1:npos] > delta, na.rm=TRUE)
        falseneg <- falseneg + sum(finalprob[1:npos] < 1-delta, na.rm=TRUE)
      }
      if (npos < kk) {
        falsepos <- falsepos + sum(finalprob[(npos+1):kk] > delta, na.rm=TRUE)
        trueneg <- trueneg + sum(finalprob[(npos+1):kk] < 1-delta, na.rm=TRUE)
      }
      ess <- ess + sum(ncum) ### cexpected sample size
      indeter <- indeter + sum(is.na(finalprob))   ## the posterior prob for indeterminate strata will remain NA
      if (npos == 0) {	### To calculate P[no FPs | all strata -ve]
        if (sum(finalprob > delta, na.rm=TRUE) > 0)
          fpAtAllNeg <- fpAtAllNeg+1
      }
    }	### nrep simulations
    
    if (npos == 0) {probNoFPallNeg <- (1-fpAtAllNeg/nrep)}	### P[no FPs | all strata -ve]
    expDiscovery <- (truepos+falsepos)/nrep
    truepos <- truepos/nrep
    falsepos <- falsepos/nrep
    falseneg <- falseneg/nrep
    trueneg <- trueneg/nrep
    ess <- ess/nrep
    indeter <- indeter/nrep
    
    if(npos > 0){truepos <- truepos/npos; falseneg <- falseneg/npos}
    if(npos < kk){falsepos <- falsepos/(kk-npos); trueneg <- trueneg/(kk-npos)}
    
    errate[npos+1,1] <- truepos
    errate[npos+1,2] <- falsepos
    errate[npos+1,3] <- falseneg
    errate[npos+1,4] <- trueneg
    errate[npos+1,5] <- ess
    errate[npos+1,6] <- expDiscovery
    errate[npos+1,7] <- indeter
  }   ### over for nos. of active strata = 0, 1, 2,...kk
  #print(errate)
  ### Multiply errate with prior prob of active strata being 0, 1, 2,...kk
  
  valpos <- 0:kk
  valneg <- kk - valpos
  
  falseposav <- errate[,2]*valneg
  trueposav <-  errate[,1]*valpos
  falsenegav <-  errate[,3]*valpos
  truenegav <-   errate[,4]*valneg
  essav <- errate[,5]
  
  cat(trueposav,falsenegav,falseposav,truenegav,essav,probNoFPallNeg,"\n")
  list(essav=essav, probNoFPallNeg=probNoFPallNeg,
       trueposav=trueposav,falsenegav=falsenegav,falseposav=falseposav,truenegav=truenegav)
}

samplesize(plo = 0.05,phi = 0.25,delta = 0.8,kk = 3,nrep = 1000,lambda = 0.55,nblock = 5,ntot = 50)
