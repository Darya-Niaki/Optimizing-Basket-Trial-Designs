#fix the problem with nmax and ntot!!
rm(list=ls())
library(writexl)

gamma_posterior_s <- function(rcum, nmax,ncum, plo, phi){#the assumption is here that the r and n are vectors that are 1 by k
  #calculate the probability of p >= phi
  #if this probability is greater than 90, then it will stop the stratum
  #also I will consider that nmax is a vector each representing the total number of patients in each strata
  alpha = 1 + rcum
  beta = 1+ncum - rcum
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
    
    ncum_print = rcum_print =posterior_print1=posterior_print2=truepos_print = as.character()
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
      nmax = ntot*100
      for (npat in 1:nmax) {	### each interim analysis after 5 evaluable subjects
        n <- rmultinom(1, nblock, prevnew)      ### simulate number of evaluables in each strata    
        ncum <- ncum + n 
        #we have total number of 5 patients, however, we do not know how many patients exist in each strata, that is why we need n
        r <- rbinom(kk, n, pval) 	### simulate number of responses in each strata (shd it be kknow?) (kk also ok..)
        r[activevec==0] <- 0
        rcum <- rcum + r 
        gamma = gamma_posterior_f(rcum, nmax = ntot,ncum, plo, phi)
        gamma_0 = gamma_posterior_s(rcum, nmax = ntot,ncum, plo, phi)
        val <- find_postk(lambda, gamma, rcum, ncum, plo, phi)
        val_0 <- find_postk(lambda, gamma_0, rcum, ncum, plo, phi)
        activevecnew <- activevec * (ncum < ntot)* (val < delta) * (val_0 > 1-delta)	### strata getting closed (> d or < 1-d) will become 0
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
    
    data = data.frame(ncum_print, rcum_print, posterior_print1,posterior_print2,truepos_print)
    filename = paste0("scenario", npos,"_",nrep,"_simulation_10082024.xlsx")
    
    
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
  sensitivity <- trueposav/(trueposav +falsenegav )
  specificity <- truenegav/(truenegav +falseposav )
  essav <- errate[,5]
  cat("sensitivity", trueposav/(trueposav +falsenegav ),"\n")
  cat("specificity",truenegav/(truenegav +falseposav ) ,"\n")
  data = data.frame(trueposav,falsenegav,falseposav,truenegav,essav,sensitivity,specificity)
  #write_xlsx(data,"s7_non_informative_10000.xlsx")
  
  cat(trueposav,falsenegav,falseposav,truenegav,essav,probNoFPallNeg,"\n")
  ls = list(essav=essav,
       trueposav=trueposav,falsenegav=falsenegav,
       falseposav=falseposav,truenegav=truenegav
       # ,sensitivity = sensitivity,
       # specificity = specificity,
       # probNoFPallNeg=probNoFPallNeg)
  )
  df = do.call(cbind,ls)
  df <- data.frame(
    method = "DIP",
    active_strata = 0:(nrow(df) - 1),
    total_sample_size = ntot,
    df
  )
       
  return(df)
}

# Variables to change for each simulation

plo = 0.05
phi = 0.25
delta = 0.8
kk = 4
nrep = 5000
lambda = 0.25
nblock = 5
ntot = c(15,20,25) #total number of patients in a strata
path = "C:/Users/shokouhinid/Sabo_thesis/5000_Simulations_results/" #where to save the results
path2 = "C:/Users/shokouhinid/Sabo_thesis/timing/"

for (s in ntot){
  results = samplesize(plo = plo,phi = phi,delta = delta,kk = kk,nrep = nrep,lambda = lambda,nblock = nblock,ntot = s)
  file_name = paste0(path,"plo_",as.character(plo),"_ntot_",s,".csv")
  write.csv(results,file = file_name)
}

rm(plo,phi)

#--------------------------------------
# Building up a grid to create all the simulations scenarios
sim_grid = expand.grid(
  plo = c(0.05,0.2),
  delta = c(0.8,0.85,0.9,0.95),
  kk = c(3,4),
  ntot = c(15,20,25),
  lambda = c(0.1,0.6,0.8)
)
path = "C:/Users/shokouhinid/Sabo_thesis/5000_Simulations_results/" #where to save the results
path2 = "C:/Users/shokouhinid/Sabo_thesis/timing/"

for (i in 1:nrow(sim_grid)){
  begin <- Sys.time()
  plo = sim_grid$plo[i]
  phi = plo + 0.2
  delta = sim_grid$delta[i]
  kk = sim_grid$kk[i]
  nrep = 5000
  lambda = round(1/kk,2) #change this to the 1/strata as well
  nblock = 5
  ntot = sim_grid$ntot[i]
  results = samplesize(plo = plo,phi = phi,delta = delta,kk = kk,nrep = nrep,lambda = lambda,nblock = nblock,ntot = ntot)
  end <- Sys.time()
  time_spent<- end - begin
  file_name = paste0(path,"Adip","_s",as.character(kk),"_plo",as.character(plo),"_d",delta,"_l",lambda,"_nt_",ntot,".csv")
  write.csv(results,file = file_name,row.names = F)
  write.csv(time_spent, file = paste0(path2,"Adip","_s",as.character(kk),"_plo",as.character(plo),"_d",delta,"_l",lambda,"_nt_",ntot,".csv"), row.names = F)
}








