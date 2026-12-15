library('mvtnorm')
library('nleqslv')

#
# Main function
#
PostSelectionEstimation <- function(T,X,C,listFunctions,alphaSet,lvl,EB=TRUE,condLikEst = TRUE, boot = TRUE,iter.boot = 1000){
  
  g = listFunctions$g
  ginv = listFunctions$ginv
  gvar = listFunctions$gvar
  gp = listFunctions$ginvp
  
  L = length(alphaSet)
  XX = NULL
  keep = rep(FALSE,L)
  
  for (j in 1:L){
    if (mean(X<alphaSet[j])>0.05 & mean(X>alphaSet[j])>0.05){
      keep[j] = TRUE
      XX = cbind(XX,X>alphaSet[j])
    }
  }
  alphaSet = alphaSet[keep]
  if (qr(XX)$rank != length(alphaSet)){
    cat('Rank Issue: removing duplciated threshold','\n')
    L = length(alphaSet)
    keep = rep(FALSE,L)
    for (j in 1:(L-1)){
      if (sum(XX[,j]!=XX[,j+1])>0){
        keep[j] = TRUE
      }
    }
    XX = XX[,keep]
    alphaSet = alphaSet[keep]
  }
  
  L = length(alphaSet)
  P = vector("list", L)          # OPTIMIZATION: pre-allocate list instead of growing
  for (j in 1:L){
    P[[j]] = as.numeric(XX[,j])
  }
  
  PP = P
  CP = C
  
  ThrO <- FindThr(T,P,C,g,ginv,gvar,gp,alphaSet,lvl)
  
  Thr  <- ThrO$Thr    
  nv <- naive(T,P,C,g,ginv,gvar,gp,alphaSet,Thr)
  save(nv,file='plot_pdf')
  Scores    <- nv$Scores 
  kSelected <- nv$kSelected
  Thr       <- nv$Thr
  Beta0V    <- nv$Beta0V
  BetaV     <- nv$BetaV
  GammaV    <- nv$GammaV
  fit       <- nv$fit
  sel       <- nv$sel
  
  if (sel){
    sel = qr(XX)$rank == length(alphaSet)
  }
  
  out <- list(naive = nv$naive,
              maxCondLik = rep(NA,2+length(C[1,])),
              boot = rep(NA,2+length(C[1,])),
              Thr = Thr, alphaSelected = alphaSet[kSelected],
              sel = sel,pval=mean(ThrO$run>Scores[kSelected]))
  
  if(sel & condLikEst){
    lambda0 = (fit$coefficients[1,1])
    lambdaD = fit$coefficients[2,1]
    gammaD = fit$coefficient[-(1:2),1]
    lambda0lambdaD= c(lambda0,lambdaD,gammaD)
    
    tryCatch( { 
      # OPTIMIZATION: Nelder-Mead retained (robust to the 10^16 penalty on errors),
      # but with reltol added to stop earlier once the likelihood surface flattens,
      # since each function evaluation involves expensive pmvnorm calls.
      vv = optim(lambda0lambdaD, fn=CondLogLikelihoodFunction,
                 'T'=T,'P'=P,'C'=C,'PP'=PP,'CP'=CP,
                 'listFunctions' = listFunctions,'alphaSet'=alphaSet,
                 'kSelected'=kSelected,
                 'EstDelta'=c(Beta0V[kSelected],BetaV[kSelected],GammaV[kSelected,]),
                 'Thr'=Thr,
                 control = list(maxit = 2000, reltol = 1e-6))
      
      vv= vv$par
      out$maxCondLik =vv
    }, error =  function(e) { print("CondLogLikelihoodFunction : Hey, a error") })
  }
  
  if(sel & boot){
    tryCatch( { 
      bb <- cond.bias.boot(T,P,C,g,ginv,gvar,gp,nv$naive,kSelected, alphaSet, Thr, B = iter.boot)
      out$boot <- out$naive - bb$bias },  error = function(e) { print("cond.bias.boot: Hey, a error") })
  }
  
  return(out)
}


#
# Returns Naive estimates and selected cut-point
#
naive <- function(T,P,C,g,ginv,gvar,gp,alphaSet,Thr){
  OBJ = ScoreBeta(T,P,C,g,ginv,gvar,gp,alphaSet)
  BetaV = OBJ$BetaV
  Beta0V = OBJ$Beta0V
  GammaV = OBJ$GammaV
  SEM= OBJ$SE
  Zscore = BetaV/(SEM)
  Scores = abs(Zscore)
  
  kSelected = which(Scores==max(Scores,na.rm=TRUE))[1]
  D = P[[kSelected]]
  
  sel = FALSE
  mdl_fit <- NULL   # OPTIMIZATION: initialize before tryCatch to avoid NULL reference downstream
  lambda0 <- lambdaD <- gammaD <- NA
  
  tryCatch( { 
    mdl_fit = glmMyRV(T,D,C,g,ginv,gvar,gp)
    
    lambda0 = mdl_fit$coefficients[1,1]
    lambdaD = mdl_fit$coefficients[2,1]
    gammaD = mdl_fit$coefficients[-(1:2),1]
    sel <- (Scores[kSelected] >= Thr)
  },error = function(e) { 
    print("naive: Hey, a error") 
  })
  
  out <- list(naive = rep(NA,2+length(C[1,])), Thr = Thr, kSelected = kSelected, Scores = Scores, fit = mdl_fit,
              Beta0V = Beta0V, BetaV = BetaV,GammaV = GammaV, sel = sel)
  if (sel){
    out$naive <- c(lambda0, lambdaD, gammaD)
  }
  return(out)
}


#
# Computes conditional bootstrap bias estimate
# OPTIMIZATION: added max iteration cap to avoid potential infinite loop
#
cond.bias.boot <- function(T,P,C,g,ginv,gvar,gp, orig.est, kSelected, alphaSet, Thr, B = 100, max.iters = 20*B){
  b <- 1
  N <- length(T)
  bias.est <- vector(mode = "numeric", length = length(orig.est))
  Nsel.b <- 0
  iters <- 0
  bias.estM = matrix(0,B,length(orig.est))
  
  while(b <= B && iters < max.iters){
    I <- sample.int(N, replace = TRUE)
    Pr = vector("list", length(alphaSet))   # OPTIMIZATION: pre-allocate
    for (j in 1:length(alphaSet)){
      Pr[[j]] = P[[j]][I]
    }
    tryCatch({ 
    nv.b <- naive(T[I], Pr,C[I,],g,ginv,gvar,gp, alphaSet, Thr)
    kSelected.b <- nv.b$kSelected
    sel.b <- nv.b$sel
    Nsel.b <- Nsel.b + sel.b
    iters <- iters + 1
    cat()
    if(sel.b & kSelected.b == kSelected & nv.b$naive[1]> - 20){
      bias.estM[b,] = nv.b$naive 
      b <- b + 1
      bias.est <- bias.est + nv.b$naive - orig.est
    }
    },error = function(e) { 
      cat('error_b','\n')
    })
  }
  
  if (iters >= max.iters && b <= B){
    warning(sprintf("cond.bias.boot: reached max.iters (%d) with only %d/%d successful bootstrap draws. Bias estimate may be unstable.", max.iters, b-1, B))
    B_effective <- max(b-1, 1)
    out <- list(bias = bias.est/B_effective, prp.boot = Nsel.b/iters)
  } else {
    out <- list(bias = bias.est/B, prp.boot = Nsel.b/iters)
  }
  return(out)
}


#
# Returns conditional log-likelihood
# THIS IS THE MAIN BOTTLENECK - optimized below
#
CondLogLikelihoodFunction = function(lambda0lambdaD,T,P,C,PP,CP,listFunctions,alphaSet,kSelected,EstDelta,Thr){
  g = listFunctions$g
  ginv = listFunctions$ginv
  gvar = listFunctions$gvar
  gp = listFunctions$ginvp
  gLL = listFunctions$gLL
  lambda0 = lambda0lambdaD[1]
  lambdaD = lambda0lambdaD[2]
  gammaD = lambda0lambdaD[-(1:2)]
  obj = NaN
  
  tryCatch( { 
    O = FindSigmaMu(lambda0,lambdaD,gammaD,T,P,C,g,ginv,gvar,gp,alphaSet,kSelected,PP,CP)
    G = P[[kSelected]]
    DD = cbind(rep(1,length(G)),G,C)
    delta = (DD%*%lambda0lambdaD)
    logl =  gLL(T,delta)
    prp =probCondEvent(O,alphaSet,kSelected,Thr)
   # cat('prp',prp,'\n')
    obj = logl - log(prp)
  },error = function(e) { 
    print("optim: Hey, a error") 
  })
  
  if (is.nan(obj)){return (10^16)}
  return (-obj)  
}

#
# Score statistics
#

ScoreBeta =  function(T,P,C,g,ginv,gvar,gp,alphaSet){
  
  L = length(alphaSet)
  SE = rep(100,L)
  BetaV = Beta0V = rep(0,L)
  GammaV = matrix(0,L,length(C[1,]))
  for (i in 1:L){
    M = P[[i]]
    
    aa= glmMyRV(T,M,C,g,ginv,gvar,gp)
    
    if (dim((aa)$coefficients)[1]>1){ 
      SE[i] = (aa)$coefficients[2,2]
      BetaV[i] = (aa)$coefficients[2,1]
      Beta0V[i] = (aa)$coefficients[1,1]
      GammaV[i,] = (aa)$coefficients[-(1:2),1]
    }
  }
  
  return (list(SE = SE,BetaV=BetaV,Beta0V=Beta0V,GammaV = GammaV))
}


#
# E(Beta|Thr)
# lambda0: value at T=0
# lambdaD: value at T=1
# D: values for give Threshold
# DT: true values

meanS = function(lambda0,lambdaD,gammaD,D,DT,C,g,ginv){
  
  #
  # Solve system of equations
  #
  Beta =guess= c(lambda0,lambdaD,gammaD)
  beta = nleqslv(guess,fn=ScoreSystemE,'D' = D,'DT'=DT,'C' = C,'Beta'=Beta,'ginv' = ginv)$x
  
  b0 = beta[1]
  b1 = beta[2]
  Gamma = beta[-(1:2)]
  
  return (list(b0=b0,b1=b1,gamma=Gamma))
}


#
# Score System fo GLM that is related to Expectation
#

ScoreSystemE = function(guess,D,DT,C,Beta,ginv){
  Score = rep(0,length(C[1,])+2)
  L = length(D)
  M = cbind(rep(1,L),D,C)
  MT = cbind(rep(1,L),DT,C)
  Delta = as.vector(M%*%guess)
  DeltaT = as.vector(MT%*%Beta)
  
  gi = ginv(DeltaT)*M
  gii = ginv(Delta)*M
  
  Score = colSums(gi - gii)
  return (Score)
}


#
# Return mean vector and covariances of the vector of score statistics
# 

FindSigmaMu = function(lambda0,lambdaD,gammaD,T,P,C,g,ginv,gvar,gp,alphaSet,kSelected,PP,CP){
  
  L = length(alphaSet)
  
  DTrue = P[[kSelected]]
  DTrueP = PP[[kSelected]]
  meanM = NULL
  
  for (i in 1:L){
    D1 = PP[[i]]
    m1 = meanS(lambda0,lambdaD,gammaD,D1,DTrueP,CP,g,ginv)
    meanM = rbind(meanM,c(m1$b0,m1$b1,m1$gamma))
  }
  
  SigmaS =  varS(lambda0,lambdaD,gammaD,T,P,C,g,ginv,gvar,gp,alphaSet,DTrue,meanM)
  
  return (list(mean=meanM[,2],meanSelected = meanM[kSelected,],SigmaBeta=SigmaS$SigmaBeta,Sigma0 = SigmaS$Sigma0))
}

#
# Find critical value that implies significance
#

FindThr = function(T,P,C,g,ginv,gvar,gp,alphaSet,lvl){
  
  
  J = length(alphaSet)
  L = length(T)
  est = glmMyH0(T,C,g,ginv,gvar,gp)
  lambda0= est$b0
  gammaD = est$gamma
  MeanT = NULL
  for (j in 1:J){
    MeanT = rbind(MeanT,c(lambda0,0,gammaD))
  }
  
  Sigma = varSigma(lambda0,0,gammaD,T,P,C,g,ginv,gvar,gp,alphaSet,P[[1]],MeanT)$Sigma0
  
  
  AA = diag(1/sqrt(diag(Sigma)))
  Sigma = AA%*%Sigma%*%AA
  
  SS = rmvnorm(10^5,rep(0,J),Sigma)
  XX = apply(abs(SS),1,max)
  THR = sort(XX)[(1-lvl)*10^5]
  return (list(Thr=THR,Sigma=Sigma,run=sort(XX)))
}

#
# Calculate covariance matrix S
#

varS = function(lambda0,lambdaD,gammaD,T,P,C,g,ginv,gvar,gp,alphaSet,DTrue,meanM){
  Sigma = varSigma(lambda0,lambdaD,gammaD,T,P,C,g,ginv,gvar,gp,alphaSet,DTrue,meanM)
  return (Sigma)  
}


#
# Variance for Sigma matrix of all cut-points
#
varSigma = function(lambda0,lambdaD,gammaD,T,P,C,g,ginv,gvar,gp,alphaSet,DT,MeanT){
  
  J = length(alphaSet)
  L = length(P[[1]])
  JJ = length(C[1,])
  xxjj = matrix(0,L,2+JJ)
  I = matrix(0,(2+JJ)*J,(2+JJ)*J)
  
  XT = cbind(rep(1,L), DT, C)
  deltaT = as.vector(XT %*% c(lambda0,lambdaD,gammaD))
  varscT = gvar(ginv(deltaT),sum((T-deltaT)^2)/length(T))
  xT = matrix(0, L, J*(2+JJ))
  
  xxjj[,-(1:2)] = C          # OPTIMIZATION: hoisted out of loop — C block never changes
  xxjj[,1] = XT[,1]          # OPTIMIZATION: constant column of 1s, hoisted out of loop
  
  for (jj in 1:J){
    xxjj[,2] = P[[jj]]       # only this column changes per iteration
    
    deltajj = as.vector(xxjj %*% MeanT[jj,])
    dd = abs(gvar(ginv(deltajj),sum((T-deltajj)^2)/length(T)))
    kkk = (1+(jj-1)*(2+JJ)):((2+JJ)*jj)
    xT[,kkk] = xxjj
    
    xxjj_w = sqrt(dd) * xxjj    # OPTIMIZATION: don't overwrite xxjj itself, keep unweighted version intact for reuse
    Ijj = crossprod(xxjj_w)     # OPTIMIZATION: crossprod instead of t(x)%*%x
    I[kkk,kkk] = tryCatch(chol2inv(chol(Ijj)), error = function(e) solve(Ijj, tol = 1e-30))  # OPTIMIZATION: faster + fallback
  }
  
  xT = sqrt(varscT) * xT
  VarY = crossprod(xT)          # OPTIMIZATION: crossprod
  SigmaI = I %*% VarY %*% t(I)
  
  kkkB = seq(2, ncol(SigmaI), (JJ+2))
  SigmaBeta = SigmaI[kkkB,kkkB]
  return (list(SigmaBeta=SigmaBeta, Sigma0 = SigmaI[kkkB,kkkB]))
}

#
# My GLM algorithm
#

glmMy = function(T,D,C,g,ginv,gvar,gp){
  estimates = EstimateGLM(T,D,C,g,ginv)
  b0= unlist(estimates$b0)
  b1= unlist(estimates$b1)
  gamma= unlist(estimates$gamma)
  coef = matrix(1,2+length(C[1,]),2)
  coef[,1] = c(b0,b1,gamma)
  BBB = rbind(coef[,1],coef[,1])
  P = list()
  P[[1]] = D
  P[[2]] = D
  Sigma = varSigma2(b0,b1,gamma,T,D,C,g,ginv,gvar,gp)$SigmaSelected
  coef[,2] = sqrt(diag(Sigma))
  model=list(coefficients = coef)
  return (model)
}



#
# Variance for single cut-point GLM
#
varSigma2 = function(lambda0,lambdaD,gammaD,T,DT,C,g,ginv,gvar,gp){
  
  L = length(DT)
  JJ = length(C[1,])
  
  # OPTIMIZATION: removed unused, wastefully-sized I and VarY matrices
  # (they depended on an undefined/global `alphaSet` and were never used below)
  # OPTIMIZATION: removed dead pre-allocations of IS and VarYS (immediately overwritten anyway)
  
  XT = cbind(rep(1,L), DT, C)
  deltaT = as.vector(XT %*% c(lambda0,lambdaD,gammaD))
  scT = abs(gp(deltaT))
  ginvDeltaT = ginv(deltaT)  
  varscT = gvar(ginv(deltaT),sum((T - ginvDeltaT)^2)/length(T))
  
  xtv = sqrt(varscT) * XT
  IS = crossprod(xtv)              # OPTIMIZATION: crossprod instead of t(x)%*%x
  
  xtv = sqrt(varscT) * XT
  VarYS = crossprod(xtv)           # OPTIMIZATION: crossprod instead of t(x)%*%x
  
  IS = tryCatch(chol2inv(chol(IS)), error = function(e) solve(IS))  # OPTIMIZATION: faster stable inverse w/ fallback
  
  SigmaSelected = IS %*% VarYS %*% t(IS)
  
  return(list(SigmaSelected = SigmaSelected))
}

#
# My GLM algorithm RV
#

glmMyRV = function(T,D,C,g,ginv,gvar,gp){
  estimates = EstimateGLM(T,D,C,g,ginv)
  b0= unlist(estimates$b0)
  b1= unlist(estimates$b1)
  gamma= unlist(estimates$gamma)
  coef = matrix(1,2+length(C[1,]),2)
  coef[,1] = c(b0,b1,gamma)
  Sigma = varSigmaRV(b0,b1,gamma,T,D,C,g,ginv,gvar,gp)
  coef[,2] = sqrt(diag(Sigma))
  model=list(coefficients = coef)
  return (model)
}

#
# Variance for Sigma matrix of all cut-points (RV)
#
varSigmaRV = function(lambda0,lambdaD,gammaD,T,D,C,g,ginv,gvar,gp){
  L = length(D)
  JJ = length(C[1,])
  
  XT = cbind(rep(1,L), D, C)
  deltaT = as.vector(XT %*% c(lambda0,lambdaD,gammaD))
  ginvDeltaT = ginv(deltaT)                 # OPTIMIZATION: compute once, reuse
  varscT = gvar(ginvDeltaT,sum((T - ginvDeltaT)^2)/length(T))
  xtv = sqrt(varscT) * XT
  
  I = crossprod(xtv)                        # OPTIMIZATION: crossprod instead of t(x)%*%x
  IS = tryCatch(chol2inv(chol(I)), error = function(e) solve(I))  # OPTIMIZATION: faster, stable inverse with fallback
  
  if (sum(deltaT==ginvDeltaT)==length(deltaT)){
    eta = (sum((T - ginvDeltaT)^2)/length(T))
    }else{
    eta=1
  }  
  X = (T - ginvDeltaT) * XT/eta              # OPTIMIZATION: vectorized, no loop needed
  # VarY = crossprod(X)   # OPTIMIZATION: removed — was computed but never used
  
  Sigma = IS %*% cov(X) %*% t(IS) * (L - 1)
  return(Sigma)
}

#
# Estimates base on GLM
#
EstimateGLM = function(T,D,C,g,ginv){
  lambda0 = g(mean(T[D==0]))
  lambdaD = g(mean(T[D==1]))-lambda0
  guess = c(lambda0,lambdaD,rep(0,length(C[1,])))
  if (sum(is.na(guess))>0 || sum(abs(guess)==Inf)>0){guess=rep(g(mean(T)),length(C[1,])+2)}
  beta = nleqslv(guess,fn=ScoreSystem,'T' = T,'D' = D,'C' = C,'ginv' = ginv)$x
  b0 = beta[1]
  b1 = beta[2]
  gamma = beta[-(1:2)]
  return (list(b0=b0,b1=b1,gamma=gamma))
}

#
# Score System for GLM
#

ScoreSystem = function(guess,T,D,C,ginv){
  Score = rep(0,length(C[1,])+2)
  L = length(T)
  M = cbind(rep(1,L),D,C)
  Delta = as.vector(M%*%guess)
  
  DD = ginv(Delta)*M
  TD = T*M
  
  Score = colSums(TD-DD)
  return (Score)
}



#
# My GLM algorithm under null rate
#

glmMyH0 = function(T,C,g,ginv,gvar,gp){
  estimates = EstimateGLMH0(T,C,g,ginv)
  b0= unlist(estimates$b0)
  gamma= unlist(estimates$gamma)
  return (list(b0=b0,b1=0,gamma=gamma))
}


EstimateGLMH0 = function(T,C,g,ginv){
  lambda0 = g(mean(T))
  guess = c(lambda0,rep(0,length(C[1,])))
  if (sum(abs(guess)==Inf)>0){guess=c(g(mean(T)),g(mean(T)),g(mean(T)),g(mean(T)))}
  beta = nleqslv(guess,fn=ScoreSystemH0,'T' = T,'C' = C,'ginv' = ginv)$x
  b0 = beta[1]
  gamma = beta[-1]
  return (list(b0=b0,gamma=gamma))
}

ScoreSystemH0 = function(guess,T,C,ginv){
  Score = rep(0,length(C[1,])+1)
  L = length(T)
  M = cbind(rep(1,L),C)
  
  Delta = as.vector(M%*%guess)
  
  DD = ginv(Delta)*M
  TD = T*M
  
  Score = colSums(TD-DD)
  return (Score)
}



#
# Returns conditional probability as function of unknown paramters (lambda0,lambdaD)
#

probCondEvent = function(O,alphaSet,kSelected,Thr){
  L = length(alphaSet)
  
  meanO = O$mean
  SigmaO = O$SigmaBeta
  Sigma0 = O$Sigma0
  AA = diag(1/sqrt(diag(Sigma0)))
  meanO = AA%*%meanO
  SigmaO = AA%*%SigmaO%*%t(AA)
  OM = Omega(kSelected,L)
  
  meanO1 = as.vector(OM%*%meanO)
  SigmaO1 = OM%*%SigmaO%*%t(OM)
  
  pthrL = rep(0,length(OM[,1]))
  pthrL[2*L-1] = Thr
  
  pthrU = rep(0,length(OM[,1]))
  pthrU[] = Inf
  
  
  pp = pmvnorm(lower=pthrL, upper=pthrU, mean=meanO1,sigma=SigmaO1,abseps = 1e-4,maxpts = 25000)
  pp1 = pp[1]
  pthrU = rep(0,length(OM[,1]))
  pthrU[2*L-1] = -Thr
  
  pthrL= rep(0,length(OM[,1]))
  pthrL[] = -Inf
  pp = pmvnorm(lower=pthrL, upper=pthrU, mean=meanO1,sigma=SigmaO1,abseps = 1e-4,maxpts = 25000)
  pp2 = pp[1]
  
  return (pp1+pp2)
}

#
# Helper Omega: This is for creating correct contrasts Z+ and Z-
#

Omega = function(kSelected,L){
  O = diag(-1,L,L)
  O = matrix(O[-kSelected, ], ncol = L)
  O[,kSelected] = 1
  O2 = diag(1,L,L)
  O2 = matrix(O2[-kSelected, ], ncol = L)
  O2[,kSelected] = 1
  
  x = rep(0,L)
  x[kSelected] = 1
  O = rbind(O,O2,x)
  return (O)
}


   # OPTIMIZATION: as.vector avo
