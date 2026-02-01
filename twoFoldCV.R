
#
# Two fold CV (Maxumbar et al.  2003)
#

twofoldCV=function(T,X,C,listFunctions,alphaSet){
  
  
  g = listFunctions$g
  ginv = listFunctions$ginv
  gvar = listFunctions$gvar
  gp = listFunctions$ginvp
  gLL = listFunctions$gLL
  
  L = length(alphaSet)
  XX = NULL
  keep = rep(FALSE,L)
  
  #
  # Do not care for rare thretholds
  #
  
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
  
  P = list()
  
  L = length(alphaSet)
  for (j in 1:L){
    P[[j]] = as.numeric(XX[,j])
  }
  
  Log = ScoreLR(T,P,C,g,ginv,gvar,gp,gLL) 
  kSelected = which(Log==max(Log))[1]
  D = rep(0,length(T))
  
  
  LL = length(T)
  donotstop = TRUE
  
  while (donotstop){
    
    
    kkk = sample(1:LL)
    no = round(LL/2,0)
    kkk1 = kkk[1:no]
    kkk2 = kkk[-(1:no)]
    D[kkk2]=1
    T1 = T[kkk1]
    T2 = T[kkk2]
    X1 = X[kkk1]
    X2 = X[kkk2]
    C1 = C[kkk1,]
    C2 = C[kkk2,]
    
    P1 = P2 = list()
    
    L = length(alphaSet)
    for (j in 1:L){
      P1[[j]] = as.numeric(X1>alphaSet[j])
      P2[[j]] = as.numeric(X2>alphaSet[j])
    }
    
    
    Zscore1 = ScoreLR(T1,P1,C1,g,ginv,gvar,gp,gLL) 
    Scores1 = (Zscore1)
    kSelected1 = which(Scores1==max(Scores1))[1]
    
    Zscore2 = ScoreLR(T2,P2,C2,g,ginv,gvar,gp,gLL) 
    Scores2 = (Zscore2)
    kSelected2 = which(Scores2==max(Scores2))[1]
    
    D1 = rep(0,length(X1))
    D1[which(X1>alphaSet[kSelected2])] = 1
    
    D2 = rep(0,length(X2))
    D2[which(X2>alphaSet[kSelected1])] = 1
    #cat(kSelected1,kSelected2,'\n')
    DD = rep(0,length(X))
    DD[kkk1] = D1
    DD[kkk2] = D2
    if (sum(DD==D)==length(D)){
      
    }else{
      C = cbind(C,D)
      donotstop = FALSE
    }
  }  
  mdl_fit = glmMy(T,DD,C,g,ginv,gvar,gp)
  
  lambda0 = mdl_fit$coefficients[1,1]
  lambdaD = mdl_fit$coefficients[2,1]
  gammaD = mdl_fit$coefficients[(3:(2+length(C1[1,]))),1]
  # cutpoint is selected?
  
  ZZ = abs( mdl_fit$coefficients[2,1]/ mdl_fit$coefficients[2,2])
  
  
  p = 2*(1-pnorm(ZZ))
  
  # Output
  out <- list(est =  c(lambda0, lambdaD, gammaD),pval=p,alphaSelected = alphaSet[kSelected])
  
  return (out)
}



ScoreLR = function(T,P,C,g,ginv,gvar,gp,gLL){
  L = length(P)
  Score = NULL
  for (j in 1:L){
    D = P[[j]]
    mdl_fit = glmMy(T,D,C,g,ginv,gvar,gp)
    lambda0 = mdl_fit$coefficients[1,1]
    lambdaD = mdl_fit$coefficients[2,1]
    gammaD = mdl_fit$coefficients[(3:(2+length(C[1,]))),1]
    M = cbind(rep(1,length(T)),D,C)
    guess = c(lambda0,lambdaD,gammaD)
    Delta = as.vector(M%*%guess)
    Score = c(Score,gLL(T,Delta))
  }
  
  return (Score)
} 
