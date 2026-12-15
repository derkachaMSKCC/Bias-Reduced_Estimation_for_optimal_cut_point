source('GLM_with_covariatesRV.R')

#
# Main function
#
PostSelectionEstimationCI <- function(T,X,C,listFunctions,alphaSet,lvl,EB=TRUE,condLikEst = TRUE, boot = TRUE,iter.boot = 1000,CI=FALSE){
  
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
  
  if (!CI){
  out <- list(naive = nv$naive,
              maxCondLik = rep(NA,2+length(C[1,])),
              boot = rep(NA,2+length(C[1,])),
              Thr = Thr, alphaSelected = alphaSet[kSelected],
              sel = sel,pval=mean(ThrO$run>Scores[kSelected]))
  }else{
    out <- list(naive = nv$naive,
                maxCondLik = rep(NA,2+length(C[1,])),maxCondLik95Low = rep(NA,2+length(C[1,])),maxCondLik95Up =  rep(NA,2+length(C[1,])),
                boot = rep(NA,2+length(C[1,])),boot95Low = rep(NA,2+length(C[1,])),boot95Up =  rep(NA,2+length(C[1,])),
                naive95Low = rep(NA,2+length(C[1,])),naive95Up =  rep(NA,2+length(C[1,])),
                Thr = Thr, alphaSelected = alphaSet[kSelected],
                sel = sel,pval=mean(ThrO$run>Scores[kSelected]))
  }
  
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
  
  
  if (sel & CI){
    Naive = NULL
    maxCondLik = NULL
    Boot = NULL
    L=length(T)
    for (j in 1:1000){
      
      cat(j,'\n')
      selected = TRUE
      while (selected){
        kkk = sample(1:L,replace = TRUE)
        Yc =T[kkk]
        MSPikec = X[kkk]
        Cc = C[kkk,]
        bb=  PostSelectionEstimation(Yc,MSPikec,Cc,gList,alphaSet,lvl,condLikEst = FALSE,boot = FALSE,EB= FALSE)
        selected = !(bb$sel & bb$alphaSelected==alphaSet[kSelected])
        cat(bb$sel,bb$alphaSelected,'\n')
      }
      bb = PostSelectionEstimation(Yc,MSPikec,Cc,gList,alphaSet,lvl,EB= FALSE)
      Naive = rbind(Naive,bb$naive)
      maxCondLik = rbind(maxCondLik,bb$maxCondLik)
      Boot =rbind(Boot,bb$boot)
    }
   
    maxCondLik95Low = NULL
    maxCondLik95Up = NULL
    boot95Low = NULL
    boot95Up = NULL
    naive95Low = NULL
    naive95Up = NULL
    LL = length(Naive[1,])
    for (jj in 1:LL){
      maxCondLik95Low = c(maxCondLik95Low,sort(maxCondLik[,jj])[length(Naive[,jj])*0.025])
      maxCondLik95Up = c(maxCondLik95Up,sort(maxCondLik[,jj])[length(Naive[,jj])*0.975])
      boot95Low = c(boot95Low,sort(Boot[,jj])[length(Boot[,jj])*0.025])
      boot95Up = c(boot95Up,sort(Boot[,jj])[length(Boot[,jj])*0.975])
      naive95Low = c(naive95Low,sort(Naive[,jj])[length(Naive[,jj])*0.025])
      naive95Up = c(naive95Up,sort(Naive[,jj])[length(Naive[,jj])*0.975])
    }
    
    out$maxCondLik95Low = maxCondLik95Low
    out$maxCondLik95Up = maxCondLik95Up
    out$boot95Low = boot95Low
    out$boot95Up = boot95Up
    out$naive95Low = naive95Low
    out$naive95Up = naive95Up
  }
  
  return(out)
}

