#
# Starting package for common GLM models
#

#
# To initiate input object for logistic model
#

StartingPackageLogistic = function(){
  listObject = list(g=gLogistic,ginv = gInvLogistic,gvar = gVarLogistic,gp=gLogisticP,ginvp = gInvLogisticP,gLL =glogLikeLogistic)
  return (listObject)
}


#
# To initiate input object for exponential model
#

StartingPackageExponential = function(){
  listObject = list(g=gExponential,ginv = gInvExponential,gvar = gVarExponential,gp=gExponentialP,ginvp =gInvExponentiaP,gLL = glogLikeExponential)
  return (listObject)
}


#
# To initiate input object for linear model (Gaussian errors)
#

StartingPackageGausian = function(){
  listObject = list(g=gGaussian,ginv = gInvGaussian,gvar = gVarGaussian,gp=gGaussianP,ginvp = gInvGaussianP,gLL=glogLikeGaussian)
  return (listObject)
}



#
# To initiate input object for Poisson model
#

StartingPackagePoisson = function(){
  listObject = list(g=gPoisson,ginv = gInvPoisson,gvar = gVarPoisson,gp=gPoissonP,ginvp = gInvPoissonP,gLL=glogLikePoisson)
  return (listObject)
}



#
# Links E(Y|X) with theta: g(E(Y|X)) = theta
# Logistic
#

gLogistic = function(mu){
  x = log(mu/(1-mu))
  return (x)
}

#
# Links E(Y|X) with theta: (E(Y|X)) = g^-1(theta)
# Logistic
#

gInvLogistic = function(x){
  mu = exp(x)/(1+exp(x))
  return (mu)
}

#
# Links E(Y|X) with theta: Var(E(Y|X))
# Logistic
#

gVarLogistic = function(mu,eta){
  var= mu*(1-mu)
  return (var)
}


glogLikeLogistic = function(Y,x){
mu = exp(x)/(1+exp(x))
S1 = Y*log(mu)
S2 = (1-Y)*log(1-mu)
L = sum(S1) + sum(S2)
return (L)
}

#
# Derivative of Logistic 
#

gLogisticP = function(mu){
  gp = 1/(mu*(1-mu))
  return (gp)
}

#
# Derivative of expit 
#

gInvLogisticP = function(x){
  gp = exp(x)/(1+exp(x))^2
  return (gp)
}



#
# Links E(Y|X) with theta: g(E(Y|X)) = theta
# Exponential
#

gExponential = function(mu){
  x = 1/mu
  return (x)
}




#
# Links E(Y|X) with theta: (E(Y|X)) = g^-1(theta)
# Exponential
#

gInvExponential = function(x){
  mu = 1/x
  return (mu)
}



#
# Links E(Y|X) with theta: Var(E(Y|X))
# Exponential
#

gVarExponential = function(mu,eta){
  var= mu^2
  return (var)
}

#
# Derivative of Exponential 
#

gExponentialP = function(mu){
  gp = -1/(mu)^2
  return (gp)
}


#
# Derivative of Inv Exp 
#

gInvExponentiaP = function(x){
  gp = -1/x^2
  return (gp)
}
#
# Log-likelihood 
#

glogLikeExponential = function(Y,x){
pp = x*exp(-Y*x)
return (sum(log(pp)))
}



#
# Links E(Y|X) with theta: (E(Y|X)) = theta
# Gaussian
#

gGaussian = gInvGaussian = function(x){
  a = x
  return (a)
}



gVarGaussian = function(x,eta){
  a = x/eta
  return (1/eta)
}

#
# Derivative of gGaussian
#

gGaussianP = function(x){
  a = 1
  return (a)
}

#
# Derivative of Inv Exp 
#

gInvGaussianP = function(x){
  gp = 1
  return (gp)
}

#
# Log-likelihood 
#

glogLikeGaussian = function(y,x){
  sigmasq = sum((y-x)^2)/length(y)
  L = sum(-(y-x)^2/(2*sigmasq)) -N/2*log(sigmasq)
  return (L)
}



#
# Links E(Y|X) with theta: g(E(Y|X)) = theta
# Poisson
#

gPoisson = function(mu){
  x = log(mu)
  return (x)
}
#
# Links E(Y|X) with theta: (E(Y|X)) = theta
# Poisson
#

gInvPoisson = function(x){
  mu = exp(x)
  return (mu)
}

#
# Links E(Y|X) with theta: Var(E(Y|X))
# Poisson
#


gVarPoisson = function(mu,eta){
  var = mu
  return (var)
}

#
# Derivative of gPoisson
#

gPoissonP = function(x){
  a = 1/mu
  return (a)
}

#
# Derivative of exp
#

gInvPoissonP = function(x){
  gp = exp(x)
  return (gp)
}

#
# Log-likelihood 
#

glogLikePoisson = function(y,x){
  L = sum(y*x-exp(x))
  return (L)
}




