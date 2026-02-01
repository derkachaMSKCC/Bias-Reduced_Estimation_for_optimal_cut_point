source('GLM_with_covariatesRV.R') # Post selection inference methods
source('InitiationPackageForGLMs.r') # set of help functions for glm models: E(Y|X), Var(Y|X), etc
load('SMMdataexample') # Data example data
set.seed(1)
#
# Load help functions for Logistic Regression
#
gList = StartingPackageLogistic()
alphaSet = seq(1,2.5,by=0.1)
lvl = 0.05
C = cbind(Ratioabove20,BMPCabove20,AgeP2)
ResultsObjectCLM=  PostSelectionEstimation(Y,MSPike,C,gList,alphaSet,lvl)
ResultsObjectCLM

source('twoFoldCV.R') # Two-fold method
#
# Ref: Mazumdar, M., A. Smith, and J. Bacik (2003). Methods for categorizing a
# prognostic variable in a multivariable setting. Statistics in medicine,22 (4), 559–571.
#

ResultsObjectTF = twofoldCV(Y,MSPike,C,gList,alphaSet)
ResultsObjectTF