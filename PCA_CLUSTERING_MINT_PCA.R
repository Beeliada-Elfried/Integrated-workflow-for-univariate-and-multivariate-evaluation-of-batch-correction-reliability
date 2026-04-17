#########################################Format ######################################################
Without_Correction <- as.data.frame(Without_Correction)## The dataset without correction
Combat_Corrected   <- as.data.frame(Combat_Corrected)## The dataset corrected using the Combat
LOESS_Corrected    <- as.data.frame(LOESS_Corrected) ## The dataset corrected using the LOESS approach

####################################################################################################
##################PCA( Principal components analysis) & Clustering #################################
####################################################################################################
### We use the factoshiny function to generate the PCA and extract the images and the numeric informations needed.
install.packages("Factoshiny")
library(Factoshiny)
Factoshiny(Without_Correction)
Factoshiny(Combat_Corrected)
Factoshiny(LOESS_Corrected)

####################################################################################################
##################MINT PCA (P-integration with Principal Component Analysis) #######################
####################################################################################################
##------------------------ The required package ------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("mixOmics")
BiocManager::install("mixOmicsTeam/mixOmics")
library(mixOmics)

##------------------------1- MINT PCA Before correction------------------------
##a)- ensuring metabolites are in numeric format
  var_names <-names(Without_Correction[,c(6:ncol(Without_Correction))])## In our context the metabolites start from columns 6

  Without_Correction_num=as.data.frame(sapply(var_names,function(x) as.numeric(Without_Correction[,x])))###Ensure metabolites to be numeric

##b)-******Renaming the lines of the dataset*******
row.names(Without_Correction_num)=Without_Correction$Rowl
View(Without_Correction_num)

##c)-The batch or study or group factor
study.train_Without_C= as.factor(Without_Correction$Batch)##The batch or study or group factor

##d)- Tunning the MINT PCA 
res_without_C=mint.pca(Without_Correction_num,ncomp = 4,study= study.train_Without_C,scale = TRUE,tol = 1e-06,max.iter = 100,verbose.call = FALSE)##The ncomp must be tunned according to your data

##e)- plotting the MINT PCA

plotIndiv(res_without_C, legend = TRUE, title = 'INTRA GROUP/BATCH VISUALIZATION BEFORE CORRECTION',
          group = study.train_Without_C, legend.title = 'BATCH')

##------------------------ 2- MINT PCA With combat correction------------------------
##a)- ensuring metabolites are in numeric format
var_names <-names(Combat_Corrected[,c(6:ncol(Combat_Corrected))])## In our context the metabolites start from columns 6

Combat_Corrected_num=as.data.frame(sapply(var_names,function(x) as.numeric(Combat_Corrected[,x])))###Ensure metabolites to be numeric

##b)-******Renaming the lines of the dataset*******
row.names(Combat_Corrected_num)=Combat_Corrected$Rowl
View(Combat_Corrected_num)

##c)-The batch or study or group factor
study.train_Combat_C= as.factor(Combat_Corrected$Batch)##The batch or study or group factor

##d)- Tunning the MINT PCA 
res_Combat_C=mint.pca(Combat_Corrected_num,ncomp = 4,study= study.train_Combat_C,scale = TRUE,tol = 1e-06,max.iter = 100,verbose.call = FALSE)##The ncomp must be tunned according to your data

##e)- plotting the MINT PCA
plotIndiv(res_Combat_C, legend = TRUE, title = 'INTRA GROUP/BATCH VISUALIZATION AFTER COMBAT',
          group = study.train_Combat_C, legend.title = 'BATCH')


##------------------------ 3- MINT PCA With LOESS correction ------------------------

var_names <-names(LOESS_Corrected[,c(6:ncol(LOESS_Corrected))])## In our context the metabolites start from columns 6

LOESS_Corrected_num=as.data.frame(sapply(var_names,function(x) as.numeric(LOESS_Corrected[,x])))###Ensure metabolites to be numeric

##b)-******Renaming the lines of the dataset*******
row.names(LOESS_Corrected_num)=LOESS_Corrected$Rowl
View(LOESS_Corrected_num)

##c)-The batch or study or group factor
study.train_LOESS_C= as.factor(LOESS_Corrected$Batch)##The batch or study or group factor

##d)- Tunning the MINT PCA 
res_LOESS_C=mint.pca(LOESS_Corrected_num,ncomp = 4,study= study.train_LOESS_C,scale = TRUE,tol = 1e-06,max.iter = 100,verbose.call = FALSE)##The ncomp must be tunned according to your data

##e)- plotting the MINT PCA
plotIndiv(res_LOESS_C, legend = TRUE, title = 'INTRA GROUP/BATCH VISUALIZATION AFTER LOESS',
          group = study.train_LOESS_C, legend.title = 'BATCH')
