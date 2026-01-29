#Load all of the required packages
library(tidyverse)
library(ggplot2)
library(cowplot)
library(sf)
library(terra)
library(stringr)
library(foreign)
library(rpart)
library(pROC)
library(corrplot)
library(usdm)
library(blockCV)
library(gbm)
library(dismo)
library(tidyterra)
library(ggspatial)
library(MuMIn)
library(car)
library(mop)
library(relaimpo)
library(foreach)
library(doParallel)
library(CAST)
library(mboost)
library(caret)

#Set up the cluster using one less than the number of available cores
my.cluster <- parallel::makeCluster(
  (2),
  type = "PSOCK"
)

#Check the cluster definition
print(my.cluster)

#Register the cluster to be used by %dopar%
doParallel::registerDoParallel(cl = my.cluster)
#Check if it is registered
foreach::getDoParRegistered()

#how many workers are available?
foreach::getDoParWorkers()

#BASIC FUNCTIONS

#Function to find the maximum of a column in a dataframe
colMax <- function(data) sapply(data, max, na.rm = TRUE)
#Function to find the minimum of a column in a dataframe
colMin <- function(data) sapply(data, min, na.rm = TRUE)
#Function to find the maximum of a row in a dataframe
rowMax <- function(data) as.data.frame(sapply(as.data.frame(t(data)), max, na.rm = TRUE))
#Function to find the minimum of a row in a dataframe
rowMin <- function(data) as.data.frame(sapply(as.data.frame(t(data)), min, na.rm = TRUE))
#Write a function to wrap a list of terra objects
Wrapper <- function(Datalist){
  #Figure out the length of the list being passed
  listlen <-length(Datalist)
  #Set up a list to hold this
  Wraplist <- list()
  #Loop through the old list and wrap everything
  for (i in 1:listlen){
    Wraplist[[i]] <- terra::wrap(Datalist[[i]])
  }
  return(Wraplist)
}
#Write a function to unwrap a list of terra objects
Unwrapper <- function(Datalist){
  #Figure out the length of the list being passed
  listlen <-length(Datalist)
  #Set up a list to hold this
  Wraplist <- list()
  #Loop through the old list and wrap everything
  for (i in 1:listlen){
    Wraplist[[i]] <- terra::unwrap(Datalist[[i]])
  }
  return(Wraplist)
}

#IMPORT REQUIRED DATA

#Environmental data layers for present conditions and future projections
Enviro_Layers <- terra::rast("./Processed_Enviro_Data/Enviro_Layers.tif")
#Import a Buffer for where surveys occurred to be used in making random draws for null models
Survey_Buffer <- terra::vect("./Survey_Locations/Survey_Buffer.shp")
#Set a variable equal to the number of environmental layers present in the above raster stacks
Predictor_num <- dim(Enviro_Layers)
#Create a list of axis names for all of the plots #CODEEDIT
EnviroNames <- c("Tsmax (\u00B0C)", "Tbmax (\u00B0C)", "Tsmean (\u00B0C)", "Tbmean (\u00B0C)", "Tsmin (\u00B0C)", "Tbmin (\u00B0C)", "Ssmean (PSS)", "Sbmean (PSS)", "Ssmin (PSS)", "Sbmin (PSS)", "Nsmean (mol/m^3)", "Nbmean (mol/m^3)", "Nsmin (mol/m^3)", "Nbmin (mol/m^3)", "Csmax (m/s)", "Cbmax (m/s)", "Swdown (W/m^2)", "Exposure", "D2rock (m)", "Slope (deg)", "Aspect (deg)", "Depth (m)")

#Kelp Presence and Pseudoabsence Point Datasets
#Set a variable equal to the number of psedabsence sets being used
PA_num <- 10 #CODEEDIT
#Set the number of cross-validation folds that will be used with this dataset
k <- 5 #CODEEDIT

#NFAC
NFAC_Points <- list()
for (i in 1:PA_num){
  NFAC_Points[[i]] <- terra::vect(paste0("./Generated_Data/PA_datasets/NFAC/NFAC_Points_", paste(i),".shp"))
}

#set seed
set.seed(1237)

#Turn environmental layers into a dataframe
Enviro_df <- terra::as.data.frame(Enviro_Layers) %>% na.omit()
#Read in the Salish Sea mask
SS_Mask <- terra::vect("./Salish_Sea_Mask/SS_Mask.shp") %>% terra::project(crs(Enviro_Layers))
#Read in a raster of the BC  coast
BC_Coast <- terra::vect("./Coastline/GSHHS_f_L1.shp") %>% terra::project(crs(Enviro_Layers)) %>% terra::mask(SS_Mask)
#Convert to a raster
BC_Rast <- terra::rasterize(BC_Coast, Enviro_Layers)

#BASIC FUNCTIONS FOR RUNNING SDMS

#Function to associate kelp point data with environmental layers for use in model training and testing. Do so for each set of pseudo-absences
Enviro_Kelp <- function(Enviro_Layers_Present, Kelp_Points, PA_num){
  #Create a list to hold all of the points with extracted environmental conditions
  Kelp_Predictors <- list()
  #Loop through all of the pseudo-absence datasets and pull out the predictor data for each set of points
  for (i in 1:PA_num){
    Kelp_Predictors[[i]] <-terra::extract(x = Enviro_Layers_Present, y = Kelp_Points[[i]], method = "simple", bind = TRUE)
    Kelp_Predictors[[i]] <- terra::na.omit(Kelp_Predictors[[i]], "")
  }
  return(Kelp_Predictors)
}

#Function for Spatially Blocking occurrence data
#Create the function
Spat_Block <- function(Training_Points, BC_Rast, k, PA_num, Block_Size, Enviro_Layers){
  #Create lists of PA_num Enviro_Layers and BC_Rasts and wrap them. Also create a list of fold number to create PA_num times. These will be passed to the foreach loop
  Enviro_List <- list()
  BC_Rast_List <- list()
  k_list <- list()
  for (i in 1:PA_num){
    Enviro_List[[i]] <- Enviro_Layers
    BC_Rast_List[[i]] <- BC_Rast
    k_list[[i]] <- k+1
  }
  BC_Rast_List_W <- Wrapper(BC_Rast_List)
  Enviro_List_W <- Wrapper(Enviro_List)
  
  #Block for each pseudo_absence set
  Output <- foreach( i = Training_Points, j = Enviro_List_W, k = k_list, v = BC_Rast_List_W, .packages = c("blockCV", "terra", "ggplot2")) %dopar% {
    #set seed
    set.seed(34567)
    #Spatially block by previously determined block size
    ui <- terra::unwrap(i)
    uj <- terra::unwrap(j)
    uv <- terra::unwrap(v)
    CV_datasets <- blockCV::cv_spatial(ui, column = "Occurrence", hexagon = FALSE, k = k, size = Block_Size, selection = "random", iteration = 200)
    #blockCV::cv_cluster(ui, column = "Occurrence", r = uj, k = k, scale = TRUE, raster_cluster = FALSE)
    
    #Plot out the spatial blocks and folds
    Fold_plot <- blockCV::cv_plot(cv = CV_datasets, x = ui, r = uv, num_plots = 1:k) + theme(axis.text.x = element_text(angle = 90))
    
    #Add a column to the training data containing the fold number of each data point
    ui$fold <- CV_datasets$folds_ids
    return(list(terra::wrap(ui), Fold_plot))
  }
  
  #Break down the for each loop output into the spatial block data and the plots in separate lists
  TP2 <- list()
  Fold_Plots <- list()
  for (i in 1:PA_num){
    TP2[[i]] <- Output[[i]][[1]]
    Fold_Plots[[i]] <- Output[[i]][[2]]
  }
  TP2_UW <- Unwrapper(TP2)
  return(list(TP2_UW, Fold_Plots))
}

# Function to rebalance CV folds so that some of the presence points are randomly redistributed across all the folds
CV_redistribute <- function(Kelp_Data, PA_num, k, cutoff){
  #Make a list of k and cutoff PA_num times
  klist <- list()
  cutlist <- list()
  for (i in 1:PA_num){
    klist[[i]] <- k+1
    cutlist[[i]] <- cutoff
  }
  #For each PA dataset loop through each fold and randomly select 10% of the presence values in each fold to be redistributed systematically between the other folds 
  New_Kelp_Data <- foreach(i = Kelp_Data, k = klist, cutoff = cutlist, .packages = c("tidyverse")) %dopar% {
    #set seed
    set.seed(342121)
    foldlist <- c(seq(1:1:k),seq(1:1:k),seq(1:1:k), seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k))
    for (j in 1:k){
      presnum <- nrow(dplyr::filter(i, fold == j & Occurrence == 1))
      if (presnum > cutoff){
        rnum <- as.numeric(round(0.6*presnum))
        count <- 0
        for (u in 1:nrow(i)){
          if (count >= rnum){
            break
          }
          if (i$Occurrence[u] == 1){
            if (i$fold[u] == j){
              count = count + 1
              i$fold[u] <- foldlist[j+count]
            }
          }
        }
      }
    }
    return(i)
  }
  return(New_Kelp_Data)
}

# Function for visually evaluating my CV folds for their ability to simulate later model prediction
CV_pred_plot <- function(Kelp_Data, Enviro_Layers, PA_num){
  #Create a list of PA_num Enviro_Layers and wrap it. this will be passed to the foreach loop
  Enviro_List <- list()
  for (i in 1:PA_num){
    Enviro_List[[i]] <- Enviro_Layers
  }
  Enviro_List_W <- Wrapper(Enviro_List)
  
  #Create a list of plots for each PA dataset
  CAST_plots <- foreach::foreach(i = Kelp_Data, j = Enviro_List_W, .packages = c("terra", "CAST", "sf")) %dopar% {
    set.seed(234532)
    uj <- terra::unwrap(j)
    ui <- terra::unwrap(i)
    ui_sf <- sf::st_as_sf(ui)
    ui_plot <- CAST::geodist(x = ui_sf, modeldomain = uj, type = "feature", cvfolds = ui_sf$fold, samplesize = 2000, sampling = "random")
    return(ui_plot)
  }
  return(CAST_plots)
}

CAST_Plot <- function(Kelp_CAST_Plots, n){
  KCPs <- list()
  for (i in 1:n){
    KCP <- ggplot() + geom_density(data = Kelp_CAST_Plots[[i]], aes(x = dist, fill = what), alpha = 0.4) + theme_classic() + scale_fill_manual(values = c("#404788FF", "#238A8DFF", "#FDE725FF"), name = "Compared features") + ylab("Density") + xlab("Distance in feature space") + theme(legend.position = "none") + guides(x.sec = "axis", y.sec = "axis")+ theme(axis.line.y.left = element_line(size = 0.75, color = "black"), axis.line.y.right = element_line(size = 0.75, color = "black"), axis.line.x.top = element_line(size = 0.75, color = "black"), axis.line.x.bottom = element_line(size = 0.75, color = "black"),axis.ticks.x.top = element_blank(), axis.ticks.y.right = element_blank(), axis.text.x.top = element_blank(), axis.text.y.right = element_blank())
    KCPs[[i]] <- KCP
  }
  return(KCPs)
}

#Function for determining the weight of presence and absence points
Kelp_Weights <- function(Data){
  #Figure out how many presence points are in the dataset
  Presnum <- nrow(dplyr::filter(Data, Occurrence == 1))
  #Figure out how many absence points are in the dataset
  Absnum <- nrow(dplyr::filter(Data, Occurrence == 0))
  #Calculate total number of points
  Total <- Presnum + Absnum
  #Determine the weighting presence points should have for presence and absence data to be taken equally in model training
  Presweight <- Absnum/Total
  #Determine the weighting absence points should have for presence and absence data to be taken equally in model training
  Absweight <- Presnum/Total
  #Create a data frame of weights to return for this dataset
  Weights <- data.frame(seq(from = 0, to = 0, length = nrow(Data)))
  colnames(Weights) <- "weight"
  for (i in 1:nrow(Data)){
    if (Data$Occurrence[i] == 1){
      Weights$weight[i] <- Presweight
    }
    if (Data$Occurrence[i] == 0){
      Weights$weight[i] <- Absweight
    }
  }
  return(Weights)
}

#Tune BRTs using FFS
BRT_ffs <- function(Kelp_Data, PA_num, k, bag_frac, tol, alpha){
  
  #Make a list of k, bag_frac, tol, and alpha, PA_num times
  klist <- list()
  baglist <- list()
  tollist <- list()
  alphalist <- list()
  for (i in 1:PA_num){
    klist[[i]] <- k
    baglist[[i]] <- bag_frac
    tollist[[i]] <- tol
    alphalist[[i]] <- alpha
  }
  #Create a list of weights to be passed to the foreach loop
  weight_list <- list()
  for (i in 1:PA_num){
    fold_weights <- list()
    for (j in 1:k){
      fold_weights[[j]] <- Kelp_Weights(filter(Kelp_Data[[i]], fold <= k & fold != j))
    }
    weight_list[[i]] <- fold_weights
  }
  
  #Loop through each PA dataset
  BRT_Outputs <- foreach::foreach(Data = Kelp_Data, k = klist, bag_frac = baglist, tol = tollist, alpha = alphalist, weight = weight_list, .packages = c("gbm", "dismo", "terra", "tidyverse", "pROC", "caret", "CAST")) %dopar% {
    #set seed
    set.seed(04632)
    #Set up a list to hold the output for each fold
    Fold_Outputs <- list()
    for(u in 1:k){
      Kelp_Data <- Data %>% dplyr::filter(fold <=k) %>% dplyr::filter(fold != u)
      Test_Data <- Data %>% dplyr::filter(fold <=k) %>% dplyr::filter(fold == u)
      
      #create a vector for fold membership
      foldmem <- seq(1:1:length(Kelp_Data$fold))
      folds <- unique(Kelp_Data$fold)
      new_folds <- seq(1:1:(k-1))
      for (i in 1:length(Kelp_Data$fold)){
        for (j in 1:(k-1)){
          if (Kelp_Data$fold[[i]] == folds[j]){
            foldmem[i] <- new_folds[j]
          }
        }
      }
      #Turn the new fold vector into a list of the rows for each testing fold
      index_list <- list()
      for (i in 1:(k-1)){
        index_list[[i]] <- which(foldmem == i)
      }
      
      #Set up the training controls to be used in BRT forward feature selection
      BRTControl <- caret::trainControl(method = "cv",
                                        number = (k-1),
                                        indexOut = index_list)
      
      #Run forward feature selection on BRTs to determine the best variable combo for this fold's model
      FFS_BRT <- CAST::ffs(response = Kelp_Data$Occurrence,
                           predictors = Kelp_Data[,2:(ncol(Kelp_Data)-2)],
                           method = "gbm",
                           tuneGrid = data.frame(n.trees = 1000, interaction.depth = 4, shrinkage = 0.005, n.minobsinnode = 10),
                           trControl = BRTControl,
                           bag.fraction = 0.8)
      #Pick out the variables that were selected for use by FFS
      Selectedvars <-  FFS_BRT$selectedvars
      
      #Tune the parameters for a model fit withthe best variables
      Tune_Frame <- data.frame()
      Model_list <- list()
      count <- 1
      for (i in c(2,4,6,8)){
        for (j in c(0.01, 0.005, 0.001, 0.0005)){
          #This runs BRT models starting with 50 trees and going up in increments of 50 to determine the
          #optimal amount of trees to fit given a tolerance cutoff
          BRT_tune <- dismo::gbm.step(data = Kelp_Data, gbm.x = FFS_BRT$selectedvars, gbm.y = "Occurrence", tree.complexity = i, learning.rate = j, bag.fraction = bag_frac, n.folds = (k-1), family = "bernoulli", n.trees = 50, step.size = 50, max.trees = 20000, tolerance.method = "fixed", tolerance = tol, plot.main = TRUE, fold.vector = foldmem, site.weights = weight[[u]]$weight)
          if (is.null(BRT_tune) == FALSE){
            Tune_Frame[count, 1] <- i
            Tune_Frame[count, 2] <- j
            Tune_Frame[count, 3] <- BRT_tune$n.trees
            Tune_Frame[count, 4] <- BRT_tune$cv.statistics$deviance.mean
            Tune_Frame[count, 5] <- BRT_tune$self.statistics$discrimination
            Tune_Frame[count, 6] <- BRT_tune$cv.statistics$discrimination.mean
            Model_list[[count]] <- BRT_tune
            count <- count +1
          }
          if (is.null(BRT_tune)){
            Tune_Frame[count, 1] <- i
            Tune_Frame[count, 2] <- j
            Tune_Frame[count, 3] <- 1000
            Tune_Frame[count, 4] <- NA
            Tune_Frame[count, 5] <- NA
            Tune_Frame[count, 6] <- NA
            Model_list[[count]] <- NA
            count <- count +1
          }
        }
      }
      
      #Save all of the best model parameters and model
      colnames(Tune_Frame) <- c("Comp", "LR", "TreeNum", "Dev", "Train_AUC", "Test_AUC")
      Best_Comp <- Tune_Frame$Comp[which.min(Tune_Frame$Dev)]
      if (length(Best_Comp) == 0){ Best_Comp <- 4}
      Best_LR <- Tune_Frame$LR[which.min(Tune_Frame$Dev)]
      if (length(Best_LR) == 0){ Best_LR <- 0.001}
      Best_TreeNum <- Tune_Frame$TreeNum[which.min(Tune_Frame$Dev)]
      if (length(Best_TreeNum) == 0){ 
        Best_TreeNum <- 1000
        BRT_tune <- dismo::gbm.step(data = Kelp_Data, gbm.x = FFS_BRT$selectedvars, gbm.y = "Occurrence", site.weights = weight[[u]]$weight, tree.complexity = Best_Comp, learning.rate = Best_LR, bag.fraction = bag_frac, n.folds = (k-1), prev.stratify = TRUE, family = "bernoulli", n.trees = Best_TreeNum, step.size = 1, max.trees = 20000, tolerance.method = "fixed", tolerance = 1, plot.main = TRUE, fold.vector = foldmem)
        Best_TreeNum <- BRT_tune$n.trees
      }
      if (Best_TreeNum < 1000){ Best_TreeNum <- 1000}
      Best_Parameters <- list(Best_Comp, Best_LR, Best_TreeNum)
      
      #Fit a final model for this fold using the best parameters and list of ffs selected predictors
      BRT_model <- dismo::gbm.fixed(data = Kelp_Data, gbm.x = FFS_BRT$selectedvars, gbm.y = "Occurrence", site.weights = weight[[u]]$weight, tree.complexity = Best_Parameters[[1]], learning.rate = Best_Parameters[[2]], bag.fraction = bag_frac, family = "bernoulli", n.trees = Best_Parameters[[3]])
      
      #Calculate a testing AUC
      Test_Data$Predict <- predict.gbm(BRT_model, Test_Data, type = "response")
      roc.test <- pROC::roc_(data = Test_Data, response = "Occurrence", predictor = "Predict")
      auc.test <- auc(roc.test)
      
      #Put together a final output for this fold
      Final_df <- data.frame(Best_Comp, Best_LR, Best_TreeNum, auc.test)
      colnames(Final_df) <- c("Tree_Complexity", "Learning_Rate", "Tree_Number", "AUC")
      Output <- list(BRT_model, Final_df, FFS_BRT$selectedvars)
      Fold_Outputs[[u]] <- Output
    }
    return(Fold_Outputs)
  }
  return(BRT_Outputs)
}

#Tune glms using forward feature selection
Glm_ffs <- function(Kelp_Data, PA_num, k){
  #Make a list of k PA_num times
  klist <- list()
  for (i in 1:PA_num){
    klist[[i]] <- k
  }
  #Create a list of weights to be passed to the foreach loop
  weight_list <- list()
  for (i in 1:PA_num){
    fold_weights <- list()
    for (j in 1:k){
      fold_weights[[j]] <- Kelp_Weights(dplyr::filter(Kelp_Data[[i]], fold <= k & fold != j))
    }
    weight_list[[i]] <- fold_weights
  }
  
  #Loop through each PA dataset
  Glm_Outputs <- foreach::foreach(Data = Kelp_Data, k = klist, weight = weight_list, .packages = c("MASS", "caret", "terra", "tidyverse", "pROC", "CAST")) %dopar% {
    #set seed
    set.seed(53674)
    #Set up a list to hold the output for each fold
    Fold_Outputs <- list()
    for(u in 1:k){
      Kelp_Data <- Data %>% dplyr::filter(fold <=k) %>% dplyr::filter(fold != u)
      Test_Data <- Data %>% dplyr::filter(fold <=k) %>% dplyr::filter(fold == u)
      
      #create a vector for fold membership
      foldmem <- seq(1:1:length(Kelp_Data$fold))
      folds <- unique(Kelp_Data$fold)
      new_folds <- seq(1:1:(k-1))
      for (i in 1:length(Kelp_Data$fold)){
        for (j in 1:(k-1)){
          if (Kelp_Data$fold[[i]] == folds[j]){
            foldmem[i] <- new_folds[j]
          }
        }
      }
      
      #Setting up an index list for the folds in the caret model training
      index_list <- list()
      for (i in 1:(k-1)){
        index_list[[i]] <- which(foldmem == i)
      }
      
      #Setting up parameters for how my model is going to be fitted
      fitControl <- caret::trainControl(method = "cv",
                                        number = (k-1),
                                        indexOut = index_list,
                                        summaryFunction = defaultSummary)
      #setting a seed in case that matters
      set.seed(2024)
      #performing model selection by glmStepAIC I think I may want to use glmboost instead
      caret_model <- CAST::ffs(response = Kelp_Data$Occurrence, 
                               predictors = Kelp_Data[,2:(ncol(Kelp_Data)-2)], 
                               method = "glm", 
                               family = "binomial",
                               trControl = fitControl)
      
      #Create the final glm model using the above determined formula
      #Create a final formula using the selected variables
      selectedVars <- caret_model$selectedvars
      final_formula <- paste0("Occurrence~",selectedVars[1])
      for (i in 2: length(selectedVars)){
        final_formula <- paste0(final_formula,"+",selectedVars[i])
      }
      
      #fit the model
      caretmodel <- glm(as.formula(final_formula), data = Kelp_Data, weights = weight[[u]]$weight, family = binomial(link = "logit"))
      
      #Calculate final model AUC on the testing fold
      pred.caretModel <- predict(caretmodel, newdata = Test_Data, type = "response")
      roc.caretModel <- pROC::roc(Test_Data$Occurrence, pred.caretModel)
      auc.caretModel <- pROC::auc(roc.caretModel)
      
      Output <- list(caretmodel, auc.caretModel, caretmodel$formula)
      Fold_Outputs[[u]] <- Output
    }
    return(Fold_Outputs)
  }
  return(Glm_Outputs)
}

#FUNCTIONS FOR MODEL EVALUATION, PREDICTION, AND INTERPRETATION

#Create final ensembles of BRTs and Glms, calculate metrics of model overfitting (Omission Error with a 10% omission threshold, and AUCdiff) and discriminatory ability (AUC), compare to null models.
#First create a dataframe of environmental conditions in cells within the survey buffer to be used when making random draws for null models
Survey_Enviro_Layers <- Enviro_Layers %>% terra::mask(Survey_Buffer)
Survey_Enviro_df <- terra::as.data.frame(Survey_Enviro_Layers) %>% na.omit()

#Now create the function to evaluate models with respect to null models 
Model_Eval <- function(Kelp_BRTs, Kelp_Glms, Kelp_Data, PA_num, k, Survey_Enviro_df){
  #create a list of k that is PA_num long ,and a list of Survey_Enviro_df
  
  k_list <- list()
  Enviro_list <- list()
  for (i in 1:PA_num){
    k_list[[i]] <- k
    Enviro_list[[i]] <- Survey_Enviro_df
  }
  
  #for each PA dataset determine AUC, AUCdiff and omission error on the testing data given a 10% cutoff on the training data
  Eval_Outputs <- foreach::foreach(BRTs = Kelp_BRTs, Glms = Kelp_Glms, Data = Kelp_Data, k = k_list, .packages = c("tidyverse", "pROC", "gbm")) %dopar%{
    set.seed(2303)
    #Separate the testing and training data (final fold that has yet to be used ever)
    Test_Data <- Data %>% dplyr::filter(fold > k)
    Train_Data <- Data %>% dplyr::filter(fold <= k)
    #Create a dataframe to hold CV level predictions
    Test_Pred <- data.frame(seq(from = 0, to = 0, length = nrow(Test_Data)))
    Train_Pred <- data.frame(seq(from = 0, to = 0, length = nrow(Train_Data)))
    
    #for each of the k models predict onto the testing data and training data combining BRT and glm predictions using model AUC values
    for (i in 1:k){
      BRT_Pred_Test <- predict.gbm(BRTs[[i]][[1]], Test_Data, type = "response")
      GLM_Pred_Test <- predict.glm(Glms[[i]][[1]], Test_Data, type = "response")
      BRT_Pred_Train <- predict.gbm(BRTs[[i]][[1]], Train_Data, type = "response")
      GLM_Pred_Train <- predict.glm(Glms[[i]][[1]], Train_Data, type = "response")
      BRT_Weight <- as.numeric(BRTs[[i]][[2]]$AUC)/(as.numeric(BRTs[[i]][[2]]$AUC) + as.numeric(Glms[[i]][[2]]))
      GLM_Weight <- as.numeric(Glms[[i]][[2]])/(as.numeric(BRTs[[i]][[2]]$AUC) + as.numeric(Glms[[i]][[2]]))
      Test_Pred[,i] <- BRT_Weight*BRT_Pred_Test + GLM_Weight*GLM_Pred_Test
      Train_Pred[,i] <- BRT_Weight*BRT_Pred_Train + GLM_Weight*GLM_Pred_Train
    }
    
    #average predictions for all CV folds
    Test_Data$Predict <- rowMeans(Test_Pred)
    Train_Data$Predict <- rowMeans(Train_Pred)
    
    #Calculate a testing and training AUC and an AUCdiff
    roc_Test <- pROC::roc(Test_Data$Occurrence, Test_Data$Predict)
    auc_Test <- pROC::auc(roc_Test)
    roc_Train <- pROC::roc(Train_Data$Occurrence, Train_Data$Predict)
    auc_Train <- pROC::auc(roc_Train)
    AUCdiff <- auc_Train - auc_Test
    
    #Calculate the 10% omission error threshold for the training data 
    Train_Presence <- Train_Data %>% dplyr::filter(Occurrence == 1)
    Omission_10 <- as.numeric(quantile(Train_Presence$Predict, 0.1))
    Test_Presence <- Test_Data %>% dplyr::filter(Occurrence == 1)
    Omission_Error <- nrow(dplyr::filter(Test_Presence, Predict < Omission_10))/nrow(Test_Presence)
    
    #Create a dataframe containing AUC, AUCdiff, and Omission Error and return this
    Metrics <- data.frame(auc_Train, auc_Test, AUCdiff, Omission_Error)
    colnames(Metrics) <- c("AUC_Train", "AUC_Test", "AUCdiff", "OErr")
    return(Metrics)
  }
  
  #Create weights for the model training data
  weight_list <- list()
  for(i in 1:PA_num){
    fold_weights <- list()
    for (j in 1:k){
      fold_weights[[j]] <- Kelp_Weights(dplyr::filter(Kelp_Data[[i]], fold <= k & fold != j))
    }
    weight_list[[i]] <- fold_weights
  }
  
  #Create null models using the same parameters and randomly drawn presence points for the enviro_buffer dataframe (same background points)
  Null_Outputs <- foreach::foreach(BRTs = Kelp_BRTs, Glms = Kelp_Glms, Data = Kelp_Data, k = k_list, Enviro_df = Enviro_list, weight = weight_list, .packages = c("tidyverse", "pROC", "gbm", "dismo")) %dopar% {
    #set seed 
    set.seed(865)
    #Set up a dataframe to hold all of the evaluation metrics for the null models
    Null_metrics <- data.frame(0,0,0,0)
    colnames(Null_metrics) <- c("AUC_Train", "AUC_Test", "AUCdiff", "OErr")
    #Separate the testing and training data (final fold that has yet to be used ever)
    Test_Data <- Data %>% dplyr::filter(fold > k)
    Other_Data <- Data %>% dplyr::filter(fold <= k)
    for (j in 1:1000){ #CODEEDIt for the number of null models to run
      #perform a random pull from the environmental dataframe for each presence point
      Use_Data <- Other_Data
      for (i in 1:nrow(Use_Data)){
        if (Use_Data$Occurrence[i] == 1){
          set.seed(313*j+round(46*i))
          randnum <- sample(seq_len(nrow(Enviro_df)), size = 1)
          print(randnum)
          Use_Data[i, 2:(ncol(Use_Data)-1)] <- Enviro_df[randnum,]
        }
      }
      Train_Data <- Use_Data
      
      #Create a dataframe to hold CV level predictions
      Test_Pred <- data.frame(seq(from = 0, to = 0, length = nrow(Test_Data)))
      Train_Pred <- data.frame(seq(from = 0, to = 0, length = nrow(Train_Data)))
      
      #For each cv fold fit a null model BRT and Glm and calculate evaluation metrics
      for (i in 1:k){
        set.seed(round(46*i))
        Fit_Data <- dplyr::filter(Train_Data, fold != i)
        .GlobalEnv$fit_weight <- weight[[i]]$weight
        null_glm <- glm(as.formula(Glms[[i]][[3]]), data = Fit_Data, weights = fit_weight, family = binomial(link = "logit"))
        null_BRT <- dismo::gbm.fixed(data = Fit_Data, gbm.x = BRTs[[i]][[3]], gbm.y = "Occurrence", site.weights = fit_weight, tree.complexity = BRTs[[i]][[2]]$Tree_Complexity, learning.rate = BRTs[[i]][[2]]$Learning_Rate, bag.fraction = 0.5, family = "bernoulli", n.trees = BRTs[[i]][[2]]$Tree_Number)
        BRT_Pred_Test <- predict.gbm(null_BRT, Test_Data, type = "response")
        GLM_Pred_Test <- predict.glm(null_glm, Test_Data, type = "response")
        BRT_Pred_Train <- predict.gbm(null_BRT, Train_Data, type = "response")
        GLM_Pred_Train <- predict.glm(null_glm, Train_Data, type = "response")
        BRT_Weight <- as.numeric(BRTs[[i]][[2]]$AUC)/(as.numeric(BRTs[[i]][[2]]$AUC) + as.numeric(Glms[[i]][[2]]))
        GLM_Weight <- as.numeric(Glms[[i]][[2]])/(as.numeric(BRTs[[i]][[2]]$AUC) + as.numeric(Glms[[i]][[2]]))
        Test_Pred[,i] <- BRT_Weight*BRT_Pred_Test + GLM_Weight*GLM_Pred_Test
        Train_Pred[,i] <- BRT_Weight*BRT_Pred_Train + GLM_Weight*GLM_Pred_Train
      }
      #average predictions for all CV folds
      Test_Data$Predict <- rowMeans(Test_Pred)
      Train_Data$Predict <- rowMeans(Train_Pred)
      
      #Calculate a testing and training AUC and an AUCdiff
      roc_Test <- pROC::roc(Test_Data$Occurrence, Test_Data$Predict)
      auc_Test <- pROC::auc(roc_Test)
      roc_Train <- pROC::roc(Train_Data$Occurrence, Train_Data$Predict)
      auc_Train <- pROC::auc(roc_Train)
      AUCdiff <- auc_Train - auc_Test
      
      #Calculate the 10% omission error threshold for the training data 
      Train_Presence <- Train_Data %>% dplyr::filter(Occurrence == 1)
      Omission_10 <- as.numeric(quantile(Train_Presence$Predict, 0.1))
      Test_Presence <- Test_Data %>% dplyr::filter(Occurrence == 1)
      Omission_Error <- nrow(dplyr::filter(Test_Presence, Predict < Omission_10))/nrow(Test_Presence)
      
      Null_metrics[j,1] <- auc_Train
      Null_metrics[j,2] <- auc_Test
      Null_metrics[j,3] <- AUCdiff
      Null_metrics[j,4] <- Omission_Error
    }
    return(Null_metrics)
  }
  return(list(Eval_Outputs, Null_Outputs))
}

#Function for creating a plot comparing real model evaluation metrics to the spread of those from null models
Eval_Plot <- function(Eval, PA_num){
  #combine all of the metrics into a single dataframe adding a column to denote which PA dataset they are associated with for both the actual models and the null models
  Model_metrics <- Eval[[1]][[1]]
  Null_metrics <- Eval[[2]][[1]]
  Null_metrics$nullnum <- seq(1:1:nrow(Null_metrics))
  Model_metrics$dataset <- 1
  Null_metrics$dataset <- 1
  for (i in 2:PA_num){
    Eval[[1]][[i]]$dataset <- i
    Eval[[2]][[i]]$nullnum <- seq(1:1:nrow(Eval[[2]][[i]]))
    Eval[[2]][[i]]$dataset <- i
    Model_metrics <- rbind(Model_metrics, Eval[[1]][[i]])
    Null_metrics <- rbind(Null_metrics, Eval[[2]][[i]])
  }
  
  #Ensure dataframe structures are fine to be pivoted
  Model_metrics$AUC_Train <- as.numeric(Model_metrics$AUC_Train)
  Model_metrics$AUC_Test <- as.numeric(Model_metrics$AUC_Test)
  #pivot the dataframes longer for plotting
  Model_metrics <- Model_metrics %>% pivot_longer(values_to = "Value", names_to = "Metric", cols = c("AUC_Train", "AUC_Test", "AUCdiff", "OErr"))
  Null_metrics <- Null_metrics %>% pivot_longer(values_to = "Value", names_to = "Metric", cols = c("AUC_Train", "AUC_Test", "AUCdiff", "OErr"))
  Model_metrics$Metric <- factor(Model_metrics$Metric, levels = c("AUC_Train", "AUC_Test", "AUCdiff", "OErr"))
  Null_metrics$Metric <- factor(Null_metrics$Metric, levels = c("AUC_Train", "AUC_Test", "AUCdiff", "OErr"))
  
  #Take my eval outputs and null outputs and create a plot that compares the distribution of null model values to the values of the actual model for each metric and each PA dataset
  Model_Eval_Plot <- ggplot() + geom_boxplot(data = Null_metrics, aes(x = Metric, y = Value, fill = Metric)) + scale_fill_manual(values = c("#613f74", "#91B3B6", "#F4E76E", "#EDAF97"), labels = c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error")) + geom_point(data = Model_metrics, aes(x = Metric, y = Value), colour = "#e6360F", size = 2.5) + facet_wrap(vars(dataset), nrow = 2) + xlab("Evaluation Metric") + ylab("Value") + theme_classic() + guides(x.sec = "axis", y.sec = "axis")+ theme(axis.line.y.left = element_line(size = 0.75, color = "black"), axis.line.y.right = element_line(size = 0.75, color = "black"), axis.line.x.top = element_line(size = 0.75, color = "black"), axis.line.x.bottom = element_line(size = 0.75, color = "black"),axis.ticks.x.top = element_blank(), axis.ticks.x.bottom = element_blank(), axis.ticks.y.right = element_blank(), axis.text.x.top = element_blank(), axis.text.y.right = element_blank()) + theme(legend.position = "bottom", legend.justification = "center") + theme(axis.text.x = element_blank(), axis.title.x = element_blank())+ theme(axis.text = element_text(size=14), axis.title = element_text(size = 16), legend.text = element_text(size = 14), legend.title = element_text(size = 16), strip.text.x = element_text(size = 12))
  
  #Create null metric averages across all PA datasets
  PA_Null_metrics <- Null_metrics %>% dplyr::group_by(nullnum, Metric) %>% dplyr::summarise(Avg_Value = mean(Value))
  
  levels(Model_metrics$Metric) <- c("Training AUC", "Testing AUC", "AUC difference", "Omission Error")
  levels(PA_Null_metrics$Metric) <- c("Training AUC", "Testing AUC", "AUC difference", "Omission Error")
  
  #Same but not wrapped by PA-dataset
  Overall_Model_Eval_Plot <- ggplot() + geom_boxplot(data = PA_Null_metrics, aes(x = Metric, y = Avg_Value, fill = Metric)) + scale_fill_manual(values = c("#613f74", "#91B3B6", "#F4E76E", "#EDAF97"), labels = c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error")) + stat_summary(data = Model_metrics, aes(x = Metric, y = Value), fun.y = mean, geom = "point", colour = "#e6360F", size = 3) + xlab("Evaluation Metric") + ylab("Value") + theme_classic() + guides(x.sec = "axis", y.sec = "axis")+ theme(axis.line.y.left = element_line(size = 0.75, color = "black"), axis.line.y.right = element_line(size = 0.75, color = "black"), axis.line.x.top = element_line(size = 0.75, color = "black"), axis.line.x.bottom = element_line(size = 0.75, color = "black"),axis.ticks.x.top = element_blank(), axis.ticks.x.bottom = element_blank(), axis.ticks.y.right = element_blank(), axis.text.x.top = element_blank(), axis.text.y.right = element_blank()) + theme(legend.position = "none", legend.justification = "center") + theme(axis.text = element_text(size=8), axis.title = element_text(size = 12))
  
  return(list(Model_Eval_Plot, Overall_Model_Eval_Plot))
}

Effect_Size_Plot <- function(Eval, PA_num){
  #for each PA dataset calculate the average value and standard deviation of each metric for null models and then the standardized effect size of all null and real models for each metric. Determine the 95% upper quantile for standardized effect size for AUCtrain and AUCtest, and the lower 5% quantile for AUCdiff and OErr and return these as well as the effect sizes for the real models
  SES_Output <- foreach::foreach(Model = Eval[[1]], Null = Eval[[2]]) %dopar% {
    #Calculate the mean and standard deviation of all evaluation metrics for the null models
    AUCtrain_avg <- mean(Null$AUC_Train)
    AUCtrain_stdev <- stats::sd(Null$AUC_Train)
    AUCtest_avg <- mean(Null$AUC_Test)
    AUCtest_stdev <- stats::sd(Null$AUC_Test)
    AUCdiff_avg <- mean(Null$AUCdiff)
    AUCdiff_stdev <- stats::sd(Null$AUCdiff)
    OErr_avg <- mean(Null$OErr)
    OErr_stdev <- stats::sd(Null$OErr)
    
    #Calculate the standardized effect sizes for each null model
    for (i in 1:nrow(Null)){
      Null$SES_AUC_Train[i] <- (Null$AUC_Train[i] - AUCtrain_avg)/AUCtrain_stdev
      Null$SES_AUC_Test[i] <- (Null$AUC_Test[i] - AUCtest_avg)/AUCtest_stdev
      Null$SES_AUCdiff[i] <- (Null$AUCdiff[i] - AUCdiff_avg)/AUCdiff_stdev
      Null$SES_OErr[i] <- (Null$OErr[i] - OErr_avg)/OErr_stdev
    }
    
    #Calculate the standardized effect sizes for each real model
    Model$SES_AUC_Train <- (Model$AUC_Train - AUCtrain_avg)/AUCtrain_stdev
    Model$SES_AUC_Test <- (Model$AUC_Test - AUCtest_avg)/AUCtest_stdev
    Model$SES_AUCdiff <- (Model$AUCdiff - AUCdiff_avg)/AUCdiff_stdev
    Model$SES_OErr <- (Model$OErr - OErr_avg)/OErr_stdev
    
    #Calculate the 95 or 5% quantiles in the null metrics effect sizes and add these to the model dataframe
    Model$AUC_Train95 <- quantile(Null$SES_AUC_Train, 0.95)
    Model$AUC_Test95 <- quantile(Null$SES_AUC_Test, 0.95)
    Model$AUCdiff5 <- quantile(Null$SES_AUCdiff, 0.05)
    Model$OErr5 <- quantile(Null$SES_OErr, 0.05)
    return(Model)
  }
  
  #combine all of the model metrics into a single dataframe add a column for dataset and pivot longer for plotting
  Model_metrics <- SES_Output[[1]]
  Model_metrics$dataset <- 1
  for (i in 2:PA_num){
    SES_Output[[i]]$dataset <- i
    Model_metrics <- rbind(Model_metrics, SES_Output[[i]])
  }
  
  #pull out the SES values and pivot them longer
  Model_SES <- Model_metrics %>% dplyr::select(SES_AUC_Train, SES_AUC_Test, SES_AUCdiff, SES_OErr, dataset)
  colnames(Model_SES) <- c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error", "dataset")
  Model_SES_long <- Model_SES %>% pivot_longer(!dataset, names_to = "Metric", values_to = "SES")
  #pull out the threshold values and pivot them longer
  Model_Thresholds <- Model_metrics %>% dplyr::select(AUC_Train95, AUC_Test95, AUCdiff5, OErr5, dataset)
  colnames(Model_Thresholds) <- c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error", "dataset")
  Model_Thresholds_long <- Model_Thresholds %>% pivot_longer(!dataset, names_to = "Metric", values_to = "Threshold")
  #Merge the dataframes
  Model_data <- merge(Model_SES_long, Model_Thresholds_long, by = c("dataset", "Metric"))
  Model_data$Metric <- factor(Model_data$Metric, levels = c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error"))
  
  #Create a plot to show how each metric compares to its threshold for each of the 10 PA datasets
  SES_Plot <- ggplot(Model_data) + geom_col(aes(x = Metric, y = SES, fill = Metric)) + geom_hline(aes(col = Metric, yintercept = Threshold), linetype = "longdash") + facet_wrap(vars(dataset), nrow = 2) + theme_classic() + scale_fill_manual(values = c("#613f74", "#91B3B6", "#F4E76E", "#EDAF97"), labels = c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error"))+ scale_colour_manual(values = c("#613f74", "#91B3B6", "#F4E76E", "#EDAF97"), labels = c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error")) + xlab("Evaluation Metric") + ylab("Standardized Effect Size") + guides(x.sec = "axis", y.sec = "axis")+ theme(axis.line.y.left = element_line(size = 0.75, color = "black"), axis.line.y.right = element_line(size = 0.75, color = "black"), axis.line.x.top = element_line(size = 0.75, color = "black"), axis.line.x.bottom = element_line(size = 0.75, color = "black"),axis.ticks.x.top = element_blank(), axis.ticks.x.bottom = element_blank(), axis.ticks.y.right = element_blank(), axis.text.x.top = element_blank(), axis.text.y.right = element_blank()) + theme(legend.position = "bottom", legend.justification = "center") + theme(axis.text.x = element_blank(), axis.title.x = element_blank()) + theme(axis.text = element_text(size=14), axis.title = element_text(size = 16), legend.text = element_text(size = 14), legend.title = element_text(size = 16), strip.text.x = element_text(size = 12))
  
  #Create the same plot but for the all models and null models averaged across PA datasets
  #combine all of the metrics into a single dataframe adding a column to denote which PA dataset they are associated with for both the actual models and the null models
  Model_metrics <- Eval[[1]][[1]]
  Null_metrics <- Eval[[2]][[1]]
  Null_metrics$nullnum <- seq(1:1:nrow(Null_metrics))
  Model_metrics$dataset <- 1
  Null_metrics$dataset <- 1
  for (i in 2:PA_num){
    Eval[[1]][[i]]$dataset <- i
    Eval[[2]][[i]]$nullnum <- seq(1:1:nrow(Eval[[2]][[i]]))
    Eval[[2]][[i]]$dataset <- i
    Model_metrics <- rbind(Model_metrics, Eval[[1]][[i]])
    Null_metrics <- rbind(Null_metrics, Eval[[2]][[i]])
  }
  
  #Convert AUC values to numeric
  Model_metrics$AUC_Train <- as.numeric(Model_metrics$AUC_Train)
  Model_metrics$AUC_Test <- as.numeric(Model_metrics$AUC_Test)
  Null_metrics$AUC_Train <- as.numeric(Null_metrics$AUC_Train)
  Null_metrics$AUC_Test <- as.numeric(Null_metrics$AUC_Test)
  
  Model_metrics <- Model_metrics %>% pivot_longer(values_to = "Value", names_to = "Metric", cols = c("AUC_Train", "AUC_Test", "AUCdiff", "OErr"))
  Null_metrics <- Null_metrics %>% pivot_longer(values_to = "Value", names_to = "Metric", cols = c("AUC_Train", "AUC_Test", "AUCdiff", "OErr"))
  Model_metrics$Metric <- factor(Model_metrics$Metric, levels = c("AUC_Train", "AUC_Test", "AUCdiff", "OErr"))
  Null_metrics$Metric <- factor(Null_metrics$Metric, levels = c("AUC_Train", "AUC_Test", "AUCdiff", "OErr"))
  
  PA_Null_metrics <- Null_metrics %>% dplyr::group_by(nullnum, Metric) %>% dplyr::summarise(Avg_Value = mean(Value))
  PA_Model_metrics <- Model_metrics %>% dplyr::group_by(Metric) %>% dplyr::summarise(Avg_Value = mean(Value))
  
  Null <- PA_Null_metrics %>% tidyr::pivot_wider(names_from = Metric, values_from = Avg_Value)
  Model <- PA_Model_metrics %>% tidyr::pivot_wider(names_from = Metric, values_from = Avg_Value)
  
  #Calculate the mean and standard deviation of all evaluation metrics for the null models
  AUCtrain_avg <- mean(Null$AUC_Train)
  AUCtrain_stdev <- stats::sd(Null$AUC_Train)
  AUCtest_avg <- mean(Null$AUC_Test)
  AUCtest_stdev <- stats::sd(Null$AUC_Test)
  AUCdiff_avg <- mean(Null$AUCdiff)
  AUCdiff_stdev <- stats::sd(Null$AUCdiff)
  OErr_avg <- mean(Null$OErr)
  OErr_stdev <- stats::sd(Null$OErr)
  
  #Calculate the standardized effect sizes for each null model
  for (i in 1:nrow(Null)){
    Null$SES_AUC_Train[i] <- (Null$AUC_Train[i] - AUCtrain_avg)/AUCtrain_stdev
    Null$SES_AUC_Test[i] <- (Null$AUC_Test[i] - AUCtest_avg)/AUCtest_stdev
    Null$SES_AUCdiff[i] <- (Null$AUCdiff[i] - AUCdiff_avg)/AUCdiff_stdev
    Null$SES_OErr[i] <- (Null$OErr[i] - OErr_avg)/OErr_stdev
  }
  
  #Calculate the standardized effect sizes for each real model
  Model$SES_AUC_Train <- (Model$AUC_Train - AUCtrain_avg)/AUCtrain_stdev
  Model$SES_AUC_Test <- (Model$AUC_Test - AUCtest_avg)/AUCtest_stdev
  Model$SES_AUCdiff <- (Model$AUCdiff - AUCdiff_avg)/AUCdiff_stdev
  Model$SES_OErr <- (Model$OErr - OErr_avg)/OErr_stdev
  
  #Calculate the 95 or 5% quantiles in the null metrics effect sizes and add these to the model dataframe
  Model$AUC_Train95 <- quantile(Null$SES_AUC_Train, 0.95)
  Model$AUC_Test95 <- quantile(Null$SES_AUC_Test, 0.95)
  Model$AUCdiff5 <- quantile(Null$SES_AUCdiff, 0.05)
  Model$OErr5 <- quantile(Null$SES_OErr, 0.05)
  
  #pull out the SES values and pivot them longer
  PA_Model_SES <- Model %>% dplyr::select(SES_AUC_Train, SES_AUC_Test, SES_AUCdiff, SES_OErr)
  colnames(PA_Model_SES) <- c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error")
  PA_Model_SES_long <- PA_Model_SES %>% pivot_longer(names_to = "Metric", values_to = "SES", cols = everything())
  #pull out the threshold values and pivot them longer
  PA_Model_Thresholds <- Model %>% dplyr::select(AUC_Train95, AUC_Test95, AUCdiff5, OErr5)
  colnames(PA_Model_Thresholds) <- c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error")
  PA_Model_Thresholds_long <- PA_Model_Thresholds %>% pivot_longer(names_to = "Metric", values_to = "Threshold", cols = everything())
  #Merge the dataframes
  PA_Model_data <- merge(PA_Model_SES_long, PA_Model_Thresholds_long, by = c("Metric"))
  PA_Model_data$Metric <- factor(PA_Model_data$Metric, levels = c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error"))
  
  #Create a plot to show how each metric compares to its threshold for each of the 10 PA datasets
  PA_SES_Plot <- ggplot(PA_Model_data) + geom_col(aes(x = Metric, y = SES, fill = Metric)) + geom_hline(aes(col = Metric, yintercept = Threshold), linetype = "longdash") + theme_classic() + scale_fill_manual(values = c("#613f74", "#91B3B6", "#F4E76E", "#EDAF97"), labels = c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error"))+ scale_colour_manual(values = c("#613f74", "#91B3B6", "#F4E76E", "#EDAF97"), labels = c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error")) + xlab("Evaluation Metric") + ylab("Standardized Effect Size") + guides(x.sec = "axis", y.sec = "axis")+ theme(axis.line.y.left = element_line(size = 0.75, color = "black"), axis.line.y.right = element_line(size = 0.75, color = "black"), axis.line.x.top = element_line(size = 0.75, color = "black"), axis.line.x.bottom = element_line(size = 0.75, color = "black"),axis.ticks.x.top = element_blank(), axis.ticks.x.bottom = element_blank(), axis.ticks.y.right = element_blank(), axis.text.x.top = element_blank(), axis.text.y.right = element_blank()) + theme(legend.position = "none", legend.justification = "center") + theme(axis.text = element_text(size=8), axis.title = element_text(size = 12))
  
  return(list(SES_Plot, PA_SES_Plot))
}

#Function for creating the final model predictions and quantifying uncertainty in these
#Create a function for prediction and uncertainty quantification
Prediction <- function(BRTs, GLMs, Kelp_Data, Enviro_Layers, k, PA_num){
  #Create a list of k and the wrapped environmental layers PA_num times
  klist <- list()
  Envirolist <- list()
  for (i in 1:PA_num){
    klist[[i]] <- k
    Envirolist[[i]] <- terra::wrap(Enviro_Layers)
  }
  #for each PA dataset predict onto the study domain and quantify uncertainty in these predictions 
  Prediction_Outputs_W <- foreach::foreach(BRT = BRTs, Glm = GLMs, Data = Kelp_Data, Enviro_Layers_W = Envirolist, k = klist, .packages = c("tidyverse", "terra", "gbm", "dismo")) %dopar% {
    set.seed(34587)
    #Unwrap the environmental layers
    Enviro_Layers <- terra::unwrap(Enviro_Layers_W)
    #Set up a list to store predictions and uncertainty for each CV fold
    Predictions <- list()
    Data_Predictions <- data.frame(seq(from = 0, to = 0, length = nrow(Data)))
    Uncertainty <- list()
    #Loop through each CV fold and create predictions weighted by AUC of the two models, quantify prediction uncertainty for each CV fold
    for (i in 1:k){
      BRT_Spat_Preds <- terra::predict(Enviro_Layers, BRT[[i]][[1]], na.rm = TRUE, type = "response")
      GLM_Spat_Preds <- terra::predict(Enviro_Layers, Glm[[i]][[1]], na.rm = TRUE, type = "response")
      BRT_Data_Preds <- predict.gbm(BRT[[i]][[1]], Data, type = "response")
      GLM_Data_Preds <- predict.glm(Glm[[i]][[1]], Data, type = "response")
      BRT_Weight <- as.numeric(BRT[[i]][[2]]$AUC)/(as.numeric(BRT[[i]][[2]]$AUC) + as.numeric(Glm[[i]][[2]]))
      GLM_Weight <- as.numeric(Glm[[i]][[2]])/(as.numeric(BRT[[i]][[2]]$AUC) + as.numeric(Glm[[i]][[2]]))
      Predictions[[i]] <- BRT_Weight*BRT_Spat_Preds + GLM_Weight*GLM_Spat_Preds
      Data_Predictions[,i] <- BRT_Weight*BRT_Data_Preds + GLM_Weight*GLM_Data_Preds
      Uncertainty[[i]] <- terra::stdev(BRT_Spat_Preds, GLM_Spat_Preds) 
      gc()
    }
    
    #Create a raster stack of all the CV Predictions
    Pred_Stack <- terra::rast(Predictions)
    #Calculate the total average of predictions across all CVs
    Final_Pred <- terra::mean(Pred_Stack, na.rm = TRUE)
    #Calculate the CV uncertainty as st.dev
    CV_Error <- terra::stdev(Pred_Stack, na.rm = TRUE)
    
    gc()
    #Create a reaster stack of all the st.dev uncertainty estimates
    Err_Stack <- terra::rast(Uncertainty)
    #Calculate to overall method uncertainty by taking the average of st.dev between methods for each CV fold
    Method_Error <- terra::mean(Err_Stack, na.rm = TRUE)
    
    #Combine CV and Methodological error to create an average value of overall prediction uncertainty
    CVM_Error <- terra::mean(Method_Error, CV_Error)
    
    #Add a predictions column to the actual kelp data points
    Data$Predict <- rowMeans(Data_Predictions)
    
    #Determine the cutoff to have a 10% Omission error #CODEEDIT for the Omission Error Cutoff decided upon
    Pres_Data <- Data %>% dplyr::filter(Occurrence == 1)
    OErr_Cut <- quantile(Pres_Data$Predict, 0.1)
    #Create a binary layer of presence absence predictions based on this cuttoff
    Binary_Pred <- Final_Pred >= OErr_Cut
    
    #return a list of the wrapped predictions, CVM error, methodological error, and CV error for this PA dataset
    return(list(terra::wrap(Final_Pred), terra::wrap(CVM_Error), terra::wrap(CV_Error), terra::wrap(Method_Error), terra::wrap(Binary_Pred)))
  }
  gc()
  #Unwrap all of the outputs from the previous foreach loop
  Prediction_Outputs <- list()
  for (i in 1:PA_num){
    Prediction_Outputs[[i]] <- Unwrapper(Prediction_Outputs_W[[i]])
  }
  #Create a raster stack of all the predictions and CVM error for each PA dataset
  PA_preds <- Prediction_Outputs[[1]][[1]]
  CVM_Errors <- Prediction_Outputs[[1]][[2]]
  CV_Errors <- Prediction_Outputs[[1]][[3]]
  Method_Errors <- Prediction_Outputs[[1]][[4]]
  for (i in 2:PA_num){
    PA_preds <- c(PA_preds, Prediction_Outputs[[i]][[1]])
    CVM_Errors <- c(CVM_Errors, Prediction_Outputs[[i]][[2]])
    CV_Errors <- c(CV_Errors, Prediction_Outputs[[i]][[3]])
    Method_Errors <- c(Method_Errors, Prediction_Outputs[[i]][[4]])
  }
  #Average to get an overall final prediction 
  Overall_Pred <- terra::mean(PA_preds)
  #Take the standard deviation as the uncertainty associated with pseudo-absence generation
  PA_Err <- terra::stdev(PA_preds)
  
  #Take the mean of all CVM Errors, CV Errors, and Method Errors for the PA datasets
  CVM_Err_Mean <- terra::mean(CVM_Errors)
  CV_Err_Mean <- terra::mean(CV_Errors)
  Method_Err_Mean <- terra::mean(Method_Errors)
  #Take the mean of the above and the PA Error to determine the overall error seen in the final predictions
  Overall_Error <- terra::mean(Method_Err_Mean, CV_Err_Mean, PA_Err)
  #return a list containing overall predictions, overall error, Psedo-absence error, and a list of predictions and errors for each PA dataset
  return (list(Overall_Pred, Overall_Error, PA_Err, Prediction_Outputs, Method_Err_Mean, CV_Err_Mean, CVM_Err_Mean))
}

#Functions for determining the optimal theshold for turning likelihood of occurrence into a binary presence/absence prediction using ommission error/TSS
#Function for determining the optimal TSS and Omission Error cutoff
Optimize_Threshold <- function(Kelp_Data, BRT_list, GLM_list, PA_num, k){
  
  #Create an overall dataset for binary presence/absence prediction thresholds to be tuned off of
  Overall_Data <- Kelp_Data[[1]]
  for (i in 2:PA_num){
    Overall_Data <- rbind(Overall_Data, Kelp_Data[[i]])
  }
  
  #Make a list of this dataset and k PA_num times 
  klist <- list()
  Data_list <- list()
  for (i in 1:PA_num){
    klist[[i]] <- k
    Data_list[[i]] <- Overall_Data
  }
  
  #foreach PA set of models
  PA_Predictions <- foreach::foreach(BRT = BRT_list, Glm = GLM_list, Data = Data_list, k = klist, .packages = c("tidyverse", "gbm", "dismo")) %dopar% {
    #set seed
    set.seed(96732)
    #Set up a dataframe to store predictions for each CV fold
    Data_Predictions <- data.frame(seq(from = 0, to = 0, length = nrow(Data)))
    #Loop through each CV fold and create predictions weighted by AUC of the two models
    for (i in 1:k){
      BRT_Data_Preds <- predict.gbm(BRT[[i]][[1]], Data, type = "response")
      GLM_Data_Preds <- predict.glm(Glm[[i]][[1]], Data, type = "response")
      BRT_Weight <- as.numeric(BRT[[i]][[2]]$AUC)/(as.numeric(BRT[[i]][[2]]$AUC) + as.numeric(Glm[[i]][[2]]))
      GLM_Weight <- as.numeric(Glm[[i]][[2]])/(as.numeric(BRT[[i]][[2]]$AUC) + as.numeric(Glm[[i]][[2]]))
      Data_Predictions[,i] <- BRT_Weight*BRT_Data_Preds + GLM_Weight*GLM_Data_Preds
    }
    Predictions <- rowMeans(Data_Predictions)
    return(Predictions)
  }
  
  #Average the predictions from all PA models for further threshold tuning
  All_Predictions <- as.data.frame(PA_Predictions[[1]])
  for (i in 2:PA_num){
    All_Predictions[,i] <- PA_Predictions[[i]]
  }
  Threshold_Data <- Overall_Data
  Threshold_Data$Predict <- rowMeans(All_Predictions)
  
  #Calculate an overall model AUC just out of curiosity
  Test_Data <- Threshold_Data %>% dplyr::filter(fold == (k+1))
  Train_Data <- Threshold_Data %>% dplyr::filter(fold < (k+1))
  roc_Train <- pROC::roc(Train_Data$Occurrence, Train_Data$Predict)
  auc_Train <- pROC::auc(roc_Train)
  roc_Test <- pROC::roc(Test_Data$Occurrence, Test_Data$Predict)
  auc_Test <- pROC::auc(roc_Test)
  
  #Set up a dataframe to house TSS and Omission Error Values 
  TSS <- data.frame(seq(from = 0, to = 1, length.out = 1000),(0:0),(0:0))
  colnames(TSS) <- c("Threshold", "TSS", "OErr")
  
  #Now loop through a bunch of different potential thresholds and calculate TSS and omission error
  for (i in 1:length(TSS$Threshold)){
    Threshold_Data$Binary <- (Threshold_Data$Predict > TSS$Threshold[i])
    Threshold_Data$Binary <- as.numeric(Threshold_Data$Binary)
    TP <- nrow(dplyr::filter(Threshold_Data,as.factor(Threshold_Data$Occurrence) == 1 & as.factor(Threshold_Data$Binary) == 1))
    TN <- nrow(dplyr::filter(Threshold_Data,as.factor(Threshold_Data$Occurrence) == 0 & as.factor(Threshold_Data$Binary) == 0))
    FP <- nrow(dplyr::filter(Threshold_Data,as.factor(Threshold_Data$Occurrence) == 0 & as.factor(Threshold_Data$Binary) == 1))
    FN <- nrow(dplyr::filter(Threshold_Data,as.factor(Threshold_Data$Occurrence) == 1 & as.factor(Threshold_Data$Binary) == 0))
    TPR <- TP/(TP+FN)
    FPR <- FP/(TN+FP)
    TSS$TSS[i] <- TPR - FPR
    TSS$OErr[i] <- nrow(dplyr::filter(Threshold_Data, Occurrence == 1 & Predict < TSS$Threshold[i]))/nrow(dplyr::filter(Threshold_Data, Occurrence == 1))
  }
  
  #Create a plot of TSS and Omission Error vs threshold 
  Optimal_TSS_Threshold <- TSS$Threshold[which.max(TSS$TSS)]
  Max_TSS <- max(TSS$TSS)
  TSS_OErr <- TSS$OErr[which.max(TSS$TSS)]
  Optimal_OErr_Threshold <- TSS$Threshold[(length(TSS$OErr)-which.min(rev(TSS$OErr)))]
  OErr_TSS <- TSS$TSS[(length(TSS$OErr)-which.min(rev(TSS$OErr)))]
  Min_OErr <- min(TSS$OErr)
  TSS_Plot <- ggplot(TSS) + geom_line(aes(x = Threshold, y = TSS), size = 1, color = "#55C667FF")+ geom_line(aes(x = Threshold, y = OErr), size = 1, color = "#404788FF") + theme_cowplot()+ylab("TSS or Omission Error")+xlab("Threshold")+theme(legend.position = "none")+guides(x.sec = "axis", y.sec = "axis")+theme(axis.line.y.left = element_line(size = 0.75, color = "black"), axis.line.y.right = element_line(size = 0.75, color = "black"), axis.line.x.top = element_line(size = 0.75, color = "black"), axis.line.x.bottom = element_line(size = 0.75, color = "black"),axis.ticks.x.top = element_blank(), axis.ticks.y.right = element_blank(), axis.text.x.top = element_blank(), axis.text.y.right = element_blank()) + geom_vline(xintercept=Optimal_TSS_Threshold, size = 0.75, color = "#55C667FF", linetype = "longdash") + geom_vline(xintercept=Optimal_OErr_Threshold, size = 0.75, color = "#404788FF", linetype = "longdash") + ylim(0,1)
  
  #Generate and return output
  Output <- list(TSS_Plot, Optimal_TSS_Threshold, Optimal_OErr_Threshold, Threshold_Data, auc_Train, auc_Test, Max_TSS, OErr_TSS, Min_OErr, TSS_OErr, TSS)
  return(Output)
}

#Function to create a plot of the density of true and false negative predictions
Density_Plot <- function(Threshold_Data, Threshold){
  #Create a data frame for the plot
  Density_Plot_Frame <- Threshold_Data %>% dplyr::select(Occurrence, Predict)
  Density_Plot_Frame$Occurrence <- as.factor(Density_Plot_Frame$Occurrence)
  
  #Create a column that states whether something is a true or false positive or negative
  Density_Plot_Frame$Nature <- 0
  Density_Plot_Frame$Nature <- ifelse(Density_Plot_Frame$Occurrence == 0 & Density_Plot_Frame$Predict <= Threshold, "True Negative", ifelse(Density_Plot_Frame$Occurrence == 0 & Density_Plot_Frame$Predict > Threshold, "False Positive", ifelse(Density_Plot_Frame$Occurrence == 1 & Density_Plot_Frame$Predict > Threshold, "True Positive", ifelse(Density_Plot_Frame$Occurrence == 1 & Density_Plot_Frame$Predict <= Threshold, "False Negative", Density_Plot_Frame$Nature))))
  Density_Plot_Frame$Nature <- as.factor(Density_Plot_Frame$Nature)
  
  #Create the plot
  Density_Plot <- ggplot(Density_Plot_Frame) + geom_hline(yintercept = Threshold, color = "#5A5A5A", linetype = "longdash", size = 0.75) + geom_point(aes(x = Occurrence, y = Predict, colour = Nature), position = "jitter", pch = 19, size = 3, alpha = 0.5) + scale_color_manual(values = c("#FDE725FF", "#55C667FF", "#404788FF", "#238A8DFF")) + theme_cowplot() + xlab("Observed Presence (1) or Absence (0)") + ylab("Predicted Likelihood of Occurrence") + guides(x.sec = "axis", y.sec = "axis")+theme(axis.line.y.left = element_line(size = 0.75, color = "black"), axis.line.y.right = element_line(size = 0.75, color = "black"), axis.line.x.top = element_line(size = 0.75, color = "black"), axis.line.x.bottom = element_line(size = 0.75, color = "black"),axis.ticks.x.top = element_blank(), axis.ticks.y.right = element_blank(), axis.text.x.top = element_blank(), axis.text.y.right = element_blank()) + theme(legend.position = "bottom", legend.justification = "center", legend.title = element_blank())+ geom_violin(aes(x = Occurrence, y = Predict), color = "black", alpha = 0, size = 0.75) + theme(axis.text = element_text(size=14), axis.title = element_text(size = 16), legend.text = element_text(size = 16))
  
  return(Density_Plot)
}

#Function for averaging model residuals and aggregating to plot for inspection
Model_Residuals <- function(BRTs, GLMs, Training_Points, Enviro_Layers, k, PA_num){
  #Create a list of k PA_num times and the wrapped environmental layers PA_num times
  klist <- list()
  Envirolist <- list()
  for (i in 1:PA_num){
    klist[[i]] <- k
    Envirolist[[i]] <- terra::wrap(Enviro_Layers)
  }
  
  #for each PA dataset find the average model residuals
  PA_Residuals_W <- foreach::foreach(BRT = BRTs, Glm = GLMs, Data_W = Training_Points, Enviro_Layers_W = Envirolist, k = klist, .packages = c("terra", "tidyverse", "sf")) %dopar% {
    #unwrap the training points and environmental layers
    Data <- terra::unwrap(Data_W)
    Enviro_Layers <- terra::unwrap(Enviro_Layers_W)
    #Create a list to store CV residuals in
    CV_residuals <- list()
    #Calculate the average residuals for each CV fold
    for (i in 1:k){
      #Filter out the training points for each fold
      Points <- sf::st_as_sf(Data)
      Points <- Points %>% dplyr::filter(fold != i & fold <= k)
      #Add the residuals to these points
      Points$residuals <- rowMeans(data.frame(BRT[[i]][[1]]$residuals, Glm[[i]][[1]]$residuals))
      Points <- terra::vect(Points)
      Resid_rast <- terra::rasterize(Points, Enviro_Layers, field = "residuals", fun = "mean", na.rm = TRUE)
      CV_residuals[[i]] <- Resid_rast
    }
    #Create a raster stack of all the CV_residuals 
    Residual_Stack <- terra::rast(CV_residuals)
    #Calculate the total average residuals and aggregate for visual inspection
    Mean_Residuals <- terra::mean(Residual_Stack, na.rm = TRUE) %>% terra::aggregate(fact = 20, fun = "mean", na.rm = TRUE)
    #wrap the mean residuals
    Mean_Residuals_W <- terra::wrap(Mean_Residuals)
    return(Mean_Residuals_W)
  }
  
  #Unwrap the residual rasters from above
  PA_Residuals <- Unwrapper(PA_Residuals_W)
  #Create a raster stack of the PA residuals
  Residual_Stack <- terra::rast(PA_Residuals)
  #Determine the overall Mean_Residuals
  Mean_Residuals <- terra::mean(Residual_Stack, na.rm = TRUE)
  
  #Return a list of the overall mean residuals and a list of the mean residuals for each PA dataset
  return(list(Mean_Residuals, PA_Residuals))
}

#Function for creating a summary plot of the relative influence of each predictor in all k models of each type
RelInf_Plot <- function(BRT_list, GLM_list, Enviro_Layers, k, PA_num){
  #Create a list of k and the wrapped environmental layers PA_num times
  klist <- list()
  Envirolist <- list()
  for (i in 1:PA_num){
    klist[[i]] <- k
    Envirolist[[i]] <- terra::wrap(Enviro_Layers)
  }
  
  #for each PA dataset of models extract the relative influence of each predictor
  PA_Influence <- foreach::foreach(BRT = BRT_list, Glm = GLM_list, k = klist, Enviro_Layers_W = Envirolist, .packages = c("terra", "tidyverse")) %dopar% {
    #define the rowMin and rowMax functions
    rowMax <- function(data) as.data.frame(sapply(as.data.frame(t(data)), max, na.rm = TRUE))
    rowMin <- function(data) as.data.frame(sapply(as.data.frame(t(data)), min, na.rm = TRUE))
    
    #unwrap the enviro layers
    Enviro_Layers <- terra::unwrap(Enviro_Layers_W)
    
    #Create a dataframe to hold the relative influence for each variable present in the environmental layers for the BRTs
    BRT_RI_frame <- data.frame(names(Enviro_Layers))
    colnames(BRT_RI_frame) <- c("var")
    #For k-folds, loop through the BRT objects and pull values for the relative influence of each introducing an NA when the variable   isn't included in the model
    for (i in 1:k){
      RI <- as.data.frame(BRT[[i]][[1]]$contributions)
      BRT_RI_frame <- merge(BRT_RI_frame, RI, by = "var", all.x = TRUE)
    }
    
    #Take the min, mean, and max values of relative influence for the BRT models. Also determine the number of       models which include each variable
    BRT_RI <- as.data.frame(BRT_RI_frame$var)
    BRT_RI$Mean <- rowMeans(BRT_RI_frame[,2:(k+1)], na.rm = TRUE)
    BRT_RI$Min <- rowMin(BRT_RI_frame[,2:(k+1)])
    BRT_RI$Max <- rowMax(BRT_RI_frame[,2:(k+1)])
    BRT_RI$Num <- rowSums(!is.na(BRT_RI_frame[2:(k+1)]))
    BRT_RI$Type <- "BRT"
    colnames(BRT_RI) <- c("var", "mean", "min", "max", "num", "type")
    
    #Parse through the BRT dataframe and ensure any Inf, -Inf, and NaN values are set to zeros
    for (i in 1:nrow(BRT_RI)){
      for (j in 1:ncol(BRT_RI)){
        if (BRT_RI[i,j] == "-Inf" | BRT_RI[i,j] == "Inf" | BRT_RI[i,j] == "NaN"){
          BRT_RI[i,j] <- 0
        }
      }
    }
    
    #Create a dataframe to hold the relative influence for each variable present in the environmental layers for the GLMs
    GLM_RI_frame <- data.frame(names(Enviro_Layers))
    colnames(GLM_RI_frame) <- c("var")
    
    #For k-folds, loop through the GLM models and compute then store relative importance values using the drop one procedure and the   increase in residual deviance
    for (i in 1:k){
      #complete the drop one procedure to compute changes in residual deviance 
      dropone <- drop1(Glm[[i]][[1]])
      #set up a dataframe for storing change in residual deviance of each variable in the model
      devs <- data.frame(rownames(dropone[2:nrow(dropone),]))
      colnames(devs) <- c("var")
      #Compute the change in residual deviance for each variable
      devs$devchange <- dropone[2:nrow(dropone),2]-dropone[1,2]
      #Create a dataframe to hold the relative importance of each variable scaled to 100
      RI <- data.frame(devs$var)
      colnames(RI) <- "var"
      sumDev <- sum(devs$devchange)
      RI$rel.inf <-(devs$devchange/sumDev)*100
      GLM_RI_frame <- merge(GLM_RI_frame, RI, by = "var", all.x = TRUE)
    }
    
    #Take the min, mean, and max values of relative influence for the GLM models
    GLM_RI <- as.data.frame(GLM_RI_frame$var)
    GLM_RI$Mean <- rowMeans(GLM_RI_frame[,2:(k+1)], na.rm = TRUE)
    GLM_RI$Min <- rowMin(GLM_RI_frame[,2:(k+1)])
    GLM_RI$Max <- rowMax(GLM_RI_frame[,2:(k+1)])
    GLM_RI$Num <- rowSums(!is.na(GLM_RI_frame[2:(k+1)]))
    GLM_RI$type <- "GLM"
    colnames(GLM_RI) <- c("var", "mean", "min", "max", "num", "type")
    
    #Parse through the glm dataframe and ensure any Inf, -Inf, and NaN values are set to zeros
    for (i in 1:nrow(GLM_RI)){
      for (j in 1:ncol(GLM_RI)){
        if (GLM_RI[i,j] == "-Inf" | GLM_RI[i,j] == "Inf" | GLM_RI[i,j] == "NaN"){
          GLM_RI[i,j] <- 0
        }
      }
    }
    
    #Bind together the BRT and GLM RI data frames
    #First change the rownames for one of the dataframes
    rownames(GLM_RI) <- seq(from = (nrow(BRT_RI)+1), to = (nrow(BRT_RI)+nrow(GLM_RI)), length = nrow(GLM_RI))
    Overall_RI <- as.data.frame(rbind(as.matrix(BRT_RI), as.matrix(GLM_RI)))
    Overall_RI$var <- as.factor(Overall_RI$var)
    Overall_RI$type <- as.factor(Overall_RI$type)
    Overall_RI$mean <- as.numeric(Overall_RI$mean)
    Overall_RI$min <- as.numeric(Overall_RI$min)
    Overall_RI$max <- as.numeric(Overall_RI$max)
    Overall_RI$num <- as.numeric(Overall_RI$num)
    
    return(Overall_RI)
  }
  
  #Create a dataframe of all the relative influence values for each PA_dataset
  All_Influence <- PA_Influence[[1]]
  for (i in 2:PA_num){
    All_Influence <- rbind(All_Influence, PA_Influence[[i]])
  }
  Final_RI <- All_Influence %>% group_by(var, type) %>% dplyr::summarise(Mean = mean(mean, na.rm = TRUE), Max = mean(max, na.rm = TRUE), Min = mean(min, na.rm = TRUE), Num = sum(num, na.rm = TRUE)) 
  Final_RI <- dplyr::filter(Final_RI, Mean != 0)
  
  Final_RI_Sum <- Final_RI %>% dplyr::group_by(var) %>% dplyr::summarise(Max = max(Max), Num = sum(Num))
  
  #Create a bar plot for the relative influence of each variable where the bar is the average and error bars represent minimum and   maximum values of relative influence for each.
  RI_Plot <- ggplot(Final_RI) + geom_col(aes(x = Mean, y = reorder(var, Mean), fill = type), position = position_dodge2(padding = 0), width = 0.7, preserve = "total") + geom_text(data = Final_RI_Sum, aes(x = -15, y = var,label = paste0( "n = ",Num)), hjust = "left", size = 5) + theme_cowplot() + guides(x.sec = "axis", y.sec = "axis")+ theme(axis.line.y.left = element_line(size = 0.75, color = "black"), axis.line.y.right = element_line(size = 0.75, color = "black"), axis.line.x.top = element_line(size = 0.75, color = "black"), axis.line.x.bottom = element_line(size = 0.75, color = "black"),axis.ticks.x.top = element_blank(), axis.ticks.y.right = element_blank(), axis.text.x.top = element_blank(), axis.text.y.right = element_blank()) + xlab("Relative Influence") + ylab("Predictor Variable") + theme(legend.position = c(0.98,0.25), legend.justification = c("right","top"), legend.box.just = "right") + labs(fill = "Model Type") + geom_errorbar(aes(y = var, xmin = Min, xmax = Max, fill = type), position = position_dodge2(preserve = "total"), width = 0.7, size = 0.7) + scale_fill_manual(values = c("#404788FF", "#55C667FF")) + theme(axis.title = element_text(size = 20), axis.text = element_text(size = 18), legend.text = element_text(size = 18), legend.title = element_text(size = 20))
  RI_Plot
  
  return(list(RI_Plot, Final_RI))
}

#Functions for performing evaluation strip method
# Set up dataframes for performing the evaluation strip method for any kelp species 

#Calculate the means for each environmental variable
Enviro_Means <- colMeans(Enviro_df)
#Calculate the max and min for each variable
Enviro_Max <- colMax(Enviro_df)
Enviro_Min <- colMin(Enviro_df)

#Create a dataframe for prediction to occur onto for each of the predictor variables of interest.
#Set up a base dataframe
Evaluation_Strip_Base <- data.frame()
Evaluation_Strip_Base_Max <- data.frame()
Evaluation_Strip_Base_Min <- data.frame()
for (i in 1:1000){
  Evaluation_Strip_Base[i,1:ncol(Enviro_df)] <- Enviro_Means
  Evaluation_Strip_Base_Max[i,1:ncol(Enviro_df)] <- Enviro_Max
  Evaluation_Strip_Base_Min[i,1:ncol(Enviro_df)] <- Enviro_Min
}
#name the dataframe columns
colnames(Evaluation_Strip_Base) <- colnames(Enviro_df)
colnames(Evaluation_Strip_Base_Max) <- colnames(Enviro_df)
colnames(Evaluation_Strip_Base_Min) <- colnames(Enviro_df)

#Set up a dataframe where values ranging the full environmental conditions for each variable are stored
Evaluation_Strip_Range <- Evaluation_Strip_Base
for (i in 1:ncol(Evaluation_Strip_Range)){
  Evaluation_Strip_Range[,i] <- seq(from = Enviro_Min[i], to = Enviro_Max[i], length.out = 1000)
}

#Write a function to create evaluation strip predictions for each variable
ES_Predictions <- function(Enviro_df, Evaluation_Strip_Base, Evaluation_Strip_Base_Max, Evaluation_Strip_Base_Min, Evaluation_Strip_Range, BRT_list, GLM_list, k, PA_num){
  
  #Create a list of k, Enviro_df, Evaluation_Strip_Base, and Evaluation_Strip_Range PA_num times
  klist <- list()
  ESBlist <- list()
  ESBlist_Max <- list()
  ESBlist_Min <- list()
  ESRlist <- list()
  Envirolist <- list()
  for (i in 1:PA_num){
    klist[[i]] <- k
    ESBlist[[i]] <- Evaluation_Strip_Base
    ESBlist_Max[[i]] <- Evaluation_Strip_Base_Max
    ESBlist_Min[[i]] <- Evaluation_Strip_Base_Min
    ESRlist[[i]] <- Evaluation_Strip_Range
    Envirolist[[i]] <- Enviro_df
  }
  
  #for each PA set of models generate evaluation strip predictions
  ES_Output <- foreach::foreach(BRT = BRT_list, Glm = GLM_list, k = klist, Evaluation_Strip_Base = ESBlist, Evaluation_Strip_Base_Max = ESBlist_Max, Evaluation_Strip_Base_Min = ESBlist_Min, Evaluation_Strip_Range = ESRlist, Enviro_df = Envirolist, .packages = c("tidyverse", "gbm", "dismo")) %dopar% {
    #define the rowMin and rowMax functions
    rowMax <- function(data) as.data.frame(sapply(as.data.frame(t(data)), max, na.rm = TRUE))
    rowMin <- function(data) as.data.frame(sapply(as.data.frame(t(data)), min, na.rm = TRUE))
    
    #Create a dataframe to hold the mean evaluation strip predictions for each variable for BRTs and GLMs
    BRT_Evaluation_Strip_Mean_Predictions <- data.frame()
    BRT_Evaluation_Strip_Mean_Predictions[1:1000,1:ncol(Enviro_df)] <- 0
    GLM_Evaluation_Strip_Mean_Predictions <- data.frame()
    GLM_Evaluation_Strip_Mean_Predictions[1:1000,1:ncol(Enviro_df)] <- 0
    #rename prediction columns by the variable changed
    colnames(BRT_Evaluation_Strip_Mean_Predictions) <- colnames(Enviro_df)
    colnames(GLM_Evaluation_Strip_Mean_Predictions) <- colnames(Enviro_df)
    #Create a dataframe to hold the max evaluation strip predictions for each variable for BRTs and GLMs
    BRT_Evaluation_Strip_Max_Predictions <- data.frame()
    BRT_Evaluation_Strip_Max_Predictions[1:1000,1:ncol(Enviro_df)] <- 0
    GLM_Evaluation_Strip_Max_Predictions <- data.frame()
    GLM_Evaluation_Strip_Max_Predictions[1:1000,1:ncol(Enviro_df)] <- 0
    #rename prediction columns by the variable changed
    colnames(BRT_Evaluation_Strip_Max_Predictions) <- colnames(Enviro_df)
    colnames(GLM_Evaluation_Strip_Max_Predictions) <- colnames(Enviro_df)
    #Create a dataframe to hold the min evaluation strip predictions for each variable for BRTs and GLMs
    BRT_Evaluation_Strip_Min_Predictions <- data.frame()
    BRT_Evaluation_Strip_Min_Predictions[1:1000,1:ncol(Enviro_df)] <- 0
    GLM_Evaluation_Strip_Min_Predictions <- data.frame()
    GLM_Evaluation_Strip_Min_Predictions[1:1000,1:ncol(Enviro_df)] <- 0
    #rename prediction columns by the variable changed
    colnames(BRT_Evaluation_Strip_Min_Predictions) <- colnames(Enviro_df)
    colnames(GLM_Evaluation_Strip_Min_Predictions) <- colnames(Enviro_df)
    
    #loop through all of the variables keeping the rest at mean, max, or min values
    for (i in 1:ncol(BRT_Evaluation_Strip_Mean_Predictions)){
      #set up the dataframes for each variable iteration
      #Mean
      ES_Predictors <- Evaluation_Strip_Base
      ES_Predictors[,i] <- Evaluation_Strip_Range[,i]
      #Max
      ES_Predictors_Max <- Evaluation_Strip_Base_Max
      ES_Predictors_Max[,i] <- Evaluation_Strip_Range[,i]
      #Min
      ES_Predictors_Min <- Evaluation_Strip_Base_Min
      ES_Predictors_Min[,i] <- Evaluation_Strip_Range[,i]
      #set up a dataframe to hold all of the prediction outputs for BRTs and GLMs
      #Mean
      BRT_ES <- data.frame(matrix(NA, nrow=1000, ncol = k))
      GLM_ES <- data.frame(matrix(NA, nrow=1000, ncol = k))
      #Max
      BRT_ES_Max <- data.frame(matrix(NA, nrow=1000, ncol = k))
      GLM_ES_Max <- data.frame(matrix(NA, nrow=1000, ncol = k))
      #Min
      BRT_ES_Min <- data.frame(matrix(NA, nrow=1000, ncol = k))
      GLM_ES_Min <- data.frame(matrix(NA, nrow=1000, ncol = k))
      #loop through each of the model folds and predict to this round of ES predictors
      for (j in 1:k){
        if (colnames(BRT_Evaluation_Strip_Mean_Predictions)[i] %in% BRT[[j]][[1]]$var.names){
          BRT_ES[,j] <- predict.gbm(BRT[[j]][[1]], ES_Predictors, type = "response")
          BRT_ES_Max[,j] <- predict.gbm(BRT[[j]][[1]], ES_Predictors_Max, type = "response")
          BRT_ES_Min[,j] <- predict.gbm(BRT[[j]][[1]], ES_Predictors_Min, type = "response")
        }
        if (colnames(GLM_Evaluation_Strip_Mean_Predictions)[i] %in% colnames(Glm[[j]][[1]]$model)){
          GLM_ES[,j] <- predict.glm(Glm[[j]][[1]], ES_Predictors, type = "response")
          GLM_ES_Max[,j] <- predict.glm(Glm[[j]][[1]], ES_Predictors_Max, type = "response")
          GLM_ES_Min[,j] <- predict.glm(Glm[[j]][[1]], ES_Predictors_Min, type = "response")
        }
      }
      #Save the mean, min, and max of the predictions for each variable to the previously created dataframes
      
      BRT_Evaluation_Strip_Mean_Predictions[,i] <- rowMeans(cbind(BRT_ES, BRT_ES_Max, BRT_ES_Min), na.rm = TRUE)
      BRT_Evaluation_Strip_Max_Predictions[,i] <- rowMax(cbind(BRT_ES, BRT_ES_Max, BRT_ES_Min))
      BRT_Evaluation_Strip_Min_Predictions[,i] <- rowMin(cbind(BRT_ES, BRT_ES_Max, BRT_ES_Min))
      GLM_Evaluation_Strip_Mean_Predictions[,i] <- rowMeans(cbind(GLM_ES, GLM_ES_Max, GLM_ES_Min), na.rm = TRUE)
      GLM_Evaluation_Strip_Max_Predictions[,i] <- rowMax(cbind(GLM_ES, GLM_ES_Max, GLM_ES_Min))
      GLM_Evaluation_Strip_Min_Predictions[,i] <- rowMin(cbind(GLM_ES, GLM_ES_Max, GLM_ES_Min))
      
    }
    
    #Combine dataframes of for BRTs and GLMs with an added column to specify the type of model the prediction comes from
    BRT_Evaluation_Strip_Min_Predictions$type <- "BRT"
    BRT_Evaluation_Strip_Max_Predictions$type <- "BRT"
    BRT_Evaluation_Strip_Mean_Predictions$type <- "BRT"
    GLM_Evaluation_Strip_Min_Predictions$type <- "GLM"
    GLM_Evaluation_Strip_Max_Predictions$type <- "GLM"
    GLM_Evaluation_Strip_Mean_Predictions$type <- "GLM"
    Evaluation_Strip_Mean_Predictions <- rbind(BRT_Evaluation_Strip_Mean_Predictions, GLM_Evaluation_Strip_Mean_Predictions)
    Evaluation_Strip_Max_Predictions <- rbind(BRT_Evaluation_Strip_Max_Predictions, GLM_Evaluation_Strip_Max_Predictions)
    Evaluation_Strip_Min_Predictions <- rbind(BRT_Evaluation_Strip_Min_Predictions, GLM_Evaluation_Strip_Min_Predictions)
    #Parse through the dataframes and ensure any Inf, -Inf, and NaN values are set to NA
    for (i in 1:nrow(Evaluation_Strip_Mean_Predictions)){
      for (j in 1:(ncol(Evaluation_Strip_Mean_Predictions)-1)){
        if (Evaluation_Strip_Mean_Predictions[i,j] == "-Inf" | Evaluation_Strip_Mean_Predictions[i,j] == "Inf" | Evaluation_Strip_Mean_Predictions[i,j] == "NaN"){
          Evaluation_Strip_Mean_Predictions[i,j] <- NA
        }
        if (Evaluation_Strip_Max_Predictions[i,j] == "-Inf" | Evaluation_Strip_Max_Predictions[i,j] == "Inf" | Evaluation_Strip_Max_Predictions[i,j] == "NaN"){
          Evaluation_Strip_Max_Predictions[i,j] <- NA
        }
        if (Evaluation_Strip_Min_Predictions[i,j] == "-Inf" | Evaluation_Strip_Min_Predictions[i,j] == "Inf" | Evaluation_Strip_Min_Predictions[i,j] == "NaN"){
          Evaluation_Strip_Min_Predictions[i,j] <- NA
        }
      }
    }
    
    #return a list of average, max, and min evaluation strip predictions for each PA datasets cross-validated set of models
    return(list(Evaluation_Strip_Mean_Predictions, Evaluation_Strip_Max_Predictions ,Evaluation_Strip_Min_Predictions))
  }
  
  #Take the outputs from each PA dataset, combine, and calculate average, average-max, and average-min ES predictions
  ES_Mean_Preds <- data.frame()
  ES_Mean_Preds[1:2000,1:ncol(Enviro_df)] <- 0
  ES_Max_Preds <- data.frame()
  ES_Max_Preds[1:2000,1:ncol(Enviro_df)] <- 0
  ES_Min_Preds <- data.frame()
  ES_Min_Preds[1:2000,1:ncol(Enviro_df)] <- 0
  for (i in 1:ncol(Enviro_df)){
    Means <- data.frame()
    Means[1:2000, 1:PA_num] <- 0
    Maxes <- data.frame()
    Maxes[1:2000, 1:PA_num] <- 0
    Mins <- data.frame()
    Mins[1:2000, 1:PA_num] <- 0
    for (j in 1:PA_num){
      Means[ ,j] <- ES_Output[[j]][[1]][ ,i]
      Maxes[ ,j] <- ES_Output[[j]][[2]][ ,i]
      Mins[ ,j] <- ES_Output[[j]][[3]][ ,i]
    }
    ES_Mean_Preds[,i] <- rowMeans(Means, na.rm = TRUE)
    ES_Max_Preds[,i] <- rowMeans(Maxes, na.rm = TRUE)
    ES_Min_Preds[,i] <- rowMeans(Mins, na.rm = TRUE)
  }
  
  #Parse through the dataframes and ensure any Inf, -Inf, and NaN values are set to NA
  for (i in 1:nrow(ES_Mean_Preds)){
    for (j in 1:(ncol(ES_Mean_Preds))){
      if (ES_Mean_Preds[i,j] == "-Inf" | ES_Mean_Preds[i,j] == "Inf" | ES_Mean_Preds[i,j] == "NaN"){
        ES_Mean_Preds[i,j] <- NA
      }
      if (ES_Max_Preds[i,j] == "-Inf" | ES_Max_Preds[i,j] == "Inf" | ES_Max_Preds[i,j] == "NaN"){
        ES_Max_Preds[i,j] <- NA
      }
      if (ES_Min_Preds[i,j] == "-Inf" | ES_Min_Preds[i,j] == "Inf" | ES_Min_Preds[i,j] == "NaN"){
        ES_Min_Preds[i,j] <- NA
      }
    }
  }
  
  #Add back the type column to the outputs
  ES_Mean_Preds$type <- ES_Output[[1]][[1]]$type
  ES_Max_Preds$type <- ES_Output[[1]][[2]]$type
  ES_Min_Preds$type <- ES_Output[[1]][[3]]$type
  
  return(list(ES_Mean_Preds, ES_Max_Preds, ES_Min_Preds))
}

#Write a function to create my plot objects for the evaluation strip method
ES_Plot <- function(Mean_Predictions, Max_Predictions, Min_Predictions, Prediction_type, Predictor, Pred_name, Pred_max, Pred_min) {
  #Create a dataframe of the predictor being plotted and the predictions associated with it
  Plot_frame_BRT <- data.frame(Predictor, Mean_Predictions, Max_Predictions, Min_Predictions, Prediction_type) %>% dplyr::filter(Prediction_type == "BRT")
  Plot_frame_GLM <- data.frame(Predictor, Mean_Predictions, Max_Predictions, Min_Predictions, Prediction_type) %>% dplyr::filter(Prediction_type == "GLM")
  #Separate the data frame into what we actually have in predictor space vs what is extrapolation
  Low_Extrap_BRT <- Plot_frame_BRT %>% dplyr::filter(Predictor < Pred_min)
  High_Extrap_BRT <- Plot_frame_BRT %>% dplyr::filter(Predictor > Pred_max)
  Predictor_Space_BRT <- Plot_frame_BRT %>% dplyr::filter(Predictor >= Pred_min & Predictor <= Pred_max)
  Low_Extrap_GLM <- Plot_frame_GLM %>% dplyr::filter(Predictor < Pred_min)
  High_Extrap_GLM <- Plot_frame_GLM %>% dplyr::filter(Predictor > Pred_max)
  Predictor_Space_GLM <- Plot_frame_GLM %>% dplyr::filter(Predictor >= Pred_min & Predictor <= Pred_max)
  #Create a plot with dashed lines representing extrapolations outside of predictor space
  Hold_Plot <- ggplot(Plot_frame_BRT) + geom_line(data = Predictor_Space_BRT, aes(x = Predictor, y = Mean_Predictions), size = 1, color = "#301934")+ geom_line(data = Low_Extrap_BRT, aes(x = Predictor, y = Mean_Predictions), size = 1, color = "#301934", linetype = "twodash") + geom_line(data = High_Extrap_BRT, aes(x = Predictor, y = Mean_Predictions), size = 1, color = "#301934", linetype = "twodash") + geom_ribbon(data = Plot_frame_BRT, aes(x = Predictor, ymin = Min_Predictions, ymax = Max_Predictions), alpha = 0.3, fill = "#404788FF")+ geom_line(data = Predictor_Space_GLM, aes(x = Predictor, y = Mean_Predictions), size = 1, color = "#013220")+ geom_line(data = Low_Extrap_GLM, aes(x = Predictor, y = Mean_Predictions), size = 1, color = "#013220", linetype = "twodash") + geom_line(data = High_Extrap_GLM, aes(x = Predictor, y = Mean_Predictions), size = 1, color = "#013220", linetype = "twodash") + geom_ribbon(data = Plot_frame_GLM, aes(x = Predictor, ymin = Min_Predictions, ymax = Max_Predictions), alpha = 0.3, fill = "#55C667FF")+ theme_cowplot()+ylab("LO")+xlab(Pred_name)+theme(legend.position = "none")+guides(x.sec = "axis", y.sec = "axis")+theme(axis.line.y.left = element_line(size = 0.75, color = "black"), axis.line.y.right = element_line(size = 0.75, color = "black"), axis.line.x.top = element_line(size = 0.75, color = "black"), axis.line.x.bottom = element_line(size = 0.75, color = "black"),axis.ticks.x.top = element_blank(), axis.ticks.y.right = element_blank(), axis.text.x.top = element_blank(), axis.text.y.right = element_blank()) + theme(axis.title = element_text(size = 18), axis.text = element_text(size = 16), axis.text.x = element_text(angle = 90))
  return(Hold_Plot)
}

#Write a function to create my overall plot object for the evaluation strip method
ES_Combo_Plot <- function(ES_Predictions, Evaluation_Strip_Range, EnviroNames){
  
  #Create a list to hold all of the ES plots
  ES_Plots <- list()
  
  #Create all of the plots for my environmental variables by loop
  for (i in 1:(ncol(ES_Predictions[[1]])-1)){ 
    Enviro_ES_Plot <- ES_Plot(ES_Predictions[[1]][,i], ES_Predictions[[2]][,i], ES_Predictions[[3]][,i], ES_Predictions[[1]][,ncol(ES_Predictions[[1]])], Evaluation_Strip_Range[,i], EnviroNames[i], max(Evaluation_Strip_Range[,i]), min(Evaluation_Strip_Range[,i]))
    ES_Plots[[i]] <- Enviro_ES_Plot
  }
  return(ES_Plots)
}

#Write a single plot grid from all ES plots
ES_Full_Plot <- function(ES_Plots, ES_Data){
  n <- length(ES_Plots)
  Full_Plot <- plot_grid(ES_Plots[[1]], ES_Plots[[2]], ES_Plots[[3]], ES_Plots[[4]], ES_Plots[[5]], ES_Plots[[6]], ES_Plots[[7]], ES_Plots[[8]], ES_Plots[[9]], ES_Plots[[10]], ES_Plots[[11]], ES_Plots[[12]], ES_Plots[[13]], ES_Plots[[14]], ES_Plots[[15]], ES_Plots[[16]], ES_Plots[[17]], ES_Plots[[18]], ES_Plots[[19]], ES_Plots[[20]], ES_Plots[[21]], cowplot::get_legend(ggplot(ES_Data) + geom_col(aes(x = V1, y = V2, fill = type))+ scale_fill_manual(name = "Model Type", values = c("#404788FF","#55C667FF")) + theme(legend.title = element_text(size = 26), legend.text = element_text(size = 24))),  nrow = round(6)) #CODEEDIT
  return(Full_Plot)
}

#Function for creating masks for geographic and environmental extrapolation in the study region
Kelp_Masks <- function(Kelp_Data, Enviro_Layers, Predictor_list, Survey_Buffer, PA_num){
  Data <- Kelp_Data[[1]]
  for (i in 2:PA_num){
    Data <- rbind(Data, Kelp_Data[[i]])
  }
  Data <- Data %>% dplyr::select(all_of(Predictor_list))
  EMask <- mop::mop(m = Data[1:length(Predictor_list)], g = terra::subset(Enviro_Layers, Predictor_list), type = "simple", calculate_distance = FALSE, fix_NA = TRUE, percentage = 100, parallel = TRUE, n_cores = 4, progress_bar = TRUE)
  return(EMask$mop_simple)
}

#Functions to be used for plotting spatial model outputs
#Function to create map of a continuous spatial raster layer overlayed onto the BC Map
RC_Map <- function(RC_Layer, Legend_Label, layername, BC){
  RC_Plot <- ggplot(BC) + geom_sf() + geom_raster(data = RC_Layer, mapping = aes(x = x, y=y, fill = .data[[layername]])) + coord_sf(crs = st_crs(3005)) + annotation_scale(location = "bl", width_hint = 0.5) + annotation_north_arrow(location = "bl", which_north = "true", pad_x = unit(0.01, "in"), pad_y = unit(0.25, "in"), style = north_arrow_fancy_orienteering) + theme_cowplot() + xlim(c(1000000, 1300000)) + ylim(c(220000, 665000)) + scale_fill_continuous(type = "viridis", na.value = NA, name = Legend_Label , limits = c((round(minmax(RC_Layer)[1], digits = 2)-0.01),(round(minmax(RC_Layer)[2], digits = 2)+0.01)), breaks = c(round(minmax(RC_Layer)[1], digits = 2), round((minmax(RC_Layer)[1]+0.25*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1])), digits = 2),round((minmax(RC_Layer)[1]+0.5*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1])), digits = 2),round((minmax(RC_Layer)[1]+0.75*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1])), digits = 2), round(minmax(RC_Layer)[2], digits = 2)), labels = c(as.character(round(minmax(RC_Layer)[1], digits = 2)), as.character(round(minmax(RC_Layer)[1]+0.25*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1]), digits = 2)),as.character(round(minmax(RC_Layer)[1]+0.5*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1]), digits = 2)),as.character(round(minmax(RC_Layer)[1]+0.75*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1]), digits = 2)), as.character(round(minmax(RC_Layer)[2], digits = 2)))) + xlab(element_blank()) + ylab(element_blank()) + theme(legend.position = c(1,1), legend.title=element_text(size=11), legend.text = element_text(size=10), legend.text.align = 0, legend.title.align = 0, legend.justification = c("right","top"), legend.box.just = "right") + theme(panel.background = element_rect(fill = "#878c8c"))
  return(RC_Plot)
}

#Function to create a map of a discrete (2-value) raster layer overlayed onto the BC Map
RD_Map <- function(RD_Layer, Legend_Label, BC){
  Kelp_Points <- terra::as.points(RD_Layer)
  Kelp_df <- st_as_sf(Kelp_Points) %>% dplyr::mutate(x = sf::st_coordinates(.)[,1], y = sf::st_coordinates(.)[,2]) %>% st_drop_geometry() %>% dplyr::filter(mean == 1)
  RD_Plot <- ggplot(BC) + geom_sf() + geom_raster(data = RD_Layer, mapping = aes(x = x, y=y, fill = mean)) + coord_sf(crs = st_crs(3005)) + annotation_scale(location = "bl", width_hint = 0.5) + annotation_north_arrow(location = "bl", which_north = "true", pad_x = unit(0.01, "in"), pad_y = unit(0.25, "in"), style = north_arrow_fancy_orienteering) + theme_cowplot() + xlim(c(1000000, 1300000)) + ylim(c(220000, 665000))+ scale_fill_manual(values = c(NA,"#55C667FF"), na.value = NA, name = element_blank(), labels = c(Legend_Label,""), na.translate = F) + xlab(element_blank()) + ylab(element_blank()) + theme(legend.position = c(0.6,0.9), legend.title=element_text(size=11), legend.text = element_text(size=10), legend.text.align = 0, legend.title.align = 0) + theme(panel.background = element_rect(fill = "#878c8c"))+ geom_point(data = Kelp_df, aes(x=x, y=y), color = "#55C667FF", size = 0.1, alpha = 0)
  RD_Plot_Hist <- ggExtra::ggMarginal(RD_Plot, type = "histogram", fill = "#55C667FF", bins = 50)
  return(RD_Plot_Hist)
}

#Function for splitting polygons
split_poly <- function(sf_poly, n_areas) {
  # Create random points
  points_rnd <- st_sample(sf_poly, size = 10000)
  # k-means clustering
  points <- do.call(rbind, st_geometry(points_rnd)) %>%
    as_tibble() %>% setNames(c("lon","lat"))
  k_means <- kmeans(points, centers = n_areas)
  # Create voronoi polygons
  voronoi_polys <- dismo::voronoi(k_means$centers, ext = sf_poly)
  # Clip to sf_poly
  crs(voronoi_polys) <- crs(sf_poly)
  voronoi_sf <- st_as_sf(voronoi_polys)
  equal_areas <- st_intersection(voronoi_sf, sf_poly)
  equal_areas$area <- st_area(equal_areas)
  return(equal_areas)
}

RD_Map_2 <- function(BC_Coast, SS_Mask, BP){
  #Create a coastal buffer of 1km?
  Coastal_Buffer <- terra::buffer((BC_Coast%>% terra::mask(SS_Mask) %>% terra::crop(SS_Mask)), width = 1000)
  #Split into smaller segments
  Split_Coastal_Buffer <- split_poly(st_as_sf(Coastal_Buffer), 1000)
  
  #Sample BP into my coastal buffer
  Buffer_1 <- terra::extract(BP, terra::vect(Split_Coastal_Buffer), fun = "sum", bind = TRUE, na.rm = TRUE, touches = TRUE)
  Buffer_2 <- terra::extract((BP*0+1), terra::vect(Split_Coastal_Buffer), fun = "sum", bind = TRUE, na.rm = TRUE, touches = TRUE)
  Buffer_1$perc <- Buffer_1$mean/Buffer_2$mean
  
  #Create a map of the buffer
  Buffer_Map <- ggplot() + geom_sf(data = Buffer_1, aes(fill = perc, color = perc), linewidth = 2) + scale_fill_distiller(name = "Proportion of \nsuitable habitat", palette = "Greens", na.value = "transparent", guide = "colourbar", limits = c(0, 1), oob = scales::squish, direction = 1) + scale_color_distiller(name = "Proportion of \nsuitable habitat", palette = "Greens", na.value = "transparent", guide = "colourbar", limits = c(0, 1), oob = scales::squish, direction = 1) + geom_sf(data = BC_Coast, color = "#878c8c", fill = "#e5e5e5") + annotation_scale(location = "bl", width_hint = 0.5) + annotation_north_arrow(location = "bl", which_north = "true", pad_x = unit(0.01, "in"), pad_y = unit(0.25, "in"), style = north_arrow_fancy_orienteering) + theme_cowplot() + xlim(c(1000000, 1300000)) + ylim(c(200000, 665000)) + theme(legend.position = c(1,1), legend.title=element_text(size=11), legend.text = element_text(size=10), legend.text.align = 0, legend.title.align = 0, legend.justification = c("right","top"), legend.box.just = "right") + theme(panel.background = element_rect(fill = "#878c8c"))
  
  return(Buffer_Map)
}

#RUN THE NFAC MODEL

#Associate NFAC records with environmental conditions
NFAC_Data <- Enviro_Kelp(Enviro_Layers, NFAC_Points, PA_num)
NFAC_Data_W <- Wrapper(NFAC_Data)

gc()

#Spatially block the datasets for NFAC modeling with one extra spatial fold to be reserved for testing final models
NFAC_Blocking_Output <- Spat_Block(NFAC_Data_W, BC_Rast, k, PA_num, 30000, Enviro_Layers) #CODEEDIT to adjust block size for the species if needed
NFAC_Blocks <- NFAC_Blocking_Output[[1]]
NFAC_Fold_Plots <- NFAC_Blocking_Output[[2]]
NFAC_Blocks_W <- Wrapper(NFAC_Blocks)

gc()

#Save all the CV fold plots
for (i in 1:PA_num){
  ggsave2(filename = paste0("./Plots/CV_Plots/NFAC/NFAC_CV_", paste(i),".jpeg"), plot = NFAC_Fold_Plots[[i]], scale = 1, height = 200, width = 175, units = "mm")
}

gc()

#Turn all of the spatial data into sf dataframes for model training and testing
NFAC_df <- foreach::foreach(i = NFAC_Blocks_W, 
                          .packages = c("terra","dplyr", "sf")
) %dopar% {
  temp.spat <- terra::unwrap(i)
  temp.i <- sf::st_as_sf(temp.spat)
  return(temp.i)
}

#Put the sf dataframes through a process in which their presence data points are systematically redistributed to create a more even split amoung folds
NFAC_Blocks_R <- CV_redistribute(NFAC_df, PA_num, k, 50) #CODEEDIT to adjust the cutoff number of presence points above which a fold needs to have some redistributed for this species
#Turn the above back into a terra vector file and wrap it
NFAC_Blocks_2 <- list()
for (i in 1:PA_num){
  NFAC_Blocks_2[[i]] <- vect(NFAC_Blocks_R[[i]])
}
NFAC_Blocks_2_W <- Wrapper(NFAC_Blocks_2)

gc()

#Look at CAST plot outputs and adjust parameters for spatial blocking if needed
NFAC_CAST_outputs <- CV_pred_plot(NFAC_Blocks_2_W, Enviro_Layers, PA_num)

gc()

NFAC_CAST_plots <- CAST_Plot(NFAC_CAST_outputs, 10) #CODEEDIT
#Create a plotgrid of the above plots and save it
NFAC_CAST_plot <- plot_grid(NFAC_CAST_plots[[1]], NFAC_CAST_plots[[2]], NFAC_CAST_plots[[3]], NFAC_CAST_plots[[4]], NFAC_CAST_plots[[5]], NFAC_CAST_plots[[6]], NFAC_CAST_plots[[7]], NFAC_CAST_plots[[8]], NFAC_CAST_plots[[9]], NFAC_CAST_plots[[10]], cowplot::get_legend(ggplot() + geom_density(data = NFAC_CAST_outputs[[10]], aes(x = dist, fill = what), alpha = 0.4) + theme_classic() + scale_fill_manual(values = c("#404788FF", "#238A8DFF", "#FDE725FF"), name = "Compared features") + ylab("Density") + xlab("Distance in feature space")), nrow = 4) #CODEEDIT
ggsave2(filename = "./Plots/CAST_Plots/NFAC_CAST_Plot.jpeg", plot = NFAC_CAST_plot, scale = 1, height = 175, width = 175, units = "mm")

#Create dataframes from the spatial objects that will be used to train the models 
NFAC_model_df <- foreach::foreach(i = NFAC_Blocks_2_W, 
                                .packages = c("terra","dplyr")
) %dopar% {
  temp.spat <- terra::unwrap(i)
  temp.i <- terra::as.data.frame(temp.spat)
  return(temp.i)
}

#Write the blocked data to CSV files
for (i in 1:PA_num){
  write.csv(NFAC_model_df[[i]],paste0("./Generated_Data/PA_datasets/NFAC/NFAC_Blocks_", paste(i),".csv")) 
}

#Read in the blocked data from CSV files
NFAC_model_df <- list()
for (i in 1:PA_num){
  NFAC_model_df[[i]] <- read.csv(paste0("./Generated_Data/PA_datasets/NFAC/NFAC_Blocks_", paste(i),".csv")) %>% dplyr::select(-X)
}

#Summary table of how many presence points there is in each fold for each PA dataset
NFAC_Presence_Summary <- data.frame(seq(1:1:PA_num))
NFAC_Fold_Summary <- data.frame(seq(1:1:PA_num))
for (i in 1:PA_num){
  for (j in 1:(k+1)){
    NFAC_Presence_Summary[i,j] <- nrow(filter(NFAC_model_df[[i]], fold == j & Occurrence == 1))
    NFAC_Fold_Summary[i,j] <- nrow(filter(NFAC_model_df[[i]], fold == j))
  }
}

gc()

#Tune and fit models for each of the CV folds in each of the PA datasets
NFAC_BRTs_ffs <- BRT_ffs(NFAC_model_df, PA_num, k, 0.5, 0.001, 0.5)
gc()
#Tune and fit models for each of the CV folds in the PA datasets
NFAC_GLMs_ffs <- Glm_ffs(NFAC_model_df, PA_num, k)
gc()

# For the final ensembles of BRTs and Glms, calculate metrics of model overfitting (Omission Error with a 10% omission threshold, and AUCdiff) and discriminatory ability (AUC), compare to null models, and predict to the study area quantifying uncertainty and model residuals.
#Evaluate models and 1000 null models for comparison
#Evaluate models and 1000 null models for comparison
NFAC_Eval <- Model_Eval(NFAC_BRTs_ffs, NFAC_GLMs_ffs, NFAC_model_df, PA_num, k, Survey_Enviro_df)
#Save the model evaluation and null evaluation dataframes as CSV files
for (i in 1:PA_num){
  write.csv(NFAC_Eval[[1]][[i]],paste0("./Generated_Data/Evaluation_datasets/NFAC/NFAC_Eval_", paste(i),".csv"))
  write.csv(NFAC_Eval[[2]][[i]],paste0("./Generated_Data/Evaluation_datasets/NFAC/NFAC_Null_", paste(i),".csv"))
}
#Read back in the evaluation and null data and combine into the same form as the previous NFAC_Eval lists
NFAC_model_eval <- list()
NFAC_null_eval <- list()
for (i in 1:PA_num){
  NFAC_model_eval[[i]] <- read.csv(paste0("./Generated_Data/Evaluation_datasets/NFAC/NFAC_Eval_", paste(i),".csv")) %>% dplyr::select(-X)
  NFAC_null_eval[[i]] <- read.csv(paste0("./Generated_Data/Evaluation_datasets/NFAC/NFAC_Null_", paste(i),".csv")) %>% dplyr::select(-X)
}
NFAC_Eval <- list(NFAC_model_eval, NFAC_null_eval)

#Create and display the Model Evaluation Plot for NFAC
NFAC_Eval_Plot <- Eval_Plot(NFAC_Eval, PA_num)
NFAC_Eval_Plot[[1]]
ggsave2(filename = "./Plots/Eval_Plots/NFAC_Eval_Plot.jpeg", plot = NFAC_Eval_Plot[[1]], scale = 1, height = 150, width = 300, units = "mm")
NFAC_Eval_Plot[[2]]
ggsave2(filename = "./Plots/Eval_Plots/Overall_NFAC_Eval_Plot.jpeg", plot = NFAC_Eval_Plot[[2]], scale = 1, height = 75, width = 100, units = "mm")

#Create and display the Standard Effect Size Plot for NFAC
NFAC_SES_Plot <- Effect_Size_Plot(NFAC_Eval, PA_num)
NFAC_SES_Plot[[1]]
ggsave2(filename = "./Plots/SES_Plots/NFAC_SES_Plot.jpeg", plot = NFAC_SES_Plot[[1]], scale = 1, height = 150, width = 300, units = "mm")
NFAC_SES_Plot[[2]]
ggsave2(filename = "./Plots/SES_Plots/Overall_NFAC_SES_Plot.jpeg", plot = NFAC_SES_Plot[[2]], scale = 1, height = 75, width = 100, units = "mm")

gc()

NFAC_Outputs <- Prediction(NFAC_BRTs_ffs, NFAC_GLMs_ffs, NFAC_model_df, Enviro_Layers, k, PA_num)

#Save the overall predictions and Uncertainty to raster layers for examination
terra::writeRaster(NFAC_Outputs[[1]], "./Processed_Kelp_Layers/LO_Predictions/NFAC_LO_Predictions.tif", overwrite = TRUE)
terra::writeRaster(NFAC_Outputs[[2]], "./Processed_Kelp_Layers/Overall_Uncertainty/NFAC_Overall_Uncertainty.tif", overwrite = TRUE)

terra::writeRaster(NFAC_Outputs[[5]], "./Processed_Kelp_Layers/Other_Uncertainty/NFAC_Method_Uncertainty.tif", overwrite = TRUE)
terra::writeRaster(NFAC_Outputs[[6]], "./Processed_Kelp_Layers/Other_Uncertainty/NFAC_CV_Uncertainty.tif", overwrite = TRUE)
terra::writeRaster(NFAC_Outputs[[3]], "./Processed_Kelp_Layers/Other_Uncertainty/NFAC_PA_Uncertainty.tif", overwrite = TRUE)

gc()

#Create an overall binary prediction layer
NFAC_Thresholds <- Optimize_Threshold(NFAC_model_df, NFAC_BRTs_ffs, NFAC_GLMs_ffs, PA_num, k)
NFAC_Thresholds[[1]]
#Save the Threshold Plot
ggsave2(filename = "./Plots/Threshold_Plots/NFAC_Threshold_Plot.jpeg", plot = NFAC_Thresholds[[1]], scale = 1, height = 100, width = 150, units = "mm")
#For NFAC it appears that the optimal threshold is the optimal TSS threshold as this also keeps an omission error of 0 for the overall model
NFAC_Optimal_Threshold <- NFAC_Thresholds[[2]]

#Save the threshold data to a csv file for use when adjusting thresholds later
write.csv(NFAC_Thresholds[[11]], "./Generated_Data/Threshold_datasets/NFAC_Thresholds.csv")
write.csv(NFAC_Thresholds[[4]], "./Generated_Data/Prediction_datasets/NFAC_Predictions.csv")

#Create a density plot of false TP, FP, TN, FN
NFAC_Density_Plot <- Density_Plot(read.csv("./Generated_Data/Prediction_datasets/NFAC_Predictions.csv"), NFAC_Optimal_Threshold)
NFAC_Density_Plot
ggsave2(filename = "./Plots/Density_Plots/NFAC_Density_Plot.jpeg", plot = NFAC_Density_Plot, scale = 1, height = 150, width = 225, units = "mm")
#Create the final binary prediction layer
NFAC_Binary_Predictions <- terra::rast("./Processed_Kelp_Layers/LO_Predictions/NFAC_LO_Predictions.tif") >= NFAC_Optimal_Threshold
#Save this raster 
terra::writeRaster(NFAC_Binary_Predictions, "./Processed_Kelp_Layers/Binary_Predictions/NFAC_Binary_Predictions.tif", overwrite = TRUE)

gc()

#Generate model residuals for inspection
NFAC_Residuals <- Model_Residuals(NFAC_BRTs_ffs, NFAC_GLMs_ffs, NFAC_Blocks_2_W, Enviro_Layers, k, PA_num)
#Save the overall residuals to a raster tif for inspection 
terra::writeRaster(NFAC_Residuals[[1]], "./Processed_Kelp_Layers/Model_Residuals/NFAC_Overall_Residuals.tif", overwrite = TRUE)

#Calculate final model AUCtrain, AUCtest, AUCdiff, Omission error, and TSS
NFAC_AUCtrain <- 0
NFAC_AUCtest <- 0
NFAC_AUCdiff <- 0
for (i in 1:PA_num){
  NFAC_AUCtrain <- NFAC_AUCtrain + NFAC_Eval[[1]][[i]]$AUC_Train
  NFAC_AUCtest <- NFAC_AUCtest + NFAC_Eval[[1]][[i]]$AUC_Test
  NFAC_AUCdiff <- NFAC_AUCdiff + NFAC_Eval[[1]][[i]]$AUCdiff
}
NFAC_AUCtrain <- NFAC_AUCtrain/PA_num
NFAC_AUCtest <- NFAC_AUCtest/PA_num
NFAC_AUCdiff <- NFAC_AUCdiff/PA_num
NFAC_OErr <- NFAC_Thresholds[[10]]
NFAC_TSS <- NFAC_Thresholds[[7]]

#Set up and print out a dataframe of all model metrics
NFAC_model_metrics <- data.frame(NFAC_Thresholds[[2]], NFAC_Thresholds[[3]], NFAC_AUCtrain, NFAC_AUCtest, NFAC_AUCdiff, NFAC_OErr, NFAC_TSS)
write.csv(NFAC_model_metrics,"./Generated_Data/Model_Metrics/NFAC_Metrics.csv")

gc()

#For the best BRTs and Glms, assess variable imporatance using the evaluation strip method and relative influence
#Create a summary of the average mean, min and max relative influence for each PA set of cross-validated models
NFAC_RI_Plot <- RelInf_Plot(NFAC_BRTs_ffs, NFAC_GLMs_ffs, Enviro_Layers, k, PA_num)
NFAC_RI_Plot[[1]]
NFAC_RI_info <- NFAC_RI_Plot[[2]]
#Save the plot
ggsave2(filename = "./Plots/RI_Plots/NFAC_RI_Plot.jpeg", plot = NFAC_RI_Plot[[1]], scale = 1, height = 150, width = 200, units = "mm")
#Save the RI data to a CSV file
write.csv(NFAC_RI_info,"./Generated_Data/RI_datasets/NFAC_RI.csv")
#Read it back in
NFAC_RI_info <- read.csv("./Generated_Data/RI_datasets/NFAC_RI.csv") %>% dplyr::select(-X)

gc()

#Create predictions for each variable all others held at their mean value using evaluation strip
NFAC_Eval_Strip <- ES_Predictions(Enviro_df, Evaluation_Strip_Base, Evaluation_Strip_Base_Max, Evaluation_Strip_Base_Min, Evaluation_Strip_Range, NFAC_BRTs_ffs, NFAC_GLMs_ffs, k, PA_num)
#Save ES predictions for later use
write.csv(NFAC_Eval_Strip[[1]],"./Generated_Data/ES_datasets/NFAC/NFAC_ES_Means.csv")
write.csv(NFAC_Eval_Strip[[2]],"./Generated_Data/ES_datasets/NFAC/NFAC_ES_Max.csv")
write.csv(NFAC_Eval_Strip[[3]],"./Generated_Data/ES_datasets/NFAC/NFAC_ES_Min.csv")
#Read them back in to the Evaluation strip list I use for later steps
NFAC_Eval_Strip <- list(read.csv("./Generated_Data/ES_datasets/NFAC/NFAC_ES_Means.csv") %>% dplyr::select(-X), read.csv("./Generated_Data/ES_datasets/NFAC/NFAC_ES_Max.csv") %>% dplyr::select(-X), read.csv("./Generated_Data/ES_datasets/NFAC/NFAC_ES_Min.csv") %>% dplyr::select(-X))

#Create all of the evaluation strip plots for my environmental variables
NFAC_ES_Plots <- ES_Combo_Plot(NFAC_Eval_Strip, Evaluation_Strip_Range, EnviroNames)

#Create a multiplot combining the relative influence plot with the most important ES Plots #CODEEDIT
NFAC_ES_plot <- plot_grid(NFAC_ES_Plots[[19]], NFAC_ES_Plots[[10]], NFAC_ES_Plots[[3]], NFAC_ES_Plots[[1]], NFAC_ES_Plots[[8]], NFAC_ES_Plots[[9]], nrow = 2)
NFAC_RI_ES_Plot <- plot_grid(NFAC_RI_Plot[[1]], NFAC_ES_plot, nrow = 2)
NFAC_RI_ES_Plot
#Export the plot to an image for easier viewing
ggsave2(filename = "./Plots/RI-ES_Plots/NFAC_RI-ES_Plot.jpeg", plot = NFAC_RI_ES_Plot, scale = 1, height = 300, width = 200, units = "mm")

#Create a plot of all ES Plots
NFAC_ES_Plot_Grid <- ES_Full_Plot(NFAC_ES_Plots, NFAC_Eval_Strip[[1]])
NFAC_ES_Plot_Grid
ggsave2(filename = "./Plots/ES_Plots/NFAC_ES_Plot.jpeg", plot = NFAC_ES_Plot_Grid, scale = 1, height = 450, width = 337.5, units = "mm")

gc()

#Create predictor masks for the NFAC data based on the variables used in the best models
#Create a list of the predictors to include in mask generation (those from best models) #CODEEDIT
NFAC_Predictor_list <- colnames(NFAC_model_df[[1]][2:23])

#Generate the simple masks (Shows how many predictors are extrapolated in each cell)
NFAC_Masks_Simple <- Kelp_Masks(NFAC_model_df, Enviro_Layers, NFAC_Predictor_list, Survey_Buffer, PA_num)
terra::writeRaster(NFAC_Masks_Simple, "./Processed_Kelp_Layers/Prediction Masks/NFAC_Enviro_Mask.tif", overwrite = TRUE)

gc()

#Create maps to display the spatial data for NFAC
#Import all of the layers to be mapped
NFAC_Outputs <- list(terra::rast("./Processed_Kelp_Layers/LO_Predictions/NFAC_LO_Predictions.tif"), terra::rast("./Processed_Kelp_Layers/Overall_Uncertainty/NFAC_Overall_Uncertainty.tif"))
NFAC_Binary_Predictions <- as.factor(terra::rast("./Processed_Kelp_Layers/Binary_Predictions/NFAC_Binary_Predictions.tif"))
NFAC_Residuals <- list(terra::rast("./Processed_Kelp_Layers/Model_Residuals/NFAC_Overall_Residuals.tif"))
NFAC_Method_Uncertainty <- terra::rast("./Processed_Kelp_Layers/Other_Uncertainty/NFAC_Method_Uncertainty.tif")
NFAC_CV_Uncertainty <- terra::rast("./Processed_Kelp_Layers/Other_Uncertainty/NFAC_CV_Uncertainty.tif")
NFAC_PA_Uncertainty <- terra::rast("./Processed_Kelp_Layers/Other_Uncertainty/NFAC_PA_Uncertainty.tif")
NFAC_Mask <- terra::rast("./Processed_Kelp_Layers/Prediction Masks/NFAC_Enviro_Mask.tif")
NFAC_Mask <- as.numeric(NFAC_Mask)

#Create a map for the overall predictions as percent likelihood of occurrence for present day
NFAC_Overall_Predicitions_Plot <- RC_Map(NFAC_Outputs[[1]], "Likelihood of \nOccurence", "mean", BC_Coast)
NFAC_Overall_Predicitions_Plot
ggsave2(filename = "./Plots/Maps/LO_Plots/NFAC_LO_Map.jpeg", plot = NFAC_Overall_Predicitions_Plot, scale = 1, height = 188, width = 140, units = "mm")

#Create a map of present day PA predictions 
NFAC_PA_Plot <- RD_Map(NFAC_Binary_Predictions, "Neoagarum\nfimbriatum/\nAgarum\nclathratum", BC_Coast)
NFAC_PA_Plot
ggsave2(filename = "./Plots/Maps/Binary_Occurence_Plots/NFAC_Binary_Predictions_Map.jpeg", plot = NFAC_PA_Plot, scale = 1, height = 188, width = 145, units = "mm")
#Create a buffer map displaying the proportion of suitable NFAC habitat along parts of the coast
NFAC_Buffer_Map <- RD_Map_2(BC_Coast, SS_Mask, NFAC_Binary_Predictions) 
NFAC_Buffer_Map
ggsave2(filename = "./Plots/Maps/Binary_Occurence_Plots/NFAC_Buffer_PSH_Map.jpeg", plot = NFAC_Buffer_Map, scale = 1, height = 188, width = 140, units = "mm")

#Create a map of the standard deviation of predictions for present day
NFAC_Uncertainty_Plot <- RC_Map(NFAC_Outputs[[2]], "Overall\nPrediction\nUncertainty", "mean", BC_Coast)
NFAC_Uncertainty_Plot
ggsave2(filename = "./Plots/Maps/Uncertainty_Plots/NFAC_Uncertainty_Map.jpeg", plot = NFAC_Uncertainty_Plot, scale = 1, height = 188, width = 140, units = "mm")
#Create maps for each individual uncertainty metric
NFAC_Method_Uncertainty_Plot <- RC_Map(NFAC_Method_Uncertainty, "Ensemble\nUncertainty", "mean", BC_Coast)
NFAC_CV_Uncertainty_Plot <- RC_Map(NFAC_CV_Uncertainty, "CV\nUncertainty", "mean", BC_Coast)
NFAC_PA_Uncertainty_Plot <- RC_Map(NFAC_PA_Uncertainty, "Pseudo-\nabsence\nUncertainty", "std", BC_Coast)


#Create a map of model residuals
NFAC_Residual_Plot <- RC_Map(NFAC_Residuals[[1]], "Model \nResiduals", "mean", BC_Coast)
NFAC_Residual_Plot 
ggsave2(filename = "./Plots/Maps/Residual_Plots/NFAC_Residual_Map.jpeg", plot = NFAC_Residual_Plot, scale = 1, height = 188, width = 140, units = "mm")

#Create a combo plot for all four standard deviation error metrics
NFAC_Combo_Plot <- plot_grid(NFAC_Method_Uncertainty_Plot, NFAC_CV_Uncertainty_Plot, NFAC_PA_Uncertainty_Plot, NFAC_Uncertainty_Plot, nrow = 2, labels = "AUTO")
NFAC_Combo_Plot
ggsave2(filename = "./Plots/Maps/Combo_Plots/NFAC_Combo_Map.jpeg", plot = NFAC_Combo_Plot, scale = 1, height = 250, width = 210, units = "mm")

#Create a map displaying the extrapolation mask for NFAC
NFAC_Mask_Plot <- RC_Map(NFAC_Mask, "Number of\nExtrapolated\nPredictors", "n_variables", BC_Coast)
NFAC_Mask_Plot
ggsave2(filename = "./Plots/Maps/Mask_Maps/NFAC_Mask_Map.jpeg", plot = NFAC_Mask_Plot, scale = 1, height = 188, width = 140, units = "mm")

gc()
