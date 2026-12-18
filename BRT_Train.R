#Tune BRTs using FFS
BRT_ffs <- function(Data, k, Seed, bag_frac, tol){
  
  #Set seed
  set.seed(Seed)
  
  #Turn the exposure and rock variables into factors
  Data$exp <- factor(Data$exp, levels = c("1", "2", "3", "4"))
  Data$rock <- factor(Data$rock, levels = c("0", "1"))
  
  #Set up a list to hold the output for each fold
  Fold_Outputs <- list()
  for(u in 1:k){
    Kelp_Data <- Data %>% dplyr::filter(fold != u)
    Test_Data <- Data %>% dplyr::filter(fold == u)
    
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
                         predictors = Kelp_Data[,2:(ncol(Kelp_Data)-1)],
                         method = "gbm",
                         tuneGrid = data.frame(n.trees = 1000, interaction.depth = 4, shrinkage = 0.005, n.minobsinnode = 10),
                         trControl = BRTControl,
                         bag.fraction = 0.8)
    #Pick out the variables that were selected for use by FFS
    Selectedvars <-  FFS_BRT$selectedvars
    
    #Tune the parameters for a model fit with the best variables
    Tune_Frame <- data.frame()
    Model_list <- list()
    count <- 1
    for (i in c(2,4,6,8)){
      for (j in c(0.01, 0.005, 0.001, 0.0005)){
        #This runs BRT models starting with 50 trees and going up in increments of 50 to determine the
        #optimal amount of trees to fit given a tolerance cutoff
        BRT_tune <- dismo::gbm.step(data = Kelp_Data, 
                                    gbm.x = FFS_BRT$selectedvars, 
                                    gbm.y = "Occurrence", 
                                    tree.complexity = i, 
                                    learning.rate = j, 
                                    bag.fraction = bag_frac, 
                                    n.folds = (k-1), 
                                    family = "bernoulli", 
                                    n.trees = 50, 
                                    step.size = 50, 
                                    max.trees = 20000, 
                                    tolerance.method = "fixed", 
                                    tolerance = tol, 
                                    plot.main = TRUE, 
                                    fold.vector = foldmem)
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
      BRT_tune <- dismo::gbm.step(data = Kelp_Data, 
                                  gbm.x = FFS_BRT$selectedvars, 
                                  gbm.y = "Occurrence", 
                                  tree.complexity = Best_Comp, 
                                  learning.rate = Best_LR, 
                                  bag.fraction = bag_frac, 
                                  n.folds = (k-1), 
                                  prev.stratify = TRUE, 
                                  family = "bernoulli", 
                                  n.trees = Best_TreeNum, 
                                  step.size = 1, 
                                  max.trees = 20000, 
                                  tolerance.method = "fixed", 
                                  tolerance = 1, 
                                  plot.main = TRUE, 
                                  fold.vector = foldmem)
      Best_TreeNum <- BRT_tune$n.trees
    }
    if (Best_TreeNum < 1000){ Best_TreeNum <- 1000}
    Best_Parameters <- list(Best_Comp, Best_LR, Best_TreeNum)
    
    #Fit a final model for this fold using the best parameters and list of ffs selected predictors
    BRT_model <- dismo::gbm.fixed(data = Kelp_Data, 
                                  gbm.x = FFS_BRT$selectedvars, 
                                  gbm.y = "Occurrence", 
                                  tree.complexity = Best_Parameters[[1]], 
                                  learning.rate = Best_Parameters[[2]], 
                                  bag.fraction = bag_frac, 
                                  family = "bernoulli", 
                                  n.trees = Best_Parameters[[3]])
    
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