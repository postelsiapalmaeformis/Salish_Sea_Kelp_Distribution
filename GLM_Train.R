#Tune glms using forward feature selection
GLM_ffs <- function(Data, k, Seed){
  
  #set seed
  set.seed(Seed)
  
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
    
    #Setting up an index list for the folds in the caret model training
    index_list <- list()
    for (i in 1:(k-1)){
      index_list[[i]] <- which(foldmem == i)
    }
    
    #Turn exp and rock into factors
    Kelp_Data$exp <- factor(Kelp_Data$exp, levels = c("1", "2", "3", "4"))
    Kelp_Data$rock <- factor(Kelp_Data$rock, levels = c("0", "1"))
    Test_Data$exp <- factor(Test_Data$exp, levels = c("1", "2", "3", "4"))
    Test_Data$rock <- factor(Test_Data$rock, levels = c("0", "1"))
    
    #Create quadratic variables for each predictor
    Kelp_Data$`I(tsmax^2)` <- Kelp_Data$tsmax^2
    Kelp_Data$`I(tbmax^2)` <- Kelp_Data$tbmax^2
    Kelp_Data$`I(tsmin^2)` <- Kelp_Data$tsmin^2
    Kelp_Data$`I(tbmin^2)` <- Kelp_Data$tbmin^2
    Kelp_Data$`I(ssmean^2)` <- Kelp_Data$ssmean^2
    Kelp_Data$`I(ssmin^2)` <- Kelp_Data$ssmin^2
    Kelp_Data$`I(sbmin^2)` <- Kelp_Data$sbmin^2
    Kelp_Data$`I(nbmean^2)` <- Kelp_Data$nbmean^2
    Kelp_Data$`I(nsmin^2)` <- Kelp_Data$nsmin^2
    Kelp_Data$`I(nbmin^2)` <- Kelp_Data$nbmin^2
    Kelp_Data$`I(cbmax^2)` <- Kelp_Data$cbmax^2
    Kelp_Data$`I(swdownmean^2)` <- Kelp_Data$swdownmean^2
    Kelp_Data$`I(slope^2)` <- Kelp_Data$slope^2
    Kelp_Data$`I(aspect^2)` <- Kelp_Data$aspect^2
    
    #Reorganize the df to make sure fold is last
    Kelp_Data <- Kelp_Data %>% dplyr::select(Occurrence, tsmax, tbmax, tsmin, tbmin, ssmean, ssmin, sbmin, nbmean, 
                                             nsmin, nbmin, cbmax, swdownmean, exp, rock, d2rock, slope, aspect,
                                             `I(tsmax^2)`, `I(tbmax^2)`, `I(tsmin^2)`, `I(tbmin^2)`, `I(ssmean^2)`,
                                             `I(ssmin^2)`, `I(sbmin^2)`, `I(nbmean^2)`, `I(nsmin^2)`, `I(nbmin^2)`,
                                             `I(cbmax^2)`, `I(swdownmean^2)`, `I(slope^2)`, `I(aspect^2)`, fold)
    
    #Setting up parameters for how my model is going to be fitted
    fitControl <- caret::trainControl(method = "cv",
                                      number = (k-1),
                                      indexOut = index_list,
                                      summaryFunction = defaultSummary)
    #setting a seed in case that matters
    set.seed(2024)
    #performing model selection by glmStepAIC I think I may want to use glmboost instead
    caret_model <- CAST::ffs(response = Kelp_Data$Occurrence, 
                             predictors = Kelp_Data[,2:(ncol(Kelp_Data)-1)], 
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
    caretmodel <- glm(as.formula(final_formula), 
                      data = Kelp_Data, 
                      family = binomial(link = "logit"))
    
    #Calculate final model AUC on the testing fold
    pred.caretModel <- predict(caretmodel, newdata = Test_Data, type = "response")
    roc.caretModel <- pROC::roc(Test_Data$Occurrence, pred.caretModel)
    auc.caretModel <- pROC::auc(roc.caretModel)
    
    Output <- list(caretmodel, auc.caretModel, caretmodel$formula)
    Fold_Outputs[[u]] <- Output
  }
  return(Fold_Outputs)
}