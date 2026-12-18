#Function to evaluate model ability to predict to the testing datasets
Model_Eval <- function(BRTs, Glms, Train_Data, Test_Data, k, Seed){
  
  #set the seed
  set.seed(Seed)
  
  #Turn the exposure and rock variables into 
  Train_Data$exp <- factor(Train_Data$exp, levels = c("1", "2", "3", "4"))
  Train_Data$rock <- factor(Train_Data$rock, levels = c("0", "1"))
  Test_Data$exp <- factor(Test_Data$exp, levels = c("1", "2", "3", "4"))
  Test_Data$rock <- factor(Test_Data$rock, levels = c("0", "1"))
  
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


#Now create the function to evaluate models with respect to null models 
Model_Null_Eval <- function(BRTs, Glms, Train_Data, Test_Data, k, Seed, Enviro_df){

  #set seed 
  set.seed(Seed)
  
  #Turn the exposure and rock variables into 
  Train_Data$exp <- factor(Train_Data$exp, levels = c("1", "2", "3", "4"))
  Train_Data$rock <- factor(Train_Data$rock, levels = c("0", "1"))
  Test_Data$exp <- factor(Test_Data$exp, levels = c("1", "2", "3", "4"))
  Test_Data$rock <- factor(Test_Data$rock, levels = c("0", "1"))
  Enviro_df$exp <- factor(Enviro_df$exp, levels = c("1", "2", "3", "4"))
  Enviro_df$rock <- factor(Enviro_df$rock, levels = c("0", "1"))
  #Create an enviro df for just exp == 4
  Enviro_df_four <- Enviro_df %>% dplyr::filter(exp == 4)
  
  #Set up a dataframe to hold all of the evaluation metrics for the null models
  Null_metrics <- data.frame(0,0,0,0)
  
  colnames(Null_metrics) <- c("AUC_Train", "AUC_Test", "AUCdiff", "OErr")
  for (j in 1:1000){ #CODEEDIT for the number of null models to run
    #perform a random pull from the environmental dataframe for each presence point
    Use_Data <- Train_Data
    for (i in 1:nrow(Use_Data)){
      if (Use_Data$Occurrence[i] == 1){
        #Ensure there is some of each exposure class in the training dataset
        if (Use_Data$exp[i] == 4){
          randnum <- sample(seq_len(nrow(Enviro_df_four)), size = 1)
          Use_Data[i, 2:(ncol(Use_Data)-1)] <- Enviro_df_four[randnum,]
        }
        if (as.numeric(Use_Data$exp[i]) != 4){
          set.seed(Seed+j+i)
          randnum <- sample(seq_len(nrow(Enviro_df)), size = 1)
          Use_Data[i, 2:(ncol(Use_Data)-1)] <- Enviro_df[randnum,]
        }
      }
    }
    Train_Data_scramble <- Use_Data
    
    #Create a dataframe to hold CV level predictions
    Test_Pred <- data.frame(seq(from = 0, to = 0, length = nrow(Test_Data)))
    Train_Pred <- data.frame(seq(from = 0, to = 0, length = nrow(Train_Data_scramble)))
    
    #For each cv fold fit a null model BRT and Glm and calculate evaluation metrics
    for (i in 1:k){
      set.seed(round(i + Seed))
      Fit_Data <- dplyr::filter(Train_Data_scramble, fold != i)
      null_glm <- glm(as.formula(Glms[[i]][[3]]), data = Fit_Data, family = binomial(link = "logit"))
      null_BRT <- dismo::gbm.fixed(data = Fit_Data, gbm.x = BRTs[[i]][[3]], gbm.y = "Occurrence", tree.complexity = BRTs[[i]][[2]]$Tree_Complexity, learning.rate = BRTs[[i]][[2]]$Learning_Rate, bag.fraction = 0.5, family = "bernoulli", n.trees = BRTs[[i]][[2]]$Tree_Number)
      BRT_Pred_Test <- predict.gbm(null_BRT, Test_Data, type = "response")
      GLM_Pred_Test <- predict.glm(null_glm, Test_Data, type = "response")
      BRT_Pred_Train <- predict.gbm(null_BRT, Train_Data_scramble, type = "response")
      GLM_Pred_Train <- predict.glm(null_glm, Train_Data_scramble, type = "response")
      BRT_Weight <- as.numeric(BRTs[[i]][[2]]$AUC)/(as.numeric(BRTs[[i]][[2]]$AUC) + as.numeric(Glms[[i]][[2]]))
      GLM_Weight <- as.numeric(Glms[[i]][[2]])/(as.numeric(BRTs[[i]][[2]]$AUC) + as.numeric(Glms[[i]][[2]]))
      Test_Pred[,i] <- BRT_Weight*BRT_Pred_Test + GLM_Weight*GLM_Pred_Test
      Train_Pred[,i] <- BRT_Weight*BRT_Pred_Train + GLM_Weight*GLM_Pred_Train
    }
    #average predictions for all CV folds
    Test_Data$Predict <- rowMeans(Test_Pred)
    Train_Data_scramble$Predict <- rowMeans(Train_Pred)
    
    #Calculate a testing and training AUC and an AUCdiff
    roc_Test <- pROC::roc(Test_Data$Occurrence, Test_Data$Predict)
    auc_Test <- pROC::auc(roc_Test)
    roc_Train <- pROC::roc(Train_Data_scramble$Occurrence, Train_Data_scramble$Predict)
    auc_Train <- pROC::auc(roc_Train)
    AUCdiff <- auc_Train - auc_Test
    
    #Calculate the 10% omission error threshold for the training data 
    Train_Presence <- Train_Data_scramble %>% dplyr::filter(Occurrence == 1)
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

#Now create the function to evaluate models with respect to null models 
Model_SA_Null_Eval <- function(BRTs, Glms, Train_Data, Test_Data, k, Seed, Enviro_df){
  
  #set seed 
  set.seed(Seed)
  
  #Turn the exposure and rock variables into 
  Train_Data$exp <- factor(Train_Data$exp, levels = c("1", "2", "3", "4"))
  Train_Data$rock <- factor(Train_Data$rock, levels = c("0", "1"))
  Test_Data$exp <- factor(Test_Data$exp, levels = c("1", "2", "3", "4"))
  Test_Data$rock <- factor(Test_Data$rock, levels = c("0", "1"))
  Enviro_df$exp <- factor(Enviro_df$exp, levels = c("1", "2", "3", "4"))
  Enviro_df$rock <- factor(Enviro_df$rock, levels = c("0", "1"))
  #Create an enviro df for just exp == 4
  Enviro_df_four <- Enviro_df %>% dplyr::filter(exp == 4)
  
  #Set up a dataframe to hold all of the evaluation metrics for the null models
  Null_metrics <- data.frame(0,0,0,0)
  
  colnames(Null_metrics) <- c("AUC_Train", "AUC_Test", "AUCdiff", "OErr")
  for (j in 1:1000){ #CODEEDIT for the number of null models to run
    #perform a random pull from the environmental dataframe for each presence point
    Use_Data <- Train_Data
    for (i in 1:nrow(Use_Data)){
      if (Use_Data$Occurrence[i] == 1){
        #Ensure there is some of each exposure class in the training dataset
        if (Use_Data$exp[i] == 4){
          randnum <- sample(seq_len(nrow(Enviro_df_four)), size = 1)
          Use_Data[i, 2:(ncol(Use_Data)-1)] <- Enviro_df_four[randnum,]
        }
        if (as.numeric(Use_Data$exp[i]) != 4){
          set.seed(Seed+j+i)
          randnum <- sample(seq_len(nrow(Enviro_df)), size = 1)
          Use_Data[i, 2:(ncol(Use_Data)-1)] <- Enviro_df[randnum,]
        }
      }
    }
    
    foldlist <- c(rep(seq(1:1:k), times = 800),seq(1:1:k),seq(1:1:k), seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k))
    cutoff2 <- round(nrow(dplyr::filter(Use_Data, exp == 4))/k)
    
    for (i in 1:k){
      fournum <- nrow(dplyr::filter(Use_Data, fold == i & exp == 4))
      if (fournum > cutoff2){
        rnum <- (fournum - cutoff2)
        count <- 0
        for (u in 1:nrow(Use_Data)){
          if (count >= rnum){
            break
          }
          if (Use_Data$exp[u] == 4){
            if (Use_Data$fold[u] == i){
              count = count + 1
              Use_Data$fold[u] <- foldlist[i+count]
            }
          }
        }
      }
    }
    
    Train_Data_scramble <- Use_Data
    
    #Create a dataframe to hold CV level predictions
    Test_Pred <- data.frame(seq(from = 0, to = 0, length = nrow(Test_Data)))
    Train_Pred <- data.frame(seq(from = 0, to = 0, length = nrow(Train_Data_scramble)))
    
    #For each cv fold fit a null model BRT and Glm and calculate evaluation metrics
    for (i in 1:k){
      set.seed(round(i + Seed))
      Fit_Data <- dplyr::filter(Train_Data_scramble, fold != i)
      null_glm <- glm(as.formula(Glms[[i]][[3]]), data = Fit_Data, family = binomial(link = "logit"))
      null_BRT <- dismo::gbm.fixed(data = Fit_Data, gbm.x = BRTs[[i]][[3]], gbm.y = "Occurrence", tree.complexity = BRTs[[i]][[2]]$Tree_Complexity, learning.rate = BRTs[[i]][[2]]$Learning_Rate, bag.fraction = 0.5, family = "bernoulli", n.trees = BRTs[[i]][[2]]$Tree_Number)
      BRT_Pred_Test <- predict.gbm(null_BRT, Test_Data, type = "response")
      GLM_Pred_Test <- predict.glm(null_glm, Test_Data, type = "response")
      BRT_Pred_Train <- predict.gbm(null_BRT, Train_Data_scramble, type = "response")
      GLM_Pred_Train <- predict.glm(null_glm, Train_Data_scramble, type = "response")
      BRT_Weight <- as.numeric(BRTs[[i]][[2]]$AUC)/(as.numeric(BRTs[[i]][[2]]$AUC) + as.numeric(Glms[[i]][[2]]))
      GLM_Weight <- as.numeric(Glms[[i]][[2]])/(as.numeric(BRTs[[i]][[2]]$AUC) + as.numeric(Glms[[i]][[2]]))
      Test_Pred[,i] <- BRT_Weight*BRT_Pred_Test + GLM_Weight*GLM_Pred_Test
      Train_Pred[,i] <- BRT_Weight*BRT_Pred_Train + GLM_Weight*GLM_Pred_Train
    }
    #average predictions for all CV folds
    Test_Data$Predict <- rowMeans(Test_Pred)
    Train_Data_scramble$Predict <- rowMeans(Train_Pred)
    
    #Calculate a testing and training AUC and an AUCdiff
    roc_Test <- pROC::roc(Test_Data$Occurrence, Test_Data$Predict)
    auc_Test <- pROC::auc(roc_Test)
    roc_Train <- pROC::roc(Train_Data_scramble$Occurrence, Train_Data_scramble$Predict)
    auc_Train <- pROC::auc(roc_Train)
    AUCdiff <- auc_Train - auc_Test
    
    #Calculate the 10% omission error threshold for the training data 
    Train_Presence <- Train_Data_scramble %>% dplyr::filter(Occurrence == 1)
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

#Function for creating a plot comparing real model evaluation metrics to the spread of those from null models
Eval_Plot <- function(Model, Null, PA_num){
  #combine all of the metrics into a single dataframe adding a column to denote which PA dataset they are associated with for both the actual models and the null models
  Model_metrics <- Model[[1]]
  Null_metrics <- Null[[1]]
  Null_metrics$nullnum <- seq(1:1:nrow(Null_metrics))
  Model_metrics$dataset <- 1
  Null_metrics$dataset <- 1
  for (i in 2:PA_num){
    Model[[i]]$dataset <- i
    Null[[i]]$nullnum <- seq(1:1:nrow(Null[[i]]))
    Null[[i]]$dataset <- i
    Model_metrics <- rbind(Model_metrics, Model[[i]])
    Null_metrics <- rbind(Null_metrics, Null[[i]])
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
  Model_Eval_Plot <- ggplot() + 
    geom_boxplot(data = Null_metrics, aes(x = Metric, y = Value, fill = Metric)) + 
    scale_fill_manual(values = c("#613f74", "#91B3B6", "#F4E76E", "#EDAF97"), 
                      labels = c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error")) + 
    geom_point(data = Model_metrics, aes(x = Metric, y = Value), colour = "#e6360F", size = 2.5) + 
    facet_wrap(vars(dataset), nrow = 2) + 
    xlab("Evaluation Metric") + 
    ylab("Value") + 
    theme_classic() + 
    guides(x.sec = "axis", y.sec = "axis")+ 
    theme(axis.line.y.left = element_line(size = 0.75, color = "black"), 
          axis.line.y.right = element_line(size = 0.75, color = "black"), 
          axis.line.x.top = element_line(size = 0.75, color = "black"), 
          axis.line.x.bottom = element_line(size = 0.75, color = "black"),
          axis.ticks.x.top = element_blank(), 
          axis.ticks.x.bottom = element_blank(), 
          axis.ticks.y.right = element_blank(), 
          axis.text.x.top = element_blank(),
          axis.text.y.right = element_blank(),
          legend.position = "bottom", 
          legend.justification = "center",
          axis.text.x = element_blank(), 
          axis.title.x = element_blank(),
          axis.text = element_text(size=14), 
          axis.title = element_text(size = 16), 
          legend.text = element_text(size = 14), 
          legend.title = element_text(size = 16), 
          strip.text.x = element_text(size = 12))
  
  #Create null metric averages across all PA datasets
  PA_Null_metrics <- Null_metrics %>% dplyr::group_by(nullnum, Metric) %>% dplyr::summarise(Avg_Value = mean(Value))
  
  levels(Model_metrics$Metric) <- c("Training AUC", "Testing AUC", "AUC difference", "Omission Error")
  levels(PA_Null_metrics$Metric) <- c("Training AUC", "Testing AUC", "AUC difference", "Omission Error")
  
  #Same but not wrapped by PA-dataset
  Overall_Model_Eval_Plot <- ggplot() + 
    geom_boxplot(data = PA_Null_metrics, aes(x = Metric, y = Avg_Value, fill = Metric)) + 
    scale_fill_manual(values = c("#613f74", "#91B3B6", "#F4E76E", "#EDAF97"), 
                      labels = c("Training AUC", "Testing AUC", "AUC Difference", "Omission Error")) + 
    stat_summary(data = Model_metrics, aes(x = Metric, y = Value), 
                 fun.y = mean, geom = "point", colour = "#e6360F", size = 3) + 
    xlab("Evaluation Metric") + 
    ylab("Value") + 
    theme_classic() + 
    guides(x.sec = "axis", y.sec = "axis") + 
    theme(axis.line.y.left = element_line(size = 0.75, color = "black"), 
          axis.line.y.right = element_line(size = 0.75, color = "black"), 
          axis.line.x.top = element_line(size = 0.75, color = "black"), 
          axis.line.x.bottom = element_line(size = 0.75, color = "black"),
          axis.ticks.x.top = element_blank(), 
          axis.ticks.x.bottom = element_blank(), 
          axis.ticks.y.right = element_blank(), 
          axis.text.x.top = element_blank(), 
          axis.text.y.right = element_blank(),
          legend.position = "none", 
          legend.justification = "center",
          axis.text = element_text(size=8), 
          axis.title = element_text(size = 12))
  
  return(list(Model_Eval_Plot, Overall_Model_Eval_Plot))
}

SES_Plot <- function(Eval, Null_list, PA_num){
  #for each PA dataset calculate the average value and standard deviation of each metric for null models and then the standardized effect size of all null and real models for each metric. Determine the 95% upper quantile for standardized effect size for AUCtrain and AUCtest, and the lower 5% quantile for AUCdiff and OErr and return these as well as the effect sizes for the real models
  SES_Output <- foreach::foreach(Model = Eval, Null = Null_list) %dopar% {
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
  Model_metrics <- Eval[[1]]
  Null_metrics <- Null_list[[1]]
  Null_metrics$nullnum <- seq(1:1:nrow(Null_metrics))
  Model_metrics$dataset <- 1
  Null_metrics$dataset <- 1
  for (i in 2:PA_num){
    Eval[[i]]$dataset <- i
    Null_list[[i]]$nullnum <- seq(1:1:nrow(Null_list[[i]]))
    Null_list[[i]]$dataset <- i
    Model_metrics <- rbind(Model_metrics, Eval[[i]])
    Null_metrics <- rbind(Null_metrics, Null_list[[i]])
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
