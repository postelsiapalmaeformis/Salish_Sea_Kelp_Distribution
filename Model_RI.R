#Function for creating a summary plot of the relative influence of each predictor in all k models of each type
RelInf <- function(BRT_list, GLM_list, Envirolist, klist, PA_num){
  
  #for each PA dataset of models extract the relative influence of each predictor
  PA_Influence <- foreach::foreach(BRT = BRT_list, Glm = GLM_list, k = klist, Enviro_Layers_W = Envirolist, .packages = c("terra", "tidyverse")) %dopar% {
    #define the rowMin and rowMax functions
    rowMax <- function(data) as.data.frame(sapply(as.data.frame(t(data)), max, na.rm = TRUE))
    rowMin <- function(data) as.data.frame(sapply(as.data.frame(t(data)), min, na.rm = TRUE))
    
    #unwrap the enviro layers
    Enviro_Layers <- terra::unwrap(Enviro_Layers_W)
    #Make exp and rock factors
    Enviro_Layers$exp <- as.factor(Enviro_Layers$exp)
    Enviro_Layers$rock <- as.factor(Enviro_Layers$rock)
    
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
  RI_Plot <- ggplot(Final_RI) + 
    geom_col(aes(x = Mean, y = reorder(var, Mean), fill = type), 
             position = position_dodge2(padding = 0), 
             width = 0.7, 
             preserve = "total") + 
    geom_text(data = Final_RI_Sum, 
              aes(x = -15, y = var,label = paste0( "n = ",Num)), 
              hjust = "left", size = 5) + 
    theme_cowplot() + 
    guides(x.sec = "axis", y.sec = "axis") + 
    theme(axis.line.y.left = element_line(size = 0.75, color = "black"), 
          axis.line.y.right = element_line(size = 0.75, color = "black"), 
          axis.line.x.top = element_line(size = 0.75, color = "black"), 
          axis.line.x.bottom = element_line(size = 0.75, color = "black"),
          axis.ticks.x.top = element_blank(), 
          axis.ticks.y.right = element_blank(), 
          axis.text.x.top = element_blank(), 
          axis.text.y.right = element_blank(),
          legend.position = c(0.98,0.25), 
          legend.justification = c("right","top"), 
          legend.box.just = "right",
          axis.title = element_text(size = 20), 
          axis.text = element_text(size = 18), 
          legend.text = element_text(size = 18), 
          legend.title = element_text(size = 20)) + 
    xlab("Relative Influence") + 
    ylab("Predictor Variable") + 
    labs(fill = "Model Type") + 
    geom_errorbar(aes(y = var, xmin = Min, xmax = Max, fill = type), 
                  position = position_dodge2(preserve = "total"), 
                  width = 0.7, 
                  size = 0.7) + 
    scale_fill_manual(values = c("#404788FF", "#55C667FF"))
  
  return(list(RI_Plot, Final_RI))
}