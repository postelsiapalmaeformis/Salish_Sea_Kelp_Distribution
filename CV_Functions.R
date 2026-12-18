#This R script contains all the functions needed to set up CV-folds by spatial blocking,
#adjust folds by presence point redistribution, and visually evaluate spatial folds


## Function to re-balance CV folds so that some of the presence points are randomly redistributed across all the folds
CV_redistribute <- function(i, k, cutoff){
  #Loop through each fold and randomly select 10% of the presence values in each fold to be redistributed systematically between the other folds 
  
  #set seed
  set.seed(342121)
  foldlist <- c(rep(seq(1:1:k), times = 800),seq(1:1:k),seq(1:1:k), seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k))
  
  cutoff2 <- round(nrow(dplyr::filter(i, exp == 4))/k)
  
  for (j in 1:k){
    presnum <- nrow(dplyr::filter(i, fold == j & Occurrence == 1))
    fournum <- nrow(dplyr::filter(i, fold == j & exp == 4))
    if (presnum > cutoff){
      perc <- ((presnum - cutoff)/presnum)+0.05
      rnum <- as.numeric(round(perc*presnum))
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
    if (fournum > cutoff2){
      rnum <- (fournum - cutoff2) + 1
      count <- 0
      for (u in 1:nrow(i)){
        if (count >= rnum){
          break
        }
        if (i$exp[u] == 4){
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

CV_redistribute_SA <- function(i, k, cutoff){
  #Loop through each fold and randomly select 10% of the presence values in each fold to be redistributed systematically between the other folds 
  
  #set seed
  set.seed(342121)
  foldlist <- c(rep(seq(1:1:k), times = 800),seq(1:1:k),seq(1:1:k), seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k),seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k), seq(1:1:k))
  
  cutoff2 <- round(nrow(dplyr::filter(i, exp == 4))/k)
  
  for (j in 1:k){
    presnum <- nrow(dplyr::filter(i, fold == j & Occurrence == 1))
    fournum <- nrow(dplyr::filter(i, fold == j & exp == 4))
    if (presnum > cutoff){
      perc <- ((presnum - cutoff)/presnum)+0.05
      rnum <- as.numeric(round(perc*presnum))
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
    if (fournum > cutoff2){
      rnum <- (fournum - cutoff2)
      count <- 0
      for (u in 1:nrow(i)){
        if (count >= rnum){
          break
        }
        if (i$exp[u] == 4){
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