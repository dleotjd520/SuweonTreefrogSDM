############################################################
# Script 2: Δ Environment & Causal Analysis
#  - Estimation of cluster-by-year environmental means
#  - Generation of Δ (temporal change) database
#  - Causal inference based on climate and land-cover variables using random forest and ridge logistic models
############################################################

library(terra)
library(usdm)
library(grf)
library(glmnet)
library(caret)
library(pROC)

############################################# 1. Pairwise environmental Δ (temporal change) per cluster
{
  DB.total <- read.csv("3_9.PAchange-env.csv", fileEncoding = "EUC-KR")
  DB.total <- DB.total[-1]
  
  ## Cluster-year mean environment
  DB.clu <- aggregate(. ~ cluster + year,
                      DB.total[-c(1, 3:5)],
                      mean,
                      na.rm     = TRUE,
                      na.action = na.pass)
  
  info.cluster <- read.csv("3_4.PAchange_cluster.csv", fileEncoding = "EUC-KR")
  info.cluster <- info.cluster[-1]
  
  for (i in 1:nrow(info.cluster)) {
    DB.f <- DB.clu[DB.clu$cluster == info.cluster$cluster[i] & DB.clu$year == info.cluster$from[i], ]
    DB.t <- DB.clu[DB.clu$cluster == info.cluster$cluster[i] & DB.clu$year == info.cluster$to[i], ]
    
    # Δ = To – From
    DB.diff  <- DB.t - DB.f
    DB.diff2 <- cbind( data.frame(change = info.cluster$change[i]), DB.diff[-1])
    
    if (i == 1) {
      DB.diff3 <- DB.diff2
    } else {
      DB.diff3 <- rbind(DB.diff3, DB.diff2)
    }
  }
  
  DB.diff4 <- DB.diff3[complete.cases(DB.diff3), ]
  write.csv(DB.diff4,
            file         = "4_1.Diff_Annually env DB.csv",
            fileEncoding = "EUC-KR",
            row.names    = FALSE)
}

############################################# 2. Causal analysis – climate variables
## 2.1 Data preparation and variable selection

{
  DB.diff <- read.csv("4_1.Diff_Annually env DB.csv", fileEncoding = "EUC-KR")
  DB.diff <- DB.diff[-1]
  
  ## Remove some wind / extreme temp / monthly vars
  DB.diff <- DB.diff[-grep("최대순간풍속", names(DB.diff))]
  DB.diff <- DB.diff[-grep("평균풍속",     names(DB.diff))]
  DB.diff <- DB.diff[-grep("평균.풍속.",   names(DB.diff))]
  DB.diff <- DB.diff[-grep("\\.최고기온",  names(DB.diff))]
  DB.diff <- DB.diff[-grep("\\.최저기온",  names(DB.diff))]
  DB.diff <- DB.diff[-grep("m0",           names(DB.diff))]
  DB.diff <- DB.diff[-grep("m1",           names(DB.diff))]
  
  DB.diff2 <- DB.diff
  DB.diff3 <- DB.diff2[-2]  # drop 'year'
  
  ## Drop variables with zero variance
  vd <- apply(DB.diff3, 2, var)
  DB.diff4 <- DB.diff3[-which(vd == 0)]
  
  DB.env <- DB.diff4[-1]
  
  Vars.select1 <- vifcor(DB.env, th = 0.9)
  DB.env2      <- exclude(DB.env, Vars.select1)
  Vars.select2 <- vifstep(DB.env2, th = 5, keep = "q2nd.월강수량합.mm.")
  DB.env3      <- exclude(DB.env2, Vars.select2)
  
  DB.temp <- cbind(DB.diff4[1], DB.env3)
}

## 2.2 Causal forest (climate)
{
  DB.temp2    <- DB.temp
  target.vars <- names(DB.temp2)[-1]
  
  system.time({
    for (i in seq_along(target.vars)) {
      cat("Causal forest – climate var", i, ":", target.vars[i], "\n")
      
      W  <- DB.temp2[, target.vars[i]]
      X  <- DB.temp2[target.vars[target.vars != target.vars[i]]]
      Y  <- DB.temp2$change
      
      ## Simple grid search for causal_forest hyperparameters
      grid <- expand.grid(
        sample.fraction = c(0.3, 0.4, 0.5),
        min.node.size   = c(3, 4, 5),
        mtry            = c(2, 4, 6)
      )
      oob_errors <- numeric(nrow(grid))
      
      for (j in 1:nrow(grid)) {
        cf_tmp <- causal_forest(
          X, Y, W,
          num.trees       = 2000,
          sample.fraction = grid$sample.fraction[j],
          min.node.size   = grid$min.node.size[j],
          mtry            = grid$mtry[j],
          honesty         = FALSE,
          tune.parameters = "none",
          seed            = 910520
        )
        oob_errors[j] <- mean(cf_tmp$debiased.error)
      }
      
      best_index  <- which.min(oob_errors)
      best_params <- grid[best_index, ]
      print(best_params)
      
      cf_best <- causal_forest(
        X, Y, W,
        num.trees       = 2000,
        sample.fraction = best_params$sample.fraction,
        min.node.size   = best_params$min.node.size,
        mtry            = best_params$mtry,
        honesty         = FALSE,
        tune.parameters = "none",
        seed            = 910520
      )
      
      cf.fit <- best_linear_projection(cf_best)
      
      fit.r  <- data.frame(t(matrix(cf.fit)))
      colnames(fit.r) <- colnames(as.matrix(cf.fit))
      fit.r2 <- cbind(
        data.frame(treatment.var = target.vars[i]),
        fit.r
      )
      
      if (i == 1) {
        fit.r3 <- fit.r2
      } else {
        fit.r3 <- rbind(fit.r3, fit.r2)
      }
    }
  })
  
  fit.r4 <- fit.r3[order(fit.r3$`Pr(>|t|)`), ] # Final result of Causal forest

}

## 2.3 Regularized logistic regression (climate)
{
  DBc <- DB.temp
  DBc$change <- ifelse(DBc$change == -1, 0, 1)
  
  y <- DBc$change
  x <- as.matrix(DBc[-1])
  
  ## Ridge (alpha=0)
  cv_fit      <- cv.glmnet(x, y, family = "binomial", alpha = 0)
  best_lambda <- cv_fit$lambda.min
  
  best_model <- glmnet(x, y,
                       family = "binomial",
                       alpha  = 0,
                       lambda = best_lambda)
  
  print(coef(best_model))
  
  pred_probs <- predict(best_model, newx = x, type = "response")
  pred_class <- ifelse(pred_probs > 0.5, 1, 0)
  
  cm <- confusionMatrix(as.factor(pred_class), as.factor(y))
  print(cm)
  
  roc_obj <- roc(y, pred_probs)
  cat("AUC (climate model):", auc(roc_obj), "\n")
}

