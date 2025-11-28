############################################################
# Species Distribution Modeling with RF & MaxEnt
#  - Variable selection (VIF)
#  - Repeated train/test split (10-fold, stratified on PA)
#  - Bayesian optimization (ParBayesianOptimization)
#  - Model fitting (ranger, maxnet)
#  - Performance evaluation (AUC, F1, ACC, Sens., Spec.)
#  - Save parameters, performance, predictions, and models
############################################################
library(ranger)               # Random Forest
library(maxnet)               # MaxEnt (maximum entropy)
library(MLmetrics)            # Performance metrics
library(ParBayesianOptimization) # Bayesian optimization
library(doParallel)           # Parallel processing
library(dismo)                # evaluate(), threshold()
library(usdm)                 # VIF-based variable selection
library(caret)                # createDataPartition()

############################################# 1. Paths & global options
p.wd        <- getwd()
folder.load <- p.wd
folder.save <- "./2_1.SDM_Save"

set.num <- 910520

############################################# 2. Hyperparameter search bounds
# RF parameters
search_bound_RF <- list(
  num.trees     = c(500L, 1500L),  # default: 500
  mtry          = c(3L,   6L),     # default: sqrt(ncol)
  min.node.size = c(1L,   7L)      # default: 5 (regression)
)

# MaxEnt (maxnet) parameter
search_bound_MAX <- list(
  regmult = c(0.5, 3.0)            # default: 1
)

############################################# 3. Modeling pipeline
#   - Load CSV
#   - Variable selection (VIF-based)
#   - Train/test partition (repeated)
#   - For each method (RF, MAX) and repetition:
#       * Bayesian optimization
#       * Final model fitting
#       * Performance evaluation
#       * Save outputs

system.time({ 
  ### 3.1. Load data
  setwd(p.wd); setwd(folder.load)
  O.DB <- read.csv("Total DB.csv")
  O.DB <- O.DB[-1]  # remove first column (e.g. index)
  
  table(O.DB$OC)
  names(O.DB)
  # 1–5: ID or non-environmental variables
  # 6–25: environmental variables
  
  ## 3.2 Variable selection & data split
  # Select environmental predictor variables
  DB.env  <- O.DB[6:25]
  DB.base <- O.DB["OC"]
  
  # Step 1: remove variables with |correlation| >= 0.9
  Vars.select1 <- vifcor(DB.env, th = 0.9)
  DB.env2      <- exclude(DB.env, Vars.select1)
  print(names(DB.env2))
  
  # Step 2: remove variables with VIF >= 5 (keeping RN4m6m)
  Vars.select2 <- vifstep(DB.env2, th = 5, keep = "RN4m6m")
  DB.env3      <- exclude(DB.env2, Vars.select2)

  # Final modeling database (response + selected predictors)
  Final.model.DB <- cbind(DB.base, DB.env3)
  print("Variable selection is finished")
  
  # Explanatory variable names
  names.explantory.variable <- names(DB.env3)
  
  # Repeated train/test partition (stratified by OC)
  set.seed(910520)
  t.num <- createDataPartition(
    Final.model.DB$OC,
    times = 10,   # 10 repetitions
    p     = 0.7,  # train:test = 70:30
    list  = FALSE
  )
  DB.train.num <- as.data.frame(t.num)
  print("train/test partition is finished")
  
  # Modeling formula
  target.formula <- paste0("OC ~ ", paste0(names.explantory.variable, collapse = " + "))
  
  ############################################# 4. Loop over methods (RF, MAX)
  for (jj in 1:2) {
    start.time.jj <- proc.time()
    
    # 1: Random Forest, 2: MaxEnt
    if (jj == 1) current.method <- "RF"
    if (jj == 2) current.method <- "MAX"
    
    # To store models for each repetition
    list.SDMs <- list()
    
    ## 4.1 Repeated modeling (k = 1..10)
    for (k in 1:10) {
      # Train/test split based on pre-defined partition indices
      train.num  <- DB.train.num[, k]
      temp.train <- Final.model.DB[ train.num, ]
      temp.test  <- Final.model.DB[-train.num, ]
      
      ## 4.2 Define objective functions for Bayesian optimization
      
      ## 4.2.1 RF objective function
      RF.opt_fun <- function(num.trees, mtry, min.node.size) {
        set.seed(set.num + jj * k)
        target.model <- ranger(
          formula       = target.formula,
          data          = temp.train,
          num.trees     = num.trees,
          mtry          = mtry,
          min.node.size = min.node.size
        )
        
        # Evaluate on test set using TSS = Sens + Spec - 1
        e.model <- evaluate(
          p = predict(target.model, temp.test[temp.test$OC == 1, ])$predictions,
          a = predict(target.model, temp.test[temp.test$OC == 0, ])$predictions
        )
        t.model <- threshold(e.model, "spec_sens")
        
        test.pred    <- predict(target.model, temp.test)$predictions
        test.pred.PA <- ifelse(test.pred > t.model, 1, 0)
        
        ev.score <- MLmetrics::Specificity(y_true = temp.test$OC, y_pred = test.pred.PA, positive = "1") +
                    MLmetrics::Sensitivity(y_true = temp.test$OC, y_pred = test.pred.PA, positive = "1") - 1
        list(Score = ev.score)
      }
      
      ## 4.2.2 MaxEnt objective function
      MAX.opt_fun <- function(regmult) {
        p    <- temp.train[, 1]   # OC
        data <- temp.train[, -1]  # predictors
        
        set.seed(set.num + jj * k)
        target.model <- maxnet(
          p     = p,
          data  = data,
          f     = maxnet.formula(p, data, classes = "default"),
          regmult = regmult,
          addsamplestobackground = TRUE
        )
        
        pred.test <- predict(target.model, temp.test, type = "cloglog")
        e.model <- evaluate(p = pred.test[temp.test$OC == 1], a = pred.test[temp.test$OC == 0])
        t.model <- threshold(e.model, "spec_sens")
        
        test.pred    <- pred.test
        test.pred.PA <- ifelse(test.pred > t.model, 1, 0)
        
        # TSS
        ev.score <- MLmetrics::Specificity(y_true = temp.test$OC, y_pred = test.pred.PA, positive = "1") +
                    MLmetrics::Sensitivity(y_true = temp.test$OC, y_pred = test.pred.PA, positive = "1") - 1
        list(Score = ev.score)
      }
      
      ## 4.3 Bayesian optimization with parallel processing
      cl <- makeCluster(5)
      registerDoParallel(cl)
      
      # Export objects to workers
      clusterExport(
        cl,
        c("target.formula", "temp.train", "temp.test",
          "names.explantory.variable",
          "set.num", "jj", "k")
      )
      set.seed(set.num + jj * k)
      if (current.method == "RF") {
        clusterEvalQ(cl, { library(ranger) })
        clusterEvalQ(cl, { library(dismo) })
        
        optObj <- bayesOpt(
          FUN       = RF.opt_fun,
          bounds    = search_bound_RF,
          initPoints = 10,
          iters.n    = 5,
          iters.k    = 5,
          parallel   = TRUE
        )
      }
      
      if (current.method == "MAX") {
        clusterEvalQ(cl, { library(glmnet) })
        clusterEvalQ(cl, { library(maxnet) })
        clusterEvalQ(cl, { library(dismo) })
        
        optObj <- bayesOpt(
          FUN       = MAX.opt_fun,
          bounds    = search_bound_MAX,
          initPoints = 10,
          iters.n    = 5,
          iters.k    = 5,
          parallel   = TRUE
        )
      }
      
      stopCluster(cl)
      registerDoSEQ()
      
      ## 4.4 Extract best hyperparameters
      DF.selected.para <- do.call(
        cbind,
        lapply(getBestPars(optObj), as.data.frame)
      )
      colnames(DF.selected.para) <- names(getBestPars(optObj))
      
      save.result.opt.DF <- cbind(
        data.frame(
          model      = current.method,
          k          = k,
          set.num    = set.num + jj * k,
          exp.var.n  = length(names.explantory.variable)
        ),
        DF.selected.para
      )
      
      ## 4.5 Fit final model with best parameters
      if (current.method == "RF") {
        set.seed(set.num + jj * k)
        now.model <- ranger(
          formula       = target.formula,
          data          = temp.train,
          num.trees     = DF.selected.para$num.trees,
          mtry          = DF.selected.para$mtry,
          min.node.size = DF.selected.para$min.node.size
        )
        
        train.pred <- predict(now.model, temp.train)$predictions
        test.pred  <- predict(now.model, temp.test)$predictions
        
      } else if (current.method == "MAX") {
        p    <- temp.train[, 1]   # OC
        data <- temp.train[, -1]  # predictors
        
        set.seed(set.num + jj * k)
        now.model <- maxnet(
          p     = p,
          data  = data,
          f     = maxnet.formula(p, data, classes = "default"),
          regmult = DF.selected.para$regmult,
          addsamplestobackground = TRUE
        )
        
        train.pred <- predict(now.model, temp.train, type = "cloglog")
        test.pred  <- predict(now.model, temp.test,  type = "cloglog")
        
        rm(p, data)
      }
      
      # Store model for this repetition
      list.SDMs[[k]] <- now.model
      
      ## 4.6 Evaluation: train & test
      # Train set
      e.model.train <- evaluate(
        p = train.pred[temp.train$OC == 1],
        a = train.pred[temp.train$OC == 0]
      )
      t.model.train <- threshold(e.model.train, "spec_sens")
      train.pred.PA <- ifelse(train.pred > t.model.train, 1, 0)
      
      # Test set
      e.model.test <- evaluate(
        p = test.pred[temp.test$OC == 1],
        a = test.pred[temp.test$OC == 0]
      )
      t.model.test <- threshold(e.model.test, "spec_sens")
      test.pred.PA <- ifelse(test.pred > t.model.test, 1, 0)
      
      # Performance summary
      save.result.performance <- data.frame(
        model            = current.method,
        k                = k,
        train.threshold  = t.model.train,
        train.AUC        = MLmetrics::AUC(y_pred = train.pred, y_true = temp.train$OC),
        train.F1         = MLmetrics::F1_Score(y_true = temp.train$OC, y_pred = train.pred.PA, positive = 1),
        train.ACC        = MLmetrics::Accuracy(y_pred = train.pred.PA, y_true = temp.train$OC),
        train.Sensitivity= MLmetrics::Sensitivity(y_true = temp.train$OC, y_pred = train.pred.PA, positive = 1),
        train.Specificity= MLmetrics::Specificity(y_true = temp.train$OC, y_pred = train.pred.PA, positive = 1),
        test.threshold   = t.model.test,
        test.AUC         = MLmetrics::AUC(y_pred = test.pred, y_true = temp.test$OC),
        test.F1          = MLmetrics::F1_Score(y_true = temp.test$OC, y_pred = test.pred.PA, positive = 1),
        test.ACC         = MLmetrics::Accuracy(y_pred = test.pred.PA, y_true = temp.test$OC),
        test.Sensitivity = MLmetrics::Sensitivity(y_true = temp.test$OC, y_pred = test.pred.PA, positive = 1),
        test.Specificity = MLmetrics::Specificity(y_true = temp.test$OC, y_pred = test.pred.PA, positive = 1)
      )
      
      # Prediction output (train + test)
      save.result.test.DF <- data.frame(
        model     = current.method,
        k         = k,
        row.num   = rownames(temp.test),
        threshold = t.model.test,
        Actual    = temp.test$OC,
        Pred      = test.pred,
        Type      = "test"
      )
      
      save.result.train.DF <- data.frame(
        model     = current.method,
        k         = k,
        row.num   = rownames(temp.train),
        threshold = t.model.train,
        Actual    = temp.train$OC,
        Pred      = train.pred,
        Type      = "train"
      )
      
      save.result.DF <- rbind(save.result.test.DF, save.result.train.DF)
      
      # Accumulate results over repetitions
      if (k == 1) {
        save.result.performance2 <- save.result.performance
        save.result.DF2          <- save.result.DF
        save.result.opt.DF2      <- save.result.opt.DF
      } else {
        save.result.performance2 <- rbind(save.result.performance2, save.result.performance)
        save.result.DF2          <- rbind(save.result.DF2,          save.result.DF)
        save.result.opt.DF2      <- rbind(save.result.opt.DF2,      save.result.opt.DF)
      }
      
      # After the 10th repetition, save results for this method
      if (k == 10) {
        SDM.para <- save.result.opt.DF2
        SDM.perf <- save.result.performance2
        SDM.pred <- save.result.DF2
        
        setwd(p.wd); setwd(folder.save)
        save(
          Final.model.DB, DB.train.num,          # PA DB after variable selection, split indices
          list.SDMs, current.method,            # Fitted SDMs and method name
          SDM.para, SDM.perf, SDM.pred,         # Parameters, performance, predictions
          names.explantory.variable,            # Explanatory variable names
          file = paste0("2_1.(R)SDM_packs_", current.method, ".RData")
        )
      }
      
      # Progress message
      print(paste0(
        jj, " / 2 SDM models, ",
        k,  " / 10 repetitions - ",
        "elapsed time: ", round((proc.time() - start.time.jj)[3], 1), " sec"
      ))
      
    } # end for k (repetitions)
  } # end for jj (method loop: RF, MAX)
})  # end system.time
