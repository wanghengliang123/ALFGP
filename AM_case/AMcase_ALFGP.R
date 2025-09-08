library(Matrix)
library(splines)
library(ggplot2)
library(reshape2)
library(nloptr)

setwd("../ALFGP")
source('ALFGP_main/basismatrix.R')
source('ALFGP_main/corrGaussian.R')
source('ALFGP_main/correxponent.R')
source('ALFGP_main/Cov_ALFGP.R')
source('ALFGP_main/hypersphere.R')
source('ALFGP_main/likelihood.R')
source('ALFGP_main/optimization_high.R')
source('ALFGP_main/optimization_fast.R')
source('ALFGP_main/predict.R')


csv_files <- list.files("AM_case/AMcase_data", pattern = "\\.csv$", full.names = TRUE)

results_df <- data.frame(
  test_number = integer(),
  rmse = numeric(),
  running_time = numeric(),
  stringsAsFactors = FALSE
)

  datay <- read.csv("AM_case/AMcase_data/TestForce_matrix.csv")
  dataM <- read.csv("AM_case/AMcase_data/scaled_strain_matrix.csv")
  X <- read.csv("AM_case/latin_hypercube_design.csv")
  
  X_quant_total <- as.matrix(X[, 1:4])
  
  X_qual_total <- as.matrix(X[,5],30,1)
  n_runs <- 30  
  m <- 15
  n <- n_runs
  Y_total <- as.matrix(datay)
  m_transformed_total <- matrix(t(Y_total), ncol = 1)
  M_total <- t(as.matrix(dataM))
 
  
  for ( test in 1:30) {
    
    X_quant <- X_quant_total[-test,]
    X_qual <- as.matrix(X_qual_total[-test,])
    
    Y <- Y_total[-test,]
    m_transformed <- matrix(t(Y), ncol = 1)
    
    X_test <- matrix(X_quant_total[test,],1,4)
    X_qltest <- matrix(as.numeric(X_qual_total[test,]),1,1)
    
    M <- M_total[,-test]
    
    # Define B - spline parameters
    d <- 3    # Spline order (degree)
    p <- 15    # Number of control points
    MT <- M   
    
    knots <- c(rep(0, d), seq(0, 1, length.out = p - d + 1), rep(1, d))
    I <- diag(n-1)
    # Calculate the B - spline basis function matrix
    
    Bm <- matrix(, nrow = 0, ncol = 0)
    for (i in 1:(n-1)) {
      ss <- MT[, i]
      knots <- c(rep(0, d), seq(0, 1, length.out = p-d+1), rep(1, d))
      U <- basismatrix(d, p, knots, t(ss))
      U <- kronecker(I[, i, drop = FALSE], U)
      
      if (ncol(Bm) == 0) {
        Bm <- U
      } else {
        Bm <- cbind(Bm, U)
      }
    }
    ss <- M_total[, test]
    knots <- c(rep(0, d), seq(0, 1, length.out = p-d+1), rep(1, d))
    U <- basismatrix(d, p, knots, t(ss))
    iterations=100
    A1 <- seq(1, p, by = 1) 
    TT1=c(0.5, 0.4,0.3, 0.7, 0.8, 0.5)
    phi1=c(40000)
    theta1=c(1e-3,1e-3,1e-4,1e-4)
    sigma1=c(0.3)
    delta1=c(1.2)
    
    start_time <- Sys.time()
    prey <- predict_ALFGP(X_quant, X_qual, m_transformed, X_test, X_qltest, U, A1, Bm, delta1, sigma1, theta1, phi1, TT1,iterations)
    end_time <- Sys.time()
    time <- end_time-start_time
    rmse <- sqrt(mean((prey[[1]]-Y_total[test,])^2))
    cat("the rmse for the test is:", rmse,  "\n")
    plot(M_total[,test], Y_total[test,], col = "blue",ylim = c(0,5))
    lines(M_total[,test],prey[[1]],type='l',col = "red")
    cat("the total running time for the 10 iterations is:", time,  "\n") 
    
    results_df <- rbind(results_df, data.frame(
      test_number = test,
      rmse = rmse,
      running_time = time
    ))
  }
ggplot(results_df, aes(y = rmse)) +
    geom_boxplot(fill = "skyblue", alpha = 0.7) +
    labs(title = "RMSE distribution of all tests", 
         y = "RMSE") +
    theme_minimal()  


  
#write.csv(results_df, "AM_case/rmse_AMcase_ALFGP.csv", row.names = FALSE)
#results_df <- read.csv("AM_case/rmse_AMcase_ALFGP.csv")


  
  
  