library(Matrix)
library(splines)
library(ggplot2)
library(reshape2)
library(nloptr)

setwd("../ALFGP/")
source('ALFGP_main/basismatrix.R')
source('ALFGP_main/corrGaussian.R')
source('ALFGP_main/correxponent.R')
source('ALFGP_main/Cov_ALFGP.R')
source('ALFGP_main/hypersphere.R')
source('ALFGP_main/likelihood.R')
source('ALFGP_main/optimization_high.R')
source('ALFGP_main/optimization_fast.R')
source('ALFGP_main/predict.R')


data_list <- list()
for (j in 1:100) {
  
  # Sample size and parameter settings
  n <- 30          # Sample size
  q <- 3           # The number of levels of the qualitative factor (3 types of materials)
  p_quant <- 2     # The number of quantitative factors
  m <- 20          # The number of observation points for each sample
  
  
  X_quant <- matrix(0, nrow = n, ncol = p_quant)
  X_quant[, 1] <- runif(n, min = 20, max = 80)  
  X_quant[, 2] <- runif(n, min = 1, max = 10)   
  
  
  X_qual <- as.matrix(sample(1:q, n, replace = TRUE), ncol = 1)
  
 
  t <- seq(0, 1, length.out = m)
  
  
  basis_functions <- list(
   
    function(t) 2 * t^2 + sin(4 * pi * t),
    
    function(t) 3 * t + 0.5 * cos(2 * pi * t),
    
    function(t) 1.5 * t^3 + 2 * t + sin(pi * t)
  )
  
  
  Y <- matrix(0, nrow = n, ncol = m)
  
  for (i in 1:n) {
    
    
    t_i <- t
    
   
    base_func <- basis_functions[[X_qual[i, 1]]](t_i)
    
    temp_effect <- (X_quant[i, 1] / 100) * (2 * t_i - 1)  
    pres_effect <- (X_quant[i, 2] / 5) * (t_i^2 - 2 * t_i)  
    
    noise <- rnorm(m, 0, 0.04)
    
    Y[i,] <- base_func + temp_effect + pres_effect + noise
  }
  run_data <- data.frame(
    x1 =X_quant[, 1], x2 = X_quant[, 2], z1 = X_qual
  )
  for (i in seq_along(t)) {
    col_name <- paste0("t_", sprintf("%02d", i))  
    run_data[[col_name]] <- Y[,i]
  }
  data_list[[j]] <- run_data
}

for (k in 1:100) {
  filename <- sprintf("simulation1/simulation1_data/simulation1_data_%03d.csv", k)  
  write.csv(data_list[[k]], filename, row.names = FALSE)
}

csv_files <- list.files("simulation1/simulation1_data", pattern = "\\.csv$", full.names = TRUE)

write.csv(M_total, "simulation1/simulation1_data/simulation1_X.csv", row.names = FALSE)
results_df <- data.frame(
  file = character(),
  test_number = integer(),
  rmse = numeric(),
  running_time = numeric(),
  stringsAsFactors = FALSE
)

for (file in csv_files) {
  
  data <- read.csv(file)
  
  
  X_quant_total <- as.matrix(data[, paste0("x", 1:2)])
  
  X_qual_total <- as.matrix(data[, paste0("z", 1)])
  n_runs <- 30  
  m <- 20
  n <- n_runs
  Y_total <- as.matrix(data[, paste0("t_", sprintf("%02d", 1:m))])
  m_transformed_total <- matrix(t(Y_total), ncol = 1)
  
  
  X_test_total <- matrix(X_quant_total[1:10,],10,2)
  X_qltest_total <- matrix(X_qual_total[1:10,],10,1)
  for ( test in 1:10) {
    
    X_quant <- X_quant_total[-test,]
    X_qual <- matrix(X_qual_total[-test,])
    Y <- Y_total[-test,]
    m_transformed <- matrix(t(Y), ncol = 1)
    X_test <- matrix(X_test_total[test,],1,2)
    X_qltest <- matrix(as.numeric(X_qltest_total[test,]),1,1)
    t_domain <- seq(0, 1, length.out = m)
    M_total <- matrix(,m,n)
    
    for (i in 1:n) {
      M_total[,i] <- t(t_domain)
    }
    M <- M_total[,-test]
    
    # Define B - spline parameters
    d <- 3     # Spline order (degree)
    p <- 10     # Number of control points
    MT <- M   
    
    # Generate node vectors（knots）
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
    ss <- MT[, 1]
    knots <- c(rep(0, d), seq(0, 1, length.out = p-d+1), rep(1, d))
    U <- basismatrix(d, p, knots, t(ss))
    iterations=100
    TT1=c(0.3,0.5,0.4)
    A1 <- seq(1, p, by = 1)  
    phi1=c(40000)
    theta1=c(1e-6,1e-3)
    sigma1=c(0.5)
    delta1=1
    
    start_time <- Sys.time()
    prey <- predict_ALFGP(X_quant, X_qual, m_transformed, X_test, X_qltest, U, A1, Bm, delta1, sigma1, theta1, phi1, TT1,iterations)
    end_time <- Sys.time()
    time <- end_time-start_time
    rmse <- sqrt(mean((prey[[1]]-Y_total[test,])^2))
    cat("the rmse for the test is:", rmse,  "\n")
    plot(t_domain, Y_total[test,], col = "blue",ylim = c(-1,4))
    lines(t_domain,prey[[1]],type='l',col = "red")
    cat("the total running time for the 30 iterations is:", time,  "\n") 
    
    results_df <- rbind(results_df, data.frame(
      file = basename(file),
      test_number = test,
      rmse = rmse,
      running_time = time
    ))
  }
  
  
  cat("File:", basename(file),  "\n")
}
ggplot(results_df, aes(y = rmse)) +
  geom_boxplot(fill = "skyblue", alpha = 0.7) +
  labs(title = "The distribution of RMSE for all tests", 
       y = "RMSE") +
  theme_minimal()


#write.csv(results_df, "simulation1/rmse_simulation1_ALFGP.csv", row.names = FALSE)





