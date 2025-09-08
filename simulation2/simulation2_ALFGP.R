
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
  # Generate random data (taking the normal distribution as an example here)
  p <- 7  
  q <- 5  
  x_lower <- 0  
  x_upper <- 1  
  z_levels <- list(
    z1 = c(1, 2),  
    z2 = c(1, 2),  
    z3 = c(1, 2, 3),  
    z4 = c(1, 2, 3),  
    z5 = c(1, 2, 3, 4)  
  )
  
  # Define the functional response model
  functional_response <- function(x, z, t) {
    term1 <- sum(sapply(1:5, function(i) {
      exp(-x[i]) * cos(4 * z[[paste0("z", 6 - i)]]) * sin(4 * x[i + 2]) * atan(10*t-5)  
    }))
    term2 <- exp(-x[6]) * cos(4 * z$z1) * sin(4 * z$z1) * cos(5*t)  
    term3 <- exp(-x[7]) * cos(4 * x[7]) * sin(4 * z$z2) * cos(5*t) 
    term4 <- 0.3*((10*t)^2)
    noise <- rnorm(n, 0, 0.5)
    return(term1 + term2 + term3 + term4 + noise)
  }
  
  n_runs <- 30  
  m <- 20
  n <- n_runs
  t_domain <- seq(0, 1, length.out = m)  
  experiment_data <- data.frame()  
  
  for (run in 1:n_runs) {
    x_vals <- runif(p, min = x_lower, max = x_upper)  
    z_vals <- lapply(z_levels, function(levs) sample(levs, 1))  
    y_vals <- functional_response(x_vals, z_vals, t_domain)  
    run_data <- data.frame(
      x1 = x_vals[1], x2 = x_vals[2], x3 = x_vals[3], x4 = x_vals[4], 
      x5 = x_vals[5], x6 = x_vals[6], x7 = x_vals[7],
      z1 = z_vals$z1, z2 = z_vals$z2, z3 = z_vals$z3, 
      z4 = z_vals$z4, z5 = z_vals$z5
    )
    for (i in seq_along(t_domain)) {
      col_name <- paste0("t_", sprintf("%02d", i))  
      run_data[[col_name]] <- y_vals[i]
    }
    experiment_data <- rbind(experiment_data, run_data)
  }
  data_list[[j]] <- experiment_data
}



for (k in 1:100) {
  filename <- sprintf("simulation2/simulation2_data_%03d.csv", k)  
  write.csv(data_list[[k]], filename, row.names = FALSE)
}


csv_files <- list.files("simulation2/simulation2_data", pattern = "\\.csv$", full.names = TRUE)



results_df <- data.frame(
  file = character(),
  test_number = integer(),
  rmse = numeric(),
  running_time = numeric(),
  stringsAsFactors = FALSE
)


for (file in csv_files) {
  
  data <- read.csv(file)
  
  
  X_quant_total <- as.matrix(data[, paste0("x", 1:7)])
  
  X_qual_total <- as.matrix(data[, paste0("z", 1:5)])
  n_runs <- 30  
  m <- 10
  n <- n_runs
  Y_total <- as.matrix(data[, paste0("t_", sprintf("%02d", 1:m))])
  m_transformed_total <- matrix(t(Y_total), ncol = 1)
  
  
  X_test_total <- matrix(X_quant_total[1:10,],10,7)
  X_qltest_total <- matrix(X_qual_total[1:10,],10,5)
  for ( test in 1:10) {
    
    X_quant <- X_quant_total[-test,]
    X_qual <- X_qual_total[-test,]
    Y <- Y_total[-test,]
    m_transformed <- matrix(t(Y), ncol = 1)
    X_test <- matrix(X_test_total[test,],1,7)
    X_qltest <- matrix(as.numeric(X_qltest_total[test,]),1,5)
    t_domain <- seq(0, 1, length.out = m)
    M_total <- matrix(,m,n)
    
    for (i in 1:n) {
      M_total[,i] <- t(t_domain)
    }
    M <- M_total[,-test]
    
    # Define B - spline parameters
    d <- 2     # Spline order (degree)
    p <- 5     # Number of control points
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
    A1 <- seq(1, p, by = 1) 
    TT1 <- c(0.49, 0.49, 0.50, 0.49, 0.40, 0.49, 0.39, 0.49, 1.90, 1.00, 1.20, 1.29, 1.49, 1.80)
    phi1 <- rep(4e4, 5)
    theta1 <- rep(1e-3, 35)
    sigma1 <- c(0.47, 0.33, 0.19, 0.41, 0.51)
    delta1 <- c(0.1,0.1,0.1,0.1,0.1)
    
    start_time <- Sys.time()
    prey <- predict_ALFGP(X_quant, X_qual, m_transformed, X_test, X_qltest, U, A1, Bm, delta1, sigma1, theta1, phi1, TT1,iterations)
    end_time <- Sys.time()
    time <- end_time-start_time
    rmse <- sqrt((mean(prey[[1]]-Y_total[test,])^2))
    cat("the rmse for the test is:", rmse,  "\n")
    plot(t_domain, Y_total[test,], col = "blue",ylim = c(-1,35))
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


#write.csv(results_df, "rmse_simulation2_ALFGP.csv", row.names = FALSE)

results_df <- read.csv("simulation2/rmse_simulation2_ALFGP.csv")


