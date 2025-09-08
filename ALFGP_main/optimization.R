optimization_fix <- function(X, pid, Y, A, U, delta0, sigma0, theta0, phi0, TT0, iterations) {
  # Y is smn functional outputs for s replications and U is mn*nk basis matrix
  Y <- as.vector(Y)
  n <- nrow(X)
  p <- length(A)
  ly <- length(Y)
  m <- ly / (n)  # m-dimensional outputs corresponding to each input
  
  Fx <- cbind(rep(1, n), X)
  Fx <- cbind(Fx, pid)
  
  f <- kronecker(Fx, matrix(1, m, 1))
  ft <- kronecker(t(Fx), matrix(1, 1, m))  # transpose of f
  #F <- kronecker(matrix(1, s, 1), f)
  #Ft <- kronecker(matrix(1, 1, s), ft)  # transpose of F
  #pq <- ncol(F)
  
  
  maxLS0 <- -likelihood_fix(X, pid, Y, A, U, delta0, sigma0, theta0, phi0, TT0)
  dLS <- abs(as.numeric(maxLS0))
  i <- 0
  
  while (dLS > 1e-3 && i < iterations) {
    i <- i + 1
    
    # MLE to parameter estimation
    # 优化theta
    theta_optim <- optim(
      par = theta0,
      fn = function(theta) likelihood_fix(X, pid, Y, A, U, delta0, sigma0, theta, phi0, TT0),
      method = "L-BFGS-B",
      lower = c(1e-6,1e-6),
      upper = c(1e-3,1e-3),
      control = list(maxit = 1000)
    )
    theta0 <- theta_optim$par
    
    # 优化TT
    TT_optim <- optim(
      par = TT0,
      fn = function(TT) likelihood_fix(X, pid, Y, A, U, delta0, sigma0, theta0, phi0, TT),
      method = "L-BFGS-B",
      lower = 0.1,
      upper = pi,
      control = list(maxit = 1000)
    )
    TT0 <- TT_optim$par
    # 优化phi
    phi_optim <- optim(
      par = phi0,
      fn = function(phi) likelihood_fix(X, pid, Y, A, U, delta0, sigma0, theta0, phi, TT0),
      method = "L-BFGS-B",
      lower = 4e3,
      upper = 1.2e6,
      control = list(maxit = 1000)
    )
    phi0 <- phi_optim$par
    
    # 优化delta
    delta_optim <- optim(
      par = delta0,
      fn = function(delta) likelihood_fix(X, pid, Y, A, U, delta, sigma0, theta0, phi0, TT0),
      method = "L-BFGS-B",
      lower = 1.5,
      upper = 2,
      control = list(maxit = 1000)
    )
    delta0 <- delta_optim$par
    # 优化sigma
    sigma_optim <- optim(
      par = sigma0,
      fn = function(sigma) likelihood_fix(X, pid, Y, A, U, delta0, sigma, theta0, phi0, TT0),
      method = "L-BFGS-B",
      lower = c(1e-4),
      upper = c(1.5),
      control = list(maxit = 1000)
    )
    sigma0 <- sigma_optim$par
    
    # calculate likelihood
    maxLS <- -likelihood_fix(X, pid, Y, A, U, delta0, sigma0, theta0, phi0, TT0)
    dLS <- maxLS - maxLS0
    maxLS0 <- maxLS
  }
  
  # 计算最终结果
  library(Matrix)
  
  b <- cov_ALFGP(delta0, sigma0, phi0, theta0, TT0, U, A, X, pid)
  sigmay <- b$r 
  beta0 <- solve(ft%*%solve(sigmay)%*%f)%*%ft%*%solve(sigmay)%*%Y

  
  # 返回模型对象
  model <- list(
    theta = theta0,
    phi = phi0,
    TT = TT0,
    beta = beta0,
    sigma = sigma0,
    delta = delta0,
    iteration = i,
    maxLS0 = maxLS0
  )
  
  return(model)
}

