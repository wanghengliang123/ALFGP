
optimization_high <- function(X, pid, Y, A, U, delta0, sigma0, theta0, phi0, TT0, iterations) {
  # Y is mn functional outputs for s replications and U is mn*nk basis matrix
  Y <- as.vector(Y)
  n <- nrow(X)
  p <- length(A)
  ly <- length(Y)
  m <- ly / n  # m-dimensional outputs corresponding to each input
  mn <- nrow(U)
  
  Nqt <- ncol(X)          # The number of quantitative factors
  Nql <- ncol(pid)        # The number of qualitative factors
  
  # The maximum number of levels for each qualitative factor
  if(!is.matrix(X_qual)) {
    pid <- as.matrix(pid)
  }
  if(ncol(pid) == 0) {
    
    stop("Error: The matrix has no columns!")
  } else if(ncol(pid) == 1) {
    
    Nl <- apply(pid, 2, max)
  } else {
    
    Nl <- apply(pid[, 1:ncol(pid)], 2, max)
  } 
  
  Np <- Nl * (Nl - 1) / 2  # The number of parameters required for each qualitative factor
  
  Fx <- cbind(rep(1, n), X)
  Fx <- cbind(Fx, pid)
  
  f <- kronecker(Fx, matrix(1, m, 1))
  ft <- kronecker(t(Fx), matrix(1, 1, m))  # transpose of f
  
  # Define parameter boundaries
  lower_bounds <- c(
    rep(0.01, length(delta1)),   
    rep(1e-4, length(sigma1)),  
    rep(1e-8, length(theta1)),  
    rep(0, length(TT1)),        
    rep(1, length(phi1))        
  )
  
  upper_bounds <- c(
    rep(6, length(delta1)),                
    rep(10, length(sigma1)),    
    rep(1e-2, length(theta1)),  
    rep(pi, length(TT1)),       
    rep(1.2e6, length(phi1))   
  )
  
  initial_params <- c(delta0, sigma0, theta0, TT0, phi0)
  
  # Define the objective function that optimizes all parameters simultaneously
  objective_function <- function(params) {
    
    delta <- params[1:Nql]
    sigma <- params[(Nql+1):(Nql*2)]
    theta <- params[(2*Nql+1):(Nql*2+Nql*Nqt)]
    TT <- params[(Nql*2+Nql*Nqt+1):(Nql*2+Nql*Nqt+sum(Np))]
    phi <- params[(Nql*2+Nql*Nqt+sum(Np)+1):(Nql*2+Nql*Nqt+sum(Np)+Nql)]
    
    return(likelihood_fix(X, pid, Y, A, U, delta, sigma, theta, phi, TT))
  }
  
  # Define the gradient function (if possible, providing an analytical gradient will be faster)
  gradient_function <- function(params) {
   
    delta <- params[1:Nql]
    sigma <- params[(Nql+1):(Nql*2)]
    theta <- params[(2*Nql+1):(Nql*2+Nql*Nqt)]
    TT <- params[(Nql*2+Nql*Nqt+1):(Nql*2+Nql*Nqt+sum(Np))]
    phi <- params[(Nql*2+Nql*Nqt+sum(Np)+1):(Nql*2+Nql*Nqt+sum(Np)+Nql)]
    
    eps <- 1e-7
    grad <- numeric(length(params))
    
    for (i in 1:length(params)) {
      params_plus <- params
      params_plus[i] <- params_plus[i] + eps
      
      f_plus <- objective_function(params_plus)
      f_minus <- objective_function(params)
      
      grad[i] <- (f_plus - f_minus) / eps
    }
    
    return(grad)
  }
  
  # Configure optimization parameters
  opts <- list(
    algorithm = "NLOPT_LD_LBFGS",  
    xtol_rel = 1e-3,
    maxeval = iterations,
    print_level = 0
  )
  
 
  result <- nloptr(
    x0 = initial_params,
    eval_f = objective_function,
    eval_grad_f = gradient_function,  
    lb = lower_bounds,
    ub = upper_bounds,
    opts = opts
  )
  
  delta0 <- result$solution[1:Nql]
  sigma0 <- result$solution[(Nql+1):(Nql*2)]
  theta0 <- result$solution[(2*Nql+1):(Nql*2+Nql*Nqt)]
  TT0 <- result$solution[(Nql*2+Nql*Nqt+1):(Nql*2+Nql*Nqt+sum(Np))]
  phi0 <- result$solution[(Nql*2+Nql*Nqt+sum(Np)+1):(Nql*2+Nql*Nqt+sum(Np)+Nql)]
  
  b <- cov_ALFGP(delta0, sigma0, phi0, theta0, TT0, U, A, X, pid)
  sigmay <- b$r 
  beta0 <- solve(ft%*%solve(sigmay)%*%f)%*%ft%*%solve(sigmay)%*%Y
  
  model <- list(
    theta = theta0,
    phi = phi0,
    TT = TT0,
    beta = beta0,
    sigma = sigma0,
    delta = delta0,
    iteration = result$iterations,
    maxLS0 = -result$objective
  )
  
  return(model)
}
