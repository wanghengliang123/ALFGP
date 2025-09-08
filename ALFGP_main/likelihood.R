
likelihood_fix <- function(X, pid, Y, A, U, delta, sigma, theta, phi, TT) {
  # U is a mn*nk matrix of basis functions, m denotes the hierarchy of output Y and k denotes the hierarchy of control points
  n <- nrow(X)     # the number of inputs
  ly <- length(Y)
  p <- length(A)
  k <- ncol(U)
  m <- ly/(n)  # m-dimensional outputs corresponding to each input
  
  
  Fx <- cbind(rep(1, n), X)
  Fx <- cbind(Fx, pid)
  
  f <- kronecker(Fx, matrix(1, m, 1))
  ft <- kronecker(t(Fx), matrix(1, 1, m))  # transpose of f
  #F <- kronecker(matrix(1, s, 1), f)
  #Ft <- kronecker(matrix(1, 1, s), ft)  # transpose of F
  #pq <- ncol(F)
  
  b <- cov_ALFGP(delta,sigma,phi,theta,TT, U, A, X, pid)
  sigmay <- b$r
  beta0 <- solve(ft%*%solve(sigmay)%*%f)%*%ft%*%(solve(sigmay))%*%Y
  ll <- log(det(sigmay))+t(Y-f%*%beta0)%*%solve(sigmay)%*%(Y-f%*%beta0)
  ll <- as.numeric(ll)
  result <- list(
    sigmay = sigmay,
    beta0 = beta0,
    ll = ll)
  return(result$ll)
}
