X_quant <- X_quant_total
X_qual <- as.matrix(X_qual_total)

Y <- Y_total[,21:30]
m_transformed <- matrix(t(Y), ncol = 1)

X_test <- matrix(X_test_total[1,],1,4)
X_qltest <- matrix(as.numeric(X_qltest_total[1,]),1,1)

M <- M_total[21:30,]


d <- 3  
p <- 20    
MT <- M   

knots <- c(rep(0, d), seq(0, 1, length.out = p - d + 1), rep(1, d))
I <- diag(n-1)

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
ss <- MT[,1]
knots <- c(rep(0, d), seq(0, 1, length.out = p-d+1), rep(1, d))
U <- basismatrix(d, p, knots, t(ss))
iterations=100
A1 <- seq(1, p, by = 1) 
TT1=c(0.5, 0.4,0.3, 0.7, 0.8, 0.5)
phi1=c(40000)
theta1=c(1e-3,1e-3,1e-4,1e-4)
sigma1=c(0.3)
delta1=c(1.2)
BB=likelihood_fix(X_quant, X_qual, m_transformed, A1, Bm, delta1, sigma1, theta1, phi1, TT1)
aa=optimization_fix_fast(X_quant, X_qual, m_transformed, A1, Bm, delta1, sigma1, theta1, phi1, TT1,iterations)



CCt <- PD(aa$TT)
HHt <- matrix(NA,n-1,1)
for (i in 1:n-1) {
  HHt[i,1] <- CCt[X_qual[i,1],2]
  
}
RRt <- corrGaussian(aa$theta,X_quant,X_test)
sigmayy <- cov_ALFGP(aa$delta,aa$sigma, aa$phi, aa$theta, aa$TT, Bm, A1, X_quant, X_qual)
sigmayyy <- sigmayy$r
Csy <- aa$sigma*(Bm%*%((RRt*HHt)%x%sigmayy$ZZ[[1]]))
Fx <- cbind(rep(1, n-1), X_quant)
Fx <- cbind(Fx, X_qual)
m=30
f <- kronecker(Fx, matrix(1, m, 1))
ft <- kronecker(t(Fx), matrix(1, 1, m))
s <- t(Csy)%*%solve(sigmayyy)%*%(m_transformed-f%*%aa$beta)

ff <- cbind(rep(1, 1), X_test)
FF <- cbind(ff, X_qltest)
fft <- kronecker(FF, matrix(1, m, 1))
ss <- MT[, 1]
knots <- c(rep(0, d), seq(0, 1, length.out = p-d+1), rep(1, d))
U <- basismatrix(d, p, knots, t(ss))



yyyy = fft%*%(aa$beta)+U%*%s
YYYY =as.matrix(yyyy)
YYYY
Y_total[4,]
