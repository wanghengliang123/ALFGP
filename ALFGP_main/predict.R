

predict_ALFGP <- function(X_quant, X_qual, m_transformed, X_test, X_qltest, U, A1, Bm, delta0, sigma0, theta0, phi0, TT0,iterations)
{ 
  
  n <- nrow(X_quant)  # Sample size
  p <- ncol(X_quant)  # Quantitative factor dimension
  mn <- nrow(Bm)
  Nqt <- ncol(X_quant)  # The number of quantitative factors
  Nql <- ncol(X_qual)   # The number of qualitative factors
  if(!is.matrix(X_qual)) {
    X_qual <- as.matrix(X_qual)
  }
  if(ncol(X_qual) == 0) {
    stop("Error: The matrix has no columns！")
  } else if(ncol(X_qual) == 1) {
    
    Nl <- apply(X_qual, 2, max)
  } else {
    
    Nl <- apply(X_qual[, 1:ncol(X_qual)], 2, max)
  }
  Np <- Nl * (Nl - 1) / 2  # 每个定性因子所需参数数量
  aa <- optimization_high(X_quant, X_qual, m_transformed, A1, Bm, delta0, sigma0, theta0, phi0, TT0, iterations)
  
  if (Nql == 1) {
    # Situation of single qualitative factor 
    CC1 <- PD(aa$TT)
    
    HH1 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH1[i,1] <- CC1[X_qual[i,1],X_qltest[1]]
    }
    
    RR1 <- corrGaussian(aa$theta[1:p],X_quant,X_test)
    
    sigmayy <- cov_ALFGP(aa$delta,aa$sigma, aa$phi, aa$theta, aa$TT, Bm, A1, X_quant, X_qual)
    sigmayyy <- sigmayy$r
    
    Csy <- aa$sigma*(Bm%*%((RR1*HH1)%x%sigmayy$ZZ[[1]]))
    sigmas <- aa$sigma[1]*sigmayy$ZZ[[1]]
    
    Fx <- cbind(rep(1, n), X_quant)
    Fx <- cbind(Fx, X_qual)
    f <- kronecker(Fx, matrix(1, m, 1))
    ft <- kronecker(t(Fx), matrix(1, 1, m))
    
    s <- t(Csy)%*%solve(sigmayyy)%*%(m_transformed-f%*%aa$beta)
    covs <- sigmas-t(Csy)%*%solve(sigmayyy)%*%Csy
    
    ff <- cbind(rep(1, 1), X_test)
    FF <- cbind(ff, X_qltest)
    fft <- kronecker(FF, matrix(1, m, 1))
    prey <- fft%*%(aa$beta)+U%*%s
    prey.sd <- U%*%covs%*%t(U)
    prey.sd <- diag(prey.sd)
  }
  else if (Nql == 2) {
    
    CC1 <- PD(aa$TT[1:Np[1]])
    CC2 <- PD(aa$TT[[(Np[1]+1):(Np[1]+Np[2])]])
    
    HH1 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH1[i,1] <- CC1[X_qual[i,1],X_qltest[1]]
    }
    HH2 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH2[i,1] <- CC2[X_qual[i,2],X_qltest[2]]
    }
    
    RR1 <- corrGaussian(aa$theta[1:p],X_quant,X_test)
    RR2 <- corrGaussian(aa$theta[(p+1):(2*p)],X_quant,X_test)
    
    sigmayy <- cov_ALFGP(aa$delta,aa$sigma, aa$phi, aa$theta, aa$TT, Bm, A1, X_quant, X_qual)
    sigmayyy <- sigmayy$r
    
    Csy <- aa$sigma[1]*(Bm%*%((RR1*HH1)%x%sigmayy$ZZ[[1]]))+
      aa$sigma[2]*(Bm%*%((RR2*HH2)%x%sigmayy$ZZ[[2]]))
    sigmas <- aa$sigma[1]*sigmayy$ZZ[[1]]+
      aa$sigma[2]*sigmayy$ZZ[[2]]
    
    Fx <- cbind(rep(1, n), X_quant)
    Fx <- cbind(Fx, X_qual)
    f <- kronecker(Fx, matrix(1, m, 1))
    ft <- kronecker(t(Fx), matrix(1, 1, m))
    
    s <- t(Csy)%*%solve(sigmayyy)%*%(m_transformed-f%*%aa$beta)
    covs <- sigmas-t(Csy)%*%solve(sigmayyy)%*%Csy
    
    ff <- cbind(rep(1, 1), X_test)
    FF <- cbind(ff, X_qltest)
    fft <- kronecker(FF, matrix(1, m, 1))
    
    prey <- fft%*%(aa$beta)+U%*%s
    prey <- as.matrix(prey) 
    prey.sd <- U%*%covs%*%t(U)
    prey.sd <- diag(prey.sd)
  }
  else if (Nql == 3) {
    
    CC1 <- PD(aa$TT[1:Np[1]])
    CC2 <- PD(aa$TT[[(Np[1]+1):(Np[1]+Np[2])]])
    CC3 <- PD(aa$TT[[(Np[1]+Np[2]+1):(Np[1]+Np[2]+Np[3])]])
    
    HH1 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH1[i,1] <- CC1[X_qual[i,1],X_qltest[1]]
    }
    HH2 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH2[i,1] <- CC2[X_qual[i,2],X_qltest[2]]
    }
    HH3 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH3[i,1] <- CC3[X_qual[i,3],X_qltest[3]]
    }
    
    RR1 <- corrGaussian(aa$theta[1:p],X_quant,X_test)
    RR2 <- corrGaussian(aa$theta[(p+1):(2*p)],X_quant,X_test)
    RR3 <- corrGaussian(aa$theta[(2*p+1):(3*p)],X_quant,X_test)
   
    sigmayy <- cov_ALFGP(aa$delta,aa$sigma, aa$phi, aa$theta, aa$TT, Bm, A1, X_quant, X_qual)
    sigmayyy <- sigmayy$r
    
    Csy <- aa$sigma[1]*(Bm%*%((RR1*HH1)%x%sigmayy$ZZ[[1]]))+
      aa$sigma[2]*(Bm%*%((RR2*HH2)%x%sigmayy$ZZ[[2]]))+
      aa$sigma[3]*(Bm%*%((RR3*HH3)%x%sigmayy$ZZ[[3]]))
    
    sigmas <- aa$sigma[1]*sigmayy$ZZ[[1]]+
      aa$sigma[2]*sigmayy$ZZ[[2]]+
      aa$sigma[3]*sigmayy$ZZ[[3]]
      
    Fx <- cbind(rep(1, n), X_quant)
    Fx <- cbind(Fx, X_qual)
    f <- kronecker(Fx, matrix(1, m, 1))
    ft <- kronecker(t(Fx), matrix(1, 1, m))
    
    s <- t(Csy)%*%solve(sigmayyy)%*%(m_transformed-f%*%aa$beta)
    covs <- sigmas-t(Csy)%*%solve(sigmayyy)%*%Csy
    
    ff <- cbind(rep(1, 1), X_test)
    FF <- cbind(ff, X_qltest)
    fft <- kronecker(FF, matrix(1, m, 1))
    
    prey <- fft%*%(aa$beta)+U%*%s
    prey <- as.matrix(prey) 
    prey.sd <- U%*%covs%*%t(U)
    prey.sd <- diag(prey.sd)
  }
  else if (Nql == 4) {
   
    CC1 <- PD(aa$TT[1:Np[1]])
    CC2 <- PD(aa$TT[[(Np[1]+1):(Np[1]+Np[2])]])
    CC3 <- PD(aa$TT[[(Np[1]+Np[2]+1):(Np[1]+Np[2]+Np[3])]])
    CC4 <- PD(aa$TT[(Np[1]+Np[2]+Np[3]+1):(Np[1]+Np[2]+Np[3]+Np[4])])
   
    HH1 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH1[i,1] <- CC1[X_qual[i,1],X_qltest[1]]
    }
    HH2 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH2[i,1] <- CC2[X_qual[i,2],X_qltest[2]]
    }
    HH3 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH3[i,1] <- CC3[X_qual[i,3],X_qltest[3]]
    }
    HH4 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH4[i,1] <- CC4[X_qual[i,4],X_qltest[4]]
    }
    
    RR1 <- corrGaussian(aa$theta[1:p],X_quant,X_test)
    RR2 <- corrGaussian(aa$theta[(p+1):(2*p)],X_quant,X_test)
    RR3 <- corrGaussian(aa$theta[(2*p+1):(3*p)],X_quant,X_test)
    RR4 <- corrGaussian(aa$theta[(3*p+1):(4*p)],X_quant,X_test)
    
    sigmayy <- cov_ALFGP(aa$delta,aa$sigma, aa$phi, aa$theta, aa$TT, Bm, A1, X_quant, X_qual)
    sigmayyy <- sigmayy$r
    
    Csy <- aa$sigma[1]*(Bm%*%((RR1*HH1)%x%sigmayy$ZZ[[1]]))+
      aa$sigma[2]*(Bm%*%((RR2*HH2)%x%sigmayy$ZZ[[2]]))+
      aa$sigma[3]*(Bm%*%((RR3*HH3)%x%sigmayy$ZZ[[3]]))+
      aa$sigma[4]*(Bm%*%((RR4*HH4)%x%sigmayy$ZZ[[4]]))
    
    sigmas <- aa$sigma[1]*sigmayy$ZZ[[1]]+
      aa$sigma[2]*sigmayy$ZZ[[2]]+
      aa$sigma[3]*sigmayy$ZZ[[3]]+
      aa$sigma[4]*sigmayy$ZZ[[4]]
    
    Fx <- cbind(rep(1, n), X_quant)
    Fx <- cbind(Fx, X_qual)
    f <- kronecker(Fx, matrix(1, m, 1))
    ft <- kronecker(t(Fx), matrix(1, 1, m))
    
    s <- t(Csy)%*%solve(sigmayyy)%*%(m_transformed-f%*%aa$beta)
    covs <- sigmas-t(Csy)%*%solve(sigmayyy)%*%Csy
    
    ff <- cbind(rep(1, 1), X_test)
    FF <- cbind(ff, X_qltest)
    fft <- kronecker(FF, matrix(1, m, 1))
    
    prey <- fft%*%(aa$beta)+U%*%s
    prey <- as.matrix(prey) 
    prey.sd <- U%*%covs%*%t(U)
    prey.sd <- diag(prey.sd)
  }
  else if (Nql == 5) {
    
    CC1 <- PD(aa$TT[1:Np[1]])
    CC2 <- PD(aa$TT[(Np[1]+1):(Np[1]+Np[2])])
    CC3 <- PD(aa$TT[(Np[1]+Np[2]+1):(Np[1]+Np[2]+Np[3])])
    CC4 <- PD(aa$TT[(Np[1]+Np[2]+Np[3]+1):(Np[1]+Np[2]+Np[3]+Np[4])])
    CC5 <- PD(aa$TT[(Np[1]+Np[2]+Np[3]+Np[4]+1):(Np[1]+Np[2]+Np[3]+Np[4]+Np[5])])
    
    HH1 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH1[i,1] <- CC1[X_qual[i,1],X_qltest[1]]
    }
    HH2 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH2[i,1] <- CC2[X_qual[i,2],X_qltest[2]]
    }
    HH3 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH3[i,1] <- CC3[X_qual[i,3],X_qltest[3]]
    }
    HH4 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH4[i,1] <- CC4[X_qual[i,4],X_qltest[4]]
    }
    HH5 <- matrix(NA,n,1)
    for (i in 1:n) {
      HH5[i,1] <- CC5[X_qual[i,5],X_qltest[5]]
    }
    
    RR1 <- corrGaussian(aa$theta[1:p],X_quant,X_test)
    RR2 <- corrGaussian(aa$theta[(p+1):(2*p)],X_quant,X_test)
    RR3 <- corrGaussian(aa$theta[(2*p+1):(3*p)],X_quant,X_test)
    RR4 <- corrGaussian(aa$theta[(3*p+1):(4*p)],X_quant,X_test)
    RR5 <- corrGaussian(aa$theta[(4*p+1):(5*p)],X_quant,X_test)
    
    sigmayy <- cov_ALFGP(aa$delta,aa$sigma, aa$phi, aa$theta, aa$TT, Bm, A1, X_quant, X_qual)
    sigmayyy <- sigmayy$r
    
    Csy <- aa$sigma[1]*(Bm%*%((RR1*HH1)%x%sigmayy$ZZ[[1]]))+
           aa$sigma[2]*(Bm%*%((RR2*HH2)%x%sigmayy$ZZ[[2]]))+
           aa$sigma[3]*(Bm%*%((RR3*HH3)%x%sigmayy$ZZ[[3]]))+
           aa$sigma[4]*(Bm%*%((RR4*HH4)%x%sigmayy$ZZ[[4]]))+
           aa$sigma[5]*(Bm%*%((RR5*HH5)%x%sigmayy$ZZ[[5]]))
    
    sigmas <- aa$sigma[1]*sigmayy$ZZ[[1]]+
              aa$sigma[2]*sigmayy$ZZ[[2]]+
              aa$sigma[3]*sigmayy$ZZ[[3]]+
              aa$sigma[4]*sigmayy$ZZ[[4]]+
              aa$sigma[5]*sigmayy$ZZ[[5]]
    
    Fx <- cbind(rep(1, n), X_quant)
    Fx <- cbind(Fx, X_qual)
    f <- kronecker(Fx, matrix(1, m, 1))
    ft <- kronecker(t(Fx), matrix(1, 1, m))
    
    s <- t(Csy)%*%solve(sigmayyy)%*%(m_transformed-f%*%aa$beta)
    covs <- sigmas-t(Csy)%*%solve(sigmayyy)%*%Csy
    
    ff <- cbind(rep(1, 1), X_test)
    FF <- cbind(ff, X_qltest)
    fft <- kronecker(FF, matrix(1, m, 1))
    
    prey <- fft%*%(aa$beta)+U%*%s
    prey <- as.matrix(prey)
    
    prey.sd <- U%*%covs%*%t(U)
    prey.sd <- diag(prey.sd)
  }
  
return(list(prey=prey,prey.sd=prey.sd))

}


