#' @example
#' pid1=matrix(c(1,2,3,2,3,2,1,3))
#' CC1=c(0.8,0.9,0.8)
#' n=length(pid)
#' X1=matrix(1:16,8,2)
#' A1 <- seq(1, 7, by = 1)  
#' phi1=5
#' theta1=c(0.5,0.6)
#'sigma1=c(0.8)
#' b <- cov_ALFGP(sigma1,phi1,theta1,CC1, B, A1,X1, pid1)
#'b$r


cov_ALFGP <- function(delta,sigma,phi,theta,TT, U, A, X, pid) {
  library(Matrix)
  # cov_ADD  Additive unrestrictive correlation function for computer models
  # Covariance function for handling quantitative and qualitative factors (supporting 1 to 5 qualitative factors)
  
  # Instructions for input parameters:
  # d      : Component differences (matrix) among quantitative factors
  # pid    : Point pairs (matrix) of qualitative factor levels
  # theta  : Vectors containing variance and related parameters
  
  # Output:
  # r      : The covariance value (vector) of each pair of points
  # CC     : List of cross - covariance matrices within factors
  
  n <- nrow(X)  # Number of differences
  p <- ncol(X)  # Quantitative factor dimension
  mn <- nrow(U)
  
  Nqt <- ncol(X)          # The number of quantitative factors
  Nql <- ncol(pid)        # The number of qualitative factors
  
  if(!is.matrix(X_qual)) {
    pid <- as.matrix(pid)
  }
  if(ncol(pid) == 0) {
    stop("Error: The matrix has no columns！")
  } else if(ncol(pid) == 1) {
    
    Nl <- apply(pid, 2, max)
  } else {
    
    Nl <- apply(pid[, 1:ncol(pid)], 2, max)
  }
  
 

  Np <- Nl * (Nl - 1) / 2  # The number of parameters required for each qualitative factor
  
  # Check if the number of TT parameters is correct
  if (length(TT) != sum(Np)) {
    stop("Incorrect number of TT parameters")
  }
  # Check if the number of phi parameters is correct
  if (length(phi) != Nql) {
    stop("Incorrect number of phi parameters")
  }
  # Check if the number of theta parameters is correct
  if (length(theta) != Nql*Nqt) {
    stop("Incorrect number of theta parameters")
  }
  # Check if the number of sigma parameters is correct
  if (length(sigma) != Nql) {
    stop("Incorrect number of sigma parameters")
  }
  
  # Initialize the CC, HH, RR, ZZ lists
  CC <- vector("list", Nql)  # List of qualitative factor correlation matrix
  HH <- vector("list", Nql)  # List of qualitative factor covariance matrix
  RR <- vector("list", Nql)  # List of quantitative factor covariance matrix
  ZZ <- vector("list", Nql)  # List of latent variable covariance matrix
  
  # Handle cases according to the number of qualitative factors (Nql)
  if (Nql == 1) {
    # Situation of single qualitative factor 
    CC1 <- PD(TT[1:Np[1]],pid[,1])
    CC[[1]] <- CC1
    HH1 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH1[i,j] <- CC1[pid[i,1],pid[j,1]]
      }
    }
    HH[[1]] <- HH1
    RR1 <- corrGaussian(theta[1:p],X)
    RR[[1]] <- RR1
    ZZ1 <- correxponent(phi[1],A)
    ZZ[[1]] <- ZZ1
    U <- as.matrix(U)
    r <- as.numeric(sigma[1])*(U%*%((HH1*RR1)%x%ZZ1)%*%t(U))+delta*diag(mn)*as.numeric(sigma[1])
   
  } else if (Nql == 2) {
    # Situation of two qualitative factors
    CC1 <- PD(TT[1:Np[1]],pid[,1])
    CC2 <- PD(TT[(Np[1]+1):(Np[1]+Np[2])],pid[,2])
    CC[[1]] <- CC1; CC[[2]] <- CC2
    
    HH1 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH1[i,j] <- CC1[pid[i,1],pid[j,1]]
      }
    }
    HH2 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH2[i,j] <- CC2[pid[i,2],pid[j,2]]
      }
    }
    HH[[1]] <- HH1;HH[[2]] <- HH2
    RR1 <- corrGaussian(theta[1:p],X)
    RR2 <- corrGaussian(theta[(p+1):(2*p)],X)
    RR[[1]] <- RR1;RR[[2]] <- RR2
    ZZ1 <- correxponent(phi[1],A)
    ZZ2 <- correxponent(phi[2],A)
    ZZ[[1]] <- ZZ1;ZZ[[2]] <- ZZ2
    U <- as.matrix(U)
    r <- as.numeric(sigma[1])*(U%*%((HH1*RR1)%x%ZZ1)%*%t(U))+
         as.numeric(sigma[2])*(U%*%((HH2*RR2)%x%ZZ2)%*%t(U))+delta*diag(mn)*sum(sigma)
    
  } else if (Nql == 3) {
    # Situations of three qualitative factors
    CC1 <- PD(TT[1:Np[1]],pid[,1])
    CC2 <- PD(TT[(Np[1]+1):(Np[1]+Np[2])],pid[,2])
    CC3 <- PD(TT[(Np[1]+Np[2]+1):(Np[1]+Np[2]+Np[3])],pid[,3])
    CC[[1]] <- CC1; CC[[2]] <- CC2; CC[[3]] <- CC3
    
    HH1 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH1[i,j] <- CC1[pid[i,1],pid[j,1]]
      }
    }
    HH2 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH2[i,j] <- CC2[pid[i,2],pid[j,2]]
      }
    }
    HH3 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH3[i,j] <- CC3[pid[i,3],pid[j,3]]
      }
    }
    HH[[1]] <- HH1; HH[[2]] <- HH2; HH[[3]] <- HH3
    
    RR1 <- corrGaussian(theta[1:p],X)
    RR2 <- corrGaussian(theta[(p+1):(2*p)],X)
    RR3 <- corrGaussian(theta[(2*p+1):(3*p)],X)
    RR[[1]] <- RR1; RR[[2]] <- RR2; RR[[3]] <- RR3
    
    ZZ1 <- correxponent(phi[1],A)
    ZZ2 <- correxponent(phi[2],A)
    ZZ3 <- correxponent(phi[3],A)
    ZZ[[1]] <- ZZ1; ZZ[[2]] <- ZZ2; ZZ[[3]] <- ZZ3
    U <- as.matrix(U)
    r <- as.numeric(sigma[1])*(U%*%((HH1*RR1)%x%ZZ1)%*%t(U))+
         as.numeric(sigma[2])*(U%*%((HH2*RR2)%x%ZZ2)%*%t(U))+
         as.numeric(sigma[3])*(U%*%((HH3*RR3)%x%ZZ3)%*%t(U))+delta*diag(mn)*sum(sigma)
    
  } else if (Nql == 4) {
    # The situation of four qualitative factors
    CC1 <- PD(TT[1:Np[1]],pid[,1])
    CC2 <- PD(TT[(Np[1]+1):(Np[1]+Np[2])],pid[,2])
    CC3 <- PD(TT[(Np[1]+Np[2]+1):(Np[1]+Np[2]+Np[3])],pid[,3])
    CC4 <- PD(TT[(Np[1]+Np[2]+Np[3]+1):(Np[1]+Np[2]+Np[3]+Np[4])],pid[,4])
    CC[[1]] <- CC1; CC[[2]] <- CC2; CC[[3]] <- CC3; CC[[4]] <- CC4
    
    HH1 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH1[i,j] <- CC1[pid[i,1],pid[j,1]]
      }
    }
    HH2 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH2[i,j] <- CC2[pid[i,2],pid[j,2]]
      }
    }
    HH3 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH3[i,j] <- CC3[pid[i,3],pid[j,3]]
      }
    }
    HH4 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH4[i,j] <- CC4[pid[i,4],pid[j,4]]
      }
    }
    HH[[1]] <- HH1; HH[[2]] <- HH2; HH[[3]] <- HH3; HH[[4]] <- HH4
    
    RR1 <- corrGaussian(theta[1:p],X)
    RR2 <- corrGaussian(theta[(p+1):(2*p)],X)
    RR3 <- corrGaussian(theta[(2*p+1):(3*p)],X)
    RR4 <- corrGaussian(theta[(3*p+1):(4*p)],X)
    RR[[1]] <- RR1; RR[[2]] <- RR2; RR[[3]] <- RR3; RR[[4]] <- RR4
    
    ZZ1 <- correxponent(phi[1],A)
    ZZ2 <- correxponent(phi[2],A)
    ZZ3 <- correxponent(phi[3],A)
    ZZ4 <- correxponent(phi[4],A)
    ZZ[[1]] <- ZZ1; ZZ[[2]] <- ZZ2; ZZ[[3]] <- ZZ3; ZZ[[4]] <- ZZ4
    U <- as.matrix(U)
    r <- as.numeric(sigma[1])*(U%*%((HH1*RR1)%x%ZZ1)%*%t(U))+
         as.numeric(sigma[2])*(U%*%((HH2*RR2)%x%ZZ2)%*%t(U))+
         as.numeric(sigma[3])*(U%*%((HH3*RR3)%x%ZZ3)%*%t(U))+
         as.numeric(sigma[4])*(U%*%((HH4*RR4)%x%ZZ4)%*%t(U))+delta*diag(mn)*sum(sigma)
    
  } else if (Nql == 5) {
    # Five qualitative factor situations
    CC1 <- PD(TT[1:Np[1]],pid[,1])
    CC2 <- PD(TT[(Np[1]+1):(Np[1]+Np[2])],pid[,2])
    CC3 <- PD(TT[(Np[1]+Np[2]+1):(Np[1]+Np[2]+Np[3])],pid[,3])
    CC4 <- PD(TT[(Np[1]+Np[2]+Np[3]+1):(Np[1]+Np[2]+Np[3]+Np[4])],pid[,4])
    CC5 <- PD(TT[(Np[1]+Np[2]+Np[3]+Np[4]+1):(Np[1]+Np[2]+Np[3]+Np[4]+Np[5])],pid[,5])
    CC[[1]] <- CC1; CC[[2]] <- CC2; CC[[3]] <- CC3; CC[[4]] <- CC4; CC[[5]] <- CC5
    
    HH1 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH1[i,j] <- CC1[pid[i,1],pid[j,1]]
      }
    }
    HH2 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH2[i,j] <- CC2[pid[i,2],pid[j,2]]
      }
    }
    HH3 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH3[i,j] <- CC3[pid[i,3],pid[j,3]]
      }
    }
    HH4 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH4[i,j] <- CC4[pid[i,4],pid[j,4]]
      }
    }
    HH5 <- matrix(NA,n,n)
    for (i in 1:n) {
      for (j in 1:n) {
        HH5[i,j] <- CC5[pid[i,5],pid[j,5]]
      }
    }
    HH[[1]] <- HH1; HH[[2]] <- HH2; HH[[3]] <- HH3; HH[[4]] <- HH4; HH[[5]] <- HH5
    
    RR1 <- corrGaussian(theta[1:p],X)
    RR2 <- corrGaussian(theta[(p+1):(2*p)],X)
    RR3 <- corrGaussian(theta[(2*p+1):(3*p)],X)
    RR4 <- corrGaussian(theta[(3*p+1):(4*p)],X)
    RR5 <- corrGaussian(theta[(4*p+1):(5*p)],X)
    RR[[1]] <- RR1; RR[[2]] <- RR2; RR[[3]] <- RR3; RR[[4]] <- RR4; RR[[5]] <- RR5
    
    ZZ1 <- correxponent(phi[1],A)
    ZZ2 <- correxponent(phi[2],A)
    ZZ3 <- correxponent(phi[3],A)
    ZZ4 <- correxponent(phi[4],A)
    ZZ5 <- correxponent(phi[5],A)
    ZZ[[1]] <- ZZ1; ZZ[[2]] <- ZZ2; ZZ[[3]] <- ZZ3; ZZ[[4]] <- ZZ4; ZZ[[5]] <- ZZ5
    U <- as.matrix(U)
    r <- as.numeric(sigma[1])*(U%*%((HH1*RR1)%x%ZZ1)%*%t(U))+
         as.numeric(sigma[2])*(U%*%((HH2*RR2)%x%ZZ2)%*%t(U))+
         as.numeric(sigma[3])*(U%*%((HH3*RR3)%x%ZZ3)%*%t(U))+
         as.numeric(sigma[4])*(U%*%((HH4*RR4)%x%ZZ4)%*%t(U))+
         as.numeric(sigma[5])*(U%*%((HH5*RR5)%x%ZZ5)%*%t(U))+
         delta[1]*diag(mn)*sigma[1]+delta[2]*diag(mn)*sigma[2]+
         delta[3]*diag(mn)*sigma[3]+delta[4]*diag(mn)*sigma[4]+delta[5]*diag(mn)*sigma[5]
    
  }   else {
    stop("Number of qualitative factors must be between 1 and 7")
  }
  
  return(list(r = r, CC = CC, RR = RR, HH = HH, ZZ = ZZ))
}


