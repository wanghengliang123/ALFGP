
PD <- function(TT,pid) {
  # matrix construction based on hypersphere decomposition
  # T:  parameters 
  
  J <- ceiling(sqrt(2 * length(TT)))  # number of levels
   #if J*(J-1)/2 != length(T)  stop('Incorrect number of parameters!')
  if (J == 2) {
    return(matrix(c(1, cos(TT[1]),cos(TT[1]), 1), nrow = 2))  # 自定义2×2矩阵，可根据需要修改
  }  
  L <- matrix(0, J, J)  # initialize L matrix

  L[1, 1] <- 1
  L[2, 1] <- cos(TT[1])
  L[2, 2] <- sin(TT[1])
  
  for (i in 3:J) {  # row index in L
    id <- (i - 1) * (i - 2) / 2 + 1  # starting parameter for row i
    L[i, 1] <- cos(TT[id])
    
    for (j in 2:(i - 1)) {
      k <- 1
      L[i, j] <- sin(TT[id])
      while (k < j - 1) {
        L[i, j] <- L[i, j] * sin(TT[id + k])
        k <- k + 1
      }
      L[i, j] <- L[i, j] * cos(TT[id + j - 1])
    }
    
    L[i, i] <- L[i, i - 1] / cos(TT[id + i - 2]) * sin(TT[id + i - 2])
  }
  
  M <- L %*% t(L)
  return(M)
}
#' T1 <- c(0.5, 0.3, 0.2)  # 需要J*(J-1)/2 = 3个参数，解得J=3
#' pid <- matrix(c(1,2,3,3,1,1,2,3,2,2,3,2,1,2,3,3,1,4,2,4),nrow=10,ncol=2)
#' result1 <- PD(T1,pid)
#' cat("示例1：3维参数生成的3x3矩阵（维度:", dim(result1), "）\n")
#' print(result1)


