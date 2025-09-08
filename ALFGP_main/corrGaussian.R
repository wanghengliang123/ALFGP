
# 示例1：仅传入theta和X（自动计算X与自身的相关性）
#' theta1 <- c(1, 2, 3)  # 3维参数向量
#' X1 <- matrix(rnorm(10 * length(theta1)), ncol = length(theta1))  # 10个样本，每个样本3维
#' result1 <- corrGaussian(theta1, X1)
#' cat("示例1：X与自身的相关性矩阵（维度:", dim(result1), "）\n")

corrGaussian <- function(theta, X, Y = NULL) {
  # Gaussian correlation between two points x and y with parameter theta
  # x and y are row vectors
  # theta is column vector
  n <- nrow(X)
  X <- X * matrix(sqrt(theta), n, length(theta), byrow = TRUE)
  
  if (missing(Y)) {
    XY <- X %*% t(X)
    C <- exp(2 * XY - (matrix(diag(XY), n, n) + t(matrix(diag(XY), n, n))))
    C <- C + 1e-6 * diag(n)
  } else {
    k <- nrow(Y)
    Y <- t(Y * matrix(sqrt(theta), k, length(theta), byrow = TRUE))
    C <- exp(2 * X %*% Y - (matrix(rowSums(X^2), n, k) + t(matrix(colSums(Y^2), k, n))))
  }
  
  return(C)
}
