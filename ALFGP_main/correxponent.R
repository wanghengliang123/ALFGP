#' Compute Gaussian Correlation Matrix for Control Points
#' 
#' @param phi Numeric scalar or column vector, controls correlation strength
#' @param A Numeric row vector, indices of control points (e.g., c(1, 2, ..., n))
#' @return n x n symmetric positive definite matrix with elements 
#'         C[i,j] = exp(-phi * ((A[i] - A[j])/n)^2) + small diagonal perturbation
#' @examples 
#' # Scalar phi
#' correxponent(0.5, c(1, 2, 3, 4, 5))
#' # Vector phi
#' correxponent(c(0.1, 0.2, 0.3), c(1, 2, 3))

 correxponent <- function(phi, A) {
   # Calculate the Gaussian correlation between two control points, with the parameter phi
   # A is a row vector representing the indices of the control points
   # phi is a column vector
   n <- length(A)
   K <- outer(A, rep(1, n))
   Phis <- ((K - t(K))/n)^2
   C <- exp(-phi * Phis)
   C <- C + 1e-6 * diag(n)
   return(C)
 }
 