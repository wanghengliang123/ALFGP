#' Generate B-spline basis matrix
#' 
#' @param d Degree of the B-spline (integer)
#' @param p Degree freedom of basis matrix (integer)
#' @param knots Knot sequence (non-decreasing numeric vector)
#' @param U Parametric evaluation points (numeric vector)
#' @return Sparse basis matrix of size (length(U), p)
#' @examples
#' d <- 3
#' knots <- c(0,0,0,0,1,2,3,3,3,3) # Clamped knots
#' p <- length(knots) - d - 1 # 6
#' U <- seq(0, 3, length.out=100)
#' B <- basis_matrix(d, p, knots, U)

basismatrix <- function(d, p, knots, U) {
  # Input validation
  stopifnot(
    is.numeric(d), length(d) == 1, d >= 0,
    is.numeric(p), length(p) == 1, p >= 1,
    is.numeric(knots), !is.unsorted(knots),
    is.numeric(U), all(U >= knots[1] & U <= knots[length(knots)])
  )
  
  nu <- length(U)
  B <- Matrix::Matrix(0, nrow = nu, ncol = p, sparse = TRUE)
  
  for (col in 1:nu) {
    s <- find_span(p-1, d, U[col], knots)
    N <- basis_fun(s, U[col], d, knots)
    B[col, (s-d+1):(s+1)] <- N
  }
  
  return(B)
}

#' Find knot span for given parameter value
#' 
#' @param n Number of control points - 1
#' @param p Spline degree
#' @param u Parameter value
#' @param U Knot sequence
#' @return Knot span index
find_span <- function(n, p, u, U) {
  if (u == U[n+2]) return(n)
  
  low <- p
  high <- n + 1
  mid <- floor((low + high) / 2)
  
  while (u < U[mid+1] || u >= U[mid+2]) {
    if (u < U[mid+1]) {
      high <- mid
    } else {
      low <- mid
    }
    mid <- floor((low + high) / 2)
  }
  
  return(mid)
}

#' Compute B-spline basis functions
#' 
#' @param i Knot span index (from find_span)
#' @param u Parameter value
#' @param p Spline degree
#' @param U Knot sequence
#' @return Vector of basis function values
basis_fun <- function(i, u, p, U) {
  i <- i + 1  # Convert to 1-based index
  left <- numeric(p+1)
  right <- numeric(p+1)
  N <- numeric(p+1)
  N[1] <- 1
  
  for (j in 1:p) {
    left[j+1] <- u - U[i+1-j]
    right[j+1] <- U[i+j] - u
    saved <- 0
    
    for (r in 0:(j-1)) {
      temp <- N[r+1] / (right[r+2] + left[j-r+1])
      N[r+1] <- saved + right[r+2] * temp
      saved <- left[j-r+1] * temp
    }
    
    N[j+1] <- saved
  }
  
  return(N)
}
