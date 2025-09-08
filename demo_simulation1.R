
library(ggplot2)
library(reshape2)
library(splines)
library(Matrix)
library(nloptr)

setwd("D:\\EdgeDownload\\R\\R代码\\ALFGP")
source('basismatrix.R')
source('corrGaussian.R')
source('correxponent.R')
source('Cov_ALFGP.R')
source('hypersphere.R')
source('likelihood.R')
source('optimization.R')
source('optimization_fast.R')

set.seed(1234)

n <- 30          # Sample quantity
q <- 3           # The number of levels of the qualitative factor 
p_quant <- 2     # Quantity of quantitative factors 
m <- 20          # The number of observation points for each sample

# Generate quantitative factors
X_quant <- matrix(0, nrow = n, ncol = p_quant)
X_quant[, 1] <- runif(n, min = 20, max = 80) 
X_quant[, 2] <- runif(n, min = 1, max = 10)   

# Generate qualitative factors
X_qual <- as.matrix(sample(1:q, n, replace = TRUE), ncol = 1)


t <- seq(0, 1, length.out = m)


basis_functions <- list(

  function(t) 2 * t^2 + sin(4 * pi * t),

  function(t) 3 * t + 0.5 * cos(2 * pi * t),

  function(t) 1.5 * t^3 + 2 * t + sin(pi * t)
)

# Generate a functional response matrix (with n columns and m rows per column)
Y <- matrix(0, nrow = m, ncol = n)

for (i in 1:n) {
  t_i <- t
  
  base_func <- basis_functions[[X_qual[i, 1]]](t_i)
  
  temp_effect <- (X_quant[i, 1] / 100) * (2 * t_i - 1)  
  pres_effect <- (X_quant[i, 2] / 5) * (t_i^2 - 2 * t_i)  
  
  noise <- rnorm(m, 0, 0.2)
  
  Y[, i] <- base_func + temp_effect + pres_effect + noise
}


sample_indices <- 1:5  
plot_data <- melt(Y[, sample_indices], 
                  varnames = c("Time", "Sample"), 
                  value.name = "Response")
plot_data$Time <- t
plot_data$Sample <- paste("sample", plot_data$Sample)
plot_data$Material <- paste("Materials", X_qual[as.numeric(plot_data$Sample), 1])

ggplot(plot_data, aes(x = Time, y = Response, group = Sample, color = Material)) +
  geom_line(size = 1) +
  labs(title = "Function - type response examples for unified observation points", 
       x = "time", 
       y = "Response value",
       color = "Material type") +
  theme_minimal() +
  theme(legend.position = "bottom")





m_transformed <- matrix(Y, ncol = 1)

M <- matrix(,m,n)
for (i in 1:n) {
  M[,i] <- t(t)
}

d <- 4    # Spline order (degree)
p <- 10    # Number of control points
MT <- M   

knots <- c(rep(0, d), seq(0, 1, length.out = p - d + 1), rep(1, d))
I <- diag(n)

Bm <- matrix(, nrow = 0, ncol = 0)
for (i in 1:n) {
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



iterations=100
TT1=c(0.3,0.5,0.4)
A1 <- seq(1, p, by = 1)  
phi1=c(40000)
theta1=c(1e-6,1e-3)
sigma1=c(0.5)
delta1=1
b <- cov_ALFGP(delta1,sigma1, phi1, theta1, TT1, Bm, A1, X_quant, X_qual)

Fx <- cbind(rep(1, n), X_quant)
Fx <- cbind(Fx, X_qual)

f <- kronecker(Fx, matrix(1, m, 1))
ft <- kronecker(t(Fx), matrix(1, 1, m))
BB=likelihood_fix(X_quant, X_qual, m_transformed, A1, Bm, delta1, sigma1, theta1, phi1, TT1)
aa=optimization_high(X_quant, X_qual, m_transformed, A1, Bm, delta1, sigma1, theta1, phi1, TT1,iterations)

X_test <- matrix(c(58.41864,
                   7.837036),1,2)
X_qltext <- matrix(c(1),1,1)

CCt <- PD(aa$TT)
HHt <- matrix(NA,n,1)
for (i in 1:n) {
  HHt[i,1] <- CCt[X_qual[i,1],1]
  
}
RRt <- corrGaussian(aa$theta,X_quant,X_test)
sigmayy <- cov_ALFGP(aa$delta,aa$sigma, aa$phi, aa$theta, aa$TT, Bm, A1, X_quant, X_qual)
sigmayyy <- sigmayy$r
Csy <- aa$sigma*(Bm%*%((RRt*HHt)%x%sigmayy$ZZ[[1]]))
s <- t(Csy)%*%solve(sigmayyy)%*%(m_transformed-f%*%aa$beta)

ff <- cbind(rep(1, 1), X_test)
FF <- cbind(ff, X_qltext)
fft <- kronecker(FF, matrix(1, m, 1))
ss <- MT[, 1]
knots <- c(rep(0, d), seq(0, 1, length.out = p-d+1), rep(1, d))
U <- basismatrix(d, p, knots, t(ss))



yyyy = fft%*%(aa$beta)+U%*%s
YYYY =as.matrix(yyyy)


sqrt(mean((YYYY-Y[,6])^2))

plot(t, Y[,6], col = "blue",ylim = c(-2,3))
lines(t,yyyy,type='l',col = "red")



Y_group1 <- as.numeric(YYYY)
Y_group2 <- as.numeric(Y[,6])

data_df <- data.frame(
  t = rep(t, 2),  
  Y = c(Y_group1, Y_group2),
  group = factor(rep(c("Predicted value", "True value"), each = length(t)))  # 分组标识
)

ggplot(data_df, aes(x = t, y = Y, color = group, linetype = group, shape = group)) +

  geom_line(
    data = subset(data_df, group == "Predicted value"),
    size = 1.2
  ) +
  geom_point(
    data = subset(data_df, group != "Predicted value"),
    size = 3
  ) +
  labs(
    title = "Comparison between predicted values and true values",
    x = "t",
    y = "Y",
    color = "Group",
    linetype = "Group",
    shape = "Group"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    panel.grid = element_line(color = "gray90"),           
    panel.grid.minor = element_blank(), 
    panel.border = element_rect(
      color = "black",      
      fill = NA,            
      linewidth = 0.3 ),       
    axis.ticks = element_line(color = "black", linewidth = 0.5),  
    axis.ticks.length = unit(-5, "pt")
  ) +
  guides(
    linetype = "none",  
    shape = "none"    
  )
