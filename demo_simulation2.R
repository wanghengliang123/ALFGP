
set.seed(123)
p <- 7  
q <- 5  
x_lower <- 0  
x_upper <- 1  
z_levels <- list(
  z1 = c(1, 2),  
  z2 = c(1, 2),  
  z3 = c(1, 2, 3),  
  z4 = c(1, 2, 3),  
  z5 = c(1, 2, 3, 4)  
)


functional_response <- function(x, z, t) {
  term1 <- sum(sapply(1:5, function(j) {
    exp(x[j]*2) * cos(4 * z[[paste0("z", 6 - j)]]) * sin(4 * x[j + 2]) * atan(10*t-5)  
  }))
  term2 <- exp(x[6]*2) * cos(4 * z$z1) * sin(4 * z$z1) * atan(5*t)  
  term3 <- exp(x[7]*2) * cos(4 * x[7]) * sin(4 * z$z2) * cos(5*t) 
  term4 <- 0.3*((10*t)^2)
  noise <- rnorm(n, 0, 0.5)
  return(term1 + term2 + term3 + term4 + noise)
}

# 生成实验数据
set.seed(123)  
n_runs <- 30  
m=10
n=n_runs
t_domain <- seq(0, 1, length.out = m)  
experiment_data <- data.frame()  

for (run in 1:n_runs) {
  x_vals <- runif(p, min = x_lower, max = x_upper)  
  z_vals <- lapply(z_levels, function(levs) sample(levs, 1))  
  y_vals <- functional_response(x_vals, z_vals, t_domain)  
  run_data <- data.frame(
    x1 = x_vals[1], x2 = x_vals[2], x3 = x_vals[3], x4 = x_vals[4], 
    x5 = x_vals[5], x6 = x_vals[6], x7 = x_vals[7],
    z1 = z_vals$z1, z2 = z_vals$z2, z3 = z_vals$z3, 
    z4 = z_vals$z4, z5 = z_vals$z5
  )
  for (i in seq_along(t_domain)) {
    col_name <- paste0("t_", sprintf("%02d", i))  
    run_data[[col_name]] <- y_vals[i]
  }
  experiment_data <- rbind(experiment_data, run_data)
}

# 假设已有数据框 experiment_data，包含：
# - x1~x7（定量因子）
# - z1~z5（定性因子，原始水平值）
# - t_01~t_30（函数型响应在30个t点的值）

# 1. 定性因子矩阵（将水平值转换为正整数编码）
X_qual <- as.matrix(experiment_data[, paste0("z", 1:5)])

# 创建编码映射表
z_levels <- list(
  z1 = c(1, 2),  
  z2 = c(1, 2),  
  z3 = c(1, 2, 3),  
  z4 = c(1, 2, 3),  
  z5 = c(1, 2, 3, 4)  
)

# 对每个定性因子列进行编码转换
for (i in 1:5) {
  factor_name <- paste0("z", i)
  levels <- z_levels[[factor_name]]
  X_qual[, i] <- match(X_qual[, i], levels)
}

# 2. 定量因子矩阵
X_quant <- as.matrix(experiment_data[, paste0("x", 1:7)])

# 3. 响应矩阵（函数型响应）
Y <- as.matrix(experiment_data[, paste0("t_", sprintf("%02d", 1:m))])

m_transformed <- matrix(t(Y), ncol = 1)
# 生成b样条基矩阵B
M <- matrix(,m,n)
for (i in 1:n) {
  M[,i] <- t(t_domain)
}


# 定义B样条参数
d <- 3     # 样条阶数（degree）
p <- 5    # 控制点数量
MT <- M   # 转置矩阵

# 生成节点向量（knots）
knots <- c(rep(0, d), seq(0, 1, length.out = p - d + 1), rep(1, d))
I <- diag(n)
# 计算B样条基函数矩阵

Bm <- matrix(, nrow = 0, ncol = 0)
for (i in 1:n) {
  ss <- MT[, i]
  knots <- c(rep(0, d), seq(0, 1, length.out = p-d+1), rep(1, d))
  U <- basismatrix(d, p, knots, t(ss))
  
  # 克罗内克积操作
  U <- kronecker(I[, i, drop = FALSE], U)
  
  # 水平合并矩阵
  if (ncol(Bm) == 0) {
    Bm <- U
  } else {
    Bm <- cbind(Bm, U)
  }
}

iterations=100
A1 <- seq(1, p, by = 1) 
TT1=c(0.49, 0.49, 0.50, 0.49, 0.40, 0.49, 0.39, 0.49, 0.90, 1.00, 1.20, 1.29, 1.49, 0.80)
phi1=c(40000,40000,40000,40000,40000)
theta1=c(1e-3,1e-3,1e-3,1e-3,1e-3,1e-3,1e-3,1e-3,1e-3,1e-3,1e-3,1e-6,1e-3,1e-6,1e-6,1e-3,1e-6,1e-3,1e-6,1e-3,1e-6,1e-6,1e-3,1e-6,1e-3,1e-6,1e-3,1e-6,1e-6,1e-3,1e-6,1e-3,1e-6,1e-3,1e-6)
sigma1=c(0.47, 0.33, 0.19, 0.41, 0.51)
delta1=c(1.2,0.8,0.6,0.9,1.3)
BB=likelihood_fix(X_quant, X_qual, m_transformed, A1, Bm, delta1, sigma1, theta1, phi1, TT1)
start_time <- Sys.time()
aa=optimization_high(X_quant, X_qual, m_transformed, A1, Bm, delta1, sigma1, theta1, phi1, TT1,iterations)
end_time <- Sys.time()
end_time-start_time
b <- cov_ALFGP(delta1,sigma1, phi1, theta1, TT1, Bm, A1, X_quant, X_qual)

X_test <- matrix(c(0.2702431004,
                   0.59880215,
                   0.73583763,
                   0.71357781,
                   0.11649294,
                   0.57512062,
                   0.798131987),1,7)
X_qltest <- matrix(c(1,  1,  1,  1, 2),1,5)
ss <- MT[, 1]
knots <- c(rep(0, d), seq(0, 1, length.out = p-d+1), rep(1, d))
U <- basismatrix(d, p, knots, t(ss))
prey <- predict_ALFGP(X_quant, X_qual, m_transformed, X_test, X_qltest, U, A1, Bm, delta1, sigma1, theta1, phi1, TT1,iterations)
sqrt(mean((prey[[1]]-Y[21,])^2))
plot(t_domain, Y[21,], col = "blue",ylim = c(-9,50))
lines(t_domain,prey[[1]],type='l',col = "red")

# 初始化结果存储
loocv_preds <- matrix(0, n_runs, m)
loocv_rmse <- numeric(n_runs)

# 执行留一交叉验证
for (i in 1:n_runs) {
  cat("执行第", i, "/", n_runs, "次留一交叉验证...\n")
  
  # 分割训练集和测试集
  X_quant_train <- X_quant[-i, ]
  X_qual_train <- X_qual[-i, ]
  Y_train <- Y[-i, ]
  m_transformed_train <- matrix(t(Y_train), ncol = 1)
  
  M <- matrix(,m,n)
  
    for (j in 1:n) {
       M[,j] <- t(t_domain)
     }
    M <- M[,-i]
  
  # 定义B样条参数
  d <- 3     # 样条阶数（degree）
  p <- 5     # 控制点数量
  MT <- M   # 转置矩阵
  
  # 生成节点向量（knots）
  knots <- c(rep(0, d), seq(0, 1, length.out = p - d + 1), rep(1, d))
  I <- diag(n-1)
  # 计算B样条基函数矩阵
  
  Bm <- matrix(, nrow = 0, ncol = 0)
  for (k in 1:(n-1)) {
    ss <- MT[, k]
    knots <- c(rep(0, d), seq(0, 1, length.out = p-d+1), rep(1, d))
    U <- basismatrix(d, p, knots, t(ss))
    
    # 克罗内克积操作
    U <- kronecker(I[, k, drop = FALSE], U)
    
    # 水平合并矩阵
    if (ncol(Bm) == 0) {
      Bm <- U
    } else {
      Bm <- cbind(Bm, U)
    }
  }
  ss <- MT[, 1]
  knots <- c(rep(0, d), seq(0, 1, length.out = p-d+1), rep(1, d))
  U <- basismatrix(d, p, knots, t(ss))
  X_test <- matrix(X_quant[i, ], 1, 7)
  X_qltest <- matrix(X_qual[i, ], 1, 5)
  
  # 预测
  pred <- predict_ALFGP(X_quant_train, X_qual_train, m_transformed_train, X_test, X_qltest, 
                         U, A1, Bm, delta1, sigma1, theta1, phi1, TT1, iterations)
  
  # 存储预测结果
  loocv_preds[i, ] <- pred[[1]]
  loocv_rmse[i] <- sqrt(mean((pred[[1]] - Y[i, ])^2))
  
  cat("第", i, "次验证完成，RMSE =", loocv_rmse[i], "\n")
}

# 计算总体性能指标
overall_rmse <- sqrt(mean((loocv_preds - Y)^2))
cat("留一交叉验证总体RMSE:", overall_rmse, "\n")

# 可视化预测结果（以第一个样本为例）
plot(t_domain, Y[1, ], type = "b", col = "blue", 
     main = paste("留一交叉验证预测结果 (样本1)"),
     xlab = "时间", ylab = "响应值")
lines(t_domain, loocv_preds[1, ], type = "l", col = "red")
legend("topleft", legend = c("真实值", "预测值"), col = c("blue", "red"), lty = 1)

# 可视化所有样本的预测误差
errors <- loocv_preds - Y
plot(1:n_runs, apply(errors, 1, function(x) sqrt(mean(x^2))), 
     type = "b", col = "darkgreen", 
     main = "各样本预测误差",
     xlab = "样本编号", ylab = "RMSE")
abline(h = overall_rmse, col = "red", lty = 2)
legend("topleft", legend = c("各样本RMSE", "平均RMSE"), 
       col = c("darkgreen", "red"), lty = c(1, 2))