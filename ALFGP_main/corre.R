correxponent <- function(phi, A, min_reg = 1e-6) {
  # 确保phi为正数
  phi <- max(1e-10, phi)
  
  # 计算索引之间的平方距离
  n <- length(A)
  K <- outer(A, rep(1, n))
  Phis <- ((K - t(K))/n)^2
  
  # 计算高斯相关矩阵
  C <- exp(-phi * Phis)
  
  # 添加自适应正则化项
  # 使用矩阵的条件数确定合适的正则化强度
  cond_num <- 1e10  # 初始条件数设为较大值
  reg_factor <- min_reg
  
  # 迭代调整正则化项，直到矩阵正定
  while(TRUE) {
    C_reg <- C + reg_factor * diag(n)
    
    # 检查特征值
    eigs <- eigen(C_reg, symmetric = TRUE, only.values = TRUE)$values
    
    # 如果最小特征值大于0，或条件数可接受，则返回
    if(min(eigs) > 0 && (1/max(eigs))/min(eigs) < 1e10) {
      break
    }
    
    # 增加正则化强度
    reg_factor <- reg_factor * 10
    
    # 设置上限，避免无限循环
    if(reg_factor > 1) {
      warning("正则化强度已达上限，矩阵可能仍非正定")
      break
    }
  }
  
  return(C_reg + reg_factor * diag(n))
}
