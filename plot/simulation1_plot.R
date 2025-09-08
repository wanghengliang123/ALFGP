library(tidyverse)
# Sample size and parameter settings
n <- 30          # Sample size
q <- 3           # The number of levels of the qualitative factor (3 types of materials)
p_quant <- 2     # The number of quantitative factors
m <- 20          # The number of observation points for each sample


X_quant <- matrix(0, nrow = n, ncol = p_quant)
X_quant[, 1] <- runif(n, min = 20, max = 80)  
X_quant[, 2] <- runif(n, min = 1, max = 10)   


X_qual <- as.matrix(sample(1:q, n, replace = TRUE), ncol = 1)


t <- seq(0, 1, length.out = m)


basis_functions <- list(
  
  function(t) 2 * t^2 + sin(4 * pi * t),
  
  function(t) 3 * t + 0.5 * cos(2 * pi * t),
  
  function(t) 1.5 * t^3 + 2 * t + sin(pi * t)
)


Y <- matrix(0, nrow = n, ncol = m)

for (i in 1:n) {
  
  
  t_i <- t
  
  
  base_func <- basis_functions[[X_qual[i, 1]]](t_i)
  
  temp_effect <- (X_quant[i, 1] / 100) * (2 * t_i - 1)  
  pres_effect <- (X_quant[i, 2] / 5) * (t_i^2 - 2 * t_i)  
  
  noise <- rnorm(m, 0, 0.04)
  
  Y[i,] <- base_func + temp_effect + pres_effect + noise
}
run_data <- data.frame(
  x1 =X_quant[, 1], x2 = X_quant[, 2], z1 = X_qual
)
for (i in seq_along(t)) {
  col_name <- paste0("t_", sprintf("%02d", i))  
  run_data[[col_name]] <- Y[,i]
}
# 1. 数据转换：宽表转长表
df_long <- run_data %>%
  # 保留z1列，将t_*列转为两列：time（时间点）、value（对应值）
  pivot_longer(
    cols = starts_with("t_"),  # 选择所有t_开头的列
    names_to = "time",         # 原列名存入time列
    values_to = "value"        # 原数值存入value列
  ) %>%
  # 提取时间点数字（如t_01→1）
  mutate(time = as.numeric(gsub("t_", "", time)))

# 2. 绘图：按z1分组，绘制3组曲线
ggplot(df_long, aes(x = time, y = value, group = interaction(z1, x1), color = factor(z1))) +
  geom_line(alpha = 0.7, linewidth = 0.8) +  # 绘制曲线，调整透明度和线宽
  scale_color_manual(values = c("#E69F00", "#56B4E9", "#009E73")) +  # 自定义颜色
  labs(
    x = "Time Point",         # x轴标题
    y = "Value",              # y轴标题
    color = "Z Group",        # 图例标题
    title = "Curves of t_* Values by Z Groups"  # 图表标题
  ) +
  theme_minimal() +  # 使用简洁主题
  theme(
    panel.grid.major = element_line(linetype = "dashed", color = "gray90"),  # 调整网格线
    panel.grid.minor = element_blank(),  # 隐藏次要网格线
    legend.position = "right"  # 图例位置
  )
# 扩展：按z分组分面
ggplot(df_long, aes(x = time, y = value, group = x1, color = factor(z1))) +
  # 线条样式优化
  geom_line(alpha = 0.4, linewidth = 0.35) +
  
  # 组均值曲线（突出趋势）
  stat_summary(fun = mean, geom = "line", 
               linewidth = 0.8, aes(group = z1), 
               color = "black", linetype = "solid") +
  
  # 分面设置
  facet_wrap(~z1, ncol = 1, scales = "free_y",
             labeller = labeller(z1 = function(x) paste("Z =", x))) +
  
  # 期刊级配色
  scale_color_manual(values = c("#005AA7", "#E69F00", "#009E73")) +
  
  # 坐标轴标签
  labs(x = "Time", y = "Value", color = "Group") +
  
  # 主题优化（重点调整字体）
  theme_minimal() +
  theme(
    # 全局字体设置（使用衬线字体，适合期刊）
    text = element_text(family = "serif", color = "black"),
    
    # 坐标轴文字和标签
    axis.text = element_text(size = 10),  # 增大坐标轴刻度文字
    axis.title = element_text(size = 14, face = "bold"),  # 增大坐标轴标题
    
    # 分面标题
    strip.text = element_text(size = 14, face = "bold"),  # 增大分面标题
    
    # 图例
    legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12),
    legend.key.width = unit(1.8, "cm"),
    
    # 网格线
    panel.grid.major = element_line(color = "gray80", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    
    # 边距和间距
    plot.margin = margin(8, 8, 8, 8, "mm"),
    panel.spacing = unit(10, "mm")  # 增加分面间距，避免拥挤
  )
# 基于原有代码优化，适合期刊投稿的分面图表
ggplot(df_long, aes(x = time, y = value, group = x1, color = factor(z1))) +
  # 优化线条样式：细线条+低透明度减少杂乱
  geom_line(alpha = 0.4, linewidth = 0.3) +
  
  # 添加组均值曲线（突出趋势，期刊常用）
  stat_summary(fun = mean, geom = "line", 
               linewidth = 0.7, aes(group = z1), 
               color = "black", linetype = "solid") +
  
  # 分面设置：保留纵向排列，优化标题样式
  facet_wrap(~z1, ncol = 1, scales = "free_y",
             labeller = labeller(z1 = function(x) paste("Z =", x))) +
  
  # 期刊级配色（沉稳且区分度高）
  scale_color_manual(values = c("#005AA7", "#E69F00", "#009E73")) +
  
  # 坐标轴标签优化（简洁明了）
  labs(x = "Time", y = "Value", color = "Group") +
  
  # 期刊风格主题（无冗余元素）
  theme_minimal() +
  theme(
    # 坐标轴文字和标签：清晰易读
    # 全局字体设置（使用衬线字体，适合期刊）
    text = element_text(family = "serif", color = "black"),
    axis.text = element_text(size = 8, color = "black"),
    axis.title = element_text(size = 14, color = "black"),
    
    # 分面标题：突出分组
    strip.text = element_text(size = 9,  color = "black"),
    strip.background = element_rect(fill = "gray90", color = NA),
    
    # 图例：紧凑且信息明确
    legend.position = "bottom",
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 8),
    legend.key.width = unit(1.5, "cm"),
    legend.margin = margin(t = -5, b = 5),
    
    # 网格线：弱化处理
    panel.grid.major = element_line(color = "gray80", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    
    # 去除多余边距
    plot.margin = margin(5, 5, 5, 5, "mm"),
    panel.spacing = unit(8, "mm")  # 分面之间的间距
  )
# 保存图片（可选，分辨率300dpi）
# 1英寸 = 2.54厘米，将厘米转换为英寸再计算像素
width_inch <- 13 / 2.54
height_inch <- 10 / 2.54
width_pixel <- width_inch * 300
height_pixel <- height_inch * 300
ggsave(
  "simulation1.png",
  width = width_inch, height = height_inch, dpi = 700,
  device = "png"
)
