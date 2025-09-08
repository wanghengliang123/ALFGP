# 安装依赖
install.packages(c("scatterplot3d", "ggplot2", "gridExtra", "grid"))
library(scatterplot3d)
library(ggplot2)
library(gridExtra)
library(grid)

#====================#
# 数据
#====================#
# 左侧三维数据
points_df <- data.frame(
  infill = c(0.1, 0.3, 0.2),
  layer  = c(0.3, 0.2, 0.1),
  nozzle = c(210, 222, 212),
  label  = c("x1", "x2", "x3"),
  col    = c("red", "green", "blue")
)

# 右侧应力–应变曲线
strain <- seq(0, 6, length.out = 100)
curve_df <- data.frame(
  strain = rep(strain, 3),
  stress = c(
    20 * (1 - exp(-strain/1.5)),   # y1
    15 * (1 - exp(-strain/2)),
    12 * (1 - exp(-strain/2.5))
  ),
  curve  = factor(rep(c("y1", "y2", "y3"), each = 100),
                  levels = c("y1", "y2", "y3")),
  col    = rep(c("red", "green", "blue"), each = 100)
)
# 绘制 3D 散点图

#====================#
# 左侧 3D 散点
#====================#
png("temp_left.png", width = 1200, height = 1500, res = 300)
par(mar = c(2, 2, 2, 2))
s3d <- scatterplot3d(points_df$infill, points_df$layer, points_df$nozzle,
                     color = points_df$col,
                     pch = 19, cex.symbols = 1.2,
                     xlab = "Infill density (%)",
                     ylab = "Layer thickness (mm)",
                     zlab = "Nozzle temperature (°C)",
                     xlim = c(0.1, 0.3),
                     ylim = c(0.1, 0.3),
                     zlim = c(205, 230),
                     cex.lab = 1.2,  # 坐标轴标题字体大小（默认值为1，1.5表示放大50%）
                     cex.axis = 0.8,
                     x.tick = c(0.1, 0.2, 0.3),  # 只显示首尾两个刻度
                     y.tick = c(0.1, 0.2, 0.3),  # 显示三个关键刻度
                     z.tick = c(205, 220, 230),  # 自定义三个间隔较大的刻度
                     
                     # 方法2：使用lab参数控制最大刻度数量（与tick参数配合）
                     lab = c(1, 1,  1)  # 限制x、y、z轴最多显示2个主刻度
                      )
# 添加标签
s3d.coords <- s3d$xyz.convert(points_df$infill, points_df$layer, points_df$nozzle)
text(s3d.coords$x, s3d.coords$y, labels = points_df$label, pos = 3, col = points_df$col)
dev.off()

#====================#
# 右侧曲线
#====================#
p_right <- ggplot(curve_df, aes(x = strain, y = stress, color = col)) +
  geom_line(size = 1) +
  scale_color_identity() +
  theme_minimal(base_size = 14) +
  labs(x = "Strain (%)", y = "Stress (MPa)") +
  geom_text(data = subset(curve_df, strain == max(strain)),
            aes(label = curve), hjust = -0.2, vjust = 0.5, size = 4) +
  coord_cartesian(xlim = c(0, 6), ylim = c(0, 20))

# 保存右图
ggsave("temp_right.png", plot = p_right, width = 2.5, height = 2.5, dpi = 700)


