# 加载必要的包（用于数据处理和绘图）
library(tidyverse)  # 包含dplyr和ggplot2，需先安装：install.packages("tidyverse")
library(viridis)  # 需先安装：install.packages("viridis")
library(colorspace)  # 需先安装：install.packages("colorspace")
library(ggplot2)
library(patchwork)

##-----------rawdata-----------------
# 定义文件路径（修改为你的实际文件夹路径）
file_folder <- "AM_case/AMcase_data"  # 文件夹名称（若在当前工作目录下）
# 若文件夹路径为绝对路径，例如：file_folder <- "C:/Users/xxx/Documents/test_data"

# 读取30个文件并整合数据
all_data <- map_dfr(1:30, function(i) {
  # 构建文件名（假设文件名为data1.txt到data30.txt）
  file_name <- paste0( i, ".txt")
  file_path <- file.path(file_folder, file_name)
  
  # 读取数据（处理空格分隔的文本文件，跳过表头后重新指定列名）
  # 注意：原文件表头可能包含多余空格，直接读取时列名可能混乱，因此手动指定列名
  data <- read.table(
    file_path,
    skip = 2,  # 跳过表头行
    header = FALSE,  # 不将第一行作为列名
    sep = "",  # 自动识别空格分隔
    stringsAsFactors = FALSE
  )
  
  # 为数据框指定列名（与原文件表头对应）
  colnames(data) <- c("试验力", "变形", "扩展变形", "位置", "位移", "应力", "应变", "时间")
  
  # 提取需要的列，并添加“文件编号”标识
  data %>% 
    select(应变, 试验力) %>% 
    mutate(文件编号 = paste0("文件", i))
})

# 生成 30 种从蓝色到红色的渐变颜色
my_colors <- diverge_hcl(30, h = c(240, 0), c = 100, l = 70)
p1 <- ggplot(all_data, aes(x = 应变, y = 试验力, group = 文件编号, color = 文件编号)) +
  # 使用彩色线条区分，优化透明度和线宽避免重叠
  geom_line(alpha = 0.7, size = 0.5) +
  scale_color_manual(values = my_colors) +
  # 设置坐标轴和标题（英文）
  labs(
    x = "Strain",
    y = "Stress",
    title = "(a) Raw data"
  ) +
  
  # 期刊级主题设置
  theme_classic() +  # 经典无网格背景，适合期刊
  theme(
    # 标题设置：加粗、居中、适当大小
    plot.title = element_text(
      family = "serif", 
      size = 14, 
      hjust = 0.5,
      margin = margin(b = 10)  # 标题下方留白
    ),
    
    # 坐标轴标签：加粗、适当大小
    axis.title.x = element_text(
      family = "serif", 
      size = 14, 
      margin = margin(t = 8)  # x轴标签上方留白
    ),
    axis.title.y = element_text(
      family = "serif", 
      size = 14, 
      margin = margin(r = 8)  # y轴标签右侧留白
    ),
    
    # 坐标轴刻度文字：适中大小
    axis.text = element_text(
      family = "serif", 
      size = 12
    ),
    
    # 坐标轴刻度线：稍长一点更清晰
    axis.ticks.length = unit(0.15, "cm"),
    
    # 删除图例
    legend.position = "none",
    
    # 调整绘图区域边距
    plot.margin = margin(10, 10, 10, 10, "mm")
  ) +
  
  # 优化颜色方案（使用更适合期刊的颜色 palette）
  #scale_color_viridis_d(option = "plasma") +  # 均匀分布的彩色方案，适合区分多组数据
  
  # 优化坐标轴范围
  scale_x_continuous(expand = c(0, 0)) +  # 移除x轴两侧留白
  scale_y_continuous(expand = c(0, 0))




##-----------data time<15-----------------

# 定义文件路径（修改为你的实际文件夹路径）
file_folder <- "AM_case/AMcase_data"  # 文件夹名称（若在当前工作目录下）
# 若文件夹路径为绝对路径，例如：file_folder <- "C:/Users/xxx/Documents/test_data"

# 读取30个文件并整合数据
all_data_time_less15 <- map_dfr(1:30, function(i) {
  # 构建文件名（假设文件名为data1.txt到data30.txt）
  file_name <- paste0( i, ".txt")
  file_path <- file.path(file_folder, file_name)
  
  # 读取数据（处理空格分隔的文本文件，跳过表头后重新指定列名）
  # 注意：原文件表头可能包含多余空格，直接读取时列名可能混乱，因此手动指定列名
  data <- read.table(
    file_path,
    skip = 2,  # 跳过表头行
    header = FALSE,  # 不将第一行作为列名
    sep = "",  # 自动识别空格分隔
    stringsAsFactors = FALSE
  )
  
  # 为数据框指定列名（与原文件表头对应）
  colnames(data) <- c("试验力", "变形", "扩展变形", "位置", "位移", "应力", "应变", "时间")
  data <- data[data$时间 < 15, ]
  # 提取需要的列，并添加“文件编号”标识
  data %>% 
    select(应变, 试验力) %>% 
    mutate(文件编号 = paste0("文件", i))
})

# 生成 30 种从蓝色到红色的渐变颜色
my_colors <- diverge_hcl(30, h = c(240, 0), c = 100, l = 70)
p2 <- ggplot(all_data_time_less15, aes(x = 应变, y = 试验力, group = 文件编号, color = 文件编号)) +
  # 使用彩色线条区分，优化透明度和线宽避免重叠
  geom_line(alpha = 0.7, size = 0.5) +
  scale_color_manual(values = my_colors) +
  # 设置坐标轴和标题（英文）
  labs(
    x = "Strain",
    y = "Stress",
    title = "(b) Data for the first 15 seconds"
  ) +
  
  # 期刊级主题设置
  theme_classic() +  # 经典无网格背景，适合期刊
  theme(
    # 标题设置：加粗、居中、适当大小
    plot.title = element_text(
      family = "serif", 
      size = 14, 
      hjust = 0.5,
      margin = margin(b = 10)  # 标题下方留白
    ),
    
    # 坐标轴标签：加粗、适当大小
    axis.title.x = element_text(
      family = "serif", 
      size = 14, 
      margin = margin(t = 8)  # x轴标签上方留白
    ),
    axis.title.y = element_text(
      family = "serif", 
      size = 14, 
      margin = margin(r = 8)  # y轴标签右侧留白
    ),
    
    # 坐标轴刻度文字：适中大小
    axis.text = element_text(
      family = "serif", 
      size = 12
    ),
    
    # 坐标轴刻度线：稍长一点更清晰
    axis.ticks.length = unit(0.15, "cm"),
    
    # 删除图例
    legend.position = "none",
    
    # 调整绘图区域边距
    plot.margin = margin(10, 10, 10, 10, "mm")
  ) +
  
  # 优化颜色方案（使用更适合期刊的颜色 palette）
  #scale_color_viridis_d(option = "plasma") +  # 均匀分布的彩色方案，适合区分多组数据
  
  # 优化坐标轴范围
  scale_x_continuous(expand = c(0, 0)) +  # 移除x轴两侧留白
  scale_y_continuous(expand = c(0, 0))


##-----------data standardization-----------------
# 定义文件路径（修改为你的实际文件夹路径）
file_folder <- "AM_case/AMcase_data"  # 文件夹名称（若在当前工作目录下）
# 若文件夹路径为绝对路径，例如：file_folder <- "C:/Users/xxx/Documents/test_data"

# 读取30个文件并整合数据
all_data_standardization <- map_dfr(1:30, function(i) {
  # 构建文件名（假设文件名为data1.txt到data30.txt）
  file_name <- paste0( i, "_selected.csv")
  file_path <- file.path(file_folder, file_name)
  
  # 读取数据（处理空格分隔的文本文件，跳过表头后重新指定列名）
  # 注意：原文件表头可能包含多余空格，直接读取时列名可能混乱，因此手动指定列名
  data <- read.csv(
    file_path
  )
  
  # 为数据框指定列名（与原文件表头对应）
  colnames(data) <- c("试验力", "变形", "扩展变形", "位置", "位移", "应力", "应变", "时间")
  data <- data[data$时间 < 15, ]
  # 提取需要的列，并添加“文件编号”标识
  data %>% 
    select(应变, 试验力) %>% 
    mutate(文件编号 = paste0("文件", i))
})

# 生成 30 种从蓝色到红色的渐变颜色
my_colors <- diverge_hcl(30, h = c(240, 0), c = 100, l = 70)
p3 <- ggplot(all_data_standardization, aes(x = 应变, y = 试验力, group = 文件编号, color = 文件编号)) +
  # 使用彩色线条区分，优化透明度和线宽避免重叠
  geom_line(alpha = 0.7, size = 0.5) + geom_point()+
  scale_color_manual(values = my_colors) +
  # 设置坐标轴和标题（英文）
  labs(
    x = "Strain",
    y = "Stress",
    title = "(c) Standardized data"
  ) +
  
  # 期刊级主题设置
  theme_classic() +  # 经典无网格背景，适合期刊
  theme(
    # 标题设置：加粗、居中、适当大小
    plot.title = element_text(
      family = "serif", 
      size = 14, 
      hjust = 0.5,
      margin = margin(b = 10)  # 标题下方留白
    ),
    
    # 坐标轴标签：加粗、适当大小
    axis.title.x = element_text(
      family = "serif", 
      size = 14, 
      margin = margin(t = 8)  # x轴标签上方留白
    ),
    axis.title.y = element_text(
      family = "serif", 
      size = 14, 
      margin = margin(r = 8)  # y轴标签右侧留白
    ),
    
    # 坐标轴刻度文字：适中大小
    axis.text = element_text(
      family = "serif", 
      size = 12
    ),
    
    # 坐标轴刻度线：稍长一点更清晰
    axis.ticks.length = unit(0.15, "cm"),
    
    # 删除图例
    legend.position = "none",
    
    # 调整绘图区域边距
    plot.margin = margin(10, 10, 10, 10, "mm")
  ) +
  
  # 优化颜色方案（使用更适合期刊的颜色 palette）
  #scale_color_viridis_d(option = "plasma") +  # 均匀分布的彩色方案，适合区分多组数据
  
  # 优化坐标轴范围
  scale_x_continuous(expand = c(0, 0.1)) +  # 移除x轴两侧留白
  scale_y_continuous(expand = c(0, 0.1))



# 拼接方式3：混合排列（例如前两个横向，第三个占整行）
combined3 <- (p1 + p2) / p3
print(combined3)

# 保存拼接后的图片
ggsave("combined_plots.png", combined3, width = 7, height = 6, dpi = 700)
# 保存图片（可选，分辨率300dpi）
ggsave(
  "AMcase_rawdata.png",
  width = 5, height = 4, dpi = 300,
  device = "png"
)
ggsave(
  "AMcase_rawdata.pdf",
  width = 10, height = 8, dpi = 300,
  device = "pdf"
)
