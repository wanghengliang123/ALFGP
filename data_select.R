# 读取 txt 文件（跳过首行，自动识别空格/制表符分隔）
data <- read.table(
  "AM_case/AMcase_data/3.txt",          # 替换为你的文件路径（如 "AM_case/AMcase_data/1.txt"）
  skip = 1,         # 跳过首行（"数据量:741"）
  header = TRUE,    # 第二行为列名
  sep = "",         # 自动识别空格/制表符分隔
  stringsAsFactors = FALSE,  # 不将字符串转为因子
  fill = TRUE       # 处理可能的行尾缺失值（避免列数不匹配错误）
)
# 提取应力和应变两列
stress <- data$应力
strain <- data$应变

# 查看数据结构
str(data)
summary(data)
data_time_less15 <- data[data$时间 < 15, ]  # 筛选时间列小于15的所有行
# 假设已得到筛选后的数据 data_time_less15（时间<15）
n <- 30  # 需提取的样本数

# 按应变排序（确保数据按物理意义递增，若已排序可跳过）
data_sorted <- data_time_less15[order(data_time_less15$应变), ]

# 计算分位数索引（均匀覆盖整个数据范围）
total_rows <- nrow(data_sorted)
quantiles <- seq(1, total_rows, length.out = n)  # 生成30个均匀分布的位置
indices <- round(quantiles)  # 取整数索引

# 提取样本（去重，避免重复索引）
indices <- unique(indices)
selected_data <- data_sorted[indices, ]

# 若因重复索引导致样本不足30，补充最后几行
if (nrow(selected_data) < n) {
  selected_data <- rbind(selected_data, tail(data_sorted, n - nrow(selected_data)))
}

# 查看提取的样本分布（重点关注应变和应力的覆盖范围）
plot(selected_data$应变, selected_data$应力, 
     main = "提取的30个样本（应力-应变）", 
     xlab = "应变", ylab = "应力", col = "red", pch = 16)
lines(data_sorted$应变, data_sorted$应力, col = "gray")  # 叠加原始趋势线



# 设置文件路径（替换为你的30个txt文件所在文件夹）
file_dir <- "AM_case/AMcase_data"  # 例如 "AM_case/AMcase_data"
file_names <- list.files(file_dir, pattern = "*.txt", full.names = TRUE)  # 获取所有txt文件路径

# 定义中英文表头映射
chinese_to_english <- c(
  "试验力" = "TestForce",
  "变形" = "Deformation",
  "扩展变形" = "ExtendedDeformation",
  "位置" = "Position",
  "位移" = "Displacement",
  "应力" = "Stress",
  "应变" = "Strain",
  "时间" = "Time"
)

# 定义每个文件提取的样本数
n <- 15

# 循环处理每个文件
for (file in file_names) {
  # 1. 读取文件（跳过首行"数据量:xxx"，处理分隔符）
  data <- read.table(
    file,
    skip = 1,          # 跳过首行说明
    header = TRUE,     # 第二行为列名
    sep = "",          # 自动识别空格/制表符分隔
    stringsAsFactors = FALSE,
    fill = TRUE        # 处理可能的缺失值
  )
  
  # 2. 筛选时间<15的数据
  data_time_less15 <- data[data$时间 < 15, ]
  
  # 检查筛选后的数据量是否足够
  if (nrow(data_time_less15) < n) {
    warning(paste("文件", basename(file), "筛选后的数据不足30行，将提取全部数据"))
    selected_data <- data_time_less15
  } else {
    # 3. 按应变排序（确保按物理意义递增，保留趋势）
    data_sorted <- data_time_less15[order(data_time_less15$应变), ]
    
    # 4. 分位数均匀提取30个样本
    total_rows <- nrow(data_sorted)
    quantiles <- seq(1, total_rows, length.out = n)  # 生成30个均匀分布的位置
    indices <- unique(round(quantiles))  # 去重并取整数索引
    
    # 若索引不足30个，补充末尾数据
    if (length(indices) < n) {
      indices <- c(indices, tail(1:total_rows, n - length(indices)))
    }
    selected_data <- data_sorted[indices, ]
  }
  
  # 5. 替换表头为英文
  current_names <- names(selected_data)
  new_names <- current_names  # 初始化新列名
  
  # 遍历并替换匹配的列名
  for (i in 1:length(current_names)) {
    if (current_names[i] %in% names(chinese_to_english)) {
      new_names[i] <- chinese_to_english[current_names[i]]
    }
  }
  
  # 应用新列名
  names(selected_data) <- new_names
  
  # 6. 保存提取结果（文件名后加"_selected"）
  output_file <- file.path(file_dir, paste0(tools::file_path_sans_ext(basename(file)), "_selected.csv"))
  write.csv(selected_data, output_file, row.names = FALSE)
  
  # 打印进度
  cat("已处理：", basename(file), "，提取样本数：", nrow(selected_data), "\n")
}

cat("所有文件处理完成！提取结果已保存为CSV文件（表头为英文）。")




# 设置文件路径（替换为包含30个CSV文件的文件夹）
file_dir <- "AM_case/AMcase_data"  # 例如 "AM_case/AMcase_data"
file_names <- list.files(file_dir, pattern = "*_selected.csv", full.names = TRUE)

# 确保有30个文件
if (length(file_names) != 30) {
  stop(paste("文件夹中应有30个CSV文件，但实际有", length(file_names), "个"))
}

# 初始化应力和应变矩阵（30行×30列）
stress_matrix <- matrix(NA, nrow = 30, ncol = 15)
strain_matrix <- matrix(NA, nrow = 30, ncol = 15)

# 循环读取每个CSV文件
for (i in 1:30) {
  file <- file_names[i]
  
  # 读取CSV文件（假设表头已为英文）
  data <- read.csv(file, header = TRUE, stringsAsFactors = FALSE)
  
  # 检查数据是否包含30个样本
  if (nrow(data) != 30) {
    warning(paste("文件", basename(file), "的样本数不是30，实际为", nrow(data)))
  }
  
  # 提取应力和应变列（根据表头的英文名称）
  stress_col <- which(names(data) == "Stress")
  strain_col <- which(names(data) == "Strain")
  
  # 验证列是否存在
  if (length(stress_col) == 0 || length(strain_col) == 0) {
    stop(paste("文件", basename(file), "中未找到Stress或Strain列"))
  }
  
  # 将数据存入矩阵（第i行对应第i个文件）
  stress_matrix[i, ] <- data[[stress_col]]
  strain_matrix[i, ] <- data[[strain_col]]
  
  # 打印进度
  cat("已处理：", basename(file), "，应力范围：", range(data[[stress_col]]), 
      "，应变范围：", range(data[[strain_col]]), "\n")
}

# 保存结果矩阵为CSV
write.csv(stress_matrix, file.path(file_dir, "stress_matrix.csv"), row.names = FALSE)
write.csv(strain_matrix, file.path(file_dir, "strain_matrix.csv"), row.names = FALSE)

cat("所有文件处理完成！应力和应变矩阵已保存为CSV文件。")

# 假设已生成应变矩阵 strain_matrix
# 对整个矩阵进行0-1缩放
min_val <- min(strain_matrix)
max_val <- max(strain_matrix)
scaled_strain_matrix <- (strain_matrix - min_val) / (max_val - min_val)

# 保存缩放后的矩阵
write.csv(scaled_strain_matrix, file.path(file_dir, "scaled_strain_matrix.csv"), row.names = FALSE)