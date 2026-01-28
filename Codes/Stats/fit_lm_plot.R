library(ggplot2)

# 定义函数
fit_lm_plot <- function(data, Y, X, covars, family = gaussian()) {
  # 参数说明：
  # data: 数据框
  # Y: 因变量（字符串）
  # X: 自变量（字符串）
  # covars: 协变量（字符串向量）
  # family: GLM 的分布族（默认为高斯分布，即 LM）
  
  # # 示例调用
  # # 假设数据框是 df，包含 Y, X, cov1, cov2
  # # df <- data.frame(Y = ..., X = ..., cov1 = ..., cov2 = ...)
  # result <- fit_lm_plot(
  #   data = df, 
  #   Y = "Y", 
  #   X = "X", 
  #   covars = c("cov1", "cov2")
  # )
  # 
  # # 查看模型结果
  # summary(result$model)
  # 
  # # 查看绘图数据
  # head(result$plot_data)
  
  # 构造公式
  formula <- as.formula(paste(
    Y, 
    "~ 1 +", 
    X, 
    if (length(covars) > 0) paste("+", paste(covars, collapse = "+"))
  ))
  
  # 拟合模型
  if (family$family == "gaussian") {
    model <- lm(formula, data = data)  # 使用 LM
  } else {
    model <- glm(formula, data = data, family = family)  # 使用 GLM
  }
  
  # 提取固定效应
  fixed_effects <- coef(model)
  
  # 计算 Y_adj（仅包含截距和 X 的效应）
  Y_adj <- data[[Y]] - rowSums(sapply(covars, function(covar) fixed_effects[covar] * data[[covar]]))
  
  # 创建绘图数据框
  plot_data <- data.frame(
    X = data[[X]],
    Y_adj = Y_adj
  )
  
  # 计算 X 和 Y_adj 的相关系数和 p 值
  cor_test <- cor.test(plot_data$X, plot_data$Y_adj)
  r_value <- format(cor_test$estimate, digits=2,nsmall=2)
  p_value <- format(cor_test$p.value, digits=3,nsmall=3,scientific = TRUE)
  
  # 绘制散点图和拟合线
  p <- ggplot(plot_data, aes(x = X, y = Y_adj)) +
    geom_point(alpha = 0.2, color = "#4B74B2", size = 2.5,position = position_jitter(width = 1,height = 0)) +  # 散点图
    geom_smooth(method = "lm", formula = 'y ~ x',se = TRUE, color = "#4B74B2",fill="#4B74B2") +  # 拟合线
    labs(
      x = X, 
      y = paste("Adjusted PDHC"), 
      title = paste(Y),
      subtitle = paste("r =", r_value, ", p =", p_value)) +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(size = 12),
          axis.text.y = element_text(size = 12),
          plot.title = element_text(size = 12, hjust = 0.5, face = "bold"), 
          aspect.ratio = 1) 
  # 打印图形
  #print(p)
  # 返回模型和绘图数据
  return(list(model = model, p = p))
}

