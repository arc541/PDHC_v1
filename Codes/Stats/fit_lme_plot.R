library(lmerTest)
library(ggplot2)

# 定义函数
fit_lme_plot <- function(data, Y, X, covars, random_effect) {
  # 参数说明：
  # data: 数据框
  # Y: 因变量（字符串）
  # X: 自变量（字符串）
  # covars: 协变量（字符串向量）
  # random_effect: 随机效应（字符串，如 "subjectID"）
  # 示例调用
  # 假设数据框是 df，包含 Y, X, cov1, cov2, subjectID
  # df <- data.frame(Y = ..., X = ..., cov1 = ..., cov2 = ..., subjectID = ...)
  # result <- fit_lme_and_plot(
  #   data = df, 
  #   Y = "Y", 
  #   X = "X", 
  #   covars = c("cov1", "cov2"), 
  #   random_effect = "subjectID"
  # )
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
    if (length(covars) > 0) paste("+", paste(covars, collapse = "+")), 
    "+ (1 |", random_effect, ")"
  ))
  
  # 拟合 LME 模型
  model <- lmer(formula, data = data)
  
  # 提取固定效应
  fixed_effects <- fixef(model)
  
  # 计算 Y_adj（仅包含截距和 X 的效应）
  Y_adj <- data[[Y]] - rowSums(sapply(covars, function(covar) fixed_effects[covar] * data[[covar]]))
  
  # 创建绘图数据框
  plot_data <- data.frame(
    X = data[[X]],
    Y_adj = Y_adj,
    subjectID = data[[random_effect]]  # 添加 subjectID 用于分组
  )
  
  correlation <- cor.test(data[[X]], Y_adj)
  model_summary=summary(model)
  sub_title = paste("r = ", format(correlation$estimate,digits = 2, nsmall = 2),", p = ",
                    format(correlation$p.value,scientific = TRUE, digits = 3, nsmall = 3))
  
  # 绘制散点图和拟合线
  p <- ggplot(plot_data, aes(x = X, y = Y_adj)) +
    geom_point(alpha = 0.3, color = "#4B74B2", size = 2.5) +  # 散点图
    geom_line(aes(group = subjectID), color = "gray", linetype = "dashed", alpha = 0.5) +  # 连接相同 subjectID 的点
    geom_smooth(method = "lm", formula = 'y ~ x',se = TRUE, color = "#4B74B2",fill="#4B74B2") +  # 拟合线
    labs(
      x = X, 
      y = paste("Adjusted PDHC"), 
      title = paste(Y),
      subtitle = sub_title) +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(size = 12),
          axis.text.y = element_text(size = 12),
          plot.title = element_text(size = 12, hjust = 0.5, face = "bold"), 
          aspect.ratio = 1) 
  # 打印图形
  #print(p)
  # 返回模型和绘图数据
  return(list(model = model,p=p))
}

