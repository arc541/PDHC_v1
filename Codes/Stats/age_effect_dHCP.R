library(ggplot2)
library(dplyr)
library(cowplot)

setwd("/Volumes/GRIZ/PDHC/dHCP_stats/")

data=read.csv("dHCP_termborn_scr_unscr.csv")
data$gender<-as.factor(data$gender)
data$termflag = "preterm"
data$termflag[data$birth_age>37] = "term"
data=data[data$termflag=="term",]
data$termflag=as.factor(data$termflag)
dependent_vars = c("scr_AICHA_192_GRFCz", "scr_BNA_123_GRFCz", "scr_atlas128_1_GRFCz", "scr_atlas128_2_GRFCz", 
                   "scr_atlas128_3_GRFCz","scr_atlas128_4_GRFCz", "scr_atlas128_5_GRFCz",  "scr_atlas128_6_GRFCz", 
                   "scr_atlas256_1_GRFCz", "scr_atlas256_2_GRFCz", "scr_atlas256_3_GRFCz", "scr_atlas256_4_GRFCz", 
                   "scr_atlas256_5_GRFCz", "scr_atlas256_6_GRFCz")
modelX= glm(scan_age ~gender  + birth_weight + HM_RelativeRMS_mean + scan_head_circumference, 
            data = data, family = gaussian())
data$scan_age_res = residuals(modelX)

plots = list()
results <- list()

# Fit the GLM model
for (i in 1:14){
  glm1 = as.formula(paste(dependent_vars[i],"~ scan_age +gender_code + birth_weight + HM_RelativeRMS_mean + scan_head_circumference"))
  model <- glm(glm1, data = data, family = gaussian())
  # Create a new data frame for prediction
  sum_model= summary(model)
   Y_fitted = data[[dependent_vars[i]]] - model$model$gender_code*model$coefficients["gender_code"] -
    model$model$birth_weight*model$coefficients["birth_weight"] -model$model$HM_RelativeRMS_mean*model$coefficients["HM_RelativeRMS_mean"] -
    model$model$scan_head_circumference*model$coefficients["scan_head_circumference"] 
  Coef1 = model$coefficients[c("gender_code","birth_weight","scan_head_circumference","HM_RelativeRMS_mean")]

  means <- colMeans(model$model[, c("gender_code", "birth_weight", "scan_head_circumference", "HM_RelativeRMS_mean")])
  # Create a 100 by 4 matrix with these means
  CVs <- matrix(rep(means, each = nrow(data)), nrow = nrow(data), byrow = FALSE) 
  CV = Coef1["gender_code"]*CVs[,1] + Coef1["birth_weight"]*CVs[,2] +Coef1["scan_head_circumference"]*CVs[,3] +Coef1["HM_RelativeRMS_mean"]*CVs[,4] 
  data_Fitted = data.frame(Yfitted = Y_fitted +CV,X = data$scan_age)
  
  # Get predictions and confidence intervals
  age_seq <- seq(min(data$scan_age), max(data$scan_age), length.out = 100)
  new_data <- expand.grid(scan_age = age_seq,  
                          gender_code = mean(data$gender_code),  # Change as needed
                          HM_RelativeRMS_mean = mean(data$HM_RelativeRMS_mean, na.rm = TRUE),  
                          scan_head_circumference = mean(data$scan_head_circumference, na.rm = TRUE),
                          birth_weight = mean(data$birth_weight, na.rm = TRUE))
  predictions <- predict(model, newdata = new_data, se.fit = TRUE)
  new_data$fit <- predictions$fit
  new_data$lower <- predictions$fit - 1.96 * predictions$se.fit
  new_data$upper <- predictions$fit + 1.96 * predictions$se.fit
  
  glmY = as.formula(paste(dependent_vars[i],"~  +gender  + birth_weight + HM_RelativeRMS_mean + scan_head_circumference"))
  modelY<- glm(glmY, data = data, family = gaussian())
  cor_test <- cor.test(data$scan_age_res, residuals(modelY))
  correlation <- cor_test$estimate
  p_value <- cor_test$p.value
  
  # Generate the plot
  plots[[i]]= ggplot(new_data, aes(x = scan_age, y = fit)) +
    geom_point(data = data_Fitted, aes(x = X, y = Yfitted),colour  = "#4B74B2", alpha = 0.3,size = 3) +
    geom_line(aes(x = scan_age, y = fit),colour = "#4B74B2",linewidth = 2) +  # Corrected to use aes() directly
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2,fill = "#4B74B2") +
    labs(title = dependent_vars[i], x = "scan age", y = "Fitted PDHC") +
    annotate("text", x = Inf, y = Inf, 
             label = paste0("r = ", round(correlation, 2), ", ", 
                            "p = ", format(p_value, digits = 2),"\n ",
                            "T = ",format(sum_model$coefficients["scan_age","t value"],digits = 3),", ",
                            "Cohens'D = ",format(sum_model$coefficients["scan_age","t value"]/sqrt(nrow(data)),digits = 2)),
             hjust = 1.1, vjust = 1.1, size = 5, color = "black",fontface = "italic") +
    scale_y_continuous(expand = c(0,0),limits = c(0.1,0.7))+
    scale_x_continuous(expand = c(0,0),limits = c(37,45))+
    theme_classic(base_size = 12,base_line_size = 1)+
  theme(aspect.ratio = 1,axis.text = element_text(size = 12))
  
 ggsave(plot = plots[[i]],path = "LM",filename = paste("CorrAge_",dependent_vars[i],".png",sep = ""),height = 6,width = 6)   
 combined_results=data.frame(response = dependent_vars[i],
                             R=correlation,
                             p = p_value,
                             Tvalue = sum_model$coefficients["scan_age","t value"],
                             CohenD = sum_model$coefficients["scan_age","t value"]/sqrt(nrow(data)))
 results[[i]] <- combined_results
}

# Combine results into a single data frame
final_results <- bind_rows(results)
write.csv(final_results, "LM/CorrAge_results.csv", row.names = FALSE)

combined_plot1 <- plot_grid(plots[[1]], plots[[2]])
# First row: 2 plots
combined_plot2 <- plot_grid( plots[[3]], plots[[4]], plots[[5]], plots[[6]], plots[[7]], plots[[8]], 
                             plots[[9]], plots[[10]], plots[[11]], plots[[12]],plots[[13]], plots[[14]],
                             ncol = 6, nrow = 2, align = "hv",rel_widths = c(1, 1) )
ggsave("LM/CorrAge_Cov_atlas.png", plot = combined_plot1,dpi = 600,width = 12,height = 6)
ggsave("LM/CorrAge_Cov_atlas.pdf", plot = combined_plot1,dpi = 600,width = 12,height = 6)
ggsave("LM/CorrAge_Cov_rand.png", plot = combined_plot2,dpi = 600,width = 30,height = 12)
ggsave("LM/CorrAge_Cov_rand.pdf", plot = combined_plot2,dpi = 600,width = 30,height = 12)
