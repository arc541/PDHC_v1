library(lme4)
library(dplyr)
library(ggplot2)
library(cowplot)
library(gridExtra)
library(scales)  # 需要安装并加载scales包


rm(list = ls())
source("/Volumes/GRIZ/PDHC/Griz_CodeFromXX/loo_cv_plot.R")
rest1=read.csv("/Volumes/GRIZ/PDHC/HCPStats/tableRest1.csv")
rest2=read.csv("/Volumes/GRIZ/PDHC/HCPStats/tableRest2_rmWILD.csv")

p1 <- loo_cv_plot(data = rest1, y_var = "Rest1_aAICHA_GRFCz", x_var = "age")
p2 <- loo_cv_plot(data = rest1, y_var = "Rest1_aBNA_RPI_GRFCz", x_var = "age")
p3 <- loo_cv_plot(data = rest2, y_var = "Rest2_aAICHA_GRFCz", x_var = "age")
p4 <- loo_cv_plot(data = rest2, y_var = "Rest2_aBNA_RPI_GRFCz", x_var = "age")

pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/HCP_age_loocv_Main.pdf", width = 8, height = 8)
grid.arrange(grobs = list(p1$plot,p2$plot,p3$plot,p4$plot), nrow = 2, ncol = 2)
dev.off()


##dHCP LME
rm(list = ls())
source("/Volumes/GRIZ/PDHC/Griz_CodeFromXX/loo_lme_predict.R")
source("/Volumes/GRIZ/PDHC/Griz_CodeFromXX/loo_cv_plot.R")

data=read.csv("/Volumes/GRIZ/PDHC/dHCP_stats/dHCP_termborn_scr_unscr.csv")
dependent_vars = c("scr_AICHA_192_GRFCz", "scr_BNA_123_GRFCz", "scr_atlas128_1_GRFCz", "scr_atlas128_2_GRFCz", 
                   "scr_atlas128_3_GRFCz","scr_atlas128_4_GRFCz", "scr_atlas128_5_GRFCz",  "scr_atlas128_6_GRFCz", 
                   "scr_atlas256_1_GRFCz", "scr_atlas256_2_GRFCz", "scr_atlas256_3_GRFCz", "scr_atlas256_4_GRFCz", 
                   "scr_atlas256_5_GRFCz", "scr_atlas256_6_GRFCz")
plot_func_list <- list()
for (i in 1:14) {
  plot_func_list[[i]] <- loo_lme_predict(data = data, response_var = dependent_vars[i], 
                                         fixed_vars = c("scan_age"), random_vars = c("1"), group_var = "participant_id")  }
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/dHCP_age_loocv_Main.pdf", width = 8, height = 4)
grid.arrange(grobs = plot_func_list[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/dHCP_age_loocv_supp.pdf", width = 24, height = 8)
grid.arrange(grobs = plot_func_list[3:14], nrow = 2, ncol = 6)
dev.off()

#dHCP LM
data <- data %>%
  group_by(participant_id) %>%           # 按 participant_id 分组
  sample_n(1) %>%                   # 随机选取每组的一条数据
  ungroup() 

plot_func_list <- list()
for (i in 1:14) {
  plot_func_list[[i]] <- loo_cv_plot(data = data, y_var = dependent_vars[i], x_var = "scan_age")
}
for (i in 1:14) {
  plot_func_list[[i]] <- plot_func_list[[i]]$plot
}
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/dHCP_age_loocv_sigle_scan_Main.pdf", width = 8, height = 4)
grid.arrange(grobs = plot_func_list[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/dHCP_age_loocv_sigle_scan_supp.pdf", width = 24, height = 8)
grid.arrange(grobs = plot_func_list[3:14], nrow = 2, ncol = 6)
# 关闭 PDF 设备
dev.off()

## color nest

rm(list = ls())
source("/Volumes/GRIZ/PDHC/Griz_CodeFromXX/loo_lme_predict.R")
source("/Volumes/GRIZ/PDHC/Griz_CodeFromXX/loo_cv_plot.R")

data=read.csv("/Volumes/GRIZ/PDHC/colorNest_stats/ColornestDataset_cat.csv")

dependent_vars = c("REST_AICHA_GRFCz", "REST_BNA_GRFCz", "REST_atlas_128_1_GRFCz", "REST_atlas_128_2_GRFCz", 
                   "REST_atlas_128_3_GRFCz","REST_atlas_128_4_GRFCz", "REST_atlas_128_5_GRFCz",  "REST_atlas_128_6_GRFCz", 
                   "REST_atlas_256_1_GRFCz", "REST_atlas_256_2_GRFCz", "REST_atlas_256_3_GRFCz", "REST_atlas_256_4_GRFCz", 
                   "REST_atlas_256_5_GRFCz", "REST_atlas_256_6_GRFCz")

plot_func_list <- list()
for (i in 1:14) {
  plot_func_list[[i]] <- loo_lme_predict(data = data, response_var = dependent_vars[i], 
                                         fixed_vars = c("age"), random_vars = c("1"), group_var = "subject_id")  }

pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/colorNest_age_loocv_Main.pdf", width = 8, height = 4)
grid.arrange(grobs = plot_func_list[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/colorNest_age_loocv_supp.pdf", width = 24, height = 8)
grid.arrange(grobs = plot_func_list[3:14], nrow = 2, ncol = 6)
# 关闭 PDF 设备
dev.off()


#LM_LOOCV sigle sub

data <- data %>%
  group_by(subject_id) %>%           # 按 subjectID 分组
  sample_n(1) %>%                   # 随机选取每组的一条数据
  ungroup() 
plot_func_list <- list()
for (i in 1:14) {
  plot_func_list[[i]] <- loo_cv_plot(data = data, y_var ="age", x_var = dependent_vars[i] )
}
for (i in 1:14) {
  plot_func_list[[i]] <- plot_func_list[[i]]$plot
}
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/colorNest_age_loocv_sigle_scan_Main_1.pdf", width = 8, height = 4)
grid.arrange(grobs = plot_func_list[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/colorNest_age_loocv_sigle_scan_supp_1.pdf", width = 24, height = 8)
grid.arrange(grobs = plot_func_list[3:14], nrow = 2, ncol = 6)
# 关闭 PDF 设备
dev.off()

