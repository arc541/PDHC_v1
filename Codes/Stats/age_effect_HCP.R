library(ggplot2)
library(patchwork)
rm(list = ls())
setwd("/Volumes/GRIZ/PDHC/HCPStats/Age_Efftct/")

rest1=read.csv("../tableRest1.csv")
rest2=read.csv("../tableRest2_rmWILD.csv")


## age x gender
lm1_aicha<- lm(Rest1_aAICHA_GRFCz ~ age*gender_code+handness+R1_RelativeRMS_mean,rest1)
lm1_bna<- lm(Rest1_aBNA_RPI_GRFCz ~ age*gender_code+handness+R1_RelativeRMS_mean,rest1)

lm2_aicha<- lm(Rest2_aAICHA_GRFCz ~ age*gender_code+handness+R2_RelativeRMS_mean,rest2)
lm2_bna<- lm(Rest2_aBNA_RPI_GRFCz ~ age*gender_code+handness+R2_RelativeRMS_mean,rest2)
models <- list(lm1_aicha=lm1_aicha,lm1_bna=lm1_bna,lm2_aicha=lm2_aicha,lm2_bna=lm2_bna)
# 使用lapply对每个模型应用summary
summaries <- lapply(models, summary)
output_file <- "ageXgender_cross_model_summaries_withRMS.txt"
# 打开文件进行写入
sink(output_file)
summaries
sink()


## age efftct

lm1_aicha<- lm(Rest1_aAICHA_GRFCz ~ age+gender_code+handness+R1_RelativeRMS_mean,rest1)
lm1_bna<- lm(Rest1_aBNA_RPI_GRFCz ~ age+gender_code+handness+R1_RelativeRMS_mean,rest1)

lm2_aicha<- lm(Rest2_aAICHA_GRFCz ~ age+gender_code+handness+R2_RelativeRMS_mean,rest2)
lm2_bna<- lm(Rest2_aBNA_RPI_GRFCz ~ age+gender_code+handness+R2_RelativeRMS_mean,rest2)
models <- list(lm1_aicha=lm1_aicha,lm1_bna=lm1_bna,lm2_aicha=lm2_aicha,lm2_bna=lm2_bna)
# 使用lapply对每个模型应用summary
summaries <- lapply(models, summary)
output_file <- "age_effect_model_summaries_RMS.txt"
# 打开文件进行写入
sink(output_file)
summaries
sink()

## 
source("/Volumes/GRIZ/PDHC/dHCP_stats/griz_drawCorr.R")
source("/Volumes/GRIZ/PDHC/dHCP_stats/griz_drawCorr.R")

g_adjX <- function(Y, x1, x2, x3) {
  data <- data.frame(Y = Y, x1 = x1, x2 = x2, x3 = x3)
  lm_model <- lm(Y ~ x1 + x2 + x3, data = data)
  # 提取截距
  intercept <- coef(lm_model)[1]  # 截距项
  cov_effect <- + coef(lm_model)[3] * x2 + coef(lm_model)[4] * x3
  Y_adjusted <- Y - cov_effect + intercept
  return(Y_adjusted)
}

y1_aicha<- g_adjX(rest1$Rest1_aAICHA_GRFCz,rest1$age,rest1$gender_code,rest1$handness)
y1_bna<- g_adjX(rest1$Rest1_aBNA_RPI_GRFCz,rest1$age,rest1$gender_code,rest1$handness)

y2_aicha<- g_adjX(rest2$Rest2_aAICHA_GRFCz,rest2$age,rest2$gender_code,rest2$handness)
y2_bna<- g_adjX(rest2$Rest2_aBNA_RPI_GRFCz,rest2$age,rest2$gender_code,rest2$handness)

p1<-griz_drawCorr_LM(data.frame("Fitted_PDHC"=y1_aicha,"Age"=rest1$age),"y1_aicha")
p2<-griz_drawCorr_LM(data.frame("Fitted_PDHC"=y1_bna,"Age"=rest1$age),"y1_bna")

p3<-griz_drawCorr_LM(data.frame("Fitted_PDHC"=y2_aicha,"Age"=rest2$age),"y2_aicha")
p4<-griz_drawCorr_LM(data.frame("Fitted_PDHC"=y2_bna,"Age"=rest2$age),"y2_bna")

px=p1+p2+p3+p4+plot_layout(ncol = 2,nrow = 2)
ggsave(filename = "PDHC_Adj_age_effect_rest12.pdf",plot = px,device = "pdf",width = 10,height = 10)


p1<-griz_drawCorr_LM(data.frame("Fitted_PDHC"=rest1$Rest1_aAICHA_GRFCz,"Age"=rest1$age),"y1_aicha")
p2<-griz_drawCorr_LM(data.frame("Fitted_PDHC"=rest1$Rest1_aBNA_RPI_GRFCz,"Age"=rest1$age),"y1_bna")

p3<-griz_drawCorr_LM(data.frame("Fitted_PDHC"=rest2$Rest2_aAICHA_GRFCz,"Age"=rest2$age),"y2_aicha")
p4<-griz_drawCorr_LM(data.frame("Fitted_PDHC"=rest2$Rest2_aBNA_RPI_GRFCz,"Age"=rest2$age),"y2_bna")

px=p1+p2+p3+p4+plot_layout(ncol = 2,nrow = 2)
ggsave(filename = "PDHC_unAdj_age_effect_rest12.pdf",plot = px,device = "pdf",width = 10,height = 10)




## LOOCV



