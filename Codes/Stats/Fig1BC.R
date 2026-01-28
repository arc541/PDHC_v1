library(ggplot2)
library(patchwork)
library(ggpubr)

dataX<-read.csv('tableRest1Rest2.csv')

griz_fig1C=function(data1,data2,xName,yName){
  
  datax=as.data.frame(cbind(data1,data2))
p<-ggplot(datax,aes(data1,data2))+
  geom_point(size=4,alpha=0.3,color="#6baed6")+
  geom_smooth(method = "lm", formula = y~x, color = "#756bb1", fill = "#cbc9e2",level=0.95)+
  theme_classic(base_line_size = 1,base_size = 16)+geom_abline(slope = 1,intercept = 0,lty="dashed")+xlim(c(0.1,.5))+ylim(c(0.1,0.5))+
  theme(panel.grid = element_blank(),aspect.ratio = 1/1)+stat_cor()+
  xlab(xName)+ylab(yName)
return(p)
}
griz_fig1B=function(data1,data2,xName){
  datax=as.data.frame(cbind(data1,data2))
  p<-ggplot(datax) + geom_histogram(aes(x = data1, y = after_stat(ndensity)),fill = "#bd3a52",color="white", alpha = 0.5) +
    geom_histogram(aes(x=data2, y = after_stat(ndensity)),fill = "#4b65af", color="white", alpha = 0.5) + 
    geom_density(aes(x= data1, y = after_stat(ndensity)), col = "#bd3a52",linewidth=1.1) +
    geom_density(aes(x=data2, y = after_stat(ndensity)), col = "#4b65af",linewidth=1.1)+xlim(c(0.1,0.5))+
    theme_classic(base_line_size = 1,base_size = 16)+
    theme(panel.grid = element_blank(),aspect.ratio = 1/1)+
    xlab(xName)+ylab("Scaled density")
  return(p)
}
p1<-griz_fig1C(dataX$Rest1_aAICHA_GRFCz,dataX$Rest2_aAICHA_GRFCz,"Rest1 AICHA","Rest2")
p2<-griz_fig1C(dataX$Rest1_aBNA_RPI_GRFCz,dataX$Rest2_aBNA_RPI_GRFCz,"Rest1 BNA","Rest2")
p3<-griz_fig1C(dataX$Rest1_aAICHA_GRFCz,dataX$Rest1_aBNA_RPI_GRFCz,"Rest1 AICHA","BNA")
p4<-griz_fig1C(dataX$Rest2_aAICHA_GRFCz,dataX$Rest2_aBNA_RPI_GRFCz,"Rest2 AICHA","BNA")

p11<-griz_fig1B(dataX$Rest1_aAICHA_GRFCz,dataX$Rest2_aAICHA_GRFCz,"AICHA")
p21<-griz_fig1B(dataX$Rest1_aBNA_RPI_GRFCz,dataX$Rest2_aBNA_RPI_GRFCz,"BNA")
p31<-griz_fig1B(dataX$Rest1_aAICHA_GRFCz,dataX$Rest1_aBNA_RPI_GRFCz,"Rest1")
p41<-griz_fig1B(dataX$Rest2_aAICHA_GRFCz,dataX$Rest2_aBNA_RPI_GRFCz,"Rest2")

p11+p21+p31+p41+
  p1+p2+p3+p4+
  plot_layout(ncol = 4,nrow = 2)
ggsave("fig1_BC.PDF",width = 20,height = 10)