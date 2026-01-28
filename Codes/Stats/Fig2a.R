library(ggplot2)
library(patchwork)
library(ggpubr)
data1=read.csv(file = "Rest1_aAICHA_GRFCz_ANOVA.csv")
path_name<-file.path(getwd(),"Rest1_aAICHA_GRFCz_ANOVA.mat")
data1=data.frame(readMat(path_name))
data1.box=data.frame(mat=c(data1$Cont,data1$Ipsi,data1$PDHC),group=c(rep("Cont",length(data1$Cont)),rep("Ipsi",length(data1$Ipsi)),rep("PDHC",length(data1$PDHC))))
p1<-ggplot(data1) + 
  geom_density(aes(x= Cont, y = after_stat(density)), col = "#bd3a52",linewidth=1.1) +
  geom_density(aes(x=Ipsi, y = after_stat(density)), col = "#4b65af",linewidth=1.1)+
  geom_density(aes(x=PDHC, y = after_stat(density)), col = "#8ab07d",linewidth=1.1,adjust=4)+
  theme_classic(base_line_size = 1,base_size = 16)+
  theme(panel.grid = element_blank(),aspect.ratio = 1/2)+
  scale_x_continuous(expand=c(0, 0)) +
  scale_y_continuous(expand=c(0, 0))+xlim(0,1)


my_comparisons<- list(c("Ipsi", "PDHC"), c("Cont", "PDHC"),c("Ipsi", "PDHC"))
data1.box$fact<-factor(
  data1.box$group,
  levels = c("PDHC","Cont","Ipsi")
)
p <- ggplot(data1.box, aes(x=group, y=mat)) +
  geom_jitter(aes(fill=group,color=group),size=0.05,alpha=0.1)+
 scale_color_manual(values = c("Ipsi"="#4b65af","Cont"="#bd3a52","PDHC"="#8ab07d"))+
 # scale_fill_manual(values = c("Ipsi"="#4b65af","Cont"="#bd3a52","PDHC"="#8ab07d"))+
  geom_boxplot(outliers = FALSE,  linewidth=2)+
  theme_classic(base_line_size = 1,base_size = 16)+coord_flip()+ylim(c(0,1))+
  theme(panel.grid = element_blank(),aspect.ratio = 1/2)+ 
  stat_compare_means(comparisons=my_comparisons,method="t.test",label="p.signif")
p1+p+plot_layout(nrow=2,ncol=1)


p <- ggplot(data1.box, aes(x=group, y=mat)) +
  geom_jitter(aes(color=fact),alpha=0.4,stat = "density")+
  scale_color_manual(values = c("Ipsi"="#4b65af","Cont"="#bd3a52","PDHC"="#8ab07d"))+
  # scale_fill_manual(values = c("Ipsi"="#4b65af","Cont"="#bd3a52","PDHC"="#8ab07d"))+
  geom_boxplot(outliers = FALSE,  linewidth=2)+
  theme_classic(base_line_size = 1,base_size = 16)+coord_flip()+ylim(c(0,1))+
  theme(panel.grid = element_blank(),aspect.ratio = 1/2)+ 
  stat_compare_means(comparisons=my_comparisons,method="t.test",label="p.signif")
p1+p+plot_layout(nrow=2,ncol=1)
ggsave("boxTest.PDF",width=20,height=10)


x1<-density(data1$Cont,adjust = 2)
x2<-density(data1$Ipsi)
x3<-density(data1$PDHC)
datax<-data.frame(mat=c(x1$x,x2$x,x3$x),size=c(x1$y,x2$y,x3$y),group=c(rep("Cont",512),rep("Ipsi",512),rep("PDHC",512)))

ggplot(datax,aes(x=group,y=dens,fill=dens))+geom_point(position =  "jitter",size=datax$size/5)

datax$fact<-factor(
  datax$group,
  levels = c("PDHC","Cont","Ipsi")
)

p <- ggplot(datax, aes(x=group, y=mat)) +
  geom_boxplot(linewidth=1,alpha=0.5)+
  geom_point(aes(color=fact),size=datax$size/5,position = "jitter",alpha=0.4)+
  scale_color_manual(values = c("Ipsi"="#4b65af","Cont"="#bd3a52","PDHC"="#8ab07d"))+
  # scale_fill_manual(values = c("Ipsi"="#4b65af","Cont"="#bd3a52","PDHC"="#8ab07d"))+
  theme_classic(base_line_size = 1,base_size = 16)+coord_flip()+ylim(c(0,1))+
  theme(panel.grid = element_blank(),aspect.ratio = 1/2)+ 
  stat_compare_means(comparisons=my_comparisons,method="t.test",label="p.signif")

p1+p+plot_layout(nrow=2,ncol=1)
