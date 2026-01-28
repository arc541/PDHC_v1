library(lmerTest)
library(dplyr)
library(ggplot2)
library(cowplot)
library(gridExtra)
rm(list = ls())

source("/Volumes/GRIZ/PDHC/Griz_CodeFromXX/fit_lme_plot.R")
source("/Volumes/GRIZ/PDHC/Griz_CodeFromXX/fit_lm_plot.R")

setwd("/Volumes/GRIZ/PDHC/Figs/Fig4/new")
###############################.   MAIN.   #############################
###############################HCP LM ###############################

rest1=read.csv("/Volumes/GRIZ/PDHC/HCPStats/tableRest1.csv")
rest2=read.csv("/Volumes/GRIZ/PDHC/HCPStats/tableRest2_rmWILD.csv")

p1<- fit_lm_plot(data = rest1,Y = "Rest1_aAICHA_GRFCz",X = "age",covars = c("gender_code", "handness","R1_RelativeRMS_mean"))
p2<- fit_lm_plot(data = rest1,Y = "Rest1_aBNA_RPI_GRFCz",X = "age",covars = c("gender_code", "handness","R1_RelativeRMS_mean"))
p3<- fit_lm_plot(data = rest2,Y = "Rest2_aAICHA_GRFCz",X = "age",covars = c("gender_code", "handness","R2_RelativeRMS_mean"))
p4<- fit_lm_plot(data = rest2,Y = "Rest2_aBNA_RPI_GRFCz",X = "age",covars = c("gender_code", "handness","R2_RelativeRMS_mean"))
plots= list(p1$p,p2$p,p3$p,p4$p)
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_HCP.pdf", width = 8, height = 8)
grid.arrange(grobs = plots[1:4], nrow = 2, ncol = 2)
dev.off()



############################### color nest ###############################
colorNes=read.csv(file = "/Volumes/GRIZ/PDHC/colorNest_stats/ColornestDataset_cat.csv")
dependent_vars = c("REST_AICHA_GRFCz", "REST_BNA_GRFCz", "REST_atlas_128_1_GRFCz", "REST_atlas_128_2_GRFCz", 
                   "REST_atlas_128_3_GRFCz","REST_atlas_128_4_GRFCz", "REST_atlas_128_5_GRFCz",  "REST_atlas_128_6_GRFCz", 
                   "REST_atlas_256_1_GRFCz", "REST_atlas_256_2_GRFCz", "REST_atlas_256_3_GRFCz", "REST_atlas_256_4_GRFCz", 
                   "REST_atlas_256_5_GRFCz", "REST_atlas_256_6_GRFCz")
plot_func_list_colorNest_lme <- list()
plots_colorNest_lme<- list()
for (i in 1:14) {
  plot_func_list_colorNest_lme[[i]] <- fit_lme_plot(
                          data = colorNes,
                          Y = dependent_vars[i],
                          X = "age",
                          covars = c("gender_code", "brain_vols","HM_meanRMS_REST"),
                          random_effect = "subject_id")
  plots_colorNest_lme[[i]]<- plot_func_list_colorNest_lme[[i]]$p}

pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_colorNes_Main.pdf", width = 8, height = 4)
grid.arrange(grobs = plots_colorNest_lme[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_colorNes_supp.pdf", width = 24, height = 8)
grid.arrange(grobs = plots_colorNest_lme[3:14], nrow = 2, ncol = 6)
dev.off()

################################# dHCP ###############################

dHCP=read.csv("/Volumes/GRIZ/PDHC/dHCP_stats/dHCP_termborn_scr_unscr.csv")
dHCP$termflag = "preterm"
dHCP$termflag[dHCP$birth_age>37] = "term"
dHCP$term_code=as.numeric(factor(dHCP$termflag))
dependent_vars = c("scr_AICHA_192_GRFCz", "scr_BNA_123_GRFCz", "scr_atlas128_1_GRFCz", "scr_atlas128_2_GRFCz", 
                   "scr_atlas128_3_GRFCz","scr_atlas128_4_GRFCz", "scr_atlas128_5_GRFCz",  "scr_atlas128_6_GRFCz", 
                   "scr_atlas256_1_GRFCz", "scr_atlas256_2_GRFCz", "scr_atlas256_3_GRFCz", "scr_atlas256_4_GRFCz", 
                   "scr_atlas256_5_GRFCz", "scr_atlas256_6_GRFCz")
plot_func_list_dHCP_lme <- list()
plots_dHCP_lme <- list()
for (i in 1:14) {
  plot_func_list_dHCP_lme[[i]] <- fit_lme_plot(
    data = dHCP,
    Y = dependent_vars[i],
    X = "scan_age",
    covars = c("gender_code", "birth_weight","HM_RelativeRMS_mean","scan_head_circumference","term_code"),
    random_effect = "participant_id")
  plots_dHCP_lme[[i]]<- plot_func_list_dHCP_lme[[i]]$p }
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_dHCP_Main.pdf", width = 8, height = 4)
grid.arrange(grobs = plots_dHCP_lme[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_dHCP_supp.pdf", width = 24, height = 8)
grid.arrange(grobs = plots_dHCP_lme[3:14], nrow = 2, ncol = 6)
dev.off()


###############################.   Supp   #############################


################################# color nest Sigsub. ###############################
colorNes <- colorNes %>%
  group_by(subject_id) %>%           # 按 participant_id 分组
  sample_n(1) %>%                   # 随机选取每组的一条数据
  ungroup() 

plot_func_list <- list()
plots<- list()
for (i in 1:14) {
  plot_func_list[[i]] <- fit_lm_plot(
      data = colorNes,
      Y = dependent_vars[i],
      X = "age",
      covars = c("gender_code", "brain_vols","HM_meanRMS_REST"),
    )
  plots[[i]]<- plot_func_list[[i]]$p}

pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_colorNes_Main_sigsub.pdf", width = 8, height = 4)
grid.arrange(grobs = plots[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_colorNes_supp_sigsub.pdf", width = 24, height = 8)
grid.arrange(grobs = plots[3:14], nrow = 2, ncol = 6)
dev.off()


###############################dHCP LM ###############################
dHCP <- dHCP %>%
  group_by(participant_id) %>%           # 按 participant_id 分组
  sample_n(1) %>%                   # 随机选取每组的一条数据
  ungroup() 

plot_func_list <- list()
plots <- list()
for (i in 1:14) {
  plot_func_list[[i]] <- fit_lm_plot(
    data = dHCP,
    Y = dependent_vars[i],
    X = "scan_age",
    covars = c("gender_code", "birth_weight","HM_RelativeRMS_mean","scan_head_circumference","term_code"))
  plots[[i]]<- plot_func_list[[i]]$p }
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_dHCP_Main_sigsub.pdf", width = 8, height = 4)
grid.arrange(grobs = plots[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_dHCP_supp_sigsub.pdf", width = 24, height = 8)
grid.arrange(grobs = plots[3:14], nrow = 2, ncol = 6)
dev.off()



################################# dHCP term ###############################

dHCP=read.csv("/Volumes/GRIZ/PDHC/dHCP_stats/dHCP_termborn_scr_unscr.csv")
dHCP$termflag = "preterm"
dHCP$termflag[dHCP$birth_age>37] = "term"
dHCP=dHCP[dHCP$termflag=="term",]
dependent_vars = c("scr_AICHA_192_GRFCz", "scr_BNA_123_GRFCz", "scr_atlas128_1_GRFCz", "scr_atlas128_2_GRFCz", 
                   "scr_atlas128_3_GRFCz","scr_atlas128_4_GRFCz", "scr_atlas128_5_GRFCz",  "scr_atlas128_6_GRFCz", 
                   "scr_atlas256_1_GRFCz", "scr_atlas256_2_GRFCz", "scr_atlas256_3_GRFCz", "scr_atlas256_4_GRFCz", 
                   "scr_atlas256_5_GRFCz", "scr_atlas256_6_GRFCz")
plot_func_list <- list()
plots <- list()
for (i in 1:14) {
  plot_func_list[[i]] <- fit_lm_plot(
    data = dHCP,
    Y = dependent_vars[i],
    X = "scan_age",
    covars = c("gender_code", "birth_weight","HM_RelativeRMS_mean","scan_head_circumference"))
  plots[[i]]<- plot_func_list[[i]]$p }
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_dHCP_Main_sigsub_term.pdf", width = 8, height = 4)
grid.arrange(grobs = plots[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_dHCP_supp_sigsub_term.pdf", width = 24, height = 8)
grid.arrange(grobs = plots[3:14], nrow = 2, ncol = 6)
dev.off()

###############################.   Valid   #############################
###############################HCP LM ###############################

rest1=read.csv("/Volumes/GRIZ/PDHC/HCPStats/tableRest1.csv")
rest2=read.csv("/Volumes/GRIZ/PDHC/HCPStats/tableRest2_rmWILD.csv")

rest1=rest1[rest1$R1_RelativeRMS_mean<0.2,]
rest2=rest2[rest2$R2_RelativeRMS_mean<0.2,]

p1<- fit_lm_plot(data = rest1,Y = "Rest1_aAICHA_GRFCz",X = "age",covars = c("gender_code", "handness"))
p2<- fit_lm_plot(data = rest1,Y = "Rest1_aBNA_RPI_GRFCz",X = "age",covars = c("gender_code", "handness"))
p3<- fit_lm_plot(data = rest2,Y = "Rest2_aAICHA_GRFCz",X = "age",covars = c("gender_code", "handness"))
p4<- fit_lm_plot(data = rest2,Y = "Rest2_aBNA_RPI_GRFCz",X = "age",covars = c("gender_code", "handness"))

plots= list(p1$p,p2$p,p3$p,p4$p)
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_HCP_RMS0_2.pdf", width = 8, height = 8)
grid.arrange(grobs = plots[1:4], nrow = 2, ncol = 2)
dev.off()

################################# dHCP fd<0.2 ###############################
dHCP=read.csv("/Volumes/GRIZ/PDHC/dHCP_stats/dHCP_termborn_scr_unscr.csv")
dHCP=dHCP[dHCP$HM_RelativeRMS_mean<0.2,]

dHCP$termflag = "preterm"
dHCP$termflag[dHCP$birth_age>37] = "term"
dHCP$term_code=as.numeric(factor(dHCP$termflag))

dependent_vars = c("scr_AICHA_192_GRFCz", "scr_BNA_123_GRFCz", "scr_atlas128_1_GRFCz", "scr_atlas128_2_GRFCz", 
                   "scr_atlas128_3_GRFCz","scr_atlas128_4_GRFCz", "scr_atlas128_5_GRFCz",  "scr_atlas128_6_GRFCz", 
                   "scr_atlas256_1_GRFCz", "scr_atlas256_2_GRFCz", "scr_atlas256_3_GRFCz", "scr_atlas256_4_GRFCz", 
                   "scr_atlas256_5_GRFCz", "scr_atlas256_6_GRFCz")
plot_func_list_dHCP_lme <- list()
plots_dHCP_lme <- list()
for (i in 1:14) {
  plot_func_list_dHCP_lme[[i]] <- fit_lme_plot(
    data = dHCP,
    Y = dependent_vars[i],
    X = "scan_age",
    covars = c("gender_code", "birth_weight","HM_RelativeRMS_mean","scan_head_circumference","term_code"),
    random_effect = "participant_id")
  plots_dHCP_lme[[i]]<- plot_func_list_dHCP_lme[[i]]$p }
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_dHCP_Main_RMS02.pdf", width = 8, height = 4)
grid.arrange(grobs = plots_dHCP_lme[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_dHCP_supp_RMS02.pdf", width = 24, height = 8)
grid.arrange(grobs = plots_dHCP_lme[3:14], nrow = 2, ncol = 6)
dev.off()

################################# dHCP fd<0.1 ###############################
dHCP=read.csv("/Volumes/GRIZ/PDHC/dHCP_stats/dHCP_termborn_scr_unscr.csv")
dHCP=dHCP[dHCP$HM_RelativeRMS_mean<0.1,]

dHCP$termflag = "preterm"
dHCP$termflag[dHCP$birth_age>37] = "term"
dHCP$term_code=as.numeric(factor(dHCP$termflag))

dependent_vars = c("scr_AICHA_192_GRFCz", "scr_BNA_123_GRFCz", "scr_atlas128_1_GRFCz", "scr_atlas128_2_GRFCz", 
                   "scr_atlas128_3_GRFCz","scr_atlas128_4_GRFCz", "scr_atlas128_5_GRFCz",  "scr_atlas128_6_GRFCz", 
                   "scr_atlas256_1_GRFCz", "scr_atlas256_2_GRFCz", "scr_atlas256_3_GRFCz", "scr_atlas256_4_GRFCz", 
                   "scr_atlas256_5_GRFCz", "scr_atlas256_6_GRFCz")
plot_func_list_dHCP_lme <- list()
plots_dHCP_lme <- list()
for (i in 1:14) {
  plot_func_list_dHCP_lme[[i]] <- fit_lme_plot(
    data = dHCP,
    Y = dependent_vars[i],
    X = "scan_age",
    covars = c("gender_code", "birth_weight","HM_RelativeRMS_mean","scan_head_circumference","term_code"),
    random_effect = "participant_id")
  plots_dHCP_lme[[i]]<- plot_func_list_dHCP_lme[[i]]$p }
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_dHCP_Main_RMS01.pdf", width = 8, height = 4)
grid.arrange(grobs = plots_dHCP_lme[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_dHCP_supp_RMS01.pdf", width = 24, height = 8)
grid.arrange(grobs = plots_dHCP_lme[3:14], nrow = 2, ncol = 6)
dev.off()

############################### color nest RMS<0.2###############################
colorNes=read.csv(file = "/Volumes/GRIZ/PDHC/colorNest_stats/ColornestDataset_cat.csv")
colorNes=colorNes[colorNes$HM_meanRMS_REST<0.2,]

dependent_vars = c("REST_AICHA_GRFCz", "REST_BNA_GRFCz", "REST_atlas_128_1_GRFCz", "REST_atlas_128_2_GRFCz", 
                   "REST_atlas_128_3_GRFCz","REST_atlas_128_4_GRFCz", "REST_atlas_128_5_GRFCz",  "REST_atlas_128_6_GRFCz", 
                   "REST_atlas_256_1_GRFCz", "REST_atlas_256_2_GRFCz", "REST_atlas_256_3_GRFCz", "REST_atlas_256_4_GRFCz", 
                   "REST_atlas_256_5_GRFCz", "REST_atlas_256_6_GRFCz")

plot_func_list_colorNest_lme <- list()
plots_colorNest_lme<- list()
for (i in 1:14) {
  plot_func_list_colorNest_lme[[i]] <- fit_lme_plot(
    data = colorNes,
    Y = dependent_vars[i],
    X = "age",
    covars = c("gender_code", "brain_vols","HM_meanRMS_REST"),
    random_effect = "subject_id")
  plots_colorNest_lme[[i]]<- plot_func_list_colorNest_lme[[i]]$p}

pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_colorNes_Main_RMS02.pdf", width = 8, height = 4)
grid.arrange(grobs = plots_colorNest_lme[1:2], nrow = 1, ncol = 2)
dev.off()
pdf("/Volumes/GRIZ/PDHC/Figs/Fig4/new/age_effect_colorNes_supp)RMS02.pdf", width = 24, height = 8)
grid.arrange(grobs = plots_colorNest_lme[3:14], nrow = 2, ncol = 6)
dev.off()
