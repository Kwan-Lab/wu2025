## dendrite plasticity: 
# lingxiao's 2p calcium imaging of dendrite branches and spines, acute pre/post exposure, it and pt neurons
# measures averaged by fov (average within-branch first)
# 
# notes:
# 
# 
# 20230107 $nks kwanlab @ cornell bme

## remove workspace variables
rm(list=ls())


## load some packages (all useful but not necessarily used in current version of script)
library(car)        # convenient anova estimation
library(afex)       # analysis of anova outputs
library(ez)         # easy analysis of factorial experiments 
library(reshape2)   # helpful for reshaping data tables
library(lme4)       # base tools for linear, generalized (and also nonlinear) mixed effects models
library(multcomp)   # useful gen lin hypothesis testing alongside/comparator to aov {stats}, afex aov {afex}, and aov car {afex}
library(emmeans)    # estimated marginal means
library(lmtest)     # linear model diagnostics
library(lmerTest)   # wrapper for lmer with some additional utility outputs, control of sum of squares type, etc.
library(ggplot2)    # pretty plotting utilities


## directories
proj_dir <- "C:/research/R/spontaneous-activity-excel"
data_dir <- "C:/research/R/spontaneous-activity-excel"
output_dir <- paste(proj_dir, "output", sep = "/")

## load data table(s)
dendrite    <- read.csv(paste(data_dir, "mixed-effect-er_freq_tc.csv", sep = "/"), header = TRUE)     # branch data
# spine     <- read.csv(paste(data_dir, "dendrites_plasticity_pt_it_data_spines_20230107.csv", sep = "/"), header = TRUE)       # spine data before regressing out branch
#spine_reg <- read.csv(paste(data_dir, "dendrites_plasticity_pt_it_data_spines_reg_20230107.csv", sep = "/"), header = TRUE)   # spine data after regressing out branch

## calculate delta values ( [post - pre] / pre )
#branch$eventrate_delta <- (branch$eventrate_post - branch$eventrate_pre) / branch$eventrate_pre
#branch$amplitude_delta <- (branch$amplitude_post - branch$amplitude_pre) / branch$amplitude_pre
#branch$frequency_delta <- (branch$frequency_post - branch$frequency_pre) / branch$frequency_pre
# spine$eventrate_delta <- (spine$eventrate_post - spine$eventrate_pre) / spine$eventrate_pre
# spine$amplitude_delta <- (spine$amplitude_post - spine$amplitude_pre) / spine$amplitude_pre
# spine$frequency_delta <- (spine$frequency_post - spine$frequency_pre) / spine$frequency_pre

#spine_reg$eventrate_delta <- (spine_reg$eventrate_post - spine_reg$eventrate_pre) / spine_reg$eventrate_pre
#spine_reg$amplitude_delta <- (spine_reg$amplitude_post - spine_reg$amplitude_pre) / spine_reg$amplitude_pre
#spine_reg$frequency_delta <- (spine_reg$frequency_post - spine_reg$frequency_pre) / spine_reg$frequency_pre

## LME: branch
for (analyze_raw_event_rate in 1) 
{
  ## data setup
  dat <- dendrite
  dat.name <- "eventrate"
  dat$dendrite_id <- factor(paste(dat$Mouse, dat$Cell, dat$ROI, dat$Genotype, dat$Compartment, sep = "_"))
  dat$Mouse <- factor(dat$Mouse)
  dat$Cell <- factor(dat$Cell)
  dat$ROI <- factor(dat$ROI)
  dat$Genotype <- factor(dat$Genotype)
  dat$Compartment <- factor(dat$Compartment)
  dat$celltype <- factor(dat$celltype)
  dat[is.na(dat) | dat=="Inf"] = NA
  
  # remove eventrate outlier from branch data
  hist(dat$Event_rate_raw)
  datfilt <- dat[dat[, "Event_rate_raw"] < 1, ]
  
  ## LME: branch by treatment x cell type (controlling for treatment order and nested random intercept for subject:fov)
  mod3 <- lmer(Event_rate_raw ~ Genotype * Compartment*celltype + (1 | Mouse /Cell/ ROI), data = datfilt)
  anova(mod3)
  # summary(mod3)             # get residual and random effect variances, re-summarize fixed effects, correlation of fixed effects
  # plot(mod3)                # visual check(s) on residual linearity & variance
  # qqnorm(residuals(mod3))   # visual check on normality of residuals (done in plot(mod3) as well)
  # fixef(mod3)               # summarize fixed effects
  # ranef(mod3)               # summarize random effects
  # coef(mod3)                # full/expanded table of coefficients from mixed model
  
  ## write out anova table
  write.csv(x = anova(mod3), paste(output_dir, paste("anova_table", dat.name, "_", format(Sys.time(), "%Y%m%d"), ".csv", sep = ""), sep = "/"))
  
  # ## dot plot branch data
  # dodge <- position_dodge(width = 0.75)
  # ggplot(dat, aes(x = factor(cell_type), y = 100*eventrate_delta, color = factor(treatment))) +
  #   geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  #   geom_violin(trim = FALSE, width = .75, position = dodge) +
  #   geom_boxplot(outlier.shape = NA, width = 0.2, position = dodge) +
  #   # geom_point(position = position_jitterdodge(jitter.width = 0.25), size = 1, alpha = 0.5) +
  #   scale_color_manual(values = c("Red", "Black")) +
  #   ylim(-75, 250) +
  #   theme_bw() +
  #   theme(legend.position="none") +
  #   theme(panel.border = element_blank(), axis.line = element_line(), plot.title = element_text(hjust = 0.5, size = 16), axis.text = element_text(size = 16), axis.title = element_text(size = 16)) +
  #   theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black")) +
  #   labs(title = "Change in Branch Event Rate by Cell Type", x = "Cell Type", y = expression(Delta * "Event Rate (%) [(Post - Pre) / Pre]"))
  
  # grouped sample sizes
  n.WT = c(n.all = sum(datfilt$Genotype == "WT"))
  n.WT.pt = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT"))
  n.WT.it = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT"))
  n.WT.pt.A = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "A"))
  n.WT.it.A = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "A"))
  n.WT.pt.T = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "T"))
  n.WT.it.T = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "T"))
  n.WT.pt.P = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "P"))
  n.WT.it.P = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "P"))
  
  n.KO = c(n.all = sum(datfilt$Genotype == "KO"))
  n.KO.pt = c(n.all = sum(datfilt$Genotype == "KO" & datfilt$celltype == "PT"))
  n.KO.it = c(n.all = sum(datfilt$Genotype == "KO" & datfilt$celltype == "IT"))
  n.KO.pt.A = c(n.all = sum(datfilt$Genotype == "KO" & datfilt$celltype == "PT" & datfilt$Compartment == "A"))
  n.KO.it.A = c(n.all = sum(datfilt$Genotype == "KO" & datfilt$celltype == "IT" & datfilt$Compartment == "A"))
  n.KO.pt.T = c(n.all = sum(datfilt$Genotype == "KO" & datfilt$celltype == "PT" & datfilt$Compartment == "T"))
  n.KO.it.T = c(n.all = sum(datfilt$Genotype == "KO" & datfilt$celltype == "IT" & datfilt$Compartment == "T"))
  n.KO.pt.P = c(n.all = sum(datfilt$Genotype == "KO" & datfilt$celltype == "PT" & datfilt$Compartment == "P"))
  n.KO.it.P = c(n.all = sum(datfilt$Genotype == "KO" & datfilt$celltype == "IT" & datfilt$Compartment == "P"))
  
  # 2-sample t-test of means (KO minus WT)
  meas <- datfilt$Event_rate_raw
  all_x <- meas[datfilt$Genotype == "KO"]
  all_y <- meas[datfilt$Genotype == "WT"]
  it_x <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "IT"]
  it_y <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "IT"]
  pt_x <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "PT"]
  pt_y <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "PT"]
  it_x_A <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "IT" & datfilt$Compartment == "A"]
  it_y_A <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "A"]
  it_x_T <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "IT" & datfilt$Compartment == "T"]
  it_y_T <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "T"]
  it_x_P <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "IT" & datfilt$Compartment == "P"]
  it_y_P <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "P"]
  pt_x_A <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "PT" & datfilt$Compartment == "A"]
  pt_y_A <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "A"]
  pt_x_T <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "PT" & datfilt$Compartment == "T"]
  pt_y_T <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "T"]
  pt_x_P <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "PT" & datfilt$Compartment == "P"]
  pt_y_P <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "P"]
  
  
  testmeans.all <- t.test(x = all_x, y = all_y, alternative = "two.sided")
  testmeans.it <- t.test(x = it_x, y = it_y, alternative = "two.sided")
  testmeans.pt <- t.test(x = pt_x, y = pt_y, alternative = "two.sided")
  testmeans.x_it_AP <- t.test(x = it_x_A, y = it_x_P, alternative = "two.sided")
  testmeans.x_it_TP <- t.test(x = it_x_T, y = it_x_P, alternative = "two.sided")
  testmeans.x_it_AT <- t.test(x = it_x_A, y = it_x_T, alternative = "two.sided")
  testmeans.y_it_AP <- t.test(x = it_y_A, y = it_y_P, alternative = "two.sided")
  testmeans.y_it_TP <- t.test(x = it_y_T, y = it_y_P, alternative = "two.sided")
  testmeans.y_it_AT <- t.test(x = it_y_A, y = it_y_T, alternative = "two.sided")
  testmeans.x_pt_AP <- t.test(x = pt_x_A, y = pt_x_P, alternative = "two.sided")
  testmeans.x_pt_TP <- t.test(x = pt_x_T, y = pt_x_P, alternative = "two.sided")
  testmeans.x_pt_AT <- t.test(x = pt_x_A, y = pt_x_T, alternative = "two.sided")
  testmeans.y_pt_AP <- t.test(x = pt_y_A, y = pt_y_P, alternative = "two.sided")
  testmeans.y_pt_TP <- t.test(x = pt_y_T, y = pt_y_P, alternative = "two.sided")
  testmeans.y_pt_AT <- t.test(x = pt_y_A, y = pt_y_T, alternative = "two.sided")

  
  all.tab <- c(testmeans.all$estimate[1], testmeans.all$estimate[2], diff = testmeans.all$estimate[1] - testmeans.all$estimate[2], stderr = testmeans.all$stderr, n1 = n.KO[1], n2 = n.WT[1], testmeans.all$statistic, testmeans.all$parameter, testmeans.all$p.value, testmeans.all$conf.int[1], testmeans.all$conf.int[2])
  names(all.tab) = c("KO", "WT", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  it.tab <- c(testmeans.it$estimate[1], testmeans.it$estimate[2], diff = testmeans.it$estimate[1] - testmeans.it$estimate[2], stderr = testmeans.it$stderr, n1 = n.KO.it[1], n2 = n.WT.it[1], testmeans.it$statistic, testmeans.it$parameter, testmeans.it$p.value, testmeans.it$conf.int[1], testmeans.it$conf.int[2])
  names(it.tab) = c("KO", "WT", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  pt.tab <- c(testmeans.pt$estimate[1], testmeans.pt$estimate[2], diff = testmeans.pt$estimate[1] - testmeans.pt$estimate[2], stderr = testmeans.pt$stderr, n1 = n.KO.pt[1], n2 = n.WT.pt[1], testmeans.pt$statistic, testmeans.pt$parameter, testmeans.pt$p.value, testmeans.pt$conf.int[1], testmeans.pt$conf.int[2])
  names(pt.tab) = c("KO", "WT", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  x_it_AP.tab = c(testmeans.x_it_AP$estimate[1], testmeans.x_it_AP$estimate[2], diff = testmeans.x_it_AP$estimate[1] - testmeans.x_it_AP$estimate[2], stderr = testmeans.x_it_AP$stderr, n1 = n.KO.it.A[1], n2 = n.KO.it.P[1], testmeans.x_it_AP$statistic, testmeans.x_it_AP$parameter, testmeans.x_it_AP$p.value, testmeans.x_it_AP$conf.int[1], testmeans.x_it_AP$conf.int[2])
  names(x_it_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  x_it_TP.tab = c(testmeans.x_it_TP$estimate[1], testmeans.x_it_TP$estimate[2], diff = testmeans.x_it_TP$estimate[1] - testmeans.x_it_TP$estimate[2], stderr = testmeans.x_it_TP$stderr, n1 = n.KO.it.T[1], n2 = n.KO.it.P[1], testmeans.x_it_TP$statistic, testmeans.x_it_TP$parameter, testmeans.x_it_TP$p.value, testmeans.x_it_TP$conf.int[1], testmeans.x_it_TP$conf.int[2])
  names(x_it_TP.tab) = c("trunk", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  x_it_AT.tab = c(testmeans.x_it_AT$estimate[1], testmeans.x_it_AT$estimate[2], diff = testmeans.x_it_AT$estimate[1] - testmeans.x_it_AT$estimate[2], stderr = testmeans.x_it_AT$stderr, n1 = n.KO.it.A[1], n2 = n.KO.it.T[1], testmeans.x_it_AT$statistic, testmeans.x_it_AT$parameter, testmeans.x_it_AT$p.value, testmeans.x_it_AT$conf.int[1], testmeans.x_it_AT$conf.int[2])
  names(x_it_AT.tab) = c("apical", "trunk", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  x_pt_AP.tab = c(testmeans.x_pt_AP$estimate[1], testmeans.x_pt_AP$estimate[2], diff = testmeans.x_pt_AP$estimate[1] - testmeans.x_pt_AP$estimate[2], stderr = testmeans.x_pt_AP$stderr, n1 = n.KO.pt.A[1], n2 = n.KO.pt.P[1], testmeans.x_pt_AP$statistic, testmeans.x_pt_AP$parameter, testmeans.x_pt_AP$p.value, testmeans.x_pt_AP$conf.int[1], testmeans.x_pt_AP$conf.int[2])
  names(x_pt_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  x_pt_TP.tab = c(testmeans.x_pt_TP$estimate[1], testmeans.x_pt_TP$estimate[2], diff = testmeans.x_pt_TP$estimate[1] - testmeans.x_pt_TP$estimate[2], stderr = testmeans.x_pt_TP$stderr, n1 = n.KO.pt.T[1], n2 = n.KO.pt.P[1], testmeans.x_pt_TP$statistic, testmeans.x_pt_TP$parameter, testmeans.x_pt_TP$p.value, testmeans.x_pt_TP$conf.int[1], testmeans.x_pt_TP$conf.int[2])
  names(x_pt_TP.tab) = c("trunk", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  x_pt_AT.tab = c(testmeans.x_pt_AT$estimate[1], testmeans.x_pt_AT$estimate[2], diff = testmeans.x_pt_AT$estimate[1] - testmeans.x_pt_AT$estimate[2], stderr = testmeans.x_pt_AT$stderr, n1 = n.KO.pt.A[1], n2 = n.KO.pt.T[1], testmeans.x_pt_AT$statistic, testmeans.x_pt_AT$parameter, testmeans.x_pt_AT$p.value, testmeans.x_pt_AT$conf.int[1], testmeans.x_pt_AT$conf.int[2])
  names(x_pt_AT.tab) = c("proximal", "trunk", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  y_it_AP.tab = c(testmeans.y_it_AP$estimate[1], testmeans.y_it_AP$estimate[2], diff = testmeans.y_it_AP$estimate[1] - testmeans.y_it_AP$estimate[2], stderr = testmeans.y_it_AP$stderr, n1 = n.WT.it.A[1], n2 = n.WT.it.P[1], testmeans.y_it_AP$statistic, testmeans.y_it_AP$parameter, testmeans.y_it_AP$p.value, testmeans.y_it_AP$conf.int[1], testmeans.y_it_AP$conf.int[2])
  names(y_it_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  y_it_TP.tab = c(testmeans.y_it_TP$estimate[1], testmeans.y_it_TP$estimate[2], diff = testmeans.y_it_TP$estimate[1] - testmeans.y_it_TP$estimate[2], stderr = testmeans.y_it_TP$stderr, n1 = n.WT.it.T[1], n2 = n.WT.it.P[1], testmeans.y_it_TP$statistic, testmeans.y_it_TP$parameter, testmeans.y_it_TP$p.value, testmeans.y_it_TP$conf.int[1], testmeans.y_it_TP$conf.int[2])
  names(y_it_TP.tab) = c("trunk", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  y_it_AT.tab = c(testmeans.y_it_AT$estimate[1], testmeans.y_it_AT$estimate[2], diff = testmeans.y_it_AT$estimate[1] - testmeans.y_it_AT$estimate[2], stderr = testmeans.y_it_AT$stderr, n1 = n.WT.it.A[1], n2 = n.WT.it.T[1], testmeans.y_it_AT$statistic, testmeans.y_it_AT$parameter, testmeans.y_it_AT$p.value, testmeans.y_it_AT$conf.int[1], testmeans.y_it_AT$conf.int[2])
  names(y_it_AT.tab) = c("apical", "trunk", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  y_pt_AP.tab = c(testmeans.y_pt_AP$estimate[1], testmeans.y_pt_AP$estimate[2], diff = testmeans.y_pt_AP$estimate[1] - testmeans.y_pt_AP$estimate[2], stderr = testmeans.y_pt_AP$stderr, n1 = n.WT.pt.A[1], n2 = n.WT.pt.P[1], testmeans.y_pt_AP$statistic, testmeans.y_pt_AP$parameter, testmeans.y_pt_AP$p.value, testmeans.y_pt_AP$conf.int[1], testmeans.y_pt_AP$conf.int[2])
  names(y_pt_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  y_pt_TP.tab = c(testmeans.y_pt_TP$estimate[1], testmeans.y_pt_TP$estimate[2], diff = testmeans.y_pt_TP$estimate[1] - testmeans.y_pt_TP$estimate[2], stderr = testmeans.y_pt_TP$stderr, n1 = n.WT.pt.T[1], n2 = n.WT.pt.P[1], testmeans.y_pt_TP$statistic, testmeans.y_pt_TP$parameter, testmeans.y_pt_TP$p.value, testmeans.y_pt_TP$conf.int[1], testmeans.y_pt_TP$conf.int[2])
  names(y_pt_TP.tab) = c("trunk", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  y_pt_AT.tab = c(testmeans.y_it_AT$estimate[1], testmeans.y_it_AT$estimate[2], diff = testmeans.y_it_AT$estimate[1] - testmeans.y_it_AT$estimate[2], stderr = testmeans.y_it_AT$stderr, n1 = n.WT.pt.A[1], n2 = n.WT.pt.T[1], testmeans.y_pt_AT$statistic, testmeans.y_pt_AT$parameter, testmeans.y_pt_AT$p.value, testmeans.y_pt_AT$conf.int[1], testmeans.y_pt_AT$conf.int[2])
  names(y_pt_AT.tab) = c("apical", "trunk", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  
  
  # accumulate & write out post hoc 2-sample t-test tables
  conc.all.tab <- rbind(all.tab, it.tab, pt.tab,x_it_AP.tab,x_it_TP.tab, x_it_AT.tab, x_pt_AP.tab, x_pt_TP.tab,x_pt_AT.tab, y_it_AP.tab, y_it_TP.tab,y_it_AT.tab, y_pt_AP.tab, y_pt_TP.tab,y_pt_AT.tab)
  print(conc.all.tab)
  write.csv(x = conc.all.tab, paste(output_dir, paste("genotype_celltype_", dat.name, "_", format(Sys.time(), "%Y%m%d"), ".csv", sep = ""), sep = "/"))
  
  # # 2-sample wilcoxon ranksum tests of medians (psilocybin minus saline)
  # meas <- datfilt$eventrate_delta
  # all_x <- meas[datfilt$treatment == "psilocybin"]
  # all_y <- meas[datfilt$treatment == "saline"]
  # it_x <- meas[datfilt$treatment == "psilocybin" & datfilt$cell_type == "IT"]
  # it_y <- meas[datfilt$treatment == "saline" & datfilt$cell_type == "IT"]
  # pt_x <- meas[datfilt$treatment == "psilocybin" & datfilt$cell_type == "PT"]
  # pt_y <- meas[datfilt$treatment == "saline" & datfilt$cell_type == "PT"]
  # testmeds.all <- wilcox.test(x = all_x, y = all_y)
  # testmeds.it <- wilcox.test(x = it_x, y = it_y)
  # testmeds.pt <- wilcox.test(x = pt_x, y = pt_y)
  
  # # Various 2-sample variance tests (psilocybin vs. saline)
  # meas <- datfilt$eventrate_delta
  # all_x <- meas[datfilt$treatment == "psilocybin"]
  # all_y <- meas[datfilt$treatment == "saline"]
  # it_x <- meas[datfilt$treatment == "psilocybin" & datfilt$cell_type == "IT"]
  # it_y <- meas[datfilt$treatment == "saline" & datfilt$cell_type == "IT"]
  # pt_x <- meas[datfilt$treatment == "psilocybin" & datfilt$cell_type == "PT"]
  # pt_y <- meas[datfilt$treatment == "saline" & datfilt$cell_type == "PT"]
  # # var.test(x = it_x, y = it_y, alternative = "two.sided")
  # # var.test(x = pt_x, y = pt_y, alternative = "two.sided")
  # # bartlett.test(x = c(it_x, it_y), g = c(rep(1, length(it_x)), rep(2, length(it_y))), alternative = "two.sided")
  # # bartlett.test(x = c(pt_x, pt_y), g = c(rep(1, length(pt_x)), rep(2, length(pt_y))), alternative = "two.sided")
  # testvars.all <- leveneTest(y = c(all_x, all_y), group = factor(c(rep(1, length(all_x)), rep(2, length(all_y)))))
  # testvars.it <- leveneTest(y = c(it_x, it_y), group = factor(c(rep(1, length(it_x)), rep(2, length(it_y)))))
  # testvars.pt <- leveneTest(y = c(pt_x, pt_y), group = factor(c(rep(1, length(pt_x)), rep(2, length(pt_y)))))
  
}

## LME: branch
for (analyze_raw_frequency in 1) 
{
  ## data setup
  dat <- dendrite
  dat.name <- "frequency"
  dat$dendrite_id <- factor(paste(dat$Mouse, dat$Cell, dat$ROI, dat$Genotype, dat$Compartment, sep = "_"))
  dat$Mouse <- factor(dat$Mouse)
  dat$Cell <- factor(dat$Cell)
  dat$ROI <- factor(dat$ROI)
  dat$Genotype <- factor(dat$Genotype)
  dat$Compartment <- factor(dat$Compartment)
  dat$celltype <- factor(dat$celltype)
  dat[is.na(dat) | dat=="Inf"] = NA
  
  # remove eventrate outlier from branch data
  hist(dat$Frequncy_raw)
  datfilt <- dat[dat[, "Frequncy_raw"] < 1, ]
  
  ## LME: branch by treatment x cell type (controlling for treatment order and nested random intercept for subject:fov)
  mod3 <- lmer(Frequncy_raw ~ Genotype * Compartment*celltype + (1 | Mouse /Cell/ ROI), data = datfilt)
  anova(mod3)
  # summary(mod3)             # get residual and random effect variances, re-summarize fixed effects, correlation of fixed effects
  # plot(mod3)                # visual check(s) on residual linearity & variance
  # qqnorm(residuals(mod3))   # visual check on normality of residuals (done in plot(mod3) as well)
  # fixef(mod3)               # summarize fixed effects
  # ranef(mod3)               # summarize random effects
  # coef(mod3)                # full/expanded table of coefficients from mixed model
  
  ## write out anova table
  write.csv(x = anova(mod3), paste(output_dir, paste("ANOVA_table", dat.name, "_", format(Sys.time(), "%Y%m%d"), ".csv", sep = ""), sep = "/"))
  
  # ## dot plot branch data
  # dodge <- position_dodge(width = 0.75)
  # ggplot(dat, aes(x = factor(cell_type), y = 100*eventrate_delta, color = factor(treatment))) +
  #   geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  #   geom_violin(trim = FALSE, width = .75, position = dodge) +
  #   geom_boxplot(outlier.shape = NA, width = 0.2, position = dodge) +
  #   # geom_point(position = position_jitterdodge(jitter.width = 0.25), size = 1, alpha = 0.5) +
  #   scale_color_manual(values = c("Red", "Black")) +
  #   ylim(-75, 250) +
  #   theme_bw() +
  #   theme(legend.position="none") +
  #   theme(panel.border = element_blank(), axis.line = element_line(), plot.title = element_text(hjust = 0.5, size = 16), axis.text = element_text(size = 16), axis.title = element_text(size = 16)) +
  #   theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black")) +
  #   labs(title = "Change in Branch Event Rate by Cell Type", x = "Cell Type", y = expression(Delta * "Event Rate (%) [(Post - Pre) / Pre]"))
  
  # grouped sample sizes
  n.WT = c(n.all = sum(datfilt$Genotype == "WT"))
  n.WT.pt = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT"))
  n.WT.it = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT"))
  n.WT.pt.A = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "A"))
  n.WT.it.A = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "A"))
  n.WT.pt.T = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "T"))
  n.WT.it.T = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "T"))
  n.WT.pt.P = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "P"))
  n.WT.it.P = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "P"))
  
  n.KO = c(n.all = sum(datfilt$Genotype == "KO"))
  n.KO.pt = c(n.all = sum(datfilt$Genotype == "KO" & datfilt$celltype == "PT"))
  n.KO.it = c(n.all = sum(datfilt$Genotype == "KO" & datfilt$celltype == "IT"))
  n.KO.pt.A = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "A"))
  n.KO.it.A = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "A"))
  n.KO.pt.T = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "T"))
  n.KO.it.T = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "T"))
  n.KO.pt.P = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "P"))
  n.KO.it.P = c(n.all = sum(datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "P"))
  
  # 2-sample t-test of means (KO minus WT)
  meas <- datfilt$Frequncy_raw
  all_x <- meas[datfilt$Genotype == "KO"]
  all_y <- meas[datfilt$Genotype == "WT"]
  it_x <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "IT"]
  it_y <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "IT"]
  pt_x <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "PT"]
  pt_y <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "PT"]
  it_x_A <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "IT" & datfilt$Compartment == "A"]
  it_y_A <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "A"]
  it_x_T <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "IT" & datfilt$Compartment == "T"]
  it_y_T <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "T"]
  it_x_P <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "IT" & datfilt$Compartment == "P"]
  it_y_P <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "IT" & datfilt$Compartment == "P"]
  pt_x_A <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "PT" & datfilt$Compartment == "A"]
  pt_y_A <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "A"]
  pt_x_T <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "PT" & datfilt$Compartment == "T"]
  pt_y_T <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "T"]
  pt_x_P <- meas[datfilt$Genotype == "KO" & datfilt$celltype == "PT" & datfilt$Compartment == "P"]
  pt_y_P <- meas[datfilt$Genotype == "WT" & datfilt$celltype == "PT" & datfilt$Compartment == "P"]
  
  
  testmeans.all <- t.test(x = all_x, y = all_y, alternative = "two.sided")
  testmeans.it <- t.test(x = it_x, y = it_y, alternative = "two.sided")
  testmeans.pt <- t.test(x = pt_x, y = pt_y, alternative = "two.sided")
  testmeans.x_it_AP <- t.test(x = it_x_A, y = it_x_P, alternative = "two.sided")
  testmeans.x_it_TP <- t.test(x = it_x_T, y = it_x_P, alternative = "two.sided")
  testmeans.y_it_AP <- t.test(x = it_y_A, y = it_y_P, alternative = "two.sided")
  testmeans.y_it_TP <- t.test(x = it_y_T, y = it_y_P, alternative = "two.sided")
  testmeans.x_pt_AP <- t.test(x = pt_x_A, y = pt_x_P, alternative = "two.sided")
  testmeans.x_pt_TP <- t.test(x = pt_x_T, y = pt_x_P, alternative = "two.sided")
  testmeans.y_pt_AP <- t.test(x = pt_y_A, y = pt_y_P, alternative = "two.sided")
  testmeans.y_pt_TP <- t.test(x = pt_y_T, y = pt_y_P, alternative = "two.sided")
  
  all.tab <- c(testmeans.all$estimate[1], testmeans.all$estimate[2], diff = testmeans.all$estimate[1] - testmeans.all$estimate[2], stderr = testmeans.all$stderr, n1 = n.KO[1], n2 = n.WT[1], testmeans.all$statistic, testmeans.all$parameter, testmeans.all$p.value, testmeans.all$conf.int[1], testmeans.all$conf.int[2])
  names(all.tab) = c("KO", "WT", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  it.tab <- c(testmeans.it$estimate[1], testmeans.it$estimate[2], diff = testmeans.it$estimate[1] - testmeans.it$estimate[2], stderr = testmeans.it$stderr, n1 = n.KO.it[1], n2 = n.WT.it[1], testmeans.it$statistic, testmeans.it$parameter, testmeans.it$p.value, testmeans.it$conf.int[1], testmeans.it$conf.int[2])
  names(it.tab) = c("KO", "WT", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  pt.tab <- c(testmeans.pt$estimate[1], testmeans.pt$estimate[2], diff = testmeans.pt$estimate[1] - testmeans.pt$estimate[2], stderr = testmeans.pt$stderr, n1 = n.KO.pt[1], n2 = n.WT.pt[1], testmeans.pt$statistic, testmeans.pt$parameter, testmeans.pt$p.value, testmeans.pt$conf.int[1], testmeans.pt$conf.int[2])
  names(pt.tab) = c("KO", "WT", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  x_it_AP.tab = c(testmeans.x_it_AP$estimate[1], testmeans.x_it_AP$estimate[2], diff = testmeans.x_it_AP$estimate[1] - testmeans.x_it_AP$estimate[2], stderr = testmeans.x_it_AP$stderr, n1 = n.KO.it.A[1], n2 = n.KO.it.P[1], testmeans.x_it_AP$statistic, testmeans.x_it_AP$parameter, testmeans.x_it_AP$p.value, testmeans.x_it_AP$conf.int[1], testmeans.x_it_AP$conf.int[2])
  names(x_it_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  x_it_TP.tab = c(testmeans.x_it_TP$estimate[1], testmeans.x_it_TP$estimate[2], diff = testmeans.x_it_TP$estimate[1] - testmeans.x_it_TP$estimate[2], stderr = testmeans.x_it_TP$stderr, n1 = n.KO.it.T[1], n2 = n.KO.it.P[1], testmeans.x_it_TP$statistic, testmeans.x_it_TP$parameter, testmeans.x_it_TP$p.value, testmeans.x_it_TP$conf.int[1], testmeans.x_it_TP$conf.int[2])
  names(x_it_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  x_pt_AP.tab = c(testmeans.x_pt_AP$estimate[1], testmeans.x_pt_AP$estimate[2], diff = testmeans.x_pt_AP$estimate[1] - testmeans.x_pt_AP$estimate[2], stderr = testmeans.x_pt_AP$stderr, n1 = n.KO.it.A[1], n2 = n.KO.it.P[1], testmeans.x_pt_AP$statistic, testmeans.x_pt_AP$parameter, testmeans.x_pt_AP$p.value, testmeans.x_pt_AP$conf.int[1], testmeans.x_pt_AP$conf.int[2])
  names(x_pt_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  x_pt_TP.tab = c(testmeans.x_pt_TP$estimate[1], testmeans.x_pt_TP$estimate[2], diff = testmeans.x_pt_TP$estimate[1] - testmeans.x_pt_TP$estimate[2], stderr = testmeans.x_pt_TP$stderr, n1 = n.KO.it.T[1], n2 = n.KO.it.P[1], testmeans.x_pt_TP$statistic, testmeans.x_pt_TP$parameter, testmeans.x_pt_TP$p.value, testmeans.x_pt_TP$conf.int[1], testmeans.x_pt_TP$conf.int[2])
  names(x_pt_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  y_it_AP.tab = c(testmeans.y_it_AP$estimate[1], testmeans.y_it_AP$estimate[2], diff = testmeans.y_it_AP$estimate[1] - testmeans.y_it_AP$estimate[2], stderr = testmeans.y_it_AP$stderr, n1 = n.KO.it.A[1], n2 = n.KO.it.P[1], testmeans.y_it_AP$statistic, testmeans.y_it_AP$parameter, testmeans.y_it_AP$p.value, testmeans.y_it_AP$conf.int[1], testmeans.y_it_AP$conf.int[2])
  names(y_it_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  y_it_TP.tab = c(testmeans.y_it_TP$estimate[1], testmeans.y_it_TP$estimate[2], diff = testmeans.y_it_TP$estimate[1] - testmeans.y_it_TP$estimate[2], stderr = testmeans.y_it_TP$stderr, n1 = n.KO.it.T[1], n2 = n.KO.it.P[1], testmeans.y_it_TP$statistic, testmeans.y_it_TP$parameter, testmeans.y_it_TP$p.value, testmeans.y_it_TP$conf.int[1], testmeans.y_it_TP$conf.int[2])
  names(y_it_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  y_pt_AP.tab = c(testmeans.y_pt_AP$estimate[1], testmeans.y_pt_AP$estimate[2], diff = testmeans.y_pt_AP$estimate[1] - testmeans.y_pt_AP$estimate[2], stderr = testmeans.y_pt_AP$stderr, n1 = n.KO.it.A[1], n2 = n.KO.it.P[1], testmeans.y_pt_AP$statistic, testmeans.y_pt_AP$parameter, testmeans.y_pt_AP$p.value, testmeans.y_pt_AP$conf.int[1], testmeans.y_pt_AP$conf.int[2])
  names(y_pt_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  y_pt_TP.tab = c(testmeans.y_pt_TP$estimate[1], testmeans.y_pt_TP$estimate[2], diff = testmeans.y_pt_TP$estimate[1] - testmeans.y_pt_TP$estimate[2], stderr = testmeans.y_pt_TP$stderr, n1 = n.KO.it.T[1], n2 = n.KO.it.P[1], testmeans.y_pt_TP$statistic, testmeans.y_pt_TP$parameter, testmeans.y_pt_TP$p.value, testmeans.y_pt_TP$conf.int[1], testmeans.y_pt_TP$conf.int[2])
  names(y_pt_AP.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  
  # accumulate & write out post hoc 2-sample t-test tables
  conc.all.tab <- rbind(all.tab, it.tab, pt.tab,x_it_AP.tab,x_it_TP.tab,x_pt_AP.tab, x_pt_TP.tab, y_it_AP.tab, y_it_TP.tab, y_pt_AP.tab, y_pt_TP.tab)
  print(conc.all.tab)
  write.csv(x = conc.all.tab, paste(output_dir, paste("genotype_celltype_frequency", dat.name, "_", format(Sys.time(), "%Y%m%d"), ".csv", sep = ""), sep = "/"))

  
  }

