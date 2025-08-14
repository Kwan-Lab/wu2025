## dendrite plasticity: 
# lingxiao's 2p calcium imaging of dendrite branches and spines, acute pre/post exposure, it and pt neurons
# measures averaged by fov (average within-branch first)
# 
# notes:
# use mixed model to do statistics about conditional probability
# 
# 20230107 $nks/HW kwanlab @ cornell bme

## remove workspace variables
rm(list=ls())

install.packages('car')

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
proj_dir <- "C:/research/R/conditionalprob"
data_dir <- "C:/research/R/conditionalprob"
output_dir <- paste(proj_dir, "output", sep = "/")

## load data table(s)
dendrite    <- read.csv(paste(data_dir, "conditional_mixedeffect.csv", sep = "/"), header = TRUE)     # branch data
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
  dat.name <- "probability"
  dat$dendrite_id <- factor(paste(dat$celltype, dat$mouse, dat$cell, dat$ROI, dat$genotype, dat$pairs, sep = "_"))
  dat$mouse <- factor(dat$mouse)
  dat$cell <- factor(dat$cell)
  dat$ROI <- factor(dat$ROI)
  dat$genotype <- factor(dat$genotype)
  dat$pair <- factor(dat$pairs)
  dat$celltype <- factor(dat$celltype)
  dat[is.na(dat) | dat=="Inf"] = NA
  
  # remove eventrate outlier from branch data
  hist(dat$probability)
  datfilt <- dat[dat[, "probability"] < 1, ]
  
  ## LME: branch by treatment x cell type (controlling for treatment order and nested random intercept for subject:fov)
  mod3 <- lmer(probability ~ genotype * pair*celltype + (1 | mouse /cell/ ROI), data = datfilt)
  anova(mod3)
  # summary(mod3)             # get residual and random effect variances, re-summarize fixed effects, correlation of fixed effects
  # plot(mod3)                # visual check(s) on residual linearity & variance
  # qqnorm(residuals(mod3))   # visual check on normality of residuals (done in plot(mod3) as well)
  # fixef(mod3)               # summarize fixed effects
  # ranef(mod3)               # summarize random effects
  # coef(mod3)                # full/expanded table of coefficients from mixed model
  
  ## write out anova table
  write.csv(x = anova(mod3), paste(output_dir, paste("two_way_anova", dat.name, "_", format(Sys.time(), "%Y%m%d"), ".csv", sep = ""), sep = "/"))
  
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
  
  n.WT = c(n.all = sum(datfilt$genotype == "WT"))
  n.WT.pt = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "PT"))
  n.WT.it = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "IT"))
  n.WT.pt.12 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "1_2"))
  n.WT.it.12 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "1_2"))
  n.WT.pt.13 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "1_3"))
  n.WT.it.13 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "1_3"))
  n.WT.pt.21 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "2_1"))
  n.WT.it.21 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "2_1"))
  n.WT.pt.23 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "2_3"))
  n.WT.it.23 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "2_3"))
  n.WT.pt.31 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "3_1"))
  n.WT.it.31 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "3_1"))
  n.WT.pt.32 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "3_2"))
  n.WT.it.32 = c(n.all = sum(datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "3_2"))

  
  n.KO = c(n.all = sum(datfilt$genotype == "KO"))
  n.KO.pt = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "PT"))
  n.KO.it = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "IT"))
  n.KO.pt.12 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "1_2"))
  n.KO.it.12 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "1_2"))
  n.KO.pt.13 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "1_3"))
  n.KO.it.13 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "1_3"))
  n.KO.pt.21 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "2_1"))
  n.KO.it.21 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "2_1"))
  n.KO.pt.23 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "2_3"))
  n.KO.it.23 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "2_3"))
  n.KO.pt.31 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "3_1"))
  n.KO.it.31 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "3_1"))
  n.KO.pt.32 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "3_2"))
  n.KO.it.32 = c(n.all = sum(datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "3_2"))

  
  # 2-sample t-test of means (KO minus WT)
  meas <- datfilt$probability
  all_x <- meas[datfilt$genotype == "KO"]
  all_y <- meas[datfilt$genotype == "WT"]
  it_x <- meas[datfilt$genotype == "KO" & datfilt$celltype == "IT"]
  it_y <- meas[datfilt$genotype == "WT" & datfilt$celltype == "IT"]
  pt_x <- meas[datfilt$genotype == "KO" & datfilt$celltype == "PT"]
  pt_y <- meas[datfilt$genotype == "WT" & datfilt$celltype == "PT"]
  it_x_12 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "1_2"]
  it_y_12 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "1_2"]
  it_x_13 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "1_3"]
  it_y_13 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "1_3"]
  it_x_21 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "2_1"]
  it_y_21 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "2_1"]
  it_x_23 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "2_3"]
  it_y_23 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "2_3"]
  it_x_31 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "3_1"]
  it_y_31 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "3_1"]
  it_x_32 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "IT" & datfilt$pair == "1_2"]
  it_y_32 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "IT" & datfilt$pair == "1_2"]
  
  pt_x_12 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "1_2"]
  pt_y_12 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "1_2"]
  pt_x_13 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "1_3"]
  pt_y_13 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "1_3"]
  pt_x_21 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "2_1"]
  pt_y_21 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "2_1"]
  pt_x_23 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "2_3"]
  pt_y_23 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "2_3"]
  pt_x_31 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "3_1"]
  pt_y_31 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "3_1"]
  pt_x_32 <- meas[datfilt$genotype == "KO" & datfilt$celltype == "PT" & datfilt$pair == "1_2"]
  pt_y_32 <- meas[datfilt$genotype == "WT" & datfilt$celltype == "PT" & datfilt$pair == "1_2"]
                  
  testmeans.all <- t.test(x = all_x, y = all_y, alternative = "two.sided")
  testmeans.it <- t.test(x = it_x, y = it_y, alternative = "two.sided")
  testmeans.pt <- t.test(x = pt_x, y = pt_y, alternative = "two.sided")
  
  testmeans.pt_12 <- t.test(x = pt_x_12, y = pt_y_12, alternative = "two.sided")
  testmeans.pt_13 <- t.test(x = pt_x_13, y = pt_y_13, alternative = "two.sided")
  testmeans.pt_21 <- t.test(x = pt_x_21, y = pt_y_21, alternative = "two.sided")
  testmeans.pt_23 <- t.test(x = pt_x_23, y = pt_y_23, alternative = "two.sided")
  testmeans.pt_31 <- t.test(x = pt_x_31, y = pt_y_31, alternative = "two.sided")
  testmeans.pt_32 <- t.test(x = pt_x_12, y = pt_y_32, alternative = "two.sided")
  
  testmeans.it_12 <- t.test(x = it_x_12, y = it_y_12, alternative = "two.sided")
  testmeans.it_13 <- t.test(x = it_x_13, y = it_y_13, alternative = "two.sided")
  testmeans.it_21 <- t.test(x = it_x_21, y = it_y_21, alternative = "two.sided")
  testmeans.it_23 <- t.test(x = it_x_23, y = it_y_23, alternative = "two.sided")
  testmeans.it_31 <- t.test(x = it_x_31, y = it_y_31, alternative = "two.sided")
  testmeans.it_32 <- t.test(x = it_x_12, y = it_y_32, alternative = "two.sided")
  
  all.tab <- c(testmeans.all$estimate[1], testmeans.all$estimate[2], diff = testmeans.all$estimate[1] - testmeans.all$estimate[2], stderr = testmeans.all$stderr, n1 = n.KO[1], n2 = n.WT[1], testmeans.all$statistic, testmeans.all$parameter, testmeans.all$p.value, testmeans.all$conf.int[1], testmeans.all$conf.int[2])
  names(all.tab) = c("KO", "WT", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  it.tab <- c(testmeans.it$estimate[1], testmeans.it$estimate[2], diff = testmeans.it$estimate[1] - testmeans.it$estimate[2], stderr = testmeans.it$stderr, n1 = n.KO.it[1], n2 = n.WT.it[1], testmeans.it$statistic, testmeans.it$parameter, testmeans.it$p.value, testmeans.it$conf.int[1], testmeans.it$conf.int[2])
  names(it.tab) = c("KO", "WT", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  pt.tab <- c(testmeans.pt$estimate[1], testmeans.pt$estimate[2], diff = testmeans.pt$estimate[1] - testmeans.pt$estimate[2], stderr = testmeans.pt$stderr, n1 = n.KO.pt[1], n2 = n.WT.pt[1], testmeans.pt$statistic, testmeans.pt$parameter, testmeans.pt$p.value, testmeans.pt$conf.int[1], testmeans.pt$conf.int[2])
  names(pt.tab) = c("KO", "WT", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  it_12.tab = c(testmeans.it_12$estimate[1], testmeans.it_12$estimate[2], diff = testmeans.it_12$estimate[1] - testmeans.it_12$estimate[2], stderr = testmeans.it_12$stderr, n1 = n.KO.it.12[1], n2 = n.WT.it.12[1], testmeans.it_12$statistic, testmeans.it_12$parameter, testmeans.it_12$p.value, testmeans.it_12$conf.int[1], testmeans.it_12$conf.int[2])
  names(it_12.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  it_13.tab = c(testmeans.it_13$estimate[1], testmeans.it_13$estimate[2], diff = testmeans.it_13$estimate[1] - testmeans.it_13$estimate[2], stderr = testmeans.it_13$stderr, n1 = n.KO.it.13[1], n2 = n.WT.it.13[1], testmeans.it_13$statistic, testmeans.it_13$parameter, testmeans.it_13$p.value, testmeans.it_13$conf.int[1], testmeans.it_13$conf.int[2])
  names(it_13.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  it_21.tab = c(testmeans.it_21$estimate[1], testmeans.it_21$estimate[2], diff = testmeans.it_21$estimate[1] - testmeans.it_21$estimate[2], stderr = testmeans.it_21$stderr, n1 = n.KO.it.21[1], n2 = n.WT.it.21[1], testmeans.it_21$statistic, testmeans.it_21$parameter, testmeans.it_21$p.value, testmeans.it_21$conf.int[1], testmeans.it_21$conf.int[2])
  names(it_21.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  it_23.tab = c(testmeans.it_23$estimate[1], testmeans.it_23$estimate[2], diff = testmeans.it_23$estimate[1] - testmeans.it_23$estimate[2], stderr = testmeans.it_23$stderr, n1 = n.KO.it.23[1], n2 = n.WT.it.23[1], testmeans.it_23$statistic, testmeans.it_23$parameter, testmeans.it_23$p.value, testmeans.it_23$conf.int[1], testmeans.it_23$conf.int[2])
  names(it_23.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  it_31.tab = c(testmeans.it_31$estimate[1], testmeans.it_31$estimate[2], diff = testmeans.it_31$estimate[1] - testmeans.it_31$estimate[2], stderr = testmeans.it_31$stderr, n1 = n.KO.it.31[1], n2 = n.WT.it.31[1], testmeans.it_31$statistic, testmeans.it_31$parameter, testmeans.it_31$p.value, testmeans.it_31$conf.int[1], testmeans.it_31$conf.int[2])
  names(it_31.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  it_32.tab = c(testmeans.it_32$estimate[1], testmeans.it_32$estimate[2], diff = testmeans.it_32$estimate[1] - testmeans.it_32$estimate[2], stderr = testmeans.it_32$stderr, n1 = n.KO.it.32[1], n2 = n.WT.it.32[1], testmeans.it_32$statistic, testmeans.it_32$parameter, testmeans.it_32$p.value, testmeans.it_32$conf.int[1], testmeans.it_32$conf.int[2])
  names(it_32.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  pt_12.tab = c(testmeans.pt_12$estimate[1], testmeans.pt_12$estimate[2], diff = testmeans.pt_12$estimate[1] - testmeans.pt_12$estimate[2], stderr = testmeans.pt_12$stderr, n1 = n.KO.pt.12[1], n2 = n.WT.pt.12[1], testmeans.pt_12$statistic, testmeans.pt_12$parameter, testmeans.pt_12$p.value, testmeans.pt_12$conf.int[1], testmeans.pt_12$conf.int[2])
  names(pt_12.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  pt_13.tab = c(testmeans.pt_13$estimate[1], testmeans.pt_13$estimate[2], diff = testmeans.pt_13$estimate[1] - testmeans.pt_13$estimate[2], stderr = testmeans.pt_13$stderr, n1 = n.KO.pt.13[1], n2 = n.WT.pt.13[1], testmeans.pt_13$statistic, testmeans.pt_13$parameter, testmeans.pt_13$p.value, testmeans.pt_13$conf.int[1], testmeans.pt_13$conf.int[2])
  names(pt_13.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  pt_21.tab = c(testmeans.pt_21$estimate[1], testmeans.pt_21$estimate[2], diff = testmeans.pt_21$estimate[1] - testmeans.pt_21$estimate[2], stderr = testmeans.pt_21$stderr, n1 = n.KO.pt.21[1], n2 = n.WT.pt.21[1], testmeans.pt_21$statistic, testmeans.pt_21$parameter, testmeans.pt_21$p.value, testmeans.pt_21$conf.int[1], testmeans.pt_21$conf.int[2])
  names(pt_21.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  pt_23.tab = c(testmeans.pt_23$estimate[1], testmeans.pt_23$estimate[2], diff = testmeans.pt_23$estimate[1] - testmeans.pt_23$estimate[2], stderr = testmeans.pt_23$stderr, n1 = n.KO.pt.23[1], n2 = n.WT.pt.23[1], testmeans.pt_23$statistic, testmeans.pt_23$parameter, testmeans.pt_23$p.value, testmeans.pt_23$conf.int[1], testmeans.pt_23$conf.int[2])
  names(pt_23.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  pt_31.tab = c(testmeans.pt_31$estimate[1], testmeans.pt_31$estimate[2], diff = testmeans.pt_31$estimate[1] - testmeans.pt_31$estimate[2], stderr = testmeans.pt_31$stderr, n1 = n.KO.pt.31[1], n2 = n.WT.pt.31[1], testmeans.pt_31$statistic, testmeans.pt_31$parameter, testmeans.pt_31$p.value, testmeans.pt_31$conf.int[1], testmeans.pt_31$conf.int[2])
  names(pt_31.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  pt_32.tab = c(testmeans.pt_32$estimate[1], testmeans.pt_32$estimate[2], diff = testmeans.pt_32$estimate[1] - testmeans.pt_32$estimate[2], stderr = testmeans.pt_32$stderr, n1 = n.KO.pt.32[1], n2 = n.WT.pt.32[1], testmeans.pt_32$statistic, testmeans.pt_32$parameter, testmeans.pt_32$p.value, testmeans.pt_32$conf.int[1], testmeans.pt_32$conf.int[2])
  names(pt_32.tab) = c("apical", "proximal", "diff", "stderr", "n1", "n2", "t", "df", "pvalue", "diff.conf95.lo", "diff.conf95.hi")
  
  # accumulate & write out post hoc 2-sample t-test tables
  conc.all.tab <- rbind(all.tab, it.tab, pt.tab,it_12.tab,it_13.tab,pt_12.tab, pt_13.tab, it_21.tab, it_23.tab, pt_21.tab, pt_23.tab,it_31.tab, it_32.tab, pt_31.tab, pt_32.tab)
  print(conc.all.tab)
  write.csv(x = conc.all.tab, paste(output_dir, paste("genotype_celltype_", dat.name, "_", format(Sys.time(), "%Y%m%d"), ".csv", sep = ""), sep = "/"))
  
 