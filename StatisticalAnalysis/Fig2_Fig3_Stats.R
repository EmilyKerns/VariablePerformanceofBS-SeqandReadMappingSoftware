# Asssess how mean percent methylation and depth per sample varies due to read mapping method
# Figures 2 & 3


# Load libraries ----------------------------------------------------------

library(readxl)
library(tidyverse)
library(ggplot2)
library(car)
library(FSA)
library(ggstatsplot)
library(ggpubr)
library(dplyr)
library(ggpmisc)
library(cowplot)
library(DHARMa)

# Mean percent methylation ------------------------------------------------



PercMethyl <- read_excel("/home/ekerns/MethylMethods/QCStats_1.xlsx", sheet = "MeanPercMeth")

PercMethylMeans <- PercMethyl[, c("FishID", "SequencingMethod", "Batch", "Population", "RearingEnv", "TotalSequences", "bwameth.mean", "bismark.mean", "biscuit.mean", "bsbolt.mean", "bismarkL.mean", "HISAT.mean")]

PercMethylClean <- PercMethylMeans %>% 
  filter(!is.na(bismarkL.mean) & !is.na(bismark.mean)) %>% 
  pivot_longer(
    cols = c("bwameth.mean", "bismark.mean", "biscuit.mean", "bsbolt.mean", "bismarkL.mean", "HISAT.mean"), 
    names_to = "AlignmentMethod",
    values_to = "Mean"
  ) %>% 
  mutate(AlignmentMethod = case_when(
    AlignmentMethod == "bwameth.mean" ~ "BWAMeth",
    AlignmentMethod == "bismark.mean" ~ "Bismark",
    AlignmentMethod == "biscuit.mean" ~ "Biscuit",
    AlignmentMethod == "bsbolt.mean" ~ "BSBolt",
    AlignmentMethod == "bismarkL.mean" ~ "BismarkL",
    AlignmentMethod == "HISAT.mean" ~ "HISAT",
    TRUE ~ NA
  ))


summary <- PercMethylClean %>%
  group_by(AlignmentMethod, SequencingMethod, Batch) %>%
  summarise(
    n = n(),
    mean = mean(Mean, na.rm = TRUE),
    sd = sd(Mean, na.rm = TRUE),
    se = (sd(Mean, na.rm = TRUE))/(sqrt(n())),
    min = min(Mean, na.rm = TRUE),
    max = max(Mean, na.rm = TRUE)
  )
summary
# AlignmentMethod SequencingMethod Batch     n  mean    sd    se   min   max
# BSBolt          RRBS                 1    22  69.2  3.94 0.840  63.6  79.9
# BSBolt          RRBS                 2    12  79.1  5.04 1.45   64.1  83.9
# BWAMeth         RRBS                 1    22  29.4  7.78 1.66   19.8  51.0
# BWAMeth         RRBS                 2    12  51.7  6.00 1.73   38.6  61.4
# Biscuit         RRBS                 1    22  69.1  3.19 0.679  65.1  74.5
# Biscuit         RRBS                 2    12  76.9  4.66 1.34   63.6  82.2
# Bismark         RRBS                 1    22  35.6  5.37 1.15   29.0  46.7
# Bismark         RRBS                 2    12  59.8  4.30 1.24   50.8  67.2
# BismarkL        RRBS                 1    22  37.4  5.57 1.19   30.4  48.4
# BismarkL        RRBS                 2    12  59.6  4.39 1.27   50.4  67.2
# HISAT           RRBS                 1    22  71.0  3.25 0.692  66.9  76.3
# HISAT           RRBS                 2    12  80.5  3.15 0.909  75.6  87.5


## Plot
PercMethyl <- PercMethyl %>% filter(!SequencingMethod == "WGBS")

ggplot(data = PercMethyl, aes(x = bwameth.mean, y = bismark.mean)) +
  labs(x = "BWA meth (mean % methylation)", y = "Bismark (mean % methylation)") +
  theme_cowplot() +
  stat_poly_line() +
  stat_poly_eq(use_label("eq")) +
  stat_poly_eq(label.y = 0.9) +
  geom_point()

ggplot(data = PercMethyl, aes(x = bwameth.mean, y = bismarkL.mean)) +
  labs(x = "BWA meth (mean % methylation)", y = "Bismark Local (mean % methylation)") +
  theme_cowplot() +
  stat_poly_line() +
  stat_poly_eq(use_label("eq")) +
  stat_poly_eq(label.y = 0.9) +
  geom_point()

ggplot(data = PercMethyl, aes(x = bwameth.mean, y = biscuit.mean)) +
  labs(x = "BWA meth (mean % methylation)", y = "Biscuit (mean % methylation)") +
  theme_cowplot() +
  stat_poly_line() +
  xlim("0", "100") +
  ylim("0", "100") +
  stat_poly_eq(use_label("eq")) +
  stat_poly_eq(label.y = 0.9) +
  geom_point()

ggplot(data = PercMethyl, aes(x = bismark.mean, y = biscuit.mean)) +
  labs(x = "Bismark (mean % methylation)", y = "Biscuit (mean % methylation)") +
  theme_cowplot() +
  stat_poly_line() +
  stat_poly_eq(use_label("eq")) +
  stat_poly_eq(label.y = 0.9) +
  xlim("0", "100") +
  ylim("0", "100") +
  geom_point()

ggplot(data = PercMethyl, aes(x = bismarkL.mean, y = biscuit.mean)) +
  labs(x = "Bismark (mean % methylation)", y = "Biscuit Local (mean % methylation)") +
  theme_cowplot() +
  stat_poly_line() +
  stat_poly_eq(use_label("eq")) +
  stat_poly_eq(label.y = 0.9) +
  xlim("0", "100") +
  ylim("0", "100") +
  geom_point()

ggplot(data = PercMethyl, aes(x = bsbolt.mean, y = biscuit.mean)) +
  labs(x = "Bismark (mean % methylation)", y = "Biscuit Local (mean % methylation)") +
  theme_cowplot() +
  stat_poly_line() +
  stat_poly_eq(use_label("eq")) +
  stat_poly_eq(label.y = 0.9) +
  xlim("0", "100") +
  ylim("0", "100") +
  geom_point()

ggplot(data = PercMethyl, aes(x = bismark.mean, y = bismarkL.mean)) +
  labs(x = "Bismark (mean % methylation)", y = "Bismark Local (mean % methylation)") +
  theme_cowplot() +
  stat_poly_line() +
  stat_poly_eq(use_label("eq")) +
  stat_poly_eq(label.y = 0.9) +
  xlim("0", "100") +
  ylim("0", "100") +
  geom_point()

ggplot(data = PercMethyl, aes(x = bismark.mean, y = HISAT.mean)) +
  labs(x = "Bismark (mean % methylation)", y = "HISAT_3N (mean % methylation)") +
  theme_cowplot() +
  stat_poly_line() +
  stat_poly_eq(use_label("eq")) +
  stat_poly_eq(label.y = 0.9) +
  xlim("0", "100") +
  ylim("0", "100") +
  geom_point()

ggplot(data = PercMethyl, aes(x = biscuit.mean, y = HISAT.mean)) +
  labs(x = "Biscuit (mean % methylation)", y = "HISAT_3N (mean % methylation)") +
  theme_cowplot() +
  stat_poly_line() +
  stat_poly_eq(use_label("eq")) +
  stat_poly_eq(label.y = 0.9) +
  xlim("0", "100") +
  ylim("0", "100") +
  geom_point()


# Model -------------------------------------------------------------------


bismark.bwameth.mean <- glm(bismark.mean ~ bwameth.mean, data = PercMethyl)
summary(bismark.bwameth.mean)
#               Estimate Std. Error t value Pr(>|t|)    
# (Intercept)   9.24244    2.10652   4.388 0.000117 ***
# bwameth.mean  0.93516    0.05342  17.507  < 2e-16 ***
# AIC: 194.2
# Calculate R-squared
deviance <- summary(bismark.bwameth.mean)$deviance
null_deviance <- summary(bismark.bwameth.mean)$null.deviance
rsquared <- 1 - (deviance / null_deviance)

# Print the R-squared value
print(rsquared)
# 0.9054638

bismarkL.bwameth.mean <- glm(bismarkL.mean ~ bwameth.mean, data = PercMethyl)
summary(bismarkL.bwameth.mean)
#             Estimate Std. Error t value Pr(>|t|)    
# (Intercept)  13.18464    2.34846   5.614 3.33e-06 ***
# bwameth.mean  0.85886    0.05955  14.422 1.49e-15 ***
# AIC: 201.59
deviance <- summary(bismarkL.bwameth.mean)$deviance
null_deviance <- summary(bismarkL.bwameth.mean)$null.deviance
rsquared <- 1 - (deviance / null_deviance)

# Print the R-squared value
print(rsquared)
# 0.8666661

Biscuit.bwameth.mean <- glm(biscuit.mean ~ bwameth.mean, data = PercMethyl)
summary(Biscuit.bwameth.mean)
#               Estimate Std. Error t value Pr(>|t|)    
# (Intercept)  57.78798    1.11916   51.63  < 2e-16 ***
# bwameth.mean  0.37709    0.02838   13.29 1.43e-14 ***
# AIC: 151.19
# Calculate R-squared
deviance <- summary(Biscuit.bwameth.mean)$deviance
null_deviance <- summary(Biscuit.bwameth.mean)$null.deviance
rsquared <- 1 - (deviance / null_deviance)

# Print the R-squared value
print(rsquared)
# 0.8465655

Biscuit.bismark.mean <- glm(biscuit.mean ~ bismark.mean, data = PercMethyl)
summary(Biscuit.bismark.mean)
#               Estimate Std. Error t value Pr(>|t|)    
# (Intercept)  55.17148    1.42737   38.65  < 2e-16 ***
# bismark.mean  0.37808    0.03111   12.15 1.57e-13 ***
# AIC: 156.25
# Calculate R-squared
deviance <- summary(Biscuit.bismark.mean)$deviance
null_deviance <- summary(Biscuit.bismark.mean)$null.deviance
rsquared <- 1 - (deviance / null_deviance)

# Print the R-squared value
print(rsquared)
# 0.8219413

Biscuit.bismarkL.mean <- glm(biscuit.mean ~ bismarkL.mean, data = PercMethyl)
summary(Biscuit.bismarkL.mean)
# Estimate Std. Error t value Pr(>|t|)    
# (Intercept)    53.9220     1.6545   32.59  < 2e-16 ***
# bismarkL.mean   0.3966     0.0354   11.20 1.31e-12 ***
# AIC: 160.73
# Calculate R-squared
deviance <- summary(Biscuit.bismarkL.mean)$deviance
null_deviance <- summary(Biscuit.bismarkL.mean)$null.deviance
rsquared <- 1 - (deviance / null_deviance)

# Print the R-squared value
print(rsquared)
# 0.7968301

Bismark.bismarkL.mean <- glm(bismarkL.mean ~ bismark.mean, data = PercMethyl)
summary(Bismark.bismarkL.mean)
#                 Estimate Std. Error t value Pr(>|t|)    
# (Intercept)   4.54879    1.44214   3.154  0.00349 ** 
# bismark.mean  0.92175    0.03143  29.328  < 2e-16 ***
# AIC: 156.95
# Calculate R-squared
deviance <- summary(Bismark.bismarkL.mean)$deviance
null_deviance <- summary(Bismark.bismarkL.mean)$null.deviance
rsquared <- 1 - (deviance / null_deviance)

# Print the R-squared value
print(rsquared)
# 0.9641298

Biscuit.bsbolt.mean <- glm(biscuit.mean ~ bsbolt.mean, data = PercMethyl)
summary(Biscuit.bsbolt.mean)
#               Estimate Std. Error t value Pr(>|t|)    
# (Intercept) 14.22742    2.76315   5.149 1.29e-05 ***
# bsbolt.mean  0.79275    0.03786  20.937  < 2e-16 ***
# AIC: 123.54
# Calculate R-squared
deviance <- summary(Biscuit.bsbolt.mean)$deviance
null_deviance <- summary(Biscuit.bsbolt.mean)$null.deviance
rsquared <- 1 - (deviance / null_deviance)

# Print the R-squared value
print(rsquared)
# 0.9319693

HISAT.biscuit.mean <- glm(HISAT.mean ~ biscuit.mean, data = PercMethyl)
summary(HISAT.biscuit.mean)
#               Estimate Std. Error t value Pr(>|t|)    
# (Intercept)   5.49604    5.63999   0.974    0.337    
# biscuit.mean  0.95790    0.07828  12.237 1.31e-13 ***
# AIC: 159.53
deviance <- summary(HISAT.biscuit.mean)$deviance
null_deviance <- summary(HISAT.biscuit.mean)$null.deviance
rsquared <- 1 - (deviance / null_deviance)

# Print the R-squared value
print(rsquared)
# 0.8239297

HISAT.bwameth.mean <- glm(HISAT.mean ~ bwameth.mean, data = PercMethyl)
summary(HISAT.bwameth.mean)
#               Estimate Std. Error t value Pr(>|t|)    
# (Intercept)  59.47115    1.17686   50.53  < 2e-16 ***
# bwameth.mean  0.39820    0.02984   13.34 1.27e-14 ***
# AIC: 154.61
# Calculate R-squared
deviance <- summary(HISAT.bwameth.mean)$deviance
null_deviance <- summary(HISAT.bwameth.mean)$null.deviance
rsquared <- 1 - (deviance / null_deviance)

# Print the R-squared value
print(rsquared)
# 0.8476506

# Residuals ---------------------------------------------------------------


# BWA meth vs Bismark Residuals
meth.Bismark_predicted_values <- fitted(bismark.bwameth.mean)
head(meth.Bismark_predicted_values)

meth.Bismark.residuals <- residuals(bismark.bwameth.mean)
head(meth.Bismark.residuals)
hist(meth.Bismark.residuals)

PercMethyl$meth.Bis.Res <- meth.Bismark.residuals

# BWA meth vs Bismark Local Residuals
meth.BismarkL_predicted_values <- fitted(bismarkL.bwameth.mean)
head(meth.BismarkL_predicted_values)

meth.BismarkL.residuals <- residuals(bismarkL.bwameth.mean)
head(meth.BismarkL.residuals)
hist(meth.BismarkL.residuals)

PercMethyl$meth.BisL.Res <- meth.BismarkL.residuals

# BWA meth vs biscuit Residuals
biscuit.meth_predicted_values <- fitted(Biscuit.bwameth.mean)
head(biscuit.meth_predicted_values)

biscuit.meth.residuals <- residuals(Biscuit.bwameth.mean)
head(biscuit.meth.residuals)
hist(biscuit.meth.residuals)

PercMethyl$biscuit.meth.Res <- biscuit.meth.residuals

# BSBolt vs biscuit Residuals
biscuit.bsbolt_predicted_values <- fitted(Biscuit.bsbolt.mean)
head(biscuit.bsbolt_predicted_values)

biscuit.bsbolt.meth.residuals <- residuals(Biscuit.bsbolt.mean)
head(biscuit.bsbolt.meth.residuals)
hist(biscuit.bsbolt.meth.residuals)

PercMethyl$biscuit.bsbolt.Res <- biscuit.bsbolt.meth.residuals

# Bismark vs Bismark Local Residuals
Bismark.BismarkL_predicted_values <- fitted(Bismark.bismarkL.mean)
head(Bismark.BismarkL_predicted_values)

Bismark.BismarkL.residuals <- residuals(Bismark.bismarkL.mean)
head(Bismark.BismarkL.residuals)
hist(Bismark.BismarkL.residuals)

PercMethyl$Bis.BisL.Res <- Bismark.BismarkL.residuals

# HISAT vs Biscuit Residuals
HISAT.biscuit.mean_predicted_values <- fitted(HISAT.biscuit.mean)
head(HISAT.biscuit.mean_predicted_values)

HISAT.biscuit.residuals <- residuals(HISAT.biscuit.mean)
head(HISAT.biscuit.residuals)
hist(HISAT.biscuit.residuals)

PercMethyl$HI.biscuit.Res <- HISAT.biscuit.residuals


# HISAT vs BWA meth Residuals
HISAT.bwameth.mean_predicted_values <- fitted(HISAT.bwameth.mean)
head(HISAT.bwameth.mean_predicted_values)

HISAT.bwameth.residuals <- residuals(HISAT.bwameth.mean)
head(HISAT.bwameth.residuals)
hist(HISAT.bwameth.residuals)

PercMethyl$HI.bwameth.Res <- HISAT.bwameth.residuals


# Figure 2 ----------------------------------------------------------------

## Figure 2. Plot to see if each read mapper results in similar mean percent methylation per sample. If they agree, there should be a 1:1 relationship between mean percent methylation. Color by batch (p plots) and sequencing effort (q plots) to see if they had an effect on agreement 

PercMethyl$Batch <- as.factor(PercMethyl$Batch)
PercMethylClean$Batch <- as.factor(PercMethylClean$Batch)


p1<-ggplot(data = PercMethyl, aes(x = bwameth.mean, y = bismark.mean)) +
  labs(x = "BWA meth (mean % methylation)", y = "Bismark (mean % methylation)") +
  theme_classic() +
  theme(text = element_text(size = 12), legend.position = "none", plot.margin = margin(t = 30, r = 10, b = 10, l = 10))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), label.x = 0.05, label.y = 0.85) +
  geom_point(aes(color=Batch), size = 3)+  
  scale_color_manual(values =c("#56B1F7","#132B43"))+
  ylim(c(0,100))+
  xlim(c(0,100))+
  annotate("text", x = -Inf, y = Inf, label = "A", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")
p1

q1 <- ggplot(data = PercMethyl, aes(x = bwameth.mean, y = bismark.mean)) +
  labs(x = "BWA meth (mean % methylation)", y = "Bismark\n(mean % methylation)", tag = "A") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.tag = element_text(face = "bold", size = 20))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), label.x = 0.05, label.y = 0.1) +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  # annotate("text", x = -Inf, y = Inf, label = "A", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
q1

q1b <- ggplot(data = PercMethyl, aes(x = bwameth.mean, y = bismarkL.mean)) +
  labs(x = "BWA meth (mean % methylation)", y = "Bismark Local (mean % methylation)") +
  theme_classic() +
  theme(text = element_text(size = 12), legend.position = "none")+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), label.x = 0.05, label.y = 0.1) +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 2) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  annotate("text", x = -Inf, y = Inf, label = "A", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
q1b

p2 <- ggplot(data = PercMethyl, aes(x = bwameth.mean, y = biscuit.mean)) +
  labs(x = "BWA meth (mean % methylation)", y = "Biscuit (mean % methylation)") +
  theme_classic() +
  theme(text = element_text(size = 12), legend.position = "none",plot.margin = margin(t = 20, r = 10, b = 10, l = 10) )+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), label.x = 0.05, label.y = 0.85)+
  geom_point(aes(color=Batch), size = 3)+
  scale_color_manual(values =c("#56B1F7","#132B43"))+
  annotate("text", x = -Inf, y = Inf, label = "B", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
p2

q2 <- ggplot(data = PercMethyl, aes(x = bwameth.mean, y = biscuit.mean)) +
  labs(x = "BWA meth\n(mean % methylation)", y = "Biscuit\n(mean % methylation)", tag = "C") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.tag = element_text(face = "bold", size = 20))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), , label.x = 0.05, label.y = 0.1)+
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  # annotate("text", x = -Inf, y = Inf, label = "C", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
q2

p3 <- ggplot(data = PercMethyl, aes(x = bismark.mean, y = biscuit.mean)) +
  labs(x = "Bismark (mean % methylation)", y = "Biscuit (mean % methylation)") +
  theme_classic() +
  theme(text = element_text(size = 12), legend.text=element_text(size=12), plot.margin = margin(t = 20, r = 10, b = 10, l = 10) )+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), label.x = 0.05, label.y = 0.85) +
  geom_point(aes(color=Batch), size=3)+  
  scale_color_manual(values =c("#56B1F7","#132B43"))+
  annotate("text", x = -Inf, y = Inf, label = "C", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
p3

q3 <- ggplot(data = PercMethyl, aes(x = bismark.mean, y = biscuit.mean)) +
  labs(x = "Bismark (mean % methylation)", y = "Biscuit (mean % methylation)") +
  theme_classic() +
  theme(text = element_text(size = 12), legend.text=element_text(size=12))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), , label.x = 0.05, label.y = 0.1) +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 2) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  annotate("text", x = -Inf, y = Inf, label = "C", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
q3

p3b <- ggplot(data = PercMethyl, aes(x = bismarkL.mean, y = biscuit.mean)) +
  labs(x = "Bismark Local (mean % methylation)", y = "Biscuit (mean % methylation)") +
  theme_classic() +
  theme(text = element_text(size = 12), legend.text=element_text(size=12), plot.margin = margin(t = 20, r = 10, b = 10, l = 10) )+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), label.x = 0.05, label.y = 0.85) +
  geom_point(aes(color=Batch), size=3)+  
  scale_color_manual(values =c("#56B1F7","#132B43"))+
  annotate("text", x = -Inf, y = Inf, label = "C", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
p3b

q3b <- ggplot(data = PercMethyl, aes(x = bismarkL.mean, y = biscuit.mean)) +
  labs(x = "Bismark Local (mean % methylation)", y = "Biscuit (mean % methylation)", tag = "C") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.tag = element_text(face = "bold", size = 20))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), , label.x = 0.05, label.y = 0.1) +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 2) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  # annotate("text", x = -Inf, y = Inf, label = "C", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
q3b

q4 <- ggplot(data = PercMethyl, aes(x = bsbolt.mean, y = biscuit.mean)) +
  labs(x = "BiSulfite Bolt (mean % methylation)", y = "Biscuit\n(mean % methylation)", tag = "D") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.tag = element_text(face = "bold", size = 20))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), , label.x = 0.05, label.y = 0.1) +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  # annotate("text", x = -Inf, y = Inf, label = "D", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
q4

Bis <- ggplot(data = PercMethyl, aes(x = bismark.mean, y = bismarkL.mean)) +
  labs(x = "Bismark (mean % methylation)", y = "Bismark Local\n(mean % methylation)", tag = "B") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.tag = element_text(face = "bold", size = 20))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), , label.x = 0.05, label.y = 0.1) +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha =.7) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  # annotate("text", x = -Inf, y = Inf, label = "B", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
Bis


q5 <- ggplot(data = PercMethyl, aes(x = bwameth.mean, y = HISAT.mean)) +
  labs(x = "BWA meth\n(mean % methylation)", y = "HISAT-3N\n(mean % methylation)", tag = "F") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.tag = element_text(face = "bold", size = 20))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), , label.x = 0.05, label.y = 0.1) +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  # annotate("text", x = -Inf, y = Inf, label = "D", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
q5

p5 <- ggplot(data = PercMethyl, aes(x = bwameth.mean, y = HISAT.mean)) +
  labs(x = "BWA meth (mean % methylation)", y = "HISAT_3N (mean % methylation)", tag = "F") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.tag = element_text(face = "bold", size = 20))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), , label.x = 0.05, label.y = 0.1) +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 2) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  annotate("text", x = -Inf, y = Inf, label = "B", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
p5


q6 <- ggplot(data = PercMethyl, aes(x = HISAT.mean, y = biscuit.mean)) +
  labs(x = "HISAT-3N (mean % methylation)", y = "Biscuit\n(mean % methylation)", tag = "E") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "bottom", plot.tag = element_text(face = "bold", size = 20), legend.text = element_text(size = 14))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), , label.x = 0.05, label.y = 0.1) +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  # annotate("text", x = -Inf, y = Inf, label = "D", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
q6

p6 <- ggplot(data = PercMethyl, aes(x = HISAT.mean, y = biscuit.mean)) +
  labs(x = "HISAT_3N (mean % methylation)", y = "Biscuit (mean % methylation)", tag = "F") +
  theme_classic() +
  theme(text = element_text(size = 12), legend.text=element_text(size=12))+
  stat_poly_line() +
  stat_poly_eq(use_label("eq"), , label.x = 0.05, label.y = 0.1) +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 2) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  # annotate("text", x = -Inf, y = Inf, label = "B", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")+
  ylim(c(0,100))+
  xlim(c(0,100))
p6

q1 + Bis + q2 + q4 + q6 + q5


# Figure 3: Plot residuals against total sequences per sample --------------------


hist(PercMethyl$TotalSequences)
range(PercMethyl$TotalSequences)


BisR <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = Bismark.BismarkL.residuals)) +
  labs(x = "Total Sequences", y = "Bismark vs Bismark Local\nResiduals", tag = "B") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", legend.text=element_text(size=12), plot.margin = margin(t = 20, r = 10, b = 10, l = 10), plot.tag = element_text(face = "bold"))+
  stat_poly_line() +
  geom_point(aes(color=Batch), size = 2)+
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")+
  scale_color_manual(values =c("#56B1F7","#132B43"))
BisR

Bis + BisR

p4 <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = meth.Bismark.residuals)) +
  labs(x = "Total Sequences", y = "BWA meth vs Bismark\nResiduals") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.margin = margin(t = 20, r = 10, b = 10, l = 10) )+
  stat_poly_line() +
  geom_point(aes(color=Batch), size = 2)+
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")+
  scale_color_manual(values =c("#56B1F7","#132B43"))+
  annotate("text", x = -Inf, y = Inf, label = "A", hjust = -0.5, vjust = 1, size = 7, fontface = "bold")
p4

q4 <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = meth.Bismark.residuals)) +
  labs(x = "Total Sequences", y = "BWA meth vs Bismark\nResiduals", tag = "A") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.tag = element_text(face= "bold"))+
  stat_poly_line() +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")
  # annotate("text", x = -Inf, y = Inf, label = "A", hjust = -0.5, vjust = 1, size = 7, fontface = "bold")
q4

p5 <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = biscuit.Bismark.residuals)) +
  labs(x = "Total Sequences", y = "Bismark vs Biscuit\nResiduals") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.margin = margin(t = 20, r = 10, b = 10, l = 10) )+
  stat_poly_line() +
  geom_point(aes(color = Batch), size=2)+
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")+
  scale_color_manual(values =c("#56B1F7","#132B43"))+
  annotate("text", x = -Inf, y = Inf, label = "D", hjust = -0.5, vjust = 1, size = 7, fontface = "bold")+
  ylim(-3, 3.5)
p5

q5 <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = biscuit.Bismark.residuals)) +
  labs(x = "Total Sequences", y = "Bismark vs Biscuit\nResiduals") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position="none")+
  stat_poly_line() +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")+
  annotate("text", x = -Inf, y = Inf, label = "E", hjust = -0.5, vjust = 1, size = 7, fontface = "bold")+
  ylim(-3, 3.5)
q5

p6 <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = biscuit.meth.residuals)) +
  labs(x = "Total Sequences", y = "BWA meth vs Biscuit\nResiduals") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.margin = margin(t = 20, r = 10, b = 10, l = 10) )+
  stat_poly_line() +
  geom_point(aes(color = Batch), size=2)+
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")+
  scale_color_manual(values =c("#56B1F7","#132B43"))+
  annotate("text", x = -Inf, y = Inf, label = "F", hjust = -0.5, vjust = 1, size = 7, fontface = "bold")+
  ylim(c(-2.5, 3.5))
p6

q6 <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = biscuit.meth.residuals)) +
  labs(x = "Total Sequences", y = "BWA meth vs Biscuit\nResiduals", tag = "C") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", plot.tag = element_text(face = "bold"))+
  stat_poly_line() +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")
  # annotate("text", x = -Inf, y = Inf, label = "C", hjust = -0.5, vjust = 1, size = 7, fontface = "bold")+
  # ylim(c(-2.5, 3.5))
q6

BisR <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = Bismark.BismarkL.residuals)) +
  labs(x = "Total Sequences", y = "Bismark vs Bismark Local\nResiduals", tag = "B") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", legend.text=element_text(size=12), plot.tag = element_text(face = "bold"), plot.margin = margin(t = 20, r = 10, b = 10, l = 10))+
  stat_poly_line() +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")+
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))
  # annotate("text", x = -Inf, y = Inf, label = "B", hjust = -1.5, vjust = 1, size = 7, fontface = "bold")
BisR

BiscBSBR <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = biscuit.bsbolt.meth.residuals)) +
  labs(x = "Total Sequences", y = "BiSulfite Bolt vs Biscuit\nResiduals", tag = "D") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", legend.text=element_text(size=16), plot.tag = element_text(face = "bold"), plot.margin = margin(t = 20, r = 10, b = 10, l = 10) )+
  stat_poly_line() +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")+
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))
  # annotate("text", x = -Inf, y = Inf, label = "D", hjust = -0.5, vjust = 1, size = 7, fontface = "bold")
BiscBSBR


HISATBisc <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = HISAT.biscuit.residuals)) +
  labs(x = "Total Sequences", y = "HISAT-3N vs Biscuit \nResiduals", tag = "E") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "bottom", legend.text=element_text(size=16), plot.tag = element_text(face = "bold"), plot.margin = margin(t = 20, r = 10, b = 10, l = 10) )+
  stat_poly_line() +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")+
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))
# annotate("text", x = -Inf, y = Inf, label = "E", hjust = -0.5, vjust = 1, size = 7, fontface = "bold")
HISATBisc

HISATBWA <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = HISAT.bwameth.residuals)) +
  labs(x = "Total Sequences", y = "HISAT-3N vs BWA meth\nResiduals", tag = "F") +
  theme_classic(base_size = 16) +
  theme(text = element_text(size = 16), legend.position = "none", legend.text=element_text(size=16), plot.tag = element_text(face = "bold"), plot.margin = margin(t = 20, r = 10, b = 10, l = 10) )+
  stat_poly_line() +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")+
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))
  # annotate("text", x = -Inf, y = Inf, label = "E", hjust = -0.5, vjust = 1, size = 7, fontface = "bold")
HISATBWA


HISATbisc <- ggplot(data = PercMethyl, aes(x = TotalSequences, y = HISAT.biscuit.residuals)) +
  labs(x = "Total Sequences", y = "HISAT_3N vs Biscuit Residuals", tag = "D") +
  theme_classic(base_size = 18) +
  theme(text = element_text(size = 18), legend.position="none", plot.margin = margin(t = 20, r = 10, b = 10, l = 10))+
  stat_poly_line() +
  geom_point(aes(colour = cut(TotalSequences, c(-Inf,10000000,20000000,Inf))),
             size = 1.5, alpha = .7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black")+
  scale_color_manual(name = "Total Sequences",
                     values = c(
                       "(-Inf,1e+07]" = "#56B1F7",
                       "(1e+07,2e+07]" = "#3670A0",
                       "(2e+07, Inf]" = "#132B43"),
                     labels = c("<10M","10M – 20M",">20M"))+
  # annotate("text", x = -Inf, y = Inf, label = "D", hjust = -0.5, vjust = 1, size = 7, fontface = "bold")
HISATbisc

q4 + BisR + q6 + BiscBSBR + HISATBisc + HISATBWA

p1 + p2 + p3 + plot_layout(ncol = 3)
p1 + p2 + p3 + p4 + p5 + p6 + plot_layout(ncol = 3, nrow = 2)

q1 + q2 + q3 + plot_layout(ncol = 3)
q1 + q2 + q3 + q4 + q5 + q6 + Bis + BisR + plot_layout(ncol = 3)



# Model residuals as exponential decay ------------------------------------

## Bismark vs BWA meth residuals

MethBisExp <- glm(abs(meth.Bis.Res)~TotalSequences, data = PercMethyl, family = Gamma(link="log"))
summary(MethBisExp)
#                  Estimate Std. Error t value Pr(>|t|)    
# (Intercept)     1.545e+00  2.210e-01   6.989 6.41e-08 ***
# TotalSequences -3.028e-08  9.891e-09  -3.061  0.00444 ** 
# 
# Null deviance: 23.561  on 33  degrees of freedom
# Residual deviance: 19.636  on 32  degrees of freedom
# AIC: 135.6

simulationOutput <- simulateResiduals(fittedModel = MethBisExp)
plot(simulationOutput)

testDispersion(simulationOutput)

MethBisLinear <- glm(abs(meth.Bis.Res)~TotalSequences, data = PercMethyl)
summary(MethBisLinear)
# AIC: 163.14


# Bismark vs Bismark Local residuals

BisBisLExp <- glm(abs(Bis.BisL.Res)~TotalSequences, data = PercMethyl, family = Gamma(link="log"))
summary(BisBisLExp)
#                 Estimate Std. Error t value Pr(>|t|)  
# (Intercept)     7.172e-01  4.958e-01   1.447   0.1577  
# TotalSequences -5.618e-08  2.219e-08  -2.532   0.0164 *
# 
# Null deviance: 76.761  on 33  degrees of freedom
# Residual deviance: 61.097  on 32  degrees of freedom
# AIC: 51.163

simulationOutput <- simulateResiduals(fittedModel = BisBisLExp)
plot(simulationOutput)

testDispersion(simulationOutput)

BisBisLLinear <- glm(abs(Bis.BisL.Res)~TotalSequences, data = PercMethyl)
summary(BisBisLLinear)
# AIC: 148.51


# BWA meth vs Biscuit residuals

MethBiscExp <- glm(abs(biscuit.meth.Res)~TotalSequences, data = PercMethyl, family = Gamma(link="log"))
summary(MethBiscExp)
#                   Estimate Std. Error t value Pr(>|t|)  
# (Intercept)     5.989e-01  3.444e-01   1.739   0.0916 .
# TotalSequences -1.806e-08  1.541e-08  -1.172   0.2499  
# 
# Null deviance: 30.863  on 33  degrees of freedom
# Residual deviance: 29.297  on 32  degrees of freedom
# AIC: 91.642

simulationOutput <- simulateResiduals(fittedModel = MethBiscExp)
plot(simulationOutput)

testDispersion(simulationOutput)

MethBiscLinear <- glm(abs(biscuit.meth.Res)~TotalSequences, data = PercMethyl)
summary(MethBiscLinear)
# AIC: 131.06


# BSBolt vs Biscuit residuals

BSBBiscExp <- glm(abs(biscuit.bsbolt.Res)~TotalSequences, data = PercMethyl, family = Gamma(link="log"))
summary(BSBBiscExp)
#                 Estimate Std. Error t value Pr(>|t|)   
# (Intercept)     5.643e-01  2.470e-01   2.284  0.02913 * 
# TotalSequences -3.450e-08  1.105e-08  -3.121  0.00381 **
# 
# Null deviance: 30.324  on 33  degrees of freedom
# Residual deviance: 25.804  on 32  degrees of freedom
# AIC: 67.899

simulationOutput <- simulateResiduals(fittedModel = BSBBiscExp)
plot(simulationOutput)

testDispersion(simulationOutput)

BSBBiscLinear <- glm(abs(biscuit.bsbolt.Res)~TotalSequences, data = PercMethyl)
summary(BSBBiscLinear)
# AIC: 93.301


# HISAT vs Biscuit residuals

HIBiscExp <- glm(abs(HI.biscuit.Res)~TotalSequences, data = PercMethyl, family = Gamma(link="log"))
summary(HIBiscExp)
#                   Estimate Std. Error t value Pr(>|t|)
# (Intercept)    -3.563e-01  4.525e-01  -0.787    0.437
# TotalSequences  2.331e-08  2.025e-08   1.151    0.258
# 
# (Dispersion parameter for Gamma family taken to be 2.491267)
# 
# Null deviance: 46.475  on 33  degrees of freedom
# Residual deviance: 44.023  on 32  degrees of freedom
# AIC: 78.438

simulationOutput <- simulateResiduals(fittedModel = HIBiscExp)
plot(simulationOutput)

testDispersion(simulationOutput)

BSBBiscLinear <- glm(abs(HI.biscuit.Res)~TotalSequences, data = PercMethyl)
summary(BSBBiscLinear)
# AIC: 150.18

# HISAT vs BWA meth residuals

HIbwamethExp <- glm(abs(HI.bwameth.Res)~TotalSequences, data = PercMethyl, family = Gamma(link="log"))
summary(HIbwamethExp)
#                Estimate Std. Error t value Pr(>|t|)
# (Intercept)    2.277e-01  2.796e-01   0.814    0.421
# TotalSequences 9.253e-09  1.251e-08   0.740    0.465
# 
# (Dispersion parameter for Gamma family taken to be 0.9513869)
# 
# Null deviance: 34.205  on 33  degrees of freedom
# Residual deviance: 33.611  on 32  degrees of freedom
# AIC: 100.69

simulationOutput <- simulateResiduals(fittedModel = HIbwamethExp)
plot(simulationOutput)

testDispersion(simulationOutput)

HIbwamethLinear <- glm(abs(HI.bwameth.Res)~TotalSequences, data = PercMethyl)
summary(HIbwamethLinear)
# AIC: 131.51
