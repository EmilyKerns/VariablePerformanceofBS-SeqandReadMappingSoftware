#### Test for differrences in mapping efficiency and number of mapped reads between Bismark, BWA meth, BWA mem, and Bisulfite Bolt


# import data

library(readxl)
library(tidyverse)
library(ggplot2)
library(car)
library(FSA)
library(ggstatsplot)
library(ggpubr)
library(dplyr)
library(patchwork)


# Create Figure 1 ---------------------------------------------------------

setwd("/home/ekerns/MethylMethods")

MappingEfficiency <- read_excel("QCStats_1.xlsx", sheet = "BamtoolsStats")

MappingEfficiency <- filter(MappingEfficiency, !AlignmentMethod == "bwa mem")

MappingEfficiency$PercentFailedQC[is.na(MappingEfficiency$PercentFailedQC)] <- 0

MappingEfficiency$PercMappedErr <- MappingEfficiency$PercentMapped - MappingEfficiency$PercentFailedQC

MappingEfficiency$AlignmentMethod <- factor(MappingEfficiency$AlignmentMethod, levels = c("Bismark","BismarkLocal","BisulfiteBolt", "Biscuit", "BWA meth", "HISAT_3N"))


# Ensure we're only including samples mapped with all 5 methods

filtered_ME <- MappingEfficiency %>%
  filter(!is.na(AlignmentMethod) & !is.na(PercentMapped)) %>%
  group_by(Organism, SampleID) %>%
  filter(n_distinct(AlignmentMethod) == 6) %>%
  ungroup()

filtered_ME %>%
  filter(Organism == "Stickleback") %>%
  group_by(AlignmentMethod) %>%
  dplyr::summarise(
    count = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE)
  )
# AlignmentMethod count  mean      sd
# Bismark            34 0.544 0.0435 
# BismarkLocal       34 0.651 0.0547 
# BisulfiteBolt      34 0.798 0.0438 
# Biscuit            34 0.980 0.00415
# BWA meth           34 0.853 0.0323 
# HISAT_3N           34 0.934 0.0113 

filtered_ME %>%
  filter(Organism == "Cichlid") %>%
  group_by(AlignmentMethod) %>%
  dplyr::summarise(
    count = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE)
  )
# AlignmentMethod count  mean       sd
# Bismark            33 0.842 0.0156  
# BismarkLocal       33 0.853 0.0156  
# BisulfiteBolt      33 0.883 0.0134  
# Biscuit            33 0.995 0.00104 
# BWA meth           33 0.987 0.00564 
# HISAT_3N           33 0.990 0.000911


filtered_ME %>%
  filter(Organism == "Great Tit") %>%
  group_by(AlignmentMethod) %>%
  dplyr::summarise(
    count = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE)
  )
# AlignmentMethod count  mean     sd
# Bismark            39 0.502 0.0347
# BismarkLocal       39 0.798 0.0179
# BisulfiteBolt      39 0.929 0.0289
# Biscuit            39 0.673 0.101 
# BWA meth           39 0.618 0.0702
# HISAT_3N           39 0.584 0.0498

filtered_ME %>%
  filter(Organism == "Sea Urchin") %>%
  group_by(AlignmentMethod) %>%
  dplyr::summarise(
    count = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE)
  )
# AlignmentMethod count  mean      sd
# Bismark            12 0.374 0.00619
# BismarkLocal       12 0.654 0.00252
# BisulfiteBolt      12 0.837 0.00308
# Biscuit            12 0.977 0.00361
# BWA meth           12 0.931 0.00490
# HISAT_3N           12 0.842 0.00326

RRBS <- ggplot(filtered_ME) +
  aes(x = AlignmentMethod, y = PercMappedErr, color = Organism) +
  geom_boxplot(size = .5)+
  scale_color_manual(values=c('#88CCEE','#44AA99', '#117733','#332288'))+
  ylab("Mapping Efficiency")+
  xlab("Alignment Method")+
  ylim(c(.3,1))+
  geom_jitter(aes(color = Organism, shape = Layout), position = position_jitterdodge(jitter.width = 0.4, dodge.width = .75), size = 1.5, alpha = 0.2) +
  theme_classic()+
  theme(legend.position = "right", legend.spacing = unit(.25, 'cm'), text = element_text(size = 14), axis.text.x = element_text(angle = 45, hjust = 1, size = 16), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=16, face="bold", colour = "black")) +
  annotate("text", x = -Inf, y = Inf, label = "A", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")
RRBS


WGBSMappingEfficiency <- read_excel("QCStats_1.xlsx", sheet = "WBGSBamtoolsStats")

WGBSMappingEfficiency <- filter(WGBSMappingEfficiency, !AlignmentMethod == "bwa mem")

WGBSMappingEfficiency$PercentFailedQC[is.na(WGBSMappingEfficiency$PercentFailedQC)] <- 0

WGBSMappingEfficiency$PercMappedErr <- WGBSMappingEfficiency$PercentMapped - WGBSMappingEfficiency$PercentFailedQC

WGBSMappingEfficiency$AlignmentMethod <- factor(WGBSMappingEfficiency$AlignmentMethod, levels = c("Bismark","BismarkLocal","BisulfiteBolt","Biscuit", "bwa meth", "HISAT_3N"))

# Ensure we're only including samples mapped with all 5 methods

filtered_WGBS <- WGBSMappingEfficiency %>%
  filter(!is.na(AlignmentMethod) & !is.na(PercentMapped)) %>%
  group_by(Organism, SampleID) %>%
  filter(n_distinct(AlignmentMethod) == 6) %>%
  ungroup()

filtered_WGBS %>%
  filter(Organism == "Stickleback") %>%
  group_by(AlignmentMethod) %>%
  dplyr::summarise(
    count = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE)
  )
# AlignmentMethod count  mean      sd
# Bismark             4 0.387 0.0124 
# BismarkLocal        4 0.888 0.0153 
# BisulfiteBolt       4 0.941 0.00117
# Biscuit             4 0.991 0.00125
# bwa meth            4 0.941 0.00463
# HISAT_3N            4 0.807 0.00598

filtered_WGBS %>%
  filter(Organism == "Cichlid") %>%
  group_by(AlignmentMethod) %>%
  dplyr::summarise(
    count = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE)
  )
# AlignmentMethod count  mean       sd
# Bismark             6 0.520 0.0135  
# BismarkLocal        6 0.767 0.00816 
# BisulfiteBolt       6 0.880 0.00489 
# Biscuit             6 0.997 0.000609
# bwa meth            6 0.826 0.0105  
# HISAT_3N            6 0.804 0.0122 

filtered_WGBS %>%
  filter(Organism == "Coral") %>%
  group_by(AlignmentMethod) %>%
  dplyr::summarise(
    count = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE)
  )
# AlignmentMethod count  mean      sd
# Bismark            30 0.210 0.00693
# BismarkLocal       30 0.639 0.0185 
# BisulfiteBolt      30 0.939 0.00615
# Biscuit            30 0.964 0.0175 
# bwa meth           30 0.597 0.0275 
# HISAT_3N           30 0.564 0.0137 

filtered_WGBS %>%
  filter(Organism == "StickInsect") %>%
  group_by(AlignmentMethod) %>%
  dplyr::summarise(
    count = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE)
  )
# AlignmentMethod count  mean      sd
# Bismark             7 0.411 0.0260 
# BismarkLocal        7 0.762 0.0229 
# BisulfiteBolt       7 0.934 0.00778
# Biscuit             7 0.980 0.0124 
# bwa meth            7 0.862 0.0284 
# HISAT_3N            7 0.700 0.0260 

WGBS <- ggplot(WGBSMappingEfficiency) +
  aes(x = AlignmentMethod, y = PercMappedErr, color = Organism) +
  geom_boxplot()+
  scale_color_manual(values=c('#88CCEE','#0AAB3F','#37F375','#332288'))+
  scale_x_discrete(labels = c("Bismark", "BismarkLocal", "BisulfiteBolt", "Biscuit", "BWA meth", "HISAT_3N")) +
  xlab("Alignment Method") +
  ylab("Mapping Efficiency")+
  ylim(c(.15,1))+
  geom_jitter(aes(color = Organism), position = position_jitterdodge(jitter.width = 0.6, dodge.width = 0.75), size = 1, alpha = 0.2) +
  theme_classic()+
  theme(legend.position = "right", legend.spacing = unit(.25, 'cm'), text = element_text(size = 14), axis.text.x = element_text(angle = 45, hjust = 1, size = 16), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=16, face="bold", colour = "black")) +
  annotate("text", x = -Inf, y = Inf, label = "B", hjust = -0.5, vjust = 1, size = 6, fontface = "bold")
WGBS

RRBS + WGBS


pdf(file = "/home/ekerns/MethylMethods/Figures/Figure1.pdf",
    width =6, 
    height = 9)

RRBS + WGBS + plot_layout(ncol = 1)

dev.off()

