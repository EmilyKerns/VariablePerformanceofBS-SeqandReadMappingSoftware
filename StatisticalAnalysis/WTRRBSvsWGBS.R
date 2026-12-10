### Assess overlapping CpG sites between sequencing methods within WT


# Load libraries ----------------------------------------------------------


{
library(methylKit)
library(ggvenn)
library(ggplot2)
library(patchwork)
library(genomation)
library(GenomicRanges)
library(GenomicFeatures)
library(GenomicAlignments)
library(GenomicPlot)
}

setwd("/home/ekerns/MethylMethods/MethylDackel/Stickle/NoSNPFilters")



# Import and format data --------------------------------------------------

{
# import samples
WGBSfile.list=list("WGBS_CG_22_WT_002_CpG.methylKit", "WGBS_CG_22_WT_004_CpG.methylKit", "CG_22_WT_002_CpG.methylKit", "CG_22_WT_004_CpG.methylKit")

WGBSvsRRBS=methRead(WGBSfile.list,
                    sample.id=list("WGBS_CG_WT_002", "WGBS_CG_WT_004", "RRBS_CG_WT_002", "RRBS_CG_WT_004"),
                    pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                    assembly="StickleGeneAnnotations",
                    treatment=c(1,1,2,2),
                    context="CpG",
                    mincov = 8
)

WGBSvsRRBS=filterByCoverage(WGBSvsRRBS,lo.count=8,lo.perc=NULL,
                                hi.count=NULL,hi.perc=99.9)
}

{
# Separate each sample into individual methylRaw objects - contains info about mehtylation and chr location
WGBS_CG_WT_002=WGBSvsRRBS[[1]]
WGBS_CG_WT_004=WGBSvsRRBS[[2]]
RRBS_CG_WT_002=WGBSvsRRBS[[3]]
RRBS_CG_WT_004=WGBSvsRRBS[[4]]

WGBS_CG_WT_002$WGBS_PercMeth <- ((WGBS_CG_WT_002$numCs/WGBS_CG_WT_002$coverage)*100)
WGBS_CG_WT_004$WGBS_PercMeth <- ((WGBS_CG_WT_004$numCs/WGBS_CG_WT_004$coverage)*100)
RRBS_CG_WT_002$RRBS_PercMeth <- ((RRBS_CG_WT_002$numCs/RRBS_CG_WT_002$coverage)*100)
RRBS_CG_WT_004$RRBS_PercMeth <- ((RRBS_CG_WT_004$numCs/RRBS_CG_WT_004$coverage)*100)

WGBS_CG_WT_002 <- getData(WGBS_CG_WT_002)
WGBS_CG_WT_004 <- getData(WGBS_CG_WT_004)
RRBS_CG_WT_002 <- getData(RRBS_CG_WT_002)
RRBS_CG_WT_004 <- getData(RRBS_CG_WT_004)


## Overlapping CpG sites on biological replicates with RRBS and WGBS -------


WTWGBS_merged <- merge(WGBS_CG_WT_002, WGBS_CG_WT_004, by = "chr")
nrow(WTWGBS_merged)
# 4,097,233 CpG sites

WTRRBS_merged <- merge(RRBS_CG_WT_002, RRBS_CG_WT_004, by = "chr")
nrow(WTRRBS_merged)
# 61,887 CpG sites

WTWGBS_merged$MeanMeth <- rowMeans(WTWGBS_merged[, c("WGBS_PercMeth.x", "WGBS_PercMeth.y")], na.rm = TRUE)

WTRRBS_merged$MeanMeth <- rowMeans(WTRRBS_merged[, c("RRBS_PercMeth.x", "RRBS_PercMeth.y")], na.rm = TRUE)


## Overlapping CpG sites with RRBS and WGBS on technical replicates --------

WT_002_merged <- merge(WGBS_CG_WT_002, RRBS_CG_WT_002, by = "chr")
hist(WT_002_merged$WGBS_PercMeth)
hist(WT_002_merged$RRBS_PercMeth)


WT_004_merged <- merge(WGBS_CG_WT_004, RRBS_CG_WT_004, by = "chr")
hist(WT_004_merged$WGBS_PercMeth)
hist(WT_004_merged$RRBS_PercMeth)

}

WT_002_merged$Diff <- WT_002_merged$WGBS_PercMeth - WT_002_merged$RRBS_PercMeth
WT_004_merged$Diff <- WT_004_merged$WGBS_PercMeth - WT_004_merged$RRBS_PercMeth

WT_002_merged$SampleID <- "WT_02"
WT_004_merged$SampleID <- "WT_04"

AllWT <- rbind(WT_002_merged, WT_004_merged)

ggplot(AllWT, aes(x=coverage.x, y=Diff)) +
  geom_point()+
  theme_classic()+
  labs(x = "WGBS Depth", y = "Difference in Percent Methylation per Base")

ggplot(AllWT, aes(x=coverage.y, y=Diff)) +
  geom_point() +
  theme_classic()+
  labs(x = "RRBS Depth", y = "Difference in Percent Methylation per Base")

ggplot(data = AllWT, aes(x = Diff, color = SampleID)) +
  geom_density(alpha = 0.4) +  
  theme_classic() +
  theme(legend.position = "none") +
  labs(x = "Difference in Percent Methylation per Base", y = "Frequency")

proportion <- mean(All$Diff <= 12.5 & All$Diff >= -12.5)
proportion
#0.7683849
proportion2 <- mean(All$Diff > 12.5)
proportion2 #0.1085587
proportion3 <- mean(All$Diff < -12.5)
proportion3 #0.1230564

test <- glm(RRBS_PercMeth ~ WGBS_PercMeth, data = All)
summary(test)
#               Estimate Std. Error t value Pr(>|t|)    
# (Intercept)   2.9630328  0.0338369   87.57   <2e-16 ***
# WGBS_PercMeth 0.9004898  0.0008697 1035.41   <2e-16 ***
# 
# 
# Null deviance: 466579951  on 388959  degrees of freedom
# Residual deviance: 124212656  on 388958  degrees of freedom
# AIC: 3346677


n <- nrow(All)
p <- length(coef(test))
r_squared <- 1 - test$deviance / test$null.deviance
adjusted_r_squared <- 1 - (n - 1) / (n - p) * (1 - r_squared)
print(adjusted_r_squared) # 0.7337799

test2 <- glm(Diff ~ coverage.x, data = All)
summary(test2)
#               Estimate Std. Error t value Pr(>|t|)    
# (Intercept) -0.493025   0.076917   -6.41 1.46e-10 ***
# coverage.x  -0.036853   0.006387   -5.77 7.95e-09 ***
# 
# 
# Null deviance: 128393560  on 388959  degrees of freedom
# Residual deviance: 128382572  on 388958  degrees of freedom
# AIC: 3359520

n <- nrow(All)
p <- length(coef(test2))
r_squared <- 1 - test2$deviance / test2$null.deviance
adjusted_r_squared <- 1 - (n - 1) / (n - p) * (1 - r_squared)
print(adjusted_r_squared) # 8.300787e-05

test3 <- glm(Diff ~ coverage.y, data = All)
summary(test3)
#               Estimate Std. Error t value Pr(>|t|)    
# (Intercept)  0.331202   0.062986   5.258 1.45e-07 ***
# coverage.y  -0.110482   0.004997 -22.111  < 2e-16 ***
# 
# 
# Null deviance: 128393560  on 388959  degrees of freedom
# Residual deviance: 128232384  on 388958  degrees of freedom
# AIC: 3359065

n <- nrow(All)
p <- length(coef(test3))
r_squared <- 1 - test3$deviance / test3$null.deviance
adjusted_r_squared <- 1 - (n - 1) / (n - p) * (1 - r_squared)
print(adjusted_r_squared) #0.0002630829


fill_colors <- c("WK_02" = "skyblue", "WK_03"= "darkblue", "WT_02"= "purple", "WT_04" = "darkgrey")

A <- ggplot(data = All, aes(x = Diff, color = SampleID)) +
  geom_density(alpha = 0.1, linewidth = .5) +  
  theme_classic() +
  scale_color_manual(name = "Sample ID", 
                    values = fill_colors,
                    labels = c("WK_02", 
                               "WK_03",
                               "WT_02",
                               "WT_04"))+
  theme(legend.position = "none", text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black")) +
  annotate("text", x = -Inf, y = Inf, label = "A", hjust = -.5, vjust = 1, size = 5, fontface = "bold")+
  labs(x = "Difference in Percent\nMethylation per Base", y = "Density")
A

B <- ggplot(All, aes(x=coverage.x, y=Diff, color = SampleID)) +
  geom_point(alpha = .3, size = .5)+
  theme_classic() +
  scale_color_manual(name = "Sample ID", 
                     values = fill_colors,
                     labels = c("WK_02", 
                                "WK_03",
                                "WT_02",
                                "WT_04"))+
  theme(legend.position = "none", text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  annotate("text", x = -Inf, y = Inf, label = "B", hjust = -.5, vjust = 1, size = 5, fontface = "bold")+
  labs(x = "WGBS Depth", y = "Difference in Percent\nMethylation per Base")
B

C <- ggplot(All, aes(x=coverage.y, y=Diff, color = SampleID)) +
  geom_point(alpha = .3, size = .5)+
  theme_classic() +
  scale_color_manual(name = "Sample ID", 
                     values = fill_colors,
                     labels = c("WK_02", 
                                "WK_03",
                                "WT_02",
                                "WT_04"))+
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), legend.text = element_text(size=12), legend.title = element_text(face = "bold", size = 12))+
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 4))) +
  annotate("text", x = -Inf, y = Inf, label = "C", hjust = -.5, vjust = 1, size = 5, fontface = "bold")+
  labs(x = "RRBS Depth", y = "Difference in Percent\nMethylation per Base")
C

A + B + C

# Percent Methylation histograms ------------------------------------------


## Overlapping sites -------------------------------------------------------

### Biological replicates ---------------------------------------------------


WT_WGBS <- ggplot(WTWGBS_merged)+
  geom_histogram(aes(x = MeanMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  ylab("")+
  xlab("") +
  annotate("text", x = -Inf, y = Inf, label = "F", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WT_WGBS


WT_RRBS <- ggplot(WTRRBS_merged)+
  geom_histogram(aes(x = MeanMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.title = element_text(size = 16, face = "bold", colour = "black", hjust = .5))+
  ylab("")+
  labs(x = "") +
  annotate("text", x = -Inf, y = Inf, label = "C", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WT_RRBS


### Technical Replicates ---------------------------------------------


WT2_WGBS <- ggplot(WT_002_merged)+
  geom_histogram(aes(x = WGBS_PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  ylab("Frequency")+
  xlab("") +
  annotate("text", x = -Inf, y = Inf, label = "D", hjust = -.5, vjust = .5, size = 5, fontface = "bold")+
  coord_cartesian(clip = "off")
WT2_WGBS


WT2_RRBS <- ggplot(WT_002_merged)+
  geom_histogram(aes(x = RRBS_PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.title = element_text(size = 16, face = "bold", colour = "black", hjust = .5), plot.title.position = "plot")+
  ylab("Frequency")+
  labs(x = "") +
  annotate("text", x = -Inf, y = Inf, label = "A", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WT2_RRBS

WT2_RRBS +  WT_RRBS + WT2_WGBS  + WT_WGBS +  plot_layout(ncol = 2)


## Unique CpG Sites --------------------------------------------------------

{
colnames(RRBS_CG_WT_002)[8] <- "PercMeth"
colnames(WGBS_CG_WT_002)[8] <- "PercMeth"
WT2RRBS_Diff <- dplyr::setdiff(RRBS_CG_WT_002,WGBS_CG_WT_002)
nrow(WT2RRBS_Diff)
# 142,734 CpG sites  unique to RRBS

WT2WGBS_Diff <- dplyr::setdiff(WGBS_CG_WT_002,RRBS_CG_WT_002)
nrow(WT2WGBS_Diff)
# 9,214,389 CpG sites Unique to WGBS

colnames(RRBS_CG_WT_004)[8] <- "PercMeth"
colnames(WGBS_CG_WT_004)[8] <- "PercMeth"
WT4RRBS_Diff <- dplyr::setdiff(RRBS_CG_WT_004,WGBS_CG_WT_004)
nrow(WT4RRBS_Diff)
# 241,835 CpG sites  unique to RRBS

WT4WGBS_Diff <- dplyr::setdiff(WGBS_CG_WT_004,RRBS_CG_WT_004)
nrow(WT4WGBS_Diff)
# 8,538,139 CpG sites Unique to WGBS
}

RRBS <- ggplot(WT2RRBS_Diff)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.title = element_text(size = 16, face = "bold", colour = "black", hjust = .5))+
  ylab("")+
  labs(x = "") +
  annotate("text", x = -Inf, y = Inf, label = "B", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
RRBS

WGBS <- ggplot(WT2WGBS_Diff)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  ylab("")+
  labs(x = "Percent Methylation per Base") +
  annotate("text", x = -Inf, y = Inf, label = "E", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WGBS

WT2_RRBS +  RRBS + WT_RRBS +   WT2_WGBS  + WGBS +WT_WGBS +  plot_layout(ncol = 3)

RRBS4 <- ggplot(WT4RRBS_Diff)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.title = element_text(size = 16, face = "bold", colour = "black", hjust = .5))+
  ylab("")+
  labs(x = "") +
  annotate("text", x = -Inf, y = Inf, label = "B", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
RRBS4


WGBS4 <- ggplot(WT4WGBS_Diff)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  ylab("")+
  labs(x = "Percent Methylation per Base") +
  annotate("text", x = -Inf, y = Inf, label = "D", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WGBS4

WT4_WGBS <- ggplot(WT_004_merged)+
  geom_histogram(aes(x = WGBS_PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  ylab("Frequency")+
  xlab("Percent Methylation per Base") +
  annotate("text", x = -Inf, y = Inf, label = "C", hjust = -.5, vjust = .5, size = 5, fontface = "bold")+
  coord_cartesian(clip = "off")
WT4_WGBS

WT4_RRBS <- ggplot(WT_004_merged)+
  geom_histogram(aes(x = RRBS_PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  ylab("Frequency")+
  xlab("") +
  annotate("text", x = -Inf, y = Inf, label = "A", hjust = -.5, vjust = .5, size = 5, fontface = "bold")+
  coord_cartesian(clip = "off")
WT4_RRBS

WT4_RRBS + RRBS4 + WT4_WGBS + WGBS4 + plot_layout(ncol = 2)

# CpG Annotations -------------------------------------------------------------


## Format data -------------------------------------------------------------

{
colnames(WT_002_merged)[2] <- "start"
colnames(WT_002_merged)[3] <- "end"
WT_002_merged$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WT_002_merged$chr)
head(WT_002_merged)
WT_002_merged$start <- as.numeric(WT_002_merged$start)
WT_002_merged$end <- as.numeric(WT_002_merged$end)


WT2RRBS_Diff$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WT2RRBS_Diff$chr)
head(WT2RRBS_Diff)
WT2RRBS_Diff$start <- as.numeric(WT2RRBS_Diff$start)
WT2RRBS_Diff$end <- as.numeric(WT2RRBS_Diff$end)

WT2WGBS_Diff$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WT2WGBS_Diff$chr)
head(WT2WGBS_Diff)
WT2WGBS_Diff$start <- as.numeric(WT2WGBS_Diff$start)
WT2WGBS_Diff$end <- as.numeric(WT2WGBS_Diff$end)

colnames(WT_004_merged)[2] <- "start"
colnames(WT_004_merged)[3] <- "end"
WT_004_merged$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WT_004_merged$chr)
head(WT_004_merged)
WT_004_merged$start <- as.numeric(WT_004_merged$start)
WT_004_merged$end <- as.numeric(WT_004_merged$end)
sum(is.na(WT_004_merged))


WT4RRBS_Diff$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WT4RRBS_Diff$chr)
head(WT4RRBS_Diff)
WT4RRBS_Diff$start <- as.numeric(WT4RRBS_Diff$start)
WT4RRBS_Diff$end <- as.numeric(WT4RRBS_Diff$end)
sum(is.na(WT4RRBS_Diff))


WT4WGBS_Diff$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WT4WGBS_Diff$chr)
head(WT4WGBS_Diff)
WT4WGBS_Diff$start <- as.numeric(WT4WGBS_Diff$start)
WT4WGBS_Diff$end <- as.numeric(WT4WGBS_Diff$end)
sum(is.na(WT4WGBS_Diff))
}

## Convert Methylation DFs to GRanges objects ----------------------------------------------
{
# convert to a GRanges object
WT_002_merged_GR <- GRanges(
  seqnames = WT_002_merged$chr,
  ranges = IRanges(start = WT_002_merged$start, end = WT_002_merged$end),
  strand = "*"
)
head(WT_002_merged_GR)
seqlevels(WT_002_merged_GR)
class(WT_002_merged_GR)

WT2RRBS_Diff_GR <- GRanges(
  seqnames = WT2RRBS_Diff$chr,
  ranges = IRanges(start = WT2RRBS_Diff$start, end = WT2RRBS_Diff$end),
  strand = "*"
)
head(WT2RRBS_Diff_GR)
seqlevels(WT2RRBS_Diff_GR)
class(WT2RRBS_Diff_GR)

WT2WGBS_Diff_GR <- GRanges(
  seqnames = WT2WGBS_Diff$chr,
  ranges = IRanges(start = WT2WGBS_Diff$start, end = WT2WGBS_Diff$end),
  strand = "*"
)
head(WT2WGBS_Diff_GR)
seqlevels(WT2WGBS_Diff_GR)
class(WT2WGBS_Diff_GR)

# convert to a GRanges object
WT_004_merged_GR <- GRanges(
  seqnames = WT_004_merged$chr,
  ranges = IRanges(start = WT_004_merged$start, end = WT_004_merged$end),
  strand = "*"
)
head(WT_004_merged_GR)
seqlevels(WT_004_merged_GR)
class(WT_004_merged_GR)

WT4RRBS_Diff_GR <- GRanges(
  seqnames = WT4RRBS_Diff$chr,
  ranges = IRanges(start = WT4RRBS_Diff$start, end = WT4RRBS_Diff$end),
  strand = "*"
)
head(WT4RRBS_Diff_GR)
seqlevels(WT4RRBS_Diff_GR)
class(WT4RRBS_Diff_GR)

WT4WGBS_Diff_GR <- GRanges(
  seqnames = WT4WGBS_Diff$chr,
  ranges = IRanges(start = WT4WGBS_Diff$start, end = WT4WGBS_Diff$end),
  strand = "*"
)
head(WT4WGBS_Diff_GR)
seqlevels(WT4WGBS_Diff_GR)
class(WT4WGBS_Diff_GR)
}

## CpG Islands -------------------------------------------------------------


# Import CpG Islands based on reference genome
CpGI_anot <- readFeatureFlank("/home/ekerns/GCF_016920845.1_GAculeatus_UGA_version5_CGI.bed", feature.flank.name = c("CpGi", "shores"), flank=2000)
head(CpGI_anot)

# RRBS and WGBS merged sites
WT_002_merged_CpGI <- annotateWithFeatureFlank(as(WT_002_merged_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WT_002_merged_CpGI
# summary of target set annotation with feature annotation:
# Rows in target set: 51485
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 46.30  19.39  34.31 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 8.77   4.52 

Merged <- plotTargetAnnotation(WT_002_merged_CpGI, main = "RRBS & WGBS Merged")


# RRBS only sites
WT2RRBS_Diff_CpGI <- annotateWithFeatureFlank(as(WT2RRBS_Diff_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WT2RRBS_Diff_CpGI
# summary of target set annotation with feature annotation:
# Rows in target set: 142734
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 50.92  18.76  30.32 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 20.97  10.21 

RRBS <- plotTargetAnnotation(WT2RRBS_Diff_CpGI, main = "Unique to RRBS")

# WGBS only sites
WT2WGBS_Diff_CpGI <- annotateWithFeatureFlank(as(WT2WGBS_Diff_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WT2WGBS_Diff_CpGI
# summary of target set annotation with feature annotation:
# Rows in target set: 9214389
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 11.13  26.78  62.09 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 85.39  92.12 

WGBS <- plotTargetAnnotation(WT2WGBS_Diff_CpGI, main = "Unique to WGBS")


# RRBS and WGBS merged sites
WT_004_merged_CpGI <- annotateWithFeatureFlank(as(WT_004_merged_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WT_004_merged_CpGI
# summary of target set annotation with feature annotation:
# Rows in target set: 91811
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 49.35  19.13  31.52 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 11.29   6.04 

plotTargetAnnotation(WT_002_merged_CpGI, main = "RRBS & WGBS Merged")

# RRBS only sites
WT4RRBS_Diff_CpGI <- annotateWithFeatureFlank(as(WT4RRBS_Diff_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WT4RRBS_Diff_CpGI
# summary of target set annotation with feature annotation:
# Rows in target set: 241835
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 52.67  18.19  29.13 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 22.09  12.17  

plotTargetAnnotation(WT4RRBS_Diff_CpGI, main = "Unique to RRBS")

# WGBS only sites
WT4WGBS_Diff_CpGI <- annotateWithFeatureFlank(as(WT4WGBS_Diff_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WT4WGBS_Diff_CpGI
#summary of target set annotation with feature annotation:
# Rows in target set: 8538139
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 11.19  26.49  62.32 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 84.22  91.89 

plotTargetAnnotation(WT4WGBS_Diff_CpGI, main = "Unique to WGBS")

## Genome annotations ----------------------------------


### Change seq levels -------------------------------------------------------

{
### Load the genome annotation data; i.e the coordinates of promoters, TSS, intron and exons
refseq_anot <- readTranscriptFeatures("/home/ekerns/GCF_016920845.1_GAculeatus_UGA_version5_genomic.bed",remove.unusual=FALSE)
head(refseq_anot)
seqlevels(refseq_anot)

# remove unmapped chromosomes
refseq_anot_filtered <- GRangesList(
  lapply(refseq_anot, function(gr) {
    # Get seqnames as character vector for this GRanges
    seqs <- as.character(seqnames(gr))
    # Filter out "NW"
    gr[!grepl("^NW", seqs)]
  })
)
seqlevels(refseq_anot_filtered)

# Drop empty elements
refseq_anot_filtered <- refseq_anot_filtered[elementNROWS(refseq_anot_filtered) > 0]

# Drop unused seqlevels in each GRanges
refseq_anot_filtered <- endoapply(refseq_anot_filtered, function(gr) {
  GenomeInfoDb::keepSeqlevels(gr, unique(seqnames(gr)), pruning.mode = "coarse")
})
seqlevels(refseq_anot_filtered)

seqlevels(WT_002_merged_GR)
seqlevels(WT2RRBS_Diff_GR)
seqlevels(WT2WGBS_Diff_GR)


seqlevels(WT_002_merged_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
seqlevels(WT_002_merged_GR)

seqlevels(WT2RRBS_Diff_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
seqlevels(WT2RRBS_Diff_GR)

seqlevels(WT2WGBS_Diff_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
seqlevels(WT2WGBS_Diff_GR)

seqlevels(WT_004_merged_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
seqlevels(WT_004_merged_GR)

seqlevels(WT4RRBS_Diff_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
seqlevels(WT4RRBS_Diff_GR)

seqlevels(WT4WGBS_Diff_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
seqlevels(WT4WGBS_Diff_GR)
}


### Annotate WGBS and RRBS  -------------------------------------------------


WT_002_merged.anot <- annotateWithGeneParts(target = as(WT_002_merged_GR,"GRanges"),
                                       feature = refseq_anot_filtered, strand = TRUE)
WT_002_merged.anot
# Summary of target set annotation with genic parts
# Rows in target set: 49846
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 54.97      47.56      37.12      13.81 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 54.97      12.72      18.50      13.81 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
  # 20.33     1.58     2.21 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0     246     758    6333    4861  222029 

WT2RRBS_Diff.anot <- annotateWithGeneParts(target = as(WT2RRBS_Diff_GR,"GRanges"),
                                         feature = refseq_anot_filtered, strand = TRUE)
WT2RRBS_Diff.anot
# Summary of target set annotation with genic parts
# Rows in target set: 137931
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 43.14      46.33      35.78      16.71 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 43.14      17.85      22.30      16.71 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 30.41     3.58     4.46 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0     353    1685    8250    8440  270704 

WT2WGBS_Diff.anot <- annotateWithGeneParts(target = as(WT2WGBS_Diff_GR,"GRanges"),
                                        feature = refseq_anot_filtered, strand = TRUE)
WT2WGBS_Diff.anot
#Summary of target set annotation with genic parts
# Rows in target set: 9056677
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 17.22      21.00      50.68      26.37 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 17.22      14.14      42.27      26.37 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 95.28    68.53    76.59 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0    1811    5860   13867   16280  282378  

WT_004_merged.anot <- annotateWithGeneParts(target = as(WT_004_merged_GR,"GRanges"),
                                            feature = refseq_anot_filtered, strand = TRUE)
WT_004_merged.anot
# Summary of target set annotation with genic parts
# Rows in target set: 89036
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 64.38      50.76      36.58      11.14 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 64.38       9.97      14.51      11.14 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 29.82     2.08     2.85 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0     195     537    4528    2312  271913 

WT4RRBS_Diff.anot <- annotateWithGeneParts(target = as(WT4RRBS_Diff_GR,"GRanges"),
                                           feature = refseq_anot_filtered, strand = TRUE)
WT4RRBS_Diff.anot
#Summary of target set annotation with genic parts
# Rows in target set: 234552
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 55.13      49.10      35.41      13.76 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 55.13      13.07      18.04      13.76 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 40.64     4.05     5.29 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0     240     759    6122    4930  271961 

WT4WGBS_Diff.anot <- annotateWithGeneParts(target = as(WT4WGBS_Diff_GR,"GRanges"),
                                           feature = refseq_anot_filtered, strand = TRUE)
WT4WGBS_Diff.anot
# Summary of target set annotation with genic parts
# Rows in target set: 8382806
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 17.55      21.04      50.56      26.41 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 17.55      14.04      42.00      26.41 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 95.26    66.12    75.18 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0    1772    5803   13875   16208  282377 

# Extract distance to closest TSS merged sites
WT2dist_tss <- getAssociationWithTSS(WT_002_merged.anot)
head(WT2dist_tss)

hist(WT2dist_tss$dist.to.feature)
plotTargetAnnotation(WT_002_merged.anot, main = "RRBS & WGBS Merged Sites")

WT4dist_tss <- getAssociationWithTSS(WT_004_merged.anot)
head(WT4dist_tss)

hist(WT4dist_tss$dist.to.feature)
plotTargetAnnotation(WT_004_merged.anot, main = "RRBS & WGBS Merged Sites")

# Extract distance to nearest TSS RRBS only sites
WT2dist_tss2 <- getAssociationWithTSS(WT2RRBS_Diff.anot)
head(WT2dist_tss2)

hist(WT2dist_tss2$dist.to.feature)
plotTargetAnnotation(WT2RRBS_Diff.anot, main = "Unique to RRBS")

WT4dist_tss2 <- getAssociationWithTSS(WT4RRBS_Diff.anot)
head(WT4dist_tss2)

hist(WT4dist_tss2$dist.to.feature)
plotTargetAnnotation(WT4RRBS_Diff.anot, main = "Unique to RRBS")

# Extract distance to nearest TSS WGBS only sites
WT2dist_tss3 <- getAssociationWithTSS(WT2WGBS_Diff.anot)
head(WT2dist_tss3)

hist(WT2dist_tss3$dist.to.feature)
plotTargetAnnotation(WT2WGBS_Diff.anot, main = "Unique to WGBS")

WT4dist_tss3 <- getAssociationWithTSS(WT4WGBS_Diff.anot)
head(WT4dist_tss3)

hist(WT4dist_tss3$dist.to.feature)
plotTargetAnnotation(WT4WGBS_Diff.anot, main = "Unique to WGBS")

# merge sites covered by both, RRBS, and WGBS, respectively
WT_Both_dist_tss <- rbind(WT2dist_tss, WT4dist_tss)
WT_Both_dist_tss$Method <- "Both"
WT_Both_dist_tss$Population <- "Watson"
head(WT_Both_dist_tss)

WT_RRBS_dist_tss <- rbind(WT2dist_tss2, WT4dist_tss2)
WT_RRBS_dist_tss$Method <- "RRBS"
WT_RRBS_dist_tss$Population <- "Watson"

WT_WGBS_dist_tss <- rbind(WT2dist_tss3, WT4dist_tss3)
WT_WGBS_dist_tss$Method <- "WGBS"
WT_WGBS_dist_tss$Population <- "Watson"
head(WT_WGBS_dist_tss)

WT_all_dist_tss <- rbind(WT_Both_dist_tss, WT_RRBS_dist_tss)
WT_all_dist_tss <- rbind(WT_all_dist_tss, WT_WGBS_dist_tss)

# write.csv(WT_all_dist_tss, "/home/ekerns/MethylMethods/Figures//WT_dist_tss.csv")

