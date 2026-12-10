### Assess overlapping CpG sites between sequencing methods

# load packages
{
library(methylKit)
library(ggvenn)
library(genomation)
library(GenomicRanges)
library(GenomicFeatures)
library(GenomicAlignments)
library(GenomicPlot)
library(ggplot2)
library(viridis)
library(tidyr)
library(dplyr)
library(ggridges)
library(readxl)
}

# Import and format data -------------------------------------------------------



#### Min Depth 8x

setwd("/home/ekerns/MethylMethods/MethylDackel/Stickle/NoSNPFilters")
{
# import samples
WGBSfile.list=list("WGBS_CG_22_WK_002_CpG.methylKit", "WGBS_CG_22_WK_003_CpG.methylKit", "CG_22_WK_002_CpG.methylKit", "CG_22_WK_003_CpG.methylKit")

WGBSvsRRBS=methRead(WGBSfile.list,
                    sample.id=list("WGBS_CG_WK_002", "WGBS_CG_WK_003", "RRBS_CG_WK_002", "RRBS_CG_WK_003"),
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
WGBS_CG_WK_002=WGBSvsRRBS[[1]]
WGBS_CG_WK_003=WGBSvsRRBS[[2]]
RRBS_CG_WK_002=WGBSvsRRBS[[3]]
RRBS_CG_WK_003=WGBSvsRRBS[[4]]

WGBS_CG_WK_002$WGBS_PercMeth <- ((WGBS_CG_WK_002$numCs/WGBS_CG_WK_002$coverage)*100)
WGBS_CG_WK_003$WGBS_PercMeth <- ((WGBS_CG_WK_003$numCs/WGBS_CG_WK_003$coverage)*100)
RRBS_CG_WK_002$RRBS_PercMeth <- ((RRBS_CG_WK_002$numCs/RRBS_CG_WK_002$coverage)*100)
RRBS_CG_WK_003$RRBS_PercMeth <- ((RRBS_CG_WK_003$numCs/RRBS_CG_WK_003$coverage)*100)

WGBS_CG_WK_002 <- getData(WGBS_CG_WK_002)
WGBS_CG_WK_003 <- getData(WGBS_CG_WK_003)
RRBS_CG_WK_002 <- getData(RRBS_CG_WK_002)
RRBS_CG_WK_003 <- getData(RRBS_CG_WK_003)


## Overlapping CpG sites on biological replicates with RRBS and WGBS -------


WKWGBS_merged <- merge(WGBS_CG_WK_002, WGBS_CG_WK_003, by = "chr")
nrow(WKWGBS_merged)
# 4,661,508 CpG sites

WKRRBS_merged <- merge(RRBS_CG_WK_002, RRBS_CG_WK_003, by = "chr")
nrow(WKRRBS_merged)
# 145,728 CpG sites

WKWGBS_merged$MeanMeth <- rowMeans(WKWGBS_merged[, c("WGBS_PercMeth.x", "WGBS_PercMeth.y")], na.rm = TRUE)

WKRRBS_merged$MeanMeth <- rowMeans(WKRRBS_merged[, c("RRBS_PercMeth.x", "RRBS_PercMeth.y")], na.rm = TRUE)


## Overlapping CpG sites with RRBS and WGBS on technical replicates --------

WK_002_merged <- merge(WGBS_CG_WK_002, RRBS_CG_WK_002, by = "chr")
hist(WK_002_merged$WGBS_PercMeth)
hist(WK_002_merged$RRBS_PercMeth)
nrow(WK_002_merged) # 145,368


WK_003_merged <- merge(WGBS_CG_WK_003, RRBS_CG_WK_003, by = "chr")
hist(WK_003_merged$WGBS_PercMeth)
hist(WK_003_merged$RRBS_PercMeth)
nrow(WK_003_merged) # 100,296

}
  

WK_002_merged$Diff <- WK_002_merged$WGBS_PercMeth - WK_002_merged$RRBS_PercMeth
WK_003_merged$Diff <- WK_003_merged$WGBS_PercMeth - WK_003_merged$RRBS_PercMeth

WK_002_merged$SampleID <- "WK_02"
WK_003_merged$SampleID <- "WK_03"

AllWK <- rbind(WK_002_merged, WK_003_merged)

All <- rbind(AllWK, AllWT)

ggplot(AllWK, aes(x=coverage.x, y=Diff)) +
  geom_point()+
  theme_classic()+
  labs(x = "WGBS Depth", y = "Difference in Percent Methylation per Base")

ggplot(AllWK, aes(x=coverage.y, y=Diff)) +
  geom_point() +
  theme_classic()+
  labs(x = "RRBS Depth", y = "Difference in Percent Methylation per Base")

ggplot(data = AllWK, aes(x = Diff, color = SampleID)) +
  geom_density(alpha = 0.4) +  
  theme_classic() +
  theme(legend.position = "none") +
  labs(x = "Difference in Percent Methylation per Base", y = "Frequency")

  
# Percent Methylation histograms ------------------------------------------
  
  
## Overlapping sites -------------------------------------------------------
  
### Biological replicates ---------------------------------------------------
  
  
WK_WGBS <- ggplot(WKWGBS_merged)+
    geom_histogram(aes(x = MeanMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
    #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
    #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
    theme_classic() +
    theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
    ylab("Frequency")+
    xlab("") +
    annotate("text", x = -Inf, y = Inf, label = "A", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WK_WGBS
  
  
WK_RRBS <- ggplot(WKRRBS_merged)+
    geom_histogram(aes(x = MeanMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
    #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
    #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
    theme_classic() +
    theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
    ylab("Frequency")+
    labs(x = "Percent Methylation per Base") +
    annotate("text", x = -Inf, y = Inf, label = "B", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WK_RRBS

WK_WGBS + WK_RRBS + plot_layout(ncol = 1)
  
### Technical Replicates ---------------------------------------------
  
  
WK2_WGBS <- ggplot(WGBS_CG_WK_002)+
    geom_histogram(aes(x = WGBS_PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
    theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  ylab("Frequency")+
  xlab("Percent Methylation per Base") +
  annotate("text", x = -Inf, y = Inf, label = "A", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WK2_WGBS
  
  
WK2_RRBS <- ggplot(RRBS_CG_WK_002)+
    geom_histogram(aes(x = RRBS_PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
    theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  ylab("Frequency")+
  labs(x = "Percent Methylation per Base") +
  annotate("text", x = -Inf, y = Inf, label = "B", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WK2_RRBS

WK3_WGBS <- ggplot(WGBS_CG_WK_003)+
  geom_histogram(aes(x = WGBS_PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  ylab("Frequency")+
  xlab("") +
  annotate("text", x = -Inf, y = Inf, label = "A", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WK3_WGBS


WK3_RRBS <- ggplot(RRBS_CG_WK_003)+
  geom_histogram(aes(x = RRBS_PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
  ylab("Frequency")+
  labs(x = "Percent Methylation per Base") +
  annotate("text", x = -Inf, y = Inf, label = "B", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WK3_RRBS
  
WK2_WGBS + WK2_RRBS + WK3_WGBS + WK3_RRBS + plot_layout(ncol = 2)
  
WK2_WGBS + WK2_RRBS


## Unique CpG Sites --------------------------------------------------------
  
{
  colnames(RRBS_CG_WK_002)[8] <- "PercMeth"
  colnames(WGBS_CG_WK_002)[8] <- "PercMeth"
  WK2RRBS_Diff <- dplyr::setdiff(RRBS_CG_WK_002,WGBS_CG_WK_002)
  nrow(WK2RRBS_Diff)
    # 318,929 CpG sites  unique to RRBS
    
  WK2WGBS_Diff <- dplyr::setdiff(WGBS_CG_WK_002,RRBS_CG_WK_002)
  nrow(WK2WGBS_Diff)
    # 9,917,287 CpG sites Unique to WGBS
    
  colnames(RRBS_CG_WK_003)[8] <- "PercMeth"
  colnames(WGBS_CG_WK_003)[8] <- "PercMeth"
  WK3RRBS_Diff <- dplyr::setdiff(RRBS_CG_WK_003,WGBS_CG_WK_003)
  nrow(WK3RRBS_Diff)
  # 251,248 CpGs Unique to RRBS
  
  WK3WGBS_Diff <- dplyr::setdiff(WGBS_CG_WK_003,RRBS_CG_WK_003)
  nrow(WK3WGBS_Diff) 
  # 9,530,413 CpGs Unique to WGBS
  }
  
RRBS <- ggplot(WK2RRBS_Diff)+
    geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
    theme_classic() +
    theme(text = element_text(size = 14), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.title = element_text(size = 16, face = "bold", colour = "black", hjust = .5))+
    ylab("")+
    labs(x = "") +
    annotate("text", x = -Inf, y = Inf, label = "B", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
RRBS
  
WGBS <- ggplot(WK2WGBS_Diff)+
    geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
    theme_classic() +
    theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
    ylab("")+
    labs(x = "Percent Methylation per Base") +
    annotate("text", x = -Inf, y = Inf, label = "E", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WGBS
  
WK2_RRBS +  RRBS + WK_RRBS +   WK2_WGBS  + WGBS +WK_WGBS +  plot_layout(ncol = 3)
  
RRBS4 <- ggplot(WK3RRBS_Diff)+
    geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
    theme_classic() +
    theme(text = element_text(size = 14), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.title = element_text(size = 16, face = "bold", colour = "black", hjust = .5))+
    ylab("")+
    labs(x = "") +
    annotate("text", x = -Inf, y = Inf, label = "B", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
RRBS4
  
  
WGBS4 <- ggplot(WK3WGBS_Diff)+
    geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
    theme_classic() +
    theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
    ylab("")+
    labs(x = "Percent Methylation per Base") +
    annotate("text", x = -Inf, y = Inf, label = "D", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
WGBS4
  
WK3_WGBS <- ggplot(WK_003_merged)+
    geom_histogram(aes(x = WGBS_PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
    theme_classic() +
    theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
    ylab("Frequency")+
    xlab("Percent Methylation per Base") +
    annotate("text", x = -Inf, y = Inf, label = "C", hjust = -.5, vjust = .5, size = 5, fontface = "bold")+
    coord_cartesian(clip = "off")
WK3_WGBS
  
WK3_RRBS <- ggplot(WK_003_merged)+
    geom_histogram(aes(x = RRBS_PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
    theme_classic() +
    theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"))+
    ylab("Frequency")+
    xlab("") +
    annotate("text", x = -Inf, y = Inf, label = "A", hjust = -.5, vjust = .5, size = 5, fontface = "bold")+
    coord_cartesian(clip = "off")
WK3_RRBS
  
WK3_RRBS + RRBS4 + WK3_WGBS + WGBS4 + plot_layout(ncol = 2)
  
# CpG Annotations -------------------------------------------------------------
  
  
## Format data -------------------------------------------------------------
  
  {
    colnames(WK_002_merged)[2] <- "start"
    colnames(WK_002_merged)[3] <- "end"
    WK_002_merged$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WK_002_merged$chr)
    head(WK_002_merged)
    WK_002_merged$start <- as.numeric(WK_002_merged$start)
    WK_002_merged$end <- as.numeric(WK_002_merged$end)
    

    WK2RRBS_Diff$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WK2RRBS_Diff$chr)
    head(WK2RRBS_Diff)
    WK2RRBS_Diff$start <- as.numeric(WK2RRBS_Diff$start)
    WK2RRBS_Diff$end <- as.numeric(WK2RRBS_Diff$end)
    
    
    WK2WGBS_Diff$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WK2WGBS_Diff$chr)
    head(WK2WGBS_Diff)
    WK2WGBS_Diff$start <- as.numeric(WK2WGBS_Diff$start)
    WK2WGBS_Diff$end <- as.numeric(WK2WGBS_Diff$end)
    
    colnames(WK_003_merged)[2] <- "start"
    colnames(WK_003_merged)[3] <- "end"
    WK_003_merged$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WK_003_merged$chr)
    head(WK_003_merged)
    WK_003_merged$start <- as.numeric(WK_003_merged$start)
    WK_003_merged$end <- as.numeric(WK_003_merged$end)
    sum(is.na(WK_003_merged))
    
    
    WK3RRBS_Diff$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WK3RRBS_Diff$chr)
    head(WK3RRBS_Diff)
    WK3RRBS_Diff$start <- as.numeric(WK3RRBS_Diff$start)
    WK3RRBS_Diff$end <- as.numeric(WK3RRBS_Diff$end)
    sum(is.na(WK3RRBS_Diff))
    
   
    WK3WGBS_Diff$chr <- sub("^([^.]+\\.[^.]+)\\..*", "\\1", WK3WGBS_Diff$chr)
    head(WK3WGBS_Diff)
    WK3WGBS_Diff$start <- as.numeric(WK3WGBS_Diff$start)
    WK3WGBS_Diff$end <- as.numeric(WK3WGBS_Diff$end)
    sum(is.na(WK3WGBS_Diff))
  }
  
## Convert Methylation DFs to GRanges objects ----------------------------------------------
  {
    # convert to a GRanges object
    WK_002_merged_GR <- GRanges(
      seqnames = WK_002_merged$chr,
      ranges = IRanges(start = WK_002_merged$start, end = WK_002_merged$end),
      strand = "*"
    )
    head(WK_002_merged_GR)
    seqlevels(WK_002_merged_GR)
    class(WK_002_merged_GR)
    
    WK2RRBS_Diff_GR <- GRanges(
      seqnames = WK2RRBS_Diff$chr,
      ranges = IRanges(start = WK2RRBS_Diff$start, end = WK2RRBS_Diff$end),
      strand = "*"
    )
    head(WK2RRBS_Diff_GR)
    seqlevels(WK2RRBS_Diff_GR)
    class(WK2RRBS_Diff_GR)
    
    WK2WGBS_Diff_GR <- GRanges(
      seqnames = WK2WGBS_Diff$chr,
      ranges = IRanges(start = WK2WGBS_Diff$start, end = WK2WGBS_Diff$end),
      strand = "*"
    )
    head(WK2WGBS_Diff_GR)
    seqlevels(WK2WGBS_Diff_GR)
    class(WK2WGBS_Diff_GR)
    
    # convert to a GRanges object
    WK_003_merged_GR <- GRanges(
      seqnames = WK_003_merged$chr,
      ranges = IRanges(start = WK_003_merged$start, end = WK_003_merged$end),
      strand = "*"
    )
    head(WK_003_merged_GR)
    seqlevels(WK_003_merged_GR)
    class(WK_003_merged_GR)
    
    WK3RRBS_Diff_GR <- GRanges(
      seqnames = WK3RRBS_Diff$chr,
      ranges = IRanges(start = WK3RRBS_Diff$start, end = WK3RRBS_Diff$end),
      strand = "*"
    )
    head(WK3RRBS_Diff_GR)
    seqlevels(WK3RRBS_Diff_GR)
    class(WK3RRBS_Diff_GR)
    
    WK3WGBS_Diff_GR <- GRanges(
      seqnames = WK3WGBS_Diff$chr,
      ranges = IRanges(start = WK3WGBS_Diff$start, end = WK3WGBS_Diff$end),
      strand = "*"
    )
    head(WK3WGBS_Diff_GR)
    seqlevels(WK3WGBS_Diff_GR)
    class(WK3WGBS_Diff_GR)
  }
  
## CpG Islands -------------------------------------------------------------
  
  
# Import CpG Islands based on reference genome
CpGI_anot <- readFeatureFlank("/home/ekerns/GCF_016920845.1_GAculeatus_UGA_version5_CGI.bed", feature.flank.name = c("CpGi", "shores"), flank=2000)
head(CpGI_anot)
  
# Extract just the CpG islands
cpgi <- CpGI_anot@listData[["CpGi"]]
cpgi_bases <- sum(IRanges::width(GenomicRanges::reduce(cpgi)))

genome_size <- 	446.6e6

proportion_cpgi <- cpgi_bases / genome_size

proportion_cpgi #0.08541775

# RRBS and WGBS merged sites
WK_002_merged_CpGI <- annotateWithFeatureFlank(as(WK_002_merged_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WK_002_merged_CpGI
# summary of target set annotation with feature annotation:
# Rows in target set: 145368
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 48.92  18.98  32.10 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 14.67   8.74 
  
plotTargetAnnotation(WK_002_merged_CpGI, main = "RRBS & WGBS Merged")
  
  
# RRBS only sites
WK2RRBS_Diff_CpGI <- annotateWithFeatureFlank(as(WK2RRBS_Diff_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WK2RRBS_Diff_CpGI
# summary of target set annotation with feature annotation:
# Rows in target set: 318929
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 51.17  18.94  29.89 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 26.21  15.43 
  
plotTargetAnnotation(WK2RRBS_Diff_CpGI, main = "Unique to RRBS")
  
# WGBS only sites
WK2WGBS_Diff_CpGI <- annotateWithFeatureFlank(as(WK2WGBS_Diff_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WK2WGBS_Diff_CpGI
# summary of target set annotation with feature annotation:
# Rows in target set: 9917287
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 11.76  26.62  61.61 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 86.07  92.98 
  
plotTargetAnnotation(WK2WGBS_Diff_CpGI, main = "Unique to WGBS")
  
  
# RRBS and WGBS merged sites
WK_003_merged_CpGI <- annotateWithFeatureFlank(as(WK_003_merged_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WK_003_merged_CpGI
#summary of target set annotation with feature annotation:
# Rows in target set: 100296
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 52.09  18.41  29.50 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 12.19   6.19 
  
plotTargetAnnotation(WK_002_merged_CpGI, main = "RRBS & WGBS Merged")
  
# RRBS only sites
WK3RRBS_Diff_CpGI <- annotateWithFeatureFlank(as(WK3RRBS_Diff_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WK3RRBS_Diff_CpGI
# summary of target set annotation with feature annotation:
# Rows in target set: 251248
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 57.17  17.13  25.69 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 22.63  11.69 
  
plotTargetAnnotation(WK3RRBS_Diff_CpGI, main = "Unique to RRBS")
  
# WGBS only sites
WK3WGBS_Diff_CpGI <- annotateWithFeatureFlank(as(WK3WGBS_Diff_GR,"GRanges"), feature = CpGI_anot$CpGi, flank = CpGI_anot$shores, feature.name = "CpGi", flank.name = "shores")
WK3WGBS_Diff_CpGI
# summary of target set annotation with feature annotation:
# Rows in target set: 9530413
# ----------------------------
#   percentage of target elements overlapping with features:
#   CpGi shores  other 
# 11.36  26.83  61.80 
# 
# percentage of feature elements overlapping with target:
#   CpGi shores 
# 86.33  92.40 
  
plotTargetAnnotation(WK3WGBS_Diff_CpGI, main = "Unique to WGBS")
  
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
    
    seqlevels(WK_002_merged_GR)
    seqlevels(WK2RRBS_Diff_GR)
    seqlevels(WK2WGBS_Diff_GR)
    
    seqlevels(WK_002_merged_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
    seqlevels(WK_002_merged_GR)
    
    seqlevels(WK2RRBS_Diff_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
    seqlevels(WK2RRBS_Diff_GR)
    
    seqlevels(WK2WGBS_Diff_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
    seqlevels(WK2WGBS_Diff_GR)
    
    seqlevels(WK_003_merged_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
    seqlevels(WK_003_merged_GR)
    
    seqlevels(WK3RRBS_Diff_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
    seqlevels(WK3RRBS_Diff_GR)
    
    seqlevels(WK3WGBS_Diff_GR, pruning.mode="coarse") <- seqlevels(refseq_anot_filtered)
    seqlevels(WK3WGBS_Diff_GR)
  }
  
  
### Annotate WGBS and RRBS  -------------------------------------------------
  
  
WK_002_merged.anot <- annotateWithGeneParts(target = as(WK_002_merged_GR,"GRanges"), feature = refseq_anot_filtered, strand = TRUE)
WK_002_merged.anot
#Summary of target set annotation with genic parts
# Rows in target set: 141563
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 62.02      49.87      36.82      12.04 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 62.02      10.61      15.34      12.04 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 35.39     2.91     4.05 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0     207     585    5148    3085  280727 

  
WK2RRBS_Diff.anot <- annotateWithGeneParts(target = as(WK2RRBS_Diff_GR,"GRanges"), feature = refseq_anot_filtered, strand = TRUE)
WK2RRBS_Diff.anot
#Summary of target set annotation with genic parts
# Rows in target set: 309932
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 51.57      47.18      36.24      15.14 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 51.57      13.80      19.48      15.14 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 43.78     4.95     6.44 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0     264     908    6876    6175  281702 
  
WK2WGBS_Diff.anot <- annotateWithGeneParts(target = as(WK2WGBS_Diff_GR,"GRanges"), feature = refseq_anot_filtered, strand = TRUE)
WK2WGBS_Diff.anot
# Summary of target set annotation with genic parts
# Rows in target set: 9741430
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 17.45      21.44      50.31      26.33 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 17.45      14.34      41.88      26.33 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 96.68    71.01    77.89 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0    1783    5840   13898   16227  282513 


  
WK_003_merged.anot <- annotateWithGeneParts(target = as(WK_003_merged_GR,"GRanges"), feature = refseq_anot_filtered, strand = TRUE)
WK_003_merged.anot
# Summary of target set annotation with genic parts
# Rows in target set: 97715
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 66.14      52.42      35.64      10.38 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 66.14      10.01      13.47      10.38 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 31.11     2.21     2.84 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0     183     512    4160    1997  270634 
  
WK3RRBS_Diff.anot <- annotateWithGeneParts(target = as(WK3RRBS_Diff_GR,"GRanges"), feature = refseq_anot_filtered, strand = TRUE)
WK3RRBS_Diff.anot
# Summary of target set annotation with genic parts
# Rows in target set: 243841
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 58.27      51.97      33.78      12.59 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 58.27      13.01      16.13      12.59 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 40.57     4.00     5.03 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0     226     669    5423    3986  281702 

  
WK3WGBS_Diff.anot <- annotateWithGeneParts(target = as(WK3WGBS_Diff_GR,"GRanges"), feature = refseq_anot_filtered, strand = TRUE)
WK3WGBS_Diff.anot
# Summary of target set annotation with genic parts
# Rows in target set: 9362016
# -----------------------
#   percentage of target features overlapping with annotation:
#   promoter       exon     intron intergenic 
# 16.81      21.06      50.63      26.42 
# 
# percentage of target features overlapping with annotation:
#   (with promoter > exon > intron precedence):
#   promoter       exon     intron intergenic 
# 16.81      14.34      42.42      26.42 
# 
# percentage of annotation boundaries with feature overlap:
#   promoter     exon   intron 
# 95.45    69.82    77.50 
# 
# summary of distances to the nearest TSS:
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0    1870    5959   13954   16384  282513 
  
# Extract distance to closest TSS merged sites
dist_tss_WK2 <- getAssociationWithTSS(WK_002_merged.anot)
head(dist_tss_WK2)
  
hist(dist_tss_WK2$dist.to.feature)
plotTargetAnnotation(WK_002_merged.anot, main = "RRBS & WGBS Merged Sites")
  
dist_tss_WK3 <- getAssociationWithTSS(WK_003_merged.anot)
head(dist_tss_WK3)
  
hist(dist_tss_WK3$dist.to.feature)
plotTargetAnnotation(dist_tss_WK3, main = "RRBS & WGBS Merged Sites")
  
# Extract distance to nearest TSS RRBS only sites
dist_tss2_WK2 <- getAssociationWithTSS(WK2RRBS_Diff.anot)
head(dist_tss2_WK2)
  
hist(dist_tss2_WK2$dist.to.feature)
plotTargetAnnotation(WK2RRBS_Diff.anot, main = "Unique to RRBS")
  
dist_tss2_WK3 <- getAssociationWithTSS(WK3RRBS_Diff.anot)
head(dist_tss2_WK3)
  
hist(dist_tss2_WK3$dist.to.feature)
plotTargetAnnotation(WK3RRBS_Diff.anot, main = "Unique to RRBS")
  
# Extract distance to nearest TSS WGBS only sites
dist_tss3_WK2 <- getAssociationWithTSS(WK2WGBS_Diff.anot)
head(dist_tss3_WK2)
  
hist(dist_tss3_WK2$dist.to.feature)
plotTargetAnnotation(WK2WGBS_Diff.anot, main = "Unique to WGBS")
  
dist_tss3_WK3 <- getAssociationWithTSS(WK3WGBS_Diff.anot)
head(dist_tss3_WK3)
  
hist(dist_tss3_WK3$dist.to.feature)
plotTargetAnnotation(WK3WGBS_Diff.anot, main = "Unique to WGBS")

# merge sites covered by both, RRBS, and WGBS, respectively
Both_dist_tss <- rbind(dist_tss_WK2, dist_tss_WK3)
Both_dist_tss$Method <- "Both"
Both_dist_tss$Population <- "Wik"
head(Both_dist_tss)

RRBS_dist_tss <- rbind(dist_tss2_WK2, dist_tss2_WK3)
RRBS_dist_tss$Method <- "RRBS"
RRBS_dist_tss$Population <- "Wik"

WGBS_dist_tss <- rbind(dist_tss3_WK2, dist_tss3_WK3)
WGBS_dist_tss$Method <- "WGBS"
WGBS_dist_tss$Population <- "Wik"
head(WGBS_dist_tss)

all_dist_tss <- rbind(Both_dist_tss, RRBS_dist_tss)
all_dist_tss <- rbind(all_dist_tss, WGBS_dist_tss)

WT_dist_tss <- read.csv("/home/ekerns/MethylMethods/Figures/WT_dist_tss.csv")
WT_dist_tss <- WT_dist_tss[,-1]

all_dist_tss <- rbind(all_dist_tss, WT_dist_tss)
head(all_dist_tss)


# Visualize annotations ---------------------------------------------------


Annots <- read_xlsx("/home/ekerns/MethylMethods/WGBSRRBSAnnotations.xlsx")
Annots <- Annots[c(1:12),]

Annots_long <- Annots %>% 
  mutate(across(!c(Population, FishID, Sequencing), as.numeric)) %>%
  pivot_longer(cols = !c(Population, FishID, Sequencing), names_to= 'GenomicFeature', values_to= 'Percent')
head(Annots_long)

table(Annots_long$GenomicFeature)
# CpGI             CpGShores           ExonCovered       FirstQuartToTSS 
# 12                    12                    12                    12 
# IntronCovered              MaxToTSS             MeanToTSS           MedianToTSS 
# 12                    12                    12                    12 
# MinToTSS               NonCpGI               NumCpGs        NumCpGsForCpgI 
# 12                    12                    12                    12 
# PercCpGICovered       PercExonOverlap PercIntergenicOverlap     PercIntronOverlap 
# 12                    12                    12                    12 
# PercPromoterOverlap     PercShoresCovered       PromoterCovered       ThirdQuartToTSS 
# 12                    12                    12                    12 

Annots_CpG <- Annots_long[Annots_long$GenomicFeature == 'CpGI' |
                          Annots_long$GenomicFeature == 'CpGShores' |
                          Annots_long$GenomicFeature == 'NonCpGI',]

Annots_CpG_avg <- Annots_CpG %>%
  dplyr::group_by(Population, Sequencing, GenomicFeature) %>%
  dplyr::summarise(Percent = mean(Percent), .groups = 'drop')
avg <- Annots_CpG_avg %>%
  group_by(Sequencing, GenomicFeature) %>%
  dplyr::summarise(
    avg_percent = mean(Percent),
    sd_percent = sd(Percent),
    .groups = "drop"
  )
avg
# Sequencing GenomicFeature avg_percent sd_percent
# Both       CpGI                  49.2     1.90  
# Both       CpGShores             19.0     0.400 
# Both       NonCpGI               31.9     1.50  
# RRBS       CpGI                  53.0     1.68  
# RRBS       CpGShores             18.3     0.311 
# RRBS       NonCpGI               28.8     1.37  
# WGBS       CpGI                  11.4     0.283 
# WGBS       CpGShores             26.7     0.0636
# WGBS       NonCpGI               62.0     0.354 

fill_colors <- c("CpGI" = "skyblue", "CpGShores"= "darkblue", "NonCpGI"= "darkgrey")

CpGIPlot <- ggplot(data = Annots_CpG_avg, aes(fill = GenomicFeature, y = Percent, x = Sequencing)) + 
  geom_bar(position = "stack", stat = "identity") +
  theme_classic() +
  scale_fill_manual(values = fill_colors) + 
  scale_x_discrete(labels=c("Both" = "Both", "RRBS" = "RRBS Only", "WGBS" = "WGBS Only"))+
  xlab("Sequencing Method") +
  ylab("Percent Overlap") +
  facet_wrap(~Population)+ 
  #annotate("text", x = -Inf, y = Inf, label = "A", hjust = -.5, vjust = 1, size = 5, fontface = "bold") + theme(axis.text.x = element_text(angle = 45, hjust = 1))+ 
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.tag = element_text(size = 16, face = "bold"),
        plot.tag.position = c(0, 1)) +
  labs(tag = "A")
CpGIPlot


NumCpGs <- Annots_long[Annots_long$GenomicFeature == 'NumCpGsForCpgI', ]

NumCpGsPlot<- ggplot(data = NumCpGs, aes(shape = Population, y=Percent, x=Sequencing)) + 
  geom_point(size = 2, alpha = .7, position = position_jitter(width = 0.2, height = 0)) +
  scale_x_discrete(labels=c("Both" = "Both", "RRBS" = "RRBS Only", "WGBS" = "WGBS Only"))+
  ylab("Number of CpG Sites")+
  xlab("Sequencing Method")+
  theme_classic()+
  theme(legend.position = "none") +
  annotate("text", x = -Inf, y = Inf, label = "B", hjust = -.5, vjust = 1, size = 5, fontface = "bold")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
NumCpGsPlot

Annots_CpG_PercCov <- Annots_long[Annots_long$GenomicFeature == 'PercCpGICovered' |
                            Annots_long$GenomicFeature == 'PercShoresCovered',]

PercCpGIsPlot<- ggplot(data = Annots_CpG_PercCov, aes(color = GenomicFeature, shape = Population, y=Percent, x=Sequencing)) + 
  geom_point(size = 2, alpha = .7, position = position_jitter(width = 0.2, height = 0)) +
  scale_x_discrete(labels=c("Both" = "Both", "RRBS" = "RRBS Only", "WGBS" = "WGBS Only"))+
  ylab("Percent Covered")+
  xlab("Sequencing Method")+
  labs(tag = "B")+
  scale_color_manual(name = "Genomic Feature", 
                       labels = c("CpG Islands", 
                                  "CpG Shores"),
                       values = c("skyblue", "darkblue"))+
  ylim(0,100)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.tag = element_text(size = 16, face = "bold"),
        plot.tag.position = c(0, 1))
PercCpGIsPlot


CpGIPlot + NumCpGsPlot + PercCpGIsPlot


Annots_Genes <- Annots_long[Annots_long$GenomicFeature == 'PercPromoterOverlap' |
                            Annots_long$GenomicFeature == 'PercExonOverlap' |
                            Annots_long$GenomicFeature == 'PercIntronOverlap' |
                            Annots_long$GenomicFeature == 'PercIntergenicOverlap',]

Annots_Genes_avg <- Annots_Genes %>%
  dplyr::group_by(Population, Sequencing, GenomicFeature) %>%
  dplyr::summarise(Percent = mean(Percent), .groups = 'drop')
Annots_Genes_avg
avg2 <- Annots_Genes_avg %>%
  dplyr::group_by(Sequencing, GenomicFeature) %>%
  dplyr::summarise(
    avg_percent = mean(Percent),
    sd_percent = sd(Percent),
    .groups = "drop"
  )
avg2
# Sequencing GenomicFeature        avg_percent sd_percent
# Both       PercExonOverlap              10.8     0.732 
# Both       PercIntergenicOverlap        11.8     0.894 
# Both       PercIntronOverlap            15.5     1.48  
# Both       PercPromoterOverlap          61.9     3.11  
# RRBS       PercExonOverlap              14.4     1.45  
# RRBS       PercIntergenicOverlap        14.6     0.969 
# RRBS       PercIntronOverlap            19.0     1.67  
# RRBS       PercPromoterOverlap          52.0     4.09  
# WGBS       PercExonOverlap              14.2     0.177 
# WGBS       PercIntergenicOverlap        26.4     0.0106
# WGBS       PercIntronOverlap            42.1     0.0106
# WGBS       PercPromoterOverlap          17.3     0.180 

fill_colors <- c("PercPromoterOverlap" = "skyblue", "PercExonOverlap"= "darkblue", "PercIntronOverlap"= "purple", "PercIntergenicOverlap" = "darkgrey")

Annots_Genes_avg$GenomicFeature <- factor(Annots_Genes_avg$GenomicFeature, levels = c("PercPromoterOverlap", "PercExonOverlap", "PercIntronOverlap", "PercIntergenicOverlap"))

GenePlot <- ggplot(data = Annots_Genes_avg, aes(fill = GenomicFeature, y = Percent, x = Sequencing)) + 
  geom_bar(position = "stack", stat = "identity") +
  theme_classic() +
  scale_x_discrete(labels=c("Both" = "Both", "RRBS" = "RRBS Only", "WGBS" = "WGBS Only"))+
  xlab("Sequencing Method") +
  ylab("Percent Overlap") +
  scale_fill_manual(name = "Genomic Feature", 
                    values = fill_colors,
                     labels = c("Promoters", 
                                "Exons",
                                "Introns",
                                "Intergenic Regions"))+
  #annotate("text", x = -Inf, y = Inf, label = "D", hjust = -.5, vjust = 1, size = 5, fontface = "bold")+
  facet_wrap(~Population)+ 
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.tag = element_text(size = 16, face = "bold"),
        plot.tag.position = c(0, 1)) +
  labs(tag = "C")
GenePlot


Genes_NumCpGs <- Annots_long[Annots_long$GenomicFeature == 'NumCpGs', ]

NumCsGenePlot<- ggplot(data = Genes_NumCpGs, aes(shape = Population, y=Percent, x=Sequencing)) + 
  geom_point(size = 2, alpha = .7, position = position_jitter(width = 0.2, height = 0)) +
  scale_x_discrete(labels=c("Both" = "Both", "RRBS" = "RRBS Only", "WGBS" = "WGBS Only"))+
  ylab("Number of CpG Sites")+
  xlab("Sequencing Method")+
  theme_classic()+
  annotate("text", x = -Inf, y = Inf, label = "E", hjust = -.5, vjust = 1, size = 5, fontface = "bold")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
NumCsGenePlot

Annots_Genes_PercCov <- Annots_long[Annots_long$GenomicFeature == 'PromoterCovered' |
                                    Annots_long$GenomicFeature == 'ExonCovered' |
                                    Annots_long$GenomicFeature == 'IntronCovered',]

Annots_Genes_PercCov$GenomicFeature <- factor(Annots_Genes_PercCov$GenomicFeature, levels = c("PromoterCovered", "ExonCovered", "IntronCovered"))

PercGenesPlot<- ggplot(data = Annots_Genes_PercCov, aes(color = GenomicFeature, shape = Population, y=Percent, x=Sequencing)) + 
  geom_point(size = 2, position = position_jitter(width = 0.2, height = 0), alpha = .7) +
  scale_x_discrete(labels=c("Both" = "Both", "RRBS" = "RRBS Only", "WGBS" = "WGBS Only"))+
  ylab("Percent Covered")+
  xlab("Sequencing Method")+
  scale_color_manual(name = "Genomic Feature",
  labels = c("Promoters",
             "Exons",
             "Introns"),
  values = c("skyblue", "darkblue", "purple"))+
  labs(tag = "D")+
  ylim(0,100)+
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.tag = element_text(size = 16, face = "bold"),
        plot.tag.position = c(0, 1))
PercGenesPlot


GenePlot + NumCsGenePlot + PercGenesPlot

(CpGIPlot + PercCpGIsPlot) / (GenePlot + PercGenesPlot)

(CpGIPlot + GenePlot) / (NumCpGsPlot + NumCsGenePlot) / (PercCpGIsPlot + PercGenesPlot)


