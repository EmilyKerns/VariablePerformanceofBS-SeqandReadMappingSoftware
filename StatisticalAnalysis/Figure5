### Figure 5


# Figure 4

library(methylKit)


# Stickleback -------------------------------------------------------------



## Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Stickle/MethylDackel")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("CG_22_WK_002_R1_CpG.methylKit")

Biscuit=methRead(file.list.10,
                 sample.id=list("CG_22_WK_002"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

## BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/MethylDackel")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("CG_22_WK_002_output_sorted_CpG.methylKit")

BSB=methRead(file.list.10,
             sample.id=list("CG_22_WK_002"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


## Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/MethylDackel")

# Set file.list of samples
file.list.10=list("CG_22_WK_002_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
BL <- methRead(file.list.10,
               sample.id=list("CG_22_WK_002"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


## Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/MethylDackel")

# Set file.list of samples
file.list.10=list("CG_22_WK_002_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
Bism <- methRead(file.list.10,
                 sample.id=list("CG_22_WK_002"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)


## BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth")

# import samples
file.list=list("CG_22_WK_002_CpG.methylKit")

BWAMeth=methRead(file.list,
                 sample.id=list("RRBS_CG_WK_002"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)



## HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Stickle")

# import samples
file.list=list("CG_22_WK_002_CpG.methylKit")

HISAT=methRead(file.list,
               sample.id=list("RRBS_CG_WK_002"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


## Extract Percent Methylation -------------------------------------------------

Bisc=Biscuit[[1]]
Bolt=BSB[[1]]
BismL=BL[[1]]
Bismark=Bism[[1]]
BWA=BWAMeth[[1]]
HISAT = HISAT[[1]]

Bisc$PercMeth <- ((Bisc$numCs/Bisc$coverage)*100)
Bolt$PercMeth <- ((Bolt$numCs/Bolt$coverage)*100)
BismL$PercMeth <- ((BismL$numCs/BismL$coverage)*100)
Bismark$PercMeth <- ((Bismark$numCs/Bismark$coverage)*100)
BWA$PercMeth <- ((BWA$numCs/BWA$coverage)*100)
HISAT$PercMeth <- ((HISAT$numCs/HISAT$coverage)*100)

Bisc <- methylKit::getData(Bisc)
Bolt <- methylKit::getData(Bolt)
BismL <- methylKit::getData(BismL)
Bismark <- methylKit::getData(Bismark)
BWA <- methylKit::getData(BWA)
HISAT <- methylKit::getData(HISAT)

nrow(Bisc)    #531,361
nrow(Bolt)    #46,8048
nrow(BismL)   #3,886
nrow(Bismark) #421,128
nrow(BWA)     #187,154
nrow(HISAT)   #440,071


Bisc_summary <- Bisc %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bisc_summary
# mean_depth n_sites sd_depth
# 1   16.37539  531361 20.72316

Bolt_summary <- Bolt %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bolt_summary
# mean_depth n_sites sd_depth
# 1   15.82449  468048 22.00136

BismL_summary <- BismL %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BismL_summary
# mean_depth n_sites sd_depth
# 1   15.97581    3886 5.594807

Bismark_summary <- Bismark %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bismark_summary
# mean_depth n_sites sd_depth
# 1   15.96259  421128 23.74409

BWA_summary <- BWA %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BWA_summary
# mean_depth n_sites sd_depth
# 1   13.89953  187154 25.25383

HISAT_summary <- HISAT %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
HISAT_summary
# mean_depth n_sites sd_depth
# 1   16.41154  440071  25.3331


## Percent Methylation Histograms ------------------------------------------


BiscuitPlot <- ggplot(Bisc)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "D", title = "Biscuit")
BiscuitPlot

BoltPlot <- ggplot(Bolt)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=18, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "Percent Methylation per Base", y = "", tag = "E", title = "BiSulfite Bolt")
BoltPlot

BismLPlot <- ggplot(BismL)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", title = "Bismark Local", tag = "C")
BismLPlot

BismarkPlot <- ggplot(Bismark)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "B", title = "Bismark")
BismarkPlot

BWAPlot <- ggplot(BWA)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"),plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "A", title = "BWA meth")
BWAPlot

HISATPlot <- ggplot(HISAT)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "F", title = "HISAT-3N")
HISATPlot

BWAPlot + BismarkPlot + BismLPlot + BiscuitPlot + BoltPlot + HISATPlot


## Overlapping CpG sites within technical replicates: Bismark vs HISAT -------

WK002_merged <- merge(Bismark, HISAT, by = "chr")
nrow(WK002_merged)
# 242,868 CpG sites

WK002_merged$Diff_BismHI <- WK002_merged$PercMeth.y - WK002_merged$PercMeth.x

WK002_merged$Cov_BismHI <- WK002_merged$coverage.y - WK002_merged$coverage.x

mean(WK002_merged$Cov_BismHI)
# 2.154323
hist(WK002_merged$Cov_BismHI)
median(WK002_merged$Cov_BismHI)
range(WK002_merged$Cov_BismHI)
# -2001  2511


ggplot(WK002_merged, aes(x=coverage.x, y=Diff_BismHI)) +
  geom_point(size = .5, alpha = .5)+
  theme_classic()+
  labs(x = "Bismark Depth", y = "Bismark-HISAT Difference in Percent Methylation per Base")

ggplot(WK002_merged, aes(x=coverage.y, y=Diff_BismHI)) +
  geom_point(size =.5, alpha = .5) +
  theme_classic()+
  labs(x = "HISAT Depth", y = "Bismark-HISAT Difference in Percent\nMethylation per Base")+
  theme(text=element_text(size=15), axis.title.y = element_text(face = "bold"), axis.title.x = element_text(face = "bold"))+
  annotate("text", x = -Inf, y = Inf, label = "F", hjust = -.5, vjust = 0, 
           size = 5, fontface = "bold") +
  coord_cartesian(clip = "off")

ggplot(data = WK002_merged, aes(x = Diff_BismHI)) +
  geom_density(aes(y = after_stat(count)), alpha = .2) +
  theme_classic()+
  theme(text=element_text(size=15), axis.title.y = element_text(face = "bold"), axis.title.x = element_text(face = "bold"))+
  labs(x = "Difference in depth per Base\nHISAT - Bismark", y = "Number of CpGs")

ggplot(data = WK002_merged, aes(x = Cov_BismHI)) +
  geom_density(alpha = 0.4) +  
  theme_classic() +
  theme(legend.position = "none") +
  labs(x = "Difference in depth per Base\nBismark - HISAT", y = "Frequency")

WK002_long <- WK002_merged %>%
  dplyr::select(Diff_BismHI) %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

Stickle <- ggplot(data = WK002_long, aes(x = Value, fill = Variable)) +
  geom_density(aes(y = after_stat(count)), alpha = .2) +
  theme_classic() +
  ggtitle("Stickleback")+
  labs(x = "", y = "Number CpGs", fill = "", tag = "A")+
  scale_fill_manual(values=c("skyblue"))+
  theme(legend.position = "none", plot.tag = element_text(face = "bold"), text=element_text(size=15), axis.title.y = element_text(face = "bold", margin = margin(r = -5)), axis.title.x = element_text(face = "bold"), legend.key.spacing.y = unit(0.3, "cm"))
  # annotate("text", x = -Inf, y = Inf, label = "A", hjust = -.5, vjust = 1, size = 5, fontface = "bold")
Stickle




# Cichlid -----------------------------------------------------------------

## Biscuit -----------------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Biscuit/Ciclids/RRBS")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR14475384_CpG.methylKit")

Biscuit=methRead(file.list.10,
                 sample.id=list("SRR14475384"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

## BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/Cichlid/RRBS")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR14475384_CpG.methylKit")

BSB=methRead(file.list.10,
             sample.id=list("SRR14475384"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


## Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/Cichlid/RRBS")

# Set file.list of samples
file.list.10=list("SRR14475384_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
BL <- methRead(file.list.10,
               sample.id=list("SRR14475384"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


## Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/Cichlid/RRBS")

# Set file.list of samples
file.list.10=list("SRR14475384_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
Bism <- methRead(file.list.10,
                 sample.id=list("SRR14475384"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)


## BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth/Cichlid/RRBS")

# import samples
file.list=list("SRR14475384_CpG.methylKit")

BWAMeth=methRead(file.list,
                 sample.id=list("SRR14475384"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)



## HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Cichlid/RRBS")

# import samples
file.list=list("SRR14475384_CpG.methylKit")

HISAT=methRead(file.list,
               sample.id=list("SRR14475384"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


## Extract Percent Methylation -------------------------------------------------

Bisc=Biscuit[[1]]
Bolt=BSB[[1]]
BismL=BL[[1]]
Bismark=Bism[[1]]
BWA=BWAMeth[[1]]
HISAT = HISAT[[1]]

Bisc$PercMeth <- ((Bisc$numCs/Bisc$coverage)*100)
Bolt$PercMeth <- ((Bolt$numCs/Bolt$coverage)*100)
BismL$PercMeth <- ((BismL$numCs/BismL$coverage)*100)
Bismark$PercMeth <- ((Bismark$numCs/Bismark$coverage)*100)
BWA$PercMeth <- ((BWA$numCs/BWA$coverage)*100)
HISAT$PercMeth <- ((HISAT$numCs/HISAT$coverage)*100)

Bisc <- methylKit::getData(Bisc)
Bolt <- methylKit::getData(Bolt)
BismL <- methylKit::getData(BismL)
Bismark <- methylKit::getData(Bismark)
BWA <- methylKit::getData(BWA)
HISAT <- methylKit::getData(HISAT)

nrow(Bisc)    #537095
nrow(Bolt)    #547166
nrow(BismL)   #578269
nrow(Bismark) #547753
nrow(BWA)     #526563
nrow(HISAT)   #578598


Bisc_summary <- Bisc %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bisc_summary
# mean_depth n_sites sd_depth
# 1   38.19704  537095 62.88543

Bolt_summary <- Bolt %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bolt_summary
# mean_depth n_sites sd_depth
# 1   38.25021  547166 62.59656

BismL_summary <- BismL %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BismL_summary
# mean_depth n_sites sd_depth
# 1   38.46175  578269 62.78773

Bismark_summary <- Bismark %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bismark_summary
# mean_depth n_sites sd_depth
# 1  37.91363  547753 59.24331

BWA_summary <- BWA %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BWA_summary
# mean_depth n_sites sd_depth
# 1    38.39099  526563 63.30331

HISAT_summary <- HISAT %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
HISAT_summary
# mean_depth n_sites sd_depth
# 1   38.41091  578598 62.85087


## Percent Methylation Histograms ------------------------------------------


BiscuitPlot <- ggplot(Bisc)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "D", title = "Biscuit")
BiscuitPlot

BoltPlot <- ggplot(Bolt)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=18, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "Percent Methylation per Base", y = "", tag = "E", title = "BiSulfite Bolt")
BoltPlot

BismLPlot <- ggplot(BismL)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", title = "Bismark Local", tag = "C")
BismLPlot

BismarkPlot <- ggplot(Bismark)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "B", title = "Bismark")
BismarkPlot

BWAPlot <- ggplot(BWA)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"),plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "A", title = "BWA meth")
BWAPlot

HISATPlot <- ggplot(HISAT)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "F", title = "HISAT-3N")
HISATPlot

BWAPlot + BismarkPlot + BismLPlot + BiscuitPlot + BoltPlot + HISATPlot


## Overlapping CpG sites within technical replicates: Bismark vs HISAT -------

Cich_merged <- merge(Bismark, HISAT, by = "chr")
nrow(Cich_merged)
# 544,754 CpG sites

Cich_merged$Diff_BismHI <- Cich_merged$PercMeth.y - Cich_merged$PercMeth.x

Cich_merged$Cov_BismHI <- Cich_merged$coverage.y - Cich_merged$coverage.x

mean(Cich_merged$Cov_BismHI)
# 1.152351
hist(Cich_merged$Cov_BismHI)
median(Cich_merged$Cov_BismHI)
range(Cich_merged$Cov_BismHI)
# -1515  4704

Cich_long <- Cich_merged %>%
  dplyr::select(Diff_BismHI) %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

CichPlot <- ggplot(data = Cich_long, aes(x = Value, fill = Variable)) +
  geom_density(aes(y = after_stat(count)), alpha = .2) +
  theme_classic() +
  ggtitle("Cichlid")+
  labs(x = "", y = "", fill = "", tag = "B")+
  scale_fill_manual(values=c("skyblue"))+
  theme(legend.position = "none", plot.tag = element_text(face = "bold"), text=element_text(size=15), axis.title.y = element_text(face = "bold", margin = margin(r = -5)), axis.title.x = element_text(face = "bold"), legend.key.spacing.y = unit(0.3, "cm"))
CichPlot




# Great Tit -----------------------------------------------------------------

## Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/GreatTit")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR10054280_CpG.methylKit")

Biscuit=methRead(file.list.10,
                 sample.id=list("SRR10054280"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

## BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/GreatTit")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR10054280_CpG.methylKit")

BSB=methRead(file.list.10,
             sample.id=list("SRR10054280"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


## Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/GreatTit")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR10054280_CpG.methylKit")

BL=methRead(file.list.10,
             sample.id=list("SRR10054280"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


## Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/GreatTit")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR10054280_CpG.methylKit")

Bism=methRead(file.list.10,
             sample.id=list("SRR10054280"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)

## BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth/GreatTit")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR10054280_CpG.methylKit")

BWAMeth=methRead(file.list.10,
             sample.id=list("SRR10054280"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)



## HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/GreatTit")


# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR10054280_CpG.methylKit")

HISAT=methRead(file.list.10,
             sample.id=list("SRR10054280"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


## Extract Percent Methylation -------------------------------------------------

Bisc=Biscuit[[1]]
Bolt=BSB[[1]]
BismL=BL[[1]]
Bismark=Bism[[1]]
BWA=BWAMeth[[1]]
HISAT = HISAT[[1]]

Bisc$PercMeth <- ((Bisc$numCs/Bisc$coverage)*100)
Bolt$PercMeth <- ((Bolt$numCs/Bolt$coverage)*100)
BismL$PercMeth <- ((BismL$numCs/BismL$coverage)*100)
Bismark$PercMeth <- ((Bismark$numCs/Bismark$coverage)*100)
BWA$PercMeth <- ((BWA$numCs/BWA$coverage)*100)
HISAT$PercMeth <- ((HISAT$numCs/HISAT$coverage)*100)

Bisc <- methylKit::getData(Bisc)
Bolt <- methylKit::getData(Bolt)
BismL <- methylKit::getData(BismL)
Bismark <- methylKit::getData(Bismark)
BWA <- methylKit::getData(BWA)
HISAT <- methylKit::getData(HISAT)

nrow(Bisc)    #1824718
nrow(Bolt)    #1829793
nrow(BismL)   #1847469
nrow(Bismark) #1626927
nrow(BWA)     #1925237
nrow(HISAT)   #1759867


Bisc_summary <- Bisc %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bisc_summary
# mean_depth n_sites sd_depth
# 1   34.69274 1824718 374.8971

Bolt_summary <- Bolt %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bolt_summary
# mean_depth n_sites sd_depth
# 1   36.14424 1829793 608.9437

BismL_summary <- BismL %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BismL_summary
# mean_depth n_sites sd_depth
# 1 37.68288 1847469 652.5049

Bismark_summary <- Bismark %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bismark_summary
# mean_depth n_sites sd_depth
# 1   30.10653 1626927 156.6567

BWA_summary <- BWA %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BWA_summary
# mean_depth n_sites sd_depth
# 1    35.9181 1925237 581.6185

HISAT_summary <- HISAT %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
HISAT_summary
# mean_depth n_sites sd_depth
# 1  32.69317 1759867 354.0911


## Percent Methylation Histograms ------------------------------------------


BiscuitPlot <- ggplot(Bisc)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "D", title = "Biscuit")
BiscuitPlot

BoltPlot <- ggplot(Bolt)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=18, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "Percent Methylation per Base", y = "", tag = "E", title = "BiSulfite Bolt")
BoltPlot

BismLPlot <- ggplot(BismL)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", title = "Bismark Local", tag = "C")
BismLPlot

BismarkPlot <- ggplot(Bismark)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "B", title = "Bismark")
BismarkPlot

BWAPlot <- ggplot(BWA)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"),plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "A", title = "BWA meth")
BWAPlot

HISATPlot <- ggplot(HISAT)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "F", title = "HISAT-3N")
HISATPlot

BWAPlot + BismarkPlot + BismLPlot + BiscuitPlot + BoltPlot + HISATPlot


## Overlapping CpG sites within technical replicates: Bismark vs HISAT -------

GT_merged <- merge(Bismark, HISAT, by = "chr")
nrow(GT_merged)
# 1,623,194 CpG sites

GT_merged$Diff_BismHI <- GT_merged$PercMeth.y - GT_merged$PercMeth.x

GT_merged$Cov_BismHI <- GT_merged$coverage.y - GT_merged$coverage.x

mean(GT_merged$Cov_BismHI)
# 3.347952
hist(GT_merged$Cov_BismHI)
median(GT_merged$Cov_BismHI)
range(GT_merged$Cov_BismHI)
# -3710 172389


GT_long <- GT_merged %>%
  dplyr::select(Diff_BismHI) %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

GTPlot <- ggplot(data = GT_long, aes(x = Value, fill = Variable)) +
  geom_density(aes(y = after_stat(count)), alpha = .2) +
  theme_classic() +
  ggtitle("Great Tit")+
  labs(x = "", y = "", fill = "", tag = "C")+
  scale_fill_manual(values=c("skyblue"))+
  theme(legend.position = "none", plot.tag = element_text(face = "bold"), text=element_text(size=15), axis.title.y = element_text(face = "bold", margin = margin(r = -5)), axis.title.x = element_text(face = "bold"), legend.key.spacing.y = unit(0.3, "cm"))
GTPlot


# Urchin -----------------------------------------------------------------

## Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Urchin")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR9595496_CpG.methylKit")

Biscuit=methRead(file.list.10,
                 sample.id=list("SRR9595496"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

## BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/Urchin")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR9595496_CpG.methylKit")

BSB=methRead(file.list.10,
             sample.id=list("SRR9595496"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


## Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/Urchin")

# Set file.list of samples
file.list.10 <- list("SRR9595496_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
BL <- methRead(file.list.10,
               sample.id=list("SRR9595496"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


## Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/Urchin")

# Set file.list of samples
file.list.10 <- list("SRR9595496_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
Bism <- methRead(file.list.10,
                 sample.id=list("SRR9595496"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)


## BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth/Urchin")

# import samples
file.list.10 <- list("SRR9595496_CpG.methylKit")

BWAMeth=methRead(file.list.10,
                 sample.id=list("SRR9595496"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)



## HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Urchin")

# import samples
file.list.10 <- list("SRR9595496_CpG.methylKit")

HISAT=methRead(file.list.10,
               sample.id=list("SRR9595496"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


## Extract Percent Methylation -------------------------------------------------

Bisc=Biscuit[[1]]
Bolt=BSB[[1]]
BismL=BL[[1]]
Bismark=Bism[[1]]
BWA=BWAMeth[[1]]
HISAT = HISAT[[1]]

Bisc$PercMeth <- ((Bisc$numCs/Bisc$coverage)*100)
Bolt$PercMeth <- ((Bolt$numCs/Bolt$coverage)*100)
BismL$PercMeth <- ((BismL$numCs/BismL$coverage)*100)
Bismark$PercMeth <- ((Bismark$numCs/Bismark$coverage)*100)
BWA$PercMeth <- ((BWA$numCs/BWA$coverage)*100)
HISAT$PercMeth <- ((HISAT$numCs/HISAT$coverage)*100)

Bisc <- methylKit::getData(Bisc)
Bolt <- methylKit::getData(Bolt)
BismL <- methylKit::getData(BismL)
Bismark <- methylKit::getData(Bismark)
BWA <- methylKit::getData(BWA)
HISAT <- methylKit::getData(HISAT)

nrow(Bisc)    #857905
nrow(Bolt)    #908899
nrow(BismL)   #1131717
nrow(Bismark) #580268
nrow(BWA)     #841109
nrow(HISAT)   #838321


Bisc_summary <- Bisc %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bisc_summary
# mean_depth n_sites sd_depth
# 1  28.54286  857905 71.31968

Bolt_summary <- Bolt %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bolt_summary
# mean_depth n_sites sd_depth
# 1    28.73585  908899 72.27561

BismL_summary <- BismL %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BismL_summary
# mean_depth n_sites sd_depth
# 1  28.90815 1131717 70.11221

Bismark_summary <- Bismark %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bismark_summary
# mean_depth n_sites sd_depth
# 1   26.51705  580268 64.05931

BWA_summary <- BWA %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BWA_summary
# mean_depth n_sites sd_depth
# 1   28.76403  841109 72.43027

HISAT_summary <- HISAT %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
HISAT_summary
# mean_depth n_sites sd_depth
# 1  27.91768  838321 71.33605


## Percent Methylation Histograms ------------------------------------------


BiscuitPlot <- ggplot(Bisc)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "D", title = "Biscuit")
BiscuitPlot

BoltPlot <- ggplot(Bolt)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=18, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "Percent Methylation per Base", y = "", tag = "E", title = "BiSulfite Bolt")
BoltPlot

BismLPlot <- ggplot(BismL)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", title = "Bismark Local", tag = "C")
BismLPlot

BismarkPlot <- ggplot(Bismark)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "B", title = "Bismark")
BismarkPlot

BWAPlot <- ggplot(BWA)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"),plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "A", title = "BWA meth")
BWAPlot

HISATPlot <- ggplot(HISAT)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "F", title = "HISAT-3N")
HISATPlot

BWAPlot + BismarkPlot + BismLPlot + BiscuitPlot + BoltPlot + HISATPlot


## Overlapping CpG sites within technical replicates: Bismark vs HISAT -------

Urchin_merged <- merge(Bismark, HISAT, by = "chr")
nrow(Urchin_merged)
# 572,786 CpG sites

Urchin_merged$Diff_BismHI <- Urchin_merged$PercMeth.y - Urchin_merged$PercMeth.x

Urchin_merged$Cov_BismHI <- Urchin_merged$coverage.y - Urchin_merged$coverage.x

mean(Urchin_merged$Cov_BismHI)
#5.358542
hist(Urchin_merged$Cov_BismHI)
median(Urchin_merged$Cov_BismHI)
range(Urchin_merged$Cov_BismHI)
# -541 8895



Urchin_long <- Urchin_merged %>%
  dplyr::select(Diff_BismHI) %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

UrchinPlot <- ggplot(data = Urchin_long, aes(x = Value, fill = Variable)) +
  geom_density(aes(y = after_stat(count)), alpha = .2) +
  theme_classic() +
  ggtitle("Urchin")+
  labs(x = "Bismark - HISAT\n(% methylation per base)", y = "Number CpGs", fill = "", tag = "D")+
  scale_fill_manual(values=c("skyblue"))+
  theme(legend.position = "none", plot.tag = element_text(face = "bold"), text=element_text(size=15), axis.title.y = element_text(face = "bold"), axis.title.x = element_text(face = "bold"), legend.key.spacing.y = unit(0.3, "cm"))
UrchinPlot


# Stickbug -----------------------------------------------------------------

## Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Stickbug")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR25777311_CpG.methylKit")

Biscuit=methRead(file.list.10,
                 sample.id=list("SRR25777311"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

## BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/Stickbug")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR25777311_CpG.methylKit")

BSB=methRead(file.list.10,
             sample.id=list("SRR25777311"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


## Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/Stickbug")

# Set file.list of samples
file.list.10=list("SRR25777311_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
BL <- methRead(file.list.10,
               sample.id=list("SRR25777311"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


## Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/Stickbug")

# Set file.list of samples
file.list.10=list("SRR25777311_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
Bism <- methRead(file.list.10,
                 sample.id=list("SRR25777311"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)


## BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth/Stickbug")

# import samples
file.list=list("SRR25777311_CpG.methylKit")

BWAMeth=methRead(file.list.10,
                 sample.id=list("SRR25777311"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)



## HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Stickbug")

# import samples
file.list=list("SRR25777311_CpG.methylKit")

HISAT=methRead(file.list.10,
               sample.id=list("SRR25777311"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


## Extract Percent Methylation -------------------------------------------------

Bisc=Biscuit[[1]]
Bolt=BSB[[1]]
BismL=BL[[1]]
Bismark=Bism[[1]]
BWA=BWAMeth[[1]]
HISAT = HISAT[[1]]

Bisc$PercMeth <- ((Bisc$numCs/Bisc$coverage)*100)
Bolt$PercMeth <- ((Bolt$numCs/Bolt$coverage)*100)
BismL$PercMeth <- ((BismL$numCs/BismL$coverage)*100)
Bismark$PercMeth <- ((Bismark$numCs/Bismark$coverage)*100)
BWA$PercMeth <- ((BWA$numCs/BWA$coverage)*100)
HISAT$PercMeth <- ((HISAT$numCs/HISAT$coverage)*100)

Bisc <- methylKit::getData(Bisc)
Bolt <- methylKit::getData(Bolt)
BismL <- methylKit::getData(BismL)
Bismark <- methylKit::getData(Bismark)
BWA <- methylKit::getData(BWA)
HISAT <- methylKit::getData(HISAT)

nrow(Bisc)    #617495
nrow(Bolt)    #780152
nrow(BismL)   #746258
nrow(Bismark) #74390
nrow(BWA)     #595992
nrow(HISAT)   #780152


Bisc_summary <- Bisc %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bisc_summary
# mean_depth n_sites sd_depth
# 1   23.08939  617495 165.1837

Bolt_summary <- Bolt %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bolt_summary
# mean_depth n_sites sd_depth
# 1  18.81951  780152 146.4977

BismL_summary <- BismL %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BismL_summary
# mean_depth n_sites sd_depth
# 1   27.20326  746258 177.0848

Bismark_summary <- Bismark %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bismark_summary
# mean_depth n_sites sd_depth
# 1   33.19831   74390  230.574

BWA_summary <- BWA %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BWA_summary
# mean_depth n_sites sd_depth
# 1   22.55969  595992 162.1018

HISAT_summary <- HISAT %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
HISAT_summary
# mean_depth n_sites sd_depth
# 1   18.81951  780152 146.4977


## Percent Methylation Histograms ------------------------------------------


BiscuitPlot <- ggplot(Bisc)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "D", title = "Biscuit")
BiscuitPlot

BoltPlot <- ggplot(Bolt)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=18, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "Percent Methylation per Base", y = "", tag = "E", title = "BiSulfite Bolt")
BoltPlot

BismLPlot <- ggplot(BismL)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", title = "Bismark Local", tag = "C")
BismLPlot

BismarkPlot <- ggplot(Bismark)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "B", title = "Bismark")
BismarkPlot

BWAPlot <- ggplot(BWA)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"),plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "A", title = "BWA meth")
BWAPlot

HISATPlot <- ggplot(HISAT)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "F", title = "HISAT-3N")
HISATPlot

BWAPlot + BismarkPlot + BismLPlot + BiscuitPlot + BoltPlot + HISATPlot


## Overlapping CpG sites within technical replicates: Bismark vs HISAT -------

SB_merged <- merge(Bismark, HISAT, by = "chr")
nrow(SB_merged)
# 23,425 CpG sites

SB_merged$Diff_BismHI <- SB_merged$PercMeth.y - SB_merged$PercMeth.x

SB_merged$Cov_BismHI <- SB_merged$coverage.y - SB_merged$coverage.x

mean(SB_merged$Cov_BismHI)
# 116.8803
hist(SB_merged$Cov_BismHI)
median(SB_merged$Cov_BismHI)
range(SB_merged$Cov_BismHI)
# -3370 10652



SB_long <- SB_merged %>%
  dplyr::select(Diff_BismHI) %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

SBPlot <- ggplot(data = SB_long, aes(x = Value, fill = Variable)) +
  geom_density(aes(y = after_stat(count)), alpha = .2) +
  theme_classic() +
  ggtitle("Stick insect")+
  labs(x = "Bismark - HISAT\n(% methylation per base)", y = "", fill = "", tag = "E")+
  scale_fill_manual(values=c("skyblue"))+
  theme(legend.position = "none", plot.tag = element_text(face = "bold"), text=element_text(size=15), axis.title.y = element_text(face = "bold", margin = margin(r = -5)), axis.title.x = element_text(face = "bold"), legend.key.spacing.y = unit(0.3, "cm"))
SBPlot




# Coral -----------------------------------------------------------------

## Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Coral")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list=list("SRR27908661_CpG.methylKit")

Biscuit=methRead(file.list,
                 sample.id=list("SRR27908661"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

## BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/Coral")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list=list("SRR27908661_CpG.methylKit")

BSB=methRead(file.list,
             sample.id=list("SRR27908661"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


## Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/Coral")

# Set file.list of samples
file.list=list("SRR27908661_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
BL <- methRead(file.list,
               sample.id=list("SRR27908661"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


## Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/Coral")

# Set file.list of samples
file.list=list("SRR27908661_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
Bism <- methRead(file.list,
                 sample.id=list("SRR27908661"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)


## BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth/Coral")

# import samples
file.list=list("SRR27908661_CpG.methylKit")

BWAMeth=methRead(file.list,
                 sample.id=list("SRR27908661"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)



## HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Coral")

# import samples
file.list=list("SRR27908661_CpG.methylKit")

HISAT=methRead(file.list,
               sample.id=list("SRR27908661"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


## Extract Percent Methylation -------------------------------------------------

Bisc=Biscuit[[1]]
Bolt=BSB[[1]]
BismL=BL[[1]]
Bismark=Bism[[1]]
BWA=BWAMeth[[1]]
HISAT = HISAT[[1]]

Bisc$PercMeth <- ((Bisc$numCs/Bisc$coverage)*100)
Bolt$PercMeth <- ((Bolt$numCs/Bolt$coverage)*100)
BismL$PercMeth <- ((BismL$numCs/BismL$coverage)*100)
Bismark$PercMeth <- ((Bismark$numCs/Bismark$coverage)*100)
BWA$PercMeth <- ((BWA$numCs/BWA$coverage)*100)
HISAT$PercMeth <- ((HISAT$numCs/HISAT$coverage)*100)

Bisc <- methylKit::getData(Bisc)
Bolt <- methylKit::getData(Bolt)
BismL <- methylKit::getData(BismL)
Bismark <- methylKit::getData(Bismark)
BWA <- methylKit::getData(BWA)
HISAT <- methylKit::getData(HISAT)

nrow(Bisc)    #2035155
nrow(Bolt)    #999475
nrow(BismL)   #3929443
nrow(Bismark) #277578
nrow(BWA)     #878097
nrow(HISAT)   #762559


Bisc_summary <- Bisc %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bisc_summary
# mean_depth n_sites sd_depth
# 1   16.27904 2035155 43.02513

Bolt_summary <- Bolt %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bolt_summary
# mean_depth n_sites sd_depth
# 1  16.53659  999475 53.36931

BismL_summary <- BismL %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BismL_summary
# mean_depth n_sites sd_depth
# 1  18.76262 3929443 110.4521

Bismark_summary <- Bismark %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bismark_summary
# mean_depth n_sites sd_depth
# 1   16.2078  277578 26.03495

BWA_summary <- BWA %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BWA_summary
# mean_depth n_sites sd_depth
# 1   16.3404  878097 39.21422

HISAT_summary <- HISAT %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
HISAT_summary
# mean_depth n_sites sd_depth
# 1  18.04209  762559 102.4896


## Percent Methylation Histograms ------------------------------------------


BiscuitPlot <- ggplot(Bisc)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "D", title = "Biscuit")
BiscuitPlot

BoltPlot <- ggplot(Bolt)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=18, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "Percent Methylation per Base", y = "", tag = "E", title = "BiSulfite Bolt")
BoltPlot

BismLPlot <- ggplot(BismL)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", title = "Bismark Local", tag = "C")
BismLPlot

BismarkPlot <- ggplot(Bismark)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=14, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "B", title = "Bismark")
BismarkPlot

BWAPlot <- ggplot(BWA)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"),plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "Frequency", tag = "A", title = "BWA meth")
BWAPlot

HISATPlot <- ggplot(HISAT)+
  geom_histogram(aes(x = PercMeth),fill = "skyblue", alpha = .8, color = "black", binwidth = 5)+
  #geom_histogram(aes(x = RRBS_PercMeth, fill = "RRBS"), color = "black", alpha = .8)+
  #scale_fill_manual(values = c("WGBS" = "skyblue", "RRBS" = "darkblue"), name = "Method") +
  theme_classic() +
  theme(text = element_text(size = 14), axis.title.x = element_text(size=14, face="bold", colour = "black"), axis.title.y = element_text(size=18, face="bold", colour = "black"), plot.tag = element_text(face = "bold"))+
  labs(x = "", y = "", tag = "F", title = "HISAT-3N")
HISATPlot

BWAPlot + BismarkPlot + BismLPlot + BiscuitPlot + BoltPlot + HISATPlot


## Overlapping CpG sites within technical replicates: Bismark vs HISAT -------

Coral_merged <- merge(Bismark, HISAT, by = "chr")
nrow(Coral_merged)
# 94,041 CpG sites

Coral_merged$Diff_BismHI <- Coral_merged$PercMeth.y - Coral_merged$PercMeth.x

Coral_merged$Cov_BismHI <- Coral_merged$coverage.y - Coral_merged$coverage.x

mean(Coral_merged$Cov_BismHI)
# 16.80303
hist(Coral_merged$Cov_BismHI)
median(Coral_merged$Cov_BismHI)
range(Coral_merged$Cov_BismHI)
#-166 19390



Coral_long <- Coral_merged %>%
  dplyr::select(Diff_BismHI) %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

CoralPlot <- ggplot(data = Coral_long, aes(x = Value, fill = Variable)) +
  geom_density(aes(y = after_stat(count)), alpha = .2) +
  theme_classic() +
  ggtitle("Coral")+
  labs(x = "Bismark - HISAT\n(% methylation per base)", y = "", fill = "", tag = "F")+
  scale_fill_manual(values=c("skyblue"))+
  theme(legend.position = "none", plot.tag = element_text(face = "bold"), text=element_text(size=15), axis.title.y = element_text(face = "bold", margin = margin(r = -5)), axis.title.x = element_text(face = "bold"), legend.key.spacing.y = unit(0.3, "cm"))
CoralPlot

Stickle + CichPlot + GTPlot + UrchinPlot + SBPlot + CoralPlot
