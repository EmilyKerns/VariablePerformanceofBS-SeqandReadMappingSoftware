# Figure 4

library(methylKit)

# Biscuit -----------------------------------------------------------------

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

# BSBolt -----------------------------------------------------------------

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


# Bismark Local -----------------------------------------------------------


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


# Bismark -----------------------------------------------------------------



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


# BWA Meth ----------------------------------------------------------------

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



# HISAT ----------------------------------------------------------------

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


# Extract Percent Methylation -------------------------------------------------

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

nrow(Bisc)    #531361
nrow(Bolt)    #468048
nrow(BismL)   #3886
nrow(Bismark) #421128
nrow(BWA)     #187154
nrow(HISAT)   #440071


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


# Percent Methylation Histograms ------------------------------------------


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



## Supplemental Figures
# Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Stickle/MethylDackel")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("CG_22_WK_003_R1_CpG.methylKit")

Biscuit=methRead(file.list.10,
                 sample.id=list("CG_22_WK_003"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

# BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/MethylDackel")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("CG_22_WK_003_output_sorted_CpG.methylKit")

BSB=methRead(file.list.10,
             sample.id=list("CG_22_WK_003"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


# Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/MethylDackel")

# Set file.list of samples
file.list.10=list("CG_22_WK_003_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
BL <- methRead(file.list.10,
               sample.id=list("CG_22_WK_003"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


# Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/MethylDackel")

# Set file.list of samples
file.list.10=list("CG_22_WK_003_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
Bism <- methRead(file.list.10,
                 sample.id=list("CG_22_WK_003"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)


# BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth")

# import samples
file.list=list("CG_22_WK_003_CpG.methylKit")

BWAMeth=methRead(file.list,
                 sample.id=list("RRBS_CG_WK_003"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

getMethylationStats(BWAMeth[[1]], plot=FALSE, both.strands=FALSE)


# HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Stickle")

# import samples
file.list=list("CG_22_WK_003_CpG.methylKit")

HISAT=methRead(file.list,
               sample.id=list("RRBS_CG_WK_003"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


# Extract Percent Methylation -------------------------------------------------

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

nrow(Bisc)    #413534
nrow(Bolt)    #357390
nrow(BismL)   #467096
nrow(Bismark) #339944
nrow(BWA)     #151022
nrow(HISAT)   #348997


Bisc_summary <- Bisc %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bisc_summary
# mean_depth n_sites sd_depth
# 1  16.71993  413534 15.38596

Bolt_summary <- Bolt %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bolt_summary
# mean_depth n_sites sd_depth
# 1  16.15936  357390 26.10842

BismL_summary <- BismL %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BismL_summary
# mean_depth n_sites sd_depth
# 1   16.37399  467096 16.50807

Bismark_summary <- Bismark %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bismark_summary
# mean_depth n_sites sd_depth
# 1    16.18349  339944 15.60252

BWA_summary <- BWA %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BWA_summary
# mean_depth n_sites sd_depth
# 1 13.90341  151022 28.17861

HISAT_summary <- HISAT %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
HISAT_summary
# mean_depth n_sites sd_depth
# 1  16.7442  348997 17.24349


# Percent Methylation Histograms ------------------------------------------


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



# WT_002 ------------------------------------------------------------------

# Figure 4

# Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Stickle/MethylDackel")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("CG_22_WT_002_R1_CpG.methylKit")

Biscuit=methRead(file.list.10,
                 sample.id=list("CG_22_WT_002"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

# BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/MethylDackel")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("CG_22_WT_002_output_sorted_CpG.methylKit")

BSB=methRead(file.list.10,
             sample.id=list("CG_22_WT_002"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


# Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/MethylDackel")

# Set file.list of samples
file.list.10=list("CG_22_WT_002_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
BL <- methRead(file.list.10,
               sample.id=list("CG_22_WT_002"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)



# Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/MethylDackel")

# Set file.list of samples
file.list.10=list("CG_22_WT_002_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
Bism <- methRead(file.list.10,
                 sample.id=list("CG_22_WT_002"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)


# BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth")

# import samples
file.list=list("CG_22_WT_002_CpG.methylKit")

BWAMeth=methRead(file.list,
                 sample.id=list("RRBS_CG_WT_002"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

getMethylationStats(BWAMeth[[1]], plot=FALSE, both.strands=FALSE)

# HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Stickle")

# import samples
file.list=list("CG_22_WT_002_CpG.methylKit")

HISAT=methRead(file.list,
               sample.id=list("RRBS_CG_WT_002"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


# Extract Percent Methylation -------------------------------------------------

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

nrow(Bisc)    #334194
nrow(Bolt)    #270103
nrow(BismL)   #332852
nrow(Bismark) #230298
nrow(BWA)     #59934
nrow(HISAT)   #271699


Bisc_summary <- Bisc %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bisc_summary
# mean_depth n_sites sd_depth
# 1  13.9496  334194 19.16087

Bolt_summary <- Bolt %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bolt_summary
# mean_depth n_sites sd_depth
# 1  13.90546  270103 27.44397

BismL_summary <- BismL %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BismL_summary
# mean_depth n_sites sd_depth
# 1    13.98704  332852 22.76035

Bismark_summary <- Bismark %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bismark_summary
# mean_depth n_sites sd_depth
# 1     13.77073  230298 18.52578

BWA_summary <- BWA %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BWA_summary
# mean_depth n_sites sd_depth
# 1  14.79726   59934 40.86631

HISAT_summary <- HISAT %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
HISAT_summary
# mean_depth n_sites sd_depth
# 1   14.0025  271699 20.21938


# Percent Methylation Histograms ------------------------------------------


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


# WT_004 ------------------------------------------------------------------


# Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Stickle/MethylDackel")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("CG_22_WT_004_R1_CpG.methylKit")

Biscuit=methRead(file.list.10,
                 sample.id=list("CG_22_WT_004"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

# BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/MethylDackel")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("CG_22_WT_004_output_sorted_CpG.methylKit")

BSB=methRead(file.list.10,
             sample.id=list("CG_22_WT_004"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


# Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/MethylDackel")

# Set file.list of samples
file.list.10=list("CG_22_WT_004_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
BL <- methRead(file.list.10,
               sample.id=list("CG_22_WT_004"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)



# Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/MethylDackel")

# Set file.list of samples
file.list.10=list("CG_22_WT_004_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
Bism <- methRead(file.list.10,
                 sample.id=list("CG_22_WT_004"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)


# BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth")

# import samples
file.list=list("CG_22_WT_004_CpG.methylKit")

BWAMeth=methRead(file.list,
                 sample.id=list("RRBS_CG_WT_004"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

getMethylationStats(BWAMeth[[1]], plot=FALSE, both.strands=FALSE)

# HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Stickle")

# import samples
file.list=list("CG_22_WT_004_CpG.methylKit")

HISAT=methRead(file.list,
               sample.id=list("RRBS_CG_WT_004"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)

# HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Stickle")

# import samples
file.list=list("CG_22_WT_002_CpG.methylKit")

HISAT=methRead(file.list,
               sample.id=list("RRBS_CG_WT_002"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


# Extract Percent Methylation -------------------------------------------------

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

nrow(Bisc)    #419447
nrow(Bolt)    #362273
nrow(BismL)   #475945
nrow(Bismark) #334014
nrow(BWA)     #131337
nrow(HISAT)   #271699


Bisc_summary <- Bisc %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bisc_summary
# mean_depth n_sites sd_depth
# 1  15.76565  419447 17.03864

Bolt_summary <- Bolt %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bolt_summary
# mean_depth n_sites sd_depth
# 1 15.30886  362273 20.22981

BismL_summary <- BismL %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BismL_summary
# mean_depth n_sites sd_depth
# 1    15.55923  475945 19.56881

Bismark_summary <- Bismark %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
Bismark_summary
# mean_depth n_sites sd_depth
# 1  15.31156  334014  15.5905

BWA_summary <- BWA %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
BWA_summary
# mean_depth n_sites sd_depth
# 1 13.72617  131337 24.71423

HISAT_summary <- HISAT %>%
  dplyr::summarise(mean_depth = mean(coverage), 
                   n_sites = n(), 
                   sd_depth = sd(coverage))
HISAT_summary
# mean_depth n_sites sd_depth
# 1  14.0025  271699 20.21938


# Percent Methylation Histograms ------------------------------------------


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
