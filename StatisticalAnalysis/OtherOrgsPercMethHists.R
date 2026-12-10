# Percent Methylation Histograms 


# Cichlid RRBS ------------------------------------------------------------


### Biscuit -----------------------------------------------------------------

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

### BSBolt -----------------------------------------------------------------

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


### Bismark Local -----------------------------------------------------------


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


### Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/Local/Cichlid/RRBS")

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


### BWA Meth ----------------------------------------------------------------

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

getMethylationStats(BWAMeth[[1]],plot=TRUE,both.strands=FALSE)

### HISAT ----------------------------------------------------------------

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


### Extract Percent Methylation -------------------------------------------------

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


### Percent Methylation Histograms ------------------------------------------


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



# Urchin RRBS ------------------------------------------------------------


### Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Urchin")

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

### BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/Urchin")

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


### Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/Urchin")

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


### Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/Urchin")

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


### BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth/Urchin")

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



### HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Urchin")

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


### Extract Percent Methylation -------------------------------------------------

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


### Percent Methylation Histograms ------------------------------------------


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

# Percent Methylation Histograms 


# Great Tit RRBS ------------------------------------------------------------


### Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/GreatTit")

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

### BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/GreatTit")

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


### Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/GreatTit")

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


### Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/GreatTit")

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


### BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth/GreatTit")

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



### HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/GreatTit")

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


### Extract Percent Methylation -------------------------------------------------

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


### Percent Methylation Histograms ------------------------------------------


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

# Cichlid WGBS ------------------------------------------------------------


### Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Ciclids/WGBS")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR14475419_CpG.methylKit")

Biscuit=methRead(file.list.10,
                 sample.id=list("SRR14475419"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

### BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/Cichlid/WGBS")

# List of methylation files. Min depth 5, SNP filtered with Biscuit
file.list.10 <- list("SRR14475419_CpG.methylKit")

BSB=methRead(file.list.10,
             sample.id=list("SRR14475419"),
             pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
             assembly="StickleGeneAnnotations",
             treatment=c(1),
             context="CpG",
             mincov = 10
)


### Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/Cichlid/WGBS")

# Set file.list of samples
file.list.10=list("SRR14475419_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
BL <- methRead(file.list.10,
               sample.id=list("SRR14475419"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)


### Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/Cichlid/WGBS")

# Set file.list of samples
file.list.10=list("SRR14475419_CpG.methylKit")

# read the files to a methylRawList object: myobj, min coverage of 10
Bism <- methRead(file.list.10,
                 sample.id=list("SRR14475419"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)


### BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth/Cichlid/WGBS")

# import samples
file.list=list("SRR14475419_CpG.methylKit")

BWAMeth=methRead(file.list,
                 sample.id=list("SRR14475419"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)


getMethylationStats(BWAMeth[[1]],plot=TRUE,both.strands=FALSE)


### HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Cichlid/WGBS")

# import samples
file.list=list("SRR14475419_CpG.methylKit")

HISAT=methRead(file.list,
               sample.id=list("SRR14475419"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)

getMethylationStats(HISAT[[1]],plot=TRUE,both.strands=FALSE)

### Extract Percent Methylation -------------------------------------------------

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


### Percent Methylation Histograms ------------------------------------------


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

# Stickbug ------------------------------------------------------------


### Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Stickbug")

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

### BSBolt -----------------------------------------------------------------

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

getMethylationStats(BSB[[1]],plot=TRUE,both.strands=FALSE)


### Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/Stickbug")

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


### Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/Stickbug")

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


### BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/bwameth/Stickbug")

# import samples
file.list=list("SRR25777311_CpG.methylKit")

BWAMeth=methRead(file.list,
                 sample.id=list("SRR25777311"),
                 pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
                 assembly="StickleGeneAnnotations",
                 treatment=c(1),
                 context="CpG",
                 mincov = 10
)

getMethylationStats(BWAMeth[[1]],plot=TRUE,both.strands=FALSE)


### HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Stickbug")

# import samples
file.list=list("SRR25777311_CpG.methylKit")

HISAT=methRead(file.list,
               sample.id=list("SRR25777311"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)

getMethylationStats(HISAT[[1]],plot=TRUE,both.strands=FALSE)


### Extract Percent Methylation -------------------------------------------------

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


### Percent Methylation Histograms ------------------------------------------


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


# Coral ------------------------------------------------------------


### Biscuit -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/Biscuit/Coral")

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

### BSBolt -----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/BSBolt/Coral")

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


### Bismark Local -----------------------------------------------------------


setwd("/home/ekerns/MethylMethods/Bismark/Local/Coral")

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


### Bismark -----------------------------------------------------------------



setwd("/home/ekerns/MethylMethods/Bismark/Coral")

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


### BWA Meth ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Coral")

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



### HISAT ----------------------------------------------------------------

setwd("/home/ekerns/MethylMethods/HISAT/Coral")

# import samples
file.list=list("SRR27908752_CpG.methylKit")

HISAT=methRead(file.list,
               sample.id=list("SRR27908752"),
               pipeline = list(fraction = FALSE, chr.col = 1, start.col = 3, end.col = 3, coverage.col = 5, strand.col = 4, freqC.col=6),
               assembly="StickleGeneAnnotations",
               treatment=c(1),
               context="CpG",
               mincov = 10
)

getMethylationStats(HISAT[[1]],plot=TRUE,both.strands=FALSE)


### Extract Percent Methylation -------------------------------------------------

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


### Percent Methylation Histograms ------------------------------------------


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


# Stickleback WGBS ------------------------------------------------------------


### Biscuit -----------------------------------------------------------------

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

### BSBolt -----------------------------------------------------------------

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


### Bismark Local -----------------------------------------------------------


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


### Bismark -----------------------------------------------------------------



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


### BWA Meth ----------------------------------------------------------------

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



### HISAT ----------------------------------------------------------------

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


### Extract Percent Methylation -------------------------------------------------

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


### Percent Methylation Histograms ------------------------------------------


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
