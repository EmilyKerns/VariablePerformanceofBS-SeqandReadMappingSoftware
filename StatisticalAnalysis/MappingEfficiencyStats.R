### Analyze variation in mapping efficiency for each alignment method

## RRBS
# Threespine stickleback, Gasterosteus aculeatus (this study)
# Cichlid, Astatotilapia calliptera (Vernaz et al., 2021)
# Great Tit, Parus major (Viitaniemi et al., 2019)
# Sea Urchin, Strongylocentrotus purpuratus (Bogan et al., 2023)

## WGBS
# Threespine stickleback, Gasterosteus aculeatus (this study)
# Cichlid, Astatotilapia calliptera (Vernaz et al., 2021)
# Coral, Acropora nana (Guerrero & Bay, 2024)
# Stick Insects, Timema cristinae (de Carvalho et al., 2023)

library(rstatix)


# RRBS --------------------------------------------------------------




## All --------------------------------------------------------------



setwd("/home/ekerns/MethylMethods")

dat <- read_excel("QCStats_1.xlsx", sheet = "BamtoolsStats")
{
dat <- filter(dat, !AlignmentMethod == "bwa mem")

dat$PercentFailedQC[is.na(dat$PercentFailedQC)] <- 0

dat$PercMappedErr <- dat$PercentMapped - dat$PercentFailedQC

dat$AlignmentMethod <- factor(dat$AlignmentMethod, levels = c("Bismark","BismarkLocal","BisulfiteBolt", "Biscuit", "BWA meth", "HISAT_3N"))
}

summary <- dat %>%
  group_by(AlignmentMethod) %>%
  dplyr::summarise(
    n = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    median = median(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE),
    se = (sd(PercMappedErr, na.rm = TRUE))/(sqrt(n())),
    min = min(PercMappedErr, na.rm = TRUE),
    max = max(PercMappedErr, na.rm = TRUE)
  )
print(summary, n = Inf)
# Organism    AlignmentMethod     n  mean median       sd       se   min   max
# Cichlid     Bismark            35 0.842  0.844 0.0156   0.00264  0.801 0.864
# Cichlid     BismarkLocal       35 0.852  0.855 0.0156   0.00264  0.812 0.874
# Cichlid     BisulfiteBolt      35 0.882  0.885 0.0131   0.00222  0.847 0.899
# Cichlid     Biscuit            35 0.995  0.996 0.00103  0.000174 0.992 0.997
# Cichlid     BWA meth           35 0.987  0.989 0.00564  0.000953 0.967 0.994
# Cichlid     HISAT_3N           35 0.990  0.990 0.000925 0.000156 0.988 0.991
# Great Tit   Bismark           112 0.367  0.483 0.191    0.0181   0.047 0.593
# Great Tit   BismarkLocal      112 0.813  0.812 0.0238   0.00225  0.745 0.894
# Great Tit   BisulfiteBolt     112 0.930  0.941 0.0258   0.00244  0.865 0.960
# Great Tit   Biscuit           112 0.716  0.733 0.0912   0.00862  0.454 0.838
# Great Tit   BWA meth          112 0.636  0.653 0.0737   0.00697  0.454 0.763
# Great Tit   HISAT_3N          112 0.590  0.581 0.0515   0.00487  0.483 0.671
# Sea Urchin  Bismark            12 0.374  0.374 0.00619  0.00179  0.363 0.383
# Sea Urchin  BismarkLocal       12 0.654  0.655 0.00252  0.000726 0.648 0.658
# Sea Urchin  BisulfiteBolt      12 0.837  0.837 0.00308  0.000890 0.832 0.842
# Sea Urchin  Biscuit            12 0.977  0.977 0.00361  0.00104  0.969 0.981
# Sea Urchin  BWA meth           12 0.931  0.931 0.00490  0.00142  0.921 0.938
# Sea Urchin  HISAT_3N           12 0.842  0.842 0.00326  0.000942 0.836 0.846
# Stickleback Bismark            34 0.544  0.560 0.0435   0.00746  0.419 0.611
# Stickleback BismarkLocal       34 0.651  0.667 0.0547   0.00938  0.518 0.74 
# Stickleback BisulfiteBolt      34 0.798  0.810 0.0438   0.00752  0.708 0.861
# Stickleback Biscuit            34 0.980  0.981 0.00415  0.000711 0.969 0.987
# Stickleback BWA meth           34 0.853  0.844 0.0323   0.00553  0.802 0.909
# Stickleback HISAT_3N           34 0.934  0.934 0.0113   0.00194  0.911 0.955


# AlignmentMethod     n  mean median     sd      se   min   max
# Bismark           193 0.501  0.517 0.234  0.0168  0.047 0.864
# BismarkLocal      193 0.781  0.809 0.0809 0.00583 0.518 0.894
# BisulfiteBolt     193 0.892  0.894 0.0579 0.00417 0.708 0.960
# Biscuit           193 0.846  0.825 0.150  0.0108  0.454 0.997
# BWA meth          193 0.765  0.719 0.158  0.0114  0.454 0.994
# HISAT_3N          193 0.806  0.915 0.181  0.0130  0.483 0.991

#### Does not meet assumption of normality, moving to Friedman test

dat_wide <- dat %>%
  dplyr::select(SampleID, AlignmentMethod, PercentMapped) %>%
  pivot_wider(names_from = AlignmentMethod, 
              values_from = PercentMapped)

dat_complete <- dat_wide %>%
  filter(complete.cases(.)) %>%  # Remove rows with any NAs
  pivot_longer(cols = -SampleID,
               names_to = "AlignmentMethod",
               values_to = "PercentMapped") %>%
  mutate(AlignmentMethod = factor(AlignmentMethod, 
                                  levels = c("Bismark", "BismarkLocal", 
                                             "BisulfiteBolt", "Biscuit", "BWA meth", "HISAT_3N")))

# Check how many complete samples you have
length(unique(dat_complete$SampleID))

## Friedman test
res.fried <- friedman_test(dat_complete, PercentMapped ~ AlignmentMethod |SampleID)
res.fried
# .y.               n statistic    df        p method       
# PercentMapped   118      301.     5 5.76e-63 Friedman test


dat_complete %>% friedman_effsize(PercentMapped ~ AlignmentMethod |SampleID)
# .y.               n effsize method    magnitude
# PercentMapped   118   0.510 Kendall W large     

# post hoc test
pwc <- dat_complete %>%
  wilcox_test(PercentMapped ~ AlignmentMethod, paired = TRUE, p.adjust.method = "bonferroni")
pwc
# .y.           group1        group2           n1    n2 statistic          p      p.adj p.adj.signif
# PercentMapped Bismark       BismarkLocal    118   118         0   3.83e-21    5.74e-20 ****        
# PercentMapped Bismark       BisulfiteBolt   118   118         0   4.26e-21    6.39e-20 ****        
# PercentMapped Bismark       Biscuit         118   118        38   1.12e-20    1.68e-19 ****        
# PercentMapped Bismark       BWA meth        118   118        38   1.12e-20    1.68e-19 ****        
# PercentMapped Bismark       HISAT_3N        118   118         0   4.26e-21    6.39e-20 ****        
# PercentMapped BismarkLocal  BisulfiteBolt   118   118         1   4.37e-21    6.56e-20 ****        
# PercentMapped BismarkLocal  Biscuit         118   118      1218   7.51e-10    1.13e- 8 ****        
# PercentMapped BismarkLocal  BWA meth        118   118      1735   1.87e- 6    2.81e- 5 ****        
# PercentMapped BismarkLocal  HISAT_3N        118   118      2592   1.37e- 2    2.05e- 1 ns          
# PercentMapped BisulfiteBolt Biscuit         118   118      3598   8.15e- 1    1   e+ 0 ns          
# PercentMapped BisulfiteBolt BWA meth        118   118      3825   3.99e- 1    1   e+ 0 ns          
# PercentMapped BisulfiteBolt HISAT_3N        118   118      3866   3.40e- 1    1   e+ 0 ns          
# PercentMapped Biscuit       BWA meth        118   118      4386   9.80e- 6    1.47e- 4 ***         
# PercentMapped Biscuit       HISAT_3N        118   118      6176   8.26e-13    1.24e-11 ****        
# PercentMapped BWA meth      HISAT_3N        118   118      5543   4.85e- 8    7.27e- 7 ****      


dat_complete %>% wilcox_effsize(PercentMapped ~ AlignmentMethod, paired = TRUE)
# .y.           group1        group2        effsize    n1    n2 magnitude
# PercentMapped Bismark       BismarkLocal   0.869    118   118 large    
# PercentMapped Bismark       BisulfiteBolt  0.868    118   118 large    
# PercentMapped Bismark       Biscuit        0.858    118   118 large    
# PercentMapped Bismark       BWA meth       0.858    118   118 large    
# PercentMapped Bismark       HISAT_3N       0.868    118   118 large    
# PercentMapped BismarkLocal  BisulfiteBolt  0.868    118   118 large    
# PercentMapped BismarkLocal  Biscuit        0.567    118   118 large    
# PercentMapped BismarkLocal  BWA meth       0.439    118   118 moderate 
# PercentMapped BismarkLocal  HISAT_3N       0.227    118   118 small    
# PercentMapped BisulfiteBolt Biscuit        0.0216   118   118 small    
# PercentMapped BisulfiteBolt BWA meth       0.0777   118   118 small    
# PercentMapped BisulfiteBolt HISAT_3N       0.0879   118   118 small    
# PercentMapped Biscuit       BWA meth       0.406    118   118 moderate 
# PercentMapped Biscuit       HISAT_3N       0.659    118   118 large    
# PercentMapped BWA meth      HISAT_3N       0.502    118   118 large    


## Threesping stickleback --------------------------------------------------


stickle <- dat %>% 
  filter(Organism == "Stickleback")


summary <- stickle %>%
  group_by(Batch, AlignmentMethod) %>%
  dplyr::summarise(
    n = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    median = median(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE),
    se = (sd(PercMappedErr, na.rm = TRUE))/(sqrt(n())),
    min = min(PercMappedErr, na.rm = TRUE),
    max = max(PercMappedErr, na.rm = TRUE)
  )
summary
# Batch AlignmentMethod     n  mean median      sd       se   min   max
#   1   Bismark            22 0.545  0.560 0.0447  0.00952  0.419 0.611
#   1   BismarkLocal       22 0.668  0.683 0.0523  0.0111   0.518 0.74 
#   1   BisulfiteBolt      22 0.825  0.831 0.0253  0.00539  0.765 0.861
#   1   Biscuit            22 0.982  0.983 0.00268 0.000571 0.977 0.987
#   1   BWA meth           22 0.832  0.833 0.0156  0.00333  0.802 0.863
#   1   HISAT_3N           22 0.932  0.933 0.0111  0.00236  0.911 0.955
#   2   Bismark            12 0.542  0.556 0.0431  0.0124   0.466 0.589
#   2   BismarkLocal       12 0.618  0.625 0.0478  0.0138   0.546 0.676
#   2   BisulfiteBolt      12 0.749  0.751 0.0211  0.00608  0.708 0.787
#   2   Biscuit            12 0.976  0.977 0.00343 0.000991 0.969 0.980
#   2   BWA meth           12 0.892  0.893 0.0122  0.00351  0.870 0.909
#   2   HISAT_3N           12 0.937  0.934 0.0121  0.00350  0.924 0.955


stickle_wide <- stickle %>%
  dplyr::select(SampleID, AlignmentMethod, PercMappedErr) %>%
  pivot_wider(names_from = AlignmentMethod, 
              values_from = PercMappedErr)

stickle_complete <- stickle_wide %>%
  filter(complete.cases(.)) %>%  # Remove rows with any NAs
  pivot_longer(cols = -SampleID,
               names_to = "AlignmentMethod",
               values_to = "PercMappedErr") %>%
  mutate(AlignmentMethod = factor(AlignmentMethod, 
                                  levels = c("Bismark", "BismarkLocal", 
                                             "BisulfiteBolt", "Biscuit", "BWA meth", "HISAT_3N")))


## Friedman test
res.fried <- friedman_test(stickle_complete, PercMappedErr ~ AlignmentMethod |SampleID)
res.fried
#     .y.               n statistic    df          p  method     
#   PercMappedErr    34      166.     5 4.67e-34 Friedman test

stickle_complete %>% friedman_effsize(PercMappedErr ~ AlignmentMethod |SampleID)
#     .y.               n   effsize   method      magnitude
#     PercMappedErr    34   0.978 Kendall W large          

# post hoc test
pwc <- stickle_complete %>%
  wilcox_test(PercMappedErr ~ AlignmentMethod, paired = TRUE, p.adjust.method = "bonferroni")
pwc
#    .y.           group1        group2           n1    n2 statistic        p         p.adj p.adj.signif
#   PercMappedErr Bismark       BismarkLocal     34    34         0 3.81e- 7 0.00000571    ****        
#   PercMappedErr Bismark       BisulfiteBolt    34    34         0 1.16e-10 0.00000000175 ****        
#   PercMappedErr Bismark       Biscuit          34    34         0 1.16e-10 0.00000000175 ****        
#   PercMappedErr Bismark       BWA meth         34    34         0 1.16e-10 0.00000000175 ****        
#   PercMappedErr Bismark       HISAT_3N         34    34         0 1.16e-10 0.00000000175 ****        
#   PercMappedErr BismarkLocal  BisulfiteBolt    34    34         0 1.16e-10 0.00000000175 ****        
#   PercMappedErr BismarkLocal  Biscuit          34    34         0 1.16e-10 0.00000000175 ****        
#   PercMappedErr BismarkLocal  BWA meth         34    34         0 1.16e-10 0.00000000175 ****        
#   PercMappedErr BismarkLocal  HISAT_3N         34    34         0 1.16e-10 0.00000000175 ****        
#   PercMappedErr BisulfiteBolt Biscuit          34    34         0 1.16e-10 0.00000000175 ****        
#   PercMappedErr BisulfiteBolt BWA meth         34    34       106 6.76e- 4 0.0101        *           
#   PercMappedErr BisulfiteBolt HISAT_3N         34    34         0 1.16e-10 0.00000000175 ****        
#   PercMappedErr Biscuit       BWA meth         34    34       595 1.16e-10 0.00000000175 ****        
#   PercMappedErr Biscuit       HISAT_3N         34    34       595 1.16e-10 0.00000000175 ****        
#   PercMappedErr BWA meth      HISAT_3N         34    34         0 1.16e-10 0.00000000175 ****      

stickle_complete %>% wilcox_effsize(PercMappedErr ~ AlignmentMethod, paired = TRUE)
#  .y.           group1        group2        effsize    n1    n2 magnitude
# PercMappedErr Bismark       BismarkLocal    0.872    34    34 large    
# PercMappedErr Bismark       BisulfiteBolt   0.872    34    34 large    
# PercMappedErr Bismark       Biscuit         0.872    34    34 large    
# PercMappedErr Bismark       BWA meth        0.872    34    34 large    
# PercMappedErr Bismark       HISAT_3N        0.872    34    34 large    
# PercMappedErr BismarkLocal  BisulfiteBolt   0.872    34    34 large    
# PercMappedErr BismarkLocal  Biscuit         0.872    34    34 large    
# PercMappedErr BismarkLocal  BWA meth        0.872    34    34 large    
# PercMappedErr BismarkLocal  HISAT_3N        0.872    34    34 large    
# PercMappedErr BisulfiteBolt Biscuit         0.872    34    34 large    
# PercMappedErr BisulfiteBolt BWA meth        0.561    34    34 large    
# PercMappedErr BisulfiteBolt HISAT_3N        0.872    34    34 large    
# PercMappedErr Biscuit       BWA meth        0.872    34    34 large    
# PercMappedErr Biscuit       HISAT_3N        0.872    34    34 large    
# PercMappedErr BWA meth      HISAT_3N        0.872    34    34 large    

kruskal.test(PercMappedErr ~ Batch, data = stickle)
# data:  PercMappedErr by Batch
# Kruskal-Wallis chi-squared = 0.30082, df = 1, p-value = 0.5834


## Cichlid --------------------------------------------------


cich <- dat %>% 
  filter(Organism == "Cichlid") %>% 
  dplyr::select("AlignmentMethod", "PercentMapped", "Batch", "Population", "Environment", "SampleID")


cich_wide <- cich %>%
  dplyr::select(SampleID, AlignmentMethod, PercentMapped) %>%
  pivot_wider(names_from = AlignmentMethod, 
              values_from = PercentMapped)

cich_complete <- cich_wide %>%
  filter(complete.cases(.)) %>%  # Remove rows with any NAs
  pivot_longer(cols = -SampleID,
               names_to = "AlignmentMethod",
               values_to = "PercentMapped") %>%
  mutate(AlignmentMethod = factor(AlignmentMethod, 
                                  levels = c("Bismark", "BismarkLocal", 
                                             "BisulfiteBolt", "Biscuit", "BWA meth", "HISAT_3N")))

## Friedman test
res.fried <- friedman_test(cich_complete, PercentMapped ~ AlignmentMethod |SampleID)
res.fried
#         .y.               n    statistic     df         p   method       
#   PercentMapped    33      160.     5 9.51e-33 Friedman test

cich_complete %>% friedman_effsize(PercentMapped ~ AlignmentMethod |SampleID)
#     .y.               n   effsize   method      magnitude
#   PercentMapped    33   0.970 Kendall W large

# post hoc test
pwc <- cich_complete %>%
  wilcox_test(PercentMapped ~ AlignmentMethod, paired = TRUE, p.adjust.method = "bonferroni")
pwc
# .y.           group1        group2           n1    n2 statistic        p         p.adj p.adj.signif
# PercentMapped Bismark       BismarkLocal     33    33         0 1.24e- 7 0.00000186    ****        
# PercentMapped Bismark       BisulfiteBolt    33    33         0 2.33e-10 0.00000000349 ****        
# PercentMapped Bismark       Biscuit          33    33         0 2.33e-10 0.00000000349 ****        
# PercentMapped Bismark       BWA meth         33    33         0 2.33e-10 0.00000000349 ****        
# PercentMapped Bismark       HISAT_3N         33    33         0 2.33e-10 0.00000000349 ****        
# PercentMapped BismarkLocal  BisulfiteBolt    33    33         1 4.66e-10 0.00000000698 ****        
# PercentMapped BismarkLocal  Biscuit          33    33         0 2.33e-10 0.00000000349 ****        
# PercentMapped BismarkLocal  BWA meth         33    33         0 2.33e-10 0.00000000349 ****        
# PercentMapped BismarkLocal  HISAT_3N         33    33         0 2.33e-10 0.00000000349 ****        
# PercentMapped BisulfiteBolt Biscuit          33    33         0 2.33e-10 0.00000000349 ****        
# PercentMapped BisulfiteBolt BWA meth         33    33         0 2.33e-10 0.00000000349 ****        
# PercentMapped BisulfiteBolt HISAT_3N         33    33         0 2.33e-10 0.00000000349 ****        
# PercentMapped Biscuit       BWA meth         33    33       561 2.33e-10 0.00000000349 ****        
# PercentMapped Biscuit       HISAT_3N         33    33       561 2.33e-10 0.00000000349 ****        
# PercentMapped BWA meth      HISAT_3N         33    33       139 1.04e- 2 0.156         ns          

cich_complete %>% wilcox_effsize(PercentMapped ~ AlignmentMethod, paired = TRUE)
# .y.           group1        group2        effsize    n1    n2 magnitude
# PercentMapped Bismark       BismarkLocal    0.922    33    33 large    
# PercentMapped Bismark       BisulfiteBolt   0.872    33    33 large    
# PercentMapped Bismark       Biscuit         0.872    33    33 large    
# PercentMapped Bismark       BWA meth        0.872    33    33 large    
# PercentMapped Bismark       HISAT_3N        0.872    33    33 large    
# PercentMapped BismarkLocal  BisulfiteBolt   0.869    33    33 large    
# PercentMapped BismarkLocal  Biscuit         0.872    33    33 large    
# PercentMapped BismarkLocal  BWA meth        0.872    33    33 large    
# PercentMapped BismarkLocal  HISAT_3N        0.872    33    33 large    
# PercentMapped BisulfiteBolt Biscuit         0.872    33    33 large    
# PercentMapped BisulfiteBolt BWA meth        0.872    33    33 large    
# PercentMapped BisulfiteBolt HISAT_3N        0.872    33    33 large    
# PercentMapped Biscuit       BWA meth        0.872    33    33 large    
# PercentMapped Biscuit       HISAT_3N        0.872    33    33 large    
# PercentMapped BWA meth      HISAT_3N        0.440    33    33 moderate 




## Great Tit --------------------------------------------------


GT <- dat %>% 
  filter(Organism == "Great Tit") %>% 
  dplyr::select("AlignmentMethod", "PercentMapped", "Batch", "Population", "Environment", "SampleID")

GT_wide <- GT %>%
  dplyr::select(SampleID, AlignmentMethod, PercentMapped) %>%
  pivot_wider(names_from = AlignmentMethod, 
              values_from = PercentMapped)

GT_complete <- GT_wide %>%
  filter(complete.cases(.)) %>%  # Remove rows with any NAs
  pivot_longer(cols = -SampleID,
               names_to = "AlignmentMethod",
               values_to = "PercentMapped") %>%
  mutate(AlignmentMethod = factor(AlignmentMethod, 
                                  levels = c("Bismark", "BismarkLocal", 
                                             "BisulfiteBolt", "Biscuit", "BWA meth", "HISAT_3N")))

## Friedman test
res.fried <- friedman_test(GT_complete, PercentMapped ~ AlignmentMethod |SampleID)
res.fried
#     .y.               n statistic    df         p     method       
#   1 PercentMapped    39      167.     5 2.91e-34 Friedman test

GT_complete %>% friedman_effsize(PercentMapped ~ AlignmentMethod |SampleID)
# .y.                   n   effsize   method      magnitude
#   1 PercentMapped    39   0.857 Kendall W large 

# post hoc test
pwc <- GT_complete %>%
  wilcox_test(PercentMapped ~ AlignmentMethod, paired = TRUE, p.adjust.method = "bonferroni")
pwc
#     .y.           group1        group2           n1    n2 statistic        p    p.adj p.adj.signif
#   PercentMapped Bismark       BismarkLocal     39    39         0 5.46e- 8 8.19e- 7 ****        
#   PercentMapped Bismark       BisulfiteBolt    39    39         0 3.64e-12 5.46e-11 ****        
#   PercentMapped Bismark       Biscuit          39    39        38 9.33e- 7 1.40e- 5 ****        
#   PercentMapped Bismark       BWA meth         39    39        38 2.40e- 8 3.60e- 7 ****        
#   PercentMapped Bismark       HISAT_3N         39    39         0 3.64e-12 5.46e-11 ****        
#   PercentMapped BismarkLocal  BisulfiteBolt    39    39         0 3.64e-12 5.46e-11 ****        
#   PercentMapped BismarkLocal  Biscuit          39    39       780 3.64e-12 5.46e-11 ****        
#   PercentMapped BismarkLocal  BWA meth         39    39       780 3.64e-12 5.46e-11 ****        
#   PercentMapped BismarkLocal  HISAT_3N         39    39       780 3.64e-12 5.46e-11 ****        
#   PercentMapped BisulfiteBolt Biscuit          39    39       780 3.64e-12 5.46e-11 ****        
#   PercentMapped BisulfiteBolt BWA meth         39    39       780 3.64e-12 5.46e-11 ****        
#   PercentMapped BisulfiteBolt HISAT_3N         39    39       780 3.64e-12 5.46e-11 ****        
#   PercentMapped Biscuit       BWA meth         39    39       435 2.70e- 6 4.05e- 5 ****        
#   PercentMapped Biscuit       HISAT_3N         39    39       653 1.20e- 4 1.80e- 3 **          
#   PercentMapped BWA meth      HISAT_3N         39    39       491 1.62e- 1 1   e+ 0 ns      

GT_complete %>% wilcox_effsize(PercentMapped ~ AlignmentMethod, paired = TRUE)
#    .y.           group1        group2        effsize    n1    n2 magnitude
# PercentMapped Bismark       BismarkLocal    0.872    39    39 large    
# PercentMapped Bismark       BisulfiteBolt   0.871    39    39 large    
# PercentMapped Bismark       Biscuit         0.787    39    39 large    
# PercentMapped Bismark       BWA meth        0.787    39    39 large    
# PercentMapped Bismark       HISAT_3N        0.871    39    39 large    
# PercentMapped BismarkLocal  BisulfiteBolt   0.871    39    39 large    
# PercentMapped BismarkLocal  Biscuit         0.871    39    39 large    
# PercentMapped BismarkLocal  BWA meth        0.871    39    39 large    
# PercentMapped BismarkLocal  HISAT_3N        0.871    39    39 large    
# PercentMapped BisulfiteBolt Biscuit         0.871    39    39 large    
# PercentMapped BisulfiteBolt BWA meth        0.871    39    39 large    
# PercentMapped BisulfiteBolt HISAT_3N        0.871    39    39 large    
# PercentMapped Biscuit       BWA meth        0.818    39    39 large    
# PercentMapped Biscuit       HISAT_3N        0.588    39    39 large    
# PercentMapped BWA meth      HISAT_3N        0.226    39    39 small    


## Urchin --------------------------------------------------


Urch <- dat %>% 
  filter(Organism == "Sea Urchin") %>% 
  dplyr::select("AlignmentMethod", "PercentMapped", "Batch", "Population", "Environment", "SampleID")


Urch_wide <- Urch %>%
  dplyr::select(SampleID, AlignmentMethod, PercentMapped) %>%
  pivot_wider(names_from = AlignmentMethod, 
              values_from = PercentMapped)

Urch_complete <- Urch_wide %>%
  filter(complete.cases(.)) %>%  # Remove rows with any NAs
  pivot_longer(cols = -SampleID,
               names_to = "AlignmentMethod",
               values_to = "PercentMapped") %>%
  mutate(AlignmentMethod = factor(AlignmentMethod, 
                                  levels = c("Bismark", "BismarkLocal", 
                                             "BisulfiteBolt", "Biscuit", "BWA meth", "HISAT_3N")))

## Friedman test
res.fried <- friedman_test(Urch_complete, PercentMapped ~ AlignmentMethod |SampleID)
res.fried
#     .y.               n statistic    df        p method       
#   1 PercentMapped   12      58.5     5 2.51e-11 Friedman test

Urch_complete %>% friedman_effsize(PercentMapped ~ AlignmentMethod |SampleID)
#     .y.               n effsize method    magnitude
#   PercentMapped    12   0.975 Kendall W large 

# post hoc test
pwc <- Urch_complete %>%
  wilcox_test(PercentMapped ~ AlignmentMethod, paired = TRUE, p.adjust.method = "bonferroni")
pwc
# .y.           group1        group2           n1    n2 statistic        p   p.adj p.adj.signif
# PercentMapped Bismark       BismarkLocal     12    12         0 0.00250  0.0375  *           
# PercentMapped Bismark       BisulfiteBolt    12    12         0 0.000488 0.00732 **          
# PercentMapped Bismark       Biscuit          12    12         0 0.000488 0.00732 **          
# PercentMapped Bismark       BWA meth         12    12         0 0.000488 0.00732 **          
# PercentMapped Bismark       HISAT_3N         12    12         0 0.000488 0.00732 **          
# PercentMapped BismarkLocal  BisulfiteBolt    12    12         0 0.000488 0.00732 **          
# PercentMapped BismarkLocal  Biscuit          12    12         0 0.000488 0.00732 **          
# PercentMapped BismarkLocal  BWA meth         12    12         0 0.000488 0.00732 **          
# PercentMapped BismarkLocal  HISAT_3N         12    12         0 0.000488 0.00732 **          
# PercentMapped BisulfiteBolt Biscuit          12    12         0 0.000488 0.00732 **          
# PercentMapped BisulfiteBolt BWA meth         12    12         0 0.000488 0.00732 **          
# PercentMapped BisulfiteBolt HISAT_3N         12    12        16 0.0771   1       ns          
# PercentMapped Biscuit       BWA meth         12    12        78 0.000488 0.00732 **          
# PercentMapped Biscuit       HISAT_3N         12    12        78 0.000488 0.00732 **          
# PercentMapped BWA meth      HISAT_3N         12    12        78 0.000488 0.00732 **   

Urch_complete %>% wilcox_effsize(PercentMapped ~ AlignmentMethod, paired = TRUE)
# .y.           group1        group2        effsize    n1    n2 magnitude
# PercentMapped Bismark       BismarkLocal    0.884    12    12 large    
# PercentMapped Bismark       BisulfiteBolt   0.883    12    12 large    
# PercentMapped Bismark       Biscuit         0.883    12    12 large    
# PercentMapped Bismark       BWA meth        0.883    12    12 large    
# PercentMapped Bismark       HISAT_3N        0.883    12    12 large    
# PercentMapped BismarkLocal  BisulfiteBolt   0.883    12    12 large    
# PercentMapped BismarkLocal  Biscuit         0.883    12    12 large    
# PercentMapped BismarkLocal  BWA meth        0.883    12    12 large    
# PercentMapped BismarkLocal  HISAT_3N        0.883    12    12 large    
# PercentMapped BisulfiteBolt Biscuit         0.883    12    12 large    
# PercentMapped BisulfiteBolt BWA meth        0.883    12    12 large    
# PercentMapped BisulfiteBolt HISAT_3N        0.521    12    12 large    
# PercentMapped Biscuit       BWA meth        0.883    12    12 large    
# PercentMapped Biscuit       HISAT_3N        0.883    12    12 large    
# PercentMapped BWA meth      HISAT_3N        0.883    12    12 large  




# WGBS ------------------------------------------------------------


## All ---------------------------------------------------------------------


dat <- read_excel("QCStats_1.xlsx", sheet = "WBGSBamtoolsStats")
{
  dat <- filter(dat, !AlignmentMethod == "bwa mem")
  
  dat$PercentFailedQC[is.na(dat$PercentFailedQC)] <- 0
  
  dat$PercMappedErr <- dat$PercentMapped - dat$PercentFailedQC
  
  dat$AlignmentMethod <- factor(dat$AlignmentMethod, levels = c("Bismark","BismarkLocal","BisulfiteBolt", "Biscuit", "bwa meth", "HISAT_3N"))
}

summary <- dat %>%
  group_by(Organism, AlignmentMethod) %>%
  summarise(
    n = n(),
    mean = mean(PercMappedErr, na.rm = TRUE),
    median = median(PercMappedErr, na.rm = TRUE),
    sd = sd(PercMappedErr, na.rm = TRUE),
    se = (sd(PercMappedErr, na.rm = TRUE))/(sqrt(n())),
    min = min(PercMappedErr, na.rm = TRUE),
    max = max(PercMappedErr, na.rm = TRUE)
  )
print(summary, n = Inf)
# Organism    AlignmentMethod     n  mean median       sd       se   min   max
# Cichlid     Bismark             8 0.527  0.518 0.0210   0.00741  0.502 0.565
# Cichlid     BismarkLocal        8 0.770  0.767 0.0128   0.00452  0.755 0.797
# Cichlid     BisulfiteBolt       8 0.881  0.880 0.00447  0.00158  0.875 0.888
# Cichlid     Biscuit             8 0.997  0.997 0.000623 0.000220 0.996 0.998
# Cichlid     bwa meth            8 0.825  0.828 0.00972  0.00344  0.808 0.837
# Cichlid     HISAT_3N            8 0.807  0.803 0.0142   0.00504  0.785 0.831
# Coral       Bismark            48 0.207  0.210 0.0253   0.00365  0.04  0.223
# Coral       BismarkLocal       48 0.628  0.639 0.0689   0.00994  0.181 0.674
# Coral       BisulfiteBolt      48 0.940  0.940 0.0105   0.00151  0.917 0.987
# Coral       Biscuit            48 0.963  0.967 0.0159   0.00230  0.884 0.981
# Coral       bwa meth           48 0.598  0.596 0.0271   0.00391  0.509 0.687
# Coral       HISAT_3N           48 0.557  0.566 0.0587   0.00847  0.171 0.586
# StickInsect Bismark            24 0.415  0.417 0.0170   0.00347  0.372 0.451
# StickInsect BismarkLocal       24 0.769  0.774 0.0175   0.00357  0.72  0.785
# StickInsect BisulfiteBolt      24 0.934  0.931 0.00778  0.00159  0.926 0.948
# StickInsect Biscuit            24 0.984  0.987 0.00855  0.00174  0.954 0.990
# StickInsect bwa meth           24 0.864  0.870 0.0197   0.00403  0.804 0.886
# StickInsect HISAT_3N           24 0.701  0.705 0.0187   0.00381  0.653 0.739
# Stickleback Bismark             4 0.387  0.392 0.0124   0.00618  0.369 0.396
# Stickleback BismarkLocal        4 0.888  0.893 0.0153   0.00763  0.865 0.899
# Stickleback BisulfiteBolt       4 0.941  0.941 0.00117  0.000585 0.940 0.943
# Stickleback Biscuit             4 0.991  0.991 0.00125  0.000624 0.990 0.992
# Stickleback bwa meth            4 0.941  0.943 0.00463  0.00231  0.934 0.945
# Stickleback HISAT_3N            4 0.807  0.810 0.00598  0.00299  0.798 0.811


wgbs_wide <- dat %>%
  dplyr::select(SampleID, AlignmentMethod, PercentMapped) %>%
  pivot_wider(names_from = AlignmentMethod, 
              values_from = PercentMapped)

wgbs_complete <- wgbs_wide %>%
  filter(complete.cases(.)) %>%  
  pivot_longer(cols = -SampleID,
               names_to = "AlignmentMethod",
               values_to = "PercentMapped") %>%
  mutate(AlignmentMethod = factor(AlignmentMethod, 
                                  levels = c("Bismark", "BismarkLocal", 
                                             "BisulfiteBolt", "Biscuit", "bwa meth", "HISAT_3N"))) %>% 
  filter(!is.na(AlignmentMethod)) 
 

## Friedman test
res.fried <- friedman_test(wgbs_complete, PercentMapped ~ AlignmentMethod |SampleID)
res.fried
#     .y.               n statistic    df        p method       
#   1 PercentMapped    47      231.     5 6.81e-48 Friedman test

wgbs_complete %>% friedman_effsize(PercentMapped ~ AlignmentMethod |SampleID)
#     .y.               n effsize method    magnitude
#   1 PercentMapped   47   0.983 Kendall W large   

# post hoc test
pwc <- wgbs_complete %>%
  wilcox_test(PercentMapped ~ AlignmentMethod, paired = TRUE, p.adjust.method = "bonferroni")
pwc
#     .y.           group1        group2           n1    n2 statistic        p    p.adj p.adj.signif
#   PercentMapped Bismark       BismarkLocal     47    47         0 2.47e- 9 3.70e- 8 ****        
#   PercentMapped Bismark       BisulfiteBolt    47    47         0 1.42e-14 2.13e-13 ****        
#   PercentMapped Bismark       Biscuit          47    47         0 1.42e-14 2.13e-13 ****        
#   PercentMapped Bismark       bwa meth         47    47         0 1.42e-14 2.13e-13 ****        
#   PercentMapped Bismark       HISAT_3N         47    47         0 1.42e-14 2.13e-13 ****        
#   PercentMapped BismarkLocal  BisulfiteBolt    47    47         0 1.42e-14 2.13e-13 ****        
#   PercentMapped BismarkLocal  Biscuit          47    47         0 1.42e-14 2.13e-13 ****        
#   PercentMapped BismarkLocal  bwa meth         47    47         0 1.42e-14 2.13e-13 ****        
#   PercentMapped BismarkLocal  HISAT_3N         47    47      1098 2.89e-11 4.34e-10 ****        
#   PercentMapped BisulfiteBolt Biscuit          47    47        43 1.85e-10 2.77e- 9 ****        
#   PercentMapped BisulfiteBolt bwa meth         47    47         0 1.42e-14 2.13e-13 ****        
#   PercentMapped BisulfiteBolt HISAT_3N         47    47      1128 1.42e-14 2.13e-13 ****        
#   PercentMapped Biscuit       bwa meth         47    47         0 1.42e-14 2.13e-13 ****        
#   PercentMapped Biscuit       HISAT_3N         47    47      1128 1.42e-14 2.13e-13 ****        
#   PercentMapped bwa meth      HISAT_3N         47    47      1128 1.42e-14 2.13e-13 **** 

wgbs_complete %>% wilcox_effsize(PercentMapped ~ AlignmentMethod, paired = TRUE)
#   .y.           group1        group2        effsize    n1    n2 magnitude
# PercentMapped Bismark       BismarkLocal    0.871    47    47 large    
# PercentMapped Bismark       BisulfiteBolt   0.871    47    47 large    
# PercentMapped Bismark       Biscuit         0.871    47    47 large    
# PercentMapped Bismark       bwa meth        0.871    47    47 large    
# PercentMapped Bismark       HISAT_3N        0.871    47    47 large    
# PercentMapped BismarkLocal  BisulfiteBolt   0.871    47    47 large    
# PercentMapped BismarkLocal  Biscuit         0.871    47    47 large    
# PercentMapped BismarkLocal  bwa meth        0.871    47    47 large    
# PercentMapped BismarkLocal  HISAT_3N        0.824    47    47 large    
# PercentMapped BisulfiteBolt Biscuit         0.804    47    47 large    
# PercentMapped BisulfiteBolt bwa meth        0.871    47    47 large    
# PercentMapped BisulfiteBolt HISAT_3N        0.871    47    47 large    
# PercentMapped Biscuit       bwa meth        0.871    47    47 large    
# PercentMapped Biscuit       HISAT_3N        0.871    47    47 large    
# PercentMapped bwa meth      HISAT_3N        0.871    47    47 large



## Threespine Stickleback --------------------------------------------------------


stickle <- dat %>% 
  filter(Organism == "Stickleback")


stickle_wide <- stickle %>%
  dplyr::select(SampleID, AlignmentMethod, PercentMapped) %>%
  pivot_wider(names_from = AlignmentMethod, 
              values_from = PercentMapped)

stickle_complete <- stickle_wide %>%
  filter(complete.cases(.)) %>%  
  pivot_longer(cols = -SampleID,
               names_to = "AlignmentMethod",
               values_to = "PercentMapped") %>%
  mutate(AlignmentMethod = factor(AlignmentMethod, 
                                  levels = c("Bismark", "BismarkLocal", 
                                             "BisulfiteBolt", "Biscuit", "bwa meth", "HISAT_3N"))) %>% 
  filter(!is.na(AlignmentMethod)) 

## Friedman test
res.fried <- friedman_test(stickle_complete, PercentMapped ~ AlignmentMethod |SampleID)
res.fried
#     .y.               n statistic    df       p method       
#   1 PercentMapped     4        20     5 0.00125 Friedman test

stickle_complete %>% friedman_effsize(PercentMapped ~ AlignmentMethod |SampleID)
#     .y.               n effsize method    magnitude
#   1 PercentMapped    4       1 Kendall W large    

# post hoc test
pwc <- stickle_complete %>%
  wilcox_test(PercentMapped ~ AlignmentMethod, paired = TRUE, p.adjust.method = "bonferroni")
pwc
# .y.           group1        group2           n1    n2 statistic     p p.adj p.adj.signif
# PercentMapped Bismark       BismarkLocal      4     4         0 0.125     1 ns          
# PercentMapped Bismark       BisulfiteBolt     4     4         0 0.125     1 ns          
# PercentMapped Bismark       Biscuit           4     4         0 0.125     1 ns          
# PercentMapped Bismark       bwa meth          4     4         0 0.125     1 ns          
# PercentMapped Bismark       HISAT_3N          4     4         0 0.125     1 ns          
# PercentMapped BismarkLocal  BisulfiteBolt     4     4         0 0.125     1 ns          
# PercentMapped BismarkLocal  Biscuit           4     4         0 0.125     1 ns          
# PercentMapped BismarkLocal  bwa meth          4     4         0 0.125     1 ns          
# PercentMapped BismarkLocal  HISAT_3N          4     4        10 0.125     1 ns          
# PercentMapped BisulfiteBolt Biscuit           4     4         0 0.125     1 ns          
# PercentMapped BisulfiteBolt bwa meth          4     4         0 0.125     1 ns          
# PercentMapped BisulfiteBolt HISAT_3N          4     4        10 0.125     1 ns          
# PercentMapped Biscuit       bwa meth          4     4         0 0.125     1 ns          
# PercentMapped Biscuit       HISAT_3N          4     4        10 0.125     1 ns          
# PercentMapped bwa meth      HISAT_3N          4     4        10 0.125     1 ns

stickle_complete %>% wilcox_effsize(PercentMapped ~ AlignmentMethod, paired = TRUE)
#   .y.           group1        group2        effsize    n1    n2 magnitude
# 1 PercentMapped Bismark       BismarkLocal    0.913     4     4 large    
# 2 PercentMapped Bismark       BisulfiteBolt   0.913     4     4 large    
# 3 PercentMapped Bismark       Biscuit         0.913     4     4 large    
# 4 PercentMapped Bismark       bwa meth        0.913     4     4 large    
# 5 PercentMapped BismarkLocal  BisulfiteBolt   0.913     4     4 large    
# 6 PercentMapped BismarkLocal  Biscuit         0.913     4     4 large    
# 7 PercentMapped BismarkLocal  bwa meth        0.913     4     4 large    
# 8 PercentMapped BisulfiteBolt Biscuit         0.913     4     4 large    
# 9 PercentMapped BisulfiteBolt bwa meth        0.913     4     4 large    
# 10 PercentMapped Biscuit       bwa meth        0.913     4     4 large




## Cichlid --------------------------------------------------


cich <- dat %>% 
  filter(Organism == "Cichlid")

cich_wide <- cich %>%
  dplyr::select(SampleID, AlignmentMethod, PercentMapped) %>%
  pivot_wider(names_from = AlignmentMethod, 
              values_from = PercentMapped)

cich_complete <- cich_wide %>%
  filter(complete.cases(.)) %>%  
  pivot_longer(cols = -SampleID,
               names_to = "AlignmentMethod",
               values_to = "PercentMapped") %>%
  mutate(AlignmentMethod = factor(AlignmentMethod, 
                                  levels = c("Bismark", "BismarkLocal", 
                                             "BisulfiteBolt", "Biscuit", "bwa meth", "HISAT_3N"))) %>% 
  filter(!is.na(AlignmentMethod)) 


## Friedman test
res.fried <- friedman_test(cich_complete, PercentMapped ~ AlignmentMethod |SampleID)
res.fried
#     .y.               n statistic    df         p method       
#   1 PercentMapped    6        30     5 0.0000147 Friedman test

cich_complete %>% friedman_effsize(PercentMapped ~ AlignmentMethod |SampleID)
#     .y.               n effsize method    magnitude
#   1 PercentMapped     6       1 Kendall W large

# post hoc test
pwc <- cich_complete %>%
  wilcox_test(PercentMapped ~ AlignmentMethod, paired = TRUE, p.adjust.method = "bonferroni")
pwc
#  .y.           group1        group2           n1    n2 statistic      p p.adj p.adj.signif
# PercentMapped Bismark       BismarkLocal      6     6         0 0.0355 0.533 ns          
# PercentMapped Bismark       BisulfiteBolt     6     6         0 0.0313 0.469 ns          
# PercentMapped Bismark       Biscuit           6     6         0 0.0313 0.469 ns          
# PercentMapped Bismark       bwa meth          6     6         0 0.0313 0.469 ns          
# PercentMapped Bismark       HISAT_3N          6     6         0 0.0313 0.469 ns          
# PercentMapped BismarkLocal  BisulfiteBolt     6     6         0 0.0313 0.469 ns          
# PercentMapped BismarkLocal  Biscuit           6     6         0 0.0313 0.469 ns          
# PercentMapped BismarkLocal  bwa meth          6     6         0 0.0313 0.469 ns          
# PercentMapped BismarkLocal  HISAT_3N          6     6         0 0.0313 0.469 ns          
# PercentMapped BisulfiteBolt Biscuit           6     6         0 0.0313 0.469 ns          
# PercentMapped BisulfiteBolt bwa meth          6     6         0 0.0313 0.469 ns          
# PercentMapped BisulfiteBolt HISAT_3N          6     6        21 0.0313 0.469 ns          
# PercentMapped Biscuit       bwa meth          6     6         0 0.0313 0.469 ns          
# PercentMapped Biscuit       HISAT_3N          6     6        21 0.0313 0.469 ns          
# PercentMapped bwa meth      HISAT_3N          6     6        21 0.0313 0.469 ns  

cich_complete %>% wilcox_effsize(PercentMapped ~ AlignmentMethod, paired = TRUE)
# .y.           group1        group2        effsize    n1    n2 magnitude
# PercentMapped Bismark       BismarkLocal    0.901     6     6 large    
# PercentMapped Bismark       BisulfiteBolt   0.899     6     6 large    
# PercentMapped Bismark       Biscuit         0.899     6     6 large    
# PercentMapped Bismark       bwa meth        0.899     6     6 large    
# PercentMapped Bismark       HISAT_3N        0.899     6     6 large    
# PercentMapped BismarkLocal  BisulfiteBolt   0.899     6     6 large    
# PercentMapped BismarkLocal  Biscuit         0.899     6     6 large    
# PercentMapped BismarkLocal  bwa meth        0.899     6     6 large    
# PercentMapped BismarkLocal  HISAT_3N        0.899     6     6 large    
# PercentMapped BisulfiteBolt Biscuit         0.899     6     6 large    
# PercentMapped BisulfiteBolt bwa meth        0.899     6     6 large    
# PercentMapped BisulfiteBolt HISAT_3N        0.899     6     6 large    
# PercentMapped Biscuit       bwa meth        0.899     6     6 large    
# PercentMapped Biscuit       HISAT_3N        0.899     6     6 large    
# PercentMapped bwa meth      HISAT_3N        0.899     6     6 large 



## Coral --------------------------------------------------


Coral <- dat %>% 
  filter(Organism == "Coral")


coral_wide <- Coral %>%
  dplyr::select(SampleID, AlignmentMethod, PercentMapped) %>%
  pivot_wider(names_from = AlignmentMethod, 
              values_from = PercentMapped)

coral_complete <- coral_wide %>%
  filter(complete.cases(.)) %>%  
  pivot_longer(cols = -SampleID,
               names_to = "AlignmentMethod",
               values_to = "PercentMapped") %>%
  mutate(AlignmentMethod = factor(AlignmentMethod, 
                                  levels = c("Bismark", "BismarkLocal", 
                                             "BisulfiteBolt", "Biscuit", "bwa meth", "HISAT_3N"))) %>% 
  filter(!is.na(AlignmentMethod)) 


## Friedman test
res.fried <- friedman_test(coral_complete, PercentMapped ~ AlignmentMethod |SampleID)
res.fried
#     .y.               n statistic    df        p method       
#   1 PercentMapped    30      149.     5 2.25e-30 Friedman test

coral_complete %>% friedman_effsize(PercentMapped ~ AlignmentMethod |SampleID)
#     .y.               n effsize method    magnitude
#   1 PercentMapped    3 30   0.993 Kendall W large

# post hoc test
pwc <- coral_complete %>%
  wilcox_test(PercentMapped ~ AlignmentMethod, paired = TRUE, p.adjust.method = "bonferroni")
pwc
#  .y.           group1        group2           n1    n2 statistic             p        p.adj p.adj.signif
# PercentMapped Bismark       BismarkLocal     30    30         0 0.00000181    0.0000271    ****        
# PercentMapped Bismark       BisulfiteBolt    30    30         0 0.00000000186 0.0000000279 ****        
# PercentMapped Bismark       Biscuit          30    30         0 0.00000000186 0.0000000279 ****        
# PercentMapped Bismark       bwa meth         30    30         0 0.00000000186 0.0000000279 ****        
# PercentMapped Bismark       HISAT_3N         30    30         0 0.00000000186 0.0000000279 ****        
# PercentMapped BismarkLocal  BisulfiteBolt    30    30         0 0.00000000186 0.0000000279 ****        
# PercentMapped BismarkLocal  Biscuit          30    30         0 0.00000000186 0.0000000279 ****        
# PercentMapped BismarkLocal  bwa meth         30    30         0 0.00000000186 0.0000000279 ****        
# PercentMapped BismarkLocal  HISAT_3N         30    30       465 0.00000000186 0.0000000279 ****        
# PercentMapped BisulfiteBolt Biscuit          30    30        32 0.00000514    0.0000772    ****        
# PercentMapped BisulfiteBolt bwa meth         30    30         0 0.00000000186 0.0000000279 ****        
# PercentMapped BisulfiteBolt HISAT_3N         30    30       465 0.00000000186 0.0000000279 ****        
# PercentMapped Biscuit       bwa meth         30    30         0 0.00000000186 0.0000000279 ****        
# PercentMapped Biscuit       HISAT_3N         30    30       465 0.00000000186 0.0000000279 ****        
# PercentMapped bwa meth      HISAT_3N         30    30       465 0.00000000186 0.0000000279 ****  

coral_complete %>% wilcox_effsize(PercentMapped ~ AlignmentMethod, paired = TRUE)
# .y.           group1        group2        effsize    n1    n2 magnitude
# PercentMapped Bismark       BismarkLocal    0.873    30    30 large    
# PercentMapped Bismark       BisulfiteBolt   0.873    30    30 large    
# PercentMapped Bismark       Biscuit         0.873    30    30 large    
# PercentMapped Bismark       bwa meth        0.873    30    30 large    
# PercentMapped Bismark       HISAT_3N        0.873    30    30 large    
# PercentMapped BismarkLocal  BisulfiteBolt   0.873    30    30 large    
# PercentMapped BismarkLocal  Biscuit         0.873    30    30 large    
# PercentMapped BismarkLocal  bwa meth        0.873    30    30 large    
# PercentMapped BismarkLocal  HISAT_3N        0.873    30    30 large    
# PercentMapped BisulfiteBolt Biscuit         0.753    30    30 large    
# PercentMapped BisulfiteBolt bwa meth        0.873    30    30 large    
# PercentMapped BisulfiteBolt HISAT_3N        0.873    30    30 large    
# PercentMapped Biscuit       bwa meth        0.873    30    30 large    
# PercentMapped Biscuit       HISAT_3N        0.873    30    30 large    
# PercentMapped bwa meth      HISAT_3N        0.873    30    30 large    



## Stickbug  --------------------------------------------------


SB <- dat %>% 
  filter(Organism == "StickInsect")

sb_wide <- SB %>%
  dplyr::select(SampleID, AlignmentMethod, PercentMapped) %>%
  pivot_wider(names_from = AlignmentMethod, 
              values_from = PercentMapped)

sb_complete <- sb_wide %>%
  filter(complete.cases(.)) %>%  
  pivot_longer(cols = -SampleID,
               names_to = "AlignmentMethod",
               values_to = "PercentMapped") %>%
  mutate(AlignmentMethod = factor(AlignmentMethod, 
                                  levels = c("Bismark", "BismarkLocal", 
                                             "BisulfiteBolt", "Biscuit", "bwa meth", "HISAT_3N"))) %>% 
  filter(!is.na(AlignmentMethod)) 

## Friedman test
res.fried <- friedman_test(sb_complete, PercentMapped ~ AlignmentMethod |SampleID)
res.fried
#     .y.               n statistic    df         p method       
#   1 PercentMapped     7        35     5 0.00000150 Friedman test

sb_complete %>% friedman_effsize(PercentMapped ~ AlignmentMethod |SampleID)
#     .y.               n effsize method    magnitude
#   1 PercentMapped     7       1 Kendall W large 

# post hoc test
pwc <- sb_complete %>%
  wilcox_test(PercentMapped ~ AlignmentMethod, paired = TRUE, p.adjust.method = "bonferroni")
pwc
#   .y.           group1        group2           n1    n2 statistic      p p.adj p.adj.signif
# PercentMapped Bismark       BismarkLocal      7     7         0 0.0156 0.234 ns          
# PercentMapped Bismark       BisulfiteBolt     7     7         0 0.0156 0.234 ns          
# PercentMapped Bismark       Biscuit           7     7         0 0.0156 0.234 ns          
# PercentMapped Bismark       bwa meth          7     7         0 0.0156 0.234 ns          
# PercentMapped Bismark       HISAT_3N          7     7         0 0.0156 0.234 ns          
# PercentMapped BismarkLocal  BisulfiteBolt     7     7         0 0.0156 0.234 ns          
# PercentMapped BismarkLocal  Biscuit           7     7         0 0.0156 0.234 ns          
# PercentMapped BismarkLocal  bwa meth          7     7         0 0.0156 0.234 ns          
# PercentMapped BismarkLocal  HISAT_3N          7     7        28 0.0156 0.234 ns          
# PercentMapped BisulfiteBolt Biscuit           7     7         0 0.0156 0.234 ns          
# PercentMapped BisulfiteBolt bwa meth          7     7         0 0.0156 0.234 ns          
# PercentMapped BisulfiteBolt HISAT_3N          7     7        28 0.0156 0.234 ns          
# PercentMapped Biscuit       bwa meth          7     7         0 0.0156 0.234 ns          
# PercentMapped Biscuit       HISAT_3N          7     7        28 0.0156 0.234 ns          
# PercentMapped bwa meth      HISAT_3N          7     7        28 0.0156 0.234 ns  

sb_complete %>% wilcox_effsize(PercentMapped ~ AlignmentMethod, paired = TRUE)
# .y.           group1        group2        effsize    n1    n2 magnitude
# PercentMapped Bismark       BismarkLocal    0.894     7     7 large    
# PercentMapped Bismark       BisulfiteBolt   0.894     7     7 large    
# PercentMapped Bismark       Biscuit         0.894     7     7 large    
# PercentMapped Bismark       bwa meth        0.894     7     7 large    
# PercentMapped Bismark       HISAT_3N        0.894     7     7 large    
# PercentMapped BismarkLocal  BisulfiteBolt   0.894     7     7 large    
# PercentMapped BismarkLocal  Biscuit         0.894     7     7 large    
# PercentMapped BismarkLocal  bwa meth        0.894     7     7 large    
# PercentMapped BismarkLocal  HISAT_3N        0.894     7     7 large    
# PercentMapped BisulfiteBolt Biscuit         0.894     7     7 large    
# PercentMapped BisulfiteBolt bwa meth        0.894     7     7 large    
# PercentMapped BisulfiteBolt HISAT_3N        0.894     7     7 large    
# PercentMapped Biscuit       bwa meth        0.894     7     7 large    
# PercentMapped Biscuit       HISAT_3N        0.894     7     7 large    
# PercentMapped bwa meth      HISAT_3N        0.894     7     7 large   

