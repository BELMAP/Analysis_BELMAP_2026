#------------- 2. Human AMC ---------------------------------

# This script outlines the analysis for the BELMAP 2026 Chapter 4 - AMC in the Human Sector

# Contents-----
# 1. Load libraries
# 2. Define functions
# 3. Load data
# 4. Community DID analysis
# 5. Community Ratio broad: narrow 
# 6. Hospital Value perpatient days
# 7. Hospital Ratio broad:narrow
# 8. Hospital proportional consumption ATC groups
# 9. Total consumption WHO aware

#----------------------------------------------------------#

#===========================================================================#
# 1. Load libraries, themes, and shared constants ----
#===========================================================================#
source("00_setup.R")
library(readxl)

BELMAP_colourscheme        <- BELMAP_colourscheme_AMC
BELMAP_Human_AntiB_colourscheme <- BELMAP_AMC_drug_colourscheme

# Ch2 uses filled panel backgrounds and x-axis labels rotated upward
moiras_graph_theme <- function(..., base_size = 12) {
  theme(
    panel.background   = element_rect(fill = "#f7f7f7", colour = "#001f3f"),
    plot.background    = element_rect(fill = '#f7f7f7', color = NA),
    panel.grid.major.y = element_line(colour = "#ccc6c4"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.title       = element_text(size = 14),
    legend.text        = element_text(size = 12),
    text               = element_text(family = "Gill Sans MT"),
    axis.text          = element_text(size = 14),
    axis.title         = element_text(size = 16),
    axis.text.x        = element_text(angle = 90, vjust = 1, hjust = -1)
  )
}

#===========================================================================#
# 2. Define functions----
#===========================================================================#
select_icon_cor <- function(correlation, pvalue, values){
  variation <- (max(values) - min(values)) / mean(values)
  rvalue <-   case_when(
    pvalue <= 0.05 & correlation > 0  ~ "upward_arrow",
    pvalue <= 0.05 & correlation < 0  ~ "downward_arrow",
    pvalue > 0.05 & variation > 0.25  ~ "oscilate",
    pvalue > 0.05 & variation <= 0.25 ~ "equals",
    TRUE                              ~ NA_character_
  )
  return(rvalue)
  
}

significance_stars <- function(p){
  significance_stars <- case_when(
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~"*",
    TRUE    ~NA_character_
  )
  return(significance_stars)
  
}

#===========================================================================#
# 3. Load data--------
#===========================================================================#


Human_AMC_Data_BEH <- read_excel(paste0(DATA_ROOT, "/Data/Raw/Human_AMC_2026_ESAC_BE_2024_2025_JD_LB_corr.xlsx"))%>%
  filter(!is.na(Value))%>%
  filter(Source != "ESAC-Net")%>%
  mutate(Value = gsub(",", ".", Value) ,
         Value = as.numeric(Value))

Human_AMC_Data_ESAC <- read_excel(paste0(DATA_ROOT, "/Data/Raw/Human_AMC_2026_ESAC_BE_2024_2025_JD_LB.xlsx"))%>%
  filter(!is.na(Value))%>%
  filter(Source == "ESAC-Net")%>%
  mutate(Value = as.numeric(Value))

Human_AMC_Data <- rbind(Human_AMC_Data_ESAC, Human_AMC_Data_BEH)

write_csv2(Human_AMC_Data, file = paste0(DATA_ROOT, "/Data/1.AMC/Human_AMC/Human_AMC_2026_corr.csv"))
Human_AMC_Data <- read_csv2(paste0(DATA_ROOT, "/Data/1.AMC/Human_AMC/Human_AMC_2026_corr.csv"),
                             na = c("", "NA", "-"),
                            trim_ws = TRUE)%>%
  mutate(Year_simple= Year - 2011)%>%
  filter(!is.na(Value))
                             
unique(Human_AMC_Data$Sector)
unique(Human_AMC_Data$Unit)

#===========================================================================#
# 4. Analysis of DID ----
#===========================================================================#

#----------------------------------------------------------------------------#
## 4.1 Community DID analysis----
#----------------------------------------------------------------------------#
Community_DID <- Human_AMC_Data %>%
  filter(Sector == "Ambulant",
         Unit == "DDD/1000 inhabitants/day",
         `ATC group` == "J01")


# correlation analysis - Belgium
#make dataset
Community_DID_Belgium <- Community_DID %>%
  filter(Region == "Belgium")

#Normality check
qqnorm(Community_DID_Belgium$Year_simple, pch =1, frame = FALSE)
qqline(Community_DID_Belgium$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Community_DID_Belgium$Value, pch =1, frame = FALSE)
qqline(Community_DID_Belgium$Value, col = "steelblue", lwd = 2)

library(car)
qqPlot(Community_DID_Belgium$Value)   # two outliers

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Community_DID_Belgium$Year_simple) #p = 0.7545--> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Community_DID_Belgium$Value) # p =  0.3534--> can treat as normally distributed

# Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorBelgium <- cor(Community_DID_Belgium$Year_simple, Community_DID_Belgium$Value, method = "pearson")
PcortestBelgium <- cor.test(Community_DID_Belgium$Year_simple, Community_DID_Belgium$Value, method = "pearson")
PcorBelgium
PcortestBelgium

# cor 
#-0.8016141   p-value = 0.0003261

# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorBelgium <- cor(Community_DID_Belgium$Year_simple, Community_DID_Belgium$Value, method = "kendall")
KcortestBelgium <- cor.test(Community_DID_Belgium$Year_simple, Community_DID_Belgium$Value, method = "kendall")
KcorBelgium
KcortestBelgium

# tau 
# -0.6952381    p-value = 0.0001176

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorBelgium <- cor(Community_DID_Belgium$Year_simple, Community_DID_Belgium$Value, method = "spearman")
ScortestBelgium <- cor.test(Community_DID_Belgium$Year_simple, Community_DID_Belgium$Value, method = "spearman")
ScorBelgium
ScortestBelgium

# rho 
# -0.875         p-value < 2.2e-16

#----------------------------------------------------------------------------#
## 4.2 Hospital DID analysis-------------------------------------------------
#----------------------------------------------------------------------------#

Hospital_DID <- Human_AMC_Data %>%
  filter(Sector == "Hospital",
         Unit == "DDD/1000 inhabitants/day",
         `ATC group` == "J01")


# correlation analysis - Belgium
#make dataset
Hospital_DID_Belgium <- Hospital_DID %>%
  filter(Region == "Belgium")

#Normality check
qqnorm(Hospital_DID_Belgium$Year_simple, pch =1, frame = FALSE)
qqline(Hospital_DID_Belgium$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Hospital_DID_Belgium$Value, pch =1, frame = FALSE)
qqline(Hospital_DID_Belgium$Value, col = "steelblue", lwd = 2)

qqPlot(Hospital_DID_Belgium$Value)   # two outliers

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Hospital_DID_Belgium$Year_simple) #p = 0.7545 --> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Hospital_DID_Belgium$Value) # p =  0.3272--> can treat as normally distributed

# Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorBelgium <- cor(Hospital_DID_Belgium$Year_simple, Hospital_DID_Belgium$Value, method = "pearson")
PcortestBelgium <- cor.test(Hospital_DID_Belgium$Year_simple, Hospital_DID_Belgium$Value, method = "pearson")
PcorBelgium
PcortestBelgium

# cor 
#-0.8756971    p-value = 1.886e-05

# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorBelgium <- cor(Hospital_DID_Belgium$Year_simple, Hospital_DID_Belgium$Value, method = "kendall")
KcortestBelgium <- cor.test(Hospital_DID_Belgium$Year_simple, Hospital_DID_Belgium$Value, method = "kendall")
KcorBelgium
KcortestBelgium

# tau 
# -0.7097817     p-value = 0.0003182

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorBelgium <- cor(Hospital_DID_Belgium$Year_simple, Hospital_DID_Belgium$Value, method = "spearman")
ScortestBelgium <- cor.test(Hospital_DID_Belgium$Year_simple, Hospital_DID_Belgium$Value, method = "spearman")
ScorBelgium
ScortestBelgium

# rho 
# -0.8695155           p-value = 2.546e-05

#----------------------------------------------------------------------------#
## 4.3 TOTAL DID analysis ----
#----------------------------------------------------------------------------#
Total_DID_Belgium <- Human_AMC_Data %>%
  filter(Unit == "DDD/1000 inhabitants/day",
         `ATC group` == "J01",
         Region == "Belgium") %>%
  group_by(Year_simple, Year)%>%
  summarise(DID_total = sum(Value))

#Normality check
qqnorm(Total_DID_Belgium$Year_simple, pch =1, frame = FALSE)
qqline(Total_DID_Belgium$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Total_DID_Belgium$DID_total, pch =1, frame = FALSE)
qqline(Total_DID_Belgium$DID_total, col = "steelblue", lwd = 2)

qqPlot(Total_DID_Belgium$DID_total)   # two outliers

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Total_DID_Belgium$Year_simple) #p = 0.7545 --> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Total_DID_Belgium$DID_total) # p =  0.3688-> can treat as normally distributed

# Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorBelgium <- cor(Total_DID_Belgium$Year_simple, Total_DID_Belgium$DID_total, method = "pearson")
PcortestBelgium <- cor.test(Total_DID_Belgium$Year_simple, Total_DID_Belgium$DID_total, method = "pearson")
PcorBelgium
PcortestBelgium

# cor 
#-0.8059282    p-value = 0.0002858

# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorBelgium <- cor(Total_DID_Belgium$Year_simple, Total_DID_Belgium$DID_total, method = "kendall")
KcortestBelgium <- cor.test(Total_DID_Belgium$Year_simple, Total_DID_Belgium$DID_total, method = "kendall")
KcorBelgium
KcortestBelgium

# tau 
# -0.6952381    p-value = 0.0001176

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorBelgium <- cor(Total_DID_Belgium$Year_simple, Total_DID_Belgium$DID_total, method = "spearman")
ScortestBelgium <- cor.test(Total_DID_Belgium$Year_simple, Total_DID_Belgium$DID_total, method = "spearman")
ScorBelgium
ScortestBelgium

# rho 
# -0.875          p-value < 2.2e-16



# correlation analysis - Europe

# make dataset
Community_DID_Europe <- Community_DID %>%
  filter(Region == "Europe")

#Normality check
qqnorm(Community_DID_Europe$Year_simple, pch =1, frame = FALSE)
qqline(Community_DID_Europe$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Community_DID_Europe$Value, pch =1, frame = FALSE)
qqline(Community_DID_Europe$Value, col = "steelblue", lwd = 2)

qqPlot(Community_DID_Europe$Value)   # two outliers

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Community_DID_Europe$Year_simple) #p = 0,7545 --> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Community_DID_Europe$Value) # p = 0.4017 --> can treat as normally distributed


# Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorEurope <- cor(Community_DID_Europe$Year_simple, Community_DID_Europe$Value, method = "pearson")
PcortestEurope <- cor.test(Community_DID_Europe$Year_simple, Community_DID_Europe$Value, method = "pearson")
PcorEurope
PcortestEurope

#       cor -0.442087    p-value = 0.09895



# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorEurope <- cor(Community_DID_Europe$Year_simple, Community_DID_Europe$Value, method = "kendall")
KcortestEurope <- cor.test(Community_DID_Europe$Year_simple, Community_DID_Europe$Value, method = "kendall")
KcorEurope
KcortestEurope

# tau 
# -0.2761905      p-value =  0.1686

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorEurope <- cor(Community_DID_Europe$Year_simple, Community_DID_Europe$Value, method = "spearman")
ScortestEurope <- cor.test(Community_DID_Europe$Year_simple, Community_DID_Europe$Value, method = "spearman")
ScorEurope
ScortestEurope

# rho 
# -0.4142857   p-value = 0.1261


# no signif trend change over time --> is it oscillating or equals (for sign on figure)
(max(Community_DID_Europe$Value)-min(Community_DID_Europe$Value))/mean(Community_DID_Europe$Value) > 0.25
#[1] TRUE ---> oscillating


#----------------------------------------------------------------------------#
## 4.4. DID graphs ------------
#----------------------------------------------------------------------------#

#---------------------------------------#
### 4.4.a Community DID graph ------------
#---------------------------------------#
(Community_DID_graph <- Community_DID %>%
  mutate(label = case_when(
    Region == "Belgium" ~ paste(downward_arrow,"***",sep=" "),
    Region == "Europe" ~ oscillate)) %>%
   mutate(NAP_Target = 11.86)%>%
   mutate(ycoord = case_when(
     Region == "Belgium" ~ 20,
     Region == "Europe" ~ 15)) %>%
  ggplot()+
  geom_bar(aes(x= Year, y = Value, fill = Region),position = "dodge", stat = "identity") +
   geom_hline(aes(yintercept=NAP_Target), colour = "red", linetype = "dashed")+
   scale_fill_manual(values = BELMAP_location_colourscheme)+
   scale_colour_manual(values = BELMAP_location_colourscheme)+
      scale_x_continuous(limits = c(2010,2027), breaks = seq(2011,2025,1))+
   geom_richtext(aes(x = 2026, y = ycoord, 
                     label = label, 
                     fill = Region), stat = "unique", 
                 colour= "white", show.legend = FALSE)+
   labs(y= "DDD/1000 inhabitants/day")&
   moiras_graph_theme()
)

#---------------------------------------#
### 4.4.b Belgian DID graph ------
#---------------------------------------#

(Belgian_DID_graph <- rbind(Community_DID,Hospital_DID_Belgium) %>%
   filter(Region == "Belgium") %>%
   mutate(label = case_when(
     Sector == "Hospital" ~ paste(downward_arrow,"***",sep=" "),
     Sector == "Ambulant" ~ paste(downward_arrow,"***",sep=" "))) %>%
   mutate(EC_Target = 17.5)%>%
   mutate(ycoord = case_when(
     Sector == "Hospital" ~ 2,
     Sector == "Ambulant"  ~ 18)) %>%
   ggplot()+
   geom_bar(aes(x= Year, y = Value, fill = Sector),position = "stack", stat = "identity") +
   geom_hline(aes(yintercept=EC_Target), colour = "red", linetype = "dashed")+
   scale_fill_manual(values = BELMAP_colourscheme)+
   scale_colour_manual(values = BELMAP_colourscheme)+
   scale_x_continuous(limits = c(2010,2027), breaks = seq(2011,2025,1))+
   geom_richtext(aes(x = 2026.5, y = ycoord, 
                     label = label, 
                     fill = Sector), stat = "unique", 
                 colour= "white", show.legend = FALSE)+
   labs(y= "DDD/1000 inhabitants/day")&
   moiras_graph_theme()
)
#----------------------------------------------------------------------------#
## 4.5. write to csv for app -----
#----------------------------------------------------------------------------#

start_data_frame <- tibble(
  "Year" = "",
  "Measurement" = "",
  "ATC_Group" = "",
  "Value"= "",
  "Unit"= "",
  "Sector" = "",
  "Region" = "",
  "Source" = "",
  "LB_label" = "",
  "Year_simple"= "",
  "icon" = "",
  "signif" = ""
)


# RUN-ONCE: uncomment to reinitialise the main outcomes CSV with a header row
# write_csv(start_data_frame, file = "2_Human_AMC_analysis_outcomes_corr.csv")

# Initialises the appendix outcomes CSV with a header row; run once before the loop.
write_csv(start_data_frame,file = "2_Human_AMC_analysis_outcomes_app_corr.csv")

Community_DID_app <- rbind(Community_DID,Hospital_DID_Belgium) %>%
  mutate(icon = case_when(
    Region == "Belgium" ~ "downward_arrow",
    Region == "Europe" ~ "equals")) %>%
  mutate(label = case_when(
    Region == "Belgium" ~ "***",
    Region == "Europe" ~ ""))

write_csv(Community_DID_app, "2_Human_AMC_analysis_outcomes_app_corr.csv", append = T)
#===========================================================================#
# 5. Community Ratio broad: narrow ----
#===========================================================================#

Community_ratio_broad_narrow <- Human_AMC_Data %>%
  filter(Sector == "Ambulant",
         Measurement == "Ratio of broad spectrum antibiotics")

#----------------------------------------------------------------------------#
## 5.1. Correlation analysis - Belgium ----
#----------------------------------------------------------------------------#

#-----------------------------------------#
### A. Make dataset  ----
#-----------------------------------------#

Community_ratio_broad_narrow_Belgium <- Community_ratio_broad_narrow %>%
  filter(Region == "Belgium")

#-----------------------------------------#
### B. Normality check  ----
#-----------------------------------------#
qqnorm(Community_ratio_broad_narrow_Belgium$Year_simple, pch =1, frame = FALSE)
qqline(Community_ratio_broad_narrow_Belgium$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Community_ratio_broad_narrow_Belgium$Value, pch =1, frame = FALSE)
qqline(Community_ratio_broad_narrow_Belgium$Value, col = "steelblue", lwd = 2)

qqPlot(Community_ratio_broad_narrow_Belgium$Value)  # two outliers 

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Community_ratio_broad_narrow_Belgium$Year_simple) #p = 0.7545 --> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Community_ratio_broad_narrow_Belgium$Value) #  p-value = 0.2787 --> can treat as normally distributed

#-----------------------------------------#
### C. Correlation tests  ----
#-----------------------------------------#
# Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorBelgium <- cor(Community_ratio_broad_narrow_Belgium$Year_simple, Community_ratio_broad_narrow_Belgium$Value, method = "pearson")
PcortestBelgium <- cor.test(Community_ratio_broad_narrow_Belgium$Year_simple, Community_ratio_broad_narrow_Belgium$Value, method = "pearson")
PcorBelgium
PcortestBelgium

# cor 
# -0.9062319      p-value =3.257e-06

# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorBelgium <- cor(Community_ratio_broad_narrow_Belgium$Year_simple, Community_ratio_broad_narrow_Belgium$Value, method = "kendall")
KcortestBelgium <- cor.test(Community_ratio_broad_narrow_Belgium$Year_simple, Community_ratio_broad_narrow_Belgium$Value, method = "kendall")
KcorBelgium
KcortestBelgium

# tau 
# -0.74642     p-value = 0.0001112

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorBelgium <- cor(Community_ratio_broad_narrow_Belgium$Year_simple, Community_ratio_broad_narrow_Belgium$Value, method = "spearman")
ScortestBelgium <- cor.test(Community_ratio_broad_narrow_Belgium$Year_simple, Community_ratio_broad_narrow_Belgium$Value, method = "spearman")
ScorBelgium
ScortestBelgium

# rho 
# -0.8793569         p-value = 1.567e-05

#----------------------------------------------------------------------------#
## 5.1. Correlation analysis - Europe ----
#----------------------------------------------------------------------------#

#-----------------------------------------#
### A. Make dataset  ----
#-----------------------------------------#

Community_ratio_broad_narrow_Europe <- Community_ratio_broad_narrow %>%
  filter(Region == "Europe")

#-----------------------------------------#
### B. Normality check  ----
#-----------------------------------------#

qqnorm(Community_ratio_broad_narrow_Europe$Year_simple, pch =1, frame = FALSE)
qqline(Community_ratio_broad_narrow_Europe$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Community_ratio_broad_narrow_Europe$Value, pch =1, frame = FALSE)
qqline(Community_ratio_broad_narrow_Europe$Value, col = "steelblue", lwd = 2)


qqPlot(Community_ratio_broad_narrow_Europe$Value)   # two outliers

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Community_ratio_broad_narrow_Europe$Year_simple) #p = 0,7545 --> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Community_ratio_broad_narrow_Europe$Value) # 0.003059 --> can't treat as normally distributed

#-----------------------------------------#
### C. Correlation tests  ----
#-----------------------------------------#

# #Pearson (parametric test, assumes linearity and normality - does not apply here) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
# PcorEurope <- cor(Community_ratio_broad_narrow_Europe$Year_simple, Community_ratio_broad_narrow_Europe$Value, method = "pearson")
# PcortestEurope <- cor.test(Community_ratio_broad_narrow_Europe$Year_simple, Community_ratio_broad_narrow_Europe$Value, method = "pearson")
# PcorEurope
# PcortestEurope



# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorEurope <- cor(Community_ratio_broad_narrow_Europe$Year_simple, Community_ratio_broad_narrow_Europe$Value, method = "kendall")
KcortestEurope <- cor.test(Community_ratio_broad_narrow_Europe$Year_simple, Community_ratio_broad_narrow_Europe$Value, method = "kendall")
KcorEurope
KcortestEurope

# tau 
# 0.752381        p-value = 1.969e-05

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorEurope <- cor(Community_ratio_broad_narrow_Europe$Year_simple, Community_ratio_broad_narrow_Europe$Value, method = "spearman")
ScortestEurope <- cor.test(Community_ratio_broad_narrow_Europe$Year_simple, Community_ratio_broad_narrow_Europe$Value, method = "spearman")
ScorEurope
ScortestEurope

# rho 
# 0.8964286    p-value = < 2.2e-16



#----------------------------------------------------------------------------#
## 5.3. Community broad to narrow ratio graph ------
#----------------------------------------------------------------------------#

(Community_ratio_broad_narrow_graph <- Community_ratio_broad_narrow %>%
   mutate(label = case_when(
     Region == "Belgium" ~ paste(downward_arrow,"***",sep=" "),
     Region == "Europe" ~ paste(upward_arrow,"***",sep=" "))) %>%
   #mutate(NAP_Target = 11.86)%>%
   mutate(ycoord = case_when(
     Region == "Belgium" ~ 1.8,
     Region == "Europe" ~ 4)) %>%
   ggplot()+
   geom_bar(aes(x= Year, y = Value, fill = Region),position = "dodge", stat = "identity") +
  # geom_hline(aes(yintercept=NAP_Target), colour = "red", linetype = "dashed")+
   scale_fill_manual(values = BELMAP_location_colourscheme)+
   scale_colour_manual(values = BELMAP_location_colourscheme)+
   scale_x_continuous(limits = c(2010,2027), breaks = seq(2011,2025,1))+
   geom_richtext(aes(x = 2026.5, y = ycoord, 
                     label = label, 
                     fill = Region), stat = "unique", 
                 colour= "white", show.legend = FALSE)+
   labs(y= "Ratio broad:narrow ABs")&
   moiras_graph_theme()
)

#----------------------------------------------------------------------------#
## 5.4. Write to app csv ------
#----------------------------------------------------------------------------#

Community_bn_app <- Community_ratio_broad_narrow %>%
  mutate(icon = case_when(
    Region == "Belgium" ~ "downward_arrow",
    Region == "Europe" ~ "upward_arrow")) %>%
  mutate(label = case_when(
    Region == "Belgium" ~ "***",
    Region == "Europe" ~ "***"))

write_csv(Community_bn_app, "2_Human_AMC_analysis_outcomes_app_corr.csv", append = T)

#===========================================================================#
# 6. Hospital Value per patient days ----
#===========================================================================#

Hospital_DDD_patient_days <- Human_AMC_Data %>%
  filter(grepl("Hospital",Sector),
         grepl("DDD/1000 patients/day", Unit))

#----------------------------------------------------------------------------#
## 6.1. Correlation analysis - Acute ----
#----------------------------------------------------------------------------#
# Make dataset
Hospital_DDD_patient_days_Acute <- Hospital_DDD_patient_days %>%
  filter(Sector == "Acute Hospitals")

# Normality check
qqnorm(Hospital_DDD_patient_days_Acute$Year_simple, pch =1, frame = FALSE)
qqline(Hospital_DDD_patient_days_Acute$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Hospital_DDD_patient_days_Acute$Value, pch =1, frame = FALSE)
qqline(Hospital_DDD_patient_days_Acute$Value, col = "steelblue", lwd = 2)

qqPlot(Hospital_DDD_patient_days_Acute$Value)   # two outliers

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Hospital_DDD_patient_days_Acute$Year_simple) #p = 0,7964 --> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Hospital_DDD_patient_days_Acute$Value) #  p-value = 0.4531 --> can treat as normally distributed

# Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorAcute <- cor(Hospital_DDD_patient_days_Acute$Year_simple, Hospital_DDD_patient_days_Acute$Value, method = "pearson")
PcortestAcute <- cor.test(Hospital_DDD_patient_days_Acute$Year_simple, Hospital_DDD_patient_days_Acute$Value, method = "pearson")
PcorAcute
PcortestAcute

# cor 
# 0.9369521    -value = 7.909e-07

# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorAcute <- cor(Hospital_DDD_patient_days_Acute$Year_simple, Hospital_DDD_patient_days_Acute$Value, method = "kendall")
KcortestAcute <- cor.test(Hospital_DDD_patient_days_Acute$Year_simple, Hospital_DDD_patient_days_Acute$Value, method = "kendall")
KcorAcute
KcortestAcute

# tau 
# 0.8241758      p-value = 3.795-05

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorAcute <- cor(Hospital_DDD_patient_days_Acute$Year_simple, Hospital_DDD_patient_days_Acute$Value, method = "spearman")
ScortestAcute <- cor.test(Hospital_DDD_patient_days_Acute$Year_simple, Hospital_DDD_patient_days_Acute$Value, method = "spearman")
ScorAcute
ScortestAcute

# rho 
# 0.9472527      p-value = < 2.2e-16


#----------------------------------------------------------------------------#
## 6.2. Correlation analysis - Chronic ----
#----------------------------------------------------------------------------#
#make dataset
Hospital_DDD_patient_days_Chronic <- Hospital_DDD_patient_days %>%
  filter(Sector == "Chronic Hospitals")

#Normality check
qqnorm(Hospital_DDD_patient_days_Chronic$Year_simple, pch =1, frame = FALSE)
qqline(Hospital_DDD_patient_days_Chronic$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Hospital_DDD_patient_days_Chronic$Value, pch =1, frame = FALSE)
qqline(Hospital_DDD_patient_days_Chronic$Value, col = "steelblue", lwd = 2)

qqPlot(Hospital_DDD_patient_days_Chronic$Value)   # two outliers

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Hospital_DDD_patient_days_Chronic$Year_simple) #p = 0,9332 --> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Hospital_DDD_patient_days_Chronic$Value) # p-value = 0.9555 --> can treat as normally distributed

# Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorChronic <- cor(Hospital_DDD_patient_days_Chronic$Year_simple, Hospital_DDD_patient_days_Chronic$Value, method = "pearson")
PcortestChronic <- cor.test(Hospital_DDD_patient_days_Chronic$Year_simple, Hospital_DDD_patient_days_Chronic$Value, method = "pearson")
PcorChronic
PcortestChronic

# cor 
# -0.2971503    p-value = 0.4748

# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorChronic <- cor(Hospital_DDD_patient_days_Chronic$Year_simple, Hospital_DDD_patient_days_Chronic$Value, method = "kendall")
KcortestChronic <- cor.test(Hospital_DDD_patient_days_Chronic$Year_simple, Hospital_DDD_patient_days_Chronic$Value, method = "kendall")
KcorChronic
KcortestChronic

# tau 
# -0.2142857    p-value = 0.5484

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorChronic <- cor(Hospital_DDD_patient_days_Chronic$Year_simple, Hospital_DDD_patient_days_Chronic$Value, method = "spearman", na.rm=TRUE)
ScortestChronic <- cor.test(Hospital_DDD_patient_days_Chronic$Year_simple, Hospital_DDD_patient_days_Chronic$Value, method = "spearman", na.rm=TRUE)
ScorChronic
ScortestChronic

# rho 
# -0.2619048         p-value = 0.5364


# no significant trend - test oscillating vs equals icon:
(max(Hospital_DDD_patient_days_Chronic$Value,na.rm=TRUE)-min(Hospital_DDD_patient_days_Chronic$Value,na.rm=TRUE))/mean(Hospital_DDD_patient_days_Chronic$Value,na.rm=TRUE) > 0.25
#[1] FALSE
#----------------------------------------------------------------------------#
## 6.3. Correlation analysis - Psychiatric ----
#----------------------------------------------------------------------------#
# make dataset
Hospital_DDD_patient_days_Psychiatric <- Hospital_DDD_patient_days %>%
  filter(Sector == "Psychiatric Hospitals")

# Normality check
qqnorm(Hospital_DDD_patient_days_Psychiatric$Year_simple, pch =1, frame = FALSE)
qqline(Hospital_DDD_patient_days_Psychiatric$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Hospital_DDD_patient_days_Psychiatric$Value, pch =1, frame = FALSE)
qqline(Hospital_DDD_patient_days_Psychiatric$Value, col = "steelblue", lwd = 2)

qqPlot(Hospital_DDD_patient_days_Psychiatric$Value)   

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Hospital_DDD_patient_days_Psychiatric$Year_simple) #p = 0,8372 --> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Hospital_DDD_patient_days_Psychiatric$Value) #  p-value = 0.3691  --> can treat as normally distributed

# Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorPsychiatric <- cor(Hospital_DDD_patient_days_Psychiatric$Year_simple, Hospital_DDD_patient_days_Psychiatric$Value, method = "pearson")
PcortestPsychiatric <- cor.test(Hospital_DDD_patient_days_Psychiatric$Year_simple, Hospital_DDD_patient_days_Psychiatric$Value, method = "pearson")
PcorPsychiatric
PcortestPsychiatric

# cor 
# -0.73760999        p-value =0.00412

# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorPsychiatric <- cor(Hospital_DDD_patient_days_Psychiatric$Year_simple, Hospital_DDD_patient_days_Psychiatric$Value, method = "kendall")
KcortestPsychiatric <- cor.test(Hospital_DDD_patient_days_Psychiatric$Year_simple, Hospital_DDD_patient_days_Psychiatric$Value, method = "kendall")
KcorPsychiatric
KcortestPsychiatric

# tau 
#-0.5128205       p-value = 0.01495

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorPsychiatric <- cor(Hospital_DDD_patient_days_Psychiatric$Year_simple, Hospital_DDD_patient_days_Psychiatric$Value, method = "spearman")
ScortestPsychiatric <- cor.test(Hospital_DDD_patient_days_Psychiatric$Year_simple, Hospital_DDD_patient_days_Psychiatric$Value, method = "spearman")
ScorPsychiatric
ScortestPsychiatric

# rho 
# -0.6813187           p-value = 0.01293


#----------------------------------------------------------------------------#
## 6.4. Hospital DDD per patient days ratio graph ----
#----------------------------------------------------------------------------#

(Hospital_DDD_patient_days_graph <- Hospital_DDD_patient_days %>%
   mutate(label = case_when(
     Sector == "Acute Hospitals" ~ paste(upward_arrow,"***",sep=" "),
     Sector == "Chronic Hospitals" ~ equals,
     Sector == "Psychiatric Hospitals" ~ paste(downward_arrow,"*",sep=" ")
     )) %>%
   #mutate(NAP_Target = 11.86)%>%
   mutate(ycoord = case_when(
     Sector == "Acute Hospitals" ~ 450,
     Sector == "Chronic Hospitals" ~ 150,
     Sector == "Psychiatric Hospitals" ~ 50)) %>%
   ggplot()+
   geom_bar(aes(x= Year, y = Value, fill = Sector),position = "dodge", stat = "identity") +
   # geom_hline(aes(yintercept=NAP_Target), colour = "red", linetype = "dashed")+
   scale_fill_manual(values = BELMAP_colourscheme)+
   scale_colour_manual(values = BELMAP_colourscheme)+
   scale_x_continuous(limits = c(2010.5,2026), breaks = seq(2011,2024,1))+
   geom_richtext(aes(x = 2025.5, y = ycoord, 
                     label = label, 
                     fill = Sector), stat = "unique", 
                 colour= "white", show.legend = FALSE)+
   labs(y= "Median DDD per 1000 patient days")&
   moiras_graph_theme()
)

#----------------------------------------------------------------------------#
## 6.5. write to app csv ----
#----------------------------------------------------------------------------#

hosp_did_app <- Hospital_DDD_patient_days %>%
  mutate(icon = case_when(
    Sector == "Acute Hospitals" ~ "upward_arrow",
    Sector == "Chronic Hospitals" ~ "equals",
    Sector == "Psychiatric Hospitals" ~ "downward_arrow")) %>%
  mutate(label = case_when(
    Sector == "Acute Hospitals" ~ "***",
    Sector == "Chronic Hospitals" ~ "",
    Sector == "Psychiatric Hospitals" ~ "*"))
    
write_csv(hosp_did_app, "2_Human_AMC_analysis_outcomes_app_corr.csv", append = T)



#===========================================================================#
# 7. Hospital Ratio broad:narrow ----
#===========================================================================#


Hospital_ratio_broad_narrow <- Human_AMC_Data %>%
  filter(Sector == "Hospital",
         grepl("proportion of glycopeptides, third- and fourth-generation cephalosporins",Measurement))
#----------------------------------------------------------------------------#
## 7.1. correlation analysis - Belgium ----
#----------------------------------------------------------------------------#
#make dataset
Hospital_ratio_broad_narrow_Belgium <- Hospital_ratio_broad_narrow %>%
  filter(Region == "Belgium")

#Normality check
qqnorm(Hospital_ratio_broad_narrow_Belgium$Year_simple, pch =1, frame = FALSE)
qqline(Hospital_ratio_broad_narrow_Belgium$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Hospital_ratio_broad_narrow_Belgium$Value, pch =1, frame = FALSE)
qqline(Hospital_ratio_broad_narrow_Belgium$Value, col = "steelblue", lwd = 2)

qqPlot(Hospital_ratio_broad_narrow_Belgium$Value)   # 2 outliers

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Hospital_ratio_broad_narrow_Belgium$Year_simple) #p = 0,7545 --> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Hospital_ratio_broad_narrow_Belgium$Value) #   p-value = 0.3525--> can treat as normally distributed

# #Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorBelgium <- cor(Hospital_ratio_broad_narrow_Belgium$Year_simple, Hospital_ratio_broad_narrow_Belgium$Value, method = "pearson")
PcortestBelgium <- cor.test(Hospital_ratio_broad_narrow_Belgium$Year_simple, Hospital_ratio_broad_narrow_Belgium$Value, method = "pearson")
PcorBelgium
PcortestBelgium

#cor -0.4858983  p-value = 0.06631

# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorBelgium <- cor(Hospital_ratio_broad_narrow_Belgium$Year_simple, Hospital_ratio_broad_narrow_Belgium$Value, method = "kendall")
KcortestBelgium <- cor.test(Hospital_ratio_broad_narrow_Belgium$Year_simple, Hospital_ratio_broad_narrow_Belgium$Value, method = "kendall")
KcorBelgium
KcortestBelgium

# tau 
# -0.3445016       p-value = 0.07447

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorBelgium <- cor(Hospital_ratio_broad_narrow_Belgium$Year_simple, Hospital_ratio_broad_narrow_Belgium$Value, method = "spearman")
ScortestBelgium <- cor.test(Hospital_ratio_broad_narrow_Belgium$Year_simple, Hospital_ratio_broad_narrow_Belgium$Value, method = "spearman")
ScorBelgium
ScortestBelgium

# rho 
# -0.4557643             p-value 0.08775


(max(Hospital_ratio_broad_narrow_Belgium$Value,na.rm=TRUE)-min(Hospital_ratio_broad_narrow_Belgium$Value,na.rm=TRUE))/mean(Hospital_ratio_broad_narrow_Belgium$Value,na.rm=TRUE) > 0.25

#[1] FALSE

# EQUALS
#----------------------------------------------------------------------------#
## 7.2. Correlation analysis - Europe ----
#----------------------------------------------------------------------------#

# make dataset
Hospital_ratio_broad_narrow_Europe <- Hospital_ratio_broad_narrow %>%
  filter(Region == "Europe")

#Normality check
qqnorm(Hospital_ratio_broad_narrow_Europe$Year_simple, pch =1, frame = FALSE)
qqline(Hospital_ratio_broad_narrow_Europe$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Hospital_ratio_broad_narrow_Europe$Value, pch =1, frame = FALSE)
qqline(Hospital_ratio_broad_narrow_Europe$Value, col = "steelblue", lwd = 2)


qqPlot(Hospital_ratio_broad_narrow_Europe$Value) # 2 outliers

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Hospital_ratio_broad_narrow_Europe$Year_simple) #p = 0,7964 --> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Hospital_ratio_broad_narrow_Europe$Value) # p = .2342 --> can treat as normally distributed

# Pearson (parametric test, assumes linearity and normality - does not apply here) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorEurope <- cor(Hospital_ratio_broad_narrow_Europe$Year_simple, Hospital_ratio_broad_narrow_Europe$Value, method = "pearson")
PcortestEurope <- cor.test(Hospital_ratio_broad_narrow_Europe$Year_simple, Hospital_ratio_broad_narrow_Europe$Value, method = "pearson")
PcorEurope
PcortestEurope

#cor
#0.6893747     p-value = 0.004466


# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorEurope <- cor(Hospital_ratio_broad_narrow_Europe$Year_simple, Hospital_ratio_broad_narrow_Europe$Value, method = "kendall")
KcortestEurope <- cor.test(Hospital_ratio_broad_narrow_Europe$Year_simple, Hospital_ratio_broad_narrow_Europe$Value, method = "kendall")
KcorEurope
KcortestEurope

# tau 
# 0.5428571        p-value = 0.004143

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorEurope <- cor(Hospital_ratio_broad_narrow_Europe$Year_simple, Hospital_ratio_broad_narrow_Europe$Value, method = "spearman")
ScortestEurope <- cor.test(Hospital_ratio_broad_narrow_Europe$Year_simple, Hospital_ratio_broad_narrow_Europe$Value, method = "spearman")
ScorEurope
ScortestEurope

# rho 
# 0.6892857     p-value = 0.005821

# increasing + (**)
#----------------------------------------------------------------------------#
## 7.3. Hospital broad to narrow ratio graph ----
#----------------------------------------------------------------------------#
(Hospital_ratio_broad_narrow_graph <- Hospital_ratio_broad_narrow %>%
   mutate(label = case_when(
     Region == "Belgium" ~ equals,
     Region == "Europe" ~ paste(upward_arrow,"**",sep=" "))) %>%
   #mutate(NAP_Target = 11.86)%>%
   mutate(ycoord = case_when(
     Region == "Belgium" ~ 28,
     Region == "Europe" ~ 38)) %>%
   ggplot()+
   geom_bar(aes(x= Year, y = Value, fill = Region),position = "dodge", stat = "identity") +
   # geom_hline(aes(yintercept=NAP_Target), colour = "red", linetype = "dashed")+
   scale_fill_manual(values = BELMAP_location_colourscheme)+
   scale_colour_manual(values = BELMAP_location_colourscheme)+
   scale_x_continuous(limits = c(2010,2026.5), breaks = seq(2011,2025,1))+
   geom_richtext(aes(x = 2026, y = ycoord,
                     label = label,
                     fill = Region), stat = "unique",
                 colour= "white", show.legend = FALSE)+
   labs(y= "Proportion of Broad spectrum antibacterials (%)")&
   moiras_graph_theme()
)



#----------------------------------------------------------------------------#
## 7.4. Write to app csv ------
#----------------------------------------------------------------------------#

Hospital_ratio_broad_narrow_app <- Hospital_ratio_broad_narrow %>%
  mutate(icon = case_when(
      Region == "Belgium" ~ "equals",
      Region == "Europe" ~ "upward_arrow")) %>%
  mutate(label = case_when(
      Region == "Belgium" ~ "",
      Region == "Europe" ~ "*"))

write_csv(Hospital_ratio_broad_narrow_app, "2_Human_AMC_analysis_outcomes_app.csv", append = T)
#===========================================================================#
# 8. Hospital proportional consumption ATC groups ----
#===========================================================================#

#----------------------------------------------------------------------------#
## 8.1. Make dataset ----
#----------------------------------------------------------------------------#
# make dataset
Hospital_proportion_consumption <- Human_AMC_Data %>%
  filter(grepl("^Proportion",Measurement))
Hospital_proportion_consumption_lst <- Hospital_proportion_consumption %>%
  split(.$Measurement)


start_data_frame <- tibble(
  "Year" = "",
  "Measurement" = "",
  "ATC_Group" = "",
  "Value"= "",
  "Unit"= "",
  "Sector" = "",
  "Region" = "",
  "Source" = "",
  "LB_label" = "",
  "Year_simple"= "",
  "icon" = "",
  "signif" = ""
)



# RUN-ONCE: uncomment to reinitialise the 10yr outcomes CSV with a header row
# write_csv(start_data_frame, file = "2_Human_AMC_analysis_outcomes.csv")

# Initialises the 10yr outcomes CSV with a header row; run once before the loop.
# write_csv(start_data_frame,file = "2_Human_AMC_analysis_outcomes_10yr_corr.csv")


# list proportions indicators

proportions_categories<- unique(Hospital_proportion_consumption$Measurement)

#make output test results file
dir.create("2_Human_AMC_correlations", showWarnings = FALSE)
capture.output(print("Analysis of Human AMC proportions data"),file = "2_Human_AMC_correlations/proportions_data_analysis.txt")


#make list for overdispersion plots
qq_plot_list<- list()
report_models <- c("Analysis of Human AMC proportions data")


#------------------------------------------------------------------------------#
## 8.2. Make correlation calculations for each category (for loop) ----
#------------------------------------------------------------------------------#

for(i in names(Hospital_proportion_consumption_lst)) {
  
  #select dataset for specific measurement
  
  dataset_proportions <- Hospital_proportion_consumption_lst[[i]]
  
  #=============================#
  # Check assumptions for pearson: qqplots and shapiro-wilk test
  # Write qqplots to a list
  #=============================#
  
  # qqPlot(dataset_proportions$Value)
  # qqPlot_value<- recordPlot()
  # 
  # qqPlot(dataset_proportions$Year)
  # qqPlot_year<- recordPlot()
  # 
  # qq_plot_list[[i]] <- list(
  #   value = qqPlot_value,
  #   year  = qqPlot_year
  # )
  
  # Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
  # Shapiro-Wilk normality test for Year_simple
  Shapiro_value <- shapiro.test(dataset_proportions$Value) 
  Shapiro_year <- shapiro.test(dataset_proportions$Year_simple)
  
  print(paste("Shapiro year: ",Shapiro_year$statistic, Shapiro_year$p.value))
  print(paste("Shapiro value: ", Shapiro_value$statistic, Shapiro_value$p.value))
  
  #=============================#
  # Calculate correlation tests
  #=============================#
  methods <- c("pearson", "kendall", "spearman")
  
  cor_tests <- lapply(methods, function(m)
    cor.test(dataset_proportions$Year_simple,
             dataset_proportions$Value,
             method = m)
  )
  
  names(cor_tests) <- methods
  
  
  Pcortest_Value <- cor_tests$pearson
  Scortest_Value <- cor_tests$spearman
  Kcortest_Value <- cor_tests$kendall
  
  
  #=============================#
  # Select model and extract direction if signif
  #=============================#
  
  # Select model
  
  if(Shapiro_value$p.value >  0.05 ){   # if Shapiro > 0.05 - can be treated as normally distributed
    select_correlation_value <-  Pcortest_Value$estimate
    select_correlation_pvalue <-  Pcortest_Value$p.value
    print(paste("Pearson selected", select_correlation_value, select_correlation_pvalue ))
  }else if(Shapiro_value$p.value <  0.05){ # if Shapiro < 0.05 - not normally distributed
    select_correlation_value <-  Scortest_Value$estimate
    select_correlation_pvalue <-  Scortest_Value$p.value
    print(paste("Spearman",select_correlation_value, select_correlation_pvalue ))
  }else{
    print(paste("ERROR no model selected for",i))
  }
  
  #if signif - extract direction and stars of model
  
  model_icon <- select_icon_cor(correlation = select_correlation_value,
                            pvalue = select_correlation_pvalue, 
                            values = dataset_proportions$Value)
  
  signif <- significance_stars(select_correlation_pvalue)
  
  
  
  #=============================#
  # Write report to manually check if correlation tests are aligned
  #=============================#
  
  # report_models <- c(
  #   report_models,
  #   
  #   "====================================================",
  #   paste("Re Analysis (after data correction) for:", i),
  #   "====================================================",
  #   sprintf("Number of observations: %d", nrow(dataset_proportions)),
  #   "",
  #   
  #   "----- Testing Normality of year -----",
  #   capture.output(Shapiro_year),
  #   "",
  #   
  #   "----- Testing Normality of Values -----",
  #   capture.output(Shapiro_value),
  #   "",
  #   
  #   "#----- Pearson (parametric test, assumes linearity and normality) -----",
  #   capture.output(Pcortest_Value),
  #   "",
  #   
  #   "----- Kendall (non-parametric test) -----",
  #   capture.output(Kcortest_Value),
  #   "",
  #   
  #   "----- Spearman (non-parametric test) -----",
  #   capture.output(Scortest_Value),
  #   ""
  # )
  

  dataset_proportions_analysis <- dataset_proportions %>%
    mutate(icon = model_icon) %>%
    mutate(signif = signif)
  
  # Save output to dataframe for graphs
  
  write_csv(dataset_proportions_analysis,file = "2_Human_AMC_analysis_outcomes_10yr_corr.csv", append = TRUE)
  
  # write to app csv
  
  write_csv(dataset_proportions_analysis,file =  "2_Human_AMC_analysis_outcomes_app_corr.csv", append = TRUE)
  

  
}

#------------------------------------------------------------------------------#
## 8.3. Storage of calculations and plots ----
#------------------------------------------------------------------------------#

# Store QQ-plots to manually check assumptions for pearson---------------------#

pdf("QQ_plots_human_AMC_dataset_proportions.pdf", width = 11, height = 6)
for(i in names(qq_plot_list)){
  replayPlot(qq_plot_list[[i]]$value)
  title(main = paste(i, "- Values"))
  
  replayPlot(qq_plot_list[[i]]$year)
  title(main = paste(i, "- Years"))
}
dev.off()

# Store txt file to manually check the results-------------------------------#
writeLines(report_models, "2_Human_AMC_proportions_analysis.txt")

#----------------------------------------------------------------------------#
## 8.4. Hospital proportions graphs ----
#----------------------------------------------------------------------------#

Hospital_proportions_graph_data <-read.csv("2_Human_AMC_analysis_outcomes_10yr.csv", header = TRUE)



unique(Hospital_proportions_graph_data$Measurement)
# Hospital proportions ratio graph 
(Hospital_proportions_graph <- Hospital_proportions_graph_data %>%
   mutate(ycoord = 10,
          Antibiotic = case_when(
            grepl("glycopeptides",Measurement) ~ "Glycopeptides",
            grepl("CSP",Measurement) ~ "3rd and 4th generation\ncephalosporins",
            grepl("FQ",Measurement) ~ "Fluoroquinolones",
            grepl("Polymixins",Measurement) ~ "Polymixins",
            grepl("piperacillin",Measurement) ~ "Piperacillin + INH",
            grepl("Linezolid",Measurement) ~ "Linezolid",
            grepl("carbapenems",Measurement) ~ "Carbapenems",
            grepl("monobactams", Measurement) ~ "Monobactams"
          )) %>%
   filter(!is.na(Antibiotic)) %>%
   mutate(label_icon = case_when(
     icon == "upward_arrow" ~ upward_arrow,
     icon == "downward_arrow" ~ downward_arrow,
     icon == "equals" ~ equals,
     icon == "oscilate" ~ oscillate,
     .default = ""
   )) %>%
   mutate(label = if_else((is.na(signif) | signif == ""), label_icon, paste(label_icon,signif,sep=" "))) %>%
   ggplot()+
   geom_bar(aes(x= Year, y = Value),position = "dodge", stat = "identity", fill = "#3288bd") +
   # geom_hline(aes(yintercept=NAP_Target), colour = "red", linetype = "dashed")+
   facet_wrap(~Antibiotic, nrow=2) +
 #  scale_fill_manual(values = BELMAP_Human_AntiB_colourscheme )+
 #  scale_colour_manual(values = BELMAP_Human_AntiB_colourscheme )+
   scale_y_continuous(limits = c(0,100), breaks = seq(0,100,25))+
   scale_x_continuous(limits = c(2010,2025.5), breaks = seq(2011,2024,1))+
   geom_richtext(aes(x = 2024.5, y = ycoord,
                     label = label), stat = "unique", fill = "#3288bd",
                 colour= "white", show.legend = FALSE)+
   labs(y= "Proportion of hospital antimicrobial consumption (%)")&
   moiras_graph_theme()
)

### 8.5. Calculate difference with 10 years ago
Hospital_proportions_10_years_diff <- Hospital_proportions_graph_data%>%
  filter(Year %in% c(2016,2025))%>%
  dplyr::select(-Year_simple)%>%
  # group_by(ATC_Group, Measurement)%>%
  pivot_wider(names_from = Year, values_from = Value) %>%
  mutate(
    Difference = `2025` - `2016`
  )
  

#===========================================================================#
# 9. Total consumption WHO aware ------------------------------------
#===========================================================================#

#----------------------------------------------------------------------------#
## 9.1. Make dataset ----
#----------------------------------------------------------------------------#

Belgium_aware <- Human_AMC_Data %>%
  filter(Measurement == "WHO AWARE")

Belgium_aware_access <- Belgium_aware %>%
  filter(`ATC group` == "Access")
#----------------------------------------------------------------------------#
## 9.2. Correlation analysis - Belgium ----
#----------------------------------------------------------------------------#


# Normality check
qqnorm(Belgium_aware_access$Year_simple, pch =1, frame = FALSE)
qqline(Belgium_aware_access$Year_simple, col = "steelblue", lwd = 2)

qqnorm(Belgium_aware_access$Value, pch =1, frame = FALSE)
qqline(Belgium_aware_access$Value, col = "steelblue", lwd = 2)

qqPlot(Belgium_aware_access$Value)  # 2 outliers  

# Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
# Shapiro-Wilk normality test for Year_simple
shapiro.test(Belgium_aware_access$Year_simple) #p = 0.7545--> can treat as normally distributed

# Shapiro-Wilk normality test for Value
shapiro.test(Belgium_aware_access$Value) #  p-value = 0.078 --> can treat as normally distributed (borderline)
# 
# #Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
PcorBelgium <- cor(Belgium_aware_access$Year_simple, Belgium_aware_access$Value, method = "pearson")
PcortestBelgium <- cor.test(Belgium_aware_access$Year_simple, Belgium_aware_access$Value, method = "pearson")
PcorBelgium
PcortestBelgium
# cor 0.8044899    p-value = 0.0002988

# Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
KcorBelgium <- cor(Belgium_aware_access$Year_simple, Belgium_aware_access$Value, method = "kendall")
KcortestBelgium <- cor.test(Belgium_aware_access$Year_simple, Belgium_aware_access$Value, method = "kendall")
KcorBelgium
KcortestBelgium

# tau 
# 0.5428571     p-value = 0.004143

# Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
ScorBelgium <- cor(Belgium_aware_access$Year_simple, Belgium_aware_access$Value, method = "spearman")
ScortestBelgium <- cor.test(Belgium_aware_access$Year_simple, Belgium_aware_access$Value, method = "spearman")
ScorBelgium
ScortestBelgium

# rho 
# 0.7321429          p-value = 0.002733


#----------------------------------------------------------------------------#
## 9.3. WHO AWARE graph ----
#----------------------------------------------------------------------------#

(Belgium_aware_graph <- Belgium_aware %>%
   mutate(class = ordered(`ATC group`, levels = c("Access", "Watch", "Reserve", "Unclassified"))) %>%
   mutate(label =  paste(upward_arrow,"**",sep=" "),
          EC_Target = 65,
          WHO_Target = 70,
          ycoord = 65) %>%
   ggplot()+
   geom_bar(aes(x= Year, y = Value, fill = class),position = position_stack(reverse = TRUE), stat = "identity") +
   geom_hline(aes(yintercept=EC_Target), colour = "red", linetype = "dashed")+
   geom_hline(aes(yintercept=WHO_Target), colour = "black", linetype = "dashed")+
   scale_fill_manual(values = BELMAP_colourscheme)+
   scale_colour_manual(values = BELMAP_colourscheme)+
   scale_x_continuous(limits = c(2010,2026.5), breaks = seq(2011,2025,1))+
   geom_richtext(aes(x = 2026.5, y = ycoord, 
                     label = label),fill = "#a6cee3", stat = "unique", 
                 colour= "white", show.legend = FALSE)+
   labs(y= "Proportion of total consumption\nby AWARE category")&
   moiras_graph_theme()
)




Hospital_consumtion_per_cat <- left_join(Hospital_proportion_consumption, Hospital_DID_Belgium[,c("Year", "Value")], by = "Year")%>%
  mutate(DID_consumption_category = Value.x*Value.y/100)





