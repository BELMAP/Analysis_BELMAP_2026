##################################################################--
#----------------- 99.5 - Check model agreement humans ------------
##################################################################--
# This script performs a check for the data of chapter 7 
# (data chapter 5) of BELMAP 2026: Human_AMR. Specifically, it checks whether the models agree,
# when different selection criteria were used, as defined in the functions. 
# When models did not agree, a manual check was performed.
#  

# Contents ----
# 1. Load libraries, set up environment
# 2. For data from NRCs 
# 3. For data from ECDC
# 4. Written summary
# 5. Change models that have to be changed


#===========================================================================#
# 1. Load libraries, set up environment ----
#===========================================================================#


source("00_setup.R")
source("00_Functions_BELMAP_AMR_analysis.R")
library(AICcmodavg)
library(pscl)
library(performance)
library(kableExtra)
library(flextable)
library(ftExtra)


#===========================================================================#
# 2. For data from NRCs ----
#===========================================================================#


#---------------------------------------------------#
## 2.1. Load and clean data ----
#---------------------------------------------------#
pathogens_nECDC <- c("Candida","H.influenzae","H.pylori",
                     "M.genitalum","M.pneumoniae","M.tuberculosis","N.gonorrhea",
                     "Salmonella_invasive", "Shigella")
Pathogens_data_nECDC <- list()

for (pathogen in pathogens_nECDC){
  df <- read.csv2(paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen,
                         "/Human_AMR_2026_", pathogen, ".csv")) %>%
    filter(!is.na(Antibiotic)) %>%
    mutate(Surveillance = "NRC",
           Matrix = "NRC_isolates",
           Percent_resistant = as.numeric(str_replace(Percent_resistant,",",".")),#decimal comma --> decimal point
           Sample_size = as.numeric(str_replace(Sample_size,",",".")),
           Number_resistants = as.numeric(str_replace(Number_resistants,",",".")),
           Region = "Belgium",
           category = paste(Pathogen,Antibiotic, Region,Matrix, sep = "_")) %>%
    filter(
      !is.na(Percent_resistant),
      !is.na(Number_resistants),
      !is.na(Sample_size),
      Sample_size > 0
    ) %>%
    group_by(category) %>%
    mutate(min_year = min(Year),
           max_year = max(Year),
           data_length = max_year-min_year,
           Year_simple = Year - min_year,
           Year_recent = case_when(
             data_length > 9 & Year > 2020 ~ "Y",
             data_length > 9 & Year <2021  ~ "N",
             TRUE                                   ~ NA_character_
           )
    )
  
  Pathogens_data_nECDC[[pathogen]] <- df
  
}
# Define categories for which you have to run the models

Pathogens_data_nECDC_all_categories <- bind_rows(Pathogens_data_nECDC)
Pathogens_data_nECDC_all_categories <- read.csv2("5_Human_AMR_data_clean_analysis_nECDC.csv")
all_categories <- unique(Pathogens_data_nECDC_all_categories$category)
excluded_categories <- c("M. genitalium_Macrolide_Belgium_NRC_isolates" , "M. pneumoniae_Macrolide_Belgium_NRC_isolates", 
                         "M. genitalium_Macrolide and Fluoroquinolone_Belgium_NRC_isolates", "C. parapsilosis_Fluconazole_Belgium_NRC_isolates")
included_categories <- setdiff(all_categories, excluded_categories)


Pathogens_data_nECDC_by_category <- Pathogens_data_nECDC_all_categories %>%
  filter(category %in% included_categories) %>%
  split(.$category)

check_model_lst <- list()

#---------------------------------------------------#
## 2.2. Run check loops ----
#---------------------------------------------------#

for(i in names(Pathogens_data_nECDC_by_category)){
  #-----------------------------------------#
  ### A. Subset data 
  #-----------------------------------------#
  dataset_analysis <- Pathogens_data_nECDC_by_category[[i]]
  
  #-----------------------------------------#
  ### B. Fit models----
  #-----------------------------------------#
  
  ### Fit Poisson and Negative Binomial (NB) models --------------------------#
  
  fit_models_lst <- fit_pois_nb(dataset_analysis, category = i)
  
  glmpoissonirr <- fit_models_lst$poisson$pois_selected
  NB <- fit_models_lst$nb$nb_selected
  
  #-----------------------------------------#
  ### B. Check model selection----
  #-----------------------------------------#
  
  select_model_lst <- select_pois_vs_nb(poisson_model = glmpoissonirr, 
                                        nb_model= NB, 
                                        dataset = dataset_analysis, category = i)
  
  check_model_lst[[i]] <- check_model_selection(glmpoissonirr, NB, dataset_analysis, category = i)
  

}

#===========================================================================#
# 2. For data from ECDC ----
#===========================================================================#

#---------------------------------------------------#
## 2.1. Data preparation ---------------------------------------------------
#---------------------------------------------------#

ECDC_data_combined <- read_csv2(paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/ECDC_surveillance_data_combined_2026_download.csv")) %>%
  group_by(category) %>%
  mutate(min_year = min(Year),
         max_year = max(Year),
         data_length = max_year-min_year,
         Year_simple = Year - min_year,
         Year_recent = case_when(
           data_length > 9 & Year > 2020 ~ "Y",
           data_length > 9 & Year <2021  ~ "N",
           TRUE                                   ~ NA_character_
         )
  )

ECDC_data_by_category_lst <- ECDC_data_combined %>%
  split(.$category)


#---------------------------------------------------#
## 2.2. Run check loops ----
#---------------------------------------------------#
for(i in names(ECDC_data_by_category_lst)){
  #-----------------------------------------#
  ### A. Subset data 
  #-----------------------------------------#
  dataset_analysis <- ECDC_data_by_category_lst[[i]]
  
  #-----------------------------------------#
  ### B. Fit models----
  #-----------------------------------------#
  
  ### Fit Poisson and Negative Binomial (NB) models --------------------------#
  
  fit_models_lst <- fit_pois_nb(dataset_analysis, category = i)
  
  glmpoissonirr <- fit_models_lst$poisson$pois_selected
  NB <- fit_models_lst$nb$nb_selected
  anova(NB, test = "Chisq")
  
  
  #-----------------------------------------#
  ### B. Check model selection----
  #-----------------------------------------#
  
  select_model_lst <- select_pois_vs_nb(poisson_model = glmpoissonirr, 
                                        nb_model= NB, 
                                        dataset = dataset_analysis, category = i)
  
  check_model_lst[[i]] <- check_model_selection(glmpoissonirr, NB, dataset_analysis, category = i)
  
  
}

#===========================================================================#
# 4. Written summary----
#===========================================================================#

# ===============================================#
# "N. gonorrhea_Ciprofloxacin_Belgium_NRC_isolates" 
# ===============================================#
# Overdispersal but Poisson (according to )
# "N. gonorrhea_Ciprofloxacin_Belgium_NRC_isolates" #(difference in significance)

# ===============================================#
# "C. glabrata_Anidulafungine_Belgium_NRC_isolates" #()
# ===============================================#
# C. glabrata_Anidulafungine_Belgium_NRC_isolates NB test fits better then Poisson according to LRtest 
# C. glabrata_Anidulafungine_Belgium_NRC_isolates Poisson selected with delta value:  -1.130243 |P lrtest:  0.03784309 
# [1] "CHECK OUTPUTS - poisson selected but poss overdispersal for  C. glabrata_Anidulafungine_Belgium_NRC_isolates"
# All models do not give a significant difference over time --> ignore

# ===============================================#
# "Shigella spp._ESBL_Belgium_NRC_isolates"
# ===============================================#
# Shigella spp._ESBL_Belgium_NRC_isolates: Poisson test fits better then NB according to LRtest
# AIC favors NB
# "CHECK OUTPUTS - poisson selected but poss overdispersal for
# BUT: 
# NB vs NB2: interaction is significant BUT lrtest fits better
# NB selected because 

# ===============================================#
# E.coli_Aminopenicillins_Neighbours_Blood_CSF NB selected
# ===============================================#
#[1] "CHECK OUTPUTS - NB selected but no overdispersal for  E.coli_Aminopenicillins_Neighbours_Blood_CSF"
# E.coli_Aminopenicillins_Neighbours_Blood_CSF NB selected | delta value:  -38.33143 |P lrtest:  4.491656e-11
# overdispersal: p = 0.1091 
# Two models (NB and Poisson) largely correspond BUT Poisson more significant
# Not shown on graph -- not further analyzed

# ===============================================#
# E. faecium_High-level gentamicin_Europe_Blood_CSF
# ===============================================#
# E. faecium_High-level gentamicin_Europe_Blood_CSF NB selected | delta value:  -28.97009 |P lrtest:  2.620352e-08 
# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  E. faecium_High-level gentamicin_Europe_Blood_CSF
# p overdispersion = 0.05
# NB model is less significant
# Not shown on graph -- not further analyzed

# ===============================================#
# K.pneumoniae_3GC_Neighbours_Blood_CSF
# ===============================================#
# K.pneumoniae_3GC_Neighbours_Blood_CSF NB selected | delta value:  -182.947 |P lrtest:  8.414827e-41 
# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  K.pneumoniae_3GC_Neighbours_Blood_CSF"
# Dispersion graph shows a bit overdispersion
# NB could be a bit 
# Not shown on graph -- not further analyzed

# ===============================================#
# K.pneumoniae_Aminoglycosides_Neighbours_Blood_CSF
# ===============================================#
# K.pneumoniae_Ciprofloxacin_Neighbours_Blood_CSF NB selected | delta value:  -69.68801 |P lrtest:  5.360024e-18 
# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  K.pneumoniae_Ciprofloxacin_Neighbours_Blood_CSF"
# dp is 20 and p value of overdispersion test = 0.07 (~0.05) --> probable overdispersion
# Not shown on graph -- not further analyzed

# ===============================================#
# K.pneumoniae_Ciprofloxacin_Neighbours_Blood_CSF
# ===============================================#
# K.pneumoniae_Ciprofloxacin_Neighbours_Blood_CSF NB selected | delta value:  -69.68801 |P lrtest:  5.360024e-18 
# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  K.pneumoniae_Ciprofloxacin_Neighbours_Blood_CSF"
# dp is 23 and p value of overdispersion test = 0.07 (~0.05) --> probable overdispersion
# Not shown on graph -- not further analyzed

# ===============================================#
# K.pneumoniae_MDR_Europe_Blood_CSF
# ===============================================#
# K.pneumoniae_MDR_Neighbours_Blood_CSF NB selected | delta value:  -154.4542 |P lrtest:  1.410567e-34 
# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  K.pneumoniae_MDR_Neighbours_Blood_CSF"
# overdispersion testp-value = 0.06245; dp =18.8
# All models agree on the parameters

# ===============================================#
# P. aeruginosa_3GC_Neighbours_Blood_CSF 
# ===============================================#
# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  P. aeruginosa_3GC_Neighbours_Blood_CSF"
# AIC and LRTest take Poisson --> CHANGE TO POISSON!
# Not shown on graph -- not further analyzed

# ===============================================#
# P. aeruginosa_Aminoglycosides_Neighbours_Blood_CSF
# ===============================================#

# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  P. aeruginosa_Aminoglycosides_Neighbours_Blood_CSF"
# Dp = 3.37; overdispersion test: p = 0.09
# Both models have the same parameter with same significance level
# Not shown on graph -- not further analyzed


# ===============================================#
# P. aeruginosa_MDR_Neighbours_Blood_CSF
# ===============================================#
# Check outputs: Model selection ambiguity
# Both AIC tests favour Poisson, LRtest favours NB
# No overdispersion (dp = 1.97; p = 0.25)
# Favour Poisson?
# ----- Retain Poisson ----#

# ===============================================#
# S. aureus_Methicillin_Neighbours_Blood_CSF
# ===============================================#
# "CHECK OUTPUTS - NB selected but no overdispersal for  S. aureus_Methicillin_Neighbours_Blood_CSF"
# Both AIC tests favour Poisson, LRtest favours NB
# No significant overdispersion, but dp = 13; p-value=0.065
# Poisson and NB have same parameters and same significance
# ----- Retain Poisson ----#




#===========================================================================#
# 5. Change models that have to be changed----
#===========================================================================#
# " # Poisson to NB -- same labels though
# Shigella_ESBL_...
 ### N. gonorrhea_Ciprofloxacin_Belgium_NRC_isolates----

df_raw <- read.csv2(paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/N.gonorrhea/Human_AMR_2026_N.gonorrhea.csv")) %>%
  filter(!is.na(Antibiotic)) %>%
  mutate(Surveillance = "NRC",
         Matrix = "NRC_isolates",
         Percent_resistant = as.numeric(str_replace(Percent_resistant,",",".")),#decimal comma --> decimal point
         Sample_size = as.numeric(str_replace(Sample_size,",",".")),
         Number_resistants = as.numeric(str_replace(Number_resistants,",",".")),
         Region = "Belgium",
         category = paste(Pathogen,Antibiotic, Region,Matrix, sep = "_")) %>%
  group_by(category) %>%
  mutate(min_year = min(Year),
         max_year = max(Year),
         data_length = max_year-min_year,
         Year_simple = Year - min_year,
         Year_recent = case_when(
           data_length > 9 & Year > 2020 ~ "Y",
           data_length > 9 & Year <2021  ~ "N",
           TRUE                                   ~ NA_character_
         )
  )
df_raw_lst <- df_raw%>%
  split(.$category)
# category to change
i <- "N. gonorrhea_Ciprofloxacin_Belgium_NRC_isolates"

#-----------------------------------------#
### A. Subset data 
#-----------------------------------------#
dataset_analysis <- df_raw_lst[[i]]
print(i)

#-----------------------------------------#
### B. Fit and select NB model----
#-----------------------------------------#

### Fit Poisson and Negative Binomial (NB) models --------------------------#

fit_models_lst <- fit_pois_nb(dataset_analysis, category = i)
NB <- fit_models_lst$nb$nb_selected
selected_model <- NB
coef_table <- coef(summary(selected_model))
n_coef <- nrow(coef_table)

#-----------------------------------------#
### C. Predict dataset ----
#-----------------------------------------#

predict_data <- predict_glm(selected_model = selected_model, 
                            dataset = dataset_analysis, category = i)
#Save in a second dataframe (NOT THE SAME -- keep record!)
predicted_dataset_filename <- paste0("6_Human_AMR_GLM_predictions/GLM_predictions_",i,"_NB_model.csv")
write.csv2(predict_data, predicted_dataset_filename)

graph_data <- left_join(dataset_analysis,predict_data, by = c("Year","Year_simple", "Year_recent")) %>%
  dplyr::select(Year, Pathogen, Region, Surveillance,
                Matrix, Antibiotic, Year_recent,
                Percent_resistant, Percent_resistant_predict,
                CI_upper,CI_lower, Sample_size.x,p.value,
                recent_years_sign, icon, signif_level_raw)
graph_data$N_test <- "NA"
graph_data$change_in_sig <- "NA"
graph_data$category <- i

#-----------------------------------------#
### write to the updated dataset
#-----------------------------------------#
graph_data_read<- read_csv2("5_Human_AMR_data_and_GLM_predictions_version01.csv")
graph_data_read_lst <- graph_data_read %>%
  split(.$category)
graph_data_to_write <- graph_data_read_lst 
graph_data_to_write[[i]] = graph_data

# Take note in document
outdir <- paste0("6_Human_AMR_GLM_output_summaries/GLM_output_", i, ".txt")
capture.output(paste("CHANGED MODEL for: ", i, "from Poisson to NB because of overdispersion"), file = outdir,  append = TRUE)

### Shigella spp._ESBL_Belgium_NRC_isolates ----

i <- "Shigella spp._ESBL_Belgium_NRC_isolates"
