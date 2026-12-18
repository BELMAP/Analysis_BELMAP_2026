##################################################################--
#----------------- 99.5 - Check model agreement humans ------------
##################################################################--
# This script performs a check for the data of chapter 10
# (data chapter 8) of BELMAP 2026: 8_AMR_in_Veterinary_pathogens_2026_v01.
# Specifically, it checks whether the models agree,
# when different selection criteria were used, as defined in the functions. 
# When models did not agree, a manual check was performed.
#  

# Contents ----
# 1. Load libraries, set up environment
# 2. For non-mastitis cases 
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
# 2. For non-mastitis cases ----
#===========================================================================#

#---------------------------------------------------#
## 2.1. Load data
#---------------------------------------------------#
vet_path_data_raw <- read_csv2(paste0(DATA_ROOT, "/Data/2.AMR/Veterinary_AMR/Veterinary_AMR_2026.csv"),
                               na = c("", "NA", "-"),
                               trim_ws = TRUE
) %>%
  mutate(Antibiotic1= str_to_title(Antibiotic)) %>%
  mutate(Antibiotic = case_when(
    grepl("Tmpsmx",Antibiotic1) ~ "TMP-SMX",
    grepl("Penicilline_g",Antibiotic1) ~ "Penicilline G",
    grepl("Tmp-Smx",Antibiotic1) ~ "TMP-SMX",
    grepl("Amx_clav",Antibiotic1) ~ "Amoxyclav",
    .default = Antibiotic1)) %>%
  dplyr::select(Year,Antibiotic,Percent_resistance,Sample_size,Number_resistant,Source,Bacteria, Indication, Data_source)

#---------------------------------------------------#
## 2.2. clean data---------
#---------------------------------------------------#

vet_path_data_clean_analysis <- vet_path_data_raw %>%
  group_by(Year,Antibiotic,Source,Bacteria) %>% 
  summarise(Sample_size = sum(Sample_size, na.rm=TRUE), #take sum of the sample sizes from different data sources
            Number_resistants = sum(Number_resistant, na.rm=TRUE),  #take sum of the resistant sizes from different data sources
            Percent_resistant = Number_resistants/Sample_size*100) %>%
  ungroup() %>%
  filter(!(Sample_size == 0)) %>%
  mutate(category = paste(Bacteria,Antibiotic,Source, sep = "_"))

#---------------------------------------------------#
##  2.3. Calculate variables used -------
#---------------------------------------------------#

vet_path_data_clean_analysis <- vet_path_data_clean_analysis %>%
  group_by(category)%>%
  mutate(Year = as.numeric(Year),
         min_year= min(Year),
         max_year = max(Year),
         Year_simple = Year - min_year,
         n_years = n(),
         Year_recent = case_when(
           (max_year - min_year) > 9 & Year > 2020 ~ "Y",
           (max_year - min_year) > 9 & Year <2021  ~ "N",
           TRUE                                   ~ NA_character_
         ))%>%
  ungroup()
#---------------------------------------------------#
##  2.4. Identify categories to run tests on------
#---------------------------------------------------#
# Excluded:  samples where any sample size < 30; 
#            samples with < 3 years of measurement,
#            samples where totally no resistance is observed
#            samples from mastitis are separately analysed

category_summary <- vet_path_data_clean_analysis %>%
  group_by(category) %>%
  summarise(
    n_years = n(),
    num_years_under_30 = sum(Sample_size < 30, na.rm = TRUE),
    mastitis = any(Source == "Cattle_udder"),
    no_resistance = sum(as.numeric(Percent_resistant), na.rm = TRUE) == 0,
    .groups = "drop"
  )

categories_under_30 <- category_summary %>%
  filter(num_years_under_30 > 0) %>%
  pull(category)

categories_mastitis <- category_summary %>%
  filter(mastitis) %>%
  pull(category)

categories_too_few_data_points <- category_summary %>%
  filter(n_years < 3) %>%
  pull(category)

categories_no_resistance <- category_summary %>%
  filter(no_resistance) %>%
  pull(category)

categories_out_glm <- unique(c(
  categories_under_30,
  categories_mastitis,
  categories_too_few_data_points,
  categories_no_resistance
))
categories_in_glm <- setdiff(unique(vet_path_data_clean_analysis$category),
                             categories_out_glm)


data_by_category_lst <- vet_path_data_clean_analysis %>%
  split(.$category)
check_model_vet_path_lst <- list()

#---------------------------------------------------#
## 2.5. Run check loops ----
#---------------------------------------------------#

for(i in categories_in_glm){
  #-----------------------------------------#
  ### A. Subset data 
  #-----------------------------------------#
  dataset_analysis <- data_by_category_lst[[i]]
  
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
  check_model_selection(glmpoissonirr, NB, dataset_analysis, category = i)
  check_model_vet_path_lst[[i]] <- check_model_selection(glmpoissonirr, NB, dataset_analysis, category = i)
  
  
}

#===========================================================================#
# 3. For mastitits cases ----
#===========================================================================#

#---------------------------------------------------#
## 3.1. Data preparation----
#---------------------------------------------------#


mastitis_data_total <- read.csv2("mastitis_data_total_2026.csv")%>%
  group_by(category)%>%
  rename(Number_resistants = Number_resistant)%>%
  mutate(Year = as.numeric(Year),
         min_year= min(Year),
         max_year = max(Year),
         Year_simple = Year - min_year,
         n_years = n(),
         Year_recent = NA,
         Indicator = str_replace(category, ".*_","")
  )

combined_categories_mast <- unique(mastitis_data_total$category)
mastitis_data_lst <- mastitis_data_total %>%
  split(.$category)

check_model_mastitits_lst <- list()

#---------------------------------------------------#
## 3.2. Run check loops ----
#---------------------------------------------------#

for(i in combined_categories_mast){
  #-----------------------------------------#
  ### A. Subset data 
  #-----------------------------------------#
  dataset_analysis <- mastitis_data_lst[[i]]
  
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
  check_model_selection(glmpoissonirr, NB, dataset_analysis, category = i)
  check_model_mastitits_lst[[i]] <- check_model_selection(glmpoissonirr, NB, dataset_analysis, category = i)
  
  
}

#===========================================================================#
# 4. Written summary ----
#===========================================================================#

#============================================#
#  M. haemolytica_Doxycycline_pulmonary
#============================================#
#[1] "CHECK OUTPUTS - poisson selected but poss overdispersal for  M. haemolytica_Doxycycline_pulmonary"
# All models favor Poisson; parameters Poisson and NB are similar and identical
# Overdispersion: dp = 2.25; p = 0.042
# ----- Change to NB ----#

# RUN QUASIPOISSON???

#============================================#
#  M. haemolytica_TMP-SMX_pulmonary
#============================================#
# [1]  M. haemolytica_TMP-SMX_pulmonary --  Poisson selected but lrtest favors NB
# NB does not give a significant decrease, but significant according to Poisson?
# Overdispersion: dp = 2.6; not significant (p = 0.10)

# RUN QUASIPOISSON???


#============================================#
# A. pleuropneumoniae_Benzylpenicilline_Swine_inner_organs
#============================================#
# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  A. pleuropneumoniae_Benzylpenicilline_Swine_inner_organs"
# No overdispersal: dp = 6.9; p-value = 0.09
# All selection methods favour NB and both NB and Poisson have similar parameters. 
# NB is less significant though. 
# ---- NB RETAINED----#

#============================================#
# E. coli_Cefazoline_Cattle_udder
#============================================#
# CHECK RESULTS FOR CATEGORY E. coli_Cefazoline_Cattle_udder - Selection of models is ambiguous.
# Overdispersion: not significant, BUT dp = 4, p = 0.09
# Poisson according to AICc, NB according to other two
# Poisson and NB both have a significant year_simple of ~0.14, 
#    BUT: NB is less significant (only 1 *)
# ---- Change to NB ---- #

#============================================#
# E. coli_Amoxyclav_Clinical mastitis
#============================================#
# CHECK RESULTS -- Selection of models is ambiguous.
# Overdispersion: not significant, BUT dp = 4.9, p = 0.09
# Poisson according to AICc, NB according to other two
# Poisson and NB both have a significant year_simple of ~0.14, 
#    BUT: NB is less significant (only 1 *)
# ---- Change to NB ---- #

#============================================#
# E coli_Cefazoline_Clinical mastitis
#============================================#
# CHECK RESULTS  -- Selection of models is ambiguous.
# LRTest favours NB, AIC and AICc Poisson. 
    # However, difference in AIC is small
    # Overdispersion: not seen but 
    # Both NB and Poisson give a significant incrase over time, but significance level varies
    # Also: delta AIC first = -1.9 ~> NB is a bit better 
# ----- Change to NB ----#

# Models to recheck



# Models to change 
"M. haemolytica_TMP-SMX_pulmonary" # Poisson -->NB
"M. haemolytica_Doxycycline_pulmonary" # Poisson selected but overdispersal -->NB

"E. coli_Cefazoline_Cattle_udder" # Poisson (AICc) --> NB
"E. coli_Cefazoline_Clinical mastitis" # Poisson -->NB

