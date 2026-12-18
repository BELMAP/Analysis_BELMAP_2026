#--------------8. AMR in Veterinary Pathogens-------------------------------------------------------

# This script outlines the data analysis for Chapter 8 of the 2025 BELMAP report, namely it:
# a)	Uploads and combines the data
# b)	Cleans names (e.g. some in all caps etc.)
# c)	Per pathogen /indicator:
#   i.	Fits glm models with poisson and neg binom distributions
#   ii.	Checks for overdispersion, model fit and zero inflation, 
#   iii.	Compares these test values – if there is no overdispersion and the poisson model fit is better (by AIC and chi-square anova) select poisson model, if there is overdispersion and NB model fit is better select NB model, if there is disparity then flag a warning but select the model with best fit. 
#   iv.	Output message from zero inflation test and print all model and test outputs to a log file per host/pathogen/indicator for manual inspection, particularly if warning is flagged. – I no longer automatically run the zero-inflated models as the majority of the data contains no zeros- but the script includes the script to run and assess the ZI models, commented out, that can be run for specific cases if a warning of possible ZI is identified.
#   v.	Generate a dataset of predicted values based on the best fit model, which is used to plot the best fit model
#   vi.	Add Confidence intervals to this predicted dataset – based on the link function of the model (extract link function fit and standard error from best fit model, make columns of CI (fitted value +/- 2*SE based on link function, https://fromthebottomoftheheap.net/2018/12/10/confidence-intervals-for-glms/),
#   vii.	Identify p-value and coefficient for time variable in best fit model: 
#             •	if model shows significant change over time then identify direction of coefficient – if positive then assign model label to be upward arrow plus number of * based on model p-value,  
#             •	if model shows significant change over time and direction of coefficient is negative then assign model label to be downward arrow plus number of * based on model p-value; 
#             •	if non-significant but the range (max-min value) is greater than 25% of mean then assign “oscillating” icon, 
#             •	if non-significant but range < 0.25% of mean then assign “equals” icon. 
#   viii.	Generate plot coordinates for model icons based on ranking and number of indicators per graph (to standardise location of model direction icons in figures)
#   ix.	Combine real dataset with predicted dataset and model labels

# 0. Contents ----
# 1. Load libraries, themes, and shared constants
# 2. Load and combine datasets
# 3. Run models (non-mastitis)
# 4. Adjust p-values for multi-testing
# 5. Add in other data with sample size too small for 
# 6. Run models (mastitis)
# 7. Performing FDR analysis (mastitis)
# 8. Additional calculations for text
# 9. ZI models
# 10. Categories that changed models (non-mastitis)
# 11. Categories that changed models (mastitis)



#       ---> For checks of model selection, see also <---

#           Adjustment_model_agreement.Rmd,
#       99_8_Check_model_agreement_vet_path.R
#----------------------------------------------------------#

#===========================================================================#
# 1. Load libraries, themes, and shared constants ----
#===========================================================================#

source("00_setup.R")
source("00_Functions_BELMAP_AMR_analysis.R")

BELMAP_colourscheme <- BELMAP_colourscheme_AMR

library(AICcmodavg)
library(performance)
library(pscl)

BELMAP_Human_AntiB_colourscheme <- BELMAP_AMR_antibiotic_colourscheme


dir.create("8_Vet_path_AMR_GLM_output_summaries", showWarnings = FALSE)
dir.create("8_Vet_path_AMR_GLM_predictions", showWarnings = FALSE)
dir.create("8_Vet_path_AMR_Dispersion_graphs", showWarnings = FALSE)

#===========================================================================#
# 2. Load and combine datasets ----
#===========================================================================#

#---------------------------------------------------#
##  2.1. Load data------
#---------------------------------------------------#

# df_arsia <- read_excel(paste0(DATA_ROOT, "Data/Raw/Copie de Veterinary_AMR_2026_ARSIA.xlsx"))%>%
#   dplyr::select(-`...9`, -`...10`)%>%
#   rename(Indication = `...11`)
# df_dgz <- read_excel(paste0(DATA_ROOT, "Data/Raw/Veterinary_AMR_2026_DGZ_MCC.xlsx"))%>%
#   mutate(Data_source = "DGZ_MCC")
# 
# df_combined <- rbind(df_arsia, df_dgz)%>%
#   filter(!is.na(df_combined$Year))
# 
# write.csv2(df_combined, "C:/Users/IrPo11708/Documents/BELMAP2026_analysis/Data/2.AMR/Veterinary_AMR/Veterinary_AMR_2026.csv")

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
## 2.2. clean data------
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
##  2.3. Calculate variables used ----
#---------------------------------------------------#
vet_path_data_clean_analysis <- vet_path_data_clean_analysis %>%
  group_by(category)%>%
  mutate(Year = as.numeric(Year),
         min_year= min(Year),
         max_year = max(Year),
         Year_simple = Year - min_year,
         n_years = n(),
         Year_recent = case_when(
           max_year != 2025 ~NA_character_,
             (max_year - min_year) > 9 & Year > 2020 ~ "Y",
             (max_year - min_year) > 9 & Year <2021  ~ "N",
           TRUE                                   ~ NA_character_
         ))%>%
  ungroup()
#---------------------------------------------------#
##  2.4. Identify categories to run tests on----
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

#---------------------------------------------------#
## 2.5. Identify all mastitis cases -------
#---------------------------------------------------#

mastitis_data_combined <- vet_path_data_raw[vet_path_data_raw$Source == "Cattle_udder",] %>%
  filter(!is.na(Sample_size)) %>%
  arrange(Bacteria, Antibiotic, Year) %>%
  mutate(Antibiotic1= str_to_title(Antibiotic)) %>%
  mutate(Antibiotic = case_when(
    grepl("Tmpsmx",Antibiotic1) ~ "TMP-SMX",
    grepl("Penicilline_g",Antibiotic1) ~ "Penicilline G",
    grepl("Tmp-Smx",Antibiotic1) ~ "TMP-SMX",
    grepl("Amx_clav",Antibiotic1) ~ "Amoxyclav",
    .default = Antibiotic1)) %>%
  group_by(Year,Antibiotic,Source,Bacteria) %>%
  summarise(Sample_size = sum(Sample_size, na.rm=TRUE),
            Number_resistant = sum(Number_resistant, na.rm=TRUE),
            Percent_resistant = Number_resistant/Sample_size*100) %>%
  ungroup() %>%
  filter(!(Sample_size == 0)) %>%
  mutate(category = paste(Bacteria,Antibiotic,Source, sep = "_"))

 
#---------------------------------------------------# 
## 2.6. Mastititis: clinical vs subclinical-----
#---------------------------------------------------#
# 
mastitis_data_clin_vs_subclin <- vet_path_data_raw %>%
  filter(grepl("Cattle_udder",Source)) %>%
  filter(!is.na(Sample_size),
         !grepl("ARSIA",Data_source)) %>%
  arrange(Bacteria, Antibiotic, Year) %>%
  mutate(Antibiotic1= str_to_title(Antibiotic)) %>%
  mutate(Antibiotic = case_when(
    grepl("Tmpsmx",Antibiotic1) ~ "TMP-SMX",
    grepl("Penicilline_g",Antibiotic1) ~ "Penicilline G",
    grepl("Tmp-Smx",Antibiotic1) ~ "TMP-SMX",
    grepl("Amx_clav",Antibiotic1) ~ "Amoxyclav",
    .default = Antibiotic1)) %>%
  mutate(category = paste(Bacteria, Antibiotic, Indication, sep ="_"),
         Percent_resistant = Percent_resistance) %>%
  #  # mutate(category_nr = paste(Indication,Organisation,"num_resist", sep ="_")) %>%
  #     dplyr::select(-c(Data_source,Indication, Percent_resistance)) %>%
  #   pivot_wider(names_from = category, values_from = c(Sample_size,Number_resistant)) %>%
  # mutate(Sample_size = case_when(
  #   Sample_size_Cattle_udder_MCC_2022 == `Sample_size mastitis_DGZ_MCC` ~ Sample_size_Cattle_udder_MCC_2022,
  #   is.na(Sample_size_Cattle_udder_MCC_2022) ~ `Sample_size mastitis_DGZ_MCC`,
  #   is.na(`Sample_size mastitis_DGZ_MCC`) ~ Sample_size_Cattle_udder_MCC_2022
  # )) %>%
  #   mutate(Number_resistant = case_when(
  #     Number_resistant_Cattle_udder_MCC_2022 == `Number_resistant mastitis_DGZ_MCC` ~ Number_resistant_Cattle_udder_MCC_2022,
  #     is.na(Number_resistant_Cattle_udder_MCC_2022) ~ `Number_resistant mastitis_DGZ_MCC`,
#     is.na(`Number_resistant mastitis_DGZ_MCC`) ~ Number_resistant_Cattle_udder_MCC_2022
#   )) %>%
#   dplyr::select(Year, Antibiotic,Source,Bacteria, Number_resistant, Sample_size,
#                 `Sample_size mastitis_DGZ_MCC`,`Number_resistant mastitis_DGZ_MCC`) %>%
#   # pivot_longer(cols = c(Number_resistant, `Number_resistant mastitis_DGZ_MCC`),
#   #               names_to = "Measurement", values_to = "Number_resistant") %>%
#   # mutate(Measurement = str_remove(Measurement, "Number_resistant_")) %>%
#   # pivot_longer(cols = c(Sample_size, `Sample_size mastitis_DGZ_MCC`),names_pattern = "Sample_size_(.*)",
#   #              names_to = "Measurement1", values_to = "Sample_size")
#   mutate(category = paste(Antibiotic,Bacteria, sep="_"))
dplyr::select( "Year" , "Antibiotic" , "Source" , "Bacteria" ,"Sample_size" ,
               "Number_resistant" , "Percent_resistant", "category" )

mastitis_data_total <- rbind(mastitis_data_combined,mastitis_data_clin_vs_subclin)

write.csv2(mastitis_data_total, "mastitis_data_total_2026.csv")
mastitis_data_total <- read.csv2("mastitis_data_total_2026.csv")



#===========================================================================#
# 3. Run models (non-mastitis) ----
#===========================================================================#
#---------------------------------------------------# 
##  3.0. Data preparation----
#---------------------------------------------------# 

data_by_category_lst <- vet_path_data_clean_analysis %>%
  split(.$category)

# TESTING: uncomment to restrict the loop to a category subset
# combined_cat1 <- c("E. coli_APRAMYCIN_Swine_feaces","E. coli_AMOXICILLIN_Swine_feaces","^E. coli_COLISTIN_Swine_feaces")
#---------------------------------------------------#
## 3.1.Diagnostic preview-------------
#---------------------------------------------------#
# prints range-to-mean ratio per category before running models.
# The same ratio is recalculated inline during icon assignment in the model loop.
var_list = list()

i
for(i in categories_in_glm){
  print(i)
  dataset_analysis <- data_by_category_lst[[i]]
  degree_var= (max(dataset_analysis$Percent_resistant, na.rm = TRUE)-min(dataset_analysis$Percent_resistant, na.rm = TRUE))/mean(as.numeric(dataset_analysis$Percent_resistant), na.rm = TRUE)
  var_list[[i]] <-degree_var
  print(degree_var)
}

#---------------------------------------------------# 
##  3.2. Model loop ----
#---------------------------------------------------# 

#make list for overdispersion plots
#make csv for graph data with header
overdispersion_plot_list<- list()
graph_data_list <- list()

for(i in categories_in_glm){
  
  #-----------------------------------------#
  ### A. Subset data ----
  #-----------------------------------------#
  dataset_analysis <- data_by_category_lst[[i]]
  print(i)
  #-----------------------------------------#
  ### B. Fit and select model----
  #-----------------------------------------#
  
  ### Fit Poisson and Negative Binomial (NB) models --------------------------#
  
  fit_models_lst <- fit_pois_nb(dataset_analysis, category = i)
  
  glmpoissonirr <- fit_models_lst$poisson$pois_selected
  NB <- fit_models_lst$nb$nb_selected
  
  ### Select model based on AIC/lrtest ----------------------------------------#
  
  select_model_lst <- select_pois_vs_nb(poisson_model = glmpoissonirr, 
                                        nb_model= NB, 
                                        dataset = dataset_analysis, category = i)
  
  selected_model <- select_model_lst$selected_model
  
  # overdispersion_plot_list[[i]] <- select_model_lst$overdispersion_plot
  
  #-----------------------------------------#
  ### C. Predict dataset ----
  #-----------------------------------------#
  
  predict_data <- predict_glm(selected_model = selected_model, 
                              dataset = dataset_analysis, category = i)
  predicted_dataset_filename <- paste0("8_Vet_path_AMR_GLM_predictions/GLM_predictions_",i,".csv")
  # write.csv2(predict_data, predicted_dataset_filename)
  
  graph_data <- left_join(dataset_analysis,predict_data, by = c("Year","Year_simple", "Year_recent")) %>%
    dplyr::select(Year, Bacteria,Antibiotic, Source, Year_recent, 
                  Percent_resistant, Percent_resistant_predict,
                  CI_upper,CI_lower, Sample_size.x,p.value,
                  recent_years_sign, icon, signif_level_raw)
  graph_data_list[[i]] <- graph_data
  
  #-----------------------------------------#
  ### D. Check for zero inflation----
  #-----------------------------------------#
  # pois_ZI <- capture.output(check_zeroinflation(glmpoissonirr, tolerance = 0.05))
  # NB_ZI <- capture.output(check_zeroinflation(NB, tolerance = 0.05))
  # 
  # outdir <- paste0("8_Vet_path_AMR_GLM_output_summaries/GLM_output_", i, ".txt")
  
  #-----------------------------------------#
  ### E. Write report to manually check if correlation tests are aligned----
  #-----------------------------------------#
  
  # write_glm_report_vet_path(dataset = dataset_analysis, category = i,
  #                         fit_models_lst = fit_models_lst,
  #                         select_model_lst = select_model_lst,
  #                         pois_ZI = pois_ZI, NB_ZI = NB_ZI,
  #                         output_directory = outdir)
  #end for loop
}

#---------------------------------------------------# 
### F. Cases to check manually----
#---------------------------------------------------# 


# S. suis_AMOXICILLIN_Swine_inner_organs --Model is underfitting zeros (probable zero-inflation) (p = 0.848).
# P. multocida_FLORPHENICOL_pulmonary -- Model is underfitting zeros (probable zero-inflation) (p = 0.728).
# S. suis_benzylpenicilline_Swine_inner_organs -- Model is underfitting zeros (probable zero-inflation) (p = 0.896).



# M. haemolytica_Florphenicol_pulmonary -Model seems ok, ratio of observed and predicted zeros is within the tolerance range.


# [1]  M. haemolytica_TMP-SMX_pulmonary --  Poisson selected but lrtest favors NB
       # NB does not give a significant decrease, but significant according to Poisson?
       # Overdispersion: 
# [1] "CHECK OUTPUTS - poisson selected but poss overdispersal for  M. haemolytica_Doxycycline_pulmonary"
      # Poisson and NB have broadly the same parameters?
# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  A. pleuropneumoniae_benzylpenicilline_Swine_inner_organs"
     # Both parameters use only year simple, which is ~0.05, but statistically, this is * for NB and *** for poisson

                  # ---> See also: <---
                  # Adjustment_model_agreement.Rmd,
                  # 99_8_Check_model_agreement_vet_path.R

#-----------------------------------------#
###  G. Write pdf files of graphs ----
#-----------------------------------------#
for(i in names(overdispersion_plot_list)){
  filename <- paste0("8_Vet_path_AMR_Dispersion_graphs/Dispersion_graph_poisson_model", i, ".pdf")
  pdf(filename)
  print(overdispersion_plot_list[[i]])
  title(main = paste(i))
  dev.off()
}

#===========================================================================#
# 4. Add in other data with sample size too small to run models -----------
#===========================================================================#

categories_additional_data <- c(categories_under_30, 
                                    categories_too_few_data_points, 
                                    categories_no_resistance)

additional_data <- vet_path_data_clean_analysis %>%
  filter(category %in% categories_additional_data) %>%
  mutate(Percent_resistant_predict = "",
         CI_upper = "",
         CI_lower = "",
         Sample_size.x = Sample_size,
         icon = "",
         signif_level_raw = "",
         p.value = "",
         Year_recent = "",
         recent_years = "") %>%
  dplyr::select(Year,Year_recent, Bacteria, Source,Antibiotic,Percent_resistant,Percent_resistant_predict,CI_upper,CI_lower,Sample_size.x,
                icon, p.value, signif_level_raw, recent_years)

for (i in categories_additional_data) {
  dataset_analysis <- data_by_category_lst[[i]] %>%
    mutate(Percent_resistant_predict = as.numeric(""),
           CI_upper = as.numeric(""),
           CI_lower = as.numeric(""),
           Sample_size.x = Sample_size,
           icon = "",
           signif_level_raw = "",
           p.value = as.numeric(""),
           Year_recent = "",
           recent_years_sign = "") %>%
    dplyr::select(Year,Year_recent, Bacteria, Source,Antibiotic,Percent_resistant,Percent_resistant_predict,CI_upper,CI_lower,Sample_size.x,
                  icon, p.value, signif_level_raw, recent_years_sign)
  graph_data_list[[i]] <- dataset_analysis
  
}

# Save data to csv-file
write_csv2(bind_rows(graph_data_list),file = "8_Vet_AMR_data_and_GLM_predictions_2026.csv")


#===========================================================================#
# 5. Adjust p values for multi testing ----
#===========================================================================#


performing_FDR1 <- read_csv2("8_Vet_AMR_data_and_GLM_predictions_2026.csv")



num_test <- performing_FDR1 %>%
  dplyr::select(Bacteria, Source, Antibiotic) %>%
  distinct() %>%
  group_by(Bacteria,Source) %>%
  summarise(N_test=n()) %>%
  ungroup() 



# test


# performing_FDR_test <- left_join(performing_FDR1,num_test, by = c("Pathogen", "Host", "Source"))     %>%
#   filter(Pathogen == "Salmonella Enteritidis") %>%
#   mutate(adjusted_p = p.adjust(p = p.value, method = "fdr"), #, n = N_test
#          adjusted_signif =  case_when(
#            adjusted_p > 0.05 ~ "",
#            adjusted_p > 0.01 & adjusted_p < 0.05 ~ "*",
#            adjusted_p > 0.001 & adjusted_p < 0.01 ~ "**",
#            adjusted_p < 0.001 ~ "***",
#            .default = NA),
#          change_in_sig = if_else(adjusted_signif != signif_level_raw, "Yes", "No"))

performing_FDR <- left_join(performing_FDR1,num_test, by = c("Bacteria", "Source"))     %>%
  group_by(Bacteria, Source)%>%
  mutate(adjusted_p = p.adjust(p = p.value, method = "fdr") ,
         adjusted_signif =  significance_stars(adjusted_p),
         change_in_sig = if_else(adjusted_signif != signif_level_raw, "Yes", "No")) %>%
  ungroup() %>%
  mutate(recent_years_sign = case_when(
    !is.na(Year_recent) & recent_years_sign == "Non" ~ "arrow-right-long",
    recent_years_sign == "Up" ~ "arrow-trend-up",
    recent_years_sign == "Down" ~ "arrow-trend-down",
    is.na(Year_recent) ~ ""
  ))

# Save data as a csv-file

write.csv2(performing_FDR, "8_Vet_AMR_data_and_GLM_predictions_2026_adjusted_v01.csv")





#===========================================================================#
#  6. Run models (mastitis) ----
#===========================================================================#

#---------------------------------------------------# 
##  6.0. Data preparation--------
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

##  6.1 Diagnostic preview: prints range-to-mean ratio per category before running models----
# The same ratio is recalculated inline during icon assignment in the model loop.
var_list = list()

for(i in combined_categories_mast){
  print(i)
  dataset_analysis <- mastitis_data_lst [[i]] 
  degree_var= (max(dataset_analysis$Percent_resistant, na.rm = TRUE)-min(dataset_analysis$Percent_resistant, na.rm = TRUE))/mean(as.numeric(dataset_analysis$Percent_resistant), na.rm = TRUE)
  # var_list[[i]] <-degree_var
  print(dataset_analysis$Bacteria[1])
  print(degree_var)
}

#---------------------------------------------------# 
##  6.2. Model loop -----
#---------------------------------------------------# 
#make list for overdispersion plots
overdispersion_plot_list_mast <- list()
graph_data_mast_lst <- list()

for(i in combined_categories_mast){
  #-----------------------------------------# 
  ###  A. Subset data----
  #-----------------------------------------#
  dataset_analysis <- mastitis_data_lst[[i]]
  print(i)
  
  #-----------------------------------------#
  ### B. Fit and select model----
  #-----------------------------------------#
  
  ### Fit Poisson and Negative Binomial (NB) models --------------------------#
  
  fit_models_lst <- fit_pois_nb(dataset_analysis, category = i)
  
  glmpoissonirr <- fit_models_lst$poisson$pois_selected
  NB <- fit_models_lst$nb$nb_selected
  
  ### Select model based on AIC/lrtest ----------------------------------------#
  
  select_model_lst <- select_pois_vs_nb(poisson_model = glmpoissonirr, 
                                        nb_model= NB, 
                                        dataset = dataset_analysis, category = i)
  
  selected_model <- select_model_lst$selected_model
  
  overdispersion_plot_list_mast[[i]] <- select_model_lst$overdispersion_plot
  
  #-----------------------------------------#
  ### C. Predict dataset ----
  #-----------------------------------------#
  
  predict_data <- predict_glm(selected_model = selected_model, 
                              dataset = dataset_analysis, category = i)%>%
    mutate(Year_recent = NA)
  predicted_dataset_filename <- paste0("8_Vet_path_AMR_GLM_predictions/GLM_predictions_",i,"_mast_v01.csv")
  write.csv2(predict_data, predicted_dataset_filename)
  
  graph_data <- left_join(dataset_analysis,predict_data, by = c("Year","Year_simple", "Year_recent")) %>%
    dplyr::select(Year, Bacteria,Antibiotic, Source, Year_recent, 
                  Percent_resistant, Percent_resistant_predict,
                  CI_upper,CI_lower, Sample_size.x,p.value,
                  recent_years_sign, icon, signif_level_raw, Indicator)
  
  graph_data_mast_lst[[i]] <- graph_data

    
  #-----------------------------------------#
  ### D. Check for zero inflation----
  #-----------------------------------------#
  pois_ZI <- capture.output(check_zeroinflation(glmpoissonirr, tolerance = 0.05))
  NB_ZI <- capture.output(check_zeroinflation(NB, tolerance = 0.05))

  outdir <- paste0("8_Vet_path_AMR_GLM_output_summaries/GLM_predictions_",i,"_mast.txt")
  
  #-----------------------------------------#
  ### E. Write report to manually check if correlation tests are aligned----
  #-----------------------------------------#
  
  write_glm_report_vet_path(dataset = dataset_analysis, category = i,
                          fit_models_lst = fit_models_lst,
                          select_model_lst = select_model_lst,
                          pois_ZI = pois_ZI, NB_ZI = NB_ZI,
                          output_directory = outdir)
  #end for loop
    
}

#-----------------------------------------#
###  F. Models to recheck----
#-----------------------------------------#
# E. coli_Cefazoline_Cattle_udder NB test fits better then Poisson according to LRtest, but Poisson selected according to delta value AICc
   # No overdispispersion seen
   # But according to AIC, NB would have been selected
   # Both models give a significant increase in resistance over time BUT the significance level is different
# E. coli_Amoxyclav_Clinical mastitis NB test fits better then Poisson according to LRtest  but Poisson selected according to delta value
   #  # Both models give a significant increase in resistance over time and same significance level
# ZI check
c("S. aureus_TMP-SMX_Cattle_udder", "S. aureus_Cefalexine_Cattle_udder")
#underfitting, overfitting but not signficant p = 0.504 and p = 0.656

              # ---> See also: <---
              # Adjustment_model_agreement.Rmd,
              # 99_8_Check_model_agreement_vet_path.R



#-----------------------------------------#
   ###  G. Write pdf files of graphs----
#-----------------------------------------#
for(i in names(overdispersion_plot_list_mast)){
  filename <- paste0("8_Vet_path_AMR_Dispersion_graphs/Dispersion_graph_poisson_model", i, "_mastitis.pdf")
  pdf(filename)
  print(overdispersion_plot_list_mast[[i]])
  title(main = paste(i))
  dev.off()    
}
rm(overdispersion_plot_list_mast)#Do not keep in memory because very big


write_csv2(bind_rows(graph_data_mast_lst, .id = "category"), file = "8_Vet_AMR_data_and_GLM_predictions_2026_mastitis.csv")


#===========================================================================#
# 7. Performing FDR mastistis ----------------------------------
#===========================================================================#

performing_FDR1_mast <- read_csv2("8_Vet_AMR_data_and_GLM_predictions_2026_mastitis.csv") 


num_test_mast <- performing_FDR1_mast %>%
  dplyr::select(Bacteria, Antibiotic,Indicator) %>%
  distinct() %>%
  group_by(Bacteria,Indicator) %>%
  summarise(N_test=n()) %>%
  ungroup() 

unique(performing_FDR1_mast$category)

# test


# performing_FDR_test <- left_join(performing_FDR1,num_test, by = c("Pathogen", "Host", "Source"))     %>%
#   filter(Pathogen == "Salmonella Enteritidis") %>%
#   mutate(adjusted_p = p.adjust(p = p.value, method = "fdr"), #, n = N_test
#          adjusted_signif =  case_when(
#            adjusted_p > 0.05 ~ "",
#            adjusted_p > 0.01 & adjusted_p < 0.05 ~ "*",
#            adjusted_p > 0.001 & adjusted_p < 0.01 ~ "**",
#            adjusted_p < 0.001 ~ "***",
#            .default = NA),
#          change_in_sig = if_else(adjusted_signif != signif_level_raw, "Yes", "No"))

performing_FDR_mast <- left_join(performing_FDR1_mast,num_test_mast, by = c("Bacteria", "Indicator"))     %>%
  group_by(Bacteria, Indicator)%>%
  mutate(adjusted_p = p.adjust(p = p.value, method = "fdr") ,
         adjusted_signif =  significance_stars(adjusted_p),
         change_in_sig = if_else(adjusted_signif != signif_level_raw, "Yes", "No")) %>%
  ungroup() 


write.csv2(performing_FDR_mast, "8_Vet_AMR_data_and_GLM_predictions_mast_2026_adjusted_v01.csv")



#===========================================================================#
# 8. Additional calculations for text--------------------------
#===========================================================================#

###  E.coli TMP-SMX----

ecoli_tmps <- vet_path_data_clean_analysis %>%
  filter(grepl("TMP-SMX", Antibiotic)) %>%
  filter(grepl("E. coli", Bacteria)) %>%
  summarise(
    no_resist = sum(Number_resistants),
    no_samples = sum(Sample_size),
    perc_res = no_resist/no_samples *100)
ecoli_tmps

###  E.coli col----

ecoli_col <- vet_path_data_clean_analysis %>%
  filter(grepl("Colistin", Antibiotic)) %>%
  filter(grepl("E. coli", Bacteria)) %>%
  summarise(
    no_resist = sum(Number_resistants),
    no_samples = sum(Sample_size),
    perc_res = no_resist/no_samples *100)
ecoli_col

###  E.coli APR----
ecoli_apr <- vet_path_data_clean_analysis %>%
  filter(grepl("Apramycin", Antibiotic)) %>%
  filter(grepl("E. coli", Bacteria)) %>%
  summarise(
    no_resist = sum(Number_resistants),
    no_samples = sum(Sample_size),
    perc_res = no_resist/no_samples *100)
ecoli_apr

###  M.haem_tmp----

Mhaem_tmp <- vet_path_data_clean_analysis %>%
  filter(grepl("TMP-SMX", Antibiotic)) %>%
  filter(grepl("M. haemolytica", Bacteria)) %>%
  summarise(
    no_resist = sum(Number_resistants),
    no_samples = sum(Sample_size),
    perc_res = no_resist/no_samples *100)
Mhaem_tmp




#===========================================================================#
# 9.ZI models ------
#===========================================================================#

#---------------------------------------------------# 
## 9.1 Subset data ----
#---------------------------------------------------# 

categories_ZI <- c("S. suis_Amoxicillin_Swine_inner_organs", "S. suis_Benzylpenicilline_Swine_inner_organs", "A. pleuropneumoniae_Florphenicol_Swine_inner_organs",
                   "M. haemolytica_Florphenicol_pulmonary", "P. multocida_Florphenicol_pulmonary")


i = "A. pleuropneumoniae_Florphenicol_Swine_inner_organs"
dataset_analysis <- data_by_category_lst[[i]]

#---------------------------------------------------# 
## 9.2 Fit ZI models ----
#---------------------------------------------------# 

  #-----------------------------------------# 
  ###  A. Fit NB ZI model ----
  #-----------------------------------------# 
modelZINB<-zeroinfl(Number_resistants ~ Year_simple + offset(log(Sample_size )) | Year_simple, data = dataset_analysis,  link = "logit", dist = "negbin")
#  # modelZINB1<-zeroinfl(Number_resistants ~ Year_simple, offset = log(Sample_size ), data = dataset_analysis,  link = "logit", dist = "negbin")
summary(modelZINB)
  #-----------------------------------------# 
  ###  B. fit ZI poisson -----
  #-----------------------------------------# 
#   #zero-inflated Poisson model #logit? is for zero-inflated - two groups
#   #The zero-inflated Poisson model assumes that the population consists of two ‘latent’ (or unobserved) groups. The first group consists
#   #of observational units who always have zero counts. The first group is referred to as the ‘excess’ zeroes group (inflation component). Second group is the count component.
#   #include the offset in the count component, but not in the zero inflation component
# 
  modelZIP<-zeroinfl(Number_resistants~Year_simple + offset(log(Sample_size )) | Year_simple, data = dataset_analysis, link = "logit", dist = "poisson")
#   #modelZIP1<-zeroinfl(Number_resistants~Year_simple, offset = log(Sample_size ), data = dataset_analysis, link = "logit", dist = "poisson")
  summary(modelZIP)
  AIC(modelZIP)
# 

#---------------------------------------------------# 
##  9.3 compare ZI models AIC ------
#---------------------------------------------------# 
  
  #-----------------------------------------# 
  ###  A. ZI NB model AIC -----
 #-----------------------------------------# 

  AIC_ZINB <- AIC(modelZINB)
# 
#   
  #-----------------------------------------# 
  ###  B. ZI poisson model AIC -----
  #-----------------------------------------# 
  
  AIC_ZI_poisson <- AIC(modelZIP)
# 
#   capture.output(print(paste("AIC of ZI Poisson model", AIC_ZI_poisson)),file = output_file_name_zi, append = "TRUE")
# 
  #-----------------------------------------# 
  ###  C. check NB vs ZI NB---------
  #-----------------------------------------# 
#   #NB versus zero-inflated NB
  nb <- glm.nb(Number_resistants~Year_simple + offset(log(Sample_size )), data = dataset_analysis )
  vuong(nb,modelZINB)


  NB_vs_ZINB<- capture.output(vuong(nb,modelZINB))
  
  #-----------------------------------------# 
  ###  D. Check poisson vs ZI poisson---------
  #-----------------------------------------# 
  
  glmpoissonirr <- glm(Number_resistants~Year_simple + offset(log(Sample_size)), data = dataset_analysis, family = poisson(link = "log"))
  vuong(glmpoissonirr,modelZIP)

  pois_vd_ZIpois<- capture.output(vuong(glmpoissonirr,modelZIP))

   #-----------------------------------------# 
  ###  E. likelihood ratio test to compare Zero-inflated Poisson with Zero-inflated NB -----
  #-----------------------------------------# 
  
  lrtest(modelZIP,modelZINB)

  ZIpois_vd_ZINB<- capture.output(lrtest(modelZIP,modelZINB))

  #-----------------------------------------# 
  ### F. likelihood ratio test to compare Zero-inflated NB with Zero-inflated Poisson -----
  #-----------------------------------------# 
  
  lrtest(modelZINB,modelZIP)
  ZINB_vd_ZIPois<- lrtest(modelZINB,modelZIP)
  
#---------------------------------------------------# 
### 9.4 Write report ---- 
#---------------------------------------------------# 
  
  output_file_name_zi <- paste0(
    "C:/Users/IrPo11708/Documents/BELMAP2026_analysis/",
    "8_Vet_path_AMR_GLM_output_summaries/ZI_output_", i, ".txt"
  )
  
  report <- c(
    "ZI check for veterinary pathogen: ", i,
    "=======================================",
    "Output from ZI NB model",
    "=======================================",
    capture.output(summary(modelZINB)), "",
    
    "=======================================",
      "Output from ZI Poisson model",
    "=======================================",
    capture.output(summary(modelZIP)),"",
    
    "=======================================",
    "Model Comparisons",
    "=======================================",
    paste("AIC of ZI NB model:", AIC_ZINB),
    paste("AIC of ZI Poisson model:", AIC_ZI_poisson),    "",
    "Vuong Test NB vs ZI NB model----------","",
    capture.output(NB_vs_ZINB),  "",
    "Vuong Test Poisson vs ZI Poisson model----------",
    capture.output(pois_vd_ZIpois), "",
    "LR Test ZI Poisson vs ZI NB model",
    capture.output(ZIpois_vd_ZINB),
    "",
    "LR Test ZI NB vs ZI Poisson model",
    capture.output(ZINB_vd_ZIPois)
  )
  
  writeLines(report, output_file_name_zi)

# for "S. suis_Amoxicillin_Swine_inner_organs": ZI not significantly better than Poisson. All models give a significant decrease.
# for "P. multocida_Florphenicol_pulmonary"; Poisson gives a non-significant decrease, as does the NB model; according to ZI, it is significant.
# For "M. haemolytica_Florphenicol_pulmonary": All models give no significant increase (very small)
# For "S. suis_Benzylpenicilline_Swine_inner_organs: All models give a significant decrease over time  
# For "A. pleuropneumoniae_Florphenicol_Swine_inner_organs": All models give no (significant) trend over time.
  
#===========================================================================#
# 10. If you have to rerun data from specific categories ----
#===========================================================================#
  
  #---------------------------------------------------# 
  ##  10.1. Read data ----
  #---------------------------------------------------# 
  
graph_data <- read_csv2("8_Vet_AMR_data_and_GLM_predictions_2026.csv")
  
graph_data_old <- graph_data %>%
    mutate(category = paste(Bacteria,Antibiotic,Source, sep = "_"))
  
graph_data_lst <- graph_data_old %>%
    split(.$category)
  
  #change category i
i <- "M. haemolytica_TMP-SMX_pulmonary"
#i <- "M. haemolytica_Doxycycline_pulmonary" 
  i = category
  
# Change in the lst
  graph_data_lst[[i]]


# After manual check on model agreement and overdispersion, it was decided to change the models in the following categories:

 
  # "M. haemolytica_Doxycycline_pulmonary" #Poisson selected but overdispersal -->NB
  # "E. coli_Cefazoline_Cattle_udder" #Poisson (AICc) --> NB
  # "E. coli_Cefazoline_Clinical mastitis" #Poisson -->NB
  # "E. coli_Amoxyclav_Clinical mastitis" # Poisson --> NB
  # "M. haemolytica_TMP-SMX_pulmonary" # Poisson --> NB (LRtest and AIC)
  
#---------------------------------------------------# 
##  10.2. Categories that changed models from non-mastitis ----
#---------------------------------------------------#   
  
  #-----------------------------------------#
  ### A. read and process raw data again ----
  #-----------------------------------------#
  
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
  
  
  vet_path_data_clean_analysis <- vet_path_data_raw %>%
    group_by(Year,Antibiotic,Source,Bacteria) %>% 
    summarise(Sample_size = sum(Sample_size, na.rm=TRUE), #take sum of the sample sizes from different data sources
              Number_resistants = sum(Number_resistant, na.rm=TRUE),  #take sum of the resistant sizes from different data sources
              Percent_resistant = Number_resistants/Sample_size*100) %>%
    ungroup() %>%
    filter(!(Sample_size == 0)) %>%
    mutate(category = paste(Bacteria,Antibiotic,Source, sep = "_"))
  
  #-----------------------------------------#
  ###  B. Calculate the variables used ----
  #-----------------------------------------#
  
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
  
data_vet_path_lst <- vet_path_data_clean_analysis %>%
  split(.$category)

  ### C. Read graph data ----
graph_data <- read_csv2("8_Vet_AMR_data_and_GLM_predictions_2026.csv")
  
graph_data_old <- graph_data %>%
  mutate(category = paste(Bacteria,Antibiotic,Source, sep = "_"))
  
graph_data_lst <- graph_data_old %>%
  split(.$category)
#---------------------------------------------------# 
##  10.3. Rerun for-loop
#---------------------------------------------------# 

categories_to_change <- c("M. haemolytica_Doxycycline_pulmonary", "M. haemolytica_TMP-SMX_pulmonary")

i <- "M. haemolytica_TMP-SMX_pulmonary"
for(i in categories_to_change){
  
  #-----------------------------------------#
  ### A. Subset data ----
  #-----------------------------------------#
  dataset_analysis <- data_vet_path_lst[[i]]
  print(i)
  #-----------------------------------------#
  ### B. Fit and select changed model----
  #-----------------------------------------#
  
  ### all models were changed to NB in these cases#
  
  fit_models_lst <- fit_pois_nb(dataset_analysis, category = i)
  
  glmpoissonirr <- fit_models_lst$poisson$pois_selected
  NB <- fit_models_lst$nb$nb_selected
  
  ### Select model based on AIC/lrtest ----------------------------------------#
  
  select_model_lst <- select_pois_vs_nb(poisson_model = glmpoissonirr, 
                                        nb_model= NB, 
                                        dataset = dataset_analysis, category = i)
  
  selected_model <- NB
  
  
  #-----------------------------------------#
  ### C. Predict dataset ----
  #-----------------------------------------#
  
  predict_data <- predict_glm(selected_model = selected_model, 
                              dataset = dataset_analysis, category = i)
  predicted_dataset_filename <- paste0("8_Vet_path_AMR_GLM_predictions/GLM_predictions_",i,"_changed_to_NB.csv")
  write.csv2(predict_data, predicted_dataset_filename)
  
  graph_data <- left_join(dataset_analysis,predict_data, by = c("Year","Year_simple", "Year_recent")) %>%
    dplyr::select(Year, Bacteria,Antibiotic, Source, Year_recent, 
                  Percent_resistant, Percent_resistant_predict,
                  CI_upper,CI_lower, Sample_size.x,p.value,
                  recent_years_sign, icon, signif_level_raw)
  graph_data_lst[[i]] <- graph_data
  
  # 
  outdir <- paste0("8_Vet_path_AMR_GLM_output_summaries/GLM_output_", i, ".txt")
  
  #-----------------------------------------#
  ### D. Write report to manually check if correlation tests are aligned----
  #-----------------------------------------#
  
  capture.output(print("CHANGED MODEL TO NB BECAUSE OF OVERDISPERSION"), file = outdir, append = TRUE)
  #end for loop
}
  #change category i
  
write_csv2(bind_rows(graph_data_lst),file = "8_Vet_AMR_data_and_GLM_predictions_2026.csv")
  
#===========================================================================#
#  11. Categories that changed models from mastitis ----
#===========================================================================#

#---------------------------------------------------# 
## 11.1. Read data
#---------------------------------------------------# 

#-----------------------------------------#
### A. read and process raw data again ----
#-----------------------------------------#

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
unique(mastitis_data_total$category)

#-----------------------------------------#
### B. Read graph data ----
#-----------------------------------------#

graph_data_raw <- read_csv2("8_Vet_AMR_data_and_GLM_predictions_2026_mastitis.csv")
unique(graph_data_raw$category)


graph_data_lst <- graph_data_raw %>%
  split(.$category)

#---------------------------------------------------# 
## 11.2. Re-run for loop----
#---------------------------------------------------# 

categories_to_change <- c("E. coli_Cefazoline_Cattle_udder" ,"E. coli_Cefazoline_Clinical mastitis")
 # i <- "E. coli_Cefazoline_Cattle_udder"
i <- "E. coli_Cefazoline_Clinical mastitis"

for(i in categories_to_change){
  
  #-----------------------------------------#
  ### A. Subset data ----
  #-----------------------------------------#
  dataset_analysis <- mastitis_data_lst[[i]]
  print(i)
  #-----------------------------------------#
  ### B. Fit and select changed model----
  #-----------------------------------------#
  
  ### all models were changed to NB in these cases#
  
  fit_models_lst <- fit_pois_nb(dataset_analysis, category = i)
  
  glmpoissonirr <- fit_models_lst$poisson$pois_selected
  NB <- fit_models_lst$nb$nb_selected
  


  selected_model <- NB
  
  
  #-----------------------------------------#
  ### C. Predict dataset ----
  #-----------------------------------------#
  
  predict_data <- predict_glm(selected_model = selected_model, 
                              dataset = dataset_analysis, category = i)
  predicted_dataset_filename <- paste0(predicted_dataset_filename <- paste0("8_Vet_path_AMR_GLM_predictions/GLM_predictions_",i,"_mast_changed_to_NB.csv"))
  write.csv2(predict_data, predicted_dataset_filename)
  
  graph_data <- left_join(dataset_analysis,predict_data, by = c("Year","Year_simple", "Year_recent")) %>%
    dplyr::select(Year, Bacteria,Antibiotic, Source, Year_recent, 
                  Percent_resistant, Percent_resistant_predict,
                  CI_upper,CI_lower, Sample_size.x,p.value,
                  recent_years_sign, icon, signif_level_raw, Indicator)
  graph_data_lst[[i]] <- graph_data
  
  # 
  
  #-----------------------------------------#
  ### E. Write report to manually check if correlation tests are aligned----
  #-----------------------------------------#
  
  outdir <- paste0("8_Vet_path_AMR_GLM_output_summaries/GLM_output_", i, ".txt")
  
  capture.output(print("CHANGED MODEL TO NB BECAUSE OF OVERDISPERSION"),file = outdir, append = TRUE)
  
  
  ### end for loop----
}
#change category i

#---------------------------------------------------# 
## 11.3 Write to new file----
#---------------------------------------------------# 

write_csv2(bind_rows(graph_data_lst, .id = "category"), file = "8_Vet_AMR_data_and_GLM_predictions_2026_mastitis_changed_models.csv")

#---------------------------------------------------# 
##  11.4. Performing FDR mastistis ------
#---------------------------------------------------# 

performing_FDR1_mast <- read_csv2("8_Vet_AMR_data_and_GLM_predictions_2026_mastitis_changed_models.csv") 


num_test_mast <- performing_FDR1_mast %>%
  dplyr::select(Bacteria, Antibiotic,Indicator) %>%
  distinct() %>%
  group_by(Bacteria,Indicator) %>%
  summarise(N_test=n()) %>%
  ungroup() 

unique(performing_FDR1_mast$category)

# test


# performing_FDR_test <- left_join(performing_FDR1,num_test, by = c("Pathogen", "Host", "Source"))     %>%
#   filter(Pathogen == "Salmonella Enteritidis") %>%
#   mutate(adjusted_p = p.adjust(p = p.value, method = "fdr"), #, n = N_test
#          adjusted_signif =  case_when(
#            adjusted_p > 0.05 ~ "",
#            adjusted_p > 0.01 & adjusted_p < 0.05 ~ "*",
#            adjusted_p > 0.001 & adjusted_p < 0.01 ~ "**",
#            adjusted_p < 0.001 ~ "***",
#            .default = NA),
#          change_in_sig = if_else(adjusted_signif != signif_level_raw, "Yes", "No"))

performing_FDR_mast <- left_join(performing_FDR1_mast,num_test_mast, by = c("Bacteria", "Indicator"))     %>%
  group_by(Bacteria, Indicator)%>%
  mutate(adjusted_p = p.adjust(p = p.value, method = "fdr") ,
         adjusted_signif =  significance_stars(adjusted_p),
         change_in_sig = if_else(adjusted_signif != signif_level_raw, "Yes", "No")) %>%
  ungroup() 


write.csv2(performing_FDR_mast, "8_Vet_AMR_data_and_GLM_predictions_mast_2026_adjusted_v01_changed_01.csv")
