#-------------7. AMR in food producing animals ------------------------------------

# This script outlines the data analysis for Chapter 7 of the 2025 BELMAP report, namely it:
# a)	Uploads the data
# b)	Cleans names (e.g. some in all caps etc.)
# c)	Per Host species / pathogen /indicator:
#   i.	Fits glm models with poisson and neg binom distributions
#   ii.	Checks for overdispersion, model fit and zero inflation, 
#   iii.	Compares these test values – if there is no overdispersion and the poisson model fit is better (by AIC and chi-square anova) select poisson model, if there is overdispersion and NB model fit is better select NB model, if there is disparity then flag a warning but select the model with best fit. 
#   iv.	Output message from zero inflation test and print all model and test outputs to a log file per host/pathogen/indicator for manual inspection, particularly if warning is flagged. – I no longer automatically run the zero-inflated models as the majority of the data contains no zeros- but the script includes the script to run and assess the ZI models, commented out, that can be run for specific cases if a warning of possible ZI is identified.
#   v.	Generate a dataset of predicted values based on the best fit model, which is used to plot the best fit model
#   vi.	Add Confidence intervals to this predicted dataset – based on the link function of the model (extract link function fit and standard error from best fit model, make columns of CI (fitted value +/- 2*SE based on link function),
#   vii.	Identify p-value and coefficient for time variable in best fit model: 
#             •	if model shows significant change over time then identify direction of coefficient – if positive then assign model label to be upward arrow plus number of * based on model p-value,  
#             •	if model shows significant change over time and direction of coefficient is negative then assign model label to be downward arrow plus number of * based on model p-value; 
#             •	if non-significant but the range (max-min value) is greater than 25% of mean then assign “oscillating” icon, 
#             •	if non-significant but range < 0.25% of mean then assign “equals” icon. 
#             •	performs FDR - calculates adjusted p values and symbols 
#             
#   viii.	Generate plot coordinates for model icons based on ranking and number of indicators per graph (to standardise location of model direction icons in figures)
#   ix.	Combine real dataset with predicted dataset and model labels
# d)	Make figures per pathogen, facetted by host (+/- primary/secondary indicator level for indicators such as E.coli), with barchart of real data and line of predicted model with ribbon for CI predicted from model link functions, add icons for models using font awesome HTML and showtext() package


# 0. Contents ----
# 1. Load libraries, themes, and shared constants
# 2. Load and clean data
# 3. Perform analysis for data 
    ## 3.1. Data load and preparation
    ## 3.2. Diagnostic preview: prints range-to-mean ratio per category before running models
    ## 3.3. Run models and store objects
# 4. Add in data from hosts with too few data points
# 5. Adjust p values (FDR correction)
# 6. Make figures
#----------------------------------------------------------#

#===========================================================================#
# 1. Load libraries, themes, and shared constants ----
#===========================================================================#

source("00_setup.R")
source("Functions_R.R")

library(AICcmodavg)
library(performance)
library(pscl)

BELMAP_colourscheme <- BELMAP_colourscheme_AMR

# Ch7 uses filled panel backgrounds and x-axis labels rotated upward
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

dir.create("7_food_producing_GLM_output_summaries", showWarnings = FALSE)
dir.create("7_food_producing_GLM_predictions", showWarnings = FALSE)
dir.create("7_food_producing_Dispersion_graphs", showWarnings = FALSE)

#===========================================================================#
# 2. Load data ----
#===========================================================================#

#---------------------------------------------------------------------------#
## 2.1 Load and clean data ----
#---------------------------------------------------------------------------#
Indicator_vet_data <- read_csv2(paste0(DATA_ROOT, "/Data/2.AMR/Food_producing/Indicator-VET_data_2026_combined.csv"),
                                col_types = cols(
                                  "Year" = col_double(),
                                  "Sample_size"= col_double(),
                                  "Percent_resistance"= col_double(),
                                  "Number_resistants"= col_double(),
                                  "Pathogen" = col_character(),
                                  "Host" = col_character(),
                                  "Indicator" = col_character()
                                ),
                                na = c("", "NA"),
                                trim_ws = TRUE
                                ) %>%
  mutate(Year_simple = Year - 2011) %>%
  filter(!is.na(Sample_size))

BELMAP_Indicator_colourscheme <- c("MDR"="#e31a1c",
                                    "pan-S" ="#33a02c",# ,
                                    "MRSA" = "#1f78b4",
                                    "ESBL producers" = "#a6cee3",
                                    "Ciprofloxacin resistance" = "#b2df8a",
                                    "Colistin resistance" = "#1f78b4")
                                    #"#33a02c","#e31a1c","#fdbf6f","#ff7f00","#cab2d6", "#6a3d9a","#ffff99") #

#---------------------------------------------------------------------------#
## 2.2 Determine categories to run models on  ----
#---------------------------------------------------------------------------#
# correct for changes in methodology:
# MRSA - no models in pigs, but make same graph


# E.coli : , Amikacin was added to the monitoring in 2021 and thus the number of antibiotics considered for multi-drug resistance prevalence 
#            was changed - indicate in text/Figure!


Indicator_vet_data_GLM_analysis <- Indicator_vet_data %>%
  mutate(    
    Host = Host %>%
               str_remove(" \\(... isolation method .*\\)") %>%
               str_replace("Fattening pigs from slaughterhouses only", "Fattening pigs") %>%
               str_to_sentence()
    )%>%
  
  mutate(category = paste(Host,Pathogen,Indicator,sep = "_"))%>%
  filter(!is.na(Number_resistants))%>%
  group_by(category)%>%
  mutate(max_year = max(Year),
         min_year = min(Year),
         Year_simple= Year- min(Year),
         Percent_resistant = Number_resistants/Sample_size*100,
         Year_recent = case_when(
           Indicator == "ESBL producers" ~ NA_character_,           
           (max_year - min_year) > 9 & Year > 2020 & max_year == 2025  ~ "Y",
           (max_year - min_year) > 9 & Year <2021 & max_year == 2025 ~ "N",
           TRUE                                   ~ NA_character_
         ))%>%
  ungroup()

unique(Indicator_vet_data_GLM_analysis$Host)

#---------------------------------------------------#
### B Make summaries for categories -----
#---------------------------------------------------#

category_summary <- Indicator_vet_data_GLM_analysis %>%
  group_by(category) %>%
  summarise(
    data_points = n(),
    sufficient = n(),
    num_years_under_30 = sum(Sample_size < 31, na.rm = TRUE),
    no_resistance = sum(as.numeric(Number_resistants), na.rm = TRUE) == 0,
    .groups = "drop"
  )

#---------------------------------------------------#
### C. Remove categories with too little data/years -----
#---------------------------------------------------#
data_size_insufficient_categories <- category_summary %>%
  filter(data_points < 5 ) %>%
  pull(category)
data_size_insufficient_years <- Indicator_vet_data_GLM_analysis %>%
  mutate(category = paste(Host,Pathogen,Indicator,sep = "."))%>%
  filter(category %in% data_size_insufficient_categories)
data_MRSA <- Indicator_vet_data_GLM_analysis %>%
  filter(Pathogen == "MRSA")
data_MRSA_categories <- unique(data_MRSA$category)
combined_categories_3 <- c("Veal calves_MRSA_MRSA","Bovines for meat_MRSA_MRSA",
                            "Dairy cattle_MRSA_MRSA","Broilers_MRSA_MRSA",
                            "Laying hens_MRSA_MRSA")
categories_to_exclude <- cbind(data_size_insufficient_categories, data_MRSA_categories)

# Breeding hens_Enterococcus faecalis_MDR: only 30 samples in 2020
# Laying hens_MRSA_MRSA: in 2020: only 28 samples. In general: big differences in sample size
# manually inspect - determine which datasets to include in trend analysis
#  fattening turkeys MRSA and fatterning turkeys e. feacium no trend analyses as too few data points across a short time period with low sample size
# "Fattening pigs_MRSA_MRSA", "Sows_MRSA_MRSA", 
# Excluded categories have <5 data points and are too sparse for trend analysis (see data_size_insufficient)


#===========================================================================#
# 3. Run models ----
#===========================================================================#
#-----------------------------------------#
##  3.0. Data and preparation
#-----------------------------------------#

combined_categories <- setdiff(unique(Indicator_vet_data_GLM_analysis$category), categories_to_exclude)

data_by_category_lst <- Indicator_vet_data_GLM_analysis %>%
  split(.$category)

  
#-----------------------------------------#
## 3.1. Diagnostic preview--------
#-----------------------------------------#
# prints range-to-mean ratio per category before running models.
# The same ratio is recalculated inline during icon assignment in the model loop.
var_list = list()

for(i in combined_categories_3){
  print(i)
  dataset_analysis <- data_by_category_lst[[i]]
  degree_var= (max(dataset_analysis$Percent_resistant, na.rm = TRUE)-min(dataset_analysis$Percent_resistant, na.rm = TRUE))/mean(as.numeric(dataset_analysis$Percent_resistant), na.rm = TRUE)
  var_list[[i]] <-degree_var
  print(degree_var)
}



#-----------------------------------------#
## 3.2. Model loop ----
#-----------------------------------------#
# TESTING: uncomment to restrict the loop to a category subset
# combined_categories2 <- c("Bovines for meat.MRSA.MRSA", "Dairy Cattle.MRSA.MRSA", "Fattening pigs.MRSA.MRSA",
#                            "Fattening turkeys.E. faecalis.MDR", "SOWS.MRSA.MRSA", "Veal Calves.MRSA.MRSA")

#make list for overdispersion plots
overdispersion_plot_list <- list()
graph_data_list <- list()
    # graph_data_list <- read.csv("7_food_producing_data_and_GLM_predictions_2026_v01.csv")
    # graph_data_list <- graph_data_list%>%
    #   split(.$category)# TESTING: uncomment to restrict the loop to a category subset
# combined_categories1 <- combined_categories[18:34]

# E. coli (excluding ESBL - only since 2017) only Pathogen for which enough data/annual collection to add in variable
#for change in last 5 years - adjust script

for(i in combined_categories){
  

  #-----------------------------------------#
  ###  A. Subset data ----
  #-----------------------------------------#
  dataset_analysis_raw <- data_by_category_lst[[i]]
  dataset_analysis <- dataset_analysis_raw %>%
    filter(!is.na(Number_resistants))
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
  # 
  # overdispersion_plot_list[[i]] <- select_model_lst$overdispersion_plot

  #-----------------------------------------#
  ### C. Predict dataset ----
  #-----------------------------------------#
  
  predict_data <- predict_glm(selected_model = selected_model, 
                              dataset = dataset_analysis, category = i)

  predicted_dataset_filename <- paste0("7_food_producing_GLM_predictions/GLM_predictions_",i,".csv")

   #save dataset
  predict_data_to_join <- predict_data %>%
    dplyr::select(-c(Year_recent, category))
  
  # write_csv2(predict_data,file = predicted_dataset_filename) 
  graph_data <- left_join(dataset_analysis,predict_data_to_join, by = c("Year","Year_simple")) %>%
        dplyr::select(Year,Year_recent, Pathogen, Host,Indicator,Percent_resistant,Percent_resistant_predict,CI_upper,CI_lower,Sample_size.x,
                      icon, p.value, signif_level_raw, recent_years_sign, category)
  graph_data_list[[i]] = graph_data
  #-----------------------------------------#
  ### D. Check for zero inflation----
  #-----------------------------------------#
 
  pois_ZI <- capture.output(check_zeroinflation(glmpoissonirr, tolerance = 0.05), type = "output")
  NB_ZI <- capture.output(check_zeroinflation(NB, tolerance = 0.05), type = "output")

  #-----------------------------------------#
  ### E. Write report to manually check if correlation tests are aligned----
  #-----------------------------------------#
  # outdir <- paste0("7_food_producing_GLM_output_summaries/GLM_output_", i, ".txt")
  # write_glm_report_vet_path(dataset = dataset_analysis, category = i,
  #                         fit_models_lst = fit_models_lst,
  #                         select_model_lst = select_model_lst,
  #                         pois_ZI = pois_ZI, NB_ZI = NB_ZI,
  #                         output_directory = outdir)


   
}



#-----------------------------------------#
  ###  F. Save data and plots----
#-----------------------------------------#
# Initialises the output CSV with a header row; run once before the loop.
write_csv(bind_rows(graph_data_list),file = "7_food_producing_data_and_GLM_predictions_2026_v01.csv")


for (i in names(overdispersion_plot_list)){
#print dispersal graph to pdf
  dispersion_graph_file<-paste("7_food_producing_Dispersion_graphs/Dispersion_graph_poisson_model",i,"_2026_v01.pdf",sep="") 
  pdf(dispersion_graph_file, width = 8, height = 6)
  
  # Call plot
  print(overdispersion_plot_list[[i]])
  title(main = paste(i))
  # Closing the graphical device
  dev.off()
}



#---------------------------------------------------#
  ###  G. ERRORS - CHECK ----
#---------------------------------------------------#
categories_to_rerun <- c()

for (i in combined_categories) {
  
  dataset_analysis <- data_by_category_lst[[i]] %>%
    filter(!is.na(Number_resistants))
  
  if (check_category(dataset_analysis, i)) {
    categories_to_rerun <- c(categories_to_rerun, i)
  }
}

# [1] "Laying hens_MRSA_MRSA"            -----#                                                                                                                  
# Laying hens_MRSA_MRSA Poisson selected with delta value:  17.9383 |P lrtest:  0.1510415 
# Model is underfitting zeros (probable zero-inflation).
# Model is underfitting zeros (probable zero-inflation) (p = 0.968).
# All models give no significant changes -- no model change has been performed
# ---- NOT CHANGED----- #

# [1] "Laying hens_Enterococcus faecalis_MDR"            -----#                                                                                                                  
# Laying hens_Enterococcus faecalis_MDR Poisson selected with delta value:  10.00009 |P lrtest:  0.9922672
# Model is overfitting zeros (probable zero-inflation).
# Model is overfitting zeros (p = 0.880).
# All models give no significant changes -- no model change has been performed
# ---- NOT CHANGED----- #

# [1] "Breeding hens_Enterococcus faecalis_MDR"           -----#   
# Breeding hens_Enterococcus faecalis_MDR Poisson selected with delta value:  10.00012 |P lrtest:  0.9912235 
# Model is overfitting zeros.
# Model is overfitting zeros (p = 0.856). No better fit of ZI models/no ZI according to DHARMA
# ---- NOT CHANGED----- #

# [1] "Broilers_Enterococcus faecalis_MDR"           -     ----#   
# Broilers_Enterococcus faecalis_MDR Poisson selected with delta value:  10.00013 |P lrtest:  0.9908941 
# Model seems ok, ratio of observed and predicted zeros is within the tolerance range.
# Model is underfitting zeros (probable zero-inflation) (p > .999).
# No better fit of ZI models/no ZI according to DHARMA
# ---- NOT CHANGED----- #


# ----"Poultry_E. coli_Colistin resistance" -----#
# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  Poultry_E. coli_Colistin resistance"
# Poisson: Model is underfitting zeros (probable zero-inflation)/ NB: Model seems ok, ratio of observed and predicted zeros is within the tolerance range (p > .999).
# NB and Poisson have same parameters, but NB is less significant (* instead of ***)
# ---- NOT CHANGED----- #


# [1] "Beef cattle_E. coli_Colistin resistance"    -----#                                                                                                        
# Beef cattle_E. coli_Colistin resistance Poisson selected with delta value:  5.054943 |P lrtest:  0.9802613 
# Model is overfitting zeros.
# AIC of selected model ()
# According to DHARMA: no ZI -- not changed




# ---- NOT CHANGED----- #

# Pigs_E. coli_Colistin resistance -----#
# Poisson selected with delta value:  3.114013 |P lrtest:  0.7945593 
# Model is underfitting zeros (probable zero-inflation).
# Model is underfitting zeros (probable zero-inflation) (p > .999).
# All models give no significant changes -- no model change has been performed
# ---- NOT CHANGED----- #


# [1] "Pigs_E. coli_ESBL producers"                                                                                          
# Pigs_E. coli_ESBL producers NB selected | delta value:  -6.907913 |P lrtest:  0.0006223489 
# Model is underfitting zeros (probable zero-inflation).
# No significant ZI
# ---- NOT CHANGED----- #

# Veal calves_E. coli_ESBL producers-----#
# Poisson selected with delta value:  4.800104 |P lrtest:  0.9918447 
# Model is underfitting zeros (probable zero-inflation).
# Model is underfitting zeros (probable zero-inflation) (p = 0.384).
# All models give no significant changes -- no model change has been performed
# ---- NOT CHANGED----- #

                                                                           
# [1] Veal calves_E. coli_pan-S"         ----#
# [1] "CHECK OUTPUTS - NB selected but no overdispersal for  Veal calves_E. coli_pan-S"
# All models give same parameter and significance levels -- no model change has been performed
# ---- NOT CHANGED----- #

# Veal calves_E. coli_Colistin resistance  ----#
# Model seems ok, ratio of observed and predicted zeros is within the tolerance range.
# Model is underfitting zeros (probable zero-inflation) (p > .999).
# All models give no significant changes -- no model change has been performed
# ---- NOT CHANGED----- #

  # 
  # [1] "Veal calves_E. coli_ESBL producers"                                                                                   
  # Veal calves_E. coli_ESBL producers Poisson selected with delta value:  4.800104 |P lrtest:  0.9918447 
  # Model is underfitting zeros (probable zero-inflation).

#-----------------------------------------#
### H. Zero-inflation check (commented out — run manually if flagged by the loop above)----
#-----------------------------------------#

library(DHARMa)



# categories_ZI <- c("Laying hens_MRSA_MRSA", "Veal calves_E. coli_ESBL producers", "Pigs_E. coli_Colistin resistance", "Beef cattle_E. coli_Colistin resistance", "Poultry_E. coli_Colistin resistance")
# i <- "Beef cattle_E. coli_Colistin resistance"

# i <- "Pigs_E. coli_Colistin resistance"
# i <- "Pigs_E. coli_ESBL producers"

# i <- "Laying hens_MRSA_MRSA"
# i <- "Laying hens_Enterococcus faecalis_MDR"

# i <- "Broilers_Enterococcus faecalis_MDR"
# i <- "Breeding hens_Enterococcus faecalis_MDR"

# i <- "Poultry_E. coli_Colistin resistance"

# i <- "Veal calves_E. coli_pan-S"
# i <- "Veal calves_E. coli_ESBL producers"
#i <- "Veal calves_E. coli_Colistin resistance"

  

# i <- "Pigs_E. coli_ESBL producers"
# 
# 
# 
# 
# 
#  
# tryCatch({        #try catch so for loop doesn't fail if no zeros so ZI/underdispersed model doesn't fit
# 
# 
#   #reset variables for categories to check
# 
#   i<- "Veal calves_E. coli_ESBL producers" 
# 
#   #-----------------------------------------#
# ### a. Subset data----#
#   #-----------------------------------------#
# # 
#   dataset_analysis_raw <- data_by_category_lst[[i]]
#   dataset_analysis <- dataset_analysis_raw %>%
#     filter(!is.na(Number_resistants))
# 
  # output_file_name <- paste("7_food_producing_GLM_output_summaries/GLM_output_ZI_overdispersion_models",i,".txt",sep="")
  # 
  # #print title of analysis
  # capture.output(print(paste("checking ZI GLM analysis of ",i,sep="")),file = output_file_name)
# 
#   #-----------------------------------------#
# ### b. Fit and select model----#
#   #-----------------------------------------#
# 
#   ### Fit Poisson and Negative Binomial (NB) models --------------------------#
#   ### glmCOM can handle underdispersion -------------------------------------#
  # fit_models_lst <- fit_pois_nb(dataset_analysis, category = i)
  # 
  # glmpoissonirr <- fit_models_lst$poisson$pois_selected
  # NB <- fit_models_lst$nb$nb_selected
  # 
  # summary(glmpoissonirr)
  # summary(NB)
  # 
  # modelZINB<-zeroinfl(Number_resistants ~ Year_simple + offset(log(Sample_size )) | Year_simple, data = dataset_analysis,  link = "logit", dist = "negbin")
  # summary(modelZINB)
  # 
  # modelZIP<-zeroinfl(Number_resistants~Year_simple + offset(log(Sample_size )) | Year_simple, data = dataset_analysis, link = "logit", dist = "poisson")
  # #   #modelZIP1<-zeroinfl(Number_resistants~Year_simple, offset = log(Sample_size ), data = dataset_analysis, link = "logit", dist = "poisson")
  # summary(modelZIP)
  # 
  # select_model_lst <- select_pois_vs_nb(poisson_model = glmpoissonirr, 
  #                                       nb_model= NB, 
  #                                       dataset = dataset_analysis, category = i)
  # 
  # selected_model <- select_model_lst$selected_model
  # 
  # overdispersion_plot_list[[i]] <- select_model_lst$overdispersion_plot
  # capture.output({
  #   
  #   cat(
  #     "====================================================\n",
  #     "Re-analysis for: ", i,
  #     "\n====================================================\n",
  #     "Check if year recent is significant in Poisson--------\n",
  #     "\nPoisson Year simple:\n")
  #   
  #   print(summary(glmpois_simple))
  #   
  #   cat("\nPoisson Year recent:\n")
  #   print(summary(glmpois_year_recent))
  #   
  #   cat("\nPoisson Year interaction:\n")
  #   print(summary(glmpois_interaction))
  #   
  #   cat("\n\nLRtest Poisson simple - interaction:\n", 
  #       lrtest(glmpois_simple, glmpois_interaction)$`Pr(>Chisq)`[2],
  #      "\nLRtest Poisson simple - recent:\n", 
  #      lrtest(glmpois_simple, glmpois_year_recent)$`Pr(>Chisq)`[2],
  #      "\nLRtest Poisson recent - interaction:\n",
  #       lrtest(glmpois_year_recent, glmpois_interaction)$`Pr(>Chisq)`[2],
  #      
  #       "\n\nCheck if year recent is significant in NB--------\n",
  #       "\nNB Year simple:\n")
  #   
  #   print(summary(NB_simple))
  #   
  #   cat("\nNB Year recent:\n")
  #   print(summary(NB_year_recent))
  #   
  #   cat("\nNB Year interaction:\n")
  #   print(summary(NB_interaction))
  #   
  #   cat("\n\nLRtest NB simple - interaction:\n",
  #       lrtest(NB_simple, NB_interaction)$`Pr(>Chisq)`[2],
  #       "\nLRtest NB simple - recent:\n",
  #       lrtest(NB_simple, NB_year_recent)$`Pr(>Chisq)`[2],
  #       "\nLRtest NB recent - interaction:\n",
  #       lrtest(NB_year_recent, NB_interaction)$`Pr(>Chisq)`[2],
  #       "\n\n")
  #   
  # }, file = output_file_name, append = TRUE)
  # 
  # #-----------------------------------------#
  # ### c. Predict dataset ----#
  # #-----------------------------------------#
  # 
  # predict_data <- predict_glm(selected_model = selected_model, 
  #                             dataset = dataset_analysis, category = i)
  # 
  # predicted_dataset_filename <- paste0("7_food_producing_GLM_predictions/GLM_predictions_",i,"_adjusted_model_v01.csv")
  # 
  # #save dataset
  # 
  # 
  # write_csv2(predict_data,file = predicted_dataset_filename) 
  # graph_data <- left_join(dataset_analysis,predict_data, by = c("Year","Year_simple","Year_recent")) %>%
  #   dplyr::select(Year,Year_recent, Pathogen, Host,Indicator,Percent_resistant,Percent_resistant_predict,CI_upper,CI_lower,Sample_size.x,
  #                 icon, p.value, signif_level_raw, recent_years_sign)
  # graph_data_list[[i]] = graph_data
  # #-----------------------------------------#
  # ### d. Check for zero inflation----#
  # #-----------------------------------------#
  # 
  # pois_ZI <- capture.output(check_zeroinflation(glmpoissonirr, tolerance = 0.05), type = "output")
  # NB_ZI <- capture.output(check_zeroinflation(NB, tolerance = 0.05), type = "output")
  # 
  # #-----------------------------------------#
  # ### e. Write report to manually check if correlation tests are aligned----#
  # #-----------------------------------------#
  # outdir <- paste0("7_food_producing_GLM_output_summaries/GLM_output_", i, ".txt")
  # write_glm_report_vet_path(dataset = dataset_analysis, category = i,
  #                           fit_models_lst = fit_models_lst,
  #                           select_model_lst = select_model_lst,
  #                           pois_ZI = pois_ZI, NB_ZI = NB_ZI,
  #                           output_directory = outdir)
  # 
  # 
  # 
  # 

#   glmCOMpoisson <- glm.cmp(Number_resistants~Year_simple + offset(log(Sample_size )), data = dataset_analysis)
#   print(glmCOMpoisson)
#   
#   # quasi_mod <- glm(Number_resistants ~ Year_simple+ offset(log(Sample_size)),family = quasipoisson,data = dataset_analysis)
#   # summary(quasi_mod)
# 
#   glmCOMpoisson
#   summary(glmCOMpoisson)
# 
# 
#   print(glmCOMpoisson)
#   coef(glmCOMpoisson)
#   nu(glmCOMpoisson)[1]
#   sdev(glmCOMpoisson)
#   vcov(glmCOMpoisson)
# 
#   AIC(glmpoissonirr)
#   AIC(glmCOMpoisson, k = 2)
#   AIC(NB)
# 
#   # Likelihood ratio test for dispersion parameter
#   # Test for H_0: dispersion equal to 1 vs. H_1: not equal to 1
#   # (i.e. Poisson vs. COM-Poisson regression models)
#   lrt = equitest(glmCOMpoisson)
#   lrt
#  
#   capture.output(print("underdisperal model summary"),file = output_file_name, append = "TRUE")
# 
#   capture.output(print(summary(glmCOMpoisson)),file = output_file_name, append = "TRUE")
# 
#   capture.output(print("compare underdisperal model"),file = output_file_name, append = "TRUE")
# 
#   capture.output(print(lrt),file = output_file_name, append = "TRUE")
# 
# #-----------------------------------------#
# ### f. ZI model----#
# #-----------------------------------------#
# 
#   modelZINB<-zeroinfl(Number_resistants ~ Year_simple + offset(log(Sample_size )) | Year_simple, data = dataset_analysis,  link = "logit", dist = "negbin")
#   #modelZINB1<-zeroinfl(Number_resistants ~ Year_simple, offset = log(Sample_size ), data = dataset_analysis,  link = "logit", dist = "negbin")
#   summary(modelZINB)
# 
# 
#   capture.output(print("Output from ZI NB model"),file = output_file_name, append = "TRUE")
#   capture.output(print(summary(modelZINB)),file = output_file_name, append = "TRUE")
# 
# 
#   # Poisson -----#
#   #zero-inflated Poisson model #logit? is for zero-inflated - two groups
#   #The zero-inflated Poisson model assumes that the population consists of two ‘latent’ (or unobserved) groups. The first group consists
#   #of observational units who always have zero counts. The first group is referred to as the ‘excess’ zeroes group (inflation component). Second group is the count component.
#   #include the offset in the count component, but not in the zero inflation component
# 
#   modelZIP<-zeroinfl(Number_resistants~Year_simple + offset(log(Sample_size )) | Year_simple, data = dataset_analysis, link = "logit", dist = "poisson")
#   #modelZIP1<-zeroinfl(Number_resistants~Year_simple, offset = log(Sample_size ), data = dataset_analysis, link = "logit", dist = "poisson")
#   summary(modelZIP)
#   AIC(modelZIP)
# 
#   capture.output(print("Output from ZI Poisson model"),file = output_file_name, append = "TRUE")
#   capture.output(print(summary(modelZIP)),file = output_file_name, append = "TRUE")
# 
#   # Compare ZI models AIC ------#
#     # ZI NB model AIC -----#
# 
#   AIC_ZINB <- AIC(modelZINB)
# 
#   capture.output(print(paste("AIC of ZI NB model", AIC_ZINB)),file = output_file_name, append = "TRUE")
# 
#     # ZI poisson model AIC -----#
#   AIC_ZI_poisson <- AIC(modelZIP)
# 
#   AIC_ZINB
#   AIC(NB)
#   AIC(glmpoissonirr)
#   AIC_ZI_poisson
#   capture.output(print(paste("AIC of ZI Poisson model", AIC_ZI_poisson)),file = output_file_name, append = "TRUE")
# 
# 
#   # Check NB vs ZI NB---------#
# 
#   #NB versus zero-inflated NB
#   vuong(NB,modelZINB)
# 
# 
#   NB_vs_ZINB<- vuong(NB,modelZINB)
#   testZeroInflation(NB)
#   
#   capture.output(print("Vuong Test NB vs ZI NB model   "),file = output_file_name, append = "TRUE")
#   capture.output(print(NB_vs_ZINB),file = output_file_name, append = "TRUE")
#   capture.output(print("According to DHARMA no zero inflation for NB (p =1)"),file = output_file_name, append = "TRUE")
#   #3 Check poisson vs ZI poisson---------#
#   vuong(glmpoissonirr,modelZIP)
# 
#   pois_vd_ZIpois<- vuong(glmpoissonirr,modelZIP)
#   testZeroInflation(glmpoissonirr) #No zero inflation according to DHARMA
# 
#   capture.output(print("Vuong Test Poisson vs ZI Poisson model   "),file = output_file_name, append = "TRUE")
#   capture.output(print(pois_vd_ZIpois),file = output_file_name, append = "TRUE")
#   capture.output(print("According to DHARMA no zero inflation for Poisson (p = 0.44)"),file = output_file_name, append = "TRUE")
#   # Likelihood ratio test to compare Zero-inflated Poisson with Zero-inflated NB -----#
# 
#   lrtest(modelZIP,modelZINB)
# 
#   ZIpois_vd_ZINB<- lrtest(modelZIP,modelZINB)
# 
#   capture.output(print("LR Test ZI Poisson vs NB model   "),file = output_file_name, append = "TRUE")
#   capture.output(print(ZIpois_vd_ZINB),file = output_file_name, append = "TRUE")
# 
# 
# 
#   # Likelihood ratio test to compare Zero-inflated NB with Zero-inflated Poisson -----#
# 
#   lrtest(modelZINB,modelZIP)
# 
#   ZINB_vd_ZIPois<- lrtest(modelZINB,modelZIP)
# 
#   capture.output(print("LR Test ZI NB vs ZI Poisson model   "),file = output_file_name, append = "TRUE")
#   capture.output(print(ZINB_vd_ZIPois),file = output_file_name, append = "TRUE")
#   capture.output(print("All models give no significance -- no model change has been performed"),file = output_file_name, append = "TRUE")
# 
# }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})


names(graph_data)
rm(overdispersion_plot_list)

#===========================================================================#
# 4. Add in data from hosts with too few data points ---------------
#===========================================================================#

# format data 
  
for (i in categories_to_exclude){
  dataset_analysis_raw <- data_by_category_lst[[i]]
  dataset_analysis <- dataset_analysis_raw %>%
    mutate(
      category = i,    
      Percent_resistant_predict = NA,
           CI_upper = NA,
           CI_lower = NA,
           Sample_size.x = Sample_size,
           icon = "",
           p.value = NA,
           signif_level_raw=NA,
           recent_years_sign = NA,  
           Year_recent = NA,) %>%
    dplyr::select(category, Year,Year_recent, Pathogen, Host,Indicator,Percent_resistant,Percent_resistant_predict,CI_upper,CI_lower,Sample_size.x,
                  icon, p.value, signif_level_raw, recent_years_sign)
  graph_data_list[[i]] <- dataset_analysis
  
}
names(graph_data_list$`Poultry_E. coli_Colistin resistance`)
names(graph_data_list$`Fattening turkeys_Enterococcus faecalis_MDR`)
write_csv(bind_rows(graph_data_list, .id = "category"),file = "7_food_producing_data_and_GLM_predictions_2026_v01.csv")


#===========================================================================#
# 5. Adjust p values (FDR correction) ----
#===========================================================================#


performing_FDR1 <- read_csv("7_food_producing_data_and_GLM_predictions_2026_v01.csv")


num_test <- performing_FDR1 %>%
  dplyr::select(Pathogen, Host, Indicator) %>%
  distinct() %>%
  group_by(Pathogen,Host) %>%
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

performing_FDR <- left_join(performing_FDR1,num_test, by = c("Pathogen", "Host"))     %>%
  group_by(Pathogen, Host)%>%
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


write.csv(performing_FDR, "7_food_producing_data_and_GLM_predictions_adjusted_2026_v01.csv")

read.csv("7_food_producing_data_and_GLM_predictions_adjusted_2026_v01.csv")

#===========================================================================#
# 6. Make figures ---- 
#===========================================================================#
#---------------------------------------------------------------------------#
## 6.1. Adding icons to figures -------
#---------------------------------------------------------------------------#

font_add('fa-solid', '../font_awesome_font_files/fontawesome-free-6.4.0-desktop/otfs/Font Awesome 6 Free-Solid-900.otf')

upward_arrow <- "<span style='font-family:fa-solid'>&#xf062;</span>"
downward_arrow <- "<span style='font-family:fa-solid'>&#xf063;</span>" 
equals <- "<span style='font-family:fa-solid'>&#xf52c;</span>"   #" = " 
oscillate <- "<span style='font-family:fa-solid'>&#xf83e;</span>"   #" ~ "
arrow_right <-  "<span style='font-family:fa-solid'>&#xf061;</span>"
arrow_trend_up <- "<span style='font-family:fa-solid'>&#xe098;</span>"
arrow_trend_down <- "<span style='font-family:fa-solid'>&#xe097;</span>"

#---------------------------------------------------------------------------#
## 6.2. Load graph data -----
#---------------------------------------------------------------------------#

graph_data_complete <- read.csv("7_food_producing_data_and_GLM_predictions_adjusted_2026_v01.csv") %>%
  mutate(label_icon = case_when(
    icon == "upward_arrow" ~ upward_arrow,
    icon == "downward_arrow" ~ downward_arrow,
    icon == "equals" ~ equals,
    icon == "oscilate" ~ oscillate,
    is.na(icon) ~ ""),
    adjusted_signif = ifelse(
      is.na(adjusted_signif), 
      "", 
      adjusted_signif
      ),
    label_icon2 = case_when(
      recent_years_sign == "arrow-right-long" ~ arrow_right,
      recent_years_sign == "arrow-trend-up" ~ arrow_trend_up,
      recent_years_sign == "arrow-trend-down" ~ arrow_trend_down,
      recent_years_sign == "" ~ "",
      .default = ""
    )) %>%
  mutate(label = paste(label_icon,adjusted_signif," ",label_icon2, sep=" "))

y_coords_oth <- graph_data_complete %>%
  mutate(Level_indicator = if_else(grepl("MDR|pan-S",Indicator), "Primary","Secondary")) %>%
  filter(!grepl("MRSA",Pathogen))%>%
  filter(Year == 2023) %>%
  group_by(Host,Pathogen,Level_indicator)%>%
  mutate(rank = rank(Percent_resistant_predict))%>%
  ungroup() %>%
  mutate(y_coord = case_when(
    rank == 1 ~ 10,
    rank == 2 ~ 30,
    rank == 3 ~ 50
  )) %>%
  dplyr::select(Host,Pathogen,Indicator,y_coord)

y_coords_mr <- graph_data_complete %>%
  mutate(Level_indicator = if_else(grepl("MDR|pan-S",Indicator), "Primary","Secondary")) %>%
  filter(grepl("MRSA",Pathogen))%>%
  filter(grepl("2021|2022|2023",Year)) %>%
  filter(!is.na(Percent_resistant_predict))%>%
  group_by(Host,Pathogen,Level_indicator)%>%
  mutate(rank = rank(Percent_resistant_predict))%>%
  ungroup() %>%
  mutate(y_coord = case_when(
    rank == 1 ~ 10,
    rank == 2 ~ 30,
    rank == 3 ~ 50
  )) %>%
dplyr::select(Host,Pathogen,Indicator,y_coord)


y_coords<-rbind(y_coords_mr,y_coords_oth) 
  

graph_data_complete_labels <- left_join(graph_data_complete,y_coords, by = c("Host","Pathogen","Indicator"))


#-----------------------------------------#
### A. E. coli ----
#-----------------------------------------#
E.coli_sample_size <- Indicator_vet_data %>%
    filter(Pathogen == "E_coli") %>%
    group_by(Year,Host,Pathogen) %>%
    summarise(sample_size = median(as.numeric(Sample_size), na.rm=TRUE)) %>%
    ungroup()

(E_coli_graph <- graph_data_complete_labels %>%
  filter(Pathogen == "E. coli") %>%
    mutate(Level_indicator = if_else(grepl("MDR|pan-S",Indicator), "Primary","Secondary")) %>%
    ggplot(aes(label = label_icon))+
    geom_bar(aes(x=Year, y = as.numeric(Percent_resistance), fill = Indicator), stat="identity", position = "dodge")+
    geom_ribbon(aes(x=Year, fill = Indicator, ymin = CI_lower, ymax = CI_upper, y = Percent_resistant_predict), alpha = 0.25)+
    geom_smooth(aes(x=Year, colour = Indicator, y = Percent_resistant_predict),stat = "identity")+
    scale_fill_manual(values = BELMAP_Indicator_colourscheme,breaks=c("MDR", "pan-S", "Ciprofloxacin resistance", "Colistin resistance", "ESBL producers"))+
    scale_colour_manual(values = BELMAP_Indicator_colourscheme,breaks=c("MDR", "pan-S", "Ciprofloxacin resistance", "Colistin resistance", "ESBL producers"))+
    facet_grid(Level_indicator ~ Host)+
   # geom_richtext( size = 16, hjust = 0, label.colour = NA) +
    scale_x_continuous(limits = c(2010,2027), breaks = seq(2011,2025,1))+
    scale_y_continuous(limits = c(-5,100), breaks = seq(0,100,50))+
    geom_richtext(aes(x = 2025, y = y_coord, 
                      label = label, 
                      fill = Indicator), stat = "unique", 
                      colour= "white", show.legend = FALSE)+
    # fill = NA, label.color = NA, # remove background and outline
    # label.padding = grid::unit(rep(0, 4), "pt")) +
  #  geom_text(aes(x = Year, y = 2, label = Sample_size.x), na.rm = TRUE, size = 2.5)+  #make this additional for interactive report
    labs(y= "% Resistance")&
    moiras_graph_theme())   

#-----------------------------------------#
### B. MRSA ----
#-----------------------------------------#
graph_data_MRSA <- graph_data_complete_labels %>%
  filter(Pathogen == "MRSA") %>%
  mutate(label = if_else(grepl("pigs|Sow",Host),"",label))

(MRSA_graph <- graph_data_MRSA %>%
   ggplot()+
   geom_bar(aes(x=Year, y = as.numeric(Percent_resistance), fill = Indicator), stat="identity", position = "dodge")+
   geom_vline(data = filter(graph_data_MRSA, grepl("pigs|Sow",Host)),aes(xintercept =2021), colour = "red", linetype= "dashed")+
   geom_ribbon(data = filter(graph_data_MRSA, !grepl("pigs|Sow",Host)),aes(x=Year, fill = Indicator, ymin = CI_lower, ymax = CI_upper, y = Percent_resistant_predict), alpha = 0.1)+
   geom_smooth(data = filter(graph_data_MRSA, !grepl("pigs|Sow",Host)),aes(x=Year, colour = Indicator, y = Percent_resistant_predict),stat = "identity")+
   scale_fill_manual(values = BELMAP_colourscheme)+
   scale_colour_manual(values = BELMAP_colourscheme)+
    geom_richtext(aes(x = 2024.5, y = y_coord, 
                      label = label, 
                      fill = Indicator), stat = "unique", 
                  colour= "white", show.legend = FALSE)+
                  # fill = NA, label.color = NA, # remove background and outline
                  # label.padding = grid::unit(rep(0, 4), "pt")) +
    facet_wrap(~ Host, nrow = 2)+
   scale_x_continuous(limits = c(2010,2025), breaks = seq(2011,2023,1))+
   scale_y_continuous(limits = c(-5,100), breaks = seq(0,100,50))+
 #  geom_text(aes(x = Year, y = 2, label = Sample_size.x), na.rm = TRUE, size = 2.5)+
   labs(y= "% Resistance")+
   moiras_graph_theme()
)   

#-----------------------------------------#
### C. Enterococci ----
#-----------------------------------------#
# graph_data_enterococci <- graph_data_complete_labels %>%
#   filter(grepl("E. f",Pathogen))
# 
# (Enterococci_graph <- graph_data_enterococci %>%
#     ggplot()+
#     geom_bar(aes(x=Year, y = as.numeric(Percent_resistance), fill = Indicator), stat="identity", position = "dodge")+
#     geom_ribbon(aes(x=Year, fill = Indicator, ymin = CI_lower, ymax = CI_upper, y = Percent_resistant_predict), alpha = 0.1)+
#     geom_smooth(aes(x=Year, colour = Indicator, y = Percent_resistant_predict),stat = "identity")+
#     scale_fill_manual(values = BELMAP_colourscheme)+
#     scale_colour_manual(values = BELMAP_colourscheme)+
#     facet_wrap(Pathogen ~ Host, nrow = 2)+
#     geom_richtext(aes(x = 2023.5, y = y_coord, 
#                       label = label, 
#                       colour = Indicator),
#                   fill = NA, label.color = NA, # remove background and outline
#                   label.padding = grid::unit(rep(0, 4), "pt")) +
#     scale_x_continuous(limits = c(2018,2025), breaks = seq(2019,2022,1))+
#     scale_y_continuous(limits = c(-5,100), breaks = seq(0,100,50))+
#  #   geom_text(aes(x = Year, y = 2, label = Sample_size.x), na.rm = TRUE, size = 2.5)+
#     labs(y= "% Resistance")+
#     moiras_graph_theme()
# )   
# 



(E_faecalis_graph <- graph_data_complete_labels %>%
    filter(grepl("Enterococcus faecalis",Pathogen)) %>%
    ggplot()+
    geom_bar(aes(x=Year, y = as.numeric(Percent_resistant), fill = Indicator), stat="identity", position = "dodge")+
    geom_ribbon(aes(x=Year, fill = Indicator, ymin = CI_lower, ymax = CI_upper, y = Percent_resistant_predict), alpha = 0.1)+
    geom_smooth(aes(x=Year, colour = Indicator, y = Percent_resistant_predict),stat = "identity")+
    scale_fill_manual(values = BELMAP_colourscheme)+
    scale_colour_manual(values = BELMAP_colourscheme)+
    facet_wrap(~Host, nrow = 1)+
    scale_x_continuous(limits = c(2018,2027), breaks = seq(2019,2025,1))+
    scale_y_continuous(limits = c(-5,100), breaks = seq(0,100,50))+
   geom_richtext(aes(x = 2026, y = y_coord, 
                     label = label, 
                     fill = Indicator), stat = "unique", 
                 colour= "white", show.legend = FALSE)+
 #   geom_text(aes(x = Year, y = 2, label = Sample_size.x), na.rm = TRUE, size = 2.5)+
    labs(y= "% Resistance")+
    moiras_graph_theme()
) 

(E_faecium_graph <- graph_data_complete_labels %>%
    filter(grepl("Enterococcus faecium",Pathogen)) %>%
    ggplot()+
    geom_bar(aes(x=Year, y = as.numeric(Percent_resistant), fill = Indicator), stat="identity", position = "dodge")+
    geom_ribbon(aes(x=Year, fill = Indicator, ymin = CI_lower, ymax = CI_upper, y = Percent_resistant_predict), alpha = 0.1)+
    geom_smooth(aes(x=Year, colour = Indicator, y = Percent_resistant_predict),stat = "identity")+
    scale_fill_manual(values = BELMAP_colourscheme)+
    scale_colour_manual(values = BELMAP_colourscheme)+
    geom_richtext(aes(x = 2024.5, y = y_coord, 
                      label = label, 
                      fill = Indicator), stat = "unique", 
                  colour= "white", show.legend = FALSE)+
    facet_wrap(~Host, nrow = 1)+
    scale_x_continuous(limits = c(2018,2026), breaks = seq(2019,2025,1))+
    scale_y_continuous(limits = c(-5,100), breaks = seq(0,100,50))+
  #  geom_text(aes(x = Year, y = 2, label = Sample_size.x), na.rm = TRUE, size = 2.5)+
    labs(y= "% Resistance")+
    moiras_graph_theme()
)   



#===========================================================================#
# 7. NOTES and UNUSED CODE----
#===========================================================================#

#---------------------------------------------------------------------------#
## 7.1. Check model agremeent
#---------------------------------------------------------------------------#

# Checks if different selection methods select the same model in the end.

for(i in combined_categories) {
  #-----------------------------------------#
  ### A. Subset data 
  #-----------------------------------------#
  dataset_analysis_raw <- data_by_category_lst[[i]]
  dataset_analysis <- dataset_analysis_raw %>%
    filter(!is.na(Number_resistants))
  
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
  check_model_lst[[i]] <- check_model_selection(glmpoissonirr, NB, dataset_analysis, category = i)
  
  
}

# ===============================================#
#   Veal calves_MRSA_MRSA 
# ===============================================#
# According to lrtest nb, poisson according to AICc/AIC 
# All models have non-significant Year_simple 
# ---- keep as it is! ----#
# ===============================================#

# ===============================================#
#   Beef cattle_E. coli_Ciprofloxacin resistance 
# ===============================================#
# Lrtest poisson; AIC and AIc: NB
# Significant according to Poisson; ns according to NB
# Overdispersion --> retain NB
# ---- keep as it is! ----#
# ===============================================#

# Models to change to simple model 
  # (no year_recent variable because not measured last year)
c("Beef cattle_E. coli_Colistin resistance") 


