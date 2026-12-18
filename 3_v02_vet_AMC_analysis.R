#-------------3. Veterinary AMC ------------------------------------

# This script outlines the analysis for the BELMAP 2023 Chapter 3 - AMC in the Veterinary Sector

# Contents-----
# 1. Define functions
# 2. Load libraries
# 3. Load data
# 4. Sales analysis
# 5. Sales data graphs 
# 6. BD100 Use analysis
# 7. BD100 Use graphs
#----------------------------------------------------------#

#===========================================================================#
# 1. Define functions----
#===========================================================================#

# Function to assign trends
select_icon <- function(correlation, pvalue, values){
  
  if(pvalue <= 0.05){
    
    if(correlation > 0){
      return("upward_arrow")
    } else if (correlation < 0){
      return("downward_arrow")
    }
  } else if(pvalue > 0.05){
    
    variation <- (max(values) - min(values)) / mean(values)
    
    if (variation > 0.25){
      return("oscilate")
    } else if (variation <= 0.25){
      return("equals")
    }
  }
}

significance_stars <- function(p){
  
  signif_stars <- case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ""
  )
  return(signif_stars)

}

#===========================================================================#
# 2. Load libraries and themes----
#===========================================================================#
source("00_setup.R")

BELMAP_colourscheme <- c("#a6cee3","#1f78b4","#b2df8a","#33a02c","#fb9a99","#e31a1c",
                         "#fdbf6f","#ff7f00","#cab2d6")

moiras_graph_theme<- function(..., base_size = 12){theme(
  panel.background = element_rect(fill="#f7f7f7", colour = "#001f3f"), #transparent panel bg
  plot.background = element_rect(fill='#f7f7f7', color=NA), #transparent plot bg
  panel.grid.major.y =  element_line(colour = "#ccc6c4"), #grey y major gridlines
  panel.grid.major.x =  element_blank(), #remove major gridlines
  panel.grid.minor = element_blank(), #remove minor gridlines
  # legend.background = element_rect(fill='#001f3f'), #transparent legend bg
  legend.title = element_text(size = 14),
  legend.text = element_text(size = 12),
  #  legend.box.background = element_rect(fill='#001f3f'),
  text = element_text( family = "Gill Sans MT"),
  axis.text = element_text(size = 14),
  #plot.background=element_blank(),#, , size = 10, family = "calibri"
  axis.title = element_text(size = 16),
  axis.text.x = element_text(angle = 90,vjust = 1, hjust = -1)
)}

# Important step to enable showtext font rendering!
showtext_auto()

#===========================================================================#
# 3. Load data--------
#===========================================================================#

Vet_AMC_Data <- read.csv2(paste0(DATA_ROOT, "/Data/1.AMC/Veterinary_AMC/Veterinary_AMC_2026.csv"),
                           sep = ";", header = TRUE)%>%
  mutate(Year_simple= Year - 2011) 

Vet_AMC_sales <-  Vet_AMC_Data %>%
  filter(grepl("mg/kg biomass", Unit))

Vet_AMC_use <-  Vet_AMC_Data %>%
  filter(grepl("Median BD100", Unit))

#===========================================================================#
# 4. Correlation analysis - sales data -----
#===========================================================================#

#-------------------------------------------------------------------#
## 4.1. List targets----
#-------------------------------------------------------------------#

NAP_targets <- tibble(
  Measurement = c("Total sales (mg/kg biomass)", 
                  "Sales (fluoro)quinolones+ 3rd- and 4th-generation cephalosporins (mg/kg biomass)",
                  "Sales premixes (mg/kg biomass)",
                  "Sales polymyxins (mg/kg biomass)"),
  Target_2024 = c(51.28, 0.61,7.02,1)
  
)

# total_target= 51.28 #35% of 2011 value              # 2020 target was: 73.25 #50% 2011 value  #
# premix_target= 7.02 #25% 2011 value
# red_target = 0.5025 # 25% 2011 value - quinolones and 3rd/4th ceph = red category
# colistin (polymixin = 1)

NAP_2030_targets <- tibble(
  Measurement = c("Total sales (mg/kg biomass)", 
                  "Sales (fluoro)quinolones+ 3rd- and 4th-generation cephalosporins (mg/kg biomass)",
                  "Sales premixes (mg/kg biomass)",
                  "Sales polymyxins (mg/kg biomass)"),
  Target_2030 = c(42, 0.201, 0 , 1)
  
)

# total_target= 43.95 #30% of 2011 value              # 2020 target was: 73.25 #50% 2011 value  #
# premix_target= 0
# red_target = 0.201 # 10% 2011 value - quinolones and 3rd/4th ceph = red category
# colistin (polymixin = 1)

#-------------------------------------------------------------------#
## 4.2. Make data ready for analysis and objects to store analysis ------
#-------------------------------------------------------------------#
qq_plot_list_sales <- list()
results_list_sales <- list()
report_models_sales <- c("Analysis for Veterinary Sales Data","")

sales_ds_split <- split(Vet_AMC_sales, Vet_AMC_sales$Measurement)
sales_categories <- names(sales_ds_split)

#------------------------------------------------------------------------------#
## 4.3. Make calculations for each category (for loop)----
#------------------------------------------------------------------------------#

for(i in names(sales_ds_split)) {
  
  #select dataset for specific measurement
  
  dataset_sales <- sales_ds_split[[i]]
  
  #=============================#
  ###  A. Check assumptions for pearson: qqplots and shapiro-wilk test----
  #=============================#
  
  qqPlot(dataset_sales$Value)
  qqPlot_value <- recordPlot()
  
  qqPlot(dataset_sales$Year)
  qqPlot_year <- recordPlot()
    # Write qqplots to a list
  qq_plot_list_sales[[i]] <- list(
    value = qqPlot_value,
    year  = qqPlot_year
  )
  
  # Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
  # Shapiro-Wilk normality test for Year_simple
  Shapiro_value <- shapiro.test(dataset_sales$Value) 
  Shapiro_year <- shapiro.test(dataset_sales$Year_simple)
  
  #=============================#
  ### B. Calculate correlation tests----
  #=============================#
  
  methods <- c("pearson", "kendall", "spearman")
  
  cor_tests <- lapply(methods, function(m)
    cor.test(dataset_sales$Year_simple,
             dataset_sales$Value,
             method = m)
  )
  
  names(cor_tests) <- methods
  
  Pcortest_Value <- cor_tests$pearson
  Scortest_Value <- cor_tests$spearman
  Kcortest_Value <- cor_tests$kendall
  
  #=============================#
  ### C. Select model and extract direction if signif----
  #=============================#
  
  # Select model
  
  if(Shapiro_value$p.value >  0.05 ){   # if Shapiro > 0.05 - can be treated as normally distributed
    select_correlation_value <-  Pcortest_Value$estimate
    select_correlation_pvalue <-  Pcortest_Value$p.value
    
  }else if(Shapiro_value$p.value <  0.05){ # if Shapiro < 0.05 - not normally distributed
    select_correlation_value <-  Scortest_Value$estimate
    select_correlation_pvalue <-  Scortest_Value$p.value
    
  }else{
    print(paste("ERROR no model selected for",i))
  }
  
  #if signif - extract direction and stars of model
  
  model_icon <- select_icon(correlation = select_correlation_value,
                            pvalue = select_correlation_pvalue, 
                            values = dataset_sales$Value)
  
  signif <- significance_stars(select_correlation_pvalue)
  
  
  
  #=============================#
  ### D. Write report to manually check if correlation tests are aligned
  #=============================#
  report_models_sales <- c(
    report_models_sales,
    
    "====================================================",
    paste("Re Analysis (after data correction) for:", i),
    "====================================================",
    sprintf("Number of observations: %d", nrow(dataset_sales)),
    "",
    
    "----- Testing Normality of year -----",
    capture.output(Shapiro_year),
    "",
    
    "----- Testing Normality of Values -----",
    capture.output(Shapiro_value),
    "",
    
    "#----- Pearson (parametric test, assumes linearity and normality) -----",
    capture.output(Pcortest_Value),
    "",
    
    "----- Kendall (non-parametric test) -----",
    capture.output(Kcortest_Value),
    "",
    
    "----- Spearman (non-parametric test) -----",
    capture.output(Scortest_Value),
    ""
  )
  
  #=============================#
  # Add target and write dataframe for graphs to results list
  #=============================#  
  
  dataset_sales_analysis <- dataset_sales %>%
    left_join(NAP_targets, by = "Measurement") %>%
    left_join(NAP_2030_targets, by = "Measurement") %>%
    mutate(icon   = model_icon,
           signif = signif) %>%
    dplyr::select(Year, Measurement, Value, Unit,
                  Year_simple, Target_2024, Target_2030, icon, signif)
  
  results_list_sales[[i]] <- dataset_sales_analysis
  
  # Close for loops for sales
  
}

#------------------------------------------------------------------------------#
## 4.4 Storage of calculations and plots----
#------------------------------------------------------------------------------#

# Store QQ-plots to manually check assumptions for pearson---------------------#

pdf("QQ_plots_sales.pdf", width = 11, height = 6)
for(i in names(qq_plot_list_sales)){
  print(qq_plot_list_sales[[i]]$value)
  title(main = paste(i, "- Values"))
  
  print(qq_plot_list_sales[[i]]$year)
  title(main = paste(i, "- Years"))
}
dev.off()


### Store dataframe for the graphs---------------------------------------------#


write_csv(bind_rows(results_list_sales),file = "3_v02_vet_AMC_analysis_outcomes.csv")

# Store txt file to manually check alignment models--------------------------#
writeLines(report_models_sales, "3_Vet_AMC_correlations_Sales_data_analysis.txt")

# Directions of all models correspond to each other;
# Level of significance different for Sales (fluoro)quinolones+ 3rd- and 4th-generation cephalosporins (mg/kg biomass):
# Spearson: p = 0.0058; Kendall: p = 0.0114


#===========================================================================#
# 5. Sales data graphs ------
#===========================================================================#
#------------------------------------------------------------------------------#
## 5.1 adding icons to figures ------
#------------------------------------------------------------------------------#

font_add('fa-solid', paste0(DATA_ROOT,'/font_awesome_font_files/fontawesome-free-6.4.0-desktop/otfs/Font Awesome 6 Free-Solid-900.otf'))
showtext_auto()

upward_arrow <- "<span style='font-family:fa-solid'>&#xf062;</span>"
downward_arrow <- "<span style='font-family:fa-solid'>&#xf063;</span>" 
equals <- "<span style='font-family:fa-solid'>&#xf52c;</span>"   #" = " 
oscillate <- "<span style='font-family:fa-solid'>&#xf83e;</span>"   #" ~ "

#------------------------------------------------------------------------------#
## 5.2 Load graph data --------------------------------------------------#
#------------------------------------------------------------------------------#

graph_data_complete <- read.csv("3_v02_vet_AMC_analysis_outcomes.csv", header = TRUE,
                                sep = ",") %>%
  mutate(label_icon = case_when(
    icon == "upward_arrow" ~ upward_arrow,
    icon == "downward_arrow" ~ downward_arrow,
    icon == "equals" ~ equals,
    icon == "oscilate" ~ oscillate
  )) %>%
  mutate(label = if_else(signif == "", label_icon, paste(label_icon,signif,sep=" ")))

Sales_categories

(Sales_graph <- graph_data_complete %>%
    filter(Measurement!="")%>%
    group_by(Measurement) %>%
    mutate(ycoord = min(Value)) %>%
    ungroup()%>%
    mutate(Measurement = fct_relevel(Measurement, c("Total sales (mg/kg biomass)",
                                                    "Sales fluoro(quinolones)+ 3rd- and 4th-generation cephalosporins (mg/kg biomass)",
                                                    "Sales premixes (mg/kg biomass)",                                                  
                                                    "Sales polymyxins (mg/kg biomass)" )))%>%
    ggplot()+
    geom_bar(aes(x = Year, y = Value,fill = Measurement), stat="identity", position = "dodge")+
    geom_hline(aes(yintercept=Target_2030), colour = "red", linetype = "dashed")+
    geom_hline(aes(yintercept=Target_2024), colour = "black", linetype = "dashed")+
    scale_fill_manual(values = BELMAP_colourscheme)+
    scale_colour_manual(values = BELMAP_colourscheme)+
    facet_wrap( ~ Measurement, nrow = 2, scales = "free_y", labeller = label_wrap_gen(width=55))+
    # geom_richtext( size = 16, hjust = 0, label.colour = NA) +
    scale_x_continuous(limits = c(2010,2027), breaks = seq(2011,2025,1))+
    geom_richtext(aes(x = 2026.5, y = ycoord, 
                      label = label, 
                      fill = Measurement), stat = "unique", 
                  colour= "white", show.legend = FALSE)+
    labs(y= "Sales (mg/kg biomass)")&
    moiras_graph_theme()+
    theme(legend.position = "none",
          strip.text = element_text(size = 14))) 


replayPlot()
#===========================================================================#
# 6. BD100 Use analysis--------------------------------------------------
#===========================================================================#

#-------------------------------------------------------------------#
## 6.1. Make data ready for analysis and objects to store analysis ------
#-------------------------------------------------------------------#
# Make objects to store qq plots, data for graphs and manual model checks ----#

qq_plot_list_use <- list()
results_list_use <- list()
report_models_use <- c("Analysis for Veterinary Use Data","")


use_ds_split <- split(Vet_AMC_use, Vet_AMC_use$Measurement)
use_categories <- names(use_ds_split)


# list use indicators

Use_categories<-unique(Vet_AMC_use$Measurement)

#------------------------------------------------------------------------------#
## 6.2. Make calculations for each category (for loop)----
#------------------------------------------------------------------------------#

for(i in names(use_ds_split)){
  
  #select dataset for specific measurement 
  
  dataset_use <- use_ds_split[[i]]
  
  #=============================#
  ### A. Check assumptions for pearson: qqplots and shapiro-wilk test----
  #=============================#
  # Write qqplots to a list
  qqPlot(dataset_use$Value)
  qqPlot_value<- recordPlot()
  
  qqPlot(dataset_use$Year)
  qqPlot_year<- recordPlot()
  
  qq_plot_list_use[[i]] <- list(
    value = qqPlot_value,
    year  = qqPlot_year
  )
  
  # Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
  # Shapiro-Wilk normality test for Year_simple
  Shapiro_value <- shapiro.test(dataset_use$Value) 
  Shapiro_year <- shapiro.test(dataset_use$Year_simple)
  

  #=============================#
  ### B. Calculate correlation tests----
  #=============================#
  methods <- c("pearson", "kendall", "spearman")
  
  cor_tests <- lapply(methods, function(m)
    cor.test(dataset_use$Year_simple,
             dataset_use$Value,
             method = m)
  )
  
  names(cor_tests) <- methods
  
  
  Pcortest_Value <- cor_tests$pearson
  Scortest_Value <- cor_tests$spearman
  Kcortest_Value <- cor_tests$kendall
  
  
  #=============================#
  ### C. Select model and extract direction if signif----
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
  
  model_icon <- select_icon(correlation = select_correlation_value,
                            pvalue = select_correlation_pvalue, 
                            values = dataset_use$Value)
  
  signif <- significance_stars(select_correlation_pvalue)
  
  
  
  #=============================#
  ### D. Write report to manually check if correlation tests are aligned----
  #=============================#
  
  report_models_use <- c(
    report_models_use,
    "====================================================",
    paste("Re Analysis (after data correction) for:", i),
    "====================================================",
    sprintf("Number of observations: %d", nrow(dataset_use)),
    "",
    "----- Testing Normality of year -----",
    capture.output(Shapiro_year),
    "",
    "----- Testing Normality of Values -----",
    capture.output(Shapiro_value),
    "",
    "#----- Pearson (parametric test, assumes linearity and normality) -----",
    capture.output(Pcortest_Value),
    "",
    "----- Kendall (non-parametric test) -----",
    capture.output(Kcortest_Value),
    "",
    "----- Spearman (non-parametric test) -----",
    capture.output(Scortest_Value),
    ""
  )
  
  #=============================#
  ### E. Write dataframe for graphs to results list----
  #=============================#  
  
  dataset_use_analysis <- dataset_use %>%
    mutate(icon   = model_icon,
           signif = signif) %>%
    dplyr::select(Year, Measurement, Value, Unit,
                  Year_simple, icon, signif)
  
  results_list_use[[i]] <- dataset_use_analysis
  
  # Close for loops for use
  
}

#=============================#  
### F. Store QQ-plots to manually check assumptions for pearson------
#=============================#  

pdf("QQ_plots_use.pdf", width = 11, height = 6) 
for(i in names(qq_plot_list_use)){
  print(qq_plot_list_use[[i]]$value) 
  title(main = paste(i, "- Values"))
  print(qq_plot_list_use[[i]]$year) 
  title(main = paste(i, "- Years")) 
  } 

dev.off() 

#=============================#  
### G. Store dataframe for the graphs-----
#=============================#  
write_csv(bind_rows(results_list_use),file = "3_v02_vet_AMC_analysis_outcomes_use.csv") 


# Store txt file to manually check ------------------------------------------# 
writeLines(report_models_use, "3_Vet_AMC_correlations_Use_data_analysis")

# Differences:
# for breeding pigs: difference in significance level: K (*) vs P and S (**)
# for fatteners: difference in significance level K and S (**) and P (***)
# for weaners: K not significant - different significant level for S (*) and P(**)


#===========================================================================#
# 7. use data graphs ------
#===========================================================================#

#------------------------------------------------------------------------------#
## 7.1. load graph data ----
#------------------------------------------------------------------------------#
graph_data_complete_use <- read.csv("3_v02_vet_AMC_analysis_outcomes_use.csv", header = TRUE,
                                    sep = ",") %>%
  mutate(label_icon = case_when(
    icon == "upward_arrow" ~ upward_arrow,
    icon == "downward_arrow" ~ downward_arrow,
    icon == "equals" ~ equals,
    icon == "oscilate" ~ oscillate
  )) %>%
  mutate(label = if_else(signif == "", label_icon, paste(label_icon,signif,sep=" ")))

unique(graph_data_complete_use$Measurement)

#------------------------------------------------------------------------------#
## 7.2. Make graph----
#------------------------------------------------------------------------------#
(use_graph <- graph_data_complete_use %>%
    group_by(Measurement) %>%
    filter(!Measurement=="") %>%
    mutate(ycoord = min(Value)) %>%
    ungroup()%>%
    # mutate(Measurement1 = case_when(
    #   Measurement == "Breeding pigs" ~ "A) Breeding pigs",
    #   Measurement == "Sucklers" ~ "B) Sucklers",
    #   Measurement == "Weaners" ~ "C) Weaners",
    #   Measurement == "Fatteners" ~ "D) Fatteners",
    #   Measurement == "Laying hens" ~ "E) Laying hens",
    #   Measurement == "Broilers" ~ "F) Broilers",
    #   Measurement == "Veal calves" ~ "G) Veal calves"
    # )) %>%
    mutate(Measurement = fct_relevel(Measurement, c("Breeding pigs", "Sucklers",
                                                    "Weaners","Fatteners",
                                                    "Laying hens",  "Broilers",                                               
                                                    "Veal calves" )))%>%
    
    ggplot()+
    geom_bar(aes(x = Year, y = Value,fill = Measurement), stat="identity", position = "dodge")+
    scale_fill_manual(values = BELMAP_colourscheme)+
    scale_colour_manual(values = BELMAP_colourscheme)+
    facet_wrap( ~ Measurement, nrow = 1)+   #, scales = "free_y"
    # geom_richtext( size = 16, hjust = 0, label.colour = NA) +
    scale_x_continuous(limits = c(2017,2026), breaks = seq(2011,2024,1))+
    geom_richtext(aes(x = 2025.5, y = ycoord, 
                      label = label, 
                      fill = Measurement), stat = "unique", 
                  colour= "white", show.legend = FALSE)+
    # fill = NA, label.color = NA, # remove background and outline
    # label.padding = grid::unit(rep(0, 4), "pt")) +
    #  geom_text(aes(x = Year, y = 2, label = Sample_size.x), na.rm = TRUE, size = 2.5)+  #make this additional for interactive report
    labs(y= "Antimicrobial Use - BD100")&
    moiras_graph_theme()+
    theme(legend.position = "none")) 
