#-------------3. Veterinary AMC ------------------------------------

#This script outlines the analysis for the BELMAP 2023 Chapter 3 - AMC in the Veterinary Sector

#Contents-----
#1. Define functions
#2. Load libraries
#3. Load data
#4. Sales analysis
#5. Sales data graphs 
#6. BD100 Use analysis
#7. BD100 Use graphs

#1. Define functions----

#Function to assign trends
select_icon <- function(correlation, pvalue, values){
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


#2. Load libraries and themes----
library(tidyverse)
library(patchwork)
library(jpeg)
library(scales)
library(extrafont)
library(remotes)
library(extrafontdb)
library(magrittr)
library(AER)
library(AICcmodavg)
library(pscl)
library(MASS)
library(COMPoissonReg)
library(performance)
library(grid)
#library(emojis)
library(ggtext)
library(ggrepel)
library(showtext)
#load.fontawesome()
# install.packages("showtext")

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


#3. Load data--------
Vet_AMC_Data2 <- read.csv2("\\\\sciensano.be/fs/1160_HCInfRes_Employee/USERS/Iris/Veterinary_AMC_2023.csv",
                          sep = ";", header = TRUE)%>%
  mutate(Year_simple= Year - 2011) 

Vet_AMC_sales2 <-  Vet_AMC_Data2 %>%
  filter(grepl("mg/kg biomass", Unit))

Vet_AMC_use2 <-  Vet_AMC_Data2 %>%
  filter(grepl("Median BD100", Unit))

#4. Sales analysis--------------------------------------------------
#Correlation analysis - sales data
#-------------------------------------------------------------------#

## List targets---------------------------------------------------##
NAP_targets <- tibble(
  Measurement = c("Total sales (mg/kg biomass)", 
                  "Sales fluoro(quinolones)+ 3rd- and 4th-generation cephalosporins (mg/kg biomass)",
                  "Sales premixes (mg/kg biomass)",
                  "Sales polymyxins (mg/kg biomass)"),
  Target = c(51.28, 0.61,7.02,1)
  
)

# total_target= 51.28 #35% of 2011 value              # 2020 target was: 73.25 #50% 2011 value  #
# premix_target= 7.02 #25% 2011 value
# red_target = 0.5025 # 25% 2011 value - quinolones and 3rd/4th ceph = red category
# colistin (polymixin = 1)

NAP_2030_targets <- tibble(
  Measurement = c("Total sales (mg/kg biomass)", 
                  "Sales fluoro(quinolones)+ 3rd- and 4th-generation cephalosporins (mg/kg biomass)",
                  "Sales premixes (mg/kg biomass)",
                  "Sales polymyxins (mg/kg biomass)"),
  Target = c(42, 0.61, 0 , 1)
  
)

# total_target= 51.28 #70% of 2011 value              # 2020 target was: 73.25 #50% 2011 value  #
# premix_target= 0
# red_target = 0.5025 # 90% 2011 value - quinolones and 3rd/4th ceph = red category
# colistin (polymixin = 1)
# list sales indicators

# Make objects to store qq plots, data for graphs and manual model checks ----#

qq_plot_list<- list()
results_list <- list()
report_models <- c("Analysis for Veterinary Sales Data","")


# Make data ready for analysis -----------------------------------------------#

sales_ds_split <- split(Vet_AMC_sales2, Vet_AMC_sales2$Measurement)
sales_categories <- names(sales_ds_split)
sales_ds_split$`Total sales (mg/kg biomass)`

#------------------------------------------------------------------------------#
## Make calculations for each category (for loop)
#------------------------------------------------------------------------------#

for(i in names(sales_ds_split)) {
  
  #select dataset for specific measurement
  
  dataset_sales <- sales_ds_split[[i]]
  
  #=============================#
  # Check assumptions for pearson: qqplots and shapiro-wilk test
  # Write qqplots to a list
  #=============================#
  
  qqPlot(dataset_sales$Value)
  qqPlot_value<- recordPlot()
  
  qqPlot(dataset_sales$Year)
  qqPlot_year<- recordPlot()
  
  qq_plot_list[[i]] <- list(
    value = qqPlot_value,
    year  = qqPlot_year
  )
  
  # Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
  # Shapiro-Wilk normality test for Year_simple
  Shapiro_value <- shapiro.test(dataset_sales$Value) 
  Shapiro_year <- shapiro.test(dataset_sales$Year_simple)
  
  print(paste("Shapiro year: ",Shapiro_year$statistic, Shapiro_year$p.value))
  print(paste("Shapiro value: ", Shapiro_value$statistic, Shapiro_value$p.value))
  
  #=============================#
  # Calculate correlation tests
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
  
  model_icon <- select_icon(correlation = select_correlation_value,
                            pvalue = select_correlation_pvalue, 
                            values = dataset_sales$Value)
  
  signif <- significance_stars(select_correlation_pvalue)
  
  

  #=============================#
  # Write report to manually check if correlation tests are aligned
  #=============================#
  report_models <- c(
    report_models,
    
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
    mutate(icon   = model_icon,
           signif = signif) %>%
    dplyr::select(Year, Measurement, Value, Unit,
                  Year_simple, Target, icon, signif)
  
  results_list[[i]] <- dataset_sales_analysis
  
  # Close for loops for sales

}

#------------------------------------------------------------------------------#
# Storage of calculations and plots
#------------------------------------------------------------------------------#

# Store QQ-plots to manually check assumptions for pearson---------------------#

pdf("QQ_plots.pdf", width = 11, height = 6)
for(i in names(qq_plot_list)){
  replayPlot(qq_plot_list[[i]]$value)
  title(main = paste(i, "- Values"))
  
  replayPlot(qq_plot_list[[i]]$year)
  title(main = paste(i, "- Years"))
}
dev.off()


# Store dataframe for the graphs---------------------------------------------#

dataset_sales_analysis <- bind_rows(results_list)
write_csv(dataset_sales_analysis,file = "3_v02_vet_AMC_analysis_outcomes.csv")

# Store txt file to manually check ------------------------------------------#
writeLines(report_models, "3_Vet_AMC_correlations_Sales_data_analysis.txt")



#5. Sales data graphs --------------------------------------------------------

# adding icons to figures ------------------------------------#

font_add('fa-solid', '../font_awesome_font_files/fontawesome-free-6.4.0-desktop/otfs/Font Awesome 6 Free-Solid-900.otf')

upward_arrow <- "<span style='font-family:fa-solid'>&#xf062;</span>"
downward_arrow <- "<span style='font-family:fa-solid'>&#xf063;</span>" 
equals <- "<span style='font-family:fa-solid'>&#xf52c;</span>"   #" = " 
oscillate <- "<span style='font-family:fa-solid'>&#xf83e;</span>"   #" ~ "



#load graph data --------------------------------------------------#

graph_data_complete <- read.csv("3_vet_AMC_analysis_outcomes.csv", header = TRUE,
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
    geom_hline(aes(yintercept=Target), colour = "red", linetype = "dashed")+
    scale_fill_manual(values = BELMAP_colourscheme)+
    scale_colour_manual(values = BELMAP_colourscheme)+
    facet_wrap( ~ Measurement, nrow = 2, scales = "free_y", labeller = label_wrap_gen(width=55))+
    # geom_richtext( size = 16, hjust = 0, label.colour = NA) +
    scale_x_continuous(limits = c(2010,2026), breaks = seq(2011,2024,1))+
    geom_richtext(aes(x = 2025.5, y = ycoord, 
                      label = label, 
                      fill = Measurement), stat = "unique", 
                  colour= "white", show.legend = FALSE)+
    labs(y= "Sales (mg/kg biomass)")&
    moiras_graph_theme()+
    theme(legend.position = "none",
          strip.text = element_text(size = 14))) 


replayPlot()

#6. BD100 Use analysis--------------------------------------------------

# Make objects to store qq plots, data for graphs and manual model checks ----#

qq_plot_list_use <- list()
results_list_use <- list()
report_models_use <- c("Analysis for Veterinary Use Data","")


# Make data ready for analysis -----------------------------------------------#

use_ds_split <- split(Vet_AMC_use2, Vet_AMC_use2$Measurement)
use_categories <- names(use_ds_split)
use_ds_split$`Total sales (mg/kg biomass)`

# total_target= 73.25 #50% 2011 value
# premix_target= 14.05 #50% 2011 value
# red_target = 0.5025 # 25% 2011 value - quinolones and 3rd/4th ceph = red category
# colistin (polymixin = 1)


# list use indicators

Use_categories<-unique(Vet_AMC_use$Measurement)

#mkae output test results file
capture.output(print("Analysis of Veterinary Use data"),file = "3_Vet_AMC_correlations/use_data_analysis.txt")

#make list for overdispersion plots
qq_plot_list<- list()
#open for loop use ---------------------------
#i =  "Total sales \\(mg\\/kg biomass\\)"
for(i in Use_categories){
  
  # 1. check assumptions for Pearsons
  dataset_use<- Vet_AMC_use %>%
    filter(grepl(i,Measurement,  fixed = TRUE))
  
  capture.output(print(paste("Analysis for",i,sep = " : ")),file = "3_Vet_AMC_correlations/use_data_analysis.txt", append = TRUE)
  
  #save qq plot
  
  #Normality check
  # qqnorm(dataset_sales$Year_simple, pch =1, frame = FALSE)
  # qqline(dataset_sales$Year_simple, col = "steelblue", lwd = 2)
  #
  # qqnorm(dataset_sales$Value, pch =1, frame = FALSE)
  # qqline(dataset_sales$Value, col = "steelblue", lwd = 2)
  
  
  qqPlot(dataset_use$Value)
  qqPlot_value<- recordPlot()
  
  qqPlot(dataset_use$Year)
  qqPlot_year<- recordPlot()
  
  #assign to local environment
  assign(paste(i,"qqplot_value"),print(qqPlot_value))
  assign(paste(i,"qqplot_year"),print(qqPlot_year))
  
  #Shapiro test: if the  p-values are greater than the significance level 0.05 => the distribution of the data are not significantly different from normal distribution
  # Shapiro-Wilk normality test for Year_simple
  
  Shapiro_year <- shapiro.test(dataset_use$Year_simple) #p-value = 0.8698
  capture.output(print("Testing Normality of year"),file = "3_Vet_AMC_correlations/use_data_analysis.txt", append = TRUE)
  capture.output(print(Shapiro_year),file = "3_Vet_AMC_correlations/use_data_analysis.txt", append = TRUE)
  
  
  # Shapiro-Wilk normality test for Value
  Shapiro_value <- shapiro.test(dataset_use$Value) #p-value = 0.4784
  
  capture.output(print("Testing Normality of Values"),file = "3_Vet_AMC_correlations/use_data_analysis.txt", append = TRUE)
  capture.output(print(Shapiro_value),file = "3_Vet_AMC_correlations/use_data_analysis.txt", append = TRUE)
  
  
  # 2. calculate correlation tests
  
  #Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
  Pcor_Value <- cor(dataset_use$Year_simple, dataset_use$Value, method = "pearson")
  Pcortest_Value <- cor.test(dataset_use$Year_simple, dataset_use$Value, method = "pearson")
  Pcor_Value
  #        cor -0.9856587; p-value = 2.905e-08
  Pcortest_Value
  #        cor -0.9856587; p-value = 2.905e-08
  
  capture.output(print("#Pearson (parametric test, assumes linearity and normality) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <cor> and a p-value of <p-value>.
"),file = "3_Vet_AMC_correlations/use_data_analysis.txt", append = TRUE)
  capture.output(print(Pcortest_Value),file = "3_Vet_AMC_correlations/use_data_analysis.txt", append = TRUE)
  
  
  #Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
  Kcor_Value <- cor(dataset_use$Year_simple, dataset_use$Value, method = "kendall")
  Kcortest_Value <- cor.test(dataset_use$Year_simple, dataset_use$Value, method = "kendall")
  Kcor_Value
  # [1] -0.9272727
  
  Kcortest_Value
  #  tau -0.9272727;  p-value = 3.257e-06
  
  capture.output(print("#Kendall (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <tau> and a p-value of <p-value>.
"),file = "3_Vet_AMC_correlations/use_data_analysis.txt",  append = TRUE)
  capture.output(print(Kcortest_Value),file = "3_Vet_AMC_correlations/use_data_analysis.txt", append = TRUE)
  
  
  
  #Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
  Scor_Value <- cor(dataset_use$Year_simple, dataset_use$Value, method = "spearman")
  Scortest_Value <- cor.test(dataset_use$Year_simple, dataset_use$Value, method = "spearman")
  Scor_Value
  #[1] -0.9818182
  
  Scortest_Value
  
  capture.output(print("#Spearman (non-parametric test) if p-value is less than 0.05. We can conclude that Year_simple and Value are significantly correlated with a correlation coefficient of <rho> and a p-value of <p-value>.
"),file = "3_Vet_AMC_correlations/use_data_analysis.txt",  append = TRUE)
  capture.output(print(Scortest_Value),file = "3_Vet_AMC_correlations/use_data_analysis.txt", append = TRUE)
  
  
  # manually check that results of correlation tests are aligned
  
  
  # 3. select correlation and save icon-------------
  #select model
  if(Shapiro_value$p.value >  0.05 ){   # if Shapiro > 0.05 - can be treated as normally distributed
    select_correlation_value <-  Pcortest_Value$estimate
    select_correlation_pvalue <-  Pcortest_Value$p.value
  }else if(Shapiro_value$p.value <  0.05){ # if Shapiro < 0.05 - not normally distributed
    select_correlation_value <-  Scortest_Value$estimate
    select_correlation_pvalue <-  Scortest_Value$p.value
  }else{
    print(paste("ERROR no model selected for",i))
  }
  
  #if signif - extract direction of model
  if(select_correlation_pvalue<0.05){
    if(select_correlation_value > 0){
      model_icon <- "upward_arrow"
      signif = case_when(
        select_correlation_pvalue > 0.01 && select_correlation_pvalue < 0.05 ~ "*",
        select_correlation_pvalue > 0.001 && select_correlation_pvalue < 0.01 ~ "**",
        select_correlation_pvalue < 0.001 ~ "***"
      )
    }else if(select_correlation_value < 0){
      model_icon = "downward_arrow"
      signif = case_when(
        select_correlation_pvalue > 0.01 && select_correlation_pvalue < 0.05 ~ "*",
        select_correlation_pvalue > 0.001 && select_correlation_pvalue < 0.01 ~ "**",
        select_correlation_pvalue < 0.001 ~ "***"
      )
    }
  } else if(select_correlation_pvalue>0.05){
    if((max(dataset_use$Value)-min(dataset_use$Value))/mean(dataset_use$Value) > 0.25){
      model_icon <- "oscilate"
      signif = ""
    }else if((max(dataset_use$Value)-min(dataset_use$Value))/mean(dataset_use$Value) < 0.25){
      model_icon <- "equals"
      signif <- ""
    }
  }
  
  
  # Add icons to datasheet-------------------------
  dataset_use_analysis <- dataset_use %>%
    mutate(icon = model_icon) %>%
    mutate(signif = signif)
  
  # Save output to dataframe for graphs ---------------------
  
  write_csv(dataset_use_analysis,file = "3_vet_AMC_analysis_outcomes_use.csv", append = TRUE)
  
  #close for loop use ---------------------------
  
}