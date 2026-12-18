
#----------------------------Build appendix----------------------------------#
# This script builds the appendix for the BELMAP report. It integrates all data
# into one compiles xlsx file. This file will be made public upon publication.

# Contents:
# 1. Load libraries
# 2. AMC data
# 3. AMR data
# 3. O
#---------------------------------------------------------------------------#

#===========================================================================#
# 1. Load libraries----
#===========================================================================#

library(readxl)
library(openxlsx)
library(readr)
library(dplyr)
library(stringr)
DATA_ROOT <- "//sciensano.be/fs/1160_HCInfRes_Employee/S-SPECIFIC/BELMAP/BELMAP2026/BELMAP2026_analysis/"

#===========================================================================#
# 2. AMC data----
#===========================================================================#
# Colnames: "Year", "Measurement", "Value", "Unit", "Sector", 
#           "kg active product", "tonnes of biomass", "Analysis", "Source", "Region"

#------------------#
## 2.1. Human----
#------------------#

Human_AMC_Data <- read_csv2(paste0(DATA_ROOT, "/Data/1.AMC/Human_AMC/Human_AMC_2026_corr.csv"),
                            na = c("", "NA", "-"),
                            trim_ws = TRUE)
Human_AMC_for_appendix <- Human_AMC_Data%>%
  mutate(Analysis = paste("Human AMC -", `ATC group`),
         `tonnes of biomass` = "",
         `kg active product` = "",
         Sector = paste("Human -", Sector))%>%
  select(c("Year", "Measurement", "Value", "Unit", "Sector",
           "kg active product", "tonnes of biomass", "Analysis", "Source", "Region"))

#------------------#
## 2.2. Animal----
#------------------#

Vet_AMC_Data <- read.csv2(paste0(DATA_ROOT, "/Data/1.AMC/Veterinary_AMC/Veterinary_AMC_2025.csv"),
                          sep = ";", header = TRUE)


Vet_AMC_for_appendix <- Vet_AMC_Data%>%
  mutate(Analysis = "Veterinary AMC",
         `tonnes of biomass` = "",
         `kg active product` = "",
         Source = "BelVet-SAC",
         Region = "Belgium",
         Sector = "Veterinary")%>%
  select(c("Year", "Measurement", "Value", "Unit", "Sector",
           "kg active product", "tonnes of biomass", "Analysis", "Source", "Region"))  
  

#------------------#
## 2.3. Intersectoral----
#------------------#

Human_vet_AMC <- read_csv2(paste0(DATA_ROOT, "/Data/1.AMC/Combined_AMC/AMC_vet_human_mg_kg_2026.csv")) %>%
  mutate(
    Sector = case_when(
      grepl("COM",Sector) ~ "Human - Community",
      grepl("HOSP",Sector) ~ "Human - Hospital",
      grepl("National",Sector) ~ "Human",
      grepl("Veterinary",Sector) ~ "Veterinary"
    ),
    Source = case_when(
      grepl("Human", Sector) ~ "ESAC-Net",
      Sector == "Veterinary" ~ "BelVet-SAC"
    ),
    Region = "Belgium",
    Analysis = "Intersectoral"
  )%>%
  select(c("Year", "Measurement", "Value", "Unit", "Sector",
           "kg active product", "tonnes of biomass", "Analysis", "Source", "Region"))  
Intersectoral_for_appendix <- Human_vet_AMC %>%
  mutate(`tonnes of biomass`= as.numeric(`tonnes of biomass`),
         `kg active product`= as.numeric(`kg active product`))%>%
  select(c("Year", "Measurement", "Value", "Unit", "Sector",
           "kg active product", "tonnes of biomass", "Analysis", "Source", "Region"))  
#------------------#
## 2.4. Combine into one dataframe ----
#------------------#

AMC_tab <- rbind(Human_AMC_for_appendix, Vet_AMC_for_appendix, Intersectoral_for_appendix)%>%
  mutate(`tonnes of biomass`= as.numeric(`tonnes of biomass`),
         `kg active product`= as.numeric(`kg active product`))
write_csv2(AMC_tab, "AMC_tab_2026_corr.csv")
openxlsx::write.xlsx(AMC_tab, "AMC_tab_2026_corr.xlsx", rowNames = FALSE)

AMC_tab <- read.csv2("AMC_tab_2026.csv")%>%
  select(c("Year", "Measurement", "Value", "Unit", "Sector",
           "kg.active.product", "tonnes.of.biomass", "Analysis", "Source", "Region")) 
#===========================================================================#
# 3. AMR data----
#===========================================================================#
# Colnames: "Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
#            "Number_resistants",	"Region",	"Surveillance",	"Sector", Analysis

#------------------#
## 3.1. Human AMR----
#------------------#

# List all files
data_file_list <- list()
for (i in pathogen_list) {
  data_file_list[[i]] <- list.files(paste0(DATA_ROOT, "/Data/2.AMR/Human_AMR/", i, "/"),
                                    pattern = ".csv", all.files = TRUE, full.names = TRUE)
}

# Remove unused (double) datafiles (2025 and EARS_EARS)
data_file_list <- lapply(data_file_list, \(x) x[!grepl("2025|EARS_EARS", basename(x))])

length(data_file_list)

# Make for data storage
AMR_human_all <- list()

data_file_list
i = "//sciensano.be/fs/1160_HCInfRes_Employee/S-SPECIFIC/BELMAP/BELMAP2026/BELMAP2026_analysis//Data/2.AMR/Human_AMR/Shigella/Human_AMR_2026_Shigella.csv"

pathogen_data <- read_csv2(file = i,
                         na = c("", "NA", "na"),
                         trim_ws = TRUE)%>%
  mutate(Matrix = "NRC samples",
         Surveillance = "NRC",
         Sample_size = as.numeric(str_replace(Sample_size,",",".")),
         Number_resistants = as.numeric(str_replace(Number_resistants,",",".")),
         Percent_resistant = Number_resistants/Sample_size*100,
         Analysis = "AMR in human pathogens",
         Sector = paste("Human - ", Surveillance, " - ", Matrix),
         Antibiotic = ifelse(Antibiotic == "carbapenem (méropenem)", "Carbapenem", Antibiotic))%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))



AMR_human_all[[i]] <- pathogen_data

AMR_belgian_data <- bind_rows(AMR_human_all)


# 3.x. Load ECDC data
ECDC_data <- read.csv2(paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/ECDC_surveillance_data_combined_2026_download.csv"))
ECDC_data_appendix <- ECDC_data%>%
  mutate(Sector= paste("Human - EARS -", Matrix),
         Analysis = "AMR in human pathogens")%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))






Human_AMR_appendix <- rbind(AMR_belgian_data, ECDC_data_appendix)


write_csv2(Human_AMR_appendix, "Human_AMR_appendix.csv")
write.xlsx(Human_AMR_appendix, "Human_AMR_appendix.xlsx", rowNames = FALSE)
#------------------#
## 3.2. Zoonoses----
#------------------#

### 3.2.a. Salmonella----
#----------------------------------#
sal_hum <- read_csv2(paste0(DATA_ROOT, "/Data/2.AMR/Zoonotic_AMR/Salmonella/Salmonella_data_2026_human.csv"))
sal_hum_appx <- sal_hum%>%
  mutate(Percent_resistant = Number_resistant/Sample_size*100,
         Region = "Belgium",
         Pathogen = S.Species,
         Surveillance = "NRC Salmonella",
         Sector = "human",
         Analysis = "Zoonotic pathogens in humans and the food chain",
         Number_resistants = Number_resistant
         )%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))

sal_vet <- read_csv2(paste0(DATA_ROOT,"/Data/2.AMR/Zoonotic_AMR/Salmonella/Salmonella_data_2026_vet.csv"))

sal_vet_appx <- sal_vet%>%
  mutate(Percent_resistant = as.numeric(Number_resistant)/as.numeric(Sample_size)*100,
         Region = "Belgium",
         Pathogen = S.Species,
         Surveillance = "NRL AMR",
         Sector = Source,
         Analysis = "Zoonotic pathogens in humans and the food chain",
         Number_resistants = Number_resistant,
         Antibiotic = ifelse(Antibiotic == "Cipofloxacin", "Ciprofloxacin", Antibiotic)
  )%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))
### 3.2.b. Campylobacter ----
#----------------------------------#
camp_vet <- read_excel(paste0(DATA_ROOT,"/Data/Raw/Campylobacter_data_2026 - vet.xlsx")) %>%
  rename(Antibiotic = Indicator,
         Sector = Host)

camp_vet_appx <- camp_vet%>%
  mutate(Percent_resistant = as.numeric(Number_resistants)/as.numeric(Sample_size)*100,
         Surveillance = "NRL AMR",
         Analysis = "Zoonotic pathogens in humans and the food chain",
         Region = "Belgium")%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))

camp_coli_hum <- read_excel(paste0(DATA_ROOT,"/Data/Raw/Campylobacter_data_2026_coli - human - LHUB ULB.xlsx"))%>%
  rename(Number_resistants = number_resistant,
         Sample_size = Samples_tested)

camp_coli_hum_appx <- camp_coli_hum%>%
  mutate(
    Surveillance = "LHUB ULB",
    Percent_resistant = Number_resistants/Sample_size*100,
    Analysis = "Zoonotic pathogens in humans and the food chain",
    Region = "Belgium",
    Sector = "human"
    )%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))

camp_jj_hum <- read_excel(paste0(DATA_ROOT,"/Data/Raw/Campylobacter_data_2026_jejuni_coli - human - CHU Liege.xlsx"))%>%
  rename(Number_resistants = number_resistant,
         Sample_size = Samples_tested)
camp_jj_hum_appx <- camp_jj_hum%>%
  mutate(
    Surveillance = "CHU Liege",
    Percent_resistant = Number_resistants/Sample_size*100,
    Analysis = "Zoonotic pathogens in humans and the food chain",
    Region = "Belgium",
    Sector = "human"
  )%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))

### 3.2.c Combine----
#----------------------------------#
write_csv2(rbind(sal_vet_appx, sal_hum_appx, camp_vet_appx, camp_coli_hum_appx, camp_jj_hum_appx), "zoonotic_disease_appx.csv")
write.xlsx2(rbind(sal_vet_appx, sal_hum_appx, camp_vet_appx, camp_coli_hum_appx, camp_jj_hum_appx), "zoonotic_disease_appx.xlsx", rowNames = FALSE)


#------------------#
## 3.3. Food-producing animals----
#------------------#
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
)
Indicator_vet_data_appendix <- Indicator_vet_data %>%
  mutate(Percent_resistant = Number_resistants/Sample_size*100,
         Region = "Belgium",
         Antibiotic = "Indicator",
         Surveillance = "NRL AMR",
         Sector = Host,
         Analysis = "AMR in food-producing animals")%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))
write_csv2(Indicator_vet_data_appendix, "tab_indicator_vet_appendix.csv")
write.xlsx2(Indicator_vet_data_appendix, "tab_indicator_vet_appendix.xlsx", rowNames = FALSE)

#------------------#
## 3.4. Sick animals----
#------------------#

vet_path_data_raw <- read_csv2(paste0(DATA_ROOT, "/Data/2.AMR/Veterinary_AMR/Veterinary_AMR_2026.csv"),
                               na = c("", "NA", "-"),
                               trim_ws = TRUE
)
vet_path_appdx <- vet_path_data_raw%>%
  mutate(Antibiotic1= str_to_title(Antibiotic)) %>%
  mutate(Antibiotic = case_when(
    grepl("Tmpsmx",Antibiotic1) ~ "TMP-SMX",
    grepl("Penicilline_g",Antibiotic1) ~ "Penicilline G",
    grepl("Tmp-Smx",Antibiotic1) ~ "TMP-SMX",
    grepl("Amx_clav",Antibiotic1) ~ "Amoxyclav",
    .default = Antibiotic1),
    Surveillance = Data_source,
    Indication = ifelse(is.na(Indication), "", paste0("_", Indication)),
    Sector = paste0(Source, Indication),
    Analysis = "AMR in veterinary pathogens",
    Number_resistants = Number_resistant,
    Percent_resistant = Number_resistants/ Sample_size*100,
    Pathogen = Bacteria,
    Region = "Belgium"
    ) %>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))
write.csv2(vet_path_appdx, "veterinary_path_appendix.csv")
write.xlsx2(vet_path_appdx, "veterinary_path_appendix.xlsx", rowNames = FALSE)

#------------------#
## 3.5. Combine AMR data into AMR tab datafile ----
#------------------#

human_appx <- read.csv2("Human_AMR_appendix.csv")%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))

zoo_appx <- read.csv2("zoonotic_disease_appx.csv")%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))

food_prod_appdx <- read.csv2("tab_indicator_vet_appendix.csv")%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))

vet_path_appdx <- read.csv2("veterinary_path_appendix.csv")%>%
  select(c("Year",	"Pathogen",	"Antibiotic",	"Sample_size","Percent_resistant",
           "Number_resistants",	"Region",	"Surveillance",	"Sector", "Analysis"))

Appendix_tab_AMR <- rbind(human_appx, zoo_appx, food_prod_appdx, vet_path_appdx)

write.csv2(Appendix_tab_AMR, "Appendix_tab_AMR.csv")
write.xlsx(Appendix_tab_AMR, "Appendix_tab_AMR.xlsx", rowNames = FALSE)

Appendix_tab_AMR <- Appendix_tab_AMR %>%
  mutate(Number_resistants = as.numeric(Number_resistants),
         Sample_size = as.numeric(Sample_size),
         Percent_resistant= 100*Number_resistants/Sample_size)

#===========================================================================#
# 4. Watchlist ----
#===========================================================================#

Watchlist <- read.csv2(paste0(DATA_ROOT, "/Data/3. Environment/251218 BE_WISE-SoE_WatchList_clean_RN3.csv"))

#===========================================================================#
# 5. Combine tabs into one appendix file ----
#===========================================================================#

openxlsx::write.xlsx(AMC_tab, file="BELMAP_appendix_2026.xlsx", sheetName="AMC", rowNames=FALSE)
openxlsx::write.xlsx(Appendix_tab_AMR, file="BELMAP_appendix_2026.xlsx", sheetName="AMR", append=TRUE, rowNames=FALSE)
openxlsx::write.xlsx(Watchlist, file="BELMAP_appendix_2026.xlsx", sheetName="WatchList", append=TRUE, rowNames=FALSE)

openxlsx::write.xlsx(
  list(
    AMC      = AMC_tab,
    AMR      = Appendix_tab_AMR,
    WatchList = Watchlist
  ),
  file = "BELMAP_appendix_2026.xlsx",
  rowNames = FALSE
)
