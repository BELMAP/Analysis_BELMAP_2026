#-------------00_Load_data_files ------------------------------------
# This script show how data was loaded if it is not loaded directly within the scripts



source("00_setup.R")
library(AICcmodavg)
library(performance)
library(readxl)
library(stringr)
BELMAP_colourscheme <- BELMAP_colourscheme_AMR



BELMAP_Human_AntiB_colourscheme <- BELMAP_AMR_antibiotic_colourscheme

# 1. Make ECDC datasets ----

# Run once and save. Once saved, go to the last line to read in the combined data


## 1.1 load ECDC data

# ECDC_raw <-  read_csv(paste0(DATA_ROOT, "/Data/2.AMR/Human_AMR/ECDC_surveillance_data_Antimicrobial_resistance_2026_download.txt"),
#                       na = c("", "NA", "-"),
#                       trim_ws = TRUE
# )

## 1.2. Select data

# ECDC_data <- ECDC_raw %>%
#   distinct() %>%
#   separate(col = Population, into = c("Pathogen", "Antibiotic"), sep = "\\|", remove = TRUE) %>%
#   dplyr::select(-c(Unit,TxtValue,RegionCode)) %>%
#   pivot_wider(names_from = Indicator, values_from = NumValue) %>%
#   mutate(
#     Year = Time,
#     Sample_size = `Total tested isolates`,
#     Percent_resistant = `R - resistant isolates, percentage`,
#     Number_resistants = `R - resistant isolates`,
#     Region = RegionName
#   ) %>%
#   dplyr::select(-c(`I - 'susceptible, increased exposure' isolates`,`S - susceptible isolates`,
#                    `Completeness age`,`Completeness gender`,`Penicillin non-wild-type isolates, percentage`,
#                    Time, `R - resistant isolates`, `R - resistant isolates, percentage`,
#                    `Total tested isolates`, RegionName))
# 
## 1.3. make EU dataframe
# 
# ECDC_data_EU <- ECDC_data %>%
#   group_by(Pathogen,Antibiotic,Year) %>%
#   summarise(Sample_size = sum(as.numeric(Sample_size, na.rm = T)),
#             Number_resistants = sum(Number_resistants, na.rm = T))%>%
#   mutate(Percent_resistant = Number_resistants/Sample_size*100,
#          Region = "Europe",
#          Surveillance = "EARS",
#          Matrix = "Blood_CSF")

## 1.4. Make neighbours dataframe

# ECDC_data_neighbours <- ECDC_data %>%
#   filter(grepl("Germany|France|Luxembourg|Netherlands",Region))%>%
#   filter(!(Antibiotic == "Data Quality")) %>%
#   group_by(Pathogen,Antibiotic,Year) %>%
#   summarise(Sample_size = sum(as.numeric(Sample_size, na.rm = T)),
#             Number_resistants = sum(Number_resistants, na.rm = T))%>%
#   mutate(Percent_resistant = Number_resistants/Sample_size*100,
#          Region = "Neighbours",
#          Surveillance = "EARS",
#          Matrix = "Blood_CSF")
## 1.5. Combine dataframes neighbours and EU; harmonize names 
ECDC_data_combined <- rbind(ECDC_data_EU,ECDC_data_neighbours)

ECDC_data_combined <- ECDC_data_combined %>%
  mutate(Pathogen = case_when(
    Pathogen == "Acinetobacter spp." ~ "Acinetobacter",
    Pathogen == "Enterococcus faecalis" ~ "E. faecalis",
    Pathogen == "Enterococcus faecium" ~ "E. faecium",
    Pathogen == "Escherichia coli" ~ "E.coli",
    Pathogen == "Klebsiella pneumoniae" ~ "K.pneumoniae",
    Pathogen == "Pseudomonas aeruginosa" ~ "P. aeruginosa",
    Pathogen == "Staphylococcus aureus" ~ "S. aureus",
    Pathogen == "Streptococcus pneumoniae" ~ "S. pneumoniae"
  )) 

ECDC_data_combined <- ECDC_data_combined %>%
  mutate(Antibiotic = case_when(
    Antibiotic == "Carbapenems" ~ "Carbapenem",
    Antibiotic == "Third-generation cephalosporins" ~ "3GC",
    Antibiotic == "Fluoroquinolones" ~ "Ciprofloxacin",
    Antibiotic == "Vancomycin" ~ "vancomycin",
    Antibiotic == "Combined resistance (fluoroquinolones, aminoglycosides and carbapenems)" ~ "MDR",
    Antibiotic == "Combined resistance (third-generation cephalosporin, fluoroquinolones and aminoglycoside)"~ "MDR",
    Antibiotic == "Meticillin (MRSA)" ~ "Methicillin",
    Antibiotic == "Aminopenicillins" ~ "Aminopenicillins",
    Antibiotic == "Ceftazidime" ~ "3GC",
    Antibiotic == "Macrolides" ~ "Macrolide",
    Antibiotic == "Aminoglycosides" ~ "Aminoglycosides",
    Antibiotic == "High-level gentamicin" ~ "High-level gentamicin",
    Antibiotic == "Penicillins" ~ "Penicillin",
    Antibiotic == "PiperacillinTazobactam"~ "Piperacillin-Tazobactam",
    Antibiotic == "Combined resistance (at least three of piperac. and tazob., fluoroq., ceftaz., aminogl. and carbapenems)" ~ "MDR",
    .default = Antibiotic
  )) %>%
  mutate(Surveillance = "EARS")%>%
  filter(!is.na(Antibiotic))%>%
  filter(Year > 2010 & Antibiotic != "Data quality")%>%
  mutate(category = paste(Pathogen,Antibiotic, Region,Matrix, sep = "_"),
         Number_resistants = as.numeric(Number_resistants),
         Sample_size = as.numeric(Sample_size),
        Percent_resistant = as.numeric(Percent_resistant))

## 1.6. Write to csv file (to store for later use)
write_csv2(ECDC_data_combined, 
            paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/ECDC_surveillance_data_combined_2026_download.csv"))

read_csv2(paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/ECDC_surveillance_data_combined_2026_download.csv"))

# Human AMR ----


#Shigella
pathogen <- "Shigella"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, ".xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
    )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

#Salmonella
pathogen <- "Salmonella_invasive"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, ".xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

#S. pneumoniae
pathogen <- "S.pneumoniae"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, ".xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

# N. gonorrhea
pathogen <- "N.gonorrhea"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, ".xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

# M. tuberculosis
pathogen <- "M.tuberculosis"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, ".VM.xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

# M. pneumoniae
pathogen <- "M.pneumoniae"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, ".xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

# M. genitalum
pathogen <- "M.genitalum"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, ".xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

# H.pylori
pathogen <- "H.pylori"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, ".xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

# H.influenza
pathogen <- "H.influenzae"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, ".xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

# Candida
pathogen <- "Candida"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, "_UZL.xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

# Aspergillus
pathogen <- "Aspergillus"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, "_UZL.xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

pathogen <- "H.influenzae"
h_influenza <- read_csv2(paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))

pathogen <- "C.difficile"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, ".xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",","."))
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/", pathogen, "/Human_AMR_2026_", pathogen, ".csv"))



## EARS data ----
pathogen <- "K.pneumoniae_EARS"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, "_v2.xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",",".")),
    Surveillance = ifelse(Surveillance == "EARS", "EARS", "NSIH-AMR")
    
  )
df <- df%>%
  dplyr::select(-c(`...10`, `...11`, `...12`))
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/K.pneumoniae/Human_AMR_2026_", pathogen, "_v2.csv"))

# E. coli
pathogen <- "E.coli_EARS"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, "_v2.xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",",".")),
    Surveillance = ifelse(Surveillance == "EARS", "EARS", "NSIH-AMR")
    
  )

write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/E.coli/Human_AMR_2026_", pathogen, "_v2.csv"))
  

# E. faecalis
pathogen <- "E.faecalis_EARS"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, "_v2.xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",",".")),
    Surveillance = ifelse(Surveillance == "EARS", "EARS", "NSIH-AMR")
    
  )

write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/E.faecalis/Human_AMR_2026_", pathogen, "_v2.csv"))

# E. faecium
pathogen <- "E.faecium_EARS"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, "_v2.xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",",".")),
    Surveillance = ifelse(Surveillance == "EARS", "EARS", "NSIH-AMR")
    
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/E.faecium/Human_AMR_2026_", pathogen, "_v2.csv"))

# acinetobacter
pathogen <- "acinetobacter_EARS"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, "_v2.xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",",".")),
    Surveillance = ifelse(Surveillance == "EARS", "EARS", "NSIH-AMR")
    
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/acinetobacter/Human_AMR_2026_", pathogen, "_v2.csv"))

# P.aeruginosa
pathogen <- "P.aeruginosa_EARS"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, "_v2.xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",",".")),
    Surveillance = ifelse(Surveillance == "EARS", "EARS", "NSIH-AMR")
    
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/P.aeruginosa/Human_AMR_2026_", pathogen, "_v2.csv"))

# MRSA
pathogen <- "MRSA_EARS"
df <- read_excel(paste0(DATA_ROOT, "Data/Raw/Human_AMR_2026_", pathogen, "_v2.xlsx")) %>%
  mutate(
    Percent_resistant = as.numeric(str_replace(Percent_resistant,",",".")),
    Surveillance = ifelse(Surveillance == "EARS", "EARS", "NSIH-AMR")
    
  )
write.csv2(df, paste0(DATA_ROOT, "Data/2.AMR/Human_AMR/MRSA/Human_AMR_2026_", pathogen, "_v2.csv"))

## Incidence data ----
incidence_data <- read_excel("C:/Users/IrPo11708/Documents/BELMAP2026_analysis/Data/Raw/Incidence_NSIH_2025.xlsx") 
write_csv2(incidence_data, "C:/Users/IrPo11708/Documents/BELMAP2026_analysis/Data/2.AMR/Human_AMR/Incidence_NSIH_2025.csv")
str(incidence_data)

## CPE data ----



df <- na.omit(read_excel("C:/Users/IrPo11708/Documents/BELMAP2026_analysis/Data/Raw/Human_AMR_2026_CPE_formatted.xlsx"))
write_csv2(df, "C:/Users/IrPo11708/Documents/BELMAP2026_analysis/Data/2.AMR/Human_AMR/Human_AMR_2026_CPE_formatted.csv")

str(df)

# Vet pathogens  ----

df_arsia <- read_excel(paste0(DATA_ROOT, "Data/Raw/Copie de Veterinary_AMR_2026_ARSIA.xlsx"))%>%
  dplyr::select(-`...9`, -`...10`)%>%
  rename(Indication = `...11`)

df_dgz <- read_excel(paste0(DATA_ROOT, "Data/Raw/Veterinary_AMR_2026_DGZ_MCC.xlsx"))%>%
  mutate(Data_source = "DGZ_MCC",
         #Replace misspelled antibiotic
         Antibiotic = ifelse(Antibiotic == "AMPRAMYCIN", "APRAMYCIN", Antibiotic))

df_combined <- rbind(df_arsia, df_dgz)%>%
  filter(!is.na(Year))
  

df_02 <- read_excel(paste0(DATA_ROOT, "/Data/2.AMR/Veterinary_AMR/Veterinary_AMR_2026.xlsx"))

write.csv2(df_combined, paste0(DATA_ROOT,"/Data/2.AMR/Veterinary_AMR/Veterinary_AMR_2026.csv"))
write_csv2(df_dgz, paste0(DATA_ROOT,"/Data/2.AMR/Veterinary_AMR/Veterinary_AMR_DGZ_2026.csv"))
write_csv2(df_arsia, paste0(DATA_ROOT,"/Data/2.AMR/Veterinary_AMR/Veterinary_AMR_ARSIA_2026.csv"))

# Zoonotic pathogens

pathogen <- "Salmonella"
salm_hum <- read_excel(paste0(DATA_ROOT,"/Data/Raw/Salmonella_data_2026_human.xlsx"))
salm_vet <- read_excel(paste0(DATA_ROOT,"/Data/Raw/Salmonella_data_2026_vet.xlsx"))

salmonella_data <- rbind(salm_hum, salm_vet)
write_csv2(salm_hum, file = paste0(DATA_ROOT,"/Data/2.AMR/Zoonotic_AMR/Salmonella/Salmonella_data_2026_human.csv"))
write_csv2(salm_vet, file = paste0(DATA_ROOT,"/Data/2.AMR/Zoonotic_AMR/Salmonella/Salmonella_data_2026_vet.csv"))

write_csv2(salmonella_data, file = paste0(DATA_ROOT,"/Data/2.AMR/Zoonotic_AMR/Salmonella/Salmonella_data_2026.csv"))

camp_vet <- read_excel(paste0(DATA_ROOT,"/Data/Raw/Campylobacter_data_2026 - vet.xlsx")) %>%
  rename(Antibiotic = Indicator,
         Source = Host)
camp_coli_hum <- read_excel(paste0(DATA_ROOT,"/Data/Raw/Campylobacter_data_2026_coli - human - LHUB ULB.xlsx"))%>%
  rename(Number_resistants = number_resistant,
         Sample_size = Samples_tested)

camp_jj_hum <- read_excel(paste0(DATA_ROOT,"/Data/Raw/Campylobacter_data_2026_jejuni_coli - human - CHU Liege.xlsx"))%>%
  rename(Number_resistants = number_resistant,
         Sample_size = Samples_tested)

camp_data <- rbind(camp_vet, camp_coli_hum, camp_jj_hum)
names(camp_vet)
names(camp_coli_hum)
names(camp_jj_hum)

write_csv2(camp_data, file = paste0(DATA_ROOT,"/Data/2.AMR/Zoonotic_AMR/C.jejuni/Campylobacter_data_2026.csv"))
write_csv2(camp_vet, file = paste0(DATA_ROOT,"/Data/2.AMR/Zoonotic_AMR/C.jejuni/Campylobacter_data_2026_vet.csv"))
write_csv2(camp_coli_hum, file = paste0(DATA_ROOT,"/Data/2.AMR/Zoonotic_AMR/C.jejuni/C. coli_human_data_2026.csv"))
write_csv2(camp_jj_hum, file = paste0(DATA_ROOT,"/Data/2.AMR/Zoonotic_AMR/C.jejuni/C. jejuni_human_data_2026.csv"))


# Vet indicators  ----


View(df_entero)
df_ecoli_ind <- read_excel(paste0(DATA_ROOT,"Data/Raw/Indicator-VET_data_2026-Ecoli.xlsx"))
summary(as.numeric(df_ecoli_ind$Percent_resistance)
)
df <- df_ecoli_ind




### Read enterococci data ----
data_raw<- read_excel(paste0(DATA_ROOT, "Data/Raw/MDR in enterococcus 2019-2025.xlsx"), sheet = 1,
                      col_names = FALSE,
                      na = c("ND", ""))
# ============================================================#
# 3. Define the animal groups
# ============================================================#

animals <- c(
  "Broilers",
  "Fattening turkeys",
  "Breeding hens",
  "Laying hens",
  "Pigs",
  "Veal calves"
)


# ============================================================#
# 4. Function to extract one species
# ============================================================#

extract_species <- function(data, rows, species, animals) {
  
  # The six animal groups start in columns:
  # 4, 8, 12, 16, 20, 24
  start_cols <- c(4, 8, 12, 16, 20, 24)
  
  map_dfr(seq_along(animals), function(i) {
    
    cols <- start_cols[i]:(start_cols[i] + 3)
    
    tibble(
      Year = data[[1]][rows],
      Host = animals[i],
      Species = species, #E. faecium/ E. faecalis
      Sample_size = data[[cols[1]]][rows],
      MDR = data[[cols[2]]][rows],
      min_CI = data[[cols[3]]][rows],
      max_CI = data[[cols[4]]][rows]
    )
  })
}


# ============================================================#
# 5. Extract E. faecalis
# ============================================================#

# Rows 3:9 contain the E. faecalis data
efaecalis <- extract_species(
  data = data_raw,
  rows = 3:9, #adjust this when data has been added (row = year)
  species = "Enterococcus faecalis",
  animals = animals
)


# ============================================================#
# 6. Extract E. faecium
# ============================================================#

# Rows 15:21 contain the E. faecium data -- adjust when new year data has been added
efaecium <- extract_species(
  data = data_raw,
  rows = 15:21,
  species = "Enterococcus faecium",
  animals = animals
)

# CPE data

library(dplyr)
library(tidyr)

df_long <- df %>%
  pivot_longer(
    cols = matches("^Number of CPE\\+ clinical samples: type"),
    names_to = "type",
    values_to = "Number_CPE_samples"
  ) %>%
  mutate(
    type = sub(
      "^Number of CPE\\+ clinical samples: type ",
      "",
      type
    )
  ) %>%
  select(
    Year,
    Pathogen,
    Patient_days,
    Incidence = `Incidence density`,
    type
  )

# ============================================================#
# 7. Combine both species
# ============================================================#
### Combine species E. coli/E. faecalis ----
data_clean <- bind_rows(efaecalis, efaecium)
data_clean$Percent_resistant <- data_clean$MDR
data_clean$Indicator <- "MDR"
data_clean$float_number_res <- as.numeric(data_clean$Sample_size) * as.numeric(data_clean$Percent_resistant) / 100
data_clean$Number_resistants <- as.integer(round(as.numeric(data_clean$Sample_size) * as.numeric(data_clean$Percent_resistant) / 100), digits = 0)
names(data_clean)
names(df_ecoli_ind)
data_clean <- data_clean %>%
  #rename("Pathogen" = "Species")%>%
  dplyr::select(c("Year", "Sample_size", "Percent_resistance", "Number_resistants", "Pathogen", "Host", "Indicator"))
data_combined <- rbind(data_clean, df_ecoli_ind, data_mrsa)

write.csv2(data_combined, "Indicator-VET_data_2026_combined.csv")
write.csv2(data_clean, paste0(DATA_ROOT, "Data/2.AMR/Food_producing/Indicator-VET_data_2026-enterococcus.csv"))
write.csv2(df_ecoli_ind, paste0(DATA_ROOT, "Data/2.AMR/Food_producing/Indicator-VET_data_2026-Ecoli.csv"))
write.csv2(data_mrsa, paste0(DATA_ROOT, "Data/2.AMR/Food_producing/Indicator-VET_data_2026-MRSA.csv"))

## Human - Vet AMC data


