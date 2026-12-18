#---- 00_setup.R ---------------------------------------------------------------
# Shared libraries, constants, and theme for all BELMAP 2026 analysis scripts.
# Source this at the top of each chapter script: source("00_setup.R")
#-------------------------------------------------------------------------------

# Root path for all network data files.
# Update this once here if the drive mapping or year folder changes.

DATA_ROOT <- "//sciensano.be/fs/1160_HCInfRes_Employee/S-SPECIFIC/BELMAP/BELMAP2026/BELMAP2026_analysis/"

#1. Libraries ----
library(tidyverse)
library(patchwork)
library(jpeg)
library(scales)
library(extrafont)
library(extrafontdb)
library(magrittr)
library(AER)
library(MASS)
library(COMPoissonReg)
library(grid)
library(ggtext)
library(ggrepel)
library(showtext)

#2. Colour schemes ----

# General qualitative palette for AMC chapters (2-4): 9 colours, lighter ordering
BELMAP_colourscheme_AMC <- c("#a6cee3", "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99",
                              "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6")

# General qualitative palette for AMR chapters (5-8): 11 colours, bolder ordering
BELMAP_colourscheme_AMR <- c("#1f78b4", "#a6cee3", "#b2df8a", "#fb9a99", "#33a02c",
                              "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", "#6a3d9a", "#ffff99")

BELMAP_location_colourscheme <- c(
  "Belgium"      = "#fc8d59",
  "Neighbours"   = "#99d594",
  "Hospital Lab" = "#fc8d59",
  "Private lab"  = "#99d594",
  "Europe"       = "#3288bd"
)

# Antibiotic colour scheme for AMC chapters (2, 4): drug classes
BELMAP_AMC_drug_colourscheme <- c(
  "Glycopeptides"                          = "#33a02c",
  "3rd and 4th generation\ncephalosporins" = "#1a1a1a",
  "Fluoroquinolones"                       = "#fdbf6f",
  "Polymixins"                             = "#1a1a1a",
  "Piperacillin + INH"                     = "#1f78b4",
  "Linezolid"                              = "#ff7f00",
  "Carbapenems"                            = "#a6cee3"
)

# Antibiotic colour scheme for AMR chapters (5, 8): resistance indicators
BELMAP_AMR_antibiotic_colourscheme <- c(
  "Ampicillin"                    = "#1f78b4",
  "Methicillin"                   = "#1f78b4",
  "Penicillin"                    = "#1f78b4",
  "Carbapenem"                    = "#a6cee3",
  "Azole"                         = "#1f78b4",
  "Fluconazole"                   = "#1f78b4",
  "Colistin"                      = "#b2df8a",
  "3GC"                           = "#fb9a99",
  "Ceftriaxone"                   = "#fb9a99",
  "ESBL"                          = "#fb9a99",
  "vancomycin"                    = "#33a02c",
  "Vancomycin"                    = "#33a02c",
  "Anidulafungine"                = "#a6cee3",
  "Monoresistant isoniazid"       = "#1f78b4",
  "Rifampicin"                    = "#a6cee3",
  "Fidaxomicin"                   = "#e31a1c",
  "Ciprofloxacin"                 = "#fdbf6f",
  "Moxifloxacin"                  = "#fdbf6f",
  "Macrolide"                     = "#ff7f00",
  "Clarithomycin"                 = "#ff7f00",
  "Azithromycin"                  = "#ff7f00",
  "Macrolide and Fluoroquinolone" = "#1a1a1a",
  "AG, FQ and 3GC"               = "#1a1a1a",
  "MDR"                           = "#1a1a1a"
)

BELMAP_intersect_AMC_colourscheme <- c(
  "Veterinary"         = "#99d594",
  "Human - Hospital"   = "#9ecae1",
  "Human - Ambulatory" = "#4292c6",
  "Human"              = "#08519c",
  "Human - Total"      = "#08519c"
)

#3. Shared ggplot2 theme ----
# Canonical blank-background style matching AMR chapters (5-8) and CLAUDE.md.
# AMC chapters (2-4, 7) override this locally with filled backgrounds.
moiras_graph_theme <- function(..., base_size = 12) {
  theme(
    panel.background   = element_blank(),
    plot.background    = element_blank(),
    panel.grid.major.y = element_line(colour = "#ccc6c4"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.title       = element_text(size = 20),
    legend.text        = element_text(size = 20),
    text               = element_text(family = "Gill Sans MT"),
    axis.text          = element_text(size = 16),
    axis.title         = element_text(size = 20),
    axis.ticks.x       = element_blank(),
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 0.5),
    strip.background   = element_blank(),
    strip.text         = element_text(size = 20),
    legend.position    = "top",
    legend.direction   = "horizontal"
  )
}

#4. Font and icon setup ----
font_add("Gill Sans MT", "GIL_____.TTF")
font_add("fa-solid", "font_awesome_font_files/fontawesome-free-6.4.0-desktop/otfs/Font Awesome 6 Free-Solid-900.otf")
showtext_auto()

# Font Awesome trend icons rendered via ggtext::geom_richtext
upward_arrow   <- "<span style='font-family:fa-solid'>&#xf062;</span>"
downward_arrow <- "<span style='font-family:fa-solid'>&#xf063;</span>"
equals         <- "<span style='font-family:fa-solid'>&#xf52c;</span>"
oscillate      <- "<span style='font-family:fa-solid'>&#xf83e;</span>"


arrow_right <-  "<span style='font-family:fa-solid'>&#xf061;</span>"
arrow_trend_up <- "<span style='font-family:fa-solid'>&#xe098;</span>"
arrow_trend_down <- "<span style='font-family:fa-solid'>&#xe097;</span>"
