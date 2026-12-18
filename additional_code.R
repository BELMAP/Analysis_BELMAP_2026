
category_AMC_2023 <- Human_vet_AMC %>%
  filter(!grepl("Total",Measurement)) %>%
  filter(Year == 2023) %>%
  filter(Sector != "Human - Total") %>% 
  mutate(Species = if_else(grepl("Veterinary", Sector), "Veterinary", "Human"))


# category_AMC_2023b <- Human_vet_AMC %>%
#   filter(!grepl("Total",Measurement)) %>%
#   filter(Year == 2023) %>%
#   filter(Sector == "Human - Total"| Sector == "Food producing animal")

(category_graph1<-    category_AMC_2023 %>%
    mutate(volume = if_else(Species == "Veterinary", -Value, Value)) %>%
    ggplot() +
    geom_bar(aes(x = Measurement, y = volume, fill = Sector), stat = "identity",
             position = "stack")+  #, colour = Species
    #geom_vline(yintercept = 0, colour = "black")+
    scale_fill_manual(values = BELMAP_intersect_AMC_colourscheme)+
    scale_colour_manual(values = BELMAP_intersect_AMC_colourscheme, guide = 'none')+
    coord_flip()+
    scale_y_continuous(limits = c(-90,85),breaks = c(-80,-40,0,40,80),labels = c(80,40,0,40,80))+
    #   geom_text(aes(y = -78, x = -0.1, label = "80"), size = 3.5,  angle = 90, colour = "black", hjust = 1.5)+
    # geom_text(aes(y = -40, x = -0.1, label = "40"), size = 3.5,  angle = 90, colour = "black", hjust = 1.5)+
    # geom_text(aes(y = 0, x = -0.1, label = "0"), size = 3.5,  angle = 90, colour = "black", hjust = 1.5)+
    # geom_text(aes(y = 40, x = -0.1, label = "40"), size = 3.5,  angle = 90, colour = "black", hjust = 1.5)+
    # geom_text(aes(y = 80, x = -0.1, label = "80"), size = 3.5,  angle = 90, colour = "black", hjust = 1.5)+
    labs(x = "Antimicrobial group", y = "Consumption (mg/kg)")+
    #  moiras_graph_theme()+
    theme(#text = element_text(family = "Gill Sans MT"),
      panel.background = element_blank(), #transparent panel bg
      plot.background = element_blank(), #transparent plot bg
      panel.grid.major.y =  element_line(colour = "#ccc6c4"), #grey y major gridlines
      panel.grid.major.x =  element_blank(), #remove major gridlines
      panel.grid.minor = element_blank(), #remove minor gridlines
      # legend.background = element_rect(fill='#001f3f'), #transparent legend bg
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 10),
      #  legend.box.background = element_rect(fill='#001f3f'),
      axis.text = element_text(size = 10),
      #plot.background=element_blank(),#, , size = 10, family = "calibri"
      axis.title = element_text(size = 14),
      legend.position = "top",
      legend.direction = "horizontal")+
    guides(fill =guide_legend(nrow=2,byrow=TRUE)))


pop2023 <-  read.csv(gzfile("\\\\sciensano.be/FS/1220_BactDis_Scientist/Scientists/Moira/BELMAP 2024/Data/1.AMC/Combined_AMC/demo_pjan__custom_13007926_linear.csv.gz")) %>%
  dplyr::select(age,sex,TIME_PERIOD,OBS_VALUE)
write.csv(pop2023, "\\\\sciensano.be/FS/1220_BactDis_Scientist/Scientists/Moira/BELMAP 2024/Data/1.AMC/Combined_AMC/demo_pjan__custom_13007926_linear.csv.gz")


category_AMC_2023 <- Human_vet_AMC %>%
  filter(!grepl("Total",Measurement)) %>%
  filter(Year == 2023) %>%
  filter(Sector != "Human - Total") %>% 
  mutate(Species = if_else(grepl("Veterinary", Sector), "Veterinary", "Human"))

category_AMC_2023_tab <- category_AMC_2023 %>%
  select(Measurement, Value, Category) %>%
  pivot_wider(names_from = Category, values_from = Value)
