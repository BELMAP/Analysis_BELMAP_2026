fit_pois_nb <- function(data, category) {
  

  
  # 1. Fit Poisson and Negative binomial base models--------------------------- 
  
  pois <- glm(
    Number_resistants ~ Year_simple + offset(log(Sample_size)),
    data = data,
    family = poisson(link = "log")
  )
  
  nb <- glm.nb(
    Number_resistants ~ Year_simple + offset(log(Sample_size)),
    data = data
  )

  # 2. Add Year_recent interaction if available -------------------------------
  
       
  # 2.a. Default values (returned if Year_recent is not available)
  pois2 <- NULL
  nb2 <- NULL
  pois_vs_pois2 <- NULL
  nb_vs_nb2 <- NULL  
  
  # 2.b. calculate interaction with year_recent
         # dataset spans >9 years: test for a post-2020 slope change
  if (!is.na(data$Year_recent[1])) {
    
    pois2 <- glm(
      Number_resistants ~ Year_simple * Year_recent +
        offset(log(Sample_size)),
      data = data,
      family = poisson(link = "log")
    )
    pois_vs_pois2 <- lrtest(pois, pois2)
    
    if (pois_vs_pois2$`Pr(>Chisq)`[2] < 0.05) {
      pois <- pois2
      #cat(category, "- Poisson: interaction kept (p =", round(pois_vs_pois2$`Pr(>Chisq)`[2],4), ")\n")
    }else {
      #cat(category, "- Poisson: interaction dropped (p =", round(pois_vs_pois2$`Pr(>Chisq)`[2],4), ")\n")
    }
    
    nb2 <- glm.nb(
      Number_resistants ~ Year_simple * Year_recent +
        offset(log(Sample_size)),
      data = data
    )
    
    nb_vs_nb2 <- lrtest(nb, nb2)
    
    if (nb_vs_nb2$`Pr(>Chisq)`[2] < 0.05) {
      nb <- nb2
      #cat(i, "- NB: interaction kept (p =", nb_vs_nb2$`Pr(>Chisq)`[2], ")\n")
    }else {
      #cat(i, "- NB: interaction dropped (p =", nb_vs_nb2$`Pr(>Chisq)`[2], ")\n")
    }
  }
  
  # 3. Return the poisson and nb models, and statistics-------------------------
  return(list(
    poisson = list(
    pois_selected = pois,
    pois_year_recent = pois2,
    pois_vs_pois2 = pois_vs_pois2
    ),
    
    nb = list(
      nb_selected = nb,
      nb_year_recent = nb2,
      nb_vs_nb2 = nb_vs_nb2
  )
  ))
}



select_pois_vs_nb <- function(poisson_model, nb_model, dataset, category) {
  
  # 1. Check for overdispersion (one of the conditions for Poisson)------------
  
  ## 1.a. Visualise overdispersion --------------------------------------------#
  
  plot(log(fitted(poisson_model)),
       log((dataset$Number_resistants-fitted(poisson_model))^2),
       xlab=expression(hat(mu)),ylab=expression((y-hat(mu))^2),
       pch=20,col="blue")
  abline(0,1) ## 'variance = mean' line
  
  overdispersion_plot<- recordPlot()
  
  
  ## 1.b Calculate dispersion parameter ---------------------------------------#
  
  dp = sum(residuals(poisson_model,type ="pearson")^2)/poisson_model$df.residual
  underdispersed <- dispersiontest(poisson_model,alternative = c("less") )
  overdispersed <- dispersiontest(poisson_model,alternative = c("greater"))
  
  # 2. Calculate parameters of NB and Poisson model----------------------------
  
  LL_pois <- logLik(poisson_model)[1]
  K_pois <- length(coef(poisson_model))
  
  LL_nb <- logLik(nb_model)[1]
  K_nb <- length(coef(nb_model)) + 1
  
  AIC_pois <- AICcCustom(LL_pois, K_pois, nobs = nrow(dataset))[1]
  AIC_nb <- AICcCustom(LL_nb, K_nb, nobs =  nrow(dataset))[1]
  
  pois_vs_nb <- lrtest(poisson_model, nb_model)
  p_pois_vs_nb <- pois_vs_nb$`Pr(>Chisq)`[2] 
  delta_AIC <- AIC_nb - AIC_pois
  
  # 3. Select model (based on AIC - check with lrtest)-------------------------
  
      # LRT p < 0.05: NB fits significantly better than Poisson — likely overdispersed data.
      # delta_AIC < -2: NB better fit
  
  if (p_pois_vs_nb < 0.05){
    cat(category, "NB test fits better then Poisson according to LRtest \n")
  }
  
  if (delta_AIC < -2 ) {
    selected_model <- nb_model
    cat(category, "NB selected | delta value: ", delta_AIC,"|P lrtest: ",p_pois_vs_nb, "\n")
    if(overdispersed$p.value > 0.05){
      print(paste("CHECK OUTPUTS - NB selected but no overdispersal for ", category))
    }
  } else if (delta_AIC > -2 ) {
    selected_model <- poisson_model
    cat(category, "Poisson selected with delta value: ", delta_AIC,"|P lrtest: ",p_pois_vs_nb, "\n")
    
    if(overdispersed$p.value < 0.05){
      print(paste("CHECK OUTPUTS - poisson selected but poss overdispersal for ",category))
    }
  } else {
    print(paste("ERROR no model selected for",category))
  }

    
  return(list (
    overdispersion_plot = overdispersion_plot,
    
    dp = dp,
    underdispersed = underdispersed,
    overdispersed = overdispersed,
    
    selected_model = selected_model,
    pois_vs_nb = pois_vs_nb,
    AIC_poisson = AIC_pois,
    AIC_NB = AIC_nb,
    delta_AIC = delta_AIC
    
  ))
  }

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


predict_glm <- function(selected_model, dataset, category) {
  
  #-----------------------------#
  # Summarize some model statistics: signif, icon, coef
  #-----------------------------#
  
  coef_table <- coef(summary(selected_model))
  n_coef <- nrow(coef_table)
  
  selected_model_p_value <- coef_table[,'Pr(>|z|)'][2]
  
  signif <- significance_stars(selected_model_p_value)
  model_icon <- select_icon(correlation = coef_table[,'Estimate'][2],
                            pvalue = selected_model_p_value, 
                            values = dataset_analysis$Percent_resistant)
                            # values have the percent resistant in it
  #-----------------------------#
  # Prepare prediction dataset
  #-----------------------------#
  
  min_year <- dataset$min_year[1]
  max_year <- dataset$max_year[1]
  length_years <- max_year - min_year
  
  ndata <- tibble(
    Year = seq(min_year, max_year, by = 1),
    Year_simple = seq(0, length_years, by = 1),
    Sample_size = rep(200, length_years + 1)
  ) %>%
    mutate(
      Year_recent = case_when(
        length_years > 9 & Year > 2020 ~ "Y",
        length_years > 9 & Year < 2021 ~ "N",
        TRUE ~ NA_character_
      )
    )

  #-----------------------------#
  # Determine Year_recent trend
  #-----------------------------# 
  year_recent <- "Non"
  
  if (n_coef == 3) {
    
    year_recent <- ifelse(
      coef_table[3, "Estimate"] > 0,
      "Up",
      "Down"
    )
    
  } else if (n_coef == 4) {
    
    year_recent <- ifelse(
      coef_table[4, "Estimate"] > 0,
      "Up",
      "Down"
    )
    
  } else if (n_coef != 2) {
    
    warning("Unexpected number of coefficients.")
    
  }
  #-----------------------------#
  # Generate predictions----
  #-----------------------------#
  
  pred <- predict(selected_model, newdata = ndata, se.fit = TRUE)
  
  ilink <- family(selected_model)$linkin  
  
  #----------------------------------#
  # Create prediction dataframe----
  #---------------------------------#
  
  predict_data <- ndata %>%
    mutate(
      fit = ilink(pred$fit),

      Percent_resistant_predict = fit / Sample_size * 100,
      CI_upper = ilink(pred$fit + 1.96 * pred$se.fit) / Sample_size * 100,
      CI_lower = ilink(pred$fit - 1.96 * pred$se.fit) / Sample_size * 100,
      
      p.value = coef_table[2, "Pr(>|z|)"],
      icon = model_icon,
      signif_level_raw = signif,
      recent_years_sign = year_recent,
      category = category
    )
  
  return(predict_data)
  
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

write_glm_report_humans <- function(dataset, category,
                             fit_models_lst,
                             select_model_lst, 
                            # pois_ZI, NB_ZI,
                             output_directory) {
  
  report <- c(
    "====================================================",
    paste("Analysis for AMR humans for:", category),
    "===================================================="
  )
  
  ## Interaction models
  if (!is.na(dataset$Year_recent[1])) {
    
    report <- c(
      report,
      "Check if last 5 years significant in Poisson",
      capture.output(summary(fit_models_lst$poisson$pois_year_recent)),
      capture.output(fit_models_lst$poisson$lrtest),
      "",
      
      "Check if last 5 years significant in Negative Binomial",
      capture.output(summary(fit_models_lst$nb$nb_year_recent)),
      capture.output(fit_models_lst$nb$nb_year_recent),
      ""
    )
  }
  
  ## Selected model
  report <- c(
    report,
    "SELECTED MODEL----------------------------",
    capture.output(print(select_model_lst$selected_model)),
    "",
    
    "MODEL SUMMARY----------------------------",
    capture.output(summary(select_model_lst$selected_model)),
    "",
    
    "TESTS FOR DISPERSION--------------------",
    paste("Dispersion parameter =", select_model_lst$dp,
          "(>1 indicates overdispersion)"),"",
          "Overdispersion test:",
           capture.output(print(select_model_lst$overdispersed)),
    "",
    
    "Underdispersion test:",
    capture.output(print(select_model_lst$underdispersed)),
    "",
    
    "MODEL COMPARISON: POISSON VS NEGATIVE BINOMIAL--------------------",
    "Likelihood ratio test:",
    capture.output(print(select_model_lst$pois_vs_nb)),
    "",
    
    paste("AIC Poisson:", select_model_lst$AIC_poisson),
    paste("AIC NB:", select_model_lst$AIC_NB),
    paste("Delta AIC:", select_model_lst$delta_AIC),
    "",
    
    "POISSON MODEL--------------------",
    capture.output(summary(fit_models_lst$poisson$pois_selected)),
    "",
    
    "NEGATIVE BINOMIAL MODEL--------------------",
    capture.output(summary(fit_models_lst$nb$nb_selected)), ""#,
    
  #   "ZERO INFLATION CHECK--------------------","",
  #   "Poisson ZI test = ", capture.output(print(pois_ZI)), "",
  #   "NB ZI test = ",capture.output(print(NB_ZI)),"",""
  )
  
  writeLines(
    report,
    file.path(output_directory)
  )
  
  return(invisible(report))
}
write_glm_report_vet_path <- function(dataset, category,
                                    fit_models_lst,
                                    select_model_lst, 
                                 #   pois_ZI, NB_ZI,
                                    output_directory) {
  
  report <- c(
    "====================================================",
    paste("Analysis for AMR Veterinary pathogens for:", category),
    "===================================================="
  )
  
  ## Interaction models
  if (!is.na(dataset$Year_recent[1])) {
    
    report <- c(
      report,
      "Check if last 5 years significant in Poisson",
      capture.output(summary(fit_models_lst$poisson$pois_year_recent)),
      capture.output(fit_models_lst$poisson$lrtest),
      "",
      
      "Check if last 5 years significant in Negative Binomial",
      capture.output(summary(fit_models_lst$nb$nb_year_recent)),
      capture.output(fit_models_lst$nb$nb_year_recent),
      ""
    )
  }
  
  ## Selected model
  report <- c(
    report,
    "SELECTED MODEL----------------------------",
    capture.output(print(select_model_lst$selected_model)),
    "",
    
    "MODEL SUMMARY----------------------------",
    capture.output(summary(select_model_lst$selected_model)),
    "",
    
    "TESTS FOR DISPERSION--------------------",
    paste("Dispersion parameter =", select_model_lst$dp,
          "(>1 indicates overdispersion)"),"",
    "Overdispersion test:",
    capture.output(print(select_model_lst$overdispersed)),
    "",
    
    "Underdispersion test:",
    capture.output(print(select_model_lst$underdispersed)),
    "",
    
    "MODEL COMPARISON: POISSON VS NEGATIVE BINOMIAL--------------------",
    "Likelihood ratio test:",
    capture.output(print(select_model_lst$pois_vs_nb)),
    "",
    
    paste("AIC Poisson:", select_model_lst$AIC_poisson),
    paste("AIC NB:", select_model_lst$AIC_NB),
    paste("Delta AIC:", select_model_lst$delta_AIC),
    "",
    
    "POISSON MODEL--------------------",
    capture.output(summary(fit_models_lst$poisson$pois_selected)),
    "",
    
    "NEGATIVE BINOMIAL MODEL--------------------",
    capture.output(summary(fit_models_lst$nb$nb_selected)), ""#,
    
    # "ZERO INFLATION CHECK--------------------","",
    # "Poisson ZI test = ", capture.output(print(pois_ZI)), "",
    # "NB ZI test = ",capture.output(print(NB_ZI)),"",""
  )
  
  writeLines(
    report,
    file.path(output_directory)
  )
  
  return(invisible(report))
}

