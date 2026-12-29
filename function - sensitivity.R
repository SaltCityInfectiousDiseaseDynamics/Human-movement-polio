# ----------------------------------
# Sensitivity calculation function
# ----------------------------------

sensitivity_function <- function(dataframe, 
                                 aggregation, 
                                 outcome, 
                                 outcome_column){
  
  
  dataframe$true_positive <- ifelse(dataframe[[outcome_column]] ==
                                      "True positive",
                                    1, 0)
  
  dataframe$false_positive <- ifelse(dataframe[[outcome_column]] ==
                                       "False positive",
                                     1, 0)
  
  dataframe$true_negative <- ifelse(dataframe[[outcome_column]] == 
                                      "True negative"
                                    , 1, 0)
  
  dataframe$false_negative <- ifelse(dataframe[[outcome_column]] == 
                                       "False negative" ,
                                     1, 0)
  
  # make a two by two table
  sens_df <- dataframe %>%
    summarize(true_positive = sum(true_positive, na.rm = TRUE),
              true_negative = sum(true_negative, na.rm = TRUE),
              false_positive = sum(false_positive, na.rm = TRUE),
              false_negative = sum(false_negative, na.rm = TRUE)
    )
  
  sensitivity <- (sens_df$true_positive /(sens_df$true_positive + sens_df$false_negative))
  value <- sensitivity
  SE <- sqrt((value * (1 - sensitivity)) / (sens_df$true_positive + sens_df$false_negative) )
  `95% LL` <- sensitivity - 1.96 * SE
  `95% UL` <- sensitivity + 1.96 * SE
  group <- "sensitivity"
  sens_row <- as.data.frame(cbind(group, value, SE, `95% LL`, `95% UL`))
  
  
  specificity <- (sens_df$true_negative / (sens_df$true_negative + sens_df$false_positive))
  value <- specificity
  SE <- sqrt( (specificity * (1 - specificity)) / (sens_df$true_negative + sens_df$false_positive) )
  `95% LL` <- specificity - 1.96 * SE
  `95% UL` <- specificity + 1.96 * SE
  group <- "specificity"
  spec_row <- as.data.frame(cbind(group, value, SE, `95% LL`, `95% UL`))
  
  ppv <- (sens_df$true_positive / (sens_df$true_positive + sens_df$false_positive))    
  value <- ppv
  SE <- sqrt( ppv * (1 - ppv) / (sens_df$true_positive + sens_df$false_positive) )
  `95% LL` <- ppv - 1.96 * SE
  `95% UL` <- ppv + 1.96 * SE
  group <- "ppv"
  ppv_row <- as.data.frame(cbind(group, value, SE, `95% LL`, `95% UL`))
  
  npv <- (sens_df$true_negative / (sens_df$true_negative + sens_df$false_negative))
  value <- npv
  SE <- sqrt( npv * (1 - npv) / (sens_df$false_negative + sens_df$true_negative) )
  `95% LL` <- npv - 1.96 * SE
  `95% UL` <- npv + 1.96 * SE
  group <- "npv"
  npv_row <- as.data.frame(cbind(group, value, SE, `95% LL`, `95% UL`))
  
  df <- bind_rows(sens_row, spec_row, ppv_row, npv_row) %>%
    mutate_at(c("value", "SE", "95% LL", "95% UL"), as.numeric) %>%
    mutate_if(is.numeric, ~round(., 2))
  
  aggregation <- aggregation
  outcome <- outcome
  
  # table
  row_number <- as.data.frame(cbind(aggregation, outcome, df))
  return(row_number)
}