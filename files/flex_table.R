####
####
#### SAVE TABLES WITH FLEXTABLE
####
####

# Author: Dustin T. Hill
# Date created: December 12, 2026
# Date updated: December 12, 2026

# Description of the script
# make an word docx table from an R dataframe

# --------------
# Packages
# --------------

library(flextable)
library(dplyr)

# ---------------------------------------------------
# function to change dataframe to a flex table object
# ---------------------------------------------------

table_as_flex_function <- function(dataframe,
                                   title){
  ft <- flextable(dataframe)
  ft <- theme_vanilla(ft)
  ft <- color(ft, part = "footer", color = "black")
  ft <- set_caption(ft, caption = title)
  ft <- ft %>%
    fontsize(size = 10, part = "all") %>%
    vline(part = "all") %>%
    padding(padding = 0, part = "all") %>%
    align(align = "center") %>%
    align(align = "center", part = "header")
  return(ft)
}

# function to wrap flextable for fitting to page when you save the table
fit_flextable_to_page <- function(ft, pgwidth = 6){
  
  ft_out <- ft %>% autofit()
  
  ft_out <- width(ft_out, width = 
                    dim(ft_out)$widths*pgwidth /(flextable_dim(ft_out)$widths))
  return(ft_out)
}


# save the table as a doc
if(FALSE){
  # example
  groups <- c("red", "blue", "green")
  numbers <- c(3,5,6)
  df <- as.data.frame(cbind(groups, numbers))
  ft <- table_as_flex_function(df,
                               title = "example table")
  ft
  
  # save
  save_as_docx(fit_flextable_to_page(ft), 
               path = "figures and tables/Table - descriptive statistics.docx")
  }
