####
####
#### HUMAN MOVEMENT AND POLIO OUTBREAK - PREDICTIVE MODELS FIGURES
####
####

# Author: Dustin T. Hill
# Date created: December 12, 2026
# Date updated: December 29, 2026

# Description: This script predicts the next week's positive using the prior
# week's data. Models are refit each week on an expanding window (all weeks
# before the test week) and predict the test week.

# ------------------
# Packages
# ------------------

library(sf)
library(tidyr)
library(dplyr)
library(lubridate)
library(tidygraph)
library(ggraph)
library(igraph)
library(ggpubr)
library(tigris)
library(purrr)
library(patchwork)
library(glue)
library(scales)
library(rsq)
library(AICcmodavg)
library(MetBrewer)
library(ggplot2)
library(lme4)
library(foreach)
library(doParallel)
library(flextable)
library(tibble)
library(performance)
library(openxlsx)
library(MuMIn)      # marginal / conditional R2 (also loaded on the workers)

# ===========================
# Functions, palettes, themes
# ===========================

source("files/flex_table.R")
source("files/palettes.R")
source("files/theme.R")
source("function - sensitivity.R")

# =============================
# Turn off spherical geometry
# =============================
sf::sf_use_s2(FALSE)

# ======================
# combine data files
# ======================

# Load the all prediction results from the glmers
all <- read.csv("../data/predictions_model_fit_all_glmer_models_all.csv")

# Created prediction column
all$prediction <- ifelse(
  all$predicted_prob >0.5, 1, 0
)

# lag predictions from glmers
all_lag <- read.csv("../data/predictions_lag_analysis_all.csv")

# Created prediction column
all_lag$prediction <- ifelse(
  all_lag$predicted_prob >0.5, 1, 0
)


# top 10 connections
top10 <- read.csv(
  "../data/manual_model_predictions.csv"
)

top10_all <- top10 %>%
  filter(dataset == "All")

# create prediction column
top10_all$prediction <- top10_all$value

# community predictions
comm_models <- read.csv(
  "../data/manual_communities_predictions.csv"
)

comm_models_all <- comm_models %>%
  filter(dataset == "All") %>%
  rename(model = method)

# bridging model
bridging_models <- read.csv(
  "../data/manual_bridging_predictions.csv"
)

bridging_models_all <- bridging_models %>%
  filter(dataset == "All") %>%
  rename(model = method)

# combine
predictions <- bind_rows(all, top10_all, comm_models_all, bridging_models_all)

# Filter to start at same week as the glm model
predictions <- predictions %>%
  filter(week >= "2022-07-01") %>%
  filter(week <= "2023-03-30")
table(predictions$model)

# Using sewershed centroids because some wwtp coordinates overlap
ny_sewersheds <- st_read(
  paste0("C:\\Users\\dthill\\OneDrive - Syracuse University\\", 
         "Group-NY State Wastewater Surveillance Network - Documents\\", 
         "Modeling and Data\\Spatial data\\New York State Sewersheds\\", 
         "New York State Sewersheds.shp")) %>%
  janitor::clean_names()

# Polio ww data
polio <- read.csv(paste0("../data/",
                         "polio-data-weekly-summarized.csv"),
                  stringsAsFactors = FALSE) %>%
  filter(week <= "2023-06-01") %>%
  mutate(result_10 = ifelse(weekly_positives >0,
                            1,0)) %>%
  mutate(week = ymd(week)) %>%
  mutate(week = floor_date(week, unit = "weeks",
                           week_start = 7))

# Remove three sampling sites with missing movement data and not many sampling
# weeks
missing_nodes <- c ("36041NY0026484HCWWA",
                    "36045NY0030686JCWWL",
                    "36103NY0020168SCWW3")

polio <- polio %>%
  filter(!sw_id %in% missing_nodes)

# Stop data after March 30, 2023
polio <- polio %>%
  filter(week <= "2023-03-30")

# =======================================
# Main panel figure for model results
# =======================================

# Uses data from the best model

# ---------------------------------------------------------
# Panel A - map of monthly positives and true pos results
# ---------------------------------------------------------

# Map overall results
overall_summary_time <- predictions %>%
  filter(model == "m2_community") %>%
  group_by(sw_id, month = floor_date(ymd(week), unit = "month")) %>%
  summarize(
    true_pos = sum(result_10),
    pred_pos = sum(prediction)
  ) %>%
  ungroup() %>%
  mutate(
    outcome_sens = case_when(
      true_pos >0 & pred_pos > 0 ~ "True positive",
      true_pos >0 & pred_pos  == 0 ~ "False negative",
      true_pos == 0 & pred_pos > 0 ~ "False positive",
      true_pos == 0 & pred_pos == 0 ~ "True negative"
    )
  )

dat_sf <- ny_sewersheds %>%
  filter(sw_id %in% predictions$sw_id) %>%
  st_centroid() 

dat_sf_time<- dat_sf %>%
  full_join(overall_summary_time,  by = c("sw_id"))%>%
  mutate(
    # Format date as "Month Year", e.g., "January 2023"
    month_year = format(month, "%B %Y"),
    # Convert to a factor ordered by the actual date to prevent alphabetical sorting
    month_year_factor = factor(month_year, levels = unique(format(sort(month), "%B %Y")))
  ) %>%
  select(sw_id, outcome_sens, month_year_factor) %>%
  distinct()

# NYS county boundaries
ny_counties <- counties(cb = TRUE, year = 2024,
                        state = "NY")


# metropolitan NY counties (where the outbreak happened)
metro_counties <- c("Bronx", "New York", "Queens", "Kings", "Richmond", 
                    "Westchester", "Nassau", "Suffolk", "Orange", "Rockland", 
                    "Sullivan", "Ulster", "Putnam")

metro_sewer_pts <- ny_sewersheds %>%
  filter(county %in% metro_counties) %>%
  filter(sw_id %in% polio$sw_id) 

# map
outcome_levels <- c("True positive", "False positive", "False negative", "True negative")

p_A <- 
  ggplot()+
  geom_sf(data = ny_counties %>%
            filter(NAME %in% metro_counties), color = "grey40", fill = "white")+
  geom_sf(data = dat_sf_time %>%
            filter(!is.na(outcome_sens))%>%
            filter(sw_id %in% metro_sewer_pts$sw_id) %>%
            mutate(outcome_sens = factor(outcome_sens, levels = outcome_levels)),
          aes(color = outcome_sens,
              shape = outcome_sens,
              size  = outcome_sens),
          alpha = 0.7,
          stroke = 0.5)+   # line thickness for the open circles
  geom_sf(data = dat_sf_time %>%
            filter(!is.na(outcome_sens))%>%
            filter(sw_id %in% metro_sewer_pts$sw_id) %>%
            mutate(outcome_sens = factor(outcome_sens, levels = outcome_levels)) %>%
            filter(outcome_sens != "True negative"),
          aes(color = outcome_sens,
              shape = outcome_sens,
              size  = outcome_sens),
          alpha = 0.7,
          stroke = 0.5)+   # line thickness for the open circles
  theme_void()+
  scale_color_manual(
    values = c("False negative" = "firebrick",
               "False positive" = brand_cols[["syracuse_university_orange"]],
               "True positive"  = brand_cols[["primary_blue"]],
               "True negative"  = "grey40"),   # must be a real color for the open circle to draw
    name = ""
  )+
  scale_shape_manual(
    values = c("False negative" = 16,
               "False positive" = 16,
               "True positive"  = 16,
               "True negative"  = 1),          # 1 = open circle
    name = ""
  )+
  scale_size_manual(
    values = c("False negative" = 1.6,
               "False positive" = 1.6,
               "True positive"  = 1.6,
               "True negative"  = 0.65),        # smaller than the other points
    name = ""
  )+
  facet_wrap(~month_year_factor, nrow = 3)+
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.3, "cm"),
        strip.text = element_text(size = 8),
        legend.spacing.y = unit(0, "pt"),
        plot.title.position = "plot",
        plot.title = element_text(hjust = 0, size = 9, margin = margin(l = 12))  # leaves room for the tag
        
  )+
  labs(title = "Predictions from the community influence\nmodel")+
  guides(color = guide_legend(nrow = 2, byrow = TRUE),   # two-row legend; all three
         shape = guide_legend(nrow = 2, byrow = TRUE),   # guides must match so they
         size  = guide_legend(nrow = 2, byrow = TRUE))  # stay merged into one

p_A

# ---------------------------------------------------------
# Panel B - bar plot with predictions
# ---------------------------------------------------------

# Weekly counts: expected positives (sum of probabilities) vs observed positives
weekly_summary <- predictions%>%
  filter(model == "m2_community") %>%
  group_by(week, model) %>%
  summarise(
    observed_count  = sum(result_10, na.rm = TRUE),
    predicted_count = sum(prediction, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(week = ymd(week))

# add the previous positives to the bar chart
polio_add_weeks <- polio %>%
  group_by(week) %>%
  summarize(
    observed_count = sum(weekly_positives, na.rm =  TRUE)
  )  %>%
  ungroup() %>%
  filter(week < min(weekly_summary$week))

weekly_summary <- bind_rows(
  weekly_summary,
  polio_add_weeks
)

# Bar chart: observed as bars, predicted as a line on top
p_B <- 
  ggplot(weekly_summary, aes(x = ymd(week))) +
  geom_col(aes(y = observed_count, fill = "Observed"), alpha = 0.6) +
  geom_point(aes(y = predicted_count, color = "Predicted"), size = 1) +
  geom_line(aes(y = predicted_count, color = "Predicted"), linewidth = 0.6) +
  scale_fill_manual(name = NULL, values = c("Observed" = 
                                              brand_cols[["syracuse_university_orange"]])) +
  scale_color_manual(name = NULL, values = c("Predicted" = 
                                               brand_cols[["primary_blue"]])) +
  labs(x = "Week", y = "Number of positives",
       title = "One-week-ahead predictions vs observed positives") +
  theme_bw() +
  theme(
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.3, "cm"),
    legend.position = "inside",
    legend.position.inside = c(0.99, 0.98),   # top-right corner of the panel
    legend.justification = c(1, 1),           # anchor the legend's top-right corner there
    legend.direction = "horizontal",
    legend.box = "horizontal",                # put the fill and color legends side by side
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.spacing.x = unit(4, "pt"),
    legend.background = element_rect(fill = NA, colour = NA),
    plot.title.position = "plot",
    plot.title = element_text(hjust = 0, size = 9, margin = margin(l = 12))  # leaves room for the tag
  ) +
  guides(fill   = guide_legend(nrow = 1),
         colour = guide_legend(nrow = 1))
p_B

# ---------------------------------------------------------
# Panel C - NYC compared to the rest of the state for accuracy
# ------- Break this panel out by week maybe? ------
# ---------------------------------------------------------

nyc <- c("Kings", "Queens", "Bronx", "Richmond", "New York")
# nyc positives
nyc_sewers <- ny_sewersheds %>%
  filter(method == "Influent") %>%
  filter(county %in% nyc)

predictions_nyc <- predictions %>%
  filter(model == "m2_community") %>%
  filter(sw_id %in% nyc_sewers$sw_id)

predictions_nyc <- predictions_nyc %>%
  mutate(
    outcome_sens = case_when(
      result_10 == 1 & prediction > 0.5 ~ "True positive",
      result_10 == 1 & prediction < 0.5 ~ "False negative",
      result_10 == 0 & prediction > 0.5 ~ "False positive",
      result_10 == 0 & prediction < 0.5 ~ "True negative"
    )
  )

# sensitivity
sens_nyc <- sensitivity_function(dataframe = predictions_nyc,
                                 aggregation = "sewershed",
                                 outcome = "polio positive",
                                 outcome_column = "outcome_sens") %>%
  mutate(location = "NYC")

# rest of state
predictions_rest <- predictions %>%
  filter(model == "m2_community") %>%
  filter(!sw_id %in% nyc_sewers$sw_id)

predictions_rest <- predictions_rest %>%
  mutate(
    outcome_sens = case_when(
      result_10 == 1 & prediction > 0.5 ~ "True positive",
      result_10 == 1 & prediction < 0.5 ~ "False negative",
      result_10 == 0 & prediction > 0.5 ~ "False positive",
      result_10 == 0 & prediction < 0.5 ~ "True negative"
    )
  )

# sensitivity
rest <- sensitivity_function(dataframe = predictions_rest,
                             aggregation = "sewershed",
                             outcome = "polio positive",
                             outcome_column = "outcome_sens") %>%
  mutate(location = "Outside NYC")

# combine the two sets of sensitivity values
sens_df <- bind_rows(sens_nyc, rest)%>%
  mutate(
    group_factor = factor(
      group,
      levels = c("sensitivity",
                 "specificity",
                 "ppv",
                 "npv"),
      labels = c("Sensitivity",
                 "Specificity",
                 "PPV",
                 "NPV")
    )
  )

p_C <- 
  ggplot()+
  geom_pointrange(
    data = sens_df,
    aes(x = location,
        y = value*100,
        ymin = `95% LL`*100,
        ymax = `95% UL`*100,
        color = location),
    linewidth = 0.4,
    size = 0.2
  )+
  facet_wrap(~group_factor, nrow = 1)+
  theme_dth_1+
  theme(axis.text.x = element_blank(),
        legend.position = "bottom",
        axis.title.x = element_blank(),
        strip.text = element_text(size = 7),
        axis.text = element_text(size = 7),
        axis.title = element_text(size = 8),
        legend.text = element_text(size = 8),
        legend.title = element_blank(),
        legend.spacing.y = unit(0, "pt"),
        plot.title.position = "plot",
        plot.title = element_text(hjust = 0, size = 9, margin = margin(l = 12))  # leaves room for the tag
  )+
  labs(y = "Value (%)",
       title = "NYC v. rest of state")+
  guides(color = guide_legend(ncol = 3, byrow = TRUE))+
  scale_color_manual(values = c("#72bcd5",
                                "#ef8a47"))

p_C


# ---------------------------------------------------------
# Panel D - optional lag analysis sens and spec plot maybe
# ---------------------------------------------------------

# community_m2 lag values
lag_m2 <- all_lag %>%
  filter(model == "community_cumulative_2wk"|
           model == "community_cumulative_3wk"|
           model == "community_cumulative_4wk"|
           model == "community_single_1wk" |
           model == "community_single_2wk" |
           model == "community_single_3wk"|
           model == "community_single_4wk")

# add to the main m2 model
lag_m2 <- predictions %>%
  filter(model == "m2_community") %>%
  mutate(model = "community_cumulative_1wk") %>%
  mutate(lag_type = "cumulative",
         lag_weeks = 1) %>%
  bind_rows(lag_m2)


lag_m2 <- lag_m2 %>%
  mutate(
    outcome_sens = case_when(
      result_10 == 1 & prediction > 0.5 ~ "True positive",
      result_10 == 1 & prediction < 0.5 ~ "False negative",
      result_10 == 0 & prediction > 0.5 ~ "False positive",
      result_10 == 0 & prediction < 0.5 ~ "True negative"
    )
  )

# group by model and calculate sensitivity
# do this in a loop
models <- unique(lag_m2$model)

# empty list
sens_list <- list()

for(i in models){
  
  # compute sensitivity
  sensitivity <- sensitivity_function(
    dataframe = lag_m2 %>%
      filter(model == i),
    aggregation = "sewershed",
    outcome = "polio positive",
    outcome_column = "outcome_sens"
  ) %>%
    mutate(
      model = i
    )
  
  # store in the list
  sens_list[[i]] <- sensitivity
}

# bind rows in the list
sens_lag_models <- do.call(rbind, sens_list)

# plot by lag

# rename the models and factor them
sens_lag_models <- sens_lag_models %>%
  mutate(
    lag = factor(
      model,
      levels = c("community_cumulative_1wk",
                 "community_cumulative_2wk",
                 "community_cumulative_3wk",
                 "community_cumulative_4wk",
                 "community_single_1wk",
                 "community_single_2wk",
                 "community_single_3wk",
                 "community_single_4wk"),
      labels = c("1", "2", "3", "4",
                 "1", "2", "3", "4")
    )
  )%>%
  mutate(
    group_factor = factor(
      group,
      levels = c("sensitivity",
                 "specificity",
                 "ppv",
                 "npv"),
      labels = c("Sensitivity",
                 "Specificity",
                 "PPV",
                 "NPV")
    )
  ) %>%
  mutate(type = case_when(
    model == "community_cumulative_1wk" ~ "Cumulative",
    model == "community_cumulative_2wk" ~ "Cumulative",
    model == "community_cumulative_3wk" ~ "Cumulative",
    model == "community_cumulative_4wk" ~ "Cumulative",
    model == "community_single_1wk" ~ "Single",
    model == "community_single_2wk" ~ "Single",
    model == "community_single_3wk" ~ "Single",
    model == "community_single_4wk" ~ "Single",
    
    
  ))

# plot

p_D <- 
  ggplot()+
  geom_pointrange(
    data = sens_lag_models,
    aes(x = lag,
        y = value*100,
        ymin = `95% LL`*100,
        ymax = `95% UL`*100,
        color = type),
    linewidth = 0.4,
    size = 0.2,
    position = position_dodge(width = 0.5)
  )+
  facet_wrap(~group_factor, nrow = 1)+
  theme_dth_1+
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 7),
    axis.text = element_text(size = 7),
    axis.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    legend.title = element_blank(),
    legend.spacing.y = unit(0, "pt"),
    plot.title.position = "plot",
    plot.title = element_text(hjust = 0, size = 9, margin = margin(l = 12))  # leaves room for the tag
  )+
  labs(y = "Value (%)",
       x = "Number of weeks lagged",
       title = "Change in accuracy when community\noutbreak influence is lagged")+
  guides(color = guide_legend(ncol = 3, byrow = TRUE))+
  scale_color_manual(values = c("#72bcd5",
                                "#ef8a47"))

p_D

# =========================================================
# Combine panels A-D into one figure and save as TIFF
# =========================================================
# install.packages("patchwork") if needed
library(patchwork)

# # Landscape layout, 8 in wide x 6.5 in tall:
# #   column 1: A (map)
# #   column 2: B on top, C and D side by side below
# figure5 <- (p_A | (p_B / (p_C | p_D) + plot_layout(heights = c(1, 1.5)))) +
#   plot_layout(widths = c(3, 5)) +
#   plot_annotation(tag_levels = "A") &
#   theme(plot.tag = element_text(face = "bold", size = 12))
# 
# figure5

# in the patchwork call
figure5 <- (p_A | (p_B / (p_C | p_D) + plot_layout(heights = c(1, 1.5)))) +
  plot_layout(widths = c(3, 5)) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(face = "bold", size = 12),
    plot.tag.location = "plot",       # place tags inside each plot area, not in a margin column
    plot.tag.position = c(0, 1)       # top-left corner; try c(0.01, 0.99) to nudge
  )
figure5

ggsave(
  filename = "figures and tables/Figure 5 - prediction_model_results.tiff",
  plot = figure5,
  device = "tiff",
  width = 8,
  height = 4,
  units = "in",
  dpi = 300,
  compression = "lzw",
  bg = "white"
)


# =======================================
# Table - all models sens, spec, n, etc
# =======================================

# See if brier score/auc/log loss fits, or put in supp

# scores for best model -> add to sens/spec table
# also have the scores as well with brier, auc, etc.
score_all <- read.csv("../data/score_all.csv")

# manual model scores
score_manual <- read.csv("../data/manual_model_scores.csv") %>%
  rename(model = method)%>%
  filter(dataset == "All")

# combine scores to add to sens table
score_all_models <- bind_rows(score_all, score_manual) %>%
  select(-dataset)

score_lag <- read.csv("../data/score_lag_analysis_all.csv")

# ----------------------------------------------------------------------------
# Table with sens and spec for each one
# ----------------------------------------------------------------------------

# sensitivity by group
source("function - sensitivity.R")

# create outcome column
predictions_compare <- predictions %>%
  mutate(
    outcome_sens = case_when(
      result_10 == 1 & prediction > 0.5 ~ "True positive",
      result_10 == 1 & prediction < 0.5 ~ "False negative",
      result_10 == 0 & prediction > 0.5 ~ "False positive",
      result_10 == 0 & prediction < 0.5 ~ "True negative"
    )
  )

# Calculate sensitivity
sensitivity <- sensitivity_function(
  dataframe = predictions_compare %>%
    filter(model == "Community model (infomap)"),
  aggregation = "sewershed",
  outcome = "polio positive",
  outcome_column = "outcome_sens"
) %>%
  mutate(
    model = "Community model (infomap)"
  )

# do this in a loop
models <- unique(predictions_compare$model)

# empty list
sens_list <- list()

for(i in models){
  
  # compute sensitivity
  sensitivity <- sensitivity_function(
    dataframe = predictions_compare %>%
      filter(model == i),
    aggregation = "sewershed",
    outcome = "polio positive",
    outcome_column = "outcome_sens"
  ) %>%
    mutate(
      model = i
    )
  
  # store in the list
  sens_list[[i]] <- sensitivity
}

# bind rows in the list
sens_all_models <- do.call(rbind, sens_list)

# rename the models and factor them
sens_all_models <- sens_all_models %>%
  mutate(
    model_name = factor(
      model,
      levels = c("m1_lag_only",
                 "m2_community",
                 "m3_outbreak",
                 "m4_network",                         
                 "m5_full",
                 "m6_no_lag",                          
                 "community_infomap",
                 "community_label_propagation",
                 "prediction_top10",
                 "prediction_top5",
                 "outbreak_bridging_binary"),
      labels = c("Null model (time lag only)",
                 "Community influence model",
                 "Node influence model",
                 "Social network model",
                 "Full model with time lag",
                 "Full model without time lag",
                 "Community infomap sequential model",
                 "Community label propagation sequential model",
                 "Top 10 model",
                 "Top 5 model",
                 "Outbreak bridging model")
    )
  )%>%
  mutate(
    group_factor = factor(
      group,
      levels = c("sensitivity",
                 "specificity",
                 "ppv",
                 "npv"),
      labels = c("Sensitivity",
                 "Specificity",
                 "PPV",
                 "NPV")
    )
  )

# --- sanity checks: n per model and true positives per model ---
predictions_compare %>%
  group_by(model) %>%
  summarize(n = n(),
            true_pos = sum(result_10 == 1, na.rm = TRUE))
# every model should show n = 5187 and true_pos = 55

n_obs <- n_distinct(predictions_compare$model) # placeholder, replaced below
n_obs <- predictions_compare %>% filter(model == first(model)) %>% nrow()

# --- format each cell as "est%\n(LL%, UL%)" ---
fmt_pct <- function(x) sprintf("%.1f%%", 100 * x)

table3_long <- sens_all_models %>%
  mutate(
    ll   = pmax(`95% LL`, 0),   # keep Wald limits inside 0-1
    ul   = pmin(`95% UL`, 1),
    cell = paste0(fmt_pct(value), "\n(", fmt_pct(ll), ", ", fmt_pct(ul), ")")
  )

table3_df <- table3_long %>%
  select(model_name, group_factor, cell) %>%
  pivot_wider(names_from = group_factor, values_from = cell) %>%
  rename(Model = model_name)

# --- format the metrics (adjust digits as needed) ---
metrics_df <- score_all_models %>%
  transmute(
    model,
    AUC           = sprintf("%.2f", auc),
    `Log loss`    = sprintf("%.3f", logloss),
    `Brier score` = sprintf("%.3f", brier)
  )

# --- join onto the table (replaces the earlier table3_df step) ---
table3_df <- table3_long %>%
  select(model, group_factor, cell) %>%
  pivot_wider(names_from = group_factor, values_from = cell) %>%
  left_join(metrics_df, by = "model") %>%
  rename(Model = model)

# n per model, taken from the same dataframe
n_obs <- unique(score_all_models$n_pred)   # should be a single value
stopifnot(length(n_obs) == 1)

table3_ft <- flextable(table3_df) %>%
  set_caption(paste0(
    "Model performance for detecting all polio positives. ",
    "Sensitivity, specificity, PPV and NPV are estimate (95% CI). ",
    "n = ", format(n_obs, big.mark = ","), " observations per model."
  )) %>%
  align(align = "center", part = "all") %>%
  bold(part = "header") %>%
  border_outer(part = "all") %>%
  border_inner_h(part = "all") %>%
  border_inner_v(part = "all") %>%
  fontsize(size = 8, part = "all") %>%   # smaller font, since there are 3 more columns
  font(fontname = "Arial", part = "all") %>%
  autofit()

table3_ft

save_as_docx(fit_flextable_to_page(table3_ft),
             path = "figures and tables/Table 3 - sensitivity all models.docx")


# ==============================================================================
# Supplemental figure 
# sens and spec line plot comparing all to metro/min10 for all models
# ==============================================================================


# create dataframe with min10, all, and metro for all 11 models
# ======================
# combine data files
# ======================

# Load the all prediction results from the glmers
all <- read.csv("../data/predictions_model_fit_all_glmer_models_all.csv")%>%
  mutate(dataset = "All")

metro <- read.csv("../data/predictions_model_fit_all_glmer_models_metro.csv")%>%
  mutate(dataset = "Metro")

min10 <- read.csv("../data/predictions_model_fit_all_glmer_models_min10.csv")%>%
  mutate(dataset = "Min10")

# combine
glmer_models <- bind_rows(all, metro, min10)

# Created prediction column
glmer_models$prediction <- ifelse(
  glmer_models$predicted_prob >0.5, 1, 0
) 

# top 10 connections
top10 <- read.csv(
  "../data/manual_model_predictions.csv"
)

# create prediction column
top10$prediction <- top10$value

# community predictions
comm_models <- read.csv(
  "../data/manual_communities_predictions.csv"
)

comm_models <- comm_models %>%
  rename(model = method)

# bridging model
bridging_models <- read.csv(
  "../data/manual_bridging_predictions.csv"
)

bridging_models<- bridging_models %>%
  rename(model = method)

# combine
predictions <- bind_rows(glmer_models, top10, comm_models, bridging_models)

# Filter to start at same week as the glm model
predictions <- predictions %>%
  filter(week >= "2022-07-01") %>%
  filter(week <= "2023-03-30")
table(predictions$model)
table(predictions$dataset)

# ----------------------------------------------------------------------------
# Sensitivity by model AND dataset (nested loop)
# ----------------------------------------------------------------------------

# make dataset labels consistent / ordered, and create outcome column
predictions_compare <- predictions %>%
  mutate(
    dataset = factor(dataset,
                     levels = c("All", "Metro", "Min10"),
                     labels = c("All", "Metro", "Min 10")),
    outcome_sens = case_when(
      result_10 == 1 & prediction > 0.5 ~ "True positive",
      result_10 == 1 & prediction < 0.5 ~ "False negative",
      result_10 == 0 & prediction > 0.5 ~ "False positive",
      result_10 == 0 & prediction < 0.5 ~ "True negative"
    )
  )

datasets <- levels(predictions_compare$dataset)

# empty list
sens_list <- list()

for (d in datasets) {
  
  # subset to this dataset once, then loop over the models present in it
  dat_d <- predictions_compare %>%
    filter(dataset == d)
  
  models_d <- unique(dat_d$model)
  
  for (i in models_d) {
    
    # compute sensitivity
    sensitivity <- sensitivity_function(
      dataframe = dat_d %>%
        filter(model == i),
      aggregation = "sewershed",
      outcome = "polio positive",
      outcome_column = "outcome_sens"
    ) %>%
      mutate(
        model   = i,
        dataset = d
      )
    
    # store in the list with a unique key
    sens_list[[paste(d, i, sep = "__")]] <- sensitivity
  }
}

# bind rows in the list
sens_all_models <- bind_rows(sens_list)

# rename the models and factor them
sens_all_models <- sens_all_models %>%
  mutate(
    model_name = factor(
      model,
      levels = c("m1_lag_only",
                 "m2_community",
                 "m3_outbreak",
                 "m4_network",
                 "m5_full",
                 "m6_no_lag",
                 "community_infomap",
                 "community_label_propagation",
                 "prediction_top10",
                 "prediction_top5",
                 "outbreak_bridging_binary"),
      labels = c("Null model (time lag only)",
                 "Community influence model",
                 "Node influence model",
                 "Social network model",
                 "Full model with time lag",
                 "Full model without time lag",
                 "Community infomap sequential model",
                 "Community label propagation sequential model",
                 "Top 10 model",
                 "Top 5 model",
                 "Outbreak bridging model")
    ),
    group_factor = factor(
      group,
      levels = c("sensitivity", "specificity", "ppv", "npv"),
      labels = c("Sensitivity", "Specificity", "PPV", "NPV")
    ),
    dataset = factor(dataset, levels = c("All", "Metro", "Min 10"))
  )

# ----------------------------------------------------------------------------
# Figure: facet by group, color = model, shape = dataset
# ----------------------------------------------------------------------------

pd <- position_dodge(width = 0.7)   # keeps the 3 datasets from overlapping

sens_plot <-
  ggplot(
    data = sens_all_models,
    aes(x = model_name,
        y = value * 100,
        ymin = `95% LL` * 100,
        ymax = `95% UL` * 100,
        color = model_name,
        shape = dataset,
        group = dataset)
  ) +
  geom_pointrange(
    position  = pd,
    linewidth = 1,
    size      = 0.6
  ) +
  facet_wrap(~group_factor) +
  theme_dth_1 +
  theme(axis.text.x     = element_blank(),
        legend.position = "bottom",
        axis.title.x    = element_blank(),
        strip.text      = element_text(size = 14)) +
  labs(y = "Value (%)") +
  scale_color_manual(values = pal_categorical, name = "") +
  scale_shape_manual(values = c("All" = 16, "Metro" = 17, "Min 10" = 15),
                     name = "Dataset") +
  guides(color = guide_legend(ncol = 3, byrow = TRUE, order = 1),
         shape = guide_legend(nrow = 1, order = 2,
                              override.aes = list(color = "black")))

sens_plot

# save
png("figures and tables/Supplemental Figure - sensitivity by dataset.png",
    units = "in",
    width = 12, height = 7,
    res = 600)
sens_plot
dev.off()


# ================================================
# Combine model outputs into one table
# ================================================

# ========================================
# Compute sens and spec on all models
# ========================================

# ----------------------------------------------------------------------------
# Table with sens and spec for each one
# ----------------------------------------------------------------------------


# sensitivity by group
source("function - sensitivity.R")

# create outcome column
predictions_compare <- predictions%>%
  mutate(
    outcome_sens = case_when(
      result_10 == 1 & prediction > 0.5 ~ "True positive",
      result_10 == 1 & prediction < 0.5 ~ "False negative",
      result_10 == 0 & prediction > 0.5 ~ "False positive",
      result_10 == 0 & prediction < 0.5 ~ "True negative"
    )
  )

# Calculate sensitivity
sensitivity <- sensitivity_function(
  dataframe = predictions_compare %>%
    filter(model == "Community model (infomap)"),
  aggregation = "sewershed",
  outcome = "polio positive",
  outcome_column = "outcome_sens"
) %>%
  mutate(
    model = "Community model (infomap)"
  )

# do this in a loop
models <- unique(predictions_compare$model)

# empty list
sens_list <- list()

for(i in models){
  
  # compute sensitivity
  sensitivity <- sensitivity_function(
    dataframe = predictions_compare %>%
      filter(model == i),
    aggregation = "sewershed",
    outcome = "polio positive",
    outcome_column = "outcome_sens"
  ) %>%
    mutate(
      model = i
    )
  
  # store in the list
  sens_list[[i]] <- sensitivity
}

# bind rows in the list
sens_all_models <- do.call(rbind, sens_list)

# rename the models and factor them
sens_all_models <- sens_all_models %>%
  mutate(
    model_name = factor(
      model,
      levels = c("m1_lag_only",
                 "m2_community",
                 "m3_outbreak",
                 "m4_network",                         
                 "m5_full",
                 "m6_no_lag",                          
                 "community_infomap",
                 "community_label_propagation",
                 "prediction_top10",
                 "prediction_top5" ),
      labels = c("Null model (time lag only)",
                 "Community influence model",
                 "Node influence model",
                 "Social network model",
                 "Full model with time lag",
                 "Full model without time lag",
                 "Community infomap sequential model",
                 "Community label propagation sequential model",
                 "Top 10 model",
                 "Top 5 model")
    )
  )%>%
  mutate(
    group_factor = factor(
      group,
      levels = c("sensitivity",
                 "specificity",
                 "ppv",
                 "npv"),
      labels = c("Sensitivity",
                 "Specificity",
                 "PPV",
                 "NPV")
    )
  )

# for table
sens_table <- sens_all_models %>%
  select(model_name, everything()) %>%
  select(-model)

# save the table
sens_ft <- table_as_flex_function(
  dataframe = sens_all_models, title = "Table - Sensitivity, specificity, ppv, npv for all models"
)

# save
save_as_docx(fit_flextable_to_page(sens_ft), 
             path = "../Figures and tables/Table - sensitivity all models.docx")

# ----------------------------------------------------------------------------
# Figure with point / line plot for each model
# ----------------------------------------------------------------------------

sens_plot <- 
  ggplot()+
  geom_pointrange(
    data = sens_all_models,
    aes(x = model_name,
        y = value*100,
        ymin = `95% LL`*100,
        ymax = `95% UL`*100,
        color = model_name),
    linewidth = 1
  )+
  facet_wrap(~group_factor)+
  theme_dth_1+
  theme(axis.text.x = element_blank(),
        legend.position = "bottom",
        axis.title.x = element_blank(),
        strip.text = element_text(size = 14))+
  labs(y = "Value (%)")+
  scale_color_manual(values = pal_categorical_dark, name = "")+
  guides(color = guide_legend(ncol = 3, byrow = TRUE))

sens_plot

#export
png("../Figures and tables/Figure - Sensitivity point range plot.png",
    units = "in",
    width = 10, height = 7,
    res = 600)
sens_plot
dev.off()

# ----------------------------------------------------------------------------
# map for the best model
# ----------------------------------------------------------------------------
# Map overall results
overall_summary_time <- predictions_compare %>%
  filter(model == "m2_community") %>%
  group_by(sw_id, month = floor_date(ymd(week), unit = "month")) %>%
  summarize(
    true_pos = sum(result_10),
    pred_pos = sum(prediction)
  ) %>%
  ungroup() %>%
  mutate(
    outcome_sens = case_when(
      true_pos >0 & pred_pos > 0 ~ "True positive",
      true_pos >0 & pred_pos  == 0 ~ "False negative",
      true_pos == 0 & pred_pos > 0 ~ "False positive",
      true_pos == 0 & pred_pos == 0 ~ "True negative"
    )
  )

dat_sf <- ny_sewersheds %>%
  filter(sw_id %in% dat$sw_id) %>%
  left_join(dat, by = c("sw_id")) %>%
  st_centroid() 

dat_sf_time<- dat_sf %>%
  full_join(overall_summary_time,  by = c("sw_id"))%>%
  mutate(
    # Format date as "Month Year", e.g., "January 2023"
    month_year = format(month, "%B %Y"),
    # Convert to a factor ordered by the actual date to prevent alphabetical sorting
    month_year_factor = factor(month_year, levels = unique(format(sort(month), "%B %Y")))
  ) %>%
  select(sw_id, outcome_sens, month_year_factor) %>%
  distinct()

# NYS county boundaries
ny_counties <- counties(cb = TRUE, year = 2024,
                        state = "NY")

# map
prediction_map <- 
  ggplot()+
  geom_sf(data = ny_counties, color = "grey40", fill = "white")+
  geom_sf(data = dat_sf_time %>%
            filter(!is.na(outcome_sens)) ,
          aes(color = outcome_sens),
          size = 3, 
          alpha = 0.7)+
  theme_void()+
  scale_color_manual(
    values = c("False negative" = "firebrick",
               "False positive" = brand_cols[["syracuse_university_orange"]],
               "True positive" = brand_cols[["primary_blue"]],
               "True negative" = NA),
    name = ""
  )+
  facet_wrap(~month_year_factor, nrow = 2)+
  theme(legend.position = "bottom",
        legend.text = element_text(size = 20),
        strip.text = element_text(size = 20),
        plot.title = element_text(hjust = 0.5))+
  labs(title = "Predictions from the community influence model")

prediction_map 

# save
png("../Figures and tables/Figure - polio map of predictions community influence model.png",
    units = "in",
    width = 12, height = 7,
    res = 600)
prediction_map 
dev.off()

# ----------------------------------------------------------------------------
# bar chart with line for the best model only
# ----------------------------------------------------------------------------


# Weekly counts: expected positives (sum of probabilities) vs observed positives
weekly_summary <- predictions_compare %>%
  group_by(week, model) %>%
  summarise(
    observed_count  = sum(result_10, na.rm = TRUE),
    predicted_count = sum(prediction, na.rm = TRUE),
    .groups = "drop"
  )


# Bar chart: observed as bars, predicted as a line on top
glm_pred_plot <- 
  ggplot(weekly_summary, aes(x = week)) +
  geom_col(aes(y = observed_count, fill = "Observed"), alpha = 0.6) +
  geom_line(aes(y = predicted_count, color = "Predicted"), linewidth = 1.25) +
  scale_fill_manual(name = NULL, values = c("Observed" = 
                                              brand_cols[["primary_blue"]])) +
  scale_color_manual(name = NULL, values = c("Predicted" = 
                                               brand_cols[["syracuse_university_orange"]])) +
  labs(x = "Week", y = "Number of positives",
       title = "One-week-ahead predictions vs observed positives") +
  theme_bw()+
  theme(
    plot.title = element_text(size = 26),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    legend.text = element_text(size = 20)
  )+
  facet_wrap(~model,
             scales = "free")
glm_pred_plot

# save
png("../Figures and tables/Figure - all models - model predictions over time.png",
    units = "in",
    width = 12, height = 7,
    res = 600)
glm_pred_plot
dev.off()

# community influence version
glm_pred_plot <- 
  ggplot(weekly_summary %>%
           filter(model == "m2_community"), aes(x = week)) +
  geom_col(aes(y = observed_count, fill = "Observed"), alpha = 0.6) +
  geom_line(aes(y = predicted_count, color = "Predicted"), linewidth = 1.25) +
  scale_fill_manual(name = NULL, values = c("Observed" = 
                                              brand_cols[["primary_blue"]])) +
  scale_color_manual(name = NULL, values = c("Predicted" = 
                                               brand_cols[["syracuse_university_orange"]])) +
  labs(x = "Week", y = "Number of positives",
       title = "One-week-ahead predictions vs observed positives") +
  theme_bw()+
  theme(
    plot.title = element_text(size = 26),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    legend.text = element_text(size = 20)
  )+
  facet_wrap(~model,
             scales = "free")
glm_pred_plot

# save
png("../Figures and tables/Figure - community influence - model predictions over time.png",
    units = "in",
    width = 10, height = 7,
    res = 600)
glm_pred_plot
dev.off()

# ----------------------------------------------------------------------------
# table with sens and spec results for NYC v. the rest of the stat
# ----------------------------------------------------------------------------

# nyc burroughs
nyc <- c("Kings", "Queens", "Richmond", "New York", "Bronx")

# nyc wwtps
nyc_wwtps <- meta %>%
  filter(county %in% nyc)

# add grouping variable for nyc or not
predictions_compare$nyc <- ifelse(
  predictions_compare$sw_id %in% nyc_wwtps$sw_id,
  "NYC", "Rest of state"
)

# sensitivity by model and group

# do this in a loop
models <- unique(predictions_compare$model)

# empty list
sens_list_nyc <- list()

for(i in models){
  
  # compute sensitivity
  sensitivity <- sensitivity_function(
    dataframe = predictions_compare %>%
      filter(model == i) %>%
      filter(nyc == "NYC"),
    aggregation = "sewershed",
    outcome = "polio positive",
    outcome_column = "outcome_sens"
  ) %>%
    mutate(
      model = i
    )
  
  # store in the list
  sens_list_nyc[[i]] <- sensitivity
}

# bind rows in the list
sens_nyc <- do.call(rbind, sens_list_nyc)

# rest of state

# empty list
sens_list_rest <- list()

for(i in models){
  
  # compute sensitivity
  sensitivity <- sensitivity_function(
    dataframe = predictions_compare %>%
      filter(model == i) %>%
      filter(nyc == "Rest of state"),
    aggregation = "sewershed",
    outcome = "polio positive",
    outcome_column = "outcome_sens"
  ) %>%
    mutate(
      model = i
    )
  
  # store in the list
  sens_list_rest[[i]] <- sensitivity
}

# bind rows in the list
sens_rest <- do.call(rbind, sens_list_rest)

# ----------------------------------------------------------------------------
# table with sens and spec results for new positives only
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
# supplemental tables with sens and spec for each model from the 
# metro and the min10 samples datasets
# ----------------------------------------------------------------------------