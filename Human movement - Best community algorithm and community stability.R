####
####
#### HUMAN MOVMEMENT AND POLIO OUTBREAK - DETERMINE BEST COMMUNITY ALGORITHM
####
####

# Author: Dustin T. Hill
# Date created: December 12, 2026
# Date updated: December 28, 2026

# Description: Using community inflow from positive communities and outflows
# to positive communities, determine the best algorithm for predicting the next
# positive based on 1 week lags. 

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

# -------------------------
# Flextable functions
# -------------------------
source("files/flex_table.R")

# =================================
# Covariates
# =================================

# sewershed metadata for wwtp coordinates
meta <- read.csv("../data/nys-wws-sewersheds.csv",
                 stringsAsFactors = FALSE)

# WWTP size
wwtp_size <- meta %>%
  select(sw_id, capacity_mgd) %>%
  mutate(log_capacity = log(capacity_mgd))

# SVI
svi <- read.csv("../data/SVI_ny_sewers.csv") %>%
  janitor::clean_names()

# vaccine data
vaccine <- read.csv(paste0("../data/", 
                           "2024-09-06_sewershed_polio_vaccine_rates.csv")) %>%
  rename(sw_id = SW_ID) %>%
  dplyr::select(
    sw_id, mean_polio_vaccination_rate,
    sewer_pop_unvaccinated
    
  )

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
# =====================================================
# Compare all community algorithms
#   1) long table (numeric, filterable)
#   2) compact table (est / (SE) / p in one cell)
# =====================================================

# Load all community results from the all sites dataset
all_sites_comm <- readRDS(
  "../data/graph network statistics/all/gnn_variant_all_community.rds"
)

# Filter dataset for study period
all_sites_comm <- all_sites_comm %>%
  filter(
    week >= "2022-03-01"
  ) %>%
  filter(week <= "2023-03-30")

community_defs <- c(
  "Walktrap, 1 step"    = "community_walktrap_1",
  "Walktrap, 2 steps"   = "community_walktrap_2",
  "Walktrap, 3 steps"   = "community_walktrap_3",
  "Walktrap, 4 steps"   = "community_walktrap_4",
  "Walktrap, 5 steps"   = "community_walktrap_5",
  "Walktrap, 6 steps"   = "community_walktrap_6",
  "Infomap"             = "community_infomap",
  "Edge Betweenness"    = "community_edge_betweenness",
  "Label Propagation"   = "community_label_propagation",
  "Louvain"             = "community_louvain",
  "Louvain, self-loops" = "community_louvain_self_strength",
  "Spinglass"           = "community_spinglass",
  "Leading Eigenvector" = "community_leading_eigenvector",
  "Fast-Greedy"         = "community_fast_greedy",
  "Leiden"              = "community_leiden"
)

# drop any algorithm not present in the data, and say so
missing_methods <- setdiff(community_defs, unique(all_sites_comm$community_method))
if (length(missing_methods) > 0) {
  message("Not found in all_sites_comm, skipped: ",
          paste(missing_methods, collapse = ", "))
  community_defs <- community_defs[!community_defs %in% missing_methods]
}
community_methods <- unname(community_defs)

# Row labels, in the order they should appear in the compact table
term_labels <- c(
  "(Intercept)"                 = "Intercept",
  "log_capacity"                = "log(WWTP capacity)",
  "mean_polio_vaccination_rate" = "Polio vaccination rate",
  "svi_average"                 = "SVI",
  "lag_1"                       = "Positive, previous week",
  "lag_comm_inflow"             = "Community inflow from positives (lag 1)",
  "lag_comm_outflow"            = "Community outflow to positives (lag 1)"
)

fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

# ---------------------------------------------------------------
# Fit one algorithm; return the model plus numeric summaries
# ---------------------------------------------------------------
fit_one_method <- function(method_name) {
  
  dat <- all_sites_comm %>%
    filter(community_method == method_name) %>%
    left_join(polio, by = c("sw_id", "week")) %>%
    mutate(result_10 = ifelse(is.na(result_10), 0, result_10)) %>%
    left_join(wwtp_size, by = "sw_id") %>%
    left_join(svi,       by = "sw_id") %>%
    left_join(vaccine,   by = "sw_id") %>%
    group_by(sw_id) %>%
    arrange(week, .by_group = TRUE) %>%          # ascending so lag = PREVIOUS week
    mutate(
      lag_1            = dplyr::lag(result_10, 1),
      lag_comm_inflow  = dplyr::lag(comm_inflow_from_positives, 1),
      lag_comm_outflow = dplyr::lag(comm_outflow_to_positives, 1)
    ) %>%
    ungroup() %>%
    mutate(across(
      c(log_capacity, mean_polio_vaccination_rate, svi_average,
        lag_comm_inflow, lag_comm_outflow),
      ~ as.numeric(scale(.x))
    ))
  
  model <- glmer(
    result_10 ~ log_capacity + mean_polio_vaccination_rate + svi_average +
      lag_1 + lag_comm_inflow + lag_comm_outflow + (1 | sw_id),
    data    = dat,
    family  = binomial(link = "logit"),
    control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  )
  
  # numeric coefficient table
  coefs <- as.data.frame(coef(summary(model))) %>%
    rownames_to_column("term") %>%
    transmute(
      term,
      estimate  = Estimate,
      std_error = `Std. Error`,
      z_value   = `z value`,
      p_value   = `Pr(>|z|)`,
      odds_ratio = exp(Estimate),
      ci_low_or  = exp(Estimate - 1.96 * `Std. Error`),
      ci_high_or = exp(Estimate + 1.96 * `Std. Error`)
    )
  
  # model-level statistics (one row)
  r2 <- tryCatch(performance::r2_nakagawa(model),
                 error = function(e) list(R2_conditional = NA, R2_marginal = NA))
  
  stats <- tibble(
    n_obs          = nobs(model),
    n_sites        = lme4::ngrps(model)[[1]],
    aic            = AIC(model),
    r2_marginal    = as.numeric(r2$R2_marginal),
    r2_conditional = as.numeric(r2$R2_conditional),
    singular_fit   = lme4::isSingular(model),
    convergence_warning = !is.null(model@optinfo$conv$lme4$messages)
  )
  
  list(model = model, coefs = coefs, stats = stats)
}

# ---------------------------------------------------------------
# Run all algorithms (errors are reported, not hidden)
# ---------------------------------------------------------------
results <- map(community_methods, function(m) {
  message("Fitting: ", m)
  tryCatch(
    fit_one_method(m),
    error = function(e) {
      message("  FAILED (", m, "): ", conditionMessage(e))
      NULL
    }
  )
})
names(results) <- community_methods
results <- compact(results)

models_comm <- map(results, "model")   # keep fitted models for inspection

# ---------------------------------------------------------------
# 1) LONG TABLE: one row per algorithm x term, all numeric columns
# ---------------------------------------------------------------
comm_long <- imap_dfr(results, function(res, algorithm) {
  res$coefs %>%
    mutate(algorithm = algorithm) %>%
    bind_cols(res$stats[rep(1, nrow(res$coefs)), ])   # repeat model stats on each row
}) %>%
  mutate(
    term_label  = recode(term, !!!term_labels),
    significant = p_value < 0.05
  ) %>%
  select(algorithm, term, term_label, estimate, std_error, z_value, p_value,
         significant, odds_ratio, ci_low_or, ci_high_or,
         aic, r2_marginal, r2_conditional, n_obs, n_sites,
         singular_fit, convergence_warning)

# Remove spinglass since observations were dropped due to isolated nodes
comm_long <- comm_long %>%
  filter(
    algorithm != "community_spinglass"
  )

# ---------------------------------------------------------------
# 2) COMPACT TABLE: est / (SE) / p in one cell, one column per algorithm
# ---------------------------------------------------------------
coef_cells <- comm_long %>%
  transmute(
    algorithm,
    Term = term_label,
    cell = paste0(
      sprintf("%.3f", estimate), "\n",
      "(", sprintf("%.3f", std_error), ")\n",
      "p = ", fmt_p(p_value)
    )
  )

stat_cells <- comm_long %>%
  distinct(algorithm, n_obs, n_sites, aic, r2_marginal, r2_conditional) %>%
  transmute(
    algorithm,
    `N observations`                    = as.character(n_obs),
    `N sites`                           = as.character(n_sites),
    `AIC`                               = sprintf("%.1f", aic),
    `Marginal R2 (fixed effects)`       = sprintf("%.3f", r2_marginal),
    `Conditional R2 (fixed + random)`   = sprintf("%.3f", r2_conditional)
  ) %>%
  pivot_longer(-algorithm, names_to = "Term", values_to = "cell")

row_order <- c(unname(term_labels),
               "N observations", "N sites", "AIC",
               "Marginal R2 (fixed effects)", "Conditional R2 (fixed + random)")

comm_table <- bind_rows(coef_cells, stat_cells) %>%
  pivot_wider(names_from = algorithm, values_from = cell) %>%
  mutate(Term = factor(Term, levels = row_order)) %>%
  arrange(Term) %>%
  mutate(Term = as.character(Term)) %>%
  select(Term, any_of(community_methods)) %>%   # keeps the order in community_defs
  rename(any_of(community_defs))                # internal names -> display names

comm_table
comm_long <- comm_long %>%
  mutate(algorithm_label = names(community_defs)[match(algorithm, community_defs)],
         .after = algorithm)
comm_long

# Inflow/outflow terms only, ranked by AIC
comm_long %>%
  filter(term %in% c("lag_comm_inflow", "lag_comm_outflow")) %>%
  arrange(aic)

# Algorithms where both network terms are significant
comm_long %>%
  filter(term %in% c("lag_comm_inflow", "lag_comm_outflow")) %>%
  group_by(algorithm) %>%
  filter(all(p_value < 0.05)) %>%
  ungroup()

# One row per algorithm, ranked on model fit
comm_long %>% distinct(algorithm, aic, r2_marginal, r2_conditional, n_obs) %>%
  arrange(aic)

# rank by aic and both network terms are significant
best_algorithms <- 
  comm_long  %>%
  filter(term %in% c("lag_comm_inflow", "lag_comm_outflow")) %>%
  group_by(algorithm) %>%
  filter(all(p_value < 0.05)) %>%
  ungroup() %>% 
  distinct(algorithm, aic, r2_marginal, r2_conditional, n_obs, term, p_value) %>%
  arrange(aic)

# slimmer tables
# ---------------------------------------------------------------
# Transposed tables: algorithms as rows
# ---------------------------------------------------------------
fmt_cell <- function(est, se, p) {
  paste0(sprintf("%.3f", est), "\n(", sprintf("%.3f", se), ")\np = ", fmt_p(p))
}

# model-level stats, one row per algorithm
fit_tab <- comm_long %>%
  distinct(algorithm, n_obs, aic, r2_marginal, r2_conditional) %>%
  mutate(delta_aic = aic - min(aic, na.rm = TRUE))

# coefficient cells, one column per term
coef_wide <- comm_long %>%
  mutate(cell = fmt_cell(estimate, std_error, p_value)) %>%
  select(algorithm, term_label, cell) %>%
  pivot_wider(names_from = term_label, values_from = cell)

make_algo_label <- function(x) names(community_defs)[match(x, community_defs)]

# ---- FULL table (supplement) ----
comm_table_full <- coef_wide %>%
  left_join(fit_tab, by = "algorithm") %>%
  mutate(Algorithm = factor(make_algo_label(algorithm), levels = names(community_defs))) %>%
  arrange(Algorithm) %>%
  transmute(
    Algorithm = as.character(Algorithm),
    across(all_of(unname(term_labels))),
    `N`          = n_obs,
    `AIC`        = sprintf("%.1f", aic),
    `Delta AIC`  = sprintf("%.1f", delta_aic),
    `Marginal R2`    = sprintf("%.3f", r2_marginal),
    `Conditional R2` = sprintf("%.3f", r2_conditional)
  )

# ---- SLIM table (main text): network terms + fit, sorted by AIC ----
comm_table_slim <- coef_wide %>%
  left_join(fit_tab, by = "algorithm") %>%
  arrange(aic) %>%
  transmute(
    Algorithm = make_algo_label(algorithm),
    `Community inflow (lag 1)`  = `Community inflow from positives (lag 1)`,
    `Community outflow (lag 1)` = `Community outflow to positives (lag 1)`,
    `N`              = n_obs,
    `AIC`            = sprintf("%.1f", aic),
    `Delta AIC`      = sprintf("%.1f", delta_aic),
    `Marginal R2`    = sprintf("%.3f", r2_marginal),
    `Conditional R2` = sprintf("%.3f", r2_conditional)
  )

comm_table_slim

# Save the slim table and the long table
comm_slim_ft <- table_as_flex_function(
  dataframe = comm_table_slim,
  title = paste0(
    "Table: GLM results for each community algorithm predicting positives in",
    " the current week from the lagged inflow from positive communities and",
    " lagged outflow to positive  communities the previous week. Coefficients",
    " are standardized and models are controlled for WWTP size, SVI, and",
    " polio vaccination status.")
)

comm_slim_ft

# Save
save_as_docx(fit_flextable_to_page(comm_slim_ft),
             path = "figures and tables/Supplemental Table - slim community algorithm selection results.docx")

# # Save the long table
# comm_full_ft <- table_as_flex_function(
#   dataframe = comm_table_full,
#   title = paste0(
#     "Table: GLM results for each community algorithm predicting positives in",
#     " the current week from the lagged inflow from positive communities and",
#     " lagged outflow to positive  communities the previous week. Coefficients",
#     " are standardized.")
# )
# 
# comm_full_ft
# 
# # Save
# save_as_docx(FitFlextableToPage(comm_full_ft),
#              path = "figures and tables/Table - full community algorithm selection results.docx")

# ===========================================
# Community stability figure
# ===========================================

library(tidyverse)
library(patchwork)

# load the stability data
all_comm_stability <- readRDS(
  "../data/graph network statistics/all/gnn_variant_all_community_stability.rds"
)

# ------------------
# 0. SHARED SETTINGS
# ------------------

# ---- Journal specs ----
fig_w   <- 8      # inches (maximum width)
fig1_h  <- 6.5    # inches (maximum height)
fig2_h  <- 4.5    # inches (can be raised up to 6.5 if panels feel cramped)
fig_dpi <- 300

# ---- Text sizes (points). All text must be between 9 and 12 pt ----
pt_axis_text  <- 9
pt_axis_title <- 10
pt_title      <- 10
pt_legend     <- 9
pt_tag        <- 12
label_mm      <- 9 / ggplot2::.pt   # geom_label()/geom_text() size is in mm; this is 9 pt

# axis fonts for plots built on theme_dth_1
theme_axes <- theme(axis.text  = element_text(size = pt_axis_text),
                    axis.title = element_text(size = pt_axis_title))

# fonts applied to every panel of a patchwork figure (via &).
# Axis text is NOT set here, because map themes hide the axes.
theme_fig_text <- theme(plot.title    = element_text(size = pt_title),
                        plot.caption  = element_text(size = pt_legend),
                        legend.text   = element_text(size = pt_legend),
                        legend.title  = element_text(size = pt_legend),
                        plot.tag      = element_text(face = "bold", size = pt_tag),
                        plot.margin   = margin(3, 3, 3, 3))

# helper: one stability panel for a given method and metric
plot_stability <- function(data, method, yvar, ylab, title = NULL) {
  data %>%
    filter(community_method == method) %>%
    ggplot(aes(x = week, y = .data[[yvar]])) +
    geom_line() +
    geom_point() +
    ylim(0, 1) +
    labs(x = "Week", y = ylab, title = title) +
    theme_dth_1 +
    theme_axes   # 9/10 pt axis text, as in the manuscript figures
}

# infomap (top row)
p_infomap_nmi <- plot_stability(all_comm_stability, "community_infomap",
                                "comm_stability_nmi", "NMI", "Infomap")
p_infomap_ari <- plot_stability(all_comm_stability, "community_infomap",
                                "comm_stability_adj_rand", "Adjusted Rand index", "Infomap")

# label propagation (bottom row)
p_lp_nmi <- plot_stability(all_comm_stability, "community_label_propagation",
                           "comm_stability_nmi", "NMI", "Label propagation")
p_lp_ari <- plot_stability(all_comm_stability, "community_label_propagation",
                           "comm_stability_adj_rand", "Adjusted Rand index", "Label propagation")

# panel: A B / C D
fig_s_stability <- (p_infomap_nmi + p_infomap_ari + p_lp_nmi + p_lp_ari) +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = "A") &
  theme_fig_text

fig_s_stability

ggsave("figures and tables/Supplemental figure - community stability.tiff",
       fig_s_stability, width = fig_w, height = 6.5, units = "in",
       dpi = fig_dpi, compression = "lzw", bg = "white")
