####
####
#### HUMAN MOVEMENT AND POLIO OUTBREAK - PREDICTIVE MODELS
####
####

# Author: Dustin T. Hill
# Date created: December 12, 2026
# Date updated: December 29, 2026

# Description: This script predicts the next week's positive using the prior
# week's data. Models are refit each week on an expanding window (all weeks
# before the test week) and predict the test week.

# ------------------------------------------------------------------------------
# CHANGE LOG (December 22, 2026)
#   [UPDATE 1] Models now run on THREE network datasets (all, min10, metro).
#              Every (dataset x week x model) fit is pooled into ONE parallel
#              run for load balancing; outputs are saved separately per dataset
#              (scores, coefficient table, predictions).
#   [UPDATE 2] New lag-structure analysis on the "all" dataset: community and
#              outbreak variables lagged 1-4 weeks, as single lags and as
#              cumulative sums over 1-4 weeks. Results saved as separate files.
#   [UPDATE 3] Fixes: (a) m1_lag_only formula passed other_vars to the wrong
#              argument; (b) the score table is now actually computed (the old
#              code wrote the score() function to csv); (c) test weeks come
#              from the complete-case model data.
# ------------------------------------------------------------------------------

# Main models (run on each dataset), all include (1 | sw_id):
#   m1_lag_only    lag1 + covariates
#   m2_community   lag1 + covariates + community inflow/outflow from positives
#   m3_outbreak    lag1 + covariates + outbreak inflow/outflow influence
#   m4_network     lag1 + covariates + social network statistics
#   m5_full        lag1 + covariates + community + outbreak + network
#   m6_no_lag      covariates + community + outbreak + network (no lag1)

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

# ===========================
# Settings
# ===========================

# [UPDATE 1] Dataset paths (variant stats + community stats for each dataset)
graph_dir <- "../data/graph network statistics"

datasets <- list(
  all   = list(variant = file.path(graph_dir, "all",   "gnn_variant_all.rds"),
               comm    = file.path(graph_dir, "all",   "gnn_variant_all_community.rds")),
  min10 = list(variant = file.path(graph_dir, "min10", "gnn_variant_min10.rds"),
               comm    = file.path(graph_dir, "min10", "gnn_variant_min10_community.rds")),
  metro = list(variant = file.path(graph_dir, "metro", "gnn_variant_metro.rds"),
               comm    = file.path(graph_dir, "metro", "gnn_variant_metro_community.rds"))
)

# [UPDATE 2] Dataset used for the lag-structure analysis, and lags to compare
lag_analysis_dataset <- "all"
lag_weeks            <- 1:4

# Use data through July 1, 2022 as the initial training period, then predict
# all subsequent weeks (test weeks are strictly after the split date)
split_date <- as.Date("2022-07-01")

# Where results are saved
out_dir <- "../data"

# Number of parallel workers
n_workers <- 8

# ===========================
# Shared data load (done ONCE, used by every dataset)
# ===========================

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

# Load ny sewersheds
ny_sewersheds <- st_read(
  paste0("C:\\Users\\dthill\\OneDrive - Syracuse University\\",
         "Group-NY State Wastewater Surveillance Network - Documents\\",
         "Modeling and Data\\Spatial data\\New York State Sewersheds\\",
         "New York State Sewersheds.shp")) %>%
  janitor::clean_names()

# sewershed metadata for wwtp coordinates
meta <- read.csv("../data/nys-wws-sewersheds.csv",
                 stringsAsFactors = FALSE)

# WWTP size
wwtp_size <- meta %>%
  select(sw_id, capacity_mgd) %>%
  mutate(log_capacity = log(capacity_mgd))

# SVI
svi <- read.csv("../data/Social vulnerability index/SVI_ny_sewers.csv") %>%
  janitor::clean_names()

# vaccine data
vaccine <- read.csv(paste0("../data/",
                           "2024-09-06_sewershed_polio_vaccine_rates.csv")) %>%
  rename(sw_id = SW_ID) %>%
  dplyr::select(
    sw_id, mean_polio_vaccination_rate,
    sewer_pop_unvaccinated
    
  )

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

# Sewershed to sewershed movement data
# (NOTE: not used by the models below; skip this block to save load time if
# you only need the model outputs)
nys_movement <- readRDS("../data/ny-patterns-plus_20220104_20231225.rds")

# add week with floor_date
nys_movement$week <- floor_date(nys_movement$date_range_start, unit = "weeks",
                                week_start = 7)

# remove missing rows
nys_movement <- nys_movement %>%
  filter(visitors > 0)

# Time variant
nys_movement_polio <- nys_movement %>%
  filter(poi_sw_id %in% polio$sw_id) %>%
  filter(home_sw_id %in% polio$sw_id)

# ===========================
# Variable definitions
# ===========================

# Un-lagged source variables (names in the graph statistics files)
network_src <- c("degree_weighted", "degree_unweighted", "eigenvector",
                 "betweenness", "closeness", "page_rank", "coreness",
                 "eccentricity", "local_efficiency",
                 "neighborhood_connectivity",
                 "neighborhood_connectivity_unweighted")

outbreak_src <- c("outbreak_outflow_influence", "outbreak_inflow_influence")

community_src <- c("comm_inflow_from_positives_community_infomap",
                   "comm_outflow_to_positives_community_infomap",
                   "comm_inflow_from_positives_community_label_propagation",
                   "comm_outflow_to_positives_community_label_propagation")

# Variables that get log1p() after lagging (as in the original prep)
log_src <- c("degree_weighted", "eigenvector", "betweenness", "page_rank",
             "eccentricity", "local_efficiency", "neighborhood_connectivity",
             community_src)

# Model terms: all predictors are the 1-week lagged versions
community_vars <- paste0(community_src, "_lag")
outbreak_vars  <- paste0(outbreak_src,  "_lag")
network_vars   <- paste0(network_src,   "_lag")

# Static covariates
other_vars <- c("svi_average", "mean_polio_vaccination_rate", "capacity_mgd_log")

# ===========================
# Data prep functions
# ===========================

# Build the un-lagged analysis table for one dataset:
# graph stats + community stats + covariates + polio results
build_base <- function(variant_path, comm_path, ds_name) {
  
  all_variant <- readRDS(variant_path) %>%
    select(sw_id, week, all_of(c(network_src, outbreak_src)))
  
  all_comm <- readRDS(comm_path)
  
  stopifnot(all(c("community_infomap", "community_label_propagation") %in%
                  unique(all_comm$community_method)))
  
  # infomap and label propagation only, then pivot wide
  all_comm <- all_comm %>%
    filter(community_method %in% c("community_infomap",
                                   "community_label_propagation")) %>%
    select(
      sw_id, week, community_method, community, within_comm_flow,
      comm_inflow_from_positives, comm_outflow_to_positives
    ) %>%
    pivot_wider(
      names_from = community_method,
      values_from = c(community, within_comm_flow, comm_inflow_from_positives,
                      comm_outflow_to_positives)
    )
  
  # join data
  dat <- left_join(all_comm, all_variant, by = c("sw_id", "week"))
  
  # Filter data to remove missing nodes and only in the polio data
  dat <- dat %>%
    filter(!sw_id %in% missing_nodes) %>%
    filter(sw_id %in% polio$sw_id)
  
  # Add covariates (size, vaccine, svi)
  dat <- left_join(dat, wwtp_size, by = c("sw_id"))
  dat <- left_join(dat, vaccine, by = c("sw_id"))
  dat <- left_join(dat, svi, by = c("sw_id"))
  
  # Add polio result data
  dat <- left_join(dat, polio, by = c("week", "sw_id"))
  
  # Fill in missing results with 0
  dat$result_10 <- ifelse(is.na(dat$result_10), 0, dat$result_10)
  
  # Sanity checks (messages only)
  if (anyDuplicated(dat[c("sw_id", "week")]) > 0) {
    warning("[", ds_name, "] duplicate sw_id x week rows after joins")
  }
  message("[", ds_name, "] ", n_distinct(dat$sw_id), " sewersheds, ",
          nrow(dat), " site-weeks; result_10 table: ",
          paste(names(table(dat$result_10)), table(dat$result_10),
                sep = "=", collapse = ", "))
  
  dat
}

# Standard prep for the main models: 1-week lags, log1p, date window
make_main_data <- function(base) {
  
  lag_src <- c(network_src, outbreak_src, community_src)
  
  dat <- base %>%
    group_by(sw_id) %>%
    arrange(week, .by_group = TRUE) %>%
    mutate(
      across(all_of(lag_src), ~ dplyr::lag(.x, 1), .names = "{.col}_lag"),
      lag1 = dplyr::lag(result_10, 1)
    ) %>%
    ungroup()
  
  # log degree weighted, betweenness, eigenvector, eccentricity, page rank,
  # local efficiency, neighborhood connectivity, the community flow variables,
  # and capacity. (No scaling here: scaling is done inside the model loop on
  # the training data only.)
  dat <- dat %>%
    mutate(across(all_of(paste0(log_src, "_lag")), log1p),
           capacity_mgd_log = log1p(capacity_mgd))
  
  # drop data prior to march 1, 2022 and after march 30 2023
  dat %>% filter(week >= "2022-03-01" & week <= "2023-03-30")
}

# [UPDATE 2] Prep for the lag analysis: for the community and outbreak
# variables build (a) single lags at 1..4 weeks  -> <var>_lag1 ... <var>_lag4
#                (b) cumulative sums of weeks t-1..t-k -> <var>_cum2 ... <var>_cum4
# (a 1-week cumulative sum is identical to the 1-week single lag).
# Community variables are log1p-transformed (after summing for cumulative);
# outbreak influence variables are left untransformed, as in the main models.
make_lag_data <- function(base) {
  
  lag_src <- c(community_src, outbreak_src)
  
  lag_fns <- setNames(
    lapply(lag_weeks, function(k) { force(k); function(x) dplyr::lag(x, k) }),
    paste0("lag", lag_weeks)
  )
  
  dat <- base %>%
    group_by(sw_id) %>%
    arrange(week, .by_group = TRUE) %>%
    mutate(
      across(all_of(lag_src), lag_fns, .names = "{.col}_{.fn}"),
      lag1 = dplyr::lag(result_10, 1)
    ) %>%
    ungroup()
  
  # cumulative sums of the previous k weeks (NA if any of those weeks missing)
  for (v in lag_src) {
    single_cols <- paste0(v, "_lag", lag_weeks)
    for (k in setdiff(lag_weeks, 1)) {
      dat[[paste0(v, "_cum", k)]] <- rowSums(dat[single_cols[seq_len(k)]])
    }
    if (v %in% community_src) {
      cols <- c(single_cols, paste0(v, "_cum", setdiff(lag_weeks, 1)))
      dat[cols] <- lapply(dat[cols], log1p)
    }
  }
  
  dat <- dat %>% mutate(capacity_mgd_log = log1p(capacity_mgd))
  
  dat %>% filter(week >= "2022-03-01" & week <= "2023-03-30")
}

# ===========================
# Model formulas
# ===========================

make_formula <- function(terms) {
  as.formula(paste("result_10 ~", paste(c(terms, "(1 | sw_id)"), collapse = " + ")))
}

# [UPDATE 3a] m1 fixed: other_vars are combined with lag1 inside c()
main_formulas <- list(
  m1_lag_only   = make_formula(c("lag1", other_vars)),
  m2_community  = make_formula(c("lag1", community_vars, other_vars)),
  m3_outbreak   = make_formula(c("lag1", outbreak_vars, other_vars)),
  m4_network    = make_formula(c("lag1", network_vars, other_vars)),
  m5_full       = make_formula(c("lag1", community_vars, outbreak_vars,
                                 network_vars, other_vars)),
  m6_no_lag     = make_formula(c(community_vars, outbreak_vars,
                                 network_vars, other_vars))
)

# [UPDATE 2] Lag-analysis formulas: each model has lag1 + covariates + ONE
# variable group (community OR outbreak) at one lag specification
lag_groups <- list(community = community_src, outbreak = outbreak_src)
lag_specs  <- rbind(
  data.frame(lag_type = "single",     lag_weeks = lag_weeks,
             stringsAsFactors = FALSE),
  data.frame(lag_type = "cumulative", lag_weeks = setdiff(lag_weeks, 1),
             stringsAsFactors = FALSE)
)

lag_formulas   <- list(baseline_lag1_only = make_formula(c("lag1", other_vars)))
lag_model_info <- data.frame(model = "baseline_lag1_only", var_group = "none",
                             lag_type = NA_character_, lag_weeks = NA_integer_,
                             stringsAsFactors = FALSE)

for (g in names(lag_groups)) {
  for (r in seq_len(nrow(lag_specs))) {
    type   <- lag_specs$lag_type[r]
    k      <- lag_specs$lag_weeks[r]
    suffix <- if (type == "single") paste0("_lag", k) else paste0("_cum", k)
    nm     <- sprintf("%s_%s_%dwk", g, type, k)
    lag_formulas[[nm]] <- make_formula(c("lag1", paste0(lag_groups[[g]], suffix),
                                         other_vars))
    lag_model_info <- rbind(
      lag_model_info,
      data.frame(model = nm, var_group = g, lag_type = type,
                 lag_weeks = as.integer(k), stringsAsFactors = FALSE)
    )
  }
}

# ===========================
# Build model sets (one per dataset + the lag analysis)
# ===========================

# A "set" bundles everything needed to run one family of models:
# complete-case model data, formulas, test weeks and variables to scale.
# Complete cases are taken over ALL variables used in the set, so every model
# in a set is trained/tested on identical rows.
make_set <- function(dat, formulas, split_date) {
  
  all_model_vars <- unique(unlist(lapply(formulas, all.vars)))
  model_vars     <- unique(c(all_model_vars, "week"))
  
  dat_model <- dat %>%
    { if (inherits(., "sf")) sf::st_drop_geometry(.) else . } %>%
    as.data.frame() %>%
    select(all_of(model_vars)) %>%
    filter(complete.cases(.))
  
  # [UPDATE 3c] test weeks from the complete-case data
  test_weeks <- sort(unique(dat_model$week[dat_model$week > split_date]))
  
  list(
    dat_model  = dat_model,
    formulas   = formulas,
    test_weeks = test_weeks,
    n_weeks    = length(test_weeks),
    # continuous predictors standardized inside the loop (lag1 is 0/1)
    scale_vars = setdiff(all_model_vars, c("result_10", "sw_id", "lag1", "week"))
  )
}

# [UPDATE 1] load each dataset once
bases <- lapply(names(datasets), function(ds) {
  build_base(datasets[[ds]]$variant, datasets[[ds]]$comm, ds)
})
names(bases) <- names(datasets)

sets <- lapply(names(datasets), function(ds) {
  make_set(make_main_data(bases[[ds]]), main_formulas, split_date)
})
names(sets) <- names(datasets)

# [UPDATE 2] lag analysis set (built from the chosen dataset's base table)
lag_set_name <- paste0("lag_analysis_", lag_analysis_dataset)
sets[[lag_set_name]] <- make_set(make_lag_data(bases[[lag_analysis_dataset]]),
                                 lag_formulas, split_date)

for (s in names(sets)) {
  message("[", s, "] model rows: ", nrow(sets[[s]]$dat_model),
          " | test weeks: ", sets[[s]]$n_weeks,
          " | models: ", length(sets[[s]]$formulas))
}

# ==============================================================================
# [UPDATE 4] DESCRIPTIVE STATISTICS: model covariates, "all" dataset
# ==============================================================================
# Paste into the main script AFTER the "Build model sets" section (it needs
# `sets`, `out_dir`, and the functions sourced from files/flex_table.R:
# table_as_flex_function() and FitFlextableToPage()).
#
# What is described: the exact analysis sample for the "all" dataset (complete
# cases on every model variable, all weeks), with the variables as they enter
# the models BEFORE standardization (lagged one week; log1p where noted).
#   - time-varying variables: unit = site-weeks
#   - static covariates (SVI, vaccination rate, capacity): one value per
#     sewershed, so they are summarized across sewersheds, not site-weeks

desc_data <- sets[["all"]]$dat_model

# ---- Variable lookup: name, label, group, unit, transformation ----
desc_vars <- tibble::tribble(
  ~var,                                                          ~label,                                          ~group,                ~unit,       ~transform,
  # previous-week polio result
  "lag1",                                                        "Polio positive in previous week",               "Prior detection",     "Site-week", "binary",
  # community flows from positives
  "comm_inflow_from_positives_community_infomap_lag",            "Community inflow from positives (infomap)",     "Community flow",      "Site-week", "log1p",
  "comm_outflow_to_positives_community_infomap_lag",             "Community outflow to positives (infomap)",      "Community flow",      "Site-week", "log1p",
  "comm_inflow_from_positives_community_label_propagation_lag",  "Community inflow from positives (label propagation)",  "Community flow", "Site-week", "log1p",
  "comm_outflow_to_positives_community_label_propagation_lag",   "Community outflow to positives (label propagation)",   "Community flow", "Site-week", "log1p",
  # outbreak influence
  "outbreak_outflow_influence_lag",                              "Outbreak outflow influence",                    "Outbreak influence",  "Site-week", "none",
  "outbreak_inflow_influence_lag",                               "Outbreak inflow influence",                     "Outbreak influence",  "Site-week", "none",
  # social network statistics
  "degree_weighted_lag",                                         "Weighted degree",                               "Network statistics",  "Site-week", "log1p",
  "degree_unweighted_lag",                                       "Unweighted degree",                             "Network statistics",  "Site-week", "none",
  "eigenvector_lag",                                             "Eigenvector centrality",                        "Network statistics",  "Site-week", "log1p",
  "betweenness_lag",                                             "Betweenness centrality",                        "Network statistics",  "Site-week", "log1p",
  "closeness_lag",                                               "Closeness centrality",                          "Network statistics",  "Site-week", "none",
  "page_rank_lag",                                               "PageRank",                                      "Network statistics",  "Site-week", "log1p",
  "coreness_lag",                                                "Coreness",                                      "Network statistics",  "Site-week", "none",
  "eccentricity_lag",                                            "Eccentricity",                                  "Network statistics",  "Site-week", "log1p",
  "local_efficiency_lag",                                        "Local efficiency",                              "Network statistics",  "Site-week", "log1p",
  "neighborhood_connectivity_lag",                               "Neighborhood connectivity (weighted)",          "Network statistics",  "Site-week", "log1p",
  "neighborhood_connectivity_unweighted_lag",                    "Neighborhood connectivity (unweighted)",        "Network statistics",  "Site-week", "none",
  # static covariates
  "svi_average",                                                 "Social vulnerability index (average)",          "Covariates",          "Sewershed", "none",
  "mean_polio_vaccination_rate",                                 "Mean polio vaccination rate",                   "Covariates",          "Sewershed", "none",
  "capacity_mgd_log",                                            "WWTP capacity, log(1 + MGD)",                   "Covariates",          "Sewershed", "log1p"
)

# every covariate used by the models must be described (and nothing is missing)
model_covariates <- unique(c("lag1", community_vars, outbreak_vars,
                             network_vars, other_vars))
stopifnot(all(desc_vars$var %in% names(desc_data)),
          setequal(desc_vars$var, model_covariates))

# ---- Values to summarize (site-weeks, or one row per sewershed) ----
get_x <- function(var, unit) {
  if (unit == "Sewershed") {
    desc_data[!duplicated(desc_data$sw_id), var, drop = TRUE]
  } else {
    desc_data[[var]]
  }
}

num_stats <- function(x) {
  x <- x[!is.na(x)]
  q <- quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  data.frame(N = length(x), Mean = mean(x), SD = sd(x),
             Median = q[2], Q1 = q[1], Q3 = q[3],
             Min = min(x), Max = max(x))
}

# numeric version (unformatted; saved to csv)
desc_num <- cbind(
  desc_vars,
  do.call(rbind, lapply(seq_len(nrow(desc_vars)), function(r) {
    num_stats(get_x(desc_vars$var[r], desc_vars$unit[r]))
  }))
)

# ---- Formatted table ----
desc_digits <- 3
fmt <- function(v) formatC(v, format = "f", digits = desc_digits)

desc_tab <- desc_num %>%
  mutate(
    `Mean (SD)`     = if_else(transform == "binary",
                              sprintf("%.1f%% (n = %s)", 100 * Mean,
                                      format(round(Mean * N), big.mark = ",")),
                              sprintf("%s (%s)", fmt(Mean), fmt(SD))),
    `Median (IQR)`  = if_else(transform == "binary", "-",
                              sprintf("%s (%s, %s)", fmt(Median), fmt(Q1), fmt(Q3))),
    `Min, Max`      = if_else(transform == "binary", "-",
                              sprintf("%s, %s", fmt(Min), fmt(Max))),
    Transformation  = recode(transform, log1p = "log(1 + x)", none = "None",
                             binary = "0/1"),
    N               = format(N, big.mark = ",")
  ) %>%
  select(Group = group, Variable = label, Unit = unit, Transformation,
         N, `Mean (SD)`, `Median (IQR)`, `Min, Max`)

# ---- Caption ----
desc_caption <- paste0(
  "Descriptive statistics of model covariates, all-sewershed network dataset. ",
  "Time-varying variables are one-week lagged values as entered in the models ",
  "(before standardization); site-week N = ", format(nrow(desc_data), big.mark = ","),
  " observations from ", n_distinct(desc_data$sw_id), " sewersheds, weeks ",
  format(min(desc_data$week)), " to ", format(max(desc_data$week)),
  ". Static covariates are summarized across sewersheds. ",
  "IQR = 25th, 75th percentile."
)

# ---- Flextable (same helpers as the other tables) and save ----
desc_ft <- table_as_flex_function(desc_tab, title = desc_caption)
desc_ft <- fit_flextable_to_page(desc_ft, pgwidth = 6.5)   # widen (e.g. 9) for landscape

flextable::save_as_docx(
  values = list("Descriptive statistics - model covariates (all dataset)" = desc_ft),
  path   = file.path("figures and tables/",
                     paste0(format(Sys.Date(), "%Y-%m-%d"),
                            " Supplemental Table - polio model covariate descriptive statistics - all.docx"))
)

# also save the unformatted numbers
# write.csv(desc_num,
#           file.path(out_dir, "descriptive_statistics_model_covariates_all.csv"),
#           row.names = FALSE)
# 
# desc_tab

# ========================
# Analysis
# ========================

# ----- Scaling and fitting functions (run on the workers)

# Standardize with TRAINING-set means/SDs only, applied to train and test
scale_with_train <- function(train, test, vars) {
  mu  <- vapply(train[vars], mean, numeric(1), na.rm = TRUE)
  sdv <- vapply(train[vars], sd,   numeric(1), na.rm = TRUE)
  sdv[is.na(sdv) | sdv == 0] <- 1   # guard against constant columns
  for (v in vars) {
    train[[v]] <- (train[[v]] - mu[[v]]) / sdv[[v]]
    test[[v]]  <- (test[[v]]  - mu[[v]]) / sdv[[v]]
  }
  list(train = train, test = test)
}

# One task = one model fit for one test week of one set
# S = the set (dat_model, formulas, test_weeks, scale_vars, n_weeks)
run_task <- function(S, set_name, mname, i) {
  
  this_week <- S$test_weeks[i]
  
  train_i <- S$dat_model %>% filter(week <  this_week)
  test_i  <- S$dat_model %>% filter(week == this_week)
  
  sc      <- scale_with_train(train_i, test_i, S$scale_vars)
  train_i <- sc$train
  test_i  <- sc$test
  
  warns <- character(0)
  model <- tryCatch(
    withCallingHandlers(
      glmer(S$formulas[[mname]], family = binomial(), data = train_i,
            control = glmerControl(optimizer = "bobyqa",
                                   optCtrl = list(maxfun = 2e5))),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )
  
  if (inherits(model, "error")) {
    return(list(
      pred = data.frame(dataset = set_name, model = mname, week = this_week,
                        error = conditionMessage(model)),
      coef = NULL
    ))
  }
  
  # ---- Output 1: predictions for the test week ----
  pred <- tryCatch({
    test_i %>%
      mutate(predicted_prob = predict(model, newdata = test_i,
                                      type = "response",
                                      allow.new.levels = TRUE),
             dataset = set_name,
             model = mname,
             n_train_rows = nrow(train_i),
             fit_warning = paste(unique(warns), collapse = " | ")) %>%
      select(dataset, model, sw_id, week, result_10, predicted_prob,
             n_train_rows, fit_warning)
  }, error = function(e) {
    data.frame(dataset = set_name, model = mname, week = this_week,
               error = paste("predict:", conditionMessage(e)))
  })
  
  # ---- Output 2: coefficient table + fit statistics ----
  # Only built for the last test week (the final model); skipped otherwise
  coef_tab <- if (i < S$n_weeks) NULL else tryCatch({
    # Nakagawa marginal / conditional R2 (theoretical row for binomial-logit)
    r2 <- tryCatch(MuMIn::r.squaredGLMM(model)[1, ],
                   error = function(e) c(R2m = NA_real_, R2c = NA_real_))
    
    cs <- as.data.frame(coef(summary(model)))
    data.frame(
      dataset        = set_name,
      model          = mname,
      week           = this_week,      # model trained on weeks before this_week
      term           = rownames(cs),
      estimate       = cs[["Estimate"]],
      std_error      = cs[["Std. Error"]],
      p_value        = cs[["Pr(>|z|)"]],
      n_obs          = as.integer(nobs(model)),
      n_groups       = as.integer(lme4::ngrps(model)[1]),
      aic            = AIC(model),
      r2_marginal    = unname(r2["R2m"]),
      r2_conditional = unname(r2["R2c"]),
      fit_warning    = paste(unique(warns), collapse = " | "),
      row.names      = NULL,
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(dataset = set_name, model = mname, week = this_week,
               error = paste("coef table:", conditionMessage(e)))
  })
  
  list(pred = pred, coef = coef_tab)
}

# ----- Task grid: one task per (set x test week x model)
# All datasets and the lag analysis are pooled so the workers stay busy.
# Slowest tasks (most terms, latest weeks = most training rows) go first.
tasks <- bind_rows(lapply(names(sets), function(s) {
  expand.grid(set = s, i = seq_len(sets[[s]]$n_weeks),
              mname = names(sets[[s]]$formulas), stringsAsFactors = FALSE)
}))
tasks$n_terms <- mapply(function(s, m) length(all.vars(sets[[s]]$formulas[[m]])),
                        tasks$set, tasks$mname)
tasks <- tasks[order(-tasks$n_terms, -tasks$i), ]
rownames(tasks) <- NULL
n_tasks <- nrow(tasks)
message("Total model fits: ", n_tasks)

# ----- Cluster
cl <- parallel::makeCluster(n_workers, type = "PSOCK", outfile = "")
doParallel::registerDoParallel(cl)
parallel::clusterEvalQ(cl, {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  library(dplyr)
  library(lme4)
  library(MuMIn)
  NULL
})
# send the data sets and functions to the workers once
parallel::clusterExport(cl, c("sets", "run_task", "scale_with_train"),
                        envir = globalenv())

results_list <- tryCatch(
  foreach(
    k = seq_len(n_tasks),
    .noexport = "sets",
    .options.snow = list(preschedule = FALSE)   # hand out tasks one at a time
  ) %dopar% {
    res <- run_task(sets[[tasks$set[k]]], tasks$set[k], tasks$mname[k],
                    tasks$i[k])
    message("Finished task ", k, " of ", n_tasks, " (", tasks$set[k], ", ",
            tasks$mname[k], ", week ", tasks$i[k], ")")
    res
  },
  finally = parallel::stopCluster(cl)
)

# ----- Collect outputs for one set

# [UPDATE 3b] scores are computed here (AUC, log loss, Brier by model)
score <- function(p) {
  p %>% summarise(
    n_pred  = n(),
    n_pos   = sum(result_10),
    auc     = as.numeric(pROC::auc(pROC::roc(result_10, predicted_prob, quiet = TRUE))),
    logloss = -mean(result_10 * log(pmax(predicted_prob, 1e-6)) +
                      (1 - result_10) * log(pmax(1 - predicted_prob, 1e-6))),
    brier   = mean((predicted_prob - result_10)^2)
  )
}

collect_outputs <- function(res) {
  
  all_results <- bind_rows(lapply(res, `[[`, "pred"))
  coef_all    <- bind_rows(lapply(res, `[[`, "coef"))
  
  # Failures (rows with an error message) vs. successful predictions
  failures <- NULL
  if ("error" %in% names(all_results)) {
    failures    <- all_results %>% filter(!is.na(error))
    all_results <- all_results %>% filter(is.na(error)) %>% select(-error)
  }
  predictions <- all_results %>% arrange(model, week)
  
  # Coefficient / fit table for the final model only (last test week), with the
  # control covariates (svi, vaccination rate, capacity) removed from the table
  coef_failures <- NULL
  coef_final    <- coef_all
  if (nrow(coef_all) > 0) {
    if ("error" %in% names(coef_all)) {
      coef_failures <- coef_all %>% filter(!is.na(error))
      coef_final    <- coef_all %>% filter(is.na(error)) %>% select(-error)
    }
    coef_final <- coef_final %>% filter(!term %in% other_vars)
  }
  
  scores <- predictions %>% group_by(model) %>% score() %>% ungroup()
  
  list(predictions = predictions, coef_final = coef_final, scores = scores,
       failures = failures, coef_failures = coef_failures)
}

save_outputs <- function(out, set_name, file_tags) {
  write.csv(out$coef_final,
            file.path(out_dir, paste0(file_tags$coef, "_", set_name, ".csv")),
            row.names = FALSE)
  write.csv(out$predictions,
            file.path(out_dir, paste0(file_tags$pred, "_", set_name, ".csv")),
            row.names = FALSE)
  write.csv(out$scores,
            file.path(out_dir, paste0(file_tags$score, "_", set_name, ".csv")),
            row.names = FALSE)
  # failures (only written if something failed)
  if (!is.null(out$failures) && nrow(out$failures) > 0) {
    write.csv(out$failures,
              file.path(out_dir, paste0(file_tags$pred, "_FAILURES_", set_name, ".csv")),
              row.names = FALSE)
  }
  if (!is.null(out$coef_failures) && nrow(out$coef_failures) > 0) {
    write.csv(out$coef_failures,
              file.path(out_dir, paste0(file_tags$coef, "_FAILURES_", set_name, ".csv")),
              row.names = FALSE)
  }
}

# ===========================
# [UPDATE 1] Main models: outputs saved separately for each dataset
# ===========================

main_tags <- list(coef  = "coef_final_model",
                  pred  = "predictions_model_fit_all_glmer_models",
                  score = "score")

main_outputs <- list()
for (ds in names(datasets)) {
  main_outputs[[ds]] <- collect_outputs(results_list[tasks$set == ds])
  save_outputs(main_outputs[[ds]], ds, main_tags)
  message("---- Scores: ", ds, " ----")
  print(main_outputs[[ds]]$scores)
}

# ===========================
# [UPDATE 2] Lag analysis (community and outbreak variables, 1-4 weeks, single
# lag vs cumulative sum): saved as separate files
# ===========================

lag_tags <- list(coef  = "coef_final_lag_analysis",
                 pred  = "predictions_lag_analysis",
                 score = "score_lag_analysis")

lag_out <- collect_outputs(results_list[tasks$set == lag_set_name])

# attach the lag specification (variable group, lag type, number of weeks)
lag_out$predictions <- left_join(lag_out$predictions, lag_model_info, by = "model")
lag_out$coef_final  <- left_join(lag_out$coef_final,  lag_model_info, by = "model")
lag_out$scores      <- left_join(lag_out$scores,      lag_model_info, by = "model") %>%
  arrange(var_group, lag_type, lag_weeks)

save_outputs(lag_out, lag_analysis_dataset, lag_tags)
message("---- Scores: lag analysis (", lag_analysis_dataset, ") ----")
print(lag_out$scores)

# Load the all prediction results
all <- read.csv("../data/predictions_model_fit_all_glmer_models_all.csv")

# lag predictions
all_lag <- read.csv("../data/predictions_lag_analysis_all.csv")

# also have the scores as well with brier, auc, etc.

# =====================================================
# Manual models: connection (top-N) and community
# Run for three datasets: All, Min10, Metro
# =====================================================

library(dplyr)
library(lubridate)
library(purrr)
library(tidyr)

# ------------------------------------------------------------------------------
# Dataset definitions
#   sites    = NULL means no restriction (all sewersheds)
#   movement = movement data used for the connection model
# Add or change datasets here.
# ------------------------------------------------------------------------------

# metropolitan NY counties (where the outbreak happened)
polio_counties <- c("Bronx", "New York", "Queens", "Kings", "Richmond",
                    "Westchester", "Nassau", "Suffolk", "Orange", "Rockland",
                    "Sullivan", "Ulster", "Putnam")

polio_metro_sites <- meta %>%
  filter(county %in% polio_counties) %>%
  filter(sw_id %in% polio$sw_id)

# Min10 and Metro movement (both ends of a connection must be in the site set)
nys_movement_polio_metro <- nys_movement %>%
  filter(poi_sw_id %in% polio_metro_sites$sw_id) %>%
  filter(home_sw_id %in% polio_metro_sites$sw_id)

# remove sites with few sampling weeks
polio_sample_count <- polio %>%
  group_by(sw_id) %>%
  summarize(
    total_positives = sum(result_10),
    n_samples = sum(samples, na.rm = TRUE),
    n_sample_weeks = length(unique(week))
  ) %>%
  ungroup()

# Create list of sites with 10 or more sampling weeks
polio_10_sites <- polio_sample_count %>%
  filter(n_sample_weeks >= 10)

nys_movement_polio_10 <- nys_movement %>%
  filter(poi_sw_id %in% polio_10_sites$sw_id) %>%
  filter(home_sw_id %in% polio_10_sites$sw_id)

dataset_defs <- list(
  All   = list(sites = NULL,                     movement = nys_movement_polio),
  Min10 = list(sites = polio_10_sites$sw_id,     movement = nys_movement_polio_10),
  Metro = list(sites = polio_metro_sites$sw_id,  movement = nys_movement_polio_metro)
)

# ---------------------------------------------
# full dataset of polio positives over time
# ---------------------------------------------

# all node time varying data
all_variant <- readRDS(
  "../data/graph network statistics/all/gnn_variant_all.rds"
)

# select variables for the model
all_variant <- all_variant %>%
  select(
    sw_id, week,
    degree_weighted,
    degree_unweighted,
    eigenvector, 
    betweenness, 
    closeness, 
    page_rank,
    coreness,
    eccentricity,
    local_efficiency,
    neighborhood_connectivity,
    neighborhood_connectivity_unweighted,
    outbreak_outflow_influence,
    outbreak_inflow_influence,
    outbreak_bridging_binary
  )

# all node community data
all_comm <- readRDS(
  "../data/graph network statistics/all/gnn_variant_all_community.rds"
)

# infomap and label propagation only
all_comm <- all_comm %>%
  filter(
    community_method == "community_infomap" | 
      community_method == "community_label_propagation"
  )

# pivot the dataset
all_comm <- all_comm %>%
  select(
    sw_id, week, community_method, community, within_comm_flow, 
    comm_inflow_from_positives, comm_outflow_to_positives
  ) %>%
  pivot_wider(
    names_from = community_method,
    values_from = c(community, within_comm_flow, comm_inflow_from_positives,
                    comm_outflow_to_positives)
  )

# join data
dat <- left_join(all_comm, all_variant, by = c("sw_id",
                                               "week"))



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

# Load ny sewersheds
ny_sewersheds <- st_read(
  paste0("C:\\Users\\dthill\\OneDrive - Syracuse University\\", 
         "Group-NY State Wastewater Surveillance Network - Documents\\", 
         "Modeling and Data\\Spatial data\\New York State Sewersheds\\", 
         "New York State Sewersheds.shp")) %>%
  janitor::clean_names()

# sewershed metadata for wwtp coordinates
meta <- read.csv("../data/nys-wws-sewersheds.csv",
                 stringsAsFactors = FALSE)

# WWTP size
wwtp_size <- meta %>%
  select(sw_id, capacity_mgd) %>%
  mutate(log_capacity = log(capacity_mgd))

# SVI
svi <- read.csv("../data/Social vulnerability index/SVI_ny_sewers.csv") %>%
  janitor::clean_names()

# vaccine data
vaccine <- read.csv(paste0("../data/", 
                           "2024-09-06_sewershed_polio_vaccine_rates.csv")) %>%
  rename(sw_id = SW_ID) %>%
  dplyr::select(
    sw_id, mean_polio_vaccination_rate,
    sewer_pop_unvaccinated
    
  )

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

# Filter data to remove missing nodes and only in the polio data
dat <- dat %>% 
  filter(!sw_id %in% missing_nodes) %>%
  filter(sw_id %in% polio$sw_id)

# Sewershed to sewershed movement data
nys_movement <- readRDS("../data/ny-patterns-plus_20220104_20231225.rds")

# add week with floor_date
nys_movement$week <- floor_date(nys_movement$date_range_start, unit = "weeks",
                                week_start = 7)

# remove missing rows
nys_movement <- nys_movement %>%
  filter(visitors > 0)

# Time variant
nys_movement_polio <- nys_movement %>%
  filter(poi_sw_id %in% polio$sw_id) %>%
  filter(home_sw_id %in% polio$sw_id)

# --------------------------------------
# Add covariates (size, vaccine, svi)
# --------------------------------------

dat <- left_join(dat, wwtp_size, by = c("sw_id"))
dat <- left_join(dat, vaccine, by = c("sw_id"))
dat <- left_join(dat, svi, by = c("sw_id"))

# --------------------------------------
# Add polio result data
# --------------------------------------

dat <- left_join(dat, polio, by = c("week", "sw_id"))

# Fill in missing results with 0
dat$result_10 <- ifelse(
  is.na(dat$result_10),
  0,
  dat$result_10
)

table(dat$result_10)
dat <- dat %>% mutate(week = as.Date(week))

# Helper: restrict dat to a dataset's sewersheds
subset_dat <- function(dat, sites) {
  if (is.null(sites)) dat else dat %>% filter(sw_id %in% sites)
}

# Helper: weeks that have a following week in the data
weeks_with_next <- function(dat_sub) {
  wk <- sort(unique(dat_sub$week))
  wk[(wk + days(7)) %in% wk]
}

# =====================================================
# PROCESS 1: Connection model (top-N connections)
# =====================================================

# Top-N cutoffs to predict with; names become prediction_top10, prediction_top5
top_n_defs <- c(10, 5)

# Rank each home sewershed's connections by average visitors over the study period
rank_movement <- function(movement) {
  movement %>%
    filter(poi_sw_id != home_sw_id) %>%                 # drop self-connections
    group_by(poi_sw_id, home_sw_id) %>%
    summarize(visitors = mean(visitors, na.rm = TRUE), .groups = "drop") %>%
    group_by(home_sw_id) %>%
    arrange(desc(visitors), .by_group = TRUE) %>%
    mutate(rank = row_number()) %>%
    ungroup()
}

predict_week_connections <- function(week_i, dat_sub, movement_ranked,
                                     all_sewers, top_n = top_n_defs) {
  week_i    <- as.Date(week_i)
  next_week <- week_i + days(7)
  
  # positive nodes this week
  positive_ids <- dat_sub %>%
    filter(week == week_i, result_10 == 1) %>%
    pull(sw_id) %>%
    unique()
  
  # actual values next week
  actual <- dat_sub %>%
    filter(week == next_week) %>%
    select(week, sw_id, result_10)
  
  out <- all_sewers %>% mutate(week = next_week)
  
  # one prediction column per top-N cutoff
  for (n in top_n) {
    pred_ids <- movement_ranked %>%
      filter(rank <= n, home_sw_id %in% positive_ids) %>%
      pull(poi_sw_id) %>%
      unique()
    out[[paste0("prediction_top", n)]] <- as.integer(out$sw_id %in% pred_ids)
  }
  
  out %>% left_join(actual, by = c("week", "sw_id"))
}

run_connection_model <- function(name, def, dat) {
  dat_sub         <- subset_dat(dat, def$sites)
  movement_ranked <- rank_movement(def$movement)
  all_sewers      <- dat_sub %>% distinct(sw_id)
  weeks           <- weeks_with_next(dat_sub)
  
  map_dfr(weeks, predict_week_connections,
          dat_sub = dat_sub, movement_ranked = movement_ranked,
          all_sewers = all_sewers) %>%
    mutate(dataset = name, .before = 1)
}

predictions_connections <- imap_dfr(dataset_defs, ~ run_connection_model(.y, .x, dat))

# quick check
predictions_connections %>%
  group_by(dataset) %>%
  summarize(
    n_weeks   = n_distinct(week),
    n_rows    = n(),
    pos_top10 = sum(prediction_top10),
    pos_top5  = sum(prediction_top5),
    .groups   = "drop"
  )

# =====================================================
# PROCESS 2: Community model (kept separate)
# =====================================================

# Community definitions: label = column name in dat.
# To add an algorithm, add a line here, e.g.
#   "Walktrap" = "community_community_walktrap"
community_defs <- c(
  "Infomap"           = "community_community_infomap",
  "Label Propagation" = "community_community_label_propagation"
)

# keep only definitions that exist in the data, and say which ones are missing
missing_cols <- setdiff(community_defs, names(dat))
if (length(missing_cols) > 0) {
  warning("Community columns not found in dat, skipped: ",
          paste(missing_cols, collapse = ", "))
}
community_defs <- community_defs[community_defs %in% names(dat)]

predict_week_communities <- function(week_i, dat_sub, all_sewers,
                                     comm_defs = community_defs) {
  week_i    <- as.Date(week_i)
  next_week <- week_i + days(7)
  
  dat_i <- dat_sub %>% filter(week == week_i)
  
  # rows for positive nodes (carries their community memberships)
  pos_com <- dat_i %>% filter(result_10 == 1)
  
  actual <- dat_sub %>%
    filter(week == next_week) %>%
    select(week, sw_id, result_10)
  
  out <- all_sewers %>% mutate(week = next_week)
  
  # one prediction column per community definition
  for (col in comm_defs) {
    # communities containing at least one positive (NA = no community assigned)
    pos_groups <- unique(na.omit(pos_com[[col]]))
    
    # sewersheds in those communities are predicted positive next week
    pred_ids <- dat_i %>%
      filter(.data[[col]] %in% pos_groups) %>%
      pull(sw_id) %>%
      unique()
    
    pred_name <- sub("^community_", "prediction_", col)
    out[[pred_name]] <- as.integer(out$sw_id %in% pred_ids)
  }
  
  out %>% left_join(actual, by = c("week", "sw_id"))
}

run_community_model <- function(name, def, dat) {
  # Communities are taken from the columns already in dat; the dataset only
  # restricts which sewersheds are used for positives and predictions.
  dat_sub    <- subset_dat(dat, def$sites)
  all_sewers <- dat_sub %>% distinct(sw_id)
  weeks      <- weeks_with_next(dat_sub)
  
  map_dfr(weeks, predict_week_communities,
          dat_sub = dat_sub, all_sewers = all_sewers) %>%
    mutate(dataset = name, .before = 1)
}

predictions_communities_wide <- imap_dfr(dataset_defs, ~ run_community_model(.y, .x, dat))

# long version (one row per dataset x sewershed x week x method)
predictions_communities_long <- predictions_communities_wide %>%
  pivot_longer(
    cols         = starts_with("prediction_"),
    names_to     = "method",
    names_prefix = "prediction_",
    values_to    = "prediction"
  ) %>%
  mutate(method_label = names(community_defs)[
    match(paste0("community_", method), community_defs)
  ])

# =====================================================
# PROCESS 3: Bridging model (kept separate)
#   A sewershed that is a bridge between positives this week
#   is predicted positive next week.
# =====================================================

# Bridging definitions: label = binary column name in dat.
# To add another bridging variable, add a line here.
bridging_defs <- c(
  "Outbreak bridging" = "outbreak_bridging_binary"
)

missing_bridge_cols <- setdiff(bridging_defs, names(dat))
if (length(missing_bridge_cols) > 0) {
  warning("Bridging columns not found in dat, skipped: ",
          paste(missing_bridge_cols, collapse = ", "))
}
bridging_defs <- bridging_defs[bridging_defs %in% names(dat)]

predict_week_bridging <- function(week_i, dat_sub, all_sewers,
                                  bridge_defs = bridging_defs) {
  week_i    <- as.Date(week_i)
  next_week <- week_i + days(7)
  
  dat_i <- dat_sub %>% filter(week == week_i)
  
  actual <- dat_sub %>%
    filter(week == next_week) %>%
    select(week, sw_id, result_10)
  
  out <- all_sewers %>% mutate(week = next_week)
  
  # one prediction column per bridging variable
  for (col in bridge_defs) {
    # sewersheds flagged as a bridge this week (NA counts as not a bridge)
    pred_ids <- dat_i %>%
      filter(.data[[col]] %in% 1) %>%
      pull(sw_id) %>%
      unique()
    
    out[[paste0("prediction_", col)]] <- as.integer(out$sw_id %in% pred_ids)
  }
  
  out %>% left_join(actual, by = c("week", "sw_id"))
}

run_bridging_model <- function(name, def, dat) {
  # Bridging flags come from the columns already in dat; the dataset only
  # restricts which sewersheds are used.
  dat_sub    <- subset_dat(dat, def$sites)
  all_sewers <- dat_sub %>% distinct(sw_id)
  weeks      <- weeks_with_next(dat_sub)
  
  map_dfr(weeks, predict_week_bridging,
          dat_sub = dat_sub, all_sewers = all_sewers) %>%
    mutate(dataset = name, .before = 1)
}

predictions_bridging_wide <- imap_dfr(dataset_defs, ~ run_bridging_model(.y, .x, dat))

# long version (one row per dataset x sewershed x week x method)
predictions_bridging_long <- predictions_bridging_wide %>%
  pivot_longer(
    cols         = starts_with("prediction_"),
    names_to     = "method",
    names_prefix = "prediction_",
    values_to    = "prediction"
  ) %>%
  mutate(method_label = names(bridging_defs)[match(method, bridging_defs)])

# quick check
predictions_bridging_wide %>%
  group_by(dataset) %>%
  summarize(
    n_weeks = n_distinct(week),
    n_rows  = n(),
    pos_bridging = sum(prediction_outbreak_bridging_binary),
    .groups = "drop"
  )

# ------------------------
# Save
# ------------------------

write.csv(
  predictions_connections_long,
  "../data/manual_model_predictions.csv",
  row.names = FALSE
)

write.csv(
  predictions_communities_long,
  "../data/manual_communities_predictions.csv",
  row.names = FALSE
)

write.csv(
  predictions_bridging_long,
  "../data/manual_bridging_predictions.csv",
  row.names = FALSE
)


# Add brier score / auc / log loss
score <- function(p) {
  p %>% summarise(
    n_pred  = n(),
    n_pos   = sum(result_10),
    auc     = as.numeric(pROC::auc(pROC::roc(result_10, prediction, quiet = TRUE))),
    logloss = -mean(result_10 * log(pmax(prediction, 1e-6)) +
                      (1 - result_10) * log(pmax(1 - prediction, 1e-6))),
    brier   = mean((prediction - result_10)^2)
  )
}

# Filter to start at same week as the glm model
scores_bridging <- predictions_bridging_long %>%
  filter(week >= "2022-07-01") %>%
  filter(week <= "2023-03-30") %>% 
  group_by(method, dataset) %>% 
  score() %>% 
  ungroup()

scores_comm <- predictions_communities_long %>%
  filter(week >= "2022-07-01") %>%
  filter(week <= "2023-03-30")%>% 
  group_by(method, dataset) %>% 
  score() %>% 
  ungroup()

scores_connections <- predictions_connections_long %>%
  filter(week >= "2022-07-01") %>%
  filter(week <= "2023-03-30")%>% 
  rename(prediction = value) %>%
  rename(method = model) %>%
  group_by(method, dataset) %>% 
  score() %>% 
  ungroup()

# combine and save scores
scores <- bind_rows(
  scores_bridging,
  scores_comm,
  scores_connections
)

# save the scores
write.csv(scores,
          "../data/manual_model_scores.csv",
          row.names = FALSE)
