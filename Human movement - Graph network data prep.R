####
####
#### HUMAN MOVMEMENT AND POLIO OUTBREAK - GRAPH NETWORK DATA PREP
####
####

# Author: Dustin T. Hill
# Date created: December 12, 2026
# Date updated: December 15, 2026

# Description: This script takes sewershed to sewershed movement data and
# creates a graph network, then computes social network statistics and 
# community groups from that data. The data are then linked with polio
# positives by sewershed to determine additional variables like outbreak 
# distance. Time varying and time invariant versions of each dataset are
# created.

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

# ---------------------------
# Set seed for random steps
# ---------------------------

set.seed(42)

# =============================
# POLIO GNN STATS DATA PREP
# =============================

# 3 datasets with 2 versions each are created (6 total datasets)
# The versions are time invariant and time variant

# One dataset for all nodes in the graph that sampled for polio
# One dataset for downstate NY only where polio sampling was most intense
# One dataset for sites with >= 10 sampling weeks during the study period

# ------------------------------
# Baseline dataset creation
# ------------------------------

# These data are fed into the social network and community functions to create
# the 6 datasets for the subsequent analyses

# Sewershed to sewershed movement data
nys_movement <- readRDS("../data/ny-patterns-plus_20220104_20231225.rds")

# add week with floor_date
nys_movement$week <- floor_date(nys_movement$date_range_start, unit = "weeks",
                                week_start = 7)

# Movement data has some 0s, remove
zeros <- nys_movement %>%
  filter(visitors == 0)

# remove missing rows
nys_movement <- nys_movement %>%
  filter(visitors > 0)

# Create time invariant movement data using the
# historical average as the observed connection.
nys_movement_avg <- nys_movement %>%
  group_by(poi_sw_id, home_sw_id) %>%
  summarize(
    visitors = mean(visitors, na.rm = TRUE)
  ) %>%
  ungroup()

# sewershed metadata for wwtp coordinates
meta <- read.csv("../data/nys-wws-sewersheds.csv",
                 stringsAsFactors = FALSE)
wwtps <- meta %>%
  filter(sample_location == "wwtp") %>%
  select(sw_id, wwtp_latitude, wwtp_longitude,  county) %>%
  filter(!is.na(wwtp_latitude))

# make it an sf object
wwtps <- wwtps %>%
  st_as_sf(coords = c("wwtp_longitude", "wwtp_latitude")) %>%
  st_set_crs(st_crs("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs"))

# add number of positives per week by sewershed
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

# outcome is number of positives per site for the time invariant data
polio_sum <- polio %>%
  group_by(sw_id) %>%
  summarize(
    total_positives = sum(result_10),
    n_samples = n()
  ) %>%
  ungroup()

# Downstate NY data only

# metropolitan NY counties (where the outbreak happened)
polio_counties <- c("Bronx", "New York", "Queens", "Kings", "Richmond",
                    "Westchester", "Nassau", "Suffolk", "Orange", "Rockland",
                    "Sullivan", "Ulster", "Putnam")

polio_metro_sites <- meta %>%
  filter(county %in% polio_counties) %>%
  filter(sw_id %in% polio$sw_id)

# ==================================
# Polio GNN stats calculations
# ==================================

# Source function for graph network statistics
source("functions - polio graph network statistics_revised.R")

# -------------------------------------------------------
# Processing functions (one for each version of the data)
# -------------------------------------------------------

# Where the results go. Each dataset gets its own subfolder so the weekly files
# of one dataset can never be mixed up with another.
out_dir <- "../data/graph network statistics"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Week column: the movement weeks are made a Date so they match the Date weeks in
# `polio`. The combined tables can then be merged on week without a class mismatch.
nys_movement$week <- as.Date(nys_movement$week)

# NOTE: ALL movement weeks are processed, including weeks before and after the polio
# study period (for descriptive trend examination of the metrics). Weeks with no rows in
# `polio` have no positive nodes, so in those weeks the outbreak columns follow the
# no-positive rule (counts / flows = 0, distances and ranks = the largest finite value
# across all weeks) and any_outbreak_center_in_graph / any_positive_in_graph = 0.
# Use those two flags (or restrict to the study weeks) when modelling outbreak measures.

# Time variant: network statistics + outbreak distances + community statistics
# + community stability (stability is computed after all weeks are combined).
# Output for `label`:
#   <out_dir>/<label>/weekly/                        weekly files (and community_measures/ subfolder)
#   <out_dir>/<label>/gnn_variant_<label>.rds             network + outbreak statistics (all weeks)
#   <out_dir>/<label>/gnn_variant_<label>_community.rds   long community table incl. NMI / adjusted Rand
#   <out_dir>/<label>/gnn_variant_<label>_community_stability.rds   one row per week and method
run_gnn_variant <- function(movement_df, label, skip_existing = FALSE, n_cores = NULL){
  
  
  gnn_movement_statistics_function_variant(
    movement_df                 = movement_df,
    spatial_object              = NULL,        # movement_df is already filtered to the nodes
    time_iteration              = "week",
    poi_name                    = "poi_sw_id",
    home_name                   = "home_sw_id",
    spatial_identifier          = "sw_id",
    graph_weight                = "visitors",
    save_intermediate_path      = file.path(out_dir, label, "weekly"),
    save_combined_file_path     = file.path(out_dir, label),
    save_name                   = paste0("gnn_variant_", label, ".rds"),
    positives_df                = polio,       # week, sw_id, result_10
    outbreak_center_calculate   = "Yes",
    # polio has one binary (positive that week), so outbreak centers and positive
    # nodes are the same set
    outbreak_positive_variable  = "result_10",
    any_positive_variable       = "result_10",
    highly_connected_percentile = 0.90,
    community_seed              = 42,
    community_measures          = TRUE,
    n_cores                     = n_cores,
    skip_existing               = skip_existing,
    verbose                     = TRUE
  )
}

# Time invariant: network statistics + outbreak distances + community statistics
# (no stability: there is only one graph).
# Output for `label`:
#   <out_dir>/<label>/gnn_invariant_<label>.rds             network + outbreak statistics
#   <out_dir>/<label>/gnn_invariant_<label>_community.rds   long community table
run_gnn_invariant <- function(movement_df, label){
  
  dir.create(file.path(out_dir, label), showWarnings = FALSE, recursive = TRUE)
  
  gnn_network_statistics_function_invariant(
    movement_df                 = movement_df,
    spatial_object              = NULL,
    poi_name                    = "poi_sw_id",
    home_name                   = "home_sw_id",
    spatial_identifier          = "sw_id",
    graph_weight                = "visitors",
    positives_df                = polio_sum,   # sw_id, total_positives
    positive_variable           = "total_positives",
    outbreak_center_calculate   = "Yes",
    highly_connected_percentile = 0.90,
    community_seed              = 42,
    community_measures          = TRUE,
    save_path                   = file.path(out_dir, label,
                                            paste0("gnn_invariant_", label, ".rds")),
    save_community_path         = file.path(out_dir, label,
                                            paste0("gnn_invariant_", label, "_community.rds")),
    verbose                     = TRUE
  )
}

# -------------------------------------------------------
# All sampling sites datasets
# -------------------------------------------------------

# movement data for polio sites only

# Time invariant
nys_movement_avg_polio_only <- nys_movement_avg %>%
  filter(poi_sw_id %in% polio$sw_id) %>%
  filter(home_sw_id %in% polio$sw_id)

# Functions to process time invariant data
gnn_invariant_all <- run_gnn_invariant(nys_movement_avg_polio_only, label = "all")

# Time variant
nys_movement_polio_only <- nys_movement %>%
  filter(poi_sw_id %in% polio$sw_id) %>%
  filter(home_sw_id %in% polio$sw_id)

# Functions to process time variant data
gnn_variant_all <- run_gnn_variant(nys_movement_polio_only, label = "all")

# -------------------------------------------------------
# Polio sites with >= 10 sampling weeks datasets
# -------------------------------------------------------

# Time invariant
nys_movement_avg_polio_10 <- nys_movement_avg %>%
  filter(poi_sw_id %in% polio_10_sites$sw_id) %>%
  filter(home_sw_id %in% polio_10_sites$sw_id)

# Functions to process time invariant data
gnn_invariant_min10 <- run_gnn_invariant(nys_movement_avg_polio_10, label = "min10")

# Time variant
nys_movement_polio_10 <- nys_movement %>%
  filter(poi_sw_id %in% polio_10_sites$sw_id) %>%
  filter(home_sw_id %in% polio_10_sites$sw_id)

# Functions to process time variant data
gnn_variant_min10 <- run_gnn_variant(nys_movement_polio_10, label = "min10")

# -------------------------------------------------------
# Polio sites in the outbreak region only datasets
# -------------------------------------------------------

# Time invariant
nys_movement_avg_polio_metro <- nys_movement_avg %>%
  filter(poi_sw_id %in% polio_metro_sites$sw_id) %>%
  filter(home_sw_id %in% polio_metro_sites$sw_id)

# Functions to process time invariant data
gnn_invariant_metro <- run_gnn_invariant(nys_movement_avg_polio_metro, label = "metro")

# Time variant
nys_movement_polio_metro <- nys_movement %>%
  filter(poi_sw_id %in% polio_metro_sites$sw_id) %>%
  filter(home_sw_id %in% polio_metro_sites$sw_id)

# Functions to process time variant data
gnn_variant_metro <- run_gnn_variant(nys_movement_polio_metro, label = "metro")

# Failed weeks (if any) for each time variant run
lapply(list(all = gnn_variant_all, min10 = gnn_variant_min10, metro = gnn_variant_metro),
       function(x) attr(x, "failed_weeks"))