####
####
#### POLIO ANALYSIS
#### SOCIAL NETWORK BIVARIATE MODELS
####
####

# Created December 23, 2026
# Updated December 28, 2026

# Author: Dustin T. Hill
# Written with the assistance of Claude AI.

# This script fits bivariate models with covariates for social network
# statistics predicting polio positivity in time invariant models


# ----------------------------------
# Packages
# ----------------------------------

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

# ----------------------------------
# functions
# ----------------------------------

source("files/flex_table.R")
source("files/theme.R")
source("files/palettes.R")

# -----------------------------
# Turn off spherical geometry
# -----------------------------

sf::sf_use_s2(FALSE)

# ================================ 
# Data load and prep
# ================================

# NYS county boundaries
ny_counties <- counties(cb = TRUE, year = 2024,
                        state = "NY")

# ----------------------------------
# Covariates
# ----------------------------------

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


# =========================================
# Social network statistics - descriptive
# =========================================

# -----------------------
# Add covariates
# -----------------------

# all movement data
all_network_stats <- readRDS(
  "../data/graph network statistics/all/gnn_invariant_all.rds"
)

# Merge polio positive data, vaccine data
dat <- left_join(all_network_stats,
                 polio_sum,
                 by = c("sw_id"))

# WWTP size
wwtp_size <- meta %>%
  select(sw_id, capacity_mgd)

dat <- left_join(dat, wwtp_size, by = c("sw_id"))

# SVI
svi <- read.csv("../data/Social vulnerability index/SVI_ny_sewers.csv") %>%
  janitor::clean_names()
dat <- left_join(dat, svi, by = c("sw_id"))

# vaccine data
vaccine <- read.csv(paste0("../data/", 
                           "2024-09-06_sewershed_polio_vaccine_rates.csv")) %>%
  rename(sw_id = SW_ID) %>%
  dplyr::select(
    sw_id, mean_polio_vaccination_rate,
    sewer_pop_unvaccinated
    
  )
dat <- left_join(dat, vaccine, by = c("sw_id"))

# Make the data spatial
# Using sewershed centroids because some wwtp coordinates overlap
ny_sewersheds <- st_read(
  paste0("C:\\Users\\dthill\\OneDrive - Syracuse University\\", 
         "Group-NY State Wastewater Surveillance Network - Documents\\", 
         "Modeling and Data\\Spatial data\\New York State Sewersheds\\", 
         "New York State Sewersheds.shp")) %>%
  janitor::clean_names()

# merge wwtp locations
dat_sf <- ny_sewersheds %>%
  filter(sw_id %in% dat$sw_id) %>%
  left_join(dat, by = c("sw_id")) %>%
  st_centroid()

# add positive indicator
dat_sf$positive_10 <- ifelse(
  dat_sf$total_positives > 0, 1, 0
)

# "Degree"                    = "degree",
# "Eigenvector"               = "eigenvector",
# "Betweenness"               = "betweenness",
# "Closeness"                 = "closeness",
# "Page rank"                 = "page_rank",
# "Coreness (k-core)"         = "coreness",
# "Eccentricity"              = "eccentricity",
# "Local efficiency"          = "local_efficiency",
# "Neighborhood connectivity" = "neighborhood_connectivity"

# -----------------
# Full panel
# -----------------

# named vector: label = column name
metrics <- c(
  "Degree\n(weighted)"         = "degree_weighted",
  "Degree\n(unweighted)"       = "degree_unweighted",
  "Eigenvector"               = "eigenvector",
  "Betweenness"               = "betweenness",
  "Closeness"                 = "closeness",
  "Page rank"                 = "page_rank",
  "Coreness (k-core)"         = "coreness",
  "Eccentricity"              = "eccentricity",
  "Local efficiency"          = "local_efficiency",
  "Neighborhood\nconnectivity\n(weighted)" = "neighborhood_connectivity",
  "Neighborhood\nconnectivity\n(unweighted)" = "neighborhood_connectivity_unweighted"
)

# rescale each metric to 0-1 so one color legend works for all panels
dat_sf_scaled <- dat_sf %>%
  mutate(across(all_of(unname(metrics)),
                ~ rescale(.x, to = c(0, 1)),
                .names = "{.col}_scaled"))

# function to build one plot
make_metric_plot <- function(label, col) {
  ggplot() +
    geom_sf(data = ny_counties, fill = "white", color = "grey50") +
    geom_sf(data = dat_sf_scaled,
            aes(
              color = .data[[paste0(col, "_scaled")]]),
            alpha = 0.7) +
    scale_color_gradientn(
      colors = rev(met.brewer(name = "Hiroshige")),
      limits = c(0, 1),
      name   = "Score (scaled 0-1)"
    ) +
    labs(title = label) +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size = 11))
}

# build all plots
plot_list <- Map(make_metric_plot, names(metrics), unname(metrics))

# combine into a 3-row x 4-column panel with one shared legend at the bottom
combined_plot <- wrap_plots(plot_list, ncol = 4) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &          # A, B, C, ... K
  theme(legend.position  = "bottom",
        legend.box       = "horizontal",
        legend.key.width = unit(1.5, "cm"),
        plot.tag         = element_text(size = 16, face = "bold"))

combined_plot

# save
ggsave("figures and tables/Supplemental figure - Social network statistics (descriptive panel).png",
       plot   = combined_plot,
       width  = 10, height = 7,
       units  = "in", dpi = 300)

# =============================================
# Association model - adjusted and unadjusted
# (all predictors and covariates standardized)
# =============================================

library(dplyr)
library(purrr)
library(tibble)
library(rsq)     # rsq()
library(MuMIn)   # QAIC()

# need to log transform some of the variables
hist(dat_sf$neighborhood_connectivity_unweighted)
hist(log(dat_sf$neighborhood_connectivity_unweighted))

# what to log
# degree_unweighted = no
# degree_weighted = yes
# eigenvector = no
# closness = no
# page_rank = no
# coreness = no
# eccentricity = yes
# local_efficiency = no
# neighborhood_connectivity = no
# neighborhood_connectivity = no

# ------------------------------------------------------------
# Setup
# ------------------------------------------------------------
predictors <- c(
  "Degree\n(weighted)"         = "degree_weighted",
  "Degree\n(unweighted)"       = "degree_unweighted",
  "Eigenvector"               = "eigenvector",
  "Betweenness"               = "betweenness",
  "Closeness"                 = "closeness",
  "Page rank"                 = "page_rank",
  "Coreness (k-core)"         = "coreness",
  "Eccentricity"              = "eccentricity",
  "Local efficiency"          = "local_efficiency",
  "Neighborhood\nconnectivity\n(weighted)" = "neighborhood_connectivity",
  "Neighborhood\nconnectivity\n(unweighted)" = "neighborhood_connectivity_unweighted"
)

# names = clean column names used in the model; values = expression evaluated in `dat`
covariates <- c(
  svi_average                 = "svi_average",
  mean_polio_vaccination_rate = "mean_polio_vaccination_rate",
  log_capacity_mgd            = "log(capacity_mgd)"
)

fmt <- function(x) sprintf("%.2f", x)

stars <- function(p) {
  dplyr::case_when(p < 0.001 ~ "***",
                   p < 0.01  ~ "**",
                   p < 0.05  ~ "*",
                   TRUE      ~ "")
}
# ---------------------------
# log transformation
# ---------------------------

# Variables to log-transform (log1p); all others enter untransformed.
# Every predictor is z-scored after this step either way.
log_vars <- c("degree_weighted", "eccentricity")

build_model_data <- function(var, covs, data) {
  x <- data[[var]]
  if (var %in% log_vars) x <- log1p(x)
  
  md <- tibble(total_positives = data$total_positives,
               predictor       = x)
  for (nm in names(covs)) {
    md[[nm]] <- eval(parse(text = covs[[nm]]), envir = data)
  }
  md <- md[complete.cases(md), ]
  md %>% mutate(across(-total_positives, ~ as.numeric(scale(.x))))
}


# ------------------------------------------------------------
# Fit quasi-Poisson + Poisson (for QAIC) and summarise one model
# ------------------------------------------------------------
fit_one <- function(var, covs, data) {
  md   <- build_model_data(var, covs, data)
  term <- "predictor"
  rhs  <- paste(c(names(covs), term), collapse = " + ")
  f    <- as.formula(paste("total_positives ~", rhs))
  
  # do.call embeds the formula and data in the call, so rsq()/QAIC() can refit safely
  m_quasi <- do.call("glm", list(formula = f, family = quasipoisson(), data = md))
  phi     <- summary(m_quasi)$dispersion
  m_pois  <- do.call("glm", list(formula = f, family = poisson(), data = md))
  qaic    <- MuMIn::QAIC(m_pois, chat = phi)
  
  cc <- as.data.frame(coef(summary(m_quasi)))
  cc$Term <- rownames(cc)
  rownames(cc) <- NULL
  
  key <- cc %>% filter(Term == term)
  est_se <- paste0(fmt(key$Estimate), " (", fmt(key[["Std. Error"]]), ")",
                   stars(key[["Pr(>|t|)"]]))
  
  list(
    summary = c(`Est (SE)` = est_se,
                N          = as.character(nobs(m_quasi)),
                Phi        = fmt(phi),
                R2         = fmt(rsq(m_quasi)),
                QAIC       = fmt(qaic)),
    full = cc %>%
      transmute(Term,
                Estimate = round(Estimate, 2),
                SE       = round(`Std. Error`, 2),
                t        = round(`t value`, 2),
                p        = ifelse(`Pr(>|t|)` < 0.01, "<0.01",
                                  fmt(`Pr(>|t|)`)))
  )
}

# ------------------------------------------------------------
# Loop over all predictors
# ------------------------------------------------------------
results <- imap(predictors, function(var, label) {
  unadj <- fit_one(var, covs = character(0), data = dat)
  adj   <- fit_one(var, covs = covariates,   data = dat)
  list(label = label, unadj = unadj, adj = adj)
})

# ------------------------------------------------------------
# Main table: one row per predictor
# ------------------------------------------------------------
final_table <- map_dfr(results, function(r) {
  u <- r$unadj$summary
  a <- r$adj$summary
  tibble(
    Predictor = r$label,
    `Unadj Est (SE)` = u["Est (SE)"], `Unadj N` = u["N"], `Unadj Phi` = u["Phi"],
    `Unadj R2` = u["R2"], `Unadj QAIC` = u["QAIC"],
    `Adj Est (SE)`   = a["Est (SE)"], `Adj N`   = a["N"], `Adj Phi`   = a["Phi"],
    `Adj R2`   = a["R2"],   `Adj QAIC`   = a["QAIC"]
  )
})

final_table

# save it as a flextable
model_table_ft <- table_as_flex_function(
  dataframe = final_table,
  title = "Adjusted and unadjusted results for social network statistics and predicting polio positives"
)

# add notes at the bottom of the table
model_table_ft <- model_table_ft %>%
  add_footer_lines(
    values = "Est (SE) = coefficient estimate (standard error) from quasi-Poisson regression. Stars indicate the p-value for the network statistic: * p < 0.05; ** p < 0.01; *** p < 0.001."
  ) %>%
  fontsize(part = "footer", size = 9) %>%
  italic(part = "footer", italic = TRUE) %>%
  align(part = "footer", align = "left")

model_table_ft

# save
save_as_docx(fit_flextable_to_page(model_table_ft),
             path = c("figures and tables/Table 1 - social network bivariate models.docx"))

# -------------------------------------------
# eccentricity and Closeness further explored
# -------------------------------------------

hist(log(dat$closeness))

# closeness and positives (highlight harriman, rockland, and NYC)
close_plot <- 
  ggplot(data = dat)+
  geom_point(aes(x = closeness, y = total_positives,
                 size = capacity_mgd,
                 color = total_positives),
             alpha = 0.7)+
  scale_color_gradientn(colors= rev(met.brewer(name = "Hiroshige")))+
  theme_bw() +
  geom_text(
    data = dat %>%
      filter(sw_id == "36071NY0027901ORWW5"), label = "Orange County",
    aes(x = closeness, y = total_positives),
    nudge_y = 0.5, nudge_x = -1
  )+
  geom_text(
    data = dat %>%
      filter(sw_id == "36087NY0031895RCWWF"), label = "Rockland County",
    aes(x = closeness, y = total_positives),
    nudge_y = 0.5, nudge_x = -0.89
  )+
  geom_text(
    data = dat %>%
      filter(sw_id == "36047NY0026204NYCWWG"), label = "New York City",
    aes(x = closeness, y = total_positives),
    nudge_y = 0.5, nudge_x = -0.85
  )+
  labs(x = "Closeness",
       y = "Number of positives",
       title = "Closeness and polio positives in wastewater",
       color = "Number of positives",
       size = "WWTP size (mgd)")+
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 12),
        legend.text = element_text(size = 12))

close_plot

# Eccentricity
hist(log(dat$eccentricity))

# eccentricity and positives (highlight harriman, rockland, and NYC)
e_plot <- 
  ggplot(data = dat)+
  geom_point(aes(x = eccentricity, y = total_positives,
                 size = capacity_mgd,
                 color = total_positives),
             alpha = 0.7)+
  scale_color_gradientn(colors= rev(met.brewer(name = "Hiroshige")))+
  theme_bw() +
  geom_text(
    data = dat %>%
      filter(sw_id == "36071NY0027901ORWW5"), label = "Orange County",
    aes(x = eccentricity, y = total_positives),
    nudge_y = 0.0005, nudge_x = 0.0001
  )+
  geom_text(
    data = dat %>%
      filter(sw_id == "36087NY0031895RCWWF"), label = "Rockland County",
    aes(x = eccentricity, y = total_positives),
    nudge_y = 0.0005, nudge_x = 0.0001
  )+
  geom_text(
    data = dat %>%
      filter(sw_id == "36047NY0026204NYCWWG"), label = "New York City",
    aes(x = eccentricity, y = total_positives),
    nudge_y = 0.0005, nudge_x = 0.0001
  )+
  labs(x = "Eccentricity",
       y = "Number of positives",
       title = "Eccentricity and polio positives in wastewater",
       color = "Number of positives",
       size = "WWTP size (mgd)")+
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 12),
        legend.text = element_text(size = 12))

e_plot

# Betweenness
hist(log(dat$betweenness))

# betweenness and positives (highlight harriman, rockland, and NYC)
b_plot <- 
  ggplot(data = dat)+
  geom_point(aes(x = betweenness, y = total_positives,
                 size = capacity_mgd,
                 color = total_positives))+
  scale_color_gradientn(colors= rev(met.brewer(name = "Hiroshige")))+
  theme_bw() +
  geom_text(
    data = dat %>%
      filter(sw_id == "36071NY0027901ORWW5"), label = "Orange County",
    aes(x = betweenness, y = total_positives),
    nudge_y = 0.5, nudge_x = -1
  )+
  geom_text(
    data = dat %>%
      filter(sw_id == "36087NY0031895RCWWF"), label = "Rockland County",
    aes(x = betweenness, y = total_positives),
    nudge_y = 0.5, nudge_x = -0.89
  )+
  geom_text(
    data = dat %>%
      filter(sw_id == "36047NY0026204NYCWWG"), label = "New York City",
    aes(x = betweenness, y = total_positives),
    nudge_y = 0.5, nudge_x = -0.85
  )+
  labs(x = "Betweenness",
       y = "Number of positives",
       title = "Betweenness and polio positives in wastewater",
       color = "Number of positives",
       size = "WWTP size (mgd)")+
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 12),
        legend.text = element_text(size = 12))

b_plot

ggarrange(close_plot,
          e_plot,
          nrow = 1,
          ncol = 2,
          labels = c("A", "B"),
          common.legend = TRUE,
          legend = "bottom")

# Save
png("../Figures and tables/polio-close and eccentricity plot.png",
    units = "in",
    width = 12, height = 6,
    res = 600)
ggarrange(close_plot,
          e_plot,
          nrow = 1,
          ncol = 2,
          labels = c("A", "B"),
          common.legend = TRUE,
          legend = "bottom")
dev.off()

# ==============================================
# Figure 3 - eccentricity / closeness plot
# ==============================================

library(dplyr)
library(ggplot2)
library(sf)
library(patchwork)
library(scales)
library(MetBrewer)

# ------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------
map_crs   <- 26918
nyc_names <- c("Bronx", "Kings", "Queens", "New York", "Richmond")
fig_w_in  <- 8
fig_h_in  <- 5

# inset placement (fractions of the NYS map extent)
inset_frac_w  <- 0.35
map_pad_right <- 0.2
inset_pad_x   <- 0.01
inset_y_frac  <- 0.30

# colours
if (!exists("col_pos")) col_pos <- "#C0392B"
if (!exists("col_neg")) col_neg <- "#2E6DA4"
status_cols <- c("Negative" = col_neg, "Positive" = col_pos)

# ------------------------------------------------------------------
# Data prep
# ------------------------------------------------------------------
ny_cty  <- st_transform(ny_counties, map_crs)
nyc_cty <- ny_cty %>% filter(NAME %in% nyc_names)

dat_plot <- dat_sf %>%
  st_transform(map_crs) %>%
  mutate(
    closeness_s    = rescale(closeness,    to = c(0, 1)),
    eccentricity_s = rescale(eccentricity, to = c(0, 1)),
    polio_status   = factor(ifelse(total_positives > 0, "Positive", "Negative"),
                            levels = c("Negative", "Positive"))
  )

dat_tab <- dat_plot %>% st_drop_geometry() %>% filter(!is.na(polio_status))

nys_bb <- as.numeric(st_bbox(ny_cty))   # xmin, ymin, xmax, ymax
nyc_bb <- as.numeric(st_bbox(nyc_cty))

# inset geometry (needs nys_bb and nyc_bb, so it goes here)
nys_dx <- nys_bb[3] - nys_bb[1]
nys_dy <- nys_bb[4] - nys_bb[2]

map_xlim <- c(nys_bb[1], nys_bb[3] + map_pad_right * nys_dx)

inset_w  <- inset_frac_w * nys_dx
inset_h  <- inset_w * (nyc_bb[4] - nyc_bb[2]) / (nyc_bb[3] - nyc_bb[1])
inset_x0 <- map_xlim[2] - inset_pad_x * nys_dx - inset_w
inset_y0 <- nys_bb[2] + inset_y_frac * nys_dy

# ------------------------------------------------------------------
# Panels A and B: maps with NYC inset
# ------------------------------------------------------------------
map_scale <- scale_color_gradientn(
  colors = rev(met.brewer(name = "Hiroshige")),
  limits = c(0, 1),
  name   = "Score (scaled 0-1)"
)

make_map <- function(var, title) {
  
  inset <- ggplot() +
    geom_sf(data = nyc_cty, fill = "white", color = "grey50", linewidth = 0.2) +
    geom_sf(data = dat_plot, aes(color = .data[[var]]), size = 1.1, alpha = 0.8) +
    scale_color_gradientn(colors = rev(met.brewer(name = "Hiroshige")),
                          limits = c(0, 1), guide = "none") +
    coord_sf(xlim = nyc_bb[c(1, 3)], ylim = nyc_bb[c(2, 4)],
             expand = FALSE, datum = NA) +
    theme_dth_maps +
    theme(plot.background = element_rect(fill = "white", colour = "black",
                                         linewidth = 0.4))
  
  ggplot() +
    geom_sf(data = ny_cty, fill = "white", color = "grey50", linewidth = 0.2) +
    geom_sf(data = dat_plot, aes(color = .data[[var]]), size = 0.8, alpha = 0.7) +
    # box showing the area enlarged in the inset
    annotate("rect", xmin = nyc_bb[1], xmax = nyc_bb[3],
             ymin = nyc_bb[2], ymax = nyc_bb[4],
             fill = NA, colour = "black", linewidth = 0.3) +
    annotation_custom(ggplotGrob(inset),
                      xmin = inset_x0, xmax = inset_x0 + inset_w,
                      ymin = inset_y0, ymax = inset_y0 + inset_h) +
    # inset title, sitting above the black border
    annotate("text",
             x = inset_x0 + inset_w / 2,
             y = inset_y0 + inset_h,
             label = "NYC", vjust = -0.4, size = 8 / .pt) +
    map_scale +
    coord_sf(xlim = map_xlim, ylim = nys_bb[c(2, 4)],
             expand = FALSE, datum = NA) +
    labs(title = title) +
    theme_dth_maps +
    theme(plot.title = element_text(hjust = 0.5, size = 8))
}

p_A <- make_map("closeness_s",    "Closeness")
p_B <- make_map("eccentricity_s", "Eccentricity")

# ------------------------------------------------------------------
# Panels C and D: boxplots by polio status
# ------------------------------------------------------------------
make_box <- function(var, ylab) {
  ggplot(dat_tab, aes(x = polio_status, y = .data[[var]], fill = polio_status)) +
    geom_boxplot(width = 0.6, linewidth = 0.3, outlier.size = 0.6, alpha = 0.8) +
    scale_fill_manual(values = status_cols, guide = "none") +
    scale_x_discrete(labels = c("Negative" = "Polio\nnegative",
                                "Positive" = "Polio\npositive")) +
    labs(x = NULL, y = ylab) +
    theme_dth_1+
    theme(
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 8)
    )
}

p_C <- make_box("closeness_s",    "Closeness (scaled 0-1)")
p_D <- make_box("eccentricity_s", "Eccentricity (scaled 0-1)")

# ------------------------------------------------------------------
# Panel E: scatterplot with Spearman rho
# ------------------------------------------------------------------
rho <- cor(dat_tab$closeness_s, dat_tab$eccentricity_s,
           method = "spearman", use = "complete.obs")

p_E <- ggplot(dat_tab, aes(x = closeness_s, y = eccentricity_s, color = polio_status)) +
  geom_point(size = 1.25, alpha = 0.7) +
  geom_point(data = dat_tab %>%
               filter(polio_status == "Positive"),
             aes(x = closeness_s, y = eccentricity_s, color = polio_status),
             size = 1.25, alpha = 0.7)+
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
           label = paste0("Spearman~rho==", sprintf("%.2f", rho)),
           parse = TRUE, size = 7 / .pt) +
  scale_color_manual(values = status_cols, guide = "none") +
  labs(x = "Closeness (scaled 0-1)", y = "Eccentricity (scaled 0-1)") +
  theme_dth_1+
  theme(
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 8)
  )

# ------------------------------------------------------------------
# Combine: A B E / C D E  (E spans both rows), one shared map legend
# ------------------------------------------------------------------
fig_design <- "
ABE
FFE
CDE
"

fig_closeness_ecc <- p_A + p_B + p_C + p_D + p_E + guide_area() +
  plot_layout(design  = fig_design,
              widths  = c(1, 1, 0.9),
              heights = c(1, 0.12, 1),
              guides  = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag          = element_text(size = 9, face = "bold"),
        legend.position   = "bottom",
        legend.key.width  = unit(1, "cm"),
        legend.key.height = unit(0.25, "cm"),
        legend.title      = element_text(size = 7),
        legend.text       = element_text(size = 6))

fig_closeness_ecc

ggsave("figures and tables/Figure 3 - Closeness and eccentricity panel.tiff",
       fig_closeness_ecc,
       width = fig_w_in, height = fig_h_in, units = "in",
       dpi = 300, compression = "lzw", bg = "white")
