# =============================================
# Association models, set 2: outbreak distance + community flow predictors
# (adjusted and unadjusted; all predictors and covariates standardized)
# =============================================

# Created December 29, 2026
# Updated December 29, 2026
# Author: Dustin T. Hill
# Written with the assistance of Claude AI

library(dplyr)
library(purrr)
library(tibble)
library(tidyr)
library(rsq)     # rsq()
library(MuMIn)   # QAIC()

# outbreak influence / distance variables in univariate adjusted and 
# unadjusted models
# plus the community ones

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


# ------------------------------------------------------------
# 1. Add infomap + label propagation community flows to dat
# ------------------------------------------------------------
# comm_tab = the long community table from the time-invariant run, i.e.
#   attr(df_gnn, "community_table")  or  readRDS(<save_community_path>)
# id_var   = the node id column in `dat` (the spatial_identifier, e.g. "sw_id")
id_var       <- "sw_id"
comm_methods <- c("community_infomap", "community_label_propagation")

comm_invariant <- readRDS(
  "../data/graph network statistics/all/gnn_invariant_all_community.rds"
)

comm_wide <- comm_invariant %>%
  filter(community_method %in% comm_methods) %>%
  select(name, community_method,
         comm_inflow_from_positives, comm_outflow_to_positives) %>%
  pivot_wider(
    names_from  = community_method,
    values_from = c(comm_inflow_from_positives, comm_outflow_to_positives),
    names_glue  = "{community_method}_{.value}"
  )
# new columns, e.g. community_infomap_comm_inflow_from_positives,
#                   community_label_propagation_comm_outflow_to_positives

dat2 <- dat %>%
  left_join(comm_wide, by = setNames("name", id_var))

# ------------------------------------------------------------
# 2. Predictors
# ------------------------------------------------------------

# excluding the ranks and  the distance since positive nodes get 
# rank/distance = 0, which means perfect separation

predictors2 <- c(
  # outbreak distance variables
  "Avg distance to\nall positive nodes"          = "avg_dist_all_positive_nodes",
  # community flows from/to positive-containing communities
  "Infomap\ninflow from\npositive communities"   = "community_infomap_comm_inflow_from_positives",
  "Infomap\noutflow to\npositive communities"    = "community_infomap_comm_outflow_to_positives",
  "Label prop.\ninflow from\npositive communities" = "community_label_propagation_comm_inflow_from_positives",
  "Label prop.\noutflow to\npositive communities"  = "community_label_propagation_comm_outflow_to_positives"
)

# Which predictors get log1p() before standardizing.
log_vars2 <- c("nearest_positive_dist_weighted", 
               "avg_dist_all_positive_nodes",
               "community_infomap_comm_inflow_from_positives",
               "community_infomap_comm_outflow_to_positives",
               "community_label_propagation_comm_inflow_from_positives",
               "community_label_propagation_comm_outflow_to_positives"
)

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

# ------------------------------------------------------------
# 3. Model data: transform, keep complete cases, z-score (outcome left as count)
# ------------------------------------------------------------

build_model_data <- function(var, covs, data, log_vars) {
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
# 4. Fit quasi-Poisson + Poisson (for QAIC) and summarise one model
# ------------------------------------------------------------
fit_one <- function(var, covs, data, log_vars) {
  md   <- build_model_data(var, covs, data, log_vars)
  term <- "predictor"
  rhs  <- paste(c(names(covs), term), collapse = " + ")
  f    <- as.formula(paste("total_positives ~", rhs))
  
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
# 5. Run all predictors and build the main table
# ------------------------------------------------------------
run_models <- function(predictors, log_vars, covariates, data) {
  results <- imap(predictors, function(var, label) {
    unadj <- fit_one(var, covs = character(0), data = data, log_vars = log_vars)
    adj   <- fit_one(var, covs = covariates,   data = data, log_vars = log_vars)
    list(label = label, unadj = unadj, adj = adj)
  })
  
  table <- map_dfr(results, function(r) {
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
  list(results = results, table = table)
}

out2         <- run_models(predictors2, log_vars2, covariates, dat2)
final_table2 <- out2$table
final_table2

# save 
# save it as a flextable
model_table_ft <- table_as_flex_function(
  dataframe = final_table2,
  title = "Table: Adjusted and unadjusted results for outbreak distance and flow variables and predicting polio positives"
)

# save
save_as_docx(fit_flextable_to_page(model_table_ft),
             path = c("figures and tables/Table 2 - Community bivariate models.docx"))

