####
####
#### HUMAN MOVMEMENT AND POLIO OUTBREAK - FIGURE 4 OUTBREAK DISTANCE PANEL
####
####

# Author: Dustin T. Hill
# Date created: December 28, 2026
# Date updated: December 28, 2026

# Description: Panel figure with node influence, communities, community 
# influence, outbreak bridging, outbreak distance.

# Supplemental figure for label propagation communities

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
# Figure themes
# -------------------------
source("files/theme.R")

# -----------------------------
# Turn off spherical geometry
# -----------------------------

sf::sf_use_s2(FALSE)

# =====================
# Data load and prep
# =====================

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

# load all variant data (use the average over time)
all_network_stats <- readRDS(
  "../data/graph network statistics/all/gnn_variant_all.rds"
) 

all_network_stats_mean <- all_network_stats %>%
  group_by(sw_id) %>%
  summarize(
    mean_combined_influence = mean(outbreak_combined_influence, na.rm = TRUE),
    sum_oubreak_bridging = sum(outbreak_bridging_count, na.rm = TRUE),
    mean_oubreak_bfs_dist = mean(outbreak_bfs_dist, na.rm = TRUE),
    mean_outbreak_hops_weighted = mean(outbreak_centers_within_1_hops_weighted, na.rm = TRUE)
  ) %>%
  ungroup()

# all community data (time varying, use the average influcne over time, but the)
# time invriant communities
all_comm <- readRDS(
  "../data/graph network statistics/all/gnn_invariant_all_community.rds"
)

# filter for infomap
all_comm_info <- all_comm %>%
  filter(community_method == "community_infomap") %>%
  select(sw_id, community)

# mean of the time varying values
all_comm_variant <- readRDS(
  "../data/graph network statistics/all/gnn_variant_all_community.rds"
) %>%
  filter(community_method == "community_infomap") %>%
  mutate(combined_community_influence = comm_inflow_from_positives + comm_outflow_to_positives) %>%
  group_by(sw_id) %>%
  summarize(
    mean_community_infomap_influence = mean(combined_community_influence, na.rm = TRUE)
  ) %>%
  ungroup()

# NYS county boundaries
ny_counties <- counties(cb = TRUE, year = 2024,
                        state = "NY")


# sewershed metadata for wwtp coordinates
meta <- read.csv("../data/nys-wws-sewersheds.csv",
                 stringsAsFactors = FALSE)

# Using sewershed centroids because some wwtp coordinates overlap
ny_sewersheds <- st_read(
  paste0("C:\\Users\\dthill\\OneDrive - Syracuse University\\", 
         "Group-NY State Wastewater Surveillance Network - Documents\\", 
         "Modeling and Data\\Spatial data\\New York State Sewersheds\\", 
         "New York State Sewersheds.shp")) %>%
  janitor::clean_names()

sewer_pts <- ny_sewersheds %>%
  filter(method == "Influent") %>%
  filter(sw_id %in% polio$sw_id) %>%
  st_centroid() %>%
  st_transform(st_crs(ny_counties))   # make sure points and counties share a CRS

# join centroids to the all network stats/communities
dat <- left_join(
  sewer_pts, all_network_stats_mean, by = c("sw_id")
) %>%
  left_join(all_comm_info, by = c("sw_id")) %>%
  left_join(all_comm_variant, by = c("sw_id"))


# =====================
# Metro inset data
# =====================

metro_counties <- c("Bronx", "New York", "Queens", "Kings", "Richmond", 
                    "Westchester", "Nassau", "Suffolk", "Orange", "Rockland", 
                    "Sullivan", "Ulster", "Putnam")

metro_sf <- ny_counties %>%
  filter(NAME %in% metro_counties)

# only the sewershed points that fall inside the metro counties
dat_metro <- st_filter(dat, metro_sf)

# inset extent (with a small buffer) and a box to mark it on the main map
metro_bb <- st_bbox(metro_sf)
pad_x    <- 0.03 * (metro_bb["xmax"] - metro_bb["xmin"])
pad_y    <- 0.03 * (metro_bb["ymax"] - metro_bb["ymin"])
metro_xlim <- unname(c(metro_bb["xmin"] - pad_x, metro_bb["xmax"] + pad_x))
metro_ylim <- unname(c(metro_bb["ymin"] - pad_y, metro_bb["ymax"] + pad_y))

metro_box <- st_as_sfc(
  st_bbox(c(xmin = metro_xlim[1], xmax = metro_xlim[2],
            ymin = metro_ylim[1], ymax = metro_ylim[2]),
          crs = st_crs(ny_counties))
)


# =====================
# Panel builder
# =====================

# Shared theme tweaks so everything fits in an 8 x 6.5 in figure
theme_panel <- theme(
  plot.title        = element_text(size = 7, face = "bold", hjust = 0.5,
                                   margin = margin(b = 1)),
  plot.tag          = element_text(size = 10, face = "bold"),
  plot.tag.position = c(0.01, 0.99),
  plot.margin       = margin(2, 2, 2, 2),
  legend.title      = element_text(size = 5.5, face = "bold"),
  legend.text       = element_text(size = 5),
  legend.key.width  = unit(1.1, "cm"),
  legend.key.height = unit(0.15, "cm"),
  legend.margin     = margin(0, 0, 0, 0),
  legend.box.margin = margin(0, 0, 0, 0),
  legend.direction  = "horizontal",
  axis.text         = element_blank(),
  axis.ticks        = element_blank(),
  axis.title        = element_blank(),
  panel.grid        = element_blank()
)

make_panel <- function(var,
                       title,
                       legend_title,
                       palette,
                       reverse = FALSE,
                       tag,
                       legend = TRUE,
                       pt_size = 0.75,
                       inset_pt_size = 0.9,
                       pt_alpha = 0.85) {
  
  cols <- as.character(met.brewer(name = palette))
  if (reverse) cols <- rev(cols)
  
  # common colour limits so the inset and main map use an identical scale
  lims <- range(dat[[var]], na.rm = TRUE)
  
  col_scale <- scale_color_gradientn(
    colors = cols,
    limits = lims,
    name   = legend_title
  )
  
  # ---- main state map ----
  p_main <- ggplot() +
    geom_sf(data = ny_counties, fill = "white", color = "grey50",
            linewidth = 0.1) +
    geom_sf(data = dat,
            aes(color = .data[[var]]),
            size = pt_size, alpha = pt_alpha) +
    geom_sf(data = metro_box, fill = NA, color = "black", linewidth = 0.3) +
    col_scale +
    theme_dth_maps +
    theme_panel +
    theme(legend.position = "none") +
    labs(title = title, tag = tag)
  
  # ---- NYC metro inset (to the right) ----
  p_inset <- ggplot() +
    geom_sf(data = metro_sf, fill = "white", color = "grey50",
            linewidth = 0.15) +
    geom_sf(data = dat_metro,
            aes(color = .data[[var]]),
            size = inset_pt_size, alpha = pt_alpha) +
    coord_sf(xlim = metro_xlim, ylim = metro_ylim, expand = FALSE) +
    col_scale +
    theme_dth_maps +
    theme_panel +
    theme(panel.border = element_rect(color = "black", fill = NA,
                                      linewidth = 0.4),
          legend.position = if (legend) "bottom" else "none") +
    guides(color = guide_colorbar(title.position = "top",
                                  title.hjust = 0.5))
  
  # main map on the left, metro inset (+ legend) on the right
  p_main + p_inset + plot_layout(widths = c(1.5, 1))
}


# ---------------------------------------------
# Panel A - node level influence (combined)
# ---------------------------------------------
pA <- make_panel(
  var = "mean_combined_influence",
  title = "Node level outbreak influence",
  legend_title = "Influence",
  palette = "Hiroshige", reverse = TRUE,
  tag = "A"
)

# --------------------------------
# Panel B  - Infomap communities
# --------------------------------
pB <- make_panel(
  var = "community",
  title = "Infomap communities",
  legend_title = "Community",
  palette = "Demuth", reverse = FALSE,
  tag = "B",
  legend = FALSE,          # no legend, as in the original
  pt_size = 1.4, inset_pt_size = 1.6, pt_alpha = 0.7
)

# ---------------------------------------------
# Panel C - community oubreak combined influence
# ---------------------------------------------
pC <- make_panel(
  var = "mean_community_infomap_influence",
  title = "Community level outbreak influence",
  legend_title = "Influence",
  palette = "Hiroshige", reverse = TRUE,
  tag = "C"
)

# ---------------------------------------------
# Panel D - Outbreak bridging sum
# ---------------------------------------------
pD <- make_panel(
  var = "sum_oubreak_bridging",
  title = "Outbreak bridging",
  legend_title = "Bridging count",
  palette = "Hiroshige", reverse = TRUE,
  tag = "D"
)

# ---------------------------------------------
# Panel E - Oubreak distance (BFS)
# ---------------------------------------------
pE <- make_panel(
  var = "mean_oubreak_bfs_dist",
  title = "Outbreak breadth first search (distance)",
  legend_title = "BFS distance",
  palette = "Hiroshige", reverse = FALSE,   # not reversed, as in the original
  tag = "E"
)

# ---------------------------------------------
# Panel F - Outbreak hops
# ---------------------------------------------
pF <- make_panel(
  var = "mean_outbreak_hops_weighted",
  title = "Outbreaks within 1 hop (weighted)",
  legend_title = "Weighted hops",
  palette = "Hiroshige", reverse = TRUE,
  tag = "F"
)

# ---------------------------------------------
# Assemble 3 x 2 panel figure
# ---------------------------------------------
fig4 <- wrap_plots(pA, pB, pC, pD, pE, pF, ncol = 2, nrow = 3)

fig4

# ---------------------------------------------
# Save as TIFF (max 8 in wide x 6.5 in high)
# ---------------------------------------------

ggsave("figures and tables/Figure 4 - influence_communities.tiff",
       plot = fig4, device = "tiff",
       width = 8, height = 5.5, units = "in",
       dpi = 600, compression = "lzw", bg = "white")

# ====================================================================
# Supplemental figure - label propagation communities and influence
# ====================================================================
####
####
#### HUMAN MOVMEMENT AND POLIO OUTBREAK - SUPPLEMENTAL FIGURE
#### LABEL PROPAGATION COMMUNITIES AND INFLUENCE
####
####

# Author: Dustin T. Hill
# Date created: December 28, 2026
# Date updated: December 28, 2026

# Description: Two panel figure: (A) label propagation communities and
# (B) label propagation mean combined community influence. Same calculations
# and layout as the infomap panels in Figure 4.

# ------------------
# Packages
# ------------------

library(sf)
library(tidyr)
library(dplyr)
library(lubridate)
library(tigris)
library(patchwork)
library(MetBrewer)
library(ggplot2)

# -------------------------
# Figure themes
# -------------------------
source("files/theme.R")

# -----------------------------
# Turn off spherical geometry
# -----------------------------

sf::sf_use_s2(FALSE)

# =====================
# Data load and prep
# =====================

# Polio ww data (used to identify the sewersheds included in the analysis)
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

# all community data (time invariant communities)
all_comm <- readRDS(
  "../data/graph network statistics/all/gnn_invariant_all_community.rds"
)

# filter for label propagation
all_comm_lp <- all_comm %>%
  filter(community_method == "community_label_propagation") %>%
  select(sw_id, community)

# mean of the time varying values (same calculation as infomap)
all_comm_variant_lp <- readRDS(
  "../data/graph network statistics/all/gnn_variant_all_community.rds"
) %>%
  filter(community_method == "community_label_propagation") %>%
  mutate(combined_community_influence = comm_inflow_from_positives + comm_outflow_to_positives) %>%
  group_by(sw_id) %>%
  summarize(
    mean_community_lp_influence = mean(combined_community_influence, na.rm = TRUE)
  ) %>%
  ungroup()

# NYS county boundaries
ny_counties <- counties(cb = TRUE, year = 2024,
                        state = "NY")

# Using sewershed centroids because some wwtp coordinates overlap
ny_sewersheds <- st_read(
  paste0("C:\\Users\\dthill\\OneDrive - Syracuse University\\", 
         "Group-NY State Wastewater Surveillance Network - Documents\\", 
         "Modeling and Data\\Spatial data\\New York State Sewersheds\\", 
         "New York State Sewersheds.shp")) %>%
  janitor::clean_names()

sewer_pts <- ny_sewersheds %>%
  filter(method == "Influent") %>%
  filter(sw_id %in% polio$sw_id) %>%
  st_centroid() %>%
  st_transform(st_crs(ny_counties))   # make sure points and counties share a CRS

# join centroids to the label propagation communities/influence
dat <- sewer_pts %>%
  left_join(all_comm_lp, by = c("sw_id")) %>%
  left_join(all_comm_variant_lp, by = c("sw_id"))


# =====================
# Metro inset data
# =====================

metro_counties <- c("Bronx", "New York", "Queens", "Kings", "Richmond", 
                    "Westchester", "Nassau", "Suffolk", "Orange", "Rockland", 
                    "Sullivan", "Ulster", "Putnam")

metro_sf <- ny_counties %>%
  filter(NAME %in% metro_counties)

# only the sewershed points that fall inside the metro counties
dat_metro <- st_filter(dat, metro_sf)

# inset extent (with a small buffer) and a box to mark it on the main map
metro_bb <- st_bbox(metro_sf)
pad_x    <- 0.03 * (metro_bb["xmax"] - metro_bb["xmin"])
pad_y    <- 0.03 * (metro_bb["ymax"] - metro_bb["ymin"])
metro_xlim <- unname(c(metro_bb["xmin"] - pad_x, metro_bb["xmax"] + pad_x))
metro_ylim <- unname(c(metro_bb["ymin"] - pad_y, metro_bb["ymax"] + pad_y))

metro_box <- st_as_sfc(
  st_bbox(c(xmin = metro_xlim[1], xmax = metro_xlim[2],
            ymin = metro_ylim[1], ymax = metro_ylim[2]),
          crs = st_crs(ny_counties))
)


# =====================
# Panel builder
# =====================

# Shared theme tweaks so everything fits in the figure
theme_panel <- theme(
  plot.title        = element_text(size = 7, face = "bold", hjust = 0.5,
                                   margin = margin(b = 1)),
  plot.tag          = element_text(size = 10, face = "bold"),
  plot.tag.position = c(0.01, 0.99),
  plot.margin       = margin(2, 2, 2, 2),
  legend.title      = element_text(size = 5.5, face = "bold"),
  legend.text       = element_text(size = 5),
  legend.key.width  = unit(1.1, "cm"),
  legend.key.height = unit(0.15, "cm"),
  legend.margin     = margin(0, 0, 0, 0),
  legend.box.margin = margin(0, 0, 0, 0),
  legend.direction  = "horizontal",
  axis.text         = element_blank(),
  axis.ticks        = element_blank(),
  axis.title        = element_blank(),
  panel.grid        = element_blank()
)

make_panel <- function(var,
                       title,
                       legend_title,
                       palette,
                       reverse = FALSE,
                       tag,
                       legend = TRUE,
                       pt_size = 0.75,
                       inset_pt_size = 0.8,
                       pt_alpha = 0.85) {
  
  cols <- as.character(met.brewer(name = palette))
  if (reverse) cols <- rev(cols)
  
  # common colour limits so the inset and main map use an identical scale
  lims <- range(dat[[var]], na.rm = TRUE)
  
  col_scale <- scale_color_gradientn(
    colors = cols,
    limits = lims,
    name   = legend_title
  )
  
  # ---- main state map ----
  p_main <- ggplot() +
    geom_sf(data = ny_counties, fill = "white", color = "grey50",
            linewidth = 0.1) +
    geom_sf(data = dat,
            aes(color = .data[[var]]),
            size = pt_size, alpha = pt_alpha) +
    geom_sf(data = metro_box, fill = NA, color = "black", linewidth = 0.3) +
    col_scale +
    theme_dth_maps +
    theme_panel +
    theme(legend.position = "none") +
    labs(title = title, tag = tag)
  
  # ---- NYC metro inset (to the right) ----
  p_inset <- ggplot() +
    geom_sf(data = metro_sf, fill = "white", color = "grey50",
            linewidth = 0.15) +
    geom_sf(data = dat_metro,
            aes(color = .data[[var]]),
            size = inset_pt_size, alpha = pt_alpha) +
    coord_sf(xlim = metro_xlim, ylim = metro_ylim, expand = FALSE) +
    col_scale +
    theme_dth_maps +
    theme_panel +
    theme(panel.border = element_rect(color = "black", fill = NA,
                                      linewidth = 0.4),
          legend.position = if (legend) "bottom" else "none") +
    guides(color = guide_colorbar(title.position = "top",
                                  title.hjust = 0.5))
  
  # main map on the left, metro inset (+ legend) on the right
  p_main + p_inset + plot_layout(widths = c(1.5, 1))
}


# --------------------------------
# Panel A - Label propagation communities
# --------------------------------
pA <- make_panel(
  var = "community",
  title = "Label propagation communities",
  legend_title = "Community",
  palette = "Demuth", reverse = FALSE,
  tag = "A",
  legend = FALSE,          # no legend, as for the infomap communities
  pt_size = 0.75, inset_pt_size = 0.8, pt_alpha = 0.7
)

# ---------------------------------------------
# Panel B - Label propagation mean combined influence
# ---------------------------------------------
pB <- make_panel(
  var = "mean_community_lp_influence",
  title = "Label propagation community\noutbreak influence",
  legend_title = "Influence",
  palette = "Hiroshige", reverse = TRUE,
  tag = "B"
)

# ---------------------------------------------
# Assemble 1 x 2 panel figure
# ---------------------------------------------
figS <- wrap_plots(pA, pB, ncol = 2, nrow = 1)

figS

# ---------------------------------------------
# Save as TIFF (max 8 in wide x 6.5 in high)
# ---------------------------------------------

ggsave("figures and tables/Supplemental Figure - label_propagation_communities.tiff",
       plot = figS, device = "tiff",
       width = 8, height = 2.5, units = "in",
       dpi = 600, compression = "lzw", bg = "white")
