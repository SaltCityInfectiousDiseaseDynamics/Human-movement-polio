####
####
#### POLIO ANALYSIS
#### DESCRIPTIVE FIGURES AND TABLES
####
####

# Created December 1, 2026
# Updated December 23, 2026

# Author: Dustin T. Hill
# Written with the assistance of Claude AI.

# This script analyzes the polio outbreak in 2022 and 2023 in NY and tests if
# human movement variables are associated with polio positives.

# Human movement - polio: manuscript figures
#   Figure 1: WWTP sampling sites (time series + NYS map + zoomed downstate map)
#   Figure 2: Movement between sewersheds, WWTP size and vaccination (Red to Blue)
# Created 2026-12-21; updated 2026-12-22 for journal specs
#   (max 8 in wide x 6.5 in high, TIFF, all text 9-12 pt)
#
# =============================================================================

library(tidyverse)
library(lubridate)
library(sf)
library(tigris)
library(janitor)
library(MetBrewer)
library(patchwork)
library(scales)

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

# =============================================================================
# 0. SHARED SETTINGS
# =============================================================================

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

# metropolitan NY counties (where the outbreak happened)
polio_counties <- c("Bronx", "New York", "Queens", "Kings", "Richmond",
                    "Westchester", "Nassau", "Suffolk", "Orange", "Rockland",
                    "Sullivan", "Ulster", "Putnam")

# positive / negative colors (Figure 2 map and density/boxplots)
col_pos <- "brown1"
col_neg <- "dodgerblue"

# =============================================================================
# 1. SHARED DATA PREP
# =============================================================================

# ---- Polio wastewater data (weekly, by sewershed) ----
polio <- read.csv("../data/polio-data-weekly-summarized.csv",
                  stringsAsFactors = FALSE) %>%
  filter(week <= "2023-06-01") %>%
  mutate(result_10 = ifelse(weekly_positives > 0, 1, 0),
         week = ymd(week),
         week = floor_date(week, unit = "weeks", week_start = 7))

# Remove three sampling sites with missing movement data and few sampling weeks
missing_nodes <- c("36041NY0026484HCWWA",
                   "36045NY0030686JCWWL",
                   "36103NY0020168SCWW3")

polio <- polio %>%
  filter(!sw_id %in% missing_nodes) %>%
  filter(week <= "2023-03-30")                  # stop data after March 30, 2023

# positives per site
polio_sum <- polio %>%
  group_by(sw_id) %>%
  summarize(
    total_positives = sum(weekly_positives),
    n_samples = sum(samples, na.rm = TRUE),
    n_sample_weeks = length(unique(week)),
    .groups = "drop"
  )

# sites that ever tested positive
pos_ids <- polio %>% filter(result_10 == 1) %>% pull(sw_id) %>% unique()

# ---- Sewershed metadata ----
meta <- read.csv("../data/nys-wws-sewersheds.csv", stringsAsFactors = FALSE)

wwtp_size <- meta %>%
  select(sw_id, capacity_mgd) %>%
  distinct(sw_id, .keep_all = TRUE)

# ---- Vaccination data ----
vaccine <- read.csv("../data/2024-09-06_sewershed_polio_vaccine_rates.csv") %>%
  rename(sw_id = SW_ID) %>%
  select(sw_id, vaccine_rate = mean_polio_vaccination_rate)

# safeguard: if rates are stored as proportions (0-1), convert to percent
if (max(vaccine$vaccine_rate, na.rm = TRUE) <= 1) {
  vaccine <- vaccine %>% mutate(vaccine_rate = vaccine_rate * 100)
}

# ---- Movement data: time-invariant (historical average) connections ----
nys_movement_avg <- readRDS("../data/ny-patterns-plus_20220104_20231225.rds") %>%
  filter(visitors > 0) %>%                      # drop rows with 0 visitors
  group_by(poi_sw_id, home_sw_id) %>%
  summarize(visitors = mean(visitors, na.rm = TRUE), .groups = "drop")

# ---- Raw spatial data (transformed separately for each figure) ----
ny_counties_raw <- counties(cb = TRUE, year = 2024, state = "NY")

ny_sewersheds <- st_read(
  paste0("C:\\Users\\dthill\\OneDrive - Syracuse University\\",
         "Group-NY State Wastewater Surveillance Network - Documents\\",
         "Modeling and Data\\Spatial data\\New York State Sewersheds\\",
         "New York State Sewersheds.shp")) %>%
  janitor::clean_names()

# =============================================================================
# FIGURE 1: SAMPLING SITES
#   A samples over time | C NYS map
#   B positives         | D zoomed downstate map  (legend under C/D)
# =============================================================================

# ---- 1a. Spatial data in a projected CRS ----
map_crs <- 26918  # NAD83 / UTM zone 18N

ny_counties    <- st_transform(ny_counties_raw, map_crs)
metro_counties <- ny_counties %>% filter(NAME %in% polio_counties)

# EDIT THESE CUT POINTS to suit your data
size_breaks <- c(0, 1, 10, 50, Inf)
size_labels <- c("<1", "1\u2013<10", "10\u2013<50", "\u226550")

pos_breaks  <- c(-Inf, 0, 2, 9, Inf)
pos_labels  <- c("0", "1\u20132", "3\u20139", "\u226510")

# sewershed centroids with positives + plant size
sewer_pts <- ny_sewersheds %>%
  filter(sw_id %in% polio$sw_id) %>%
  st_transform(map_crs) %>%
  st_centroid() %>%
  left_join(polio_sum, by = "sw_id") %>%
  left_join(wwtp_size, by = "sw_id") %>%
  mutate(
    size_cat = cut(capacity_mgd, breaks = size_breaks, labels = size_labels,
                   right = FALSE, include.lowest = TRUE),
    pos_cat  = cut(total_positives, breaks = pos_breaks, labels = pos_labels,
                   right = TRUE)
  ) %>%
  arrange(pos_cat, desc(capacity_mgd))

# ---- 1b. Samples and positives over time (panels A and B) ----
samples_time <- polio %>%
  group_by(week) %>%
  summarize(
    total_positives = sum(weekly_positives),
    n_samples = sum(samples, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(positivity = total_positives / n_samples)

# Panel A: samples collected
samples_time_plot <- ggplot(data = samples_time) +
  geom_point(aes(x = week, y = n_samples), size = 1.5) +
  geom_line(aes(x = week, y = n_samples), linewidth = 0.4) +
  geom_vline(xintercept = as.Date("2022-04-17"), linewidth = 0.3) +
  geom_vline(xintercept = as.Date("2022-07-21"), linewidth = 0.3) +
  geom_label(aes(x = as.Date("2022-04-17"), y = 80),
             label = "First\ndetection in\nwastewater",
             fill = "white", size = label_mm) +
  geom_label(aes(x = as.Date("2022-07-21"), y = 160),
             label = "Case\ndiagnosed",
             fill = "white", size = label_mm) +
  scale_x_date(date_breaks = "3 months", date_labels = "%b\n%Y") +
  theme_dth_1 +
  theme_axes +
  labs(title = "Number of samples collected",
       x = "",
       y = "Number of samples")

# Panel B: polio positives
positivity_plot <- ggplot(data = samples_time) +
  geom_bar(aes(x = week, y = total_positives), fill = col_positive,
           position = "dodge", stat = "identity") +
  geom_vline(xintercept = as.Date("2022-04-17"), linewidth = 0.3) +
  geom_vline(xintercept = as.Date("2022-07-21"), linewidth = 0.3) +
  geom_label(aes(x = as.Date("2022-04-17"), y = 5),
             label = "First\ndetection in\nwastewater",
             fill = "white", size = label_mm) +
  geom_label(aes(x = as.Date("2022-07-21"), y = 9),
             label = "Case\ndiagnosed",
             fill = "white", size = label_mm) +
  scale_x_date(date_breaks = "3 months", date_labels = "%b\n%Y") +
  theme_dth_1 +
  theme_axes +
  labs(title = "Polio positives",
       x = "",
       y = "Number of positives")

# ---- 1c. Maps (panels C and D) ----
# shared scales (identical in both map panels so the legend collects)
pos_cols <- met.brewer("Hiroshige", n = 4, type = "continuous", direction = -1)
names(pos_cols) <- pos_labels

size_vals <- c(0.8, 1.6, 2.6, 4)      # reduced for the 8 x 6.5 in figure
names(size_vals) <- size_labels

scale_pos <- scale_color_manual(
  name = "Positive samples",
  values = pos_cols,
  drop = FALSE,
  guide = guide_legend(order = 1, nrow = 1, title.position = "left",
                       override.aes = list(size = 2.5, alpha = 1))
)

scale_siz <- scale_size_manual(
  name = "WWTP capacity (MGD)",
  values = size_vals,
  drop = FALSE,
  guide = guide_legend(order = 2, nrow = 1, title.position = "left",
                       override.aes = list(color = "grey30", alpha = 1))
)

# Panel C: all of NYS, box around polio counties, fixed point size, no border
bbox_poly <- st_as_sfc(st_bbox(metro_counties))

map_nys <- ggplot() +
  geom_sf(data = ny_counties, color = "grey60", fill = "white", linewidth = 0.15) +
  geom_sf(data = metro_counties, color = "grey30", fill = "white", linewidth = 0.25) +
  geom_sf(data = sewer_pts,
          aes(color = pos_cat),
          size = 1.1,          # change to taste
          alpha = 0.8) +
  geom_sf(data = bbox_poly, fill = NA, color = "black", linewidth = 0.5) +
  scale_pos +
  labs(title = "New York State polio sampling sites") +
  theme_dth_maps +
  theme(panel.border = element_blank(),
        plot.background = element_blank())

# Panel D: zoomed to polio counties, with border
bb   <- st_bbox(metro_counties)
pad  <- 0.03 * c(bb["xmax"] - bb["xmin"], bb["ymax"] - bb["ymin"])
xlim <- c(bb["xmin"] - pad[1], bb["xmax"] + pad[1])
ylim <- c(bb["ymin"] - pad[2], bb["ymax"] + pad[2])

map_zoom <- ggplot() +
  geom_sf(data = ny_counties, color = "grey60", fill = "white", linewidth = 0.15) +
  geom_sf(data = metro_counties, color = "grey30", fill = "white", linewidth = 0.25) +
  geom_sf(data = sewer_pts,
          aes(color = pos_cat, size = size_cat),
          alpha = 0.8) +
  scale_pos + scale_siz +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
  theme_dth_maps +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))+
  labs(title = "New York Metropolitan Region")

# ---- 1d. Final figure ----
# 13-row grid: C is shorter than D, A and B are equal in height.
# Letters follow the order the plots are added: A, B, C, D, then the legend (L).
# B extends into the legend row so its bottom lines up with the legend.
fig1_design <- "
AC
AC
AC
AC
AC
AD
BD
BD
BD
BD
BD
BD
BL
"

fig_1 <- samples_time_plot + positivity_plot + map_nys + map_zoom +
  guide_area() +
  plot_layout(design = fig1_design,
              widths = c(1, 1.4),
              heights = c(rep(1, 12), 1.6),
              guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme_fig_text &
  theme(legend.position = "bottom",
        legend.box = "vertical",
        legend.box.just = "center",
        legend.justification = "center",
        legend.margin = margin(0, 0, 0, 0),
        legend.spacing.y = unit(0, "pt"))

fig_1

ggsave("figures and tables/Figure 1.tiff", fig_1,
       width = fig_w, height = fig1_h, units = "in",
       dpi = fig_dpi, compression = "lzw", bg = "white")

# =============================================================================
# FIGURE 2: MOVEMENT BETWEEN SEWERSHEDS, WWTP SIZE AND VACCINATION
#   A map | B density (size) | D boxplot (size)
#         | C density (vacc) | E boxplot (vacc)   (legend under C and E)
# =============================================================================

# ---- 2a. Spatial data in lon/lat ----
# geom_curve() needs a geographic CRS, so Figure 2 stays in lon/lat (4326)
metro_counties_ll <- ny_counties_raw %>%
  st_transform(4326) %>%
  filter(NAME %in% polio_counties)

# sewershed centroids (some wwtp coordinates overlap) for downstate NY
metro_sewer_pts <- ny_sewersheds %>%
  st_transform(4326) %>%
  filter(method == "Influent",
         county %in% polio_counties,
         sw_id %in% polio$sw_id) %>%
  st_centroid() %>%
  mutate(
    polio_pos = factor(
      ifelse(sw_id %in% pos_ids, "Positive for polio", "Negative for polio"),
      levels = c("Negative for polio", "Positive for polio")),
    X = st_coordinates(geometry)[, 1],
    Y = st_coordinates(geometry)[, 2]
  )

pts_xy <- metro_sewer_pts %>% st_drop_geometry() %>% select(sw_id, X, Y)

# ---- 2b. Connections between downstate sewersheds ----
metro_ids <- metro_sewer_pts$sw_id

from_pos <- polio_sum %>% select(home_sw_id = sw_id, from_positives = total_positives)
to_pos   <- polio_sum %>% select(poi_sw_id  = sw_id, to_positives   = total_positives)

metro_movement <- nys_movement_avg %>%
  filter(poi_sw_id %in% metro_ids, home_sw_id %in% metro_ids) %>%
  left_join(from_pos, by = "home_sw_id") %>%
  left_join(to_pos,   by = "poi_sw_id") %>%
  mutate(
    connection_type = case_when(
      from_positives > 0  & to_positives > 0  ~ "Red to Red",
      from_positives > 0  & to_positives == 0 ~ "Red to Blue",
      from_positives == 0 & to_positives == 0 ~ "Blue to Blue",
      from_positives == 0 & to_positives > 0  ~ "Blue to Red"
    )
  )

# Map connections: top 10% of connections per home sewershed
metro_movement_top <- metro_movement %>%
  group_by(home_sw_id) %>%
  filter(visitors >= quantile(visitors, probs = 0.90)) %>%
  ungroup()

# helper: add from/to coordinates, drop self-links and bi-directional duplicates
make_curve_df <- function(mv) {
  mv %>%
    filter(home_sw_id != poi_sw_id) %>%
    left_join(rename(pts_xy, home_sw_id = sw_id, X_from = X, Y_from = Y),
              by = "home_sw_id") %>%
    left_join(rename(pts_xy, poi_sw_id = sw_id, X_to = X, Y_to = Y),
              by = "poi_sw_id") %>%
    mutate(pair = paste(pmin(home_sw_id, poi_sw_id),
                        pmax(home_sw_id, poi_sw_id), sep = "_")) %>%
    distinct(pair, .keep_all = TRUE)
}

curves_all <- make_curve_df(metro_movement_top)
curves_pos <- make_curve_df(metro_movement_top %>%
                              filter(home_sw_id %in% pos_ids))  # from positive sites

# ---- 2c. Panel A: map ----
map2 <- ggplot() +
  geom_sf(data = metro_counties_ll, fill = "white", color = "darkgrey",
          linewidth = 0.3) +
  geom_curve(data = curves_all,
             aes(x = X_from, y = Y_from, xend = X_to, yend = Y_to,
                 linewidth = visitors),
             color = "grey80") +
  geom_curve(data = curves_pos,
             aes(x = X_from, y = Y_from, xend = X_to, yend = Y_to,
                 linewidth = visitors),
             color = col_pos) +
  geom_sf(data = metro_sewer_pts, aes(color = polio_pos),
          size = 1.8, alpha = 0.6) +
  geom_sf(data = metro_sewer_pts %>% filter(polio_pos == "Positive for polio"),
          aes(color = polio_pos), size = 1.8) +
  scale_linewidth(range = c(0.2, 1.4),
                  labels = label_number(scale_cut = cut_short_scale()),
                  guide = guide_legend(order = 1, title.position = "top")) +
  scale_color_manual(
    values = c("Negative for polio" = col_neg, "Positive for polio" = col_pos),
    labels = c("Negative", "Positive"),
    name = "Wastewater detections",
    guide = guide_legend(order = 2, title.position = "top",
                         override.aes = list(size = 2.5, alpha = 1))) +
  labs(linewidth = "Travelers",
       title = "NYS travelers between sewersheds\n(top 10% of connections per sewershed)",
       caption = paste0("Red lines: travel from sites positive for polio\n",
                        "Grey lines: travel from sites negative for polio")) +
  theme_dth_maps +
  theme(legend.position = "bottom",
        legend.box = "horizontal",            # legends side by side
        legend.box.just = "top",
        legend.spacing.x = unit(10, "pt"),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
        plot.title = element_text(hjust = 0.5, size = pt_title,
                                  margin = margin(b = 2)),
        plot.caption = element_text(size = pt_legend, margin = margin(t = 2)),
        legend.text = element_text(size = pt_legend),
        legend.title = element_text(size = pt_legend),
        legend.background = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(3, "pt"),
        plot.margin = margin(3, 3, 3, 3))

# ---- 2d. Red-to-Blue data for panels B-E ----
# origin = positive sewershed, destination = negative sewershed
attrs <- wwtp_size %>% left_join(vaccine, by = "sw_id")

red_to_blue <- metro_movement %>%
  filter(connection_type == "Red to Blue") %>%
  left_join(attrs %>% select(home_sw_id = sw_id,
                             from_capacity = capacity_mgd,
                             from_vaccine  = vaccine_rate),
            by = "home_sw_id") %>%
  left_join(attrs %>% select(poi_sw_id = sw_id,
                             to_capacity = capacity_mgd,
                             to_vaccine  = vaccine_rate),
            by = "poi_sw_id")

role_levels <- c("Positive origin", "Negative destination")
role_cols   <- setNames(c(col_pos, col_neg), role_levels)

# long format: one row per connection end
to_long <- function(from, to, value_name) {
  bind_rows(tibble(role = role_levels[1], value = from),
            tibble(role = role_levels[2], value = to)) %>%
    filter(!is.na(value)) %>%
    mutate(role = factor(role, levels = role_levels)) %>%
    rename(!!value_name := value)
}

# short group labels (units are given in the axis titles)
cap_groups  <- c("0\u201325", "25\u2013100", "> 100")
vacc_groups <- c("< 60", "60\u201370", "> 70")

cap_long <- to_long(red_to_blue$from_capacity, red_to_blue$to_capacity,
                    "capacity_mgd") %>%
  mutate(size_group = cut(capacity_mgd,
                          breaks = c(0, 25, 100, Inf),
                          labels = cap_groups,
                          include.lowest = TRUE, right = TRUE))

vacc_long <- to_long(red_to_blue$from_vaccine, red_to_blue$to_vaccine,
                     "vaccine_rate") %>%
  mutate(vacc_group = cut(vaccine_rate,
                          breaks = c(-Inf, 60, 70, Inf),
                          labels = vacc_groups,
                          right = TRUE))

# ---- 2e. Panels B and C: density plots ----
# base_size scales theme_bw() text with rel(); every size is set explicitly
# so that no text falls below 9 pt
theme_panel <- theme_bw(base_size = 9) +
  theme(axis.text    = element_text(size = pt_axis_text),
        axis.title   = element_text(size = pt_axis_title),
        plot.title   = element_text(size = pt_title, face = "bold"),
        legend.text  = element_text(size = pt_legend),
        legend.title = element_text(size = pt_legend),
        legend.position = "bottom")

# Panel B: capacity density (legend lives on panel C)
dens_cap <- ggplot(cap_long, aes(x = capacity_mgd, fill = role)) +
  geom_density(alpha = 0.5, linewidth = 0.3) +
  scale_fill_manual(values = role_cols, name = "") +
  labs(x = "WWTP size (MGD)", y = "Density",
       title = "WWTP size") +
  theme_panel +
  theme(legend.position = "none")

# Panel C: vaccination rate density
dens_vacc <- ggplot(vacc_long, aes(x = vaccine_rate, fill = role)) +
  geom_density(alpha = 0.5, linewidth = 0.3) +
  scale_fill_manual(values = role_cols, name = "") +
  labs(x = "Vaccination rate (%)", y = "Density",
       title = "Polio vaccination rate") +
  theme_panel +
  theme(legend.direction = "horizontal") +
  guides(fill = guide_legend(nrow = 1))

# ---- 2f. Panels D and E: boxplots by group ----
box_cap <- ggplot(cap_long,
                  aes(x = size_group, y = capacity_mgd, fill = role)) +
  geom_boxplot(alpha = 0.5, linewidth = 0.3, outlier.size = 0.8,
               position = position_dodge2(preserve = "single")) +
  scale_fill_manual(values = role_cols, name = "") +
  labs(x = "Capacity group (MGD)", y = "WWTP size (MGD)",
       title = "WWTP size by group") +
  theme_panel +
  theme(legend.position = "none")

box_vacc <- ggplot(vacc_long,
                   aes(x = vacc_group, y = vaccine_rate, fill = role)) +
  geom_boxplot(alpha = 0.5, linewidth = 0.3, outlier.size = 0.8,
               position = position_dodge2(preserve = "single")) +
  scale_fill_manual(values = role_cols, name = "") +
  labs(x = "Rate group (%)", y = "Vaccination (%)",
       title = "Vaccination by group") +
  theme_panel +
  theme(legend.position = "none")

# ---- 2g. Final figure ----
# right-hand block: B, C (densities) | D, E (boxplots), legend under both columns
# plots are added in the order B, C, D, E, legend area
right_block <- dens_cap + dens_vacc + box_cap + box_vacc + guide_area() +
  plot_layout(design = "AC\nBD\nEE",
              heights = c(1, 1, 0.14),
              guides = "collect")

# wrap_elements() lets the fixed-aspect map keep its shape without forcing the
# right-hand block to match it (so B-E fill the full figure height)
fig_2 <- wrap_elements(full = map2) + right_block +
  plot_layout(widths = c(1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme_fig_text

fig_2

ggsave("figures and tables/Figure 2.tiff", fig_2,
       width = fig_w, height = fig2_h, units = "in",
       dpi = fig_dpi, compression = "lzw", bg = "white")
