####
####
#### POLIO ANALYSIS
#### CALCULATE GNN STATISTICS ON MOVEMENT DATA
####
####

# Created September 8, 2026
# Updated December 23, 2026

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

# =====================
# Data prep
# =====================

# -----------------------------
# Turn off spherical geometry
# -----------------------------

sf::sf_use_s2(FALSE)

# Using sewershed centroids because some wwtp coordinates overlap
ny_sewersheds <- st_read(
  paste0("C:\\Users\\dthill\\OneDrive - Syracuse University\\", 
         "Group-NY State Wastewater Surveillance Network - Documents\\", 
         "Modeling and Data\\Spatial data\\New York State Sewersheds\\", 
         "New York State Sewersheds.shp")) %>%
  janitor::clean_names()

# sewershed metadata for wwtp coordinates
meta <- read.csv("../data/nys-wws-sewersheds.csv",
                 stringsAsFactors = FALSE)

# size of plant
wwtp_size <- meta %>%
  select(sw_id, capacity_mgd)

# time-varying data frame (sw_id, week, + metric columns)
dat <- readRDS("../data/graph network statistics/all/gnn_variant_all.rds")
  

# merge wwtp locations
dat_sf <- ny_sewersheds %>%
  filter(sw_id %in% dat$sw_id) %>%
  left_join(dat, by = c("sw_id")) %>%
  st_centroid()

# NYS county boundaries
ny_counties <- counties(cb = TRUE, year = 2024,
                        state = "NY")

# =====================================
# Time varying descriptive figures
# =====================================

# ------------------------------------------------------------------
# Time-varying social network statistics: 3-panel descriptive plots
#   Panel 1: map of each sampling site's mean value across all weeks
#   Panel 2: histogram of all site-week values
#   Panel 3: weekly variance across sites (points + line)
# ------------------------------------------------------------------

# time-varying data frame (sw_id, week, + metric columns)
t <- readRDS("../data/graph network statistics/all/gnn_variant_all.rds")

dat <- t   # 't' masks base::t(), so work from a copy

# Truncate by study period
# dat <- dat %>%
#   filter(week >= "2022-03-01" & week <= "2023-03-30")

dat_sf <- left_join(dat_sf, wwtp_size, by = c("sw_id"))

# one row per site with its point geometry and size variable
# (dat_sf is your existing time-invariant sf object)
site_sf <- dat_sf %>%
  select(sw_id, capacity_mgd) %>%
  distinct(sw_id, .keep_all = TRUE)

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

# mean of each metric per sampling site across all weeks
site_means <- dat %>%
  group_by(sw_id) %>%
  summarise(across(all_of(unname(metrics)),
                   ~ mean(.x, na.rm = TRUE)),
            .groups = "drop")

# join means to the site points
means_sf <- site_sf %>%
  inner_join(site_means, by = "sw_id")

# weekly variance across sites for each metric
weekly_var <- dat %>%
  group_by(week) %>%
  summarise(across(all_of(unname(metrics)),
                   ~ var(.x, na.rm = TRUE)),
            .groups = "drop")

library(cowplot)

nyc <- c("Bronx", "New York", "Queens", "Kings", "Richmond")
nyc_sewers <- meta %>%
  filter(county %in% nyc)
nyc_sf <- ny_counties %>%
  filter(NAME %in% nyc)

# bounding box for nyc
nyc_bb <- st_as_sfc(st_bbox(nyc_sf))

# function to build the 3-panel figure for one metric
make_metric_panel <- function(label, col, squish_quantiles = c(0.01, 0.99)) {
  
  # color limits trimmed to quantiles so a few extreme sites
  # don't wash out the map (set squish_quantiles = c(0, 1) to disable)
  lims <- quantile(means_sf[[col]], squish_quantiles, na.rm = TRUE)
  
  # panel 1: map of each site's mean value over time
  p_map <- ggplot() +
    geom_sf(data = nyc_bb, color = "firebrick", fill = "transparent", size = 0.8)+
    geom_sf(data = ny_counties, fill = "white", color = "grey50") +
    geom_sf(data = means_sf,
            aes(
              color = .data[[col]]),
            alpha = 0.7,
            size = 2) +
    scale_color_gradientn(
      colors   = rev(met.brewer(name = "Hiroshige")),
      limits   = lims,
      oob      = scales::squish,
      na.value = "grey60",
      name     = paste0("Mean ", tolower(label))
    ) +
    scale_size_continuous(name = "WWTP size (MGD)",
                          range = c(2, 12)) +
    labs(title = "Site mean over time") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size = 11),
          legend.position = "bottom",
          legend.box = "horizontal",
          legend.key.width = unit(1.5, "cm"))
  
  # nyc inset
  nyc_inset <- 
    ggplot()+
    
    geom_sf(data = nyc_sf, fill = "white", color = "ivory4", alpha = 0.7, size = 0.5) +
    geom_sf(data = means_sf %>%
              filter(sw_id %in% nyc_sewers$sw_id),
            aes(
              color = .data[[col]]),
            alpha = 0.7,
            size = 3) +
    scale_color_gradientn(
      colors   = rev(met.brewer(name = "Hiroshige")),
      limits   = lims,
      oob      = scales::squish,
      na.value = "grey60",
      name     = paste0("Mean ", tolower(label))
    ) +
    xlab("") +
    ylab("") +
    theme_void() +
    theme(legend.position="right") +
    theme(
      plot.title = element_text(hjust = 0.5, size = 11),
      legend.position = "none",
      # the border color and thickness can be changed
      panel.background=element_rect(colour="firebrick", size = 1.2)
    )+
    labs(title = "New York City")
  
  # ADD AS INSET MAP
  gg_inset_map1 <- ggdraw() +
    draw_plot(p_map) +
    draw_plot(nyc_inset, 
              # position on the main plot
              x = 0.67, y = 0.3, 
              # size
              width = 0.3, height = 0.3)
  
  # panel 2: histogram of all site-week values
  p_hist <- ggplot(dat, aes(x = .data[[col]])) +
    geom_histogram(bins = 50, fill = "grey40", color = "white",
                   na.rm = TRUE) +
    labs(title = "Distribution of all values",
         x = label, y = "Count") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 11))
  
  # panel 3: weekly variance across sites
  p_var <- ggplot(weekly_var, aes(x = week, y = .data[[col]])) +
    geom_line(color = "grey40") +
    geom_point(color = "#2c7fb8", size = 1.8) +
    labs(title = "Variance by week",
         x = "Week", y = "Variance") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 11))+
    geom_vline(xintercept = as.Date("2022-03-01"))+
    geom_vline(xintercept = as.Date("2023-03-01"))
  
  # map on the left, histogram over time series on the right
  (gg_inset_map1 | (p_hist / p_var)) +
    plot_layout(widths = c(1.4, 1)) +
    plot_annotation(
      title = label,
      theme = theme(plot.title = element_text(hjust = 0.5, size = 14,
                                              face = "bold"))
    )
}

# build all figures
panel_list <- Map(make_metric_panel, names(metrics), unname(metrics))

# view one
panel_list[["Degree\n(weighted)"]]

# save one PNG per metric
for (nm in names(panel_list)) {
  # make a file-safe name: newlines -> spaces, drop parentheses
  nm_clean <- nm %>%
    gsub("\n", " ", .) %>%
    gsub("[()]", "", .) %>%
    trimws()
  
  file_nm <- paste0("../Figures and tables/Social network statistics over time - ",
                    nm_clean, ".png")
  ggsave(file_nm, panel_list[[nm]],
         width = 16, height = 7, units = "in", dpi = 300)
}



ggplot()+
  geom_point(data = means_sf,
             aes(x = betweenness, y = closeness))
ggplot()+
  geom_point(data = means_sf,
             aes(x = eccentricity, y = degree_unweighted))

corrplot::corrplot(data = means_sf,
                   corr = "pearson")

# ------------------------------------------------------------------
# Time-varying network statistics: correlations of site means + map panel
# Run AFTER time_varying_metric_panels.R (uses metrics, site_means,
# means_sf and ny_counties from that script)
# ------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(MetBrewer)
library(scales)

# one-line labels for axes (the plot titles can keep the line breaks)
metric_cols   <- unname(metrics)
metric_labels <- gsub("\n", " ", names(metrics))

# ------------------------------------------------------------------
# 1 + 2. Correlation plots (mean value per sampling site)
# ------------------------------------------------------------------

mean_mat <- site_means %>%
  select(all_of(metric_cols)) %>%
  as.data.frame()
colnames(mean_mat) <- metric_labels

# a metric with no variation across sites has an undefined correlation (NA)
const <- sapply(mean_mat, function(x) sd(x, na.rm = TRUE) == 0 || all(is.na(x)))
if (any(const)) {
  warning("No variation across sites (correlation = NA): ",
          paste(names(mean_mat)[const], collapse = ", "))
}

make_cor_plot <- function(method, title) {
  
  cor_mat <- suppressWarnings(
    cor(mean_mat, method = method, use = "pairwise.complete.obs")
  )
  
  cor_long <- as.data.frame(cor_mat) %>%
    mutate(var1 = rownames(cor_mat)) %>%
    pivot_longer(-var1, names_to = "var2", values_to = "r") %>%
    mutate(var1 = factor(var1, levels = metric_labels),
           var2 = factor(var2, levels = rev(metric_labels)))
  
  ggplot(cor_long, aes(x = var1, y = var2, fill = r)) +
    geom_tile(color = "white") +
    geom_text(aes(label = ifelse(is.na(r), "", sprintf("%.2f", r))),
              size = 3) +
    scale_fill_gradientn(
      colors   = rev(met.brewer(name = "Hiroshige")),
      limits   = c(-1, 1),
      na.value = "grey85",
      name     = paste0(title, "\ncorrelation")
    ) +
    scale_x_discrete(labels = scales::label_wrap(14), position = "bottom") +
    scale_y_discrete(labels = scales::label_wrap(22)) +
    labs(title = paste0(title, " correlation of site mean values"),
         x = NULL, y = NULL) +
    coord_fixed() +
    theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
            axis.text.y = element_text(size = 10),
            panel.grid  = element_blank(),
            plot.title  = element_text(hjust = 0.5, size = 14),
            plot.margin = margin(10, 20, 10, 10))
}

spearman_plot <- make_cor_plot("spearman", "Spearman")
pearson_plot  <- make_cor_plot("pearson",  "Pearson")

spearman_plot
pearson_plot

ggsave("../Figures and tables/Social network statistics over time - Spearman correlation.png",
       spearman_plot, width = 11, height = 9, units = "in", dpi = 300)
ggsave("../Figures and tables/Social network statistics over time - Pearson correlation.png",
       pearson_plot, width = 11, height = 9, units = "in", dpi = 300)

# ------------------------------------------------------------------
# 3. One panel figure of maps only (equal point size, shared legend)
# ------------------------------------------------------------------

# rescale each metric's site mean to 0-1 so one color legend works for all maps
means_sf_scaled <- means_sf %>%
  mutate(across(all_of(metric_cols),
                ~ rescale(.x, to = c(0, 1)),
                .names = "{.col}_scaled"))

make_map_only <- function(label, col) {
  ggplot() +
    geom_sf(data = ny_counties, fill = "white", color = "grey50") +
    geom_sf(data = means_sf_scaled,
            aes(color = .data[[paste0(col, "_scaled")]]),
            size = 3, alpha = 0.7) +
    scale_color_gradientn(
      colors = rev(met.brewer(name = "Hiroshige")),
      limits = c(0, 1),
      name   = "Mean score (scaled 0-1)"
    ) +
    labs(title = label) +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size = 11))
}

map_list <- Map(make_map_only, names(metrics), metric_cols)

maps_panel <- wrap_plots(map_list, ncol = 4) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.box = "horizontal",
        legend.key.width = unit(1.5, "cm"))

maps_panel

ggsave("../Figures and tables/Social network statistics over time - maps only.png",
       maps_panel, width = 16, height = 12, units = "in", dpi = 300)


# single comparisons (closeness and eccentricity)
ggplot(data = means_sf,
       aes(x = closeness, y = eccentricity))+
  geom_point()+
  ggpubr::stat_cor(method = "spearman",
                   cor.coef.name = "rho")+
  theme_bw()+
  labs(
    x = "Closeness",
    y = "Eccentricity"
  )

# degree weighted v unweighted
ggplot(data = means_sf,
       aes(x = degree_unweighted, y = log(degree_weighted)))+
  geom_point()+
  ggpubr::stat_cor(method = "spearman",
                   cor.coef.name = "rho")+
  theme_bw()+
  labs(
    x = "Degree (unweighted)",
    y = "log(Degree (weighted))"
  )

###################33

# ------------------------------------------------------------------
# Scatterplot matrix (facet grid) with Spearman rho for selected metrics
# Run AFTER time_varying_metric_panels.R (uses metrics and site_means,
# the mean value of each metric per sw_id)
# ------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(ggplot2)

# ------------------------------------------------------------------
# CHOOSE THE METRICS HERE (column names; see unname(metrics) for options)
# ------------------------------------------------------------------
selected_metrics <- c("degree_unweighted", "closeness", "betweenness")

# optional: metrics to show on a log10 axis (values must be > 0).
# Spearman rho is unchanged by this because it only uses ranks.
log10_metrics <- character(0)     # e.g. c("betweenness")

make_scatter_matrix <- function(selected      = selected_metrics,
                                data          = site_means,
                                log10_vars    = log10_metrics,
                                point_color   = "#2c7fb8",
                                point_size    = 1.8,
                                point_alpha   = 0.6) {
  
  if (!all(selected %in% names(data))) {
    stop("Not in the data: ",
         paste(setdiff(selected, names(data)), collapse = ", "))
  }
  if (length(selected) < 2) stop("Select at least 2 metrics.")
  
  # one-line display labels from the `metrics` vector (fall back to column name)
  lab_lookup <- setNames(gsub("\n", " ", names(metrics)), unname(metrics))
  lab_of <- function(cols) {
    out <- unname(lab_lookup[cols])
    ifelse(is.na(out), cols, out)
  }
  lab_levels <- lab_of(selected)
  
  # values used for plotting (optionally log10)
  d <- data[, c("sw_id", selected)]
  for (v in intersect(log10_vars, selected)) {
    if (any(d[[v]] <= 0, na.rm = TRUE)) {
      warning(v, " has values <= 0; log10 gives NA/-Inf for those sites.")
    }
    d[[v]] <- log10(d[[v]])
  }
  axis_lab <- ifelse(selected %in% log10_vars,
                     paste0("log10 ", lab_levels), lab_levels)
  
  # all ordered pairs (row variable y, column variable x)
  pairs <- expand.grid(i = seq_along(selected), j = seq_along(selected))
  
  # scatter data: lower triangle only (row index > column index)
  scatter_df <- pairs %>%
    filter(i > j) %>%
    rowwise() %>%
    do({
      data.frame(sw_id  = d$sw_id,
                 x      = d[[selected[.$j]]],
                 y      = d[[selected[.$i]]],
                 x_var  = lab_levels[.$j],
                 y_var  = lab_levels[.$i],
                 stringsAsFactors = FALSE)
    }) %>%
    ungroup()
  
  # panel centers (for text), from each variable's range
  rng <- lapply(selected, function(v) range(d[[v]][is.finite(d[[v]])], na.rm = TRUE))
  mid <- sapply(rng, mean)
  
  # text data: rho in the upper triangle, variable name on the diagonal
  text_df <- pairs %>%
    filter(i <= j) %>%
    rowwise() %>%
    mutate(
      x_var = lab_levels[j],
      y_var = lab_levels[i],
      x     = mid[j],
      y     = mid[i],
      label = if (i == j) {
        axis_lab[i]
      } else {
        ok  <- is.finite(d[[selected[i]]]) & is.finite(d[[selected[j]]])
        rho <- suppressWarnings(
          cor(d[[selected[j]]][ok], d[[selected[i]]][ok], method = "spearman")
        )
        paste0("Spearman \u03c1\n", sprintf("%.2f", rho), "\n(n = ", sum(ok), ")")
      },
      is_diag = (i == j)
    ) %>%
    ungroup()
  
  scatter_df$x_var <- factor(scatter_df$x_var, levels = lab_levels)
  scatter_df$y_var <- factor(scatter_df$y_var, levels = lab_levels)
  text_df$x_var    <- factor(text_df$x_var,    levels = lab_levels)
  text_df$y_var    <- factor(text_df$y_var,    levels = lab_levels)
  
  ggplot() +
    geom_point(data = scatter_df, aes(x = x, y = y),
               color = point_color, size = point_size, alpha = point_alpha,
               na.rm = TRUE) +
    geom_text(data = filter(text_df, !is_diag),
              aes(x = x, y = y, label = label), size = 5) +
    geom_text(data = filter(text_df, is_diag),
              aes(x = x, y = y, label = label),
              size = 5, fontface = "bold") +
    facet_grid(y_var ~ x_var, scales = "free", switch = "both") +
    labs(x = NULL, y = NULL,
         title = "Relationships among site mean network statistics") +
    theme_bw(base_size = 13) +
    theme(strip.background = element_blank(),
          strip.text       = element_blank(),
          panel.grid.minor = element_blank(),
          plot.title       = element_text(hjust = 0.5, size = 14))
}

scatter_matrix <- make_scatter_matrix()
scatter_matrix

ggsave("../Figures and tables/Social network statistics over time - scatter matrix.png",
       scatter_matrix, width = 9, height = 8, units = "in", dpi = 300)

# other selections, for example:
# make_scatter_matrix(c("closeness", "coreness", "page_rank", "eigenvector"))
# make_scatter_matrix(selected_metrics, log10_vars = "betweenness")

# =========================
# ggpubr version
# ========================

# ------------------------------------------------------------------
# Pairwise scatterplots with Spearman rho (ggpubr::stat_cor) for selected metrics
# One panel per pair of metrics (3 metrics -> 3 panels)
# Run AFTER time_varying_metric_panels.R (uses metrics and site_means,
# the mean value of each metric per sw_id)
# ------------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(ggpubr)
library(patchwork)

# ------------------------------------------------------------------
# CHOOSE THE METRICS HERE (column names; see unname(metrics) for options)
# ------------------------------------------------------------------
selected_metrics <- c("degree_unweighted", "closeness", "betweenness")

# optional: metrics to show on a log10 axis (values must be > 0).
# Spearman rho is unchanged by this because it only uses ranks.
log10_metrics <- character(0)     # e.g. c("betweenness")

make_scatter_panels <- function(selected    = selected_metrics,
                                data        = site_means,
                                log10_vars  = log10_metrics,
                                add_smooth  = FALSE,   # TRUE adds a loess line
                                ncol        = NULL,    # default: all panels in one row
                                point_color = "#2c7fb8",
                                point_size  = 2,
                                point_alpha = 0.6) {
  
  if (!all(selected %in% names(data))) {
    stop("Not in the data: ",
         paste(setdiff(selected, names(data)), collapse = ", "))
  }
  if (length(selected) < 2) stop("Select at least 2 metrics.")
  
  # one-line display labels from the `metrics` vector (fall back to column name)
  lab_lookup <- setNames(gsub("\n", " ", names(metrics)), unname(metrics))
  axis_label <- function(col) {
    lab <- unname(lab_lookup[col])
    if (is.na(lab)) lab <- col
    if (col %in% log10_vars) lab <- paste0("log10 ", lab)
    lab
  }
  
  # values used for plotting (optionally log10)
  d <- data[, c("sw_id", selected)]
  for (v in intersect(log10_vars, selected)) {
    if (any(d[[v]] <= 0, na.rm = TRUE)) {
      warning(v, " has values <= 0; log10 gives NA/-Inf for those sites.")
    }
    d[[v]] <- log10(d[[v]])
    d[[v]][is.infinite(d[[v]])] <- NA
  }
  
  # one plot per pair of metrics
  pair_mat  <- combn(selected, 2)
  plot_list <- lapply(seq_len(ncol(pair_mat)), function(k) {
    xv <- pair_mat[1, k]
    yv <- pair_mat[2, k]
    
    p <- ggplot(d, aes(x = .data[[xv]], y = .data[[yv]])) +
      geom_point(color = point_color, size = point_size, alpha = point_alpha,
                 na.rm = TRUE)
    
    if (add_smooth) {
      p <- p + geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                           color = "grey30", linewidth = 0.8, na.rm = TRUE)
    }
    
    p +
      ggpubr::stat_cor(method        = "spearman",
                       cor.coef.name = "rho",
                       label.x.npc   = "left",
                       label.y.npc   = "top",
                       size          = 5) +
      labs(x = axis_label(xv), y = axis_label(yv)) +
      theme_bw(base_size = 13) +
      theme(panel.grid.minor = element_blank())
  })
  
  wrap_plots(plot_list, ncol = ifelse(is.null(ncol), length(plot_list), ncol)) +
    plot_annotation(
      title = "Relationships among site mean network statistics",
      theme = theme(plot.title = element_text(hjust = 0.5, size = 14))
    )
}

scatter_panels <- make_scatter_panels()
scatter_panels

ggsave("../Figures and tables/Social network statistics over time - scatter panels.png",
       scatter_panels, width = 15, height = 5.5, units = "in", dpi = 300)

# other selections, for example:
# make_scatter_panels(c("closeness", "coreness", "page_rank", "eigenvector"), ncol = 3)
# make_scatter_panels(selected_metrics, log10_vars = "betweenness", add_smooth = TRUE)