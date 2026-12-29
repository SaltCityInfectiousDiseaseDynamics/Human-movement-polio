library(MetBrewer)
library(ggthemes)
library(ggplot2)

# diverging color palette
pal_diverging <- met.brewer(name = "Hiroshige")

# diverging scales, centered on a midpoint (default 0)
scale_fill_dth_div <- function(midpoint = 0, ...) {
  scale_fill_gradientn(
    colors = pal_diverging,
    rescaler = ~ scales::rescale_mid(.x, mid = midpoint),
    ...)
}

scale_color_dth_div <- function(midpoint = 0, ...) {
  scale_color_gradientn(
    colors = pal_diverging,
    rescaler = ~ scales::rescale_mid(.x, mid = midpoint),
    ...)
}

# sequential color palette
pal_sequential <- met.brewer(name = "Hokusai2")


# sequential scales for continuous variables
scale_fill_dth_seq <- function(...) {
  scale_fill_gradientn(colors = pal_sequential, ...)
}

scale_color_dth_seq <- function(...) {
  scale_color_gradientn(colors = pal_sequential, ...)
}

# categorical color palettes
pal_categorical <- tableau_color_pal(
  palette = "Tableau 20",
  type = "regular"
)(20)

# categorical dark shades only (every other color). 
# Use for groups with between 3 and 10 categories
pal_categorical_dark <- pal_categorical[seq(1, 20, by = 2)]

# bivariate categorical
col_biv_1 <- "#2b72d7"
col_biv_2 <- "#1e466e"

"#e76254"
"#1e466e"
"#f7aa58"
"#376795"
"brown1"
"#528fad"
"#aadce0"

"#72bcd5"
"#ef8a47"

# bivariate positive or negative response
col_positive <- "#e76254"
col_negative <- "#72bcd5"

# one off colors for categorical plots or other shapes

# brand colors
brand_cols <- c(
  syracuse_university_orange = "#f76900",
  white = "#ffffff",
  primary_blue = "#000e54",
  medium_orange = "#ff431b",
  light_orange = "#ff8e00",
  medium_blue = "#203299",
  light_blue = "#2b72d7",
  black = "#000000",
  medium_grey = "#707780",
  light_grey = "#adb3b8",
  dark_grey = "#404040",
  dark_orange = "#d74100"
)


# greys
greys <- c(
  light = "#adb3b8",
  mid = "grey40",
  dark = "#404040"
)
