# marker_config.R  — shared per-marker configuration for the analysis pipeline.
#
# Source this after library(here). The marker is taken from the first command-
# line argument (e.g. `Rscript R/03_predict.R 675V`), defaulting to 622I.
#
#   marker <- get_marker()
#   bb     <- marker_bbox[[marker]]
#   n_yrs  <- n_years_for(dat)          # data-driven temporal extent

get_marker <- function(default = "622I") {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) >= 1 && nzchar(a[1])) a[1] else default
}

# Prediction-grid bounding boxes (cover each marker's data + a margin).
marker_bbox <- list(
  "622I" = c(lon_min = 30, lon_max = 45, lat_min =  4, lat_max = 18),
  "675V" = c(lon_min = 28, lon_max = 38, lat_min = -1, lat_max =  6),
  "561H" = c(lon_min = 27, lon_max = 33, lat_min = -5, lat_max =  1)
)

# Number of annual steps (1 = 2010), derived from the data's date range.
n_years_for <- function(dat, ref_date = as.Date("2010-01-01")) {
  t_years <- as.numeric(dat$collection_day - ref_date) / 365.25
  max(as.integer(floor(t_years)) + 1L)
}
