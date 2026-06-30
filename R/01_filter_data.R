# 01_filter_data.R
#
# Author: Bob Verity
# Date: 2026-04-20
#
# Inputs:
# - STAVE data object downloaded from:
#   https://raw.githubusercontent.com/IDEELResearch/scrub/2d85d02/analysis/data-out/stave_data_2026.03.17.rds
# - Africa admin0 shapefile: data_raw/sf_admin0_africa.rds
#
# Outputs:
# - data_clean/prev_675V.rds, prev_561H.rds, prev_622I.rds
# - data_clean/sf_675V.rds, sf_561H.rds, sf_622I.rds
# - outputs/<marker>/figures/data.png  for 675V, 561H, 622I
#
# Purpose:
# Download a fixed version of the STAVE dataset from GitHub, extract prevalence
# estimates for the K13 markers 675V, 561H, and 622I from 2010 onwards, restrict
# observations to predefined geographic bounding boxes, crop and simplify the
# Africa admin0 shapefile to matching regions, and generate faceted spatial plots
# of marker prevalence in two-year time intervals.
#
# Notes:
# - The input dataset is pinned to a specific GitHub commit to ensure reproducibility.
# - The admin0 shapefile is validated and simplified before plotting to improve
#   rendering speed.
#
# ------------------------------------------------------------------

#remotes::install_github("mrc-ide/STAVE@v2.0.2")
library(STAVE)
library(tidyverse)
library(here)
library(sf)

# Disable S2 spherical geometry before all sf operations so that countries with
# complex boundaries (notably Sudan) are not dropped by st_crop.
old_s2 <- sf::sf_use_s2(FALSE)

# download version of data tied to specific commit
u <- "https://raw.githubusercontent.com/IDEELResearch/scrub/2d85d02/analysis/data-out/stave_data_2026.03.17.rds"
tmp <- tempfile(fileext = ".rds")
download.file(u, tmp, mode = "wb")
dat <- readRDS(tmp)

# read in shapefile for Africa admin0
sf_admin0 <- readRDS(here("data_raw", "sf_admin0_africa.rds")) |>
  sf::st_make_valid() |>
  sf::st_transform(3857) |>        # project to metres (Web Mercator)
  sf::st_simplify(dTolerance = 1e3) |>  # 10 km tolerance
  sf::st_transform(4326)           # back to lon/lat

# define target windows for each marker
bb_675V <- list(lon = c(28, 38),
                lat = c(-1, 6))

bb_561H <- list(lon = c(27, 33),
                lat = c(-5, 1))

bb_622I <- list(lon = c(30, 45),
                lat = c(4, 18))

# filter shapefile to regions
sf::st_crs(sf_admin0)

sf_675V <- sf::st_crop(
  sf_admin0,
  xmin = bb_675V$lon[1],
  xmax = bb_675V$lon[2],
  ymin = bb_675V$lat[1],
  ymax = bb_675V$lat[2]
)

sf_561H <- sf::st_crop(
  sf_admin0,
  xmin = bb_561H$lon[1],
  xmax = bb_561H$lon[2],
  ymin = bb_561H$lat[1],
  ymax = bb_561H$lat[2]
)

sf_622I <- sf::st_crop(
  sf_admin0,
  xmin = bb_622I$lon[1],
  xmax = bb_622I$lon[2],
  ymin = bb_622I$lat[1],
  ymax = bb_622I$lat[2]
)

# calculate prevalence of target markers and filter to target windows
prev_675V <- dat$get_prevalence(target_variant = "k13:675:V", return_full = FALSE) |>
  filter(collection_day >= as.Date("2010-01-01")) |>
  filter(longitude >= bb_675V$lon[1],
         longitude <= bb_675V$lon[2],
         latitude >= bb_675V$lat[1],
         latitude <= bb_675V$lat[2])

prev_561H <- dat$get_prevalence(target_variant = "k13:561:H", return_full = FALSE) |>
  filter(collection_day >= as.Date("2010-01-01")) |>
  filter(longitude >= bb_561H$lon[1],
         longitude <= bb_561H$lon[2],
         latitude >= bb_561H$lat[1],
         latitude <= bb_561H$lat[2])

prev_622I <- dat$get_prevalence(target_variant = "k13:622:I", return_full = FALSE) |>
  filter(collection_day >= as.Date("2010-01-01")) |>
  filter(longitude >= bb_622I$lon[1],
         longitude <= bb_622I$lon[2],
         latitude >= bb_622I$lat[1],
         latitude <= bb_622I$lat[2])

# save filtered data and shapefiles for downstream scripts
saveRDS(prev_675V, here("data_clean", "prev_675V.rds"))
saveRDS(prev_561H, here("data_clean", "prev_561H.rds"))
saveRDS(prev_622I, here("data_clean", "prev_622I.rds"))
saveRDS(sf_675V,   here("data_clean", "sf_675V.rds"))
saveRDS(sf_561H,   here("data_clean", "sf_561H.rds"))
saveRDS(sf_622I,   here("data_clean", "sf_622I.rds"))

# plot data

prev_675V |>
  arrange(prevalence) |>
  mutate(time_group = cut(collection_day,
         breaks = seq(from = as.Date("2010-01-01"), to = as.Date("2026-01-01"), by = "1 year"))) |>
  ggplot() + theme_bw() +
  geom_sf(data = sf_675V, fill = "black", colour = grey(0.3), linewidth = 0.3) +
  geom_point(aes(x = longitude, y = latitude, colour = prevalence), pch = 20, size = 3) +
  coord_sf(expand = FALSE) +
  scale_color_viridis_c(limits = c(0, NA)) +
  facet_wrap(~time_group) +
  ggtitle("K13 675V")

dir.create(here("outputs", "675V", "figures"), recursive = TRUE, showWarnings = FALSE)
ggsave(here("outputs", "675V", "figures", "data.png"))

prev_561H |>
  arrange(prevalence) |>
  mutate(time_group = cut(collection_day,
         breaks = seq(from = as.Date("2010-01-01"), to = as.Date("2026-01-01"), by = "1 year"))) |>
  ggplot() + theme_bw() +
  geom_sf(data = sf_561H, fill = "black", colour = grey(0.3), linewidth = 0.3) +
  geom_point(aes(x = longitude, y = latitude, colour = prevalence), pch = 20, size = 3) +
  coord_sf(expand = FALSE) +
  scale_color_viridis_c(limits = c(0, NA)) +
  facet_wrap(~time_group) +
  ggtitle("K13 561H")

dir.create(here("outputs", "561H", "figures"), recursive = TRUE, showWarnings = FALSE)
ggsave(here("outputs", "561H", "figures", "data.png"))

prev_622I |>
  arrange(prevalence) |>
  mutate(time_group = cut(collection_day,
         breaks = seq(from = as.Date("2010-01-01"), to = as.Date("2026-01-01"), by = "1 year"))) |>
  ggplot() + theme_bw() +
  geom_sf(data = sf_622I, fill = "black", colour = grey(0.3), linewidth = 0.3) +
  geom_point(aes(x = longitude, y = latitude, colour = prevalence), pch = 20, size = 3) +
  coord_sf(expand = FALSE) +
  scale_color_viridis_c(limits = c(0, NA)) +
  facet_wrap(~time_group) +
  ggtitle("K13 622I")

dir.create(here("outputs", "622I", "figures"), recursive = TRUE, showWarnings = FALSE)
ggsave(here("outputs", "622I", "figures", "data.png"))
