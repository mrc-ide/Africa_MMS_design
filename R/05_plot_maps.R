# 05_plot_maps.R
#
# Author: Bob Verity
# Date: 2026-06-20
#
# Reused across markers via the command-line argument (e.g.
# `Rscript R/05_plot_maps.R 622I`).
#
# Inputs (for marker <marker>, e.g. 622I):
#   outputs/<marker>/predictions/pred_<model_id>.rds  (from R/03_predict.R)
#   outputs/<marker>/comparison/model_comparison.rds   (from R/04_compare.R)
#   data_clean/prev_<marker>.rds
#   data_clean/sf_<marker>.rds
#
# Outputs (per model in outputs/<marker>/figures/maps/<model_id>/):
#   mean_panel.png     — posterior mean prevalence map
#   moe_panel.png      — margin of error (95% CI width) map
#   sd_panel.png       — posterior SD map
#   exceed1_panel.png  — P(prevalence > 1%) map
#   exceed2_panel.png  — P(prevalence > 2%) map
#   exceed5_panel.png  — P(prevalence > 5%) map
#
# Each panel figure shows the prediction raster overlaid with raw data points,
# one sub-panel per year from 2010 to the last data year.
#
# Also produces a single multi-panel summary for the top-2 models from
# the comparison step.
#
# ─────────────────────────────────────────────────────────────────────────────

library(here)
library(ggplot2)
library(dplyr)
library(sf)
library(tidyr)

sf::sf_use_s2(FALSE)

# ── Configuration ──────────────────────────────────────────────────────────────

source(here("R", "marker_config.R"))
marker <- get_marker()
ref_date <- as.Date("2010-01-01")

# Time slices: every year from 2010 to the last data year (data-driven), so no
# year's data is hidden between panels.
# Prediction arrays are indexed 1..n_years where index 1 = year 2010.
n_years_marker <- n_years_for(readRDS(here("data_clean",
                                            paste0("prev_", marker, ".rds"))))
slice_years   <- seq(2010, 2009 + n_years_marker, by = 1)
slice_yr_idx  <- slice_years - 2009L  # 1=2010, 2=2011, ...

# ── Load shared data ───────────────────────────────────────────────────────────

dat    <- readRDS(here("data_clean", paste0("prev_", marker, ".rds")))
sf_map <- readRDS(here("data_clean", paste0("sf_", marker, ".rds")))

# If this run fit on a random subset of sites (models/subset_idx.rds), overlay
# only the points the model actually used.
subset_idx_file <- here("outputs", marker, "models", "subset_idx.rds")
if (file.exists(subset_idx_file)) {
  sidx <- readRDS(subset_idx_file)
  dat  <- dat[sidx, ]
  cat(sprintf("Subset overlay: showing %d sites used by the fit\n", nrow(dat)))
}

# Load comparison results to get the top models (summary figures for top 2)
comp_file <- here("outputs", marker, "comparison", "model_comparison.rds")
if (file.exists(comp_file)) {
  comp <- readRDS(comp_file)
  top2_models <- head(comp$summary$model_id, 2)
  cat(sprintf("Top 2 models: %s\n", paste(top2_models, collapse = ", ")))
} else {
  top2_models <- NULL
  cat("Comparison file not found — will plot all available models\n")
}

# ── Prediction files ───────────────────────────────────────────────────────────

pred_dir <- here("outputs", marker, "predictions")
pred_files <- list.files(pred_dir, pattern = "^pred_.*\\.rds$", full.names = TRUE)
model_ids  <- sub("^pred_(.+)\\.rds$", "\\1", basename(pred_files))
cat(sprintf("Found %d prediction files\n", length(pred_files)))

# ── Colour scales ──────────────────────────────────────────────────────────────

# Viridis for prevalence (mean, SD, MoE). The upper limit is SHARED across all
# time slices of a given map output (computed per figure) so colours are
# comparable across years.
prev_scale <- function(hi) scale_fill_viridis_c(
  option = "viridis", limits = c(0, hi), na.value = "grey85", name = "Prevalence")

# Magma for exceedance (probabilities 0–1, already a fixed shared scale)
scale_exc <- scale_fill_viridis_c(
  option   = "magma",
  limits   = c(0, 1),
  na.value = "grey85",
  name     = "P(exceed)"
)

# ── Data points for overlay ────────────────────────────────────────────────────

dat <- dat |>
  mutate(p_obs = numerator / denominator)

# shared upper limit for the observed-point colour scale (same across all slices)
pt_hi_global <- max(dat$p_obs, na.rm = TRUE)

# ── Land mask: drop prediction-grid cells over the sea ─────────────────────────
# The bounding boxes (esp. 622I) include ocean; mask grid points that fall
# outside the admin-0 land polygons so the maps show land only.
grid0   <- readRDS(pred_files[1])$grid_df
grid_sf <- st_as_sf(grid0, coords = c("lon", "lat"), crs = st_crs(sf_map))
on_land <- lengths(st_intersects(grid_sf, sf_map)) > 0
cat(sprintf("Land mask: %d / %d grid cells on land\n", sum(on_land), length(on_land)))

# ── Helper: extract one raster layer as data frame ───────────────────────────

get_slice_df <- function(pred, array_nm, yr_idx) {
  mat <- pred[[array_nm]]
  if (is.null(mat) || yr_idx > ncol(mat)) return(NULL)
  df <- pred$grid_df
  df$value <- mat[, yr_idx]
  df$value[!on_land] <- NA          # mask sea
  df
}

# ── Helper: data points within a calendar year ────────────────────────────────

points_in_year <- function(dat, year) {
  dat |> filter(format(collection_day, "%Y") == as.character(year))
}

# ── Single-slice map function ──────────────────────────────────────────────────

make_map <- function(pred, array_nm, yr_idx, year,
                     fill_scale, dat, sf_map, title_prefix, pt_hi = NA) {

  slice_df <- get_slice_df(pred, array_nm, yr_idx)
  if (is.null(slice_df)) return(NULL)

  pts <- points_in_year(dat, year)

  ggplot() +
    geom_raster(data = slice_df, aes(x = lon, y = lat, fill = value)) +
    fill_scale +
    geom_sf(data = sf_map, fill = NA, colour = "white", linewidth = 0.4) +
    # raw data points: black ring (always visible) + centre coloured by obs prev
    {if (nrow(pts) > 0)
      geom_point(data = pts, aes(x = longitude, y = latitude),
                 colour = "black", size = 2.4)
    } +
    {if (nrow(pts) > 0)
      geom_point(data = pts, aes(x = longitude, y = latitude, colour = p_obs),
                 size = 1.5)
    } +
    scale_colour_gradient(low = "white", high = "red",
                          limits = c(0, pt_hi), name = "Obs. prev.") +
    coord_sf(expand = FALSE) +
    labs(title = sprintf("%s %s — %d", title_prefix, array_nm, year),
         x = "Longitude", y = "Latitude") +
    theme_bw(base_size = 10) +
    theme(legend.position = "right",
          plot.title = element_text(size = 9))
}

# ── Multi-panel function: all time slices for one output type per model ────────

plot_metric_panel <- function(pred, array_nm, dat, sf_map,
                               out_file, model_id) {

  mat <- pred[[array_nm]]
  if (is.null(mat)) return(invisible(NULL))
  # fill scale shared across this figure's slices: exceedance is fixed 0-1;
  # prevalence-type metrics use the max over the plotted slices.
  sl <- slice_yr_idx[slice_yr_idx <= ncol(mat)]
  fill_scale <- if (grepl("exceed", array_nm)) scale_exc
                else prev_scale(max(mat[, sl], na.rm = TRUE))

  plots <- lapply(seq_along(slice_years), function(i) {
    make_map(pred, array_nm, slice_yr_idx[i], slice_years[i],
             fill_scale, dat, sf_map,
             title_prefix = paste0(marker, " ", model_id), pt_hi = pt_hi_global)
  })
  plots <- Filter(Negate(is.null), plots)
  if (length(plots) == 0) return(invisible(NULL))

  # Arrange in a grid using patchwork if available, else cowplot, else gridExtra
  if (requireNamespace("patchwork", quietly = TRUE)) {
    library(patchwork)
    p_all <- Reduce(`+`, plots) + patchwork::plot_layout(ncol = 4)
  } else if (requireNamespace("gridExtra", quietly = TRUE)) {
    library(gridExtra)
    p_all <- gridExtra::arrangeGrob(grobs = plots, ncol = 4)
  } else {
    # Fallback: save individually named files
    for (i in seq_along(plots)) {
      ggsave(sub("\\.png$", paste0("_", slice_years[i], ".png"), out_file),
             plots[[i]], width = 6, height = 5, dpi = 120)
    }
    return(invisible(NULL))
  }

  ggsave(out_file, p_all, width = 22, height = 5 * ceiling(length(plots) / 4),
         dpi = 120, limitsize = FALSE)
  invisible(NULL)
}

# ── Main: loop over models ─────────────────────────────────────────────────────

base_fig_dir <- here("outputs", marker, "figures", "maps")

for (i in seq_along(model_ids)) {

  mid      <- model_ids[i]
  pred_obj <- readRDS(pred_files[i])
  n_yrs    <- pred_obj$n_years

  valid_slices <- slice_yr_idx <= n_yrs
  if (!any(valid_slices)) {
    cat(sprintf("  [SKIP] %s — no valid time slices\n", mid))
    next
  }

  out_dir <- file.path(base_fig_dir, mid)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cat(sprintf("\nPlotting %s (%d/%d)...\n", mid, i, length(model_ids)))

  metrics <- list(
    list(array_nm = "pred_mean",     suffix = "mean"),
    list(array_nm = "pred_moe",      suffix = "moe"),
    list(array_nm = "pred_sd",       suffix = "sd"),
    list(array_nm = "pred_exceed_1", suffix = "exceed1"),
    list(array_nm = "pred_exceed_2", suffix = "exceed2"),
    list(array_nm = "pred_exceed_5", suffix = "exceed5")
  )

  for (m in metrics) {
    out_file <- file.path(out_dir, paste0(m$suffix, "_panel.png"))
    if (file.exists(out_file)) {
      cat(sprintf("  [SKIP] %s\n", basename(out_file)))
      next
    }
    cat(sprintf("  %s...\n", m$suffix))
    plot_metric_panel(pred_obj, m$array_nm, dat, sf_map, out_file, mid)
  }
}

# ── Per-model summary: one figure per top-2 model (named by model) ─────────────

# Top-level summary: posterior MEAN prevalence only, faceted by year, mirroring
# the raw-data plot (outputs/<marker>/figures/data.png) but with the modelled
# surface as the raster and the raw observations overlaid on top.
make_summary <- function(mid) {
  pred_m <- readRDS(file.path(pred_dir, paste0("pred_", mid, ".rds")))
  ny     <- pred_m$n_years
  years  <- 2010:(2009 + ny)
  gdf    <- pred_m$grid_df
  mat    <- pred_m$pred_mean                       # [n_grid × ny]

  # Long raster: posterior mean prevalence per grid cell per year (sea masked).
  rast <- do.call(rbind, lapply(seq_len(ny), function(yi) {
    v <- mat[, yi]; v[!on_land] <- NA
    data.frame(lon = gdf$lon, lat = gdf$lat, value = v, year = years[yi])
  }))
  # Raw observations by calendar year (same data the model was fit to).
  pts <- dat |>
    mutate(year = as.integer(format(collection_day, "%Y"))) |>
    filter(year %in% years)

  # ONE viridis scale shared by the surface and the observed points, spanning
  # whichever is larger so nothing is clipped — point colours are then directly
  # comparable to the modelled surface.
  hi <- max(c(mat, pts$p_obs), na.rm = TRUE)

  ncol_f <- 4L
  p <- ggplot() +
    geom_raster(data = rast, aes(x = lon, y = lat, fill = value)) +
    geom_sf(data = sf_map, fill = NA, colour = "white", linewidth = 0.3) +
    {if (nrow(pts) > 0)
      geom_point(data = pts, aes(x = longitude, y = latitude, fill = p_obs),
                 shape = 21, colour = "black", size = 2.8, stroke = 0.5)} +
    scale_fill_viridis_c(option = "viridis", limits = c(0, hi),
                         na.value = "grey85", name = "Prevalence") +
    facet_wrap(~year, ncol = ncol_f) +
    coord_sf(expand = FALSE) +
    labs(title = sprintf("K13 %s — %s: posterior mean prevalence (raw data overlaid)",
                         marker, mid),
         x = "Longitude", y = "Latitude") +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(size = 12, face = "bold"))

  summary_file <- here("outputs", marker, "figures", paste0("summary_", mid, ".png"))
  ggsave(summary_file, p, width = 4.2 * ncol_f,
         height = 3.8 * ceiling(ny / ncol_f), dpi = 150, limitsize = FALSE)
  cat(sprintf("Summary (mean, faceted by year) saved: %s\n", basename(summary_file)))
}

if (!is.null(top2_models)) {
  # Keep ONLY the current top-2 summary figures: remove any left over from a
  # previous run whose ranking had different leaders (so the count of summary
  # plots stays consistent — exactly two — across markers and re-runs).
  keep_nm <- paste0("summary_", top2_models, ".png")
  stale <- list.files(here("outputs", marker, "figures"),
                      pattern = "^summary_.*\\.png$", full.names = TRUE)
  stale <- stale[!basename(stale) %in% keep_nm]
  if (length(stale)) {
    file.remove(stale)
    cat(sprintf("Removed %d stale summary figure(s)\n", length(stale)))
  }
  for (mid in top2_models[top2_models %in% model_ids]) {
    cat(sprintf("\nGenerating summary for %s...\n", mid))
    make_summary(mid)
  }
}

cat("\nAll maps complete.\n")
