# 03_predict.R — exact GP posterior-predictive maps from the joint fit.
#
# Usage:  Rscript R/03_predict.R <marker>
#
# For each model and each posterior draw d (hyperparameters theta_d + latent g_d
# at the N training points), the smooth latent field at a new space-time point
# (s*, t*) has conditional mean
#     f*(s*,t*) = k*(s*,t*)^T  K_full^{-1}  g_d
# where K_full = sigma2 * Cs(train,train) * Ct(train,train) + sigma2_n I  is the
# SAME matrix Stan used, and k* = sigma2 * Cs(s*, train) * Ct(t*, train) is the
# smooth (noise-free) cross-covariance. Prevalence = inv_logit(mean fn + f*).
# Aggregating inv_logit() over draws gives the EXACT posterior predictive — no
# logistic-normal approximation.
#
# Output schema is consumed by R/05_plot_maps.R:
#   outputs/<marker>/predictions/pred_<model_id>.rds  with [n_grid × n_years]
#   arrays pred_mean, pred_sd, pred_q025, pred_q975, pred_moe, pred_exceed_{1,2,5}.

suppressMessages({ library(here) })
source(here("R", "marker_config.R"))

marker  <- get_marker()
grid_nx <- 40L; grid_ny <- 40L
ref_date <- as.Date("2010-01-01")
cat(sprintf("Predict (GP) | marker=%s | grid %dx%d\n", marker, grid_nx, grid_ny))

bb <- marker_bbox[[marker]]

# Separable correlation function (matches gp.stan corr_fn), vectorised.
corr_fn <- function(d, l, kt) {
  if (kt == 1L) exp(-d / l)
  else if (kt == 2L) { r <- sqrt(3) * d / l; (1 + r) * exp(-r) }
  else if (kt == 3L) { r <- sqrt(5) * d / l; (1 + r + r^2 / 3) * exp(-r) }
  else exp(-0.5 * (d / l)^2)
}

model_dir <- here("outputs", marker, "models")
pred_dir  <- here("outputs", marker, "predictions")
dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)

info    <- readRDS(file.path(model_dir, "fit_info.rds"))
n_years <- info$n_years
year_t  <- 0:(n_years - 1)                       # years since 2010

# Prediction grid
lon_seq <- seq(bb["lon_min"], bb["lon_max"], length.out = grid_nx)
lat_seq <- seq(bb["lat_min"], bb["lat_max"], length.out = grid_ny)
grid_df <- expand.grid(lon = lon_seq, lat = lat_seq)
n_grid  <- nrow(grid_df)

model_files <- list.files(model_dir, pattern = "\\.rds$", full.names = TRUE)
model_files <- model_files[!basename(model_files) %in% c("subset_idx.rds", "fit_info.rds")]
cat(sprintf("Found %d model fits\n", length(model_files)))

predict_one <- function(mf) {
  o   <- readRDS(mf)
  mid <- o$model_id
  out_file <- file.path(pred_dir, paste0("pred_", mid, ".rds"))
  if (file.exists(out_file)) { cat(sprintf("  [SKIP] %s\n", mid)); return(invisible()) }
  cat(sprintf("\nPredicting %s ...\n", mid)); t0 <- proc.time()[["elapsed"]]

  du  <- o$data_used; dr <- o$draws
  kt  <- du$kernel_type; tt <- du$temporal_type; nug <- du$nugget; grp <- du$group
  locs <- du$locs; tt_tr <- du$times; Ntr <- du$N
  t_max <- du$t_max
  nd  <- length(dr$alpha)

  # Precompute distance matrices (parameter-independent)
  Ds_tr   <- as.matrix(dist(locs))                                   # N×N spatial
  Dt_tr   <- abs(outer(tt_tr, tt_tr, "-"))                           # N×N temporal lag
  Ds_cr   <- sqrt(outer(grid_df$lon, locs[, 1], "-")^2 +
                  outer(grid_df$lat, locs[, 2], "-")^2)              # n_grid×N spatial
  Dt_cr   <- abs(outer(year_t, tt_tr, "-"))                          # n_year×N temporal lag
  # RW (Wiener) temporal covariance min(t,t')/t_max — parameter-independent
  RWt_tr  <- outer(tt_tr, tt_tr, pmin) / t_max                       # N×N
  RWt_cr  <- outer(year_t, tt_tr, pmin) / t_max                      # n_year×N
  # temporal covariance helpers (AR1 depends on l_time; RW does not)
  Ct_train <- function(lt) if (tt == 1L) exp(-Dt_tr / lt) else RWt_tr
  Ct_cross <- function(lt, yi) if (tt == 1L) exp(-Dt_cr[yi, ] / lt) else RWt_cr[yi, ]

  # prevalence draws: [nd × n_grid × n_years]
  P <- array(NA_real_, dim = c(nd, n_grid, n_years))
  jit <- 1e-8
  for (d in seq_len(nd)) {
    s2 <- dr$sigma2[d]; ls <- dr$l_space[d]; lt <- dr$l_time[d]
    s2n <- if (nug == 1L) dr$sigma2_n[d] else 0
    # training covariance (same as Stan) and solve against latent g
    Kf  <- s2 * corr_fn(Ds_tr, ls, kt) * Ct_train(lt)
    diag(Kf) <- diag(Kf) + s2n + jit
    solve_d <- solve(Kf, dr$g[d, ])                                  # length N
    Cs <- corr_fn(Ds_cr, ls, kt)                                    # n_grid×N
    for (yi in seq_len(n_years)) {
      Ct_y   <- Ct_cross(lt, yi)                                    # length N
      fstar  <- s2 * (Cs %*% (Ct_y * solve_d))                      # n_grid
      eta    <- dr$alpha[d] + (if (grp == 2L) dr$beta[d] * year_t[yi] else 0) + fstar
      P[d, , yi] <- plogis(eta)
    }
  }

  agg <- function(f) apply(P, c(2, 3), f)
  pred_mean <- agg(mean)
  pred_sd   <- agg(sd)
  pred_q025 <- agg(function(x) quantile(x, 0.025))
  pred_q975 <- agg(function(x) quantile(x, 0.975))
  pred_moe  <- pred_q975 - pred_q025
  exceed    <- function(p) apply(P > p, c(2, 3), mean)

  result <- list(
    model_id = mid, marker = marker, grid_df = grid_df,
    grid_nx = grid_nx, grid_ny = grid_ny, n_years = n_years, year_vals = year_t,
    method = "gp_mcmc",
    pred_mean = pred_mean, pred_sd = pred_sd,
    pred_q025 = pred_q025, pred_q975 = pred_q975, pred_moe = pred_moe,
    pred_exceed_1 = exceed(0.01), pred_exceed_2 = exceed(0.02),
    pred_exceed_5 = exceed(0.05),
    elapsed_s = round(proc.time()[["elapsed"]] - t0))
  saveRDS(result, out_file, compress = "gzip")
  cat(sprintf("  done %ds | saved %s (%.1f MB)\n", result$elapsed_s,
              basename(out_file), file.size(out_file) / 1e6))
  invisible()
}

for (mf in model_files) {
  tryCatch(predict_one(mf),
           error = function(e) cat(sprintf("  ERROR %s: %s\n", basename(mf), conditionMessage(e))))
}
cat("\nAll exact-GP predictions complete.\n")
