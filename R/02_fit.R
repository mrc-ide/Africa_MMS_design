# 02_fit.R — joint fit of all three markers with a hierarchical (random effect)
# spatial length scale. Structure chosen by command-line model id (a registry
# id, e.g. const_AR1_exp_nug); see R/stan_models/gp.stan.
#
#   Rscript R/02_fit.R [registry_model_id]   (default const_AR1_exp_nug)
#
# Writes, for each marker, a per-marker model object under
#   outputs/<marker>/models/<id>.rds  (+ fit_info, subset_idx)
# so 03_predict / 04_compare / 05_plot_maps / 07_falloff reuse it via the marker
# run-tag. For the exp model it also writes the per-marker spatial length scales
# (from the joint fit) under outputs/overall/.

suppressMessages({ library(here); library(rstan); library(loo) })
rstan_options(auto_write = TRUE)
options(mc.cores = min(4, parallel::detectCores()))
source(here("R", "marker_config.R"))
source(here("R", "00_registry.R"))
set.seed(1)

args     <- commandArgs(trailingOnly = TRUE)
model_id <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "const_AR1_exp_nug"
spec     <- stan_models_all[[model_id]]
if (is.null(spec)) stop("Unknown registry model id: ", model_id)

ref_date <- as.Date("2010-01-01")
markers  <- c("622I", "675V", "561H")
n_keep   <- 400L
cat(sprintf("Joint fit | id=%s | kernel=%s temporal=%s group=%d nugget=%d\n",
            model_id, spec$kernel, spec$temporal, spec$group, spec$nugget))

# ── Stack the three markers ──────────────────────────────────────────────────────
locs_l <- list(); times_l <- list(); y_l <- list(); nn_l <- list()
Ns <- integer(0); du <- list()
for (mk in markers) {
  d    <- readRDS(here("data_clean", paste0("prev_", mk, ".rds")))
  locs <- as.matrix(d[, c("longitude", "latitude")])
  tt   <- as.numeric(d$collection_day - ref_date) / 365.25
  locs_l[[mk]] <- locs; times_l[[mk]] <- tt
  y_l[[mk]] <- as.integer(d$numerator); nn_l[[mk]] <- as.integer(d$denominator)
  Ns <- c(Ns, nrow(d))
  du[[mk]] <- list(locs = locs, times = tt, y = as.integer(d$numerator),
                   nn = as.integer(d$denominator), N = nrow(d),
                   n_years = n_years_for(d), t_max = max(tt))
}
N      <- sum(Ns)
starts <- as.integer(cumsum(c(1, head(Ns, -1))))
sdat   <- list(M = length(markers), N = N, Ns = as.integer(Ns), start = starts,
               y = unlist(y_l), nn = unlist(nn_l),
               locs = do.call(rbind, locs_l), times = unlist(times_l),
               kernel_type = spec$kernel_type, temporal_type = spec$temporal_type,
               use_nugget = spec$nugget, model_group = spec$group)

# ── Fit ──────────────────────────────────────────────────────────────────────────
sm <- stan_model(here("R", "stan_models", "gp.stan"))
t0 <- proc.time()[["elapsed"]]
fit <- sampling(sm, data = sdat, chains = 4, iter = 1000, warmup = 500,
                refresh = 50, seed = 1,
                control = list(adapt_delta = 0.95, max_treedepth = 12))
elapsed <- round(proc.time()[["elapsed"]] - t0)

hp_pars <- c("mu_ls", "tau_ls", "alpha", "beta", "sigma2", "l_space", "l_time", "sigma2_n")
ss   <- summary(fit, pars = hp_pars)$summary
rhat <- max(ss[, "Rhat"], na.rm = TRUE)
neff <- min(ss[, "n_eff"], na.rm = TRUE)
ndiv <- get_num_divergent(fit)
cat(sprintf("\nfit %ds | max Rhat=%.3f  min neff=%.0f  divergences=%d\n",
            elapsed, rhat, neff, ndiv))

# ── Extract draws, thin, write per-marker model objects ──────────────────────────
ex   <- rstan::extract(fit, pars = c("alpha", "beta", "sigma2", "l_space", "l_time",
                                     "sigma2_n", "mu_ls", "tau_ls", "g", "log_lik"))
ndr  <- length(ex$mu_ls)
keep <- if (ndr > n_keep) round(seq(1, ndr, length.out = n_keep)) else seq_len(ndr)

ls_rows <- list()
for (mi in seq_along(markers)) {
  mk <- markers[mi]
  s  <- starts[mi]; e <- starts[mi] + Ns[mi] - 1
  draws <- list(
    alpha    = ex$alpha[keep, mi],   beta = ex$beta[keep, mi],
    sigma2   = ex$sigma2[keep, mi],  l_space = ex$l_space[keep, mi],
    l_time   = ex$l_time[keep, mi],  sigma2_n = ex$sigma2_n[keep, mi],
    g        = ex$g[keep, s:e, drop = FALSE])
  wa    <- suppressWarnings(waic(ex$log_lik[, s:e]))
  lo    <- suppressWarnings(loo(ex$log_lik[, s:e]))
  # eta[draw, obs] = g + alpha (+ beta*time for lintrend); p_hat = posterior-mean prob
  eta_d <- ex$g[, s:e] + ex$alpha[, mi]
  if (spec$group == 2) eta_d <- eta_d + outer(ex$beta[, mi], du[[mk]]$times)
  p_hat <- colMeans(plogis(eta_d))
  pp_rmse <- sqrt(mean((p_hat - du[[mk]]$y / du[[mk]]$nn)^2))
  obj <- list(
    model_id = model_id, marker = mk,
    model_spec = list(id = model_id, kernel = spec$kernel, temporal = spec$temporal,
                      group = spec$group, nugget = spec$nugget,
                      label = paste0(spec$label, " (hier. l_space)")),
    metrics = list(waic = wa$estimates["waic", "Estimate"],
                   p_waic = wa$estimates["p_waic", "Estimate"],
                   looic = lo$estimates["looic", "Estimate"],
                   elpd_loo = lo$estimates["elpd_loo", "Estimate"],
                   pp_rmse = pp_rmse, max_rhat = rhat, min_neff = neff, n_divergent = ndiv),
    p_hat = p_hat, draws = draws,
    data_used = list(N = Ns[mi], locs = du[[mk]]$locs, times = du[[mk]]$times,
                     y = du[[mk]]$y, nn = du[[mk]]$nn, idx = seq_len(Ns[mi]),
                     n_years = du[[mk]]$n_years, t_max = du[[mk]]$t_max,
                     kernel_type = spec$kernel_type, temporal_type = spec$temporal_type,
                     nugget = spec$nugget, group = spec$group),
    runtime_secs = elapsed, timestamp = Sys.time())

  mdir <- here("outputs", mk, "models")
  dir.create(mdir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, file.path(mdir, paste0(model_id, ".rds")), compress = "gzip")
  si <- file.path(mdir, "subset_idx.rds")
  if (!file.exists(si)) saveRDS(seq_len(Ns[mi]), si)
  fi <- file.path(mdir, "fit_info.rds")
  if (!file.exists(fi))
    saveRDS(list(marker = mk, base_marker = mk, n_subset = 0L,
                 N = Ns[mi], n_years = du[[mk]]$n_years, idx = seq_len(Ns[mi])), fi)

  q <- quantile(ex$l_space[, mi], c(0.025, 0.5, 0.975))
  ls_rows[[mk]] <- data.frame(marker = mk, l_space_med = q[2], lo = q[1], hi = q[3])
}

# ── (exp model only) per-marker spatial length scales from the joint fit ──────────
if (model_id == "const_AR1_exp_nug") {
  ls_df <- do.call(rbind, ls_rows); rownames(ls_df) <- NULL
  cdir  <- here("outputs", "overall", "comparison")
  dir.create(cdir, showWarnings = FALSE, recursive = TRUE)
  write.csv(ls_df, file.path(cdir, "lengthscale.csv"), row.names = FALSE)
  cat(sprintf("Population mean mu_ls -> %.2f deg ; tau_ls = %.2f\n",
              exp(ss["mu_ls", "mean"]), ss["tau_ls", "mean"]))
}

cat(sprintf("\nFit complete: %s\n", model_id))
