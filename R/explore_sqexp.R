# explore_sqexp.R — convergence-exploration run for a single degenerate model,
# using the tightened/better-conditioned R/stan_models/gp_explore.stan.
#
#   Rscript R/explore_sqexp.R <registry_model_id>
#
# Fits the SAME joint (all-3-marker) structure as 02_fit.R but with the explore
# model (jitter 1e-6 + tighter l_space/nugget priors). Sampler settings are held
# identical to the baseline (4 chains, 1000 iter, 500 warmup, adapt_delta 0.95,
# seed 1) so convergence is a fair apples-to-apples comparison.
#
# Writes to the isolated, git-ignored outputs/explore/ tree (never touches the
# production outputs/<marker>/):
#   outputs/explore/<id>/model_<marker>.rds   full per-marker fit objects
#   outputs/explore/<id>/summary.csv          diagnostics + baseline comparison

suppressMessages({ library(here); library(rstan); library(loo) })
rstan_options(auto_write = TRUE)
options(mc.cores = min(4, parallel::detectCores()))
source(here("R", "marker_config.R"))
source(here("R", "00_registry.R"))
set.seed(1)

args     <- commandArgs(trailingOnly = TRUE)
model_id <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "const_AR1_sqexp_nug"
spec     <- stan_models_all[[model_id]]
if (is.null(spec)) stop("Unknown registry model id: ", model_id)

ref_date <- as.Date("2010-01-01")
markers  <- c("622I", "675V", "561H")
n_keep   <- 400L
out_dir  <- here("outputs", "explore", model_id)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("EXPLORE fit | id=%s | kernel=%s temporal=%s group=%d nugget=%d\n",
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

# ── Fit (explore model; baseline sampler settings) ───────────────────────────────
sm <- stan_model(here("R", "stan_models", "gp_explore.stan"))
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
ntree <- get_num_max_treedepth(fit)
cat(sprintf("\nEXPLORE fit %ds | max Rhat=%.3f  min neff=%.0f  divergences=%d  max-treedepth hits=%d\n",
            elapsed, rhat, neff, ndiv, ntree))

# ── Extract draws, write per-marker fit objects ──────────────────────────────────
ex   <- rstan::extract(fit, pars = c("alpha", "beta", "sigma2", "l_space", "l_time",
                                     "sigma2_n", "mu_ls", "tau_ls", "g", "log_lik"))
ndr  <- length(ex$mu_ls)
keep <- if (ndr > n_keep) round(seq(1, ndr, length.out = n_keep)) else seq_len(ndr)

for (mi in seq_along(markers)) {
  mk <- markers[mi]
  s  <- starts[mi]; e <- starts[mi] + Ns[mi] - 1
  draws <- list(
    alpha    = ex$alpha[keep, mi],   beta = ex$beta[keep, mi],
    sigma2   = ex$sigma2[keep, mi],  l_space = ex$l_space[keep, mi],
    l_time   = ex$l_time[keep, mi],  sigma2_n = ex$sigma2_n[keep, mi],
    g        = ex$g[keep, s:e, drop = FALSE])
  wa    <- suppressWarnings(waic(ex$log_lik[, s:e]))
  eta_d <- ex$g[, s:e] + ex$alpha[, mi]
  if (spec$group == 2) eta_d <- eta_d + outer(ex$beta[, mi], du[[mk]]$times)
  p_hat <- colMeans(plogis(eta_d))
  pp_rmse <- sqrt(mean((p_hat - du[[mk]]$y / du[[mk]]$nn)^2))
  obj <- list(
    model_id = model_id, marker = mk, variant = "explore",
    model_spec = list(id = model_id, kernel = spec$kernel, temporal = spec$temporal,
                      group = spec$group, nugget = spec$nugget,
                      label = paste0(spec$label, " (explore)")),
    metrics = list(waic = wa$estimates["waic", "Estimate"], pp_rmse = pp_rmse,
                   max_rhat = rhat, min_neff = neff, n_divergent = ndiv,
                   n_max_treedepth = ntree),
    p_hat = p_hat, draws = draws,
    data_used = list(N = Ns[mi], locs = du[[mk]]$locs, times = du[[mk]]$times,
                     y = du[[mk]]$y, nn = du[[mk]]$nn, idx = seq_len(Ns[mi]),
                     n_years = du[[mk]]$n_years, t_max = du[[mk]]$t_max,
                     kernel_type = spec$kernel_type, temporal_type = spec$temporal_type,
                     nugget = spec$nugget, group = spec$group),
    runtime_secs = elapsed, timestamp = Sys.time())
  saveRDS(obj, file.path(out_dir, paste0("model_", mk, ".rds")), compress = "gzip")
}

# ── Diagnostics summary + baseline comparison ────────────────────────────────────
base_f <- here("outputs", "622I", "models", paste0(model_id, ".rds"))
base_rhat <- if (file.exists(base_f)) readRDS(base_f)$metrics$max_rhat else NA_real_
base_neff <- if (file.exists(base_f)) readRDS(base_f)$metrics$min_neff else NA_real_
ls_med <- sapply(seq_along(markers), function(mi) median(ex$l_space[, mi]))

summ <- data.frame(
  model = model_id, variant = "explore",
  baseline_max_rhat = round(base_rhat, 3), explore_max_rhat = round(rhat, 3),
  baseline_min_neff = round(base_neff), explore_min_neff = round(neff),
  n_divergent = ndiv, n_max_treedepth = ntree, runtime_h = round(elapsed / 3600, 2),
  l_space_622I = round(ls_med[1], 2), l_space_675V = round(ls_med[2], 2),
  l_space_561H = round(ls_med[3], 2))
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)

converged <- rhat < 1.05 && ndiv == 0
cat(sprintf("\n================ EXPLORE RESULT: %s ================\n", model_id))
cat(sprintf("  baseline: max Rhat %.3f, min n_eff %.0f\n", base_rhat, base_neff))
cat(sprintf("  explore : max Rhat %.3f, min n_eff %.0f, treedepth-hits %d, %.2f h\n",
            rhat, neff, ntree, elapsed / 3600))
cat(sprintf("  VERDICT: %s\n", if (converged) "CONVERGED (Rhat<1.05, 0 div)"
                               else "still not converged"))
cat("=========================================================\n")
