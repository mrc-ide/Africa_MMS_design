# 00_registry.R — the 32-model GP suite.
#
# All models are SEPARABLE space-time GPs (gp.stan): K = sigma2 * C_space * C_time.
# The spatial kernel and temporal covariance vary INDEPENDENTLY:
#   spatial kernel ∈ {exp, matern32, matern52, sqexp}
#   temporal       ∈ {AR1, RW}                           (AR1 = continuous-time
#                    AR1/OU; RW = non-stationary random-walk/Wiener covariance —
#                    a true space-time interaction, not an additive shared effect)
#   mean           ∈ {const, lintrend}
#   nugget         ∈ {0, 1}
# = 4 × 2 × 2 × 2 = 32 models.
#
# Model id scheme:  <const|lintrend>_<AR1|RW>_<kernel>[_nug]

stan_kernels <- list(
  exp      = list(type = 1L, label = "Exponential"),
  matern32 = list(type = 2L, label = "Matern 3/2"),
  matern52 = list(type = 3L, label = "Matern 5/2"),
  sqexp    = list(type = 4L, label = "Squared exponential")
)

stan_temporal <- list(
  AR1 = list(type = 1L, label = "AR1 (separable)"),
  RW  = list(type = 2L, label = "random walk (separable)")
)

build_stan_registry <- function() {
  models <- list()
  for (kn in names(stan_kernels)) {
    for (tn in names(stan_temporal)) {
      for (grp in c(1L, 2L)) {
        for (nug in c(0L, 1L)) {
          mean_tag <- if (grp == 1L) "const" else "lintrend"
          id <- paste0(mean_tag, "_", tn, "_", kn, if (nug == 1L) "_nug" else "")
          lab <- sprintf("%s | %s | %s%s",
                         if (grp == 1L) "const mean" else "linear trend",
                         stan_kernels[[kn]]$label, stan_temporal[[tn]]$label,
                         if (nug == 1L) ", nugget" else "")
          models[[id]] <- list(
            id            = id,
            label         = lab,
            kernel        = kn,
            kernel_type   = stan_kernels[[kn]]$type,
            temporal      = tn,
            temporal_type = stan_temporal[[tn]]$type,
            group         = grp,
            nugget        = nug
          )
        }
      }
    }
  }
  models
}

stan_models_all <- build_stan_registry()
