# 07_falloff.R — prevalence fall-off + detection power for the joint
# (hierarchical-l_space) fit, all three markers overlaid, single TOP model.
#
# Produces TWO versions of the figure (x-axis to 800 km in both):
#   figures/falloff.png         — power INTEGRATED over the posterior (single curve)
#   figures/falloff_ribbon.png  — power as a 95% CREDIBLE RIBBON
#
# The ribbon is built correctly for a nonlinear transform: the full power curve is
# computed for EACH posterior draw (its own l_space, nugget SD, baseline; the
# observation-level nugget is integrated within the draw), then 2.5/50/97.5%
# quantiles are taken ACROSS draws at each distance. (Taking quantiles of the
# prevalence curve and pushing them through the power transform would be wrong —
# the prevalence and power quantiles need not come from the same draws.)

suppressMessages({ library(here); library(ggplot2); library(patchwork) })
source(here("R", "marker_config.R"))
set.seed(1)

markers    <- c("622I", "675V", "561H")
p_peak     <- 0.10
N_samp     <- 100
km_per_deg <- 111
x_max_km   <- 800
d_km       <- seq(0, 1500, length.out = 250)
d_deg      <- d_km / km_per_deg
corr_fn <- function(d, l, kt) {
  if (kt == 1L) exp(-d / l)
  else if (kt == 2L) { r <- sqrt(3) * d / l; (1 + r) * exp(-r) }
  else if (kt == 3L) { r <- sqrt(5) * d / l; (1 + r + r^2 / 3) * exp(-r) }
  else exp(-0.5 * (d / l)^2)
}
eps_grid <- seq(-5, 5, length.out = 81)
w_eps    <- dnorm(eps_grid); w_eps <- w_eps / sum(w_eps)

comp <- read.csv(here("outputs", "overall", "comparison", "model_comparison.csv"))
top  <- comp$model[1]
cat(sprintf("Top model: %s\n", top))

prev_rows <- list(); pow_rows <- list(); summ <- list()
for (mk in markers) {
  o    <- readRDS(here("outputs", mk, "models", paste0(top, ".rds")))
  kt   <- o$data_used$kernel_type
  ls   <- o$draws$l_space
  snug <- if (o$data_used$nugget == 1L) sqrt(o$draws$sigma2_n) else rep(0, length(ls))
  sel  <- round(seq(1, length(ls), length.out = min(200, length(ls))))
  ls   <- ls[sel]; snug <- snug[sel]
  p_bg  <- plogis(mean(o$draws$alpha))
  Delta <- qlogis(p_peak) - qlogis(p_bg)

  # per-draw expected prevalence at each distance [n_draw x n_dist]
  eta_mat <- sapply(d_deg, function(dd) qlogis(p_bg) + corr_fn(dd, ls, kt) * Delta)
  p_mat   <- plogis(eta_mat)
  prev_rows[[mk]] <- data.frame(marker = mk, d_km = d_km,
    prev = 100 * colMeans(p_mat),
    lo = 100 * apply(p_mat, 2, quantile, 0.025),
    hi = 100 * apply(p_mat, 2, quantile, 0.975))

  # per-draw power [n_draw x n_dist]: integrate the nugget WITHIN each draw,
  # keep the draw dimension so we can take quantiles across draws afterwards.
  pow_mat <- matrix(0, length(ls), length(d_km))
  for (di in seq_along(d_km)) {
    e <- eta_mat[, di]; acc <- numeric(length(ls))
    for (k in seq_along(eps_grid)) acc <- acc + w_eps[k] * (1 - (1 - plogis(e + snug * eps_grid[k]))^N_samp)
    pow_mat[, di] <- acc
  }
  pow_rows[[mk]] <- data.frame(marker = mk, d_km = d_km,
    pow_mean = colMeans(pow_mat),                       # integrated-over-draws (current)
    pow_med = apply(pow_mat, 2, median),                # ribbon centre
    pow_lo = apply(pow_mat, 2, quantile, 0.025),
    pow_hi = apply(pow_mat, 2, quantile, 0.975))

  cross   <- function(y, tgt) { i <- which(y >= tgt); if (!length(i)) NA else d_km[max(i)] }
  km_half <- approx(100 * colMeans(p_mat), d_km, xout = 5)$y
  summ[[mk]] <- data.frame(marker = mk, model = top, l_space_med = median(ls),
    km_prev_halve = km_half, km_power_above_0.8 = cross(colMeans(pow_mat), 0.8),
    km_power_above_0.5 = cross(colMeans(pow_mat), 0.5))
  cat(sprintf("  %-5s l_space(med)=%.2f deg | prev halve@%4.0fkm | power>0.8 to %4.0fkm\n",
              mk, median(ls), km_half, cross(colMeans(pow_mat), 0.8)))
}

prev_df <- do.call(rbind, prev_rows); prev_df$marker <- factor(prev_df$marker, markers)
pow_df  <- do.call(rbind, pow_rows);  pow_df$marker  <- factor(pow_df$marker,  markers)
cols    <- c("622I" = "#1b9e77", "675V" = "#d95f02", "561H" = "#7570b3")

# Shared prevalence panel (per-draw quantile ribbon).
pA <- ggplot(prev_df, aes(d_km, prev, colour = marker, fill = marker)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
  scale_y_continuous(limits = c(0, NA)) + coord_cartesian(xlim = c(0, x_max_km)) +
  labs(x = "distance from hotspot (km)", y = "expected prevalence (%)",
       title = "A. Prevalence fall-off (band = length-scale uncertainty)") +
  theme_bw(base_size = 10) + theme(legend.position = "none")

base_pB <- function() list(
  geom_hline(yintercept = c(0.8), linetype = "dashed", colour = "grey55", linewidth = 0.4),
  scale_colour_manual(values = cols, name = "Marker"),
  scale_fill_manual(values = cols, name = "Marker"),
  scale_y_continuous(limits = c(0, 1)), coord_cartesian(xlim = c(0, x_max_km)),
  labs(x = "distance from hotspot (km)", y = sprintf("power to detect >=1 (N=%d)", N_samp)),
  theme_bw(base_size = 10), theme(legend.position = "right"))

# Version 1: power integrated over the posterior (single curve).
pB_int <- ggplot(pow_df, aes(d_km, pow_mean, colour = marker)) +
  geom_line(linewidth = 1) + base_pB() +
  labs(title = "B. Detection power (integrated over length-scale + nugget draws)")

# Version 2: power as a 95% credible ribbon (per-draw curves, quantiles across draws).
pB_rib <- ggplot(pow_df, aes(d_km, pow_med, colour = marker, fill = marker)) +
  geom_ribbon(aes(ymin = pow_lo, ymax = pow_hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1) + base_pB() +
  labs(title = "B. Detection power (median + 95% credible ribbon across draws)")

ann <- function(sub) plot_annotation(
  title = sprintf("Joint (hierarchical-l_space) fit — fall-off & detection power [%s]", top),
  subtitle = sub, theme = theme(plot.title = element_text(size = 11, face = "bold"),
                                plot.subtitle = element_text(size = 8.5)))

fig_dir  <- here("outputs", "overall", "figures")
comp_dir <- here("outputs", "overall", "comparison")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(file.path(fig_dir, "falloff.png"),
       pA + pB_int + ann("exp kernel; decay toward each marker's absence baseline; power integrated over draws."),
       width = 12, height = 5, dpi = 150)
ggsave(file.path(fig_dir, "falloff_ribbon.png"),
       pA + pB_rib + ann("exp kernel; power curve computed per draw (nugget integrated within draw), then 2.5/50/97.5% across draws."),
       width = 12, height = 5, dpi = 150)
write.csv(do.call(rbind, summ), file.path(comp_dir, "falloff.csv"), row.names = FALSE)
cat("\nSaved figures/falloff.png + figures/falloff_ribbon.png + comparison/falloff.csv\n")
