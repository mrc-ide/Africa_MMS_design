# 06_compare_overall.R — single OVERALL comparison across the joint
# (hierarchical-l_space) models. Each model is one joint fit over all three
# markers, so its joint WAIC = sum of the three per-marker block WAICs and its
# overall PP-RMSE = n-weighted pool of the per-marker RMSEs.
#
# Mirrors 04_compare.R (WAIC + PP-RMSE, ranked by their mean rank).
# Outputs:
#   outputs/overall/comparison/model_comparison.rds / .csv
#   outputs/overall/figures/comparison/model_comparison.png

suppressMessages({ library(here); library(dplyr); library(ggplot2) })
markers  <- c("622I", "675V", "561H")
comp_dir <- here("outputs", "overall", "comparison")
fig_dir  <- here("outputs", "overall", "figures", "comparison")
dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,  recursive = TRUE, showWarnings = FALSE)

skip <- c("subset_idx.rds", "fit_info.rds")
ids  <- unique(unlist(lapply(markers, function(mk) {
  ff <- list.files(here("outputs", mk, "models"), pattern = "[.]rds$")
  sub("[.]rds$", "", setdiff(ff, skip))
})))

rows <- lapply(ids, function(id) {
  waic <- 0; sse <- 0; ntot <- 0; spec <- NULL; ok <- TRUE
  for (mk in markers) {
    f <- here("outputs", mk, "models", paste0(id, ".rds"))
    if (!file.exists(f)) { ok <- FALSE; next }
    o <- readRDS(f); spec <- o$model_spec; n <- o$data_used$N
    waic <- waic + o$metrics$waic
    sse  <- sse + o$metrics$pp_rmse^2 * n      # marker SSE = rmse^2 * n
    ntot <- ntot + n
  }
  if (!ok) return(NULL)
  data.frame(model = id, kernel = spec$kernel,
             temporal = spec$temporal, group = spec$group, nugget = as.logical(spec$nugget),
             total_waic = waic, pooled_rmse = sqrt(sse / ntot), stringsAsFactors = FALSE)
})
# Rank by WAIC (the primary, well-separated criterion). PP-RMSE is reported for
# reference but NOT used for ordering: among the leaders it differs by ~1e-4
# (Monte-Carlo noise), so rank-averaging it with WAIC would let that noise
# reorder models with large, meaningful WAIC gaps.
summary_df <- do.call(rbind, rows) |>
  mutate(d_waic = total_waic - min(total_waic),
         d_rmse = pooled_rmse - min(pooled_rmse)) |>
  arrange(total_waic)

saveRDS(list(summary = summary_df), file.path(comp_dir, "model_comparison.rds"))
write.csv(summary_df, file.path(comp_dir, "model_comparison.csv"), row.names = FALSE)
cat("── Overall comparison (ranked by total WAIC) ──\n")
print(summary_df[, c("model", "total_waic", "d_waic", "pooled_rmse", "d_rmse")],
      row.names = FALSE, digits = 4)

# ── Two-panel dot plot: WAIC and PP-RMSE, difference from best (matches 04) ──────
pd  <- summary_df[order(summary_df$total_waic), ]
lev <- rev(pd$model)
mk_long <- function(col, lab) data.frame(
  model = factor(pd$model, levels = lev), kernel = pd$kernel,
  temporal = pd$temporal, metric = lab, delta = pd[[col]] - min(pd[[col]]))
long <- rbind(mk_long("total_waic", "WAIC (total)"), mk_long("pooled_rmse", "PP-RMSE (pooled)"))
long$metric <- factor(long$metric, levels = c("WAIC (total)", "PP-RMSE (pooled)"))
kernel_cols <- c(exp = "#1b9e77", matern32 = "#d95f02", matern52 = "#7570b3", sqexp = "#e7298a")

p <- ggplot(long, aes(delta, model, colour = kernel, shape = temporal)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_point(size = 2.8, stroke = 0.8) +
  facet_wrap(~metric, scales = "free_x") +
  scale_colour_manual(values = kernel_cols, name = "Kernel") +
  scale_shape_manual(values = c(AR1 = 16, RW = 17), name = "Temporal") +
  labs(title = "Joint (hierarchical-l_space) fits — overall model comparison",
       subtitle = "Ordered by total WAIC (primary). PP-RMSE shown for reference; its spread among the leaders is ~1e-4 (noise).",
       x = "difference from best model", y = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "right", plot.subtitle = element_text(size = 8.5))
ggsave(file.path(fig_dir, "model_comparison.png"), p, width = 10, height = 4, dpi = 150)
cat(sprintf("\nBest model: %s\nSaved %s\n", summary_df$model[1],
            file.path(fig_dir, "model_comparison.png")))
