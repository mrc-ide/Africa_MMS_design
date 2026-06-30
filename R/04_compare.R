# 04_compare.R — per-marker model comparison over the 32-model suite.
#
# Ranks by WAIC + PP-RMSE; LOO is also collected for reference. Writes a
# comparison object whose $summary schema is consumed by R/05_plot_maps.R.
#
# Outputs (for marker <marker>, e.g. 622I):
#   outputs/<marker>/comparison/model_comparison.rds / .csv
#   outputs/<marker>/figures/comparison/model_comparison.png

suppressMessages({ library(here); library(dplyr); library(ggplot2) })
source(here("R", "marker_config.R"))

marker    <- get_marker()
model_dir <- here("outputs", marker, "models")
comp_dir  <- here("outputs", marker, "comparison")
fig_dir   <- here("outputs", marker, "figures", "comparison")
dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,  recursive = TRUE, showWarnings = FALSE)

model_files <- list.files(model_dir, pattern = "\\.rds$", full.names = TRUE)
model_files <- model_files[!basename(model_files) %in% c("subset_idx.rds", "fit_info.rds")]
cat(sprintf("Found %d model fits\n", length(model_files)))

rows <- lapply(model_files, function(mf) {
  o <- readRDS(mf); m <- o$metrics; s <- o$model_spec
  cat(sprintf("  %-28s WAIC=%8.1f LOOIC=%8.1f PP-RMSE=%.4f  (Rhat=%.3f div=%d)\n",
              o$model_id, m$waic, m$looic, m$pp_rmse, m$max_rhat, m$n_divergent))
  data.frame(model_id = o$model_id, kernel = s$kernel, temporal = s$temporal,
             group = s$group, nugget = as.logical(s$nugget), label = s$label,
             waic = m$waic, looic = m$looic, elpd_loo = m$elpd_loo,
             pp_rmse = m$pp_rmse, max_rhat = m$max_rhat,
             n_divergent = m$n_divergent, runtime_s = o$runtime_secs,
             stringsAsFactors = FALSE)
})
summary_df <- do.call(rbind, rows)

# Rank by WAIC + PP-RMSE (mean of the two ranks; ties broken by WAIC).
summary_df <- summary_df |>
  mutate(d_waic = waic - min(waic, na.rm = TRUE),
         d_rmse = pp_rmse - min(pp_rmse, na.rm = TRUE),
         rank_waic = rank(waic, ties.method = "min"),
         rank_rmse = rank(pp_rmse, ties.method = "min"),
         mean_rank = (rank_waic + rank_rmse) / 2) |>
  arrange(mean_rank, waic)

cat("\n── Model comparison (ranked by WAIC + PP-RMSE) ─────────────────────────\n")
print(summary_df[, c("model_id", "waic", "d_waic", "pp_rmse", "mean_rank", "runtime_s")],
      row.names = FALSE, digits = 3)

saveRDS(list(summary = summary_df), file.path(comp_dir, "model_comparison.rds"))
write.csv(summary_df, file.path(comp_dir, "model_comparison.csv"), row.names = FALSE)

# ── Comparison dot-plot: colour = kernel, filled/open = nugget ──────────────────
pd <- summary_df[order(summary_df$mean_rank), ]
lev <- rev(pd$model_id)
mk_long <- function(col, lab) data.frame(
  model_id = factor(pd$model_id, levels = lev),
  kernel = pd$kernel, nugget = ifelse(pd$nugget, "with nugget", "no nugget"),
  metric = lab, delta = pd[[col]] - min(pd[[col]], na.rm = TRUE))
long <- rbind(mk_long("waic", "WAIC"), mk_long("pp_rmse", "PP-RMSE"))
long$metric <- factor(long$metric, levels = c("WAIC", "PP-RMSE"))

kernel_cols <- c(exp = "#1b9e77", matern32 = "#d95f02",
                 matern52 = "#7570b3", sqexp = "#e7298a")
p <- ggplot(long, aes(delta, model_id, colour = kernel, shape = nugget)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_point(size = 2.6, stroke = 0.7) +
  facet_wrap(~metric, scales = "free_x") +
  scale_colour_manual(values = kernel_cols, name = "Kernel") +
  scale_shape_manual(values = c("with nugget" = 16, "no nugget" = 1), name = NULL) +
  labs(title = sprintf("%s — model comparison (%d models)", marker, nrow(pd)),
       subtitle = "WAIC and PP-RMSE as difference from best (0 = best). Ranked by their average; best at top.",
       x = "difference from best model", y = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "right", axis.text.y = element_text(size = 8),
        plot.subtitle = element_text(size = 8.5))
ggsave(file.path(fig_dir, "model_comparison.png"), p, width = 10, height = 6, dpi = 150)

cat(sprintf("\nBest model: %s\n", summary_df$model_id[1]))
cat(sprintf("Saved: %s\n", file.path(comp_dir, "model_comparison.csv")))
