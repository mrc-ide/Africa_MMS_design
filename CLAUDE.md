# DR Hotspot Analysis — Project Log

Author: Bob Verity | Started: 2026-04-20

## Goal

Spatiotemporal analysis of K13 antimalarial-resistance markers in 
Africa. Fit Gaussian-process (GP) models, compare them (WAIC + posterior-predictive
RMSE), select the best-fitting structure, and produce posterior maps of mean
prevalence and uncertainty on a spatiotemporal prediction grid.

## Final approach

A **single joint (combined) exact-GP fit of all three markers** by full-N MCMC
(Stan / NUTS) — no INLA/SPDE or other approximation. One Stan fit per structure
stacks all three markers; because the markers occupy disjoint regions the joint
covariance is **block-diagonal** (per-gradient cost Σ O(N_m³), not O((ΣN)³)).
Sharing is at the hyperparameter level only: a hierarchical (random-effect) prior
on the spatial length scale, `log l_space[m] ~ Normal(mu_ls, tau_ls)` (non-centred);
everything else (`alpha`, `sigma2`, `l_time`, `sigma2_n`, latent field) is
per-marker. One latent value per observation (non-centred), logit-binomial
likelihood. Model code: `R/stan_models/gp.stan`.

**Selected model: `const_AR1_exp_nug`** — exponential spatial kernel, separable
continuous-time AR1 temporal term, observation nugget, intercept-only mean. It
wins outright on joint WAIC (top-4 are all AR1·exp, ΔWAIC ≤ 6.6, then a ~15-point
gap). Nugget + AR1 are the decisive features; the exponential (roughest) kernel
beats smoother kernels on WAIC (smooth kernels win PP-RMSE but lose WAIC — an
overfit signature). `const` ≈ `lintrend` throughout.

**Convergence:** all structures sample cleanly except the four `sqexp`+nugget
fits (degenerate at full N, R̂ up to ~1.8). They rank ΔWAIC 37–57, so do not
affect selection; retained in the suite for completeness with this caveat.

## Markers and regions

| Marker | Biology | Bounding box (lon / lat) |
|--------|---------|--------------------------|
| K13 622I | Ethiopia / Horn of Africa | 30–45 / 4–18 |
| K13 675V | DRC / Uganda | 28–38 / −1–6 |
| K13 561H | Tanzania / DRC border | 27–33 / −5–1 |

## Data

- Source: STAVE dataset pinned to commit `2d85d02` of IDEELResearch/scrub
- Filtered to 2010 onward; one row = one prevalence estimate per site-visit
- Raw shapefile: `data_raw/sf_admin0_africa.rds`
- Processed per-marker prevalence + sf: `data_clean/` (written by `01_filter_data.R`)

## Model suite (32 structures)

4 kernels × 2 temporal × 2 mean × 2 nugget = 32 (`R/00_registry.R`).
- **Spatial kernel:** `exp` (ν=½), `matern32` (ν=1), `matern52` (ν=2), `sqexp`.
- **Temporal:** `AR1` = continuous-time AR1/OU (fitted `l_time`); `RW` =
  non-stationary random-walk / Wiener covariance (a true space-time interaction,
  no temporal length scale).
- **Mean:** `const` = intercept only; `lintrend` = intercept + linear time trend.
- **Nugget:** optional iid logit-scale observation noise.

Model id scheme: `<const|lintrend>_<AR1|RW>_<kernel>[_nug]`. Only the AR1 models
have an interpretable temporal length scale.

## Pipeline

| Script | Purpose |
|--------|---------|
| `R/00_registry.R` | 32-model registry (`stan_models_all`) |
| `R/01_filter_data.R` | Filter STAVE to the three regions; write `data_clean/`; exploratory plots |
| `R/02_fit.R` | Joint fit of all 3 markers for one structure → `outputs/<marker>/` |
| `R/03_predict.R` | Exact GP kriging on the prediction grid |
| `R/04_compare.R` | Per-marker WAIC + PP-RMSE comparison |
| `R/05_plot_maps.R` | Posterior mean / uncertainty / exceedance map panels + summaries |
| `R/06_compare_overall.R` | Overall comparison (total joint WAIC + pooled PP-RMSE) |
| `R/07_falloff.R` | 3-marker prevalence fall-off + detection power vs distance |
| `R/marker_config.R` | Per-marker bounding boxes + grids (sourced by all scripts) |

Launchers: `run.sh` (selected structure + downstream), `run_all.sh`
(full 32-structure suite, 3-stream worker pool, resumable), `renice_run.sh`
(keeps a long run at nice 19).

## Output layout

```
outputs/
  <marker>/            per-marker slice of the joint fit
    comparison/  model_comparison.csv (+ small .rds)
    figures/     maps/<model_id>/ panels, summary_*.png, comparison/
    models/        fitted objects        (git-ignored — regenerable)
    predictions/   kriging predictions   (git-ignored — regenerable)
  overall/             overall comparison + fall-off + length-scale figures
```

Heavy fitted-model / prediction `.rds` are git-ignored (see `.gitignore`) and
rebuilt by the pipeline; figures and the small comparison tables are committed.
