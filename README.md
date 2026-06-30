# DR Hotspot Analysis

Spatiotemporal Bayesian analysis of K13 antimalarial-resistance markers in aast Africa, by exact Gaussian-process MCMC.

## Overview

Three K13 mutations associated with artemisinin partial resistance are modelled
**jointly** across space and time:

| Marker | Region | Bounding box (lon / lat) |
|--------|--------|--------------------------|
| **622I** | Ethiopia / Horn of Africa | 30–45 / 4–18 |
| **675V** | DRC / Uganda | 28–38 / −1–6 |
| **561H** | Tanzania / DRC border | 27–33 / −5–1 |

Site-level prevalence data come from the [STAVE](https://github.com/IDEELResearch/scrub)
dataset (pinned to commit `2d85d02`), filtered to 2010 onward; one row is one
prevalence estimate per site-visit.

The analysis fits a family of separable space-time Gaussian-process (GP) models to
binomial prevalence under a logit link, using **exact full-N MCMC** (Stan / NUTS) —
no INLA/SPDE or other approximation. All three markers are fit in a **single joint
model** that shares the spatial length scale across markers through a hierarchical
(random-effect) prior, while keeping every other parameter marker-specific. Model
comparison (WAIC + posterior-predictive RMSE) selects the best covariance
structure, which is then used to produce posterior maps of mean prevalence and
uncertainty on a dense spatiotemporal prediction grid.

**Selected model: `const_AR1_exp_nug`** — an exponential spatial kernel with a
separable continuous-time AR1 temporal term, an observation nugget, and an
intercept-only mean. It wins outright on joint WAIC (top-4 are all AR1·exp,
ΔWAIC ≤ 6.6, then a ~15-point gap to the next cluster).

## The joint model

A single Stan fit (`R/stan_models/gp.stan`) stacks all three markers.
Because the markers occupy disjoint regions, the joint covariance is
**block-diagonal**, so the per-gradient cost is Σ O(N_m³), not O((ΣN)³). Sharing is
at the hyperparameter level only:

- `log l_space[m] ~ Normal(mu_ls, tau_ls)` — hierarchical spatial length scale
  (non-centred), pooled across markers;
- everything else — `alpha` (mean), `sigma2` (GP variance), `l_time` (AR1
  temporal scale), `sigma2_n` (nugget), and the latent field — is **per marker**.

One latent value is fitted per observation (non-centred parameterisation), with a
logit-binomial likelihood.

### Model suite (32 structures)

Models vary along four independent axes (`R/00_registry.R`):

| Axis | Options |
|------|---------|
| **Spatial kernel** | `exp` (ν=½), `matern32` (ν=1), `matern52` (ν=2), `sqexp` |
| **Temporal** | `AR1` (continuous-time AR1/OU, fitted `l_time`); `RW` (non-stationary random-walk / Wiener covariance) |
| **Mean** | `const` (intercept only); `lintrend` (intercept + linear time trend) |
| **Nugget** | with / without iid logit-scale observation noise |

4 × 2 × 2 × 2 = **32 models**. Model id scheme:
`<const|lintrend>_<AR1|RW>_<kernel>[_nug]`.

> **Convergence note.** All structures sample cleanly except the four
> `sqexp`+nugget fits, which are degenerate at full N (R̂ up to ~1.8). They rank
> ΔWAIC 37–57, so they do not affect model selection; they are retained in the
> suite for completeness.

## Pipeline

| Script | Purpose |
|--------|---------|
| `R/00_registry.R` | The 32-model registry (`stan_models_all`) |
| `R/01_filter_data.R` | Download/filter STAVE to the three regions; write `data_clean/`; exploratory data plots |
| `R/02_fit.R` | Joint fit of all three markers for one structure (hierarchical `l_space`); writes per-marker objects to `outputs/<marker>/` |
| `R/03_predict.R` | Exact GP kriging on the prediction grid |
| `R/04_compare.R` | Per-marker WAIC + PP-RMSE comparison |
| `R/05_plot_maps.R` | Posterior mean / uncertainty / exceedance map panels + summary plots |
| `R/06_compare_overall.R` | Overall comparison (total joint WAIC + pooled PP-RMSE) |
| `R/07_falloff.R` | 3-marker prevalence fall-off + detection power vs distance from a hotspot |
| `R/marker_config.R` | Per-marker bounding boxes and grids (sourced by all scripts) |

### Running it

```sh
# Fit the selected structure for all three markers, then run downstream
# (predict -> compare -> maps) + overall comparison + fall-off:
./run.sh

# Or fit the full 32-structure suite (3 concurrent workers, resumable):
./run_all.sh
```

`02_fit.R` takes an optional registry id (default `const_AR1_exp_nug`):

```sh
Rscript R/02_fit.R const_AR1_exp_nug
```

`renice_run.sh` keeps a long run at `nice 19` so the machine stays usable.

## Repository layout

```
data_raw/            raw inputs — sf_admin0_africa.rds (do not edit)
data_clean/          processed prevalence + sf per marker (written by 01_filter_data.R)
R/
  00_registry.R        32-model registry
  01_filter_data.R     data preparation + exploratory plots
  02_fit.R             joint hierarchical fit
  03_predict.R         exact GP kriging
  04_compare.R         per-marker comparison
  05_plot_maps.R       posterior map panels + summaries
  06_compare_overall.R overall comparison
  07_falloff.R         3-marker fall-off + detection power
  marker_config.R      per-marker config
  stan_models/gp.stan  the joint model
run.sh                 fit selected structure + downstream
run_all.sh             fit full 32-structure suite (resumable)
renice_run.sh          keep a run at nice 19
outputs/
  <marker>/            per-marker slice of the joint fit
    comparison/  model_comparison.csv (+ .rds)
    figures/     maps/<model_id>/ panels, summary_*.png, comparison/
    models/        fitted objects        (git-ignored — regenerable)
    predictions/   kriging predictions   (git-ignored — regenerable)
  overall/             overall comparison + fall-off + length-scale figures
notes/               working notes
CLAUDE.md            detailed project log / decision history
```

### Regenerating ignored outputs

Fitted-model and prediction `.rds` objects (the bulk of the disk footprint) are
**git-ignored** and rebuilt by the pipeline. Figures and the small comparison
tables are committed. To regenerate everything from scratch, run
`./run_all.sh` (or `./run.sh` for just the selected model).

## Notation

- **Separable space-time:** K((s,t),(s′,t′)) = σ² · C_s(‖s−s′‖; ℓ_s) · C_t(|t−t′|; ℓ_t).
- **AR1 (continuous-time):** stationary OU temporal correlation with fitted length
  scale ℓ_t.
- **RW:** non-stationary random-walk / Wiener temporal covariance (a true
  space-time interaction, no temporal length scale).
- **Nugget:** iid logit-scale observation noise σ²_n added to the diagonal.
