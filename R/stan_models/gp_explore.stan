// gp_explore.stan — CONVERGENCE-EXPLORATION variant of gp.stan, aimed at the
// four degenerate sqexp+nugget joint fits. Identical model structure; only the
// numerical conditioning and a few priors are changed to attack the known
// squared-exponential pathology (near-singular covariance => max-treedepth
// saturation, tiny n_eff, 0 divergences):
//
//   1. diagonal jitter 1e-8 -> 1e-6   (condition the smooth-kernel Gram matrix)
//   2. mu_ls  Normal(log4, 0.5) -> Normal(log3, 0.4)   (discourage the large-
//      length-scale regime where sqexp K goes singular)
//   3. tau_ls Normal(0, 0.5)    -> Normal(0, 0.4)
//   4. sigma2_n lognormal(log.05, 1.0) -> lognormal(log.05, 0.7)  (tighten the
//      GP-variance vs nugget ridge)
//
// Everything else — likelihood, kernels, block-diagonal structure, non-centred
// hierarchy — is byte-for-byte the production model, so a converged fit here is
// directly comparable to the baseline.

functions {
  real spatial_corr(real d, real l, int kernel_type) {
    if (kernel_type == 1) {                       // exponential (Matern 1/2)
      return exp(-d / l);
    } else if (kernel_type == 2) {                // Matern 3/2
      real r = sqrt(3.0) * d / l;
      return (1.0 + r) * exp(-r);
    } else if (kernel_type == 3) {                // Matern 5/2
      real r = sqrt(5.0) * d / l;
      return (1.0 + r + square(r) / 3.0) * exp(-r);
    } else {                                      // squared exponential
      return exp(-0.5 * square(d / l));
    }
  }
}

data {
  int<lower=1>            M;
  int<lower=1>            N;
  array[M] int<lower=1>   Ns;
  array[M] int<lower=1>   start;
  array[N] int<lower=0>   y;
  array[N] int<lower=0>   nn;
  matrix[N, 2]            locs;
  vector[N]               times;
  int<lower=1, upper=4>   kernel_type;
  int<lower=1, upper=2>   temporal_type;   // 1=AR1, 2=RW
  int<lower=0, upper=1>   use_nugget;
  int<lower=1, upper=2>   model_group;     // 1=const, 2=intercept+slope
}

transformed data {
  matrix[N, N] dist_s = rep_matrix(0.0, N, N);
  matrix[N, N] dist_t = rep_matrix(0.0, N, N);
  matrix[N, N] rw_cov = rep_matrix(0.0, N, N);     // per-block normalised Wiener cov
  for (m in 1:M) {
    int s = start[m];
    int e = start[m] + Ns[m] - 1;
    real tmax = 1.0;
    for (i in s:e) if (times[i] > tmax) tmax = times[i];
    for (i in s:e) {
      for (j in s:e) {
        dist_s[i, j] = sqrt(square(locs[i, 1] - locs[j, 1]) +
                            square(locs[i, 2] - locs[j, 2]));
        dist_t[i, j] = abs(times[i] - times[j]);
        rw_cov[i, j] = fmin(times[i], times[j]) / tmax;
      }
    }
  }
}

parameters {
  real                 mu_ls;
  real<lower=0>        tau_ls;
  vector[M]            eta_ls;
  vector[M]            alpha;
  vector[M]            beta;            // used only if model_group == 2
  vector<lower=0>[M]   sigma2;
  vector<lower=0>[M]   l_time;          // used only if temporal_type == 1 (AR1)
  vector<lower=0>[M]   sigma2_n;
  vector[N]            z;
}

transformed parameters {
  vector[M] l_space;
  vector[N] g;
  for (m in 1:M)
    l_space[m] = exp(mu_ls + tau_ls * eta_ls[m]);

  for (m in 1:M) {
    int n = Ns[m];
    int s = start[m];
    int e = start[m] + Ns[m] - 1;
    matrix[n, n] Ds = dist_s[s:e, s:e];
    matrix[n, n] Dt = dist_t[s:e, s:e];
    matrix[n, n] Rw = rw_cov[s:e, s:e];
    matrix[n, n] K;
    for (i in 1:n) {
      for (j in i:n) {
        real ks = spatial_corr(Ds[i, j], l_space[m], kernel_type);
        real kt = (temporal_type == 1) ? exp(-Dt[i, j] / l_time[m]) : Rw[i, j];
        real c  = sigma2[m] * ks * kt;
        K[i, j] = c;
        K[j, i] = c;
      }
      K[i, i] += use_nugget * sigma2_n[m] + 1e-6;   // (1) jitter 1e-8 -> 1e-6
    }
    g[s:e] = cholesky_decompose(K) * z[s:e];
  }
}

model {
  mu_ls    ~ normal(log(3.0), 0.4);      // (2) was normal(log4, 0.5)
  tau_ls   ~ normal(0, 0.4);             // (3) was normal(0, 0.5)
  eta_ls   ~ std_normal();

  alpha    ~ normal(-6.907755, 1.0);
  beta     ~ normal(0, 0.25);
  sigma2   ~ lognormal(0.0, 1.0);
  l_time   ~ lognormal(log(3.0), 0.75);
  sigma2_n ~ lognormal(log(0.05), 0.7);  // (4) was lognormal(log.05, 1.0)
  z        ~ std_normal();

  for (m in 1:M) {
    int s = start[m];
    int e = start[m] + Ns[m] - 1;
    vector[Ns[m]] mu = (model_group == 1) ? rep_vector(alpha[m], Ns[m])
                                          : alpha[m] + beta[m] * times[s:e];
    y[s:e] ~ binomial_logit(nn[s:e], g[s:e] + mu);
  }
}

generated quantities {
  vector[N] log_lik;
  vector[N] p_fitted;
  for (m in 1:M) {
    int s = start[m];
    int e = start[m] + Ns[m] - 1;
    for (i in s:e) {
      real mu_i = (model_group == 1) ? alpha[m] : alpha[m] + beta[m] * times[i];
      log_lik[i]  = binomial_logit_lpmf(y[i] | nn[i], g[i] + mu_i);
      p_fitted[i] = inv_logit(g[i] + mu_i);
    }
  }
}
