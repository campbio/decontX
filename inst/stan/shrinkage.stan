functions {

  // The native profiles r use the centred stick-breaking transform that
  // Stan used for simplex[] up to 2.36 (Stan Math 5.0), written out here
  // with the same operations. Stan 2.37 changed its built-in transform,
  // and decontPro's variational fit depends on it (ADR-0011, #153).

  // The simplex of N values for the N - 1 free values y
  vector stick_breaking_simplex(vector y) {
    int Km1 = rows(y);
    vector[Km1 + 1] x;
    real stick_len = 1;
    for (k in 1:Km1) {
      real adj = y[k] - log(Km1 - k + 1);
      x[k] = stick_len * inv_logit(adj);
      stick_len -= x[k];
    }
    x[Km1 + 1] = stick_len;
    return x;
  }

  // Log absolute Jacobian determinant of stick_breaking_simplex(y). It
  // equals sum(log(x)) up to rounding, but is computed with Stan Math
  // 5.0's steps so that fits match Stan 2.36's. The name must not end in
  // _jacobian: stanc 2.37 and later allow such functions only in
  // transformed parameters.
  real stick_breaking_log_abs_det(vector y) {
    int Km1 = rows(y);
    real stick_len = 1;
    real lj = 0;
    for (k in 1:Km1) {
      real adj = y[k] - log(Km1 - k + 1);
      lj += log(stick_len) - log1p_exp(-adj) - log1p_exp(adj);
      stick_len -= stick_len * inv_logit(adj);
    }
    return lj;
  }

}


data {

  int N; // Num of genes
  int M; // Num of samples
  int K; // Num of cell types

  array[M] int<lower = 1> cell_type; // Cell type label

  array[N, M] int<lower = 0> counts;

  array[M] int<lower = 1> OC;

  int<lower = 0, upper = 1> run_estimation; // estimate model vs. generate prior predictive

  simplex[N] p;

  real delta_sd;
  real background_sd;

}


parameters {

  array[K] vector[N - 1] r_free; // Free values of the native count rates

  array[N] vector<lower = 0, upper = 0.5>[M] background;

  array[M] vector<lower = 0, upper = 1>[N] delta;

  vector<lower = 0, upper = 1>[M] delta_mean;
  vector<lower = 0, upper = 0.5>[N] background_mean;

  real<lower = 0> tau_a;
  real<lower = 0> tau_b;

}


transformed parameters {

  array[K] simplex[N] r; // Native count rate

  for (k in 1:K) {
    r[k] = stick_breaking_simplex(r_free[k]);
  }

}


model {

  for (k in 1:K) {
    target += stick_breaking_log_abs_det(r_free[k]);
  }

  tau_a ~ normal(0, delta_sd);
  tau_b ~ normal(0, background_sd);



  for(m in 1:M){
    delta[m] ~ normal(delta_mean[m], tau_a);
  }


  // background_mean ~ normal(0.05, 1e-1);

  for(n in 1:N){
    background[n] ~ normal(background_mean[n], tau_b);
  }


  // Likelihood
  if (run_estimation == 1){

    for(n in 1:N){
      for(m in 1:M){

        counts[n, m] ~ poisson(OC[m]*(1-background[n, m])*delta[m, n]*p[n] +
                               OC[m]*(1-background[n, m])*(1-delta[m, n])*r[cell_type[m],n] +
                               OC[m]*background[n, m]);
      }
    }

  }

}
