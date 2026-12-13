data {
  int<lower=1> N; int<lower=1> U;
  array[N] int<lower=1, upper=U> user;
  vector<lower=0>[N] t;  vector[N] x;  vector<lower=0, upper=1>[N] rel;
  array[N] int<lower=1> n_tot;  array[N] int<lower=0> y;
  int<lower=1, upper=2> model_id;
}
parameters {
  real alpha_a; real alpha_b; real alpha_h;
  real beta_b; real beta_h1; real beta_h2; real beta_h3;
  vector<lower=0>[3] tau;
  matrix[3, U] z;
}
transformed parameters {
  matrix[3, U] u = diag_pre_multiply(tau, z);
  vector[N] R;
  for (n in 1:N) {
    real a = inv_logit(alpha_a + u[1, user[n]]);
    real lb = alpha_b + u[2, user[n]];
    real lh = alpha_h + beta_h1 * x[n] + u[3, user[n]];
    if (model_id == 1) lb += beta_b * rel[n];
    else lh += beta_h2 * rel[n] + beta_h3 * rel[n] * x[n];
    real h = exp(log2() * lh);
    R[n] = fmin(fmax(a + (1 - a) * inv_logit(lb) * exp(-log2() * t[n] / h), 1e-6), 1 - 1e-6);
  }
}
model {
  alpha_a ~ normal(0, 1.5); alpha_b ~ normal(0, 1.5); alpha_h ~ normal(0, 2);
  beta_b ~ normal(0, 0.5);  beta_h1 ~ normal(0.5, 1);
  beta_h2 ~ normal(0, 0.5); beta_h3 ~ normal(0, 0.5);
  tau ~ normal(0, 1);  to_vector(z) ~ std_normal();
  y ~ binomial(n_tot, R);
}
generated quantities {
  vector[N] log_lik;
  for (n in 1:N) log_lik[n] = binomial_lpmf(y[n] | n_tot[n], R[n]);
}