data {
  // Number of observations and learners
  int<lower=1> N;
  int<lower=1> J;

  // Learner index and linguistic relatedness
  array[N] int<lower=1, upper=J> subj;
  array[N] int<lower=0, upper=1> relatedness;

  // Standardized practice can take negative values
  vector[N] practice;

  // Retention interval in days
  vector<lower=0>[N] time;

  // Observed recall outcomes
  array[N] int<lower=1> trials;
  array[N] int<lower=0> correct;

  // Switch for prior predictive simulation
  int<lower=0, upper=1> onlyprior;
  
  // Sensitivity analysis parameters
  real<lower=0> sd_beta_h1;
  real<lower=0> sd_beta_h2;
  real<lower=0> sd_beta_h3;
  real<lower=0> sd_alpha_h;
  real<lower=0> sd_alpha_b;
  real<lower=0> sd_u_h;
  real<lower=0> sd_u_b;
}

parameters {
  // Population-level half-life parameters
  real alpha_h;
  real beta_h1;
  real beta_h2;
  real beta_h3;

  // Population-level initial memory strength
  real alpha_b;

  // Standard deviations of learner-level effects
  real<lower=0> sigma_h;
  real<lower=0> sigma_b;

  // Standardized learner-level effects
  vector[J] z_h;
  vector[J] z_b;
}

transformed parameters {
  // Non-centered learner-level random effects
  vector[J] u_h = sigma_h * z_h;
  vector[J] u_b = sigma_b * z_b;

  // Initial memory strength, half-life and recall probability
  vector<lower=0, upper=1>[N] b;
  vector<lower=0>[N] h;
  vector<lower=0, upper=1>[N] R;

  for (n in 1:N) {

    // Initial memory strength with learner-level variation
    b[n] = inv_logit(alpha_b + u_b[subj[n]]);

    // Half-life as a function of standardized practice,
    // relatedness, their interaction and learner effects
    h[n] = pow(2, alpha_h +
                  beta_h1 * practice[n] +
                  beta_h2 * relatedness[n] +
                  beta_h3 * relatedness[n] * practice[n] +
                  u_h[subj[n]]);

    // Recall probability
    R[n] = b[n] * pow(2, -time[n] / h[n]);
  }
}

model {
  // Prior for the half-life intercept
  target += normal_lpdf(alpha_h | -0.5, sd_alpha_h);

  // Priors for the practice, relatedness and interaction effects
  target += normal_lpdf(beta_h1 | 0.5, sd_beta_h1);
  target += normal_lpdf(beta_h2 | 0.5, sd_beta_h2);
  target += normal_lpdf(beta_h3 | 0.5, sd_beta_h3);

  // Prior for initial memory strength
  target += normal_lpdf(alpha_b | 3, sd_alpha_b);

  // Half-normal priors for learner-level standard deviations
  target += normal_lpdf(sigma_h | 0, sd_u_h)
            - normal_lccdf(0 | 0, 1);

  target += normal_lpdf(sigma_b | 0, sd_u_b)
            - normal_lccdf(0 | 0, 1);

  // Standard normal priors for standardized learner effects
  target += normal_lpdf(z_h | 0, 1);
  target += normal_lpdf(z_b | 0, 1);

  // Binomial likelihood
  if (!onlyprior) {
    target += binomial_lpmf(correct | trials, R);
  }
}

generated quantities {
  // Generate posterior predictive observations
  array[N] int correct_pred;

  // Store pointwise log-likelihood for cross-validation
  vector[N] log_lik;

  for (n in 1:N) {

    // Simulate recall outcomes
    correct_pred[n] = binomial_rng(trials[n], R[n]);

    // Calculate pointwise log-likelihood
    log_lik[n] = binomial_lpmf(correct[n] | trials[n], R[n]);
  }
}


