data {
  int<lower=1> N;
  int<lower=1> J;

  array[N] int<lower=1, upper=J> subj;

  array[N] int<lower=0, upper=1> relatedness;

  vector<lower=0>[N] practice;
  vector<lower=0>[N] time;

  array[N] int<lower=1> trials;
  array[N] int<lower=0> correct;

  int<lower=0, upper=1> onlyprior;
  
  real<lower=0> sd_beta_h;
  real<lower=0> sd_beta_b;
  real<lower=0> sd_alpha_h;
  real<lower=0> sd_alpha_b;
  real<lower=0> sd_u_h;
  real<lower=0> sd_u_b;

}


parameters {
  real alpha_h;
  real beta_h;

  real alpha_b;
  real beta_b;

  real<lower=0> sigma_h;
  real<lower=0> sigma_b;

  vector[J] z_h;
  vector[J] z_b;
}



transformed parameters {

  // Individual learner effects
  vector[J] u_h = sigma_h * z_h;
  vector[J] u_b = sigma_b * z_b;

  // Memory parameters
  vector<lower=0, upper=1>[N] b;
  vector<lower=0>[N] h;
  vector<lower=0, upper=1>[N] R;

  for (n in 1:N) {

    // Initial memory strength
    b[n] = inv_logit(alpha_b +
                     beta_b * relatedness[n] +
                     u_b[subj[n]]);

    // Memory half-life
    h[n] = pow(2, alpha_h +
                  beta_h * practice[n] +
                  u_h[subj[n]]);

    // Recall probability
    R[n] = b[n] * pow(2, -time[n] / h[n]);
  }
}




model {

  // Priors for half-life
  target += normal_lpdf(alpha_h | -0.5, sd_alpha_h);
  target += normal_lpdf(beta_h | 0.5, sd_beta_h);

  // Priors for initial memory strength
  target += normal_lpdf(alpha_b | 3, sd_alpha_b);
  target += normal_lpdf(beta_b | 0, sd_beta_b);

  // Priors for participant-level standard deviations
  target += normal_lpdf(sigma_h | 0, sd_u_h)
            - normal_lccdf(0 | 0, 1);

  target += normal_lpdf(sigma_b | 0, sd_u_b)
            - normal_lccdf(0 | 0, 1);

  // Standardised individual learner effects
  target += normal_lpdf(z_h | 0, 1);
  target += normal_lpdf(z_b | 0, 1);

  // Likelihood
  if (!onlyprior) {
    target += binomial_lpmf(correct | trials, R);
  }
}


generated quantities {

  array[N] int correct_pred;

  for (n in 1:N) {

    correct_pred[n] = binomial_rng(trials[n], R[n]);

  }
}
