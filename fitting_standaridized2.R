# Load the required packages
library(cmdstanr)
library(posterior)
library(bayesplot)

# Load the observed dataset
df <- read.csv("df_50.csv")

# Check the number of observations and learners
nrow(df)
length(unique(df$subj))

# Calculate the mean and standard deviation of raw practice
practice_mean <- mean(df$practice)
practice_sd <- sd(df$practice)

# Standardize practice counts
df$practice_z <- (df$practice - practice_mean) / practice_sd

# Inspect standardized practice
summary(df$practice_z)

# Verify that standardized practice has mean 0 and SD 1
mean(df$practice_z)
sd(df$practice_z)



# Prepare data for the fully hierarchical Model 2
# using standardized practice
data_model2_standardized <- list(
  N = nrow(df),
  J = length(unique(df$subj)),
  subj = df$subj,
  relatedness = df$relatedness,
  practice = df$practice_z,
  time = df$time_days,
  trials = df$session_seen,
  correct = df$session_correct,
  onlyprior = 0
)

# Compile the fully hierarchical standardized Model 2
model2_standardized <- cmdstan_model(
  "model2_standardized.stan"
)

# Fit the fully hierarchical Model 2
# using standardized practice
fit_model2_standardized <- model2_standardized$sample(
  data = data_model2_standardized,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 500,
  iter_sampling = 250,
  adapt_delta = 0.99,
  max_treedepth = 12
)

# Save the fitted model
fit_model2_standardized$save_object(
  file = "fit_model2_standardized.rds"
)



# Define the population-level parameters
params_m2_standardized <- c(
  "alpha_h",
  "beta_h1",
  "beta_h2",
  "beta_h3",
  "alpha_b",
  "sigma_h",
  "sigma_b"
)

# Check sampler diagnostics
fit_model2_standardized$diagnostic_summary()

# Summarise the population-level parameters
fit_model2_standardized$summary(
  variables = params_m2_standardized
)

# Obtain diagnostics for all 107 estimated parameters
diagnostics_m2_standardized <-
  fit_model2_standardized$summary(
    variables = c(
      params_m2_standardized,
      "z_h",
      "z_b"
    )
  )

# Check maximum R-hat
max(diagnostics_m2_standardized$rhat)

# Check minimum bulk ESS
min(diagnostics_m2_standardized$ess_bulk)

# Check minimum tail ESS
min(diagnostics_m2_standardized$ess_tail)


# Refit the standardized hierarchical Model 2
# with more warmup and sampling iterations
fit_model2_standardized_final <- model2_standardized$sample(
  data = data_model2_standardized,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.99,
  max_treedepth = 12
)

# Save the final fitted model
fit_model2_standardized_final$save_object(
  file = "fit_model2_standardized_final.rds"
)


# Check sampler diagnostics
fit_model2_standardized_final$diagnostic_summary()

# Summarise the population-level parameters
fit_model2_standardized_final$summary(
  variables = params_m2_standardized
)

# Obtain diagnostics for all estimated parameters
diagnostics_m2_standardized_final <-
  fit_model2_standardized_final$summary(
    variables = c(
      params_m2_standardized,
      "z_h",
      "z_b"
    )
  )

# Check maximum R-hat
max(diagnostics_m2_standardized_final$rhat)

# Check minimum bulk ESS
min(diagnostics_m2_standardized_final$ess_bulk)

# Check minimum tail ESS
min(diagnostics_m2_standardized_final$ess_tail)

# Inspect trace plots
mcmc_trace(
  fit_model2_standardized_final$draws(
    variables = params_m2_standardized
  )
)

# Compare posterior distributions across chains
mcmc_dens_overlay(
  fit_model2_standardized_final$draws(
    variables = params_m2_standardized
  )
)