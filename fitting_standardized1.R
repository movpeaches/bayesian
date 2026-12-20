# Load the required packages
library(cmdstanr)
library(posterior)
library(bayesplot)

# Load the observed dataset
df <- read.csv("df_50.csv")

# Check the number of observations and learners
nrow(df)
length(unique(df$subj))

# Calculate the mean and standard deviation of practice
practice_mean <- mean(df$practice)
practice_sd <- sd(df$practice)

# Standardize practice using the same transformation as Model 2
df$practice_z <- (df$practice - practice_mean) / practice_sd

# Inspect standardized practice
summary(df$practice_z)

# Verify that standardized practice has mean 0 and SD 1
mean(df$practice_z)
sd(df$practice_z)


# Prepare data for the fully hierarchical Model 1
data_model1_standardized <- list(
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

# Compile the standardized hierarchical Model 1
model1_standardized <- cmdstan_model(
  "model1_standardized.stan"
)


# Fit Model 1 using standardized practice
# Use the same sampling settings as final Model 2
fit_model1_standardized_final <- model1_standardized$sample(
  data = data_model1_standardized,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.99,
  max_treedepth = 12
)

# Save the fitted model
fit_model1_standardized_final$save_object(
  file = "fit_model1_standardized_final.rds"
)


# Define the population-level parameters of Model 1
params_m1_standardized <- c(
  "alpha_h",
  "beta_h",
  "alpha_b",
  "beta_b",
  "sigma_h",
  "sigma_b"
)

# Check divergences, maximum tree depth and E-BFMI
fit_model1_standardized_final$diagnostic_summary()

# Summarise the population-level parameters
fit_model1_standardized_final$summary(
  variables = params_m1_standardized
)

# Obtain convergence diagnostics for all 106 estimated parameters
diagnostics_m1_standardized_final <-
  fit_model1_standardized_final$summary(
    variables = c(
      params_m1_standardized,
      "z_h",
      "z_b"
    )
  )

# Check maximum R-hat
max(diagnostics_m1_standardized_final$rhat)

# Check minimum bulk ESS
min(diagnostics_m1_standardized_final$ess_bulk)

# Check minimum tail ESS
min(diagnostics_m1_standardized_final$ess_tail)