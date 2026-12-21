# LOAD THE REQUIRED PACKAGES ------------------------------

library(dplyr)
library(cmdstanr)
library(bayesplot)
library(bcogsci)
library(posterior)

# Set the random seed for reproducibility
set.seed(123)


# LOAD THE DATASET ----------------------------------------

# Select df_50.csv
df <- read.csv("df_50.csv")


# CREATE PARTICIPANT INDICES ------------------------------

df$subj <- as.integer(
  factor(df$user_id)
)


# STANDARDIZE PRACTICE ------------------------------------

# Calculate the mean and standard deviation of raw practice
practice_mean <- mean(df$practice)
practice_sd <- sd(df$practice)

# Standardize practice in the same way as the final model
df$practice_z <- (df$practice - practice_mean) / practice_sd


# RETAIN THE EXPERIMENTAL DESIGN ---------------------------

N <- nrow(df)
J <- max(df$subj)

subj <- df$subj
interval <- df$time_days
practice <- df$practice_z
relatedness <- df$relatedness
trials <- df$session_seen

# Check the experimental design
N
J
summary(practice)
summary(interval)
table(relatedness)

# Verify that standardized practice has mean 0 and SD 1
mean(practice)
sd(practice)

# SCENARIO 1: TYPICAL PARAMETER VALUES ---------------------


# TRUE PARAMETER VALUES -----------------------------------

# Half-life intercept at average practice
alpha_h_true <- 9

# Effect of standardized practice for unrelated languages
beta_h1_true <- 0.5

# Effect of linguistic relatedness at average practice
beta_h2_true <- 1.2

# Interaction between practice and linguistic relatedness
beta_h3_true <- 0.5

# Initial memory strength intercept
alpha_b_true <- 2.7

# Learner-level standard deviations
sigma_h_true <- 1.8
sigma_b_true <- 0.9


# SIMULATE THE HIERARCHICAL STRUCTURE ----------------------

# Simulate participant-specific effects
u_b <- rnorm(J, 0, sigma_b_true)
u_h <- rnorm(J, 0, sigma_h_true)


# SIMULATE THE RESPONSES -----------------------------------

# Initial memory strength
# Relatedness does not affect initial memory strength
b_n <- plogis(
  alpha_b_true +
    u_b[subj]
)

# Log2 memory half-life
# Include practice, relatedness and their interaction
log2_h_n <- alpha_h_true +
  beta_h1_true * practice +
  beta_h2_true * relatedness +
  beta_h3_true * relatedness * practice +
  u_h[subj]

# Recall probability
R_n <- b_n * 2^(-interval * 2^(-log2_h_n))

# Simulate correct answers
correct_sim <- rbinom(
  N,
  size = trials,
  prob = R_n
)


# CHECK THE SIMULATED DATA ---------------------------------

# Inspect the simulated memory parameters and responses
summary(b_n)
summary(log2_h_n)
summary(R_n)
summary(correct_sim)

# Overall simulated proportion of correct answers
sum(correct_sim) / sum(trials)

# Overall observed proportion of correct answers
sum(df$session_correct) / sum(trials)

# Check for invalid simulated values
sum(is.na(R_n))
sum(is.na(correct_sim))
sum(correct_sim > trials)


# DATA FOR PARAMETER RECOVERY ------------------------------

data_sim_model2 <- list(
  N = N,
  J = J,
  subj = subj,
  relatedness = relatedness,
  practice = practice,
  time = interval,
  trials = trials,
  correct = correct_sim,
  onlyprior = 0L
)


# COMPILE THE STAN MODEL -----------------------------------

# Compile the same standardized hierarchical Model 2
# used for fitting the observed data
model2 <- cmdstan_model(
  "model2_standardized.stan"
)


# RECOVER THE PARAMETERS -----------------------------------

fit_sim_model2 <- model2$sample(
  data = data_sim_model2,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.99,
  max_treedepth = 12,
  refresh = 0
)


# SAVE THE FITTED MODEL ------------------------------------

fit_sim_model2$save_object(
  file = "model2_standardized_v1_fit_recovery.rds"
)


# CHECK CONVERGENCE ----------------------------------------

# Check divergences, maximum tree depth and E-BFMI
fit_sim_model2$diagnostic_summary()

# Define the population-level parameters
params_m2 <- c(
  "alpha_b",
  "alpha_h",
  "beta_h1",
  "beta_h2",
  "beta_h3",
  "sigma_b",
  "sigma_h"
)

# Summarise the population-level parameters
fit_sim_model2$summary(
  variables = params_m2
)

# Obtain diagnostics for all estimated parameters
diagnostics_sim_model2 <- fit_sim_model2$summary(
  variables = c(params_m2, "z_h", "z_b")
)

# Check maximum R-hat
max(diagnostics_sim_model2$rhat)

# Check minimum bulk ESS
min(diagnostics_sim_model2$ess_bulk)

# Check minimum tail ESS
min(diagnostics_sim_model2$ess_tail)


# PARAMETER RECOVERY PLOT ----------------------------------

# Collect the true parameter values
true_values <- c(
  alpha_b = alpha_b_true,
  alpha_h = alpha_h_true,
  beta_h1 = beta_h1_true,
  beta_h2 = beta_h2_true,
  beta_h3 = beta_h3_true,
  sigma_b = sigma_b_true,
  sigma_h = sigma_h_true
)

# Extract posterior draws
draws_sim <- fit_sim_model2$draws(
  variables = names(true_values),
  format = "matrix"
)

# Ensure the parameter order matches the true values
draws_sim <- draws_sim[, names(true_values), drop = FALSE]

# Plot posterior distributions against the true values
mcmc_recover_hist(
  draws_sim,
  true = unname(true_values)
)


# SCENARIO 2: SMALL INTERACTION EFFECT ---------------------


# TRUE PARAMETER VALUES -----------------------------------

# Half-life intercept
alpha_h_true2 <- 9

# Main effect of standardized practice
beta_h1_true2 <- 0.5

# Main effect of linguistic relatedness
beta_h2_true2 <- 1.2

# Reduce the interaction between practice and relatedness
beta_h3_true2 <- 0.05

# Initial memory strength intercept
alpha_b_true2 <- 2.7

# Learner-level standard deviations
sigma_h_true2 <- 1.8
sigma_b_true2 <- 0.9


# SIMULATE THE HIERARCHICAL STRUCTURE ----------------------

# Set the random seed for Scenario 2
set.seed(124)

# Simulate participant-specific effects
u_b2 <- rnorm(J, 0, sigma_b_true2)
u_h2 <- rnorm(J, 0, sigma_h_true2)


# SIMULATE THE RESPONSES -----------------------------------

# Initial memory strength
b_n2 <- plogis(
  alpha_b_true2 +
    u_b2[subj]
)

# Log2 memory half-life
# Include the smaller interaction effect
log2_h_n2 <- alpha_h_true2 +
  beta_h1_true2 * practice +
  beta_h2_true2 * relatedness +
  beta_h3_true2 * relatedness * practice +
  u_h2[subj]

# Recall probability
R_n2 <- b_n2 * 2^(-interval * 2^(-log2_h_n2))

# Simulate correct answers
correct_sim2 <- rbinom(
  N,
  size = trials,
  prob = R_n2
)


# CHECK THE SIMULATED DATA ---------------------------------

# Inspect the simulated memory parameters and responses
summary(b_n2)
summary(log2_h_n2)
summary(R_n2)
summary(correct_sim2)

# Overall simulated proportion of correct answers
sum(correct_sim2) / sum(trials)

# Overall observed proportion of correct answers
sum(df$session_correct) / sum(trials)

# Check for invalid simulated values
sum(is.na(R_n2))
sum(is.na(correct_sim2))
sum(correct_sim2 > trials)


# DATA FOR PARAMETER RECOVERY ------------------------------

data_sim_model2_s2 <- list(
  N = N,
  J = J,
  subj = subj,
  relatedness = relatedness,
  practice = practice,
  time = interval,
  trials = trials,
  correct = correct_sim2,
  onlyprior = 0L
)


# RECOVER THE PARAMETERS -----------------------------------

fit_sim_model2_s2 <- model2$sample(
  data = data_sim_model2_s2,
  seed = 124,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.99,
  max_treedepth = 12,
  refresh = 0
)


# SAVE THE FITTED MODEL ------------------------------------

fit_sim_model2_s2$save_object(
  file = "model2_standardized_v2_fit_recovery.rds"
)


# CHECK CONVERGENCE ----------------------------------------

# Check divergences, maximum tree depth and E-BFMI
fit_sim_model2_s2$diagnostic_summary()

# Summarise the population-level parameters
fit_sim_model2_s2$summary(
  variables = params_m2
)

# Obtain diagnostics for all estimated parameters
diagnostics_sim_model2_s2 <- fit_sim_model2_s2$summary(
  variables = c(params_m2, "z_h", "z_b")
)

# Check maximum R-hat
max(diagnostics_sim_model2_s2$rhat)

# Check minimum bulk ESS
min(diagnostics_sim_model2_s2$ess_bulk)

# Check minimum tail ESS
min(diagnostics_sim_model2_s2$ess_tail)


# PARAMETER RECOVERY PLOT ----------------------------------

# Collect the true parameter values
true_values2 <- c(
  alpha_b = alpha_b_true2,
  alpha_h = alpha_h_true2,
  beta_h1 = beta_h1_true2,
  beta_h2 = beta_h2_true2,
  beta_h3 = beta_h3_true2,
  sigma_b = sigma_b_true2,
  sigma_h = sigma_h_true2
)

# Extract posterior draws
draws_sim2 <- fit_sim_model2_s2$draws(
  variables = names(true_values2),
  format = "matrix"
)

# Ensure the parameter order matches the true values
draws_sim2 <- draws_sim2[, names(true_values2), drop = FALSE]

# Plot posterior distributions against the true values
mcmc_recover_hist(
  draws_sim2,
  true = unname(true_values2)
)

# SCENARIO 3: VERY SLOW FORGETTING -------------------------


# TRUE PARAMETER VALUES -----------------------------------

# Increase the half-life intercept
alpha_h_true3 <- 12

# Main effect of standardized practice
beta_h1_true3 <- 0.5

# Main effect of linguistic relatedness
beta_h2_true3 <- 1.2

# Restore the interaction effect from Scenario 1
beta_h3_true3 <- 0.5

# Initial memory strength intercept
alpha_b_true3 <- 2.7

# Learner-level standard deviations
sigma_h_true3 <- 1.8
sigma_b_true3 <- 0.9


# SIMULATE THE HIERARCHICAL STRUCTURE ----------------------

# Set the random seed for Scenario 3
set.seed(125)

# Simulate participant-specific effects
u_b3 <- rnorm(J, 0, sigma_b_true3)
u_h3 <- rnorm(J, 0, sigma_h_true3)


# SIMULATE THE RESPONSES -----------------------------------

# Initial memory strength
b_n3 <- plogis(
  alpha_b_true3 +
    u_b3[subj]
)

# Log2 memory half-life
# Include the increased half-life intercept
log2_h_n3 <- alpha_h_true3 +
  beta_h1_true3 * practice +
  beta_h2_true3 * relatedness +
  beta_h3_true3 * relatedness * practice +
  u_h[subj] * 0 +
  u_h3[subj]

# Recall probability
R_n3 <- b_n3 * 2^(-interval * 2^(-log2_h_n3))

# Simulate correct answers
correct_sim3 <- rbinom(
  N,
  size = trials,
  prob = R_n3
)


# CHECK THE SIMULATED DATA ---------------------------------

# Inspect the simulated memory parameters and responses
summary(b_n3)
summary(log2_h_n3)
summary(R_n3)
summary(correct_sim3)

# Overall simulated proportion of correct answers
sum(correct_sim3) / sum(trials)

# Overall observed proportion of correct answers
sum(df$session_correct) / sum(trials)

# Check for invalid simulated values
sum(is.na(R_n3))
sum(is.na(correct_sim3))
sum(correct_sim3 > trials)


# DATA FOR PARAMETER RECOVERY ------------------------------

data_sim_model2_s3 <- list(
  N = N,
  J = J,
  subj = subj,
  relatedness = relatedness,
  practice = practice,
  time = interval,
  trials = trials,
  correct = correct_sim3,
  onlyprior = 0L
)


# RECOVER THE PARAMETERS -----------------------------------

fit_sim_model2_s3 <- model2$sample(
  data = data_sim_model2_s3,
  seed = 125,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.99,
  max_treedepth = 12,
  refresh = 0
)


# SAVE THE FITTED MODEL ------------------------------------

fit_sim_model2_s3$save_object(
  file = "model2_standardized_v3_fit_recovery.rds"
)


# CHECK COMPUTATION TIME -----------------------------------

fit_sim_model2_s3$time()


# CHECK CONVERGENCE ----------------------------------------

# Check divergences, maximum tree depth and E-BFMI
fit_sim_model2_s3$diagnostic_summary()

# Summarise the population-level parameters
fit_sim_model2_s3$summary(
  variables = params_m2
)

# Obtain diagnostics for all estimated parameters
diagnostics_sim_model2_s3 <- fit_sim_model2_s3$summary(
  variables = c(params_m2, "z_h", "z_b")
)

# Check maximum R-hat
max(diagnostics_sim_model2_s3$rhat)

# Check minimum bulk ESS
min(diagnostics_sim_model2_s3$ess_bulk)

# Check minimum tail ESS
min(diagnostics_sim_model2_s3$ess_tail)


# PARAMETER RECOVERY PLOT ----------------------------------

# Collect the true parameter values
true_values3 <- c(
  alpha_b = alpha_b_true3,
  alpha_h = alpha_h_true3,
  beta_h1 = beta_h1_true3,
  beta_h2 = beta_h2_true3,
  beta_h3 = beta_h3_true3,
  sigma_b = sigma_b_true3,
  sigma_h = sigma_h_true3
)

# Extract posterior draws
draws_sim3 <- fit_sim_model2_s3$draws(
  variables = names(true_values3),
  format = "matrix"
)

# Ensure the parameter order matches the true values
draws_sim3 <- draws_sim3[, names(true_values3), drop = FALSE]

# Plot posterior distributions against the true values
mcmc_recover_hist(
  draws_sim3,
  true = unname(true_values3)
)