# LOAD THE REQUIRED PACKAGES ------------------------------

library(cmdstanr)
library(loo)
library(posterior)


# LOAD THE OBSERVED DATA ----------------------------------

df <- read.csv("df_50.csv")

# Check the number of observations and participants
N <- nrow(df)
J <- max(df$subj)

N
J


# LOAD THE FINAL STANDARDIZED MODELS ----------------------

# Load Model 1 fitted to the observed data
fit_m1 <- readRDS(
  "fit_model1_standardized_final.rds"
)

# Load Model 2 fitted to the observed data
fit_m2 <- readRDS(
  "fit_model2_standardized_final.rds"
)

# MODEL 1: PSIS-LOO ---------------------------------------

# Calculate approximate leave-one-out cross-validation
loo_m1 <- fit_m1$loo()

# Display the cross-validation results
print(loo_m1)

# Inspect the Pareto k diagnostics
pareto_k_table(loo_m1)

# Plot the Pareto k values
plot(loo_m1, diagnostic = "k")

# Identify observations with problematic Pareto k values
pareto_k_ids(loo_m1, threshold = 0.7)

# Save the cross-validation results
saveRDS(
  loo_m1,
  file = "loo_model1_standardized.rds"
)


# MODEL 2: PSIS-LOO ---------------------------------------

# Calculate approximate leave-one-out cross-validation
loo_m2 <- fit_m2$loo()

# Display the cross-validation results
print(loo_m2)

# Inspect the Pareto k diagnostics
pareto_k_table(loo_m2)

# Plot the Pareto k values
plot(loo_m2, diagnostic = "k")

# Identify observations with problematic Pareto k values
pareto_k_ids(loo_m2, threshold = 0.7)

# Save the cross-validation results
saveRDS(
  loo_m2,
  file = "loo_model2_standardized.rds"
)


# COMPARE THE TWO MODELS ----------------------------------

# Compare expected out-of-sample predictive performance
comparison_loo <- loo_compare(
  list(
    "Model 1" = loo_m1,
    "Model 2" = loo_m2
  )
)

# Display ELPD differences and their standard errors
print(comparison_loo)

# Save the model comparison
saveRDS(
  comparison_loo,
  file = "comparison_loo_standardized.rds"
)




# RECONSTRUCT THE ORIGINAL STAN DATA ----------------------

# Standardize practice exactly as during model fitting
practice_mean <- mean(df$practice)
practice_sd <- sd(df$practice)

df$practice_z <- (df$practice - practice_mean) / practice_sd

# Reconstruct the original data used for both models
data_standardized <- list(
  N = nrow(df),
  J = max(df$subj),
  subj = df$subj,
  relatedness = df$relatedness,
  practice = df$practice_z,
  time = df$time_days,
  trials = df$session_seen,
  correct = df$session_correct,
  onlyprior = 0
)

# Save the original Stan data as a permanent JSON file
cmdstanr::write_stan_json(
  data_standardized,
  file = "data_standardized.json"
)


# RESTORE ORIGINAL STAN DATA FILES ------------------------

# Moment matching requires access to the original Stan data.
# Temporary JSON files may disappear after restarting R.

# Retrieve the original data paths for both fitted models
data_path_m1 <- fit_m1$data_file()
data_path_m2 <- fit_m2$data_file()

# Recreate the original directories if necessary
dir.create(
  dirname(data_path_m1),
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  dirname(data_path_m2),
  recursive = TRUE,
  showWarnings = FALSE
)

# Restore the original JSON file for Model 1
file.copy(
  from = "data_standardized.json",
  to = data_path_m1,
  overwrite = TRUE
)

# Restore the original JSON file for Model 2
file.copy(
  from = "data_standardized.json",
  to = data_path_m2,
  overwrite = TRUE
)

# Verify that both JSON files exist and are not empty
stopifnot(
  file.exists(data_path_m1),
  file.exists(data_path_m2),
  file.info(data_path_m1)$size > 0,
  file.info(data_path_m2)$size > 0
)



# MOMENT MATCHING -----------------------------------------

# Apply moment matching to Model 1
loo_m1_mm <- fit_m1$loo(moment_match = TRUE)

# Apply moment matching to Model 2
loo_m2_mm <- fit_m2$loo(moment_match = TRUE)


# Compare the number of problematic Pareto k values
# before and after moment matching

data.frame(
  model = c("Model 1", "Model 2"),
  
  flagged = c(
    sum(loo_m1$diagnostics$pareto_k > 0.7),
    sum(loo_m2$diagnostics$pareto_k > 0.7)
  ),
  
  flagged_after = c(
    sum(loo_m1_mm$diagnostics$pareto_k > 0.7),
    sum(loo_m2_mm$diagnostics$pareto_k > 0.7)
  )
)


# Compare the models after moment matching
(cmp <- loo_compare(
  list(
    "Model 1" = loo_m1_mm,
    "Model 2" = loo_m2_mm
  )
))


# Display the final PSIS-LOO results
print(loo_m1_mm)
print(loo_m2_mm)

# Inspect the corrected Pareto k diagnostics
pareto_k_table(loo_m1_mm)
pareto_k_table(loo_m2_mm)


# Save Model 1 cross-validation results
saveRDS(
  loo_m1_mm,
  file = "loo_model1_standardized_mm.rds"
)

# Save Model 2 cross-validation results
saveRDS(
  loo_m2_mm,
  file = "loo_model2_standardized_mm.rds"
)

# Save the final model comparison
saveRDS(
  cmp,
  file = "comparison_loo_standardized_final.rds"
)