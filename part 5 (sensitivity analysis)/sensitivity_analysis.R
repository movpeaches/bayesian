# load packages
library(dplyr)
library(tidyr)
library(fabricatr)
library(cmdstanr)
library(bayesplot)
library(ggplot2)
library(ggnewscale)
library(logspline)
library(posterior)

## load and preprocess the data
df <- read.csv("df_50.csv")

# Check the number of observations and learners
nrow(df) # should be 7003
length(unique(df$subj)) # should be 50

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


# primary prior settings, and fixed settings for priors we did not vary
primary_sd_b <- 0.5
primary_sd_h <- 1
primary_sd_h1 <- 1
primary_sd_h2 <- 1
primary_sd_h3 <- 1
fixed_prior_sds <- list(
  sd_alpha_h = 2,
  sd_alpha_b = 1,
  sd_u_h = 1,
  sd_u_b = 1
)

# Prepare data for the fully hierarchical Model 1
data_sensitivity_model_base <- list(
  N = nrow(df),
  J = length(unique(df$subj)),
  subj = df$subj,
  relatedness = df$relatedness,
  practice = df$practice_z,
  time = df$time_days,
  trials = df$session_seen,
  correct = df$session_correct,
  onlyprior = 0,
  # primary prior settings
  sd_alpha_h = fixed_prior_sds$sd_alpha_h,
  sd_alpha_b = fixed_prior_sds$sd_alpha_b,
  sd_u_h = fixed_prior_sds$sd_u_h,
  sd_u_b = fixed_prior_sds$sd_u_b
)

# standard deviations to vary in each prior of interest
sigmas <- c(0.25, 0.5, 1)

# compile  sensitivity models
mod1_sensitivity <- cmdstan_model("model1_sensitivity.stan")
mod2_sensitivity <- cmdstan_model("model2_sensitivity.stan")

# define functions for fitting models with varying priors
fit_model1_sensitivity <- function(sd_beta_b, sd_beta_h,
                                   fit_dir = "fits/model1_sensitivity") {
  dir.create(fit_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Filename records both varied SDs and avoids overwriting other fits.
  tag <- paste0(
    "sd_beta_b_", sd_beta_b,
    "__sd_beta_h_", sd_beta_h
  )
  fit_file <- file.path(fit_dir, paste0(tag, ".rds"))
  
  if (file.exists(fit_file)) {
    return(readRDS(fit_file))
  }
  
  stan_data <- c(
    data_sensitivity_model_base,
    list(sd_beta_b = sd_beta_b, sd_beta_h = sd_beta_h)
  )
  
  fit <- mod1_sensitivity$sample(
    data = stan_data,
    seed = 123,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 1000,
    iter_sampling = 2000,
    adapt_delta = 0.99,
    max_treedepth = 12,
    save_cmdstan_config = TRUE
  )
  
  fit$save_object(file = fit_file)
  fit
}


fit_model2_sensitivity <- function(sd_beta_h1, sd_beta_h2, sd_beta_h3,
                                   fit_dir = "fits/model2_sensitivity") {
  dir.create(fit_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Filename records both varied SDs and avoids overwriting other fits.
  tag <- paste0("h1_", sd_beta_h1, "__h2_", sd_beta_h2, "__h3_", sd_beta_h3)
  fit_file <- file.path(fit_dir, paste0(tag, ".rds"))
  
  if (file.exists(fit_file)) {
    return(readRDS(fit_file))
  }
  
  stan_data <- c(
    data_sensitivity_model_base,
    list(sd_beta_h1 = sd_beta_h1, sd_beta_h2 = sd_beta_h2, sd_beta_h3 = sd_beta_h3)
  )
  
  fit <- mod2_sensitivity$sample(
    data = stan_data,
    seed = 123,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 1000,
    iter_sampling = 2000,
    adapt_delta = 0.99,
    max_treedepth = 12,
    save_cmdstan_config = TRUE
  )
  
  fit$save_object(file = fit_file)
  fit
}

# load already fitted models
fits_beta_b <- setNames(
  lapply(sigmas, function(s)
    readRDS(file.path("fits/model1_sensitivity",
                      paste0("sd_beta_b_", s, "__sd_beta_h_", primary_sd_h, ".rds")))),
  as.character(sigmas))

fits_beta_h <- setNames(
  lapply(sigmas, function(s)
    readRDS(file.path("fits/model1_sensitivity",
                      paste0("sd_beta_b_", primary_sd_b, "__sd_beta_h_", s, ".rds")))),
  as.character(sigmas))

load_m2 <- function(h1, h2, h3)
  readRDS(file.path("fits/model2_sensitivity",
                    paste0("h1_", h1, "__h2_", h2, "__h3_", h3, ".rds")))

fits_beta_h1 <- setNames(lapply(sigmas, function(s) load_m2(s, primary_sd_h2, primary_sd_h3)), as.character(sigmas))
fits_beta_h2 <- setNames(lapply(sigmas, function(s) load_m2(primary_sd_h1, s, primary_sd_h3)), as.character(sigmas))
fits_beta_h3 <- setNames(lapply(sigmas, function(s) load_m2(primary_sd_h1, primary_sd_h2, s)), as.character(sigmas))

# refit model 1 with different priors
fits_beta_b <- setNames(
  lapply(sigmas, function(s) {
    fit_model1_sensitivity(
      sd_beta_b = s,
      sd_beta_h = primary_sd_h
    )
  }),
  as.character(sigmas)
)

fits_beta_h <- setNames(
  lapply(sigmas, function(s) {
    fit_model1_sensitivity(
      sd_beta_b = primary_sd_b,
      sd_beta_h = s
    )
  }),
  as.character(sigmas)
)

# refit model 2 with different priors

fits_beta_h1 <- setNames(
  lapply(sigmas, function(s) {
    fit_model2_sensitivity(
      sd_beta_h1 = s,
      sd_beta_h2 = primary_sd_h2,
      sd_beta_h3 = primary_sd_h3
    )
  }),
  as.character(sigmas)
)

fits_beta_h2 <- setNames(
  lapply(sigmas, function(s) {
    fit_model2_sensitivity(
      sd_beta_h2 = s,
      sd_beta_h1 = primary_sd_h1,
      sd_beta_h3 = primary_sd_h3
    )
  }),
  as.character(sigmas)
)

fits_beta_h3 <- setNames(
  lapply(sigmas, function(s) {
    fit_model2_sensitivity(
      sd_beta_h3 = s,
      sd_beta_h2 = primary_sd_h2,
      sd_beta_h1 = primary_sd_h1
    )
  }),
  as.character(sigmas)
)


# extract posterior summaries
summarize_sensitivity <- function(fits, parameter) {
  do.call(rbind, lapply(names(fits), function(s) {
    sm <- fits[[s]]$summary(parameter)
    
    data.frame(
      prior_sd = as.numeric(s),
      parameter = parameter,
      mean = sm$mean,
      median = sm$median,
      q5 = sm$q5,
      q95 = sm$q95,
      rhat = sm$rhat,
      ess_bulk = sm$ess_bulk
    )
  }))
}

beta_b_results <- summarize_sensitivity(fits_beta_b, "beta_b")
beta_h_results <- summarize_sensitivity(fits_beta_h, "beta_h")

beta_b_results
beta_h_results


beta_h1_results <- summarize_sensitivity(fits_beta_h1, "beta_h1")
beta_h2_results <- summarize_sensitivity(fits_beta_h2, "beta_h2")
beta_h3_results <- summarize_sensitivity(fits_beta_h3, "beta_h3")

beta_h1_results
beta_h2_results
beta_h3_results


### Bayes factor 


bf_savage_dickey <- function(fit, parameter, prior_mean, prior_sd,
                             null_value = 0) {
  draws <- fit$draws(parameter, format = "matrix")[, 1]
  
  post_density_at_null <- dlogspline(
    null_value,
    logspline(draws)
  )
  
  prior_density_at_null <- dnorm(
    null_value,
    mean = prior_mean,
    sd = prior_sd
  )
  
  log10(prior_density_at_null) - log10(post_density_at_null)
}

# BE for beta_b and beta_h (model 1)

bf_beta_b <- data.frame(
  prior_sd = sigmas,
  log10_BF10 = vapply(sigmas, function(s) {
    bf_savage_dickey(
      fits_beta_b[[as.character(s)]],
      parameter = "beta_b",
      prior_mean = 0,
      prior_sd = s
    )
  }, numeric(1))
)
bf_beta_b$BF10 <- 10^bf_beta_b$log10_BF10

bf_beta_h <- data.frame(
  prior_sd = sigmas,
  log10_BF10 = vapply(sigmas, function(s) {
    bf_savage_dickey(
      fits_beta_h[[as.character(s)]],
      parameter = "beta_h",
      prior_mean = 0.5,
      prior_sd = s
    )
  }, numeric(1))
)
bf_beta_h$BF10 <- 10^bf_beta_h$log10_BF10


bf_beta_b
bf_beta_h

# BE for beta_h1, beta_h2, beta_h3 (model 2)

bf_beta_h1 <- data.frame(
  prior_sd = sigmas,
  log10_BF10 = vapply(sigmas, function(s) {
    bf_savage_dickey(
      fits_beta_h1[[as.character(s)]],
      parameter = "beta_h1",
      prior_mean = 0.5,
      prior_sd = s
    )
  }, numeric(1))
)
bf_beta_h1$BF10 <- 10^bf_beta_h1$log10_BF10

bf_beta_h2 <- data.frame(
  prior_sd = sigmas,
  log10_BF10 = vapply(sigmas, function(s) {
    bf_savage_dickey(
      fits_beta_h2[[as.character(s)]],
      parameter = "beta_h2",
      prior_mean = 0.5,
      prior_sd = s
    )
  }, numeric(1))
)
bf_beta_h2$BF10 <- 10^bf_beta_h2$log10_BF10

bf_beta_h3 <- data.frame(
  prior_sd = sigmas,
  log10_BF10 = vapply(sigmas, function(s) {
    bf_savage_dickey(
      fits_beta_h3[[as.character(s)]],
      parameter = "beta_h3",
      prior_mean = 0.5,
      prior_sd = s
    )
  }, numeric(1))
)
bf_beta_h3$BF10 <- 10^bf_beta_h3$log10_BF10


bf_beta_h1
bf_beta_h2
bf_beta_h3


# plot BF results

ggplot(bf_beta_b, aes(x = prior_sd, y = BF10)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_line() +
  geom_point(size = 2) +
  scale_x_log10(breaks = sigmas) +
  scale_y_log10() +
  labs(
    x = "Prior SD for beta_b",
    y = expression(BF[10]),
    title = "Bayes factor for the relatedness effect across prior scales (Model 1)"
  )

ggplot(bf_beta_h, aes(x = prior_sd, y = BF10)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_line() +
  geom_point(size = 2) +
  scale_x_log10(breaks = sigmas) +
  scale_y_log10() +
  labs(
    x = "Prior SD for beta_h",
    y = expression(BF[10]),
    title = "Bayes factor for the practice effect across prior scales (Model 1)"
  )


ggplot(bf_beta_h1, aes(x = prior_sd, y = BF10)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_line() +
  geom_point(size = 2) +
  scale_x_log10(breaks = sigmas) +
  scale_y_log10() +
  labs(
    x = "Prior SD for beta_h1",
    y = expression(BF[10]),
    title = "Bayes factor for the practice effect across prior scales (Model 2)"
  )


ggplot(bf_beta_h2, aes(x = prior_sd, y = BF10)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_line() +
  geom_point(size = 2) +
  scale_x_log10(breaks = sigmas) +
  scale_y_log10() +
  labs(
    x = "Prior SD for beta_h2",
    y = expression(BF[10]),
    title = "Bayes factor for the relatedness effect across prior scales (Model 2)"
  )



ggplot(bf_beta_h3, aes(x = prior_sd, y = BF10)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_line() +
  geom_point(size = 2) +
  scale_x_log10(breaks = sigmas) +
  scale_y_log10() +
  labs(
    x = "Prior SD for beta_h3",
    y = expression(BF[10]),
    title = "Bayes factor for the practice x relatedness interaction effect across prior scales (Model 2)"
  )

