# data and functions
df_small <- read.csv("df_50.csv")


# Summary of predictors

summary(df_small$practice)
summary(df_small$time_days)

# Create numerical participant identifiers

df_small$subj <- as.integer(
  factor(df_small$user_id)
)

summary(df_small$subj)

length(unique(df_small$subj))

# Prepare data for Stan

data_model1 <- list(
  N = nrow(df_small),
  J = length(unique(df_small$subj)),
  subj = df_small$subj,
  relatedness = df_small$relatedness,
  practice = df_small$practice,
  time = df_small$time_days,
  trials = df_small$session_seen,
  correct = df_small$session_correct,
  onlyprior = 1
)


str(data_model1)

data_model1$onlyprior <- 1L


# Compile Model 1 and 2

stan_file1 <- file.choose()
model1 <- cmdstan_model(stan_file1)
stan_file2 <- file.choose()
model2 <- cmdstan_model(stan_file2)

data_model1$onlyprior <- 1L

# number of simulated data sets in a posterior predictive check
N_rep <- 100


# Sample from the prior

# fit_prior_model1 <- readRDS("fit_prior_model1.rds")
# fit_prior_model2 <- readRDS("fit_prior_model2.rds")

fit_prior_model1 <- model1$sample(
  data = data_model1,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 500,
  iter_sampling = 250,
  adapt_delta = 0.99
)

fit_prior_model1$save_object(
  file = "fit_prior_model1.rds"
)

fit_prior_model2 <- model2$sample(
  data = data_model1,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 500,
  iter_sampling = 250,
  adapt_delta = 0.99
)

fit_prior_model2$save_object(
  file = "fit_prior_model2.rds"
)

# Summarise prior parameter draws

fit_prior_model1$summary(
  variables = c(
    "alpha_h",
    "beta_h",
    "alpha_b",
    "beta_b",
    "sigma_h",
    "sigma_b"
  )
)

fit_prior_model2$summary(
  variables = c(
    "alpha_h",
    "beta_h1",
    "beta_h2",
    "beta_h3",
    "alpha_b",
    "sigma_h",
    "sigma_b"
  )
)

fit_prior_model1$diagnostic_summary()
fit_prior_model2$diagnostic_summary()


# Extract simulated correct responses 

yrep_prior1 <- fit_prior_model1$draws(
  variables = "correct_pred",
  format = "matrix"
)

yrep_prior2 <- fit_prior_model2$draws(
  variables = "correct_pred",
  format = "matrix"
)

dim(yrep_prior1)
dim(yrep_prior2)



#Calculate actual observed recall

observed_recall <- sum(df_small$session_correct) /
  sum(df_small$session_seen)

observed_recall


#Calculate prior predicted recall 

prior_recall1 <- rowSums(yrep_prior1) /
  sum(df_small$session_seen)

prior_recall2 <- rowSums(yrep_prior2) /
  sum(df_small$session_seen)

summary(prior_recall1)
quantile(prior_recall1, c(0.025, 0.5, 0.975))

summary(prior_recall2)
quantile(prior_recall2, c(0.025, 0.5, 0.975))


# Plot prior predictive recall
hist(
  prior_recall1,
  breaks = 30,
  col = "lightblue",
  xlim = c(0, 1),
  main = "Prior predictive check - Model 1",
  xlab = "Overall proportion of correct responses"
)

abline(v = observed_recall, col = "red", lwd = 3)

legend(
  "topright",
  legend = "Observed recall",
  col = "red",
  lwd = 3,
  bty = "n"
)


hist(
  prior_recall2,
  breaks = 30,
  col = "lightblue",
  xlim = c(0, 1),
  main = "Prior predictive check - Model 2",
  xlab = "Overall proportion of correct responses"
)

abline(v = observed_recall, col = "red", lwd = 3)

legend(
  "topright",
  legend = "Observed recall",
  col = "red",
  lwd = 3,
  bty = "n"
)

###### Fit and posterior predictive check

# fit the model on real data
data_model1 <- list(
  N = nrow(df_small),
  J = length(unique(df_small$subj)),
  subj = df_small$subj,
  relatedness = df_small$relatedness,
  practice = df_small$practice,
  time = df_small$time_days,
  trials = df_small$session_seen,
  correct = df_small$session_correct,
  onlyprior = 0
)


# fit_model1 <- readRDS("fit_model1.rds")
# fit_model2 <- readRDS("fit_model2.rds")

fit_model1 <- model1$sample(
  data = data_model1,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 500,
  iter_sampling = 250,
  adapt_delta = 0.99
)

fit_model1$save_object(
  file = "fit_model1.rds"
)

fit_model2 <- model2$sample(
  data = data_model1,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 500,
  iter_sampling = 250,
  adapt_delta = 0.99
)

fit_model2$save_object(
  file = "fit_model2.rds"
)

# Summarise posterior parameter draws

fit_model1$summary(
  variables = c(
    "alpha_h",
    "beta_h",
    "alpha_b",
    "beta_b",
    "sigma_h",
    "sigma_b"
  )
)

fit_model2$summary(
  variables = c(
    "alpha_h",
    "beta_h1",
    "beta_h2",
    "beta_h3",
    "alpha_b",
    "sigma_h",
    "sigma_b"
  )
)


fit_model1$diagnostic_summary()
fit_model2$diagnostic_summary()


# Extract simulated correct responses 

yrep_retention1 <- fit_model1$draws(
  variables = "correct_pred",
  format = "matrix"
)

yrep_retention2 <- fit_model2$draws(
  variables = "correct_pred",
  format = "matrix"
)

dim(yrep_retention1)
dim(yrep_retention2)

N_rep <- min(100, nrow(yrep_retention1))
rows_rep1 <- sample(seq_len(nrow(yrep_retention1)), N_rep)
rows_rep2 <- sample(seq_len(nrow(yrep_retention2)), N_rep)


###### posterior predictive check

# repeating step 3 (diagnostic)
# grouping variables 
df_ppc <- df_small %>%
  mutate(
    time_bins = split_quantile(time_days, type = 9),
    group = interaction(time_bins, relatedness, drop = TRUE)
  )

# group-level proportion: total correct / total trials
prop_by_group <- function(correct_counts) {
  as.vector(
    tapply(correct_counts, df_ppc$group, sum) /
      tapply(df_ppc$session_seen, df_ppc$group, sum)
  )
}

# observed proportions, one per time-bin × relatedness group
y_group <- prop_by_group(df_ppc$session_correct)

# Predicted proportions for each posterior-predictive draw
# Rows are draws; columns are time-bin × relatedness groups
yrep_group1 <- t(apply(yrep_retention1, 1, prop_by_group))
yrep_group2 <- t(apply(yrep_retention2, 1, prop_by_group))

# ppc_intervals(
#   y = y_group,
#   yrep = yrep_group,
#   x = seq_along(y_group)
# ) +
#   labs(x = "Time-bin × relatedness group",
#        y = "Proportion correct")


group_labels <- levels(df_ppc$group)

observed_plot <- df_ppc %>%
  group_by(group, time_bins, relatedness) %>%
  summarise(
    prop_correct = sum(session_correct) / sum(session_seen),
    .groups = "drop"
  )

predicted_plot1 <- as.data.frame(yrep_group1)
names(predicted_plot1) <- group_labels

predicted_plot1 <- predicted_plot1 %>%
  mutate(draw = row_number()) %>%
  tidyr::pivot_longer(
    cols = all_of(group_labels),
    names_to = "group",
    values_to = "prop_correct"
  ) %>%
  group_by(group) %>%
  summarise(
    lo = quantile(prop_correct, 0.025),
    median = median(prop_correct),
    hi = quantile(prop_correct, 0.975),
    .groups = "drop"
  ) %>%
  left_join(
    distinct(df_ppc, group, time_bins, relatedness),
    by = "group"
  )

ggplot() +
  geom_ribbon(
    data = predicted_plot1,
    aes(x = time_bins, ymin = lo, ymax = hi,
        fill = factor(relatedness), group = relatedness),
    alpha = 0.2
  ) +
  geom_line(
    data = predicted_plot1,
    aes(x = time_bins, y = median,
        color = factor(relatedness), group = relatedness)
  ) +
  geom_point(
    data = observed_plot,
    aes(x = time_bins, y = prop_correct,
        color = factor(relatedness))
  ) +
  labs(x = "Time bin (lowest to highest)",
       y = "Proportion correct",
       title = "Posterior predictive check Model 1",
       color = "Relatedness",
       fill = "Relatedness") +
  theme_minimal()



predicted_plot2 <- as.data.frame(yrep_group2)
names(predicted_plot2) <- group_labels

predicted_plot2 <- predicted_plot2 %>%
  mutate(draw = row_number()) %>%
  tidyr::pivot_longer(
    cols = all_of(group_labels),
    names_to = "group",
    values_to = "prop_correct"
  ) %>%
  group_by(group) %>%
  summarise(
    lo = quantile(prop_correct, 0.025),
    median = median(prop_correct),
    hi = quantile(prop_correct, 0.975),
    .groups = "drop"
  ) %>%
  left_join(
    distinct(df_ppc, group, time_bins, relatedness),
    by = "group"
  )

ggplot() +
  geom_ribbon(
    data = predicted_plot2,
    aes(x = time_bins, ymin = lo, ymax = hi,
        fill = factor(relatedness), group = relatedness),
    alpha = 0.2
  ) +
  geom_line(
    data = predicted_plot2,
    aes(x = time_bins, y = median,
        color = factor(relatedness), group = relatedness)
  ) +
  geom_point(
    data = observed_plot,
    aes(x = time_bins, y = prop_correct,
        color = factor(relatedness))
  ) +
  labs(x = "Time bin (lowest to highest)",
       y = "Proportion correct",
       title = "Posterior predictive check Model 2",
       color = "Relatedness",
       fill = "Relatedness") +
  theme_minimal()


# density overlay
ppc_bars(
  df_small$session_correct,
  yrep = yrep_retention1
) +
  labs(
    title = "Posterior predictive check Model 1: correct responses",
    x = "Correct responses per observation",
    y = "Count of observations"
  ) +
  theme_minimal()


ppc_bars(
  df_small$session_correct,
  yrep = yrep_retention2
) +
  labs(
    title = "Posterior predictive check Model 2: correct responses",
    x = "Correct responses per observation",
    y = "Count of observations"
  ) +
  theme_minimal()



# # time bins for a readable plot
# df_check <- df_small |>
#   mutate(
#     time_bin = cut(
#       time_days,
#       breaks = unique(quantile(
#         time_days,
#         probs = seq(0, 1, length.out = 7),
#         na.rm = TRUE
#       )),
#       include.lowest = TRUE
#     )
#   )
# 
# # Observed recall by time bin and relatedness
# stats_obs <- df_check |>
#   group_by(relatedness, time_bin) |>
#   summarize(
#     recall = sum(session_correct) / sum(session_seen),
#     .groups = "drop"
#   )
# 
# # Replicated recall for each posterior draw, time bin, and relatedness
# rep_list1 <- vector("list", N_rep)
# 
# for (i in seq_len(N_rep)) {
#   rep_list1[[i]] <- df_check |>
#     mutate(correct_rep = as.numeric(yrep_retention1[rows_rep[i], ])) |>
#     group_by(relatedness, time_bin) |>
#     summarize(
#       recall = sum(correct_rep) / sum(session_seen),
#       .groups = "drop"
#     ) |>
#     mutate(rep = i)
# }
# 
# stats_rep <- bind_rows(rep_list1)
# 
# 
# rep_list2 <- vector("list", N_rep)
# 
# for (i in seq_len(N_rep)) {
#   rep_list2[[i]] <- df_check |>
#     mutate(correct_rep = as.numeric(yrep_retention2[rows_rep[i], ])) |>
#     group_by(relatedness, time_bin) |>
#     summarize(
#       recall = sum(correct_rep) / sum(session_seen),
#       .groups = "drop"
#     ) |>
#     mutate(rep = i)
# }
# 
# stats_rep <- bind_rows(rep_list2)
# 
# # Posterior predictive intervals
# stats_rep_summary <- stats_rep |>
#   group_by(relatedness, time_bin) |>
#   summarize(
#     median = median(recall),
#     lower = quantile(recall, 0.025),
#     upper = quantile(recall, 0.975),
#     .groups = "drop"
#   )

# Plot replicated intervals and observed values

# install.packages("ggnewscale")

library(ggnewscale)

ggplot() +
  geom_ribbon(
    data = predicted_plot1,
    aes(
      x = time_bins, ymin = lo, ymax = hi,
      fill = factor(relatedness),
      group = relatedness
    ),
    alpha = 0.2,
    show.legend = FALSE
  ) +
  geom_line(
    data = predicted_plot1,
    aes(
      x = time_bins, y = median,
      color = factor(relatedness),
      group = relatedness
    ),
    linewidth = 1
  ) +
  scale_color_manual(
    name = "Predicted",
    values = c("0" = "#E41A1C", "1" = "#00A6A6"),
    breaks = c("0", "1"),
    labels = c("0" = "Unrelated", "1" = "Related")
  ) +
  scale_fill_manual(
    values = c("0" = "#E41A1C", "1" = "#00A6A6")
  ) +
  
  ggnewscale::new_scale_color() +
  
  geom_point(
    data = observed_plot,
    aes(
      x = time_bins, y = prop_correct,
      color = factor(relatedness)
    ),
    size = 2
  ) +
  scale_color_manual(
    name = "Observed data",
    values = c("0" = "#E41A1C", "1" = "#00A6A6"),
    breaks = c("0", "1"),
    labels = c("0" = "Unrelated", "1" = "Related")
  ) +
  labs(
    title = "Posterior predictive check Model 1: correct responses by relatedness",
    x = "Time bin (lowest to highest)",
    y = "Proportion correct"
  ) +
  theme_minimal()



ggplot() +
  geom_ribbon(
    data = predicted_plot2,
    aes(
      x = time_bins, ymin = lo, ymax = hi,
      fill = factor(relatedness),
      group = relatedness
    ),
    alpha = 0.2,
    show.legend = FALSE
  ) +
  geom_line(
    data = predicted_plot2,
    aes(
      x = time_bins, y = median,
      color = factor(relatedness),
      group = relatedness
    ),
    linewidth = 1
  ) +
  scale_color_manual(
    name = "Predicted",
    values = c("0" = "#E41A1C", "1" = "#00A6A6"),
    breaks = c("0", "1"),
    labels = c("0" = "Unrelated", "1" = "Related")
  ) +
  scale_fill_manual(
    values = c("0" = "#E41A1C", "1" = "#00A6A6")
  ) +
  
  ggnewscale::new_scale_color() +
  
  geom_point(
    data = observed_plot,
    aes(
      x = time_bins, y = prop_correct,
      color = factor(relatedness)
    ),
    size = 2
  ) +
  scale_color_manual(
    name = "Observed data",
    values = c("0" = "#E41A1C", "1" = "#00A6A6"),
    breaks = c("0", "1"),
    labels = c("0" = "Unrelated", "1" = "Related")
  ) +
  labs(
    title = "Posterior predictive check Model 2: correct responses by relatedness",
    x = "Time bin (lowest to highest)",
    y = "Proportion correct"
  ) +
  theme_minimal()















# df_small$practice_z <- as.numeric(scale(df_small$practice))

# sensitivity analysis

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


# compile  sensitivity model
mod1_sensitivity <- cmdstan_model("model1_sensitivity.stan")
mod2_sensitivity <- cmdstan_model("model2_sensitivity.stan")

# new data prep fro the sensitivity stan model
data_model1_base <- list(
  N = nrow(df_small),
  J = length(unique(df_small$subj)),
  subj = as.integer(df_small$subj),
  relatedness = as.integer(df_small$relatedness),
  practice = as.numeric(df_small$practice),
  time = as.numeric(df_small$time_days),
  trials = as.integer(df_small$session_seen),
  correct = as.integer(df_small$session_correct),
  onlyprior = 0L,
  # primary prior settings
  sd_alpha_h = fixed_prior_sds$sd_alpha_h,
  sd_alpha_b = fixed_prior_sds$sd_alpha_b,
  sd_u_h = fixed_prior_sds$sd_u_h,
  sd_u_b = fixed_prior_sds$sd_u_b
)


# define fitting function for varying sigmas

# fits_beta_b <- setNames(
#   lapply(sigmas, function(s)
#     readRDS(file.path("fits/model1_sensitivity",
#                       paste0("sd_beta_b_", s, "__sd_beta_h_", primary_sd_h, ".rds")))),
#   as.character(sigmas))
# 
# fits_beta_h <- setNames(
#   lapply(sigmas, function(s)
#     readRDS(file.path("fits/model1_sensitivity",
#                       paste0("sd_beta_b_", primary_sd_b, "__sd_beta_h_", s, ".rds")))),
#   as.character(sigmas))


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
    data_model1_base,
    list(sd_beta_b = sd_beta_b, sd_beta_h = sd_beta_h)
  )
  
  fit <- mod1_sensitivity$sample(
    data = stan_data,
    seed = 123,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 1000,
    iter_sampling = 2000,
    refresh = 0,
    save_cmdstan_config = TRUE
  )
  
  fit$save_object(file = fit_file)
  fit
}


# load_m2 <- function(h1, h2, h3)
#   readRDS(file.path("fits/model2_sensitivity",
#                     paste0("h1_", h1, "__h2_", h2, "__h3_", h3, ".rds")))
# 
# fits_beta_h1 <- setNames(lapply(sigmas, function(s) load_m2(s, primary_sd_h2, primary_sd_h3)), as.character(sigmas))
# fits_beta_h2 <- setNames(lapply(sigmas, function(s) load_m2(primary_sd_h1, s, primary_sd_h3)), as.character(sigmas))
# fits_beta_h3 <- setNames(lapply(sigmas, function(s) load_m2(primary_sd_h1, primary_sd_h2, s)), as.character(sigmas))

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
    data_model1_base,
    list(sd_beta_h1 = sd_beta_h1, sd_beta_h2 = sd_beta_h2, sd_beta_h3 = sd_beta_h3)
  )
  
  fit <- mod2_sensitivity$sample(
    data = stan_data,
    seed = 123,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 1000,
    iter_sampling = 2000,
    refresh = 0,
    save_cmdstan_config = TRUE
  )
  
  fit$save_object(file = fit_file)
  fit
}

# vary one coefficient's prior while holding the others constant


sigmas <- c(0.25, 0.5, 1)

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


# Bayes factor model comparison for beta_b and beta_h
library(logspline)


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

bf_beta_b
bf_beta_h

bf_beta_h1
bf_beta_h2
bf_beta_h3


# plot BF results
library(ggplot2)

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

