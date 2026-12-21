setwd("C:/Users/violeta/Downloads/bayesian")   # my path

library(cmdstanr)
library(posterior)
library(bayesplot)


file_m1 <- "fit_model1_standardized_final.rds"
file_m2 <- "fit_model2_standardized_final.rds"

params_m1 <- c("alpha_h", "beta_h", "alpha_b", "beta_b", "sigma_h", "sigma_b")
params_m2 <- c("alpha_h", "beta_h1", "beta_h2", "beta_h3", "alpha_b", "sigma_h", "sigma_b")

# loading the observed dataset
df <- read.csv("df_50.csv")

# calculating the mean and standard deviation of practice
practice_mean <- mean(df$practice)
practice_sd <- sd(df$practice)

# standardized practice
df$practice_z <- (df$practice - practice_mean) / practice_sd


# model 1
fit_m1 <- readRDS(file_m1)

# divergent transitions, maximum tree depth and E-BFMI per chain
d1 <- fit_m1$diagnostic_summary()
d1
sum(d1$num_divergent) # total divergences
fit_m1$metadata()$iter_sampling * fit_m1$num_chains() # post-warmup draws

# R-hat and effective sample sizes: population-level parameters
fit_m1$print(params_m1)

# all estimated parameters
all_m1 <- fit_m1$summary(variables = c(params_m1, "z_h", "z_b"))
max(all_m1$rhat)
min(all_m1$ess_bulk)
min(all_m1$ess_tail)

# signs of lack of convergence: trace plots and rank plots
mcmc_trace(fit_m1$draws(variables = params_m1))
ggplot2::ggsave("trace_model1.png", width = 10, height = 8, dpi = 200)
mcmc_rank_overlay(fit_m1$draws(variables = params_m1))
ggplot2::ggsave("rank_model1.png", width = 10, height = 8, dpi = 200)

# table with 95% intervals
tab_m1 <- summarise_draws(fit_m1$draws(params_m1), mean, sd,
                          ~quantile2(.x, c(0.025, 0.975)), rhat, ess_bulk, ess_tail)
write.csv(tab_m1, "summary_model1.csv")

# effect of relatedness on the degree of learning b, on the probability scale, draw by draw (learner with zero adjustments)
draws_m1 <- fit_m1$draws(variables = params_m1, format = "df")
b_unrelated <- plogis(draws_m1$alpha_b)
b_related <- plogis(draws_m1$alpha_b + draws_m1$beta_b)
b_difference <- b_related - b_unrelated
b_odds_ratio <- exp(draws_m1$beta_b)
h_avg <- 2^draws_m1$alpha_h # half-life (days) at average practice

c(mean = mean(b_unrelated), quantile(b_unrelated, c(0.025, 0.975)))
c(mean = mean(b_related), quantile(b_related, c(0.025, 0.975)))
c(mean = mean(b_difference), quantile(b_difference, c(0.025, 0.975)))
c(mean = mean(b_odds_ratio), quantile(b_odds_ratio, c(0.025, 0.975)))
c(mean = mean(h_avg), quantile(h_avg, c(0.025, 0.975)))

# table
effects_m1 <- rbind(
  "b, unrelated" = c(mean = mean(b_unrelated), quantile(b_unrelated, c(0.025, 0.975))),
  "b, related" = c(mean = mean(b_related), quantile(b_related, c(0.025, 0.975))),
  "b difference (related - unrelated)" = c(mean = mean(b_difference), quantile(b_difference, c(0.025, 0.975))),
  "odds ratio of b" = c(mean = mean(b_odds_ratio), quantile(b_odds_ratio, c(0.025, 0.975))),
  "half-life at average practice (days)" = c(mean = mean(h_avg), quantile(h_avg, c(0.025, 0.975))))
effects_m1
write.csv(effects_m1, "effects_model1.csv")

rm(fit_m1, draws_m1); gc() # this frees memory before loading the next fit

# Model 2
fit_m2 <- readRDS(file_m2)

d2 <- fit_m2$diagnostic_summary()
d2
sum(d2$num_divergent)
fit_m2$metadata()$iter_sampling * fit_m2$num_chains()

fit_m2$print(params_m2)

all_m2 <- fit_m2$summary(variables = c(params_m2, "z_h", "z_b"))
max(all_m2$rhat)
min(all_m2$ess_bulk)
min(all_m2$ess_tail)

mcmc_trace(fit_m2$draws(variables = params_m2))
ggplot2::ggsave("trace_model2.png", width = 10, height = 8, dpi = 200)
mcmc_rank_overlay(fit_m2$draws(variables = params_m2))
ggplot2::ggsave("rank_model2.png", width = 10, height = 8, dpi = 200)

tab_m2 <- summarise_draws(fit_m2$draws(params_m2), mean, sd,
                          ~quantile2(.x, c(0.025, 0.975)), rhat, ess_bulk, ess_tail)
write.csv(tab_m2, "summary_model2.csv")

# effect of relatedness on the half-life h (days)
draws_m2 <- fit_m2$draws(variables = params_m2, format = "df")
exposures <- c(1, median(df$practice), quantile(df$practice, 0.9))
z_levels <- c(min(df$practice_z), median(df$practice_z), quantile(df$practice_z, 0.9))

effects_m2 <- NULL
for (i in 1:3) {
  p <- unname(exposures[i]) # number of exposures, for labelling
  z <- unname(z_levels[i]) # the same level on the standardized scale
  h_unrelated <- 2^(draws_m2$alpha_h + draws_m2$beta_h1 * z)
  h_related <- 2^(draws_m2$alpha_h + draws_m2$beta_h1 * z +
                  draws_m2$beta_h2 + draws_m2$beta_h3 * z)
  h_ratio <- h_related / h_unrelated
  h_difference <- h_related - h_unrelated

  print(p)
  print(c(mean = mean(h_unrelated), quantile(h_unrelated, c(0.025, 0.975))))
  print(c(mean = mean(h_related), quantile(h_related, c(0.025, 0.975))))
  print(c(mean = mean(h_ratio), quantile(h_ratio, c(0.025, 0.975))))
  print(c(mean = mean(h_difference), quantile(h_difference, c(0.025, 0.975))))

  # same but for a table
  res <- rbind(
    "half-life unrelated (days)" = c(mean = mean(h_unrelated), quantile(h_unrelated, c(0.025, 0.975))),
    "half-life related (days)" = c(mean = mean(h_related), quantile(h_related, c(0.025, 0.975))),
    "ratio related / unrelated" = c(mean = mean(h_ratio), quantile(h_ratio, c(0.025, 0.975))),
    "difference (days)" = c(mean = mean(h_difference), quantile(h_difference, c(0.025, 0.975))))
  effects_m2 <- rbind(effects_m2,
                      data.frame(exposures = p, quantity = rownames(res), res, row.names = NULL, check.names = FALSE))
}
effects_m2
write.csv(effects_m2, "effects_model2.csv")

rm(fit_m2, draws_m2); gc()

# one table with the sampler diagnostics of both fits
diag_table <- data.frame(
  model = c("Model 1", "Model 2"),
  divergent = c(sum(d1$num_divergent), sum(d2$num_divergent)),
  max_treedepth_hits = c(sum(d1$num_max_treedepth), sum(d2$num_max_treedepth)),
  min_ebfmi = c(min(d1$ebfmi), min(d2$ebfmi)),
  max_rhat = c(max(all_m1$rhat), max(all_m2$rhat)),
  min_ess_bulk = c(min(all_m1$ess_bulk), min(all_m2$ess_bulk)),
  min_ess_tail = c(min(all_m1$ess_tail), min(all_m2$ess_tail)))
diag_table
write.csv(diag_table, "diagnostics_table.csv")
