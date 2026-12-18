# set-up
setwd("C:/Users/violeta/Downloads/bayesian") # my path

pkgs <- c("rstan", "posterior", "bayesplot", "dplyr", "purrr", "readr", "ggplot2", "rstudioapi")
library(rstan); library(posterior); library(bayesplot)
library(dplyr); library(purrr); library(readr); library(ggplot2); library(MASS); library(tidyr); library(extraDistr); library(loo); library(bridgesampling); library(brms); library(tictoc); library(hypr); library(afex)
options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)
set.seed(1)

# data
ds <- read_csv("df_50.csv") # false so i dont see the columns
J <- max(ds$subj)
nrow(ds); n_distinct(ds$subj); table(ds$relatedness)
ds |> group_by(subj) |> summarise(k = n_distinct(relatedness)) |> filter(k > 1) |> nrow()  # must be 0

prac <- function(p) p # raw number of exposures
# prac <- function(p) log1p(p) # recommended alternative
pr <- prac(as.numeric(ds$practice))

make_dat <- function(onlyprior = 0) list(
  N = nrow(ds), J = J, subj = ds$subj, relatedness = ds$relatedness,
  practice = pr, time = ds$time_days,
  trials = as.integer(ds$session_seen), correct = as.integer(ds$session_correct),
  onlyprior = onlyprior)

# model compile
mod1 <- stan_model("model1.stan")
mod2 <- stan_model("model2.stan")

# prior predictive check (likelihood off)
drop <- c("b", "h", "R", "z_h", "z_b", "correct_pred")   # N-length objects are not stored
pp <- sampling(mod1, data = make_dat(1), chains = 4, iter = 2000, warmup = 1000, seed = 1,
               pars = drop, include = FALSE)
ppd <- as.data.frame(subset_draws(as_draws_df(pp), variable = c("alpha_h", "beta_h")))
sapply(c(1, 10, 50, 300), \(p) quantile(ppd$alpha_h + ppd$beta_h * prac(p), c(.05, .5, .95)))  # log2 h (days)

# Fit both models 
# u_h and u_b (50 values each) ARE stored: they are needed for the posterior predictive check
# without storing correct_pred (N x draws). The models use the non-centred form (z_h, z_b).
ctrl <- list(adapt_delta = 0.99, max_treedepth = 12)
fit1 <- sampling(mod1, data = make_dat(0), chains = 4, iter = 2000, warmup = 1000,
                 control = ctrl, seed = 1, pars = drop, include = FALSE)
fit2 <- sampling(mod2, data = make_dat(0), chains = 4, iter = 2000, warmup = 1000,
                 control = ctrl, seed = 2, pars = drop, include = FALSE)

# diagnostics 
save_diag <- function(fit, file, ctrl_used = ctrl) {
  sp  <- get_sampler_params(fit, inc_warmup = FALSE)          # one matrix per chain
  out <- list(num_divergent     = sapply(sp, \(x) sum(x[, "divergent__"])),
              num_max_treedepth = sapply(sp, \(x) sum(x[, "treedepth__"] >= ctrl_used$max_treedepth)),
              ebfmi             = get_bfmi(fit),
              n_draws           = sum(sapply(sp, nrow)))
  txt <- c(paste0("adapt_delta = ", ctrl_used$adapt_delta, ", max_treedepth = ", ctrl_used$max_treedepth),
           capture.output(print(out)),
           capture.output(check_hmc_diagnostics(fit), type = "message"))
  writeLines(txt, file); cat(txt, sep = "\n")
  invisible(out)
}
# one row per fit in diagnostics_log.csv, so fits with different adapt_delta can be compared.
log_diag <- function(tag, out, s, ctrl_used = ctrl, file = "diagnostics_log.csv") {
  row <- data.frame(fit = tag, adapt_delta = ctrl_used$adapt_delta, max_treedepth = ctrl_used$max_treedepth,
                    divergent = sum(out$num_divergent), n_draws = out$n_draws,
                    max_treedepth_hits = sum(out$num_max_treedepth), min_ebfmi = min(out$ebfmi),
                    max_rhat = max(s$rhat), min_ess_bulk = min(s$ess_bulk), min_ess_tail = min(s$ess_tail))
  write.table(row, file, sep = ",", row.names = FALSE, col.names = !file.exists(file),
              append = file.exists(file))
}
vars1 <- c("alpha_h", "beta_h", "alpha_b", "beta_b", "sigma_h", "sigma_b")
vars2 <- c("alpha_h", "beta_h1", "beta_h2", "beta_h3", "alpha_b", "sigma_h", "sigma_b")

report <- function(fit, vars, tag) {
  dr <- subset_draws(as_draws_df(fit), variable = c(vars, "u_h", "u_b"))
  saveRDS(dr, paste0("draws_", tag, ".rds"))                  # small: used for effects and PPC
  s <- summarise_draws(subset_draws(dr, variable = vars), mean, sd,
                       ~quantile2(.x, c(.025, .975)), rhat, ess_bulk, ess_tail)
  write.csv(s, paste0("summary_", tag, ".csv"), row.names = FALSE)
  print(s, n = Inf, width = Inf)
  out <- save_diag(fit, paste0("diagnostics_", tag, ".txt"))
  log_diag(tag, out, s)
  arr <- as.array(fit, pars = vars)
  
  ggsave(paste0("trace_", tag, ".png"), mcmc_trace(arr), width = 10, height = 8, dpi = 200)
  ggsave(paste0("rank_", tag, ".png"), mcmc_rank_overlay(arr), width = 10, height = 8, dpi = 200)
  invisible(dr)
}
report(fit1, vars1, "model1")
report(fit2, vars2, "model2")

# effect on the scale of the cognitive parameter
# typical learner (u = 0), computed draw by draw; 95% credible intervals.
ci <- function(v) data.frame(mean = mean(v), lo = quantile(v, .025, names = FALSE),
                             hi = quantile(v, .975, names = FALSE))
p_med <- median(pr)

# Model 1
d1 <- as.data.frame(readRDS("draws_model1.rds"))
b_unr <- plogis(d1$alpha_b); b_rel <- plogis(d1$alpha_b + d1$beta_b)
h_med <- 2^(d1$alpha_h + d1$beta_h * p_med)                  # days at median practice
effects1 <- bind_rows(
  cbind(quantity = "b, unrelated (probability)",          ci(b_unr)),
  cbind(quantity = "b, related (probability)",            ci(b_rel)),
  cbind(quantity = "b difference, rel - unrel",           ci(b_rel - b_unr)),
  cbind(quantity = "R after 1 day, rel - unrel",          ci((b_rel - b_unr) * 2^(-1 / h_med))),
  cbind(quantity = "odds ratio of b, exp(beta_b)",        ci(exp(d1$beta_b))),
  cbind(quantity = "log2 half-life at median practice",   ci(log2(h_med))))
print(effects1, row.names = FALSE); write.csv(effects1, "effects_model1.csv", row.names = FALSE)

# Model 2
d2 <- as.data.frame(readRDS("draws_model2.rds"))
levels_p <- prac(c(1, median(ds$practice), quantile(ds$practice, .9))) # 1, median, 90th pct exposures
effects2 <- map_dfr(seq_along(levels_p), \(i) {
  p <- levels_p[i]
  l_un <- d2$alpha_h + d2$beta_h1 * p # log2 half-life, unrelated
  l_re <- l_un + d2$beta_h2 + d2$beta_h3 * p # log2 half-life, related
  bind_rows(
    cbind(level = i, practice = p, quantity = "log2 half-life, unrelated", ci(l_un)),
    cbind(level = i, practice = p, quantity = "log2 half-life, related",   ci(l_re)),
    cbind(level = i, practice = p, quantity = "ratio h related/unrelated", ci(2^(l_re - l_un))),
    cbind(level = i, practice = p, quantity = "difference in h (days)",    ci(2^l_re - 2^l_un)))
})
print(effects2, row.names = FALSE); write.csv(effects2, "effects_model2.csv", row.names = FALSE)

# posterior predictive checks (ppc)
# Statistic from step 3 (diagnostic prediction): proportion of correct answers
# (sum of correct / sum of trials), across time intervals, by relatedness
simulate_ppc <- function(D, model, S = 500) {
  D  <- as.data.frame(D); D <- D[sample(nrow(D), S), ]
  uh <- as.matrix(D[, sprintf("u_h[%d]", 1:J)]); ub <- as.matrix(D[, sprintf("u_b[%d]", 1:J)])
  sapply(seq_len(S), \(s) {
    lb <- D$alpha_b[s] + ub[s, ds$subj]
    if (model == 1) {
      lb <- lb + D$beta_b[s] * ds$relatedness
      lh <- D$alpha_h[s] + D$beta_h[s] * pr + uh[s, ds$subj]
    } else {
      lh <- D$alpha_h[s] + D$beta_h1[s] * pr + D$beta_h2[s] * ds$relatedness +
            D$beta_h3[s] * ds$relatedness * pr + uh[s, ds$subj]
    }
    R <- plogis(lb) * 2^(-ds$time_days / 2^lh)
    rbinom(nrow(ds), ds$session_seen, R)
  })
}
# observed and predicted statistic per group (95% interval over simulated datasets)
ppc_df <- function(yrep, grp, model) {
  n_tr <- tapply(ds$session_seen, grp, sum)
  obs  <- tapply(ds$session_correct, grp, sum) / n_tr
  pred <- apply(yrep, 2, \(y) tapply(y, grp, sum) / n_tr)
  if (is.null(dim(pred))) pred <- matrix(pred, nrow = 1)
  data.frame(model = model, group = names(obs), obs = as.numeric(obs),
             mean = rowMeans(pred), lo = apply(pred, 1, quantile, .025),
             hi = apply(pred, 1, quantile, .975))
}
yrep1 <- simulate_ppc(readRDS("draws_model1.rds"), 1)
yrep2 <- simulate_ppc(readRDS("draws_model2.rds"), 2)

# (a) proportion correct by time interval x relatedness  -> the figure for step 3
tbin <- cut(ds$time_days, c(0, 0.01, 0.1, 1, 7, 30, Inf))
grpA <- factor(paste(as.integer(tbin), ds$relatedness, sep = "|"))
lab  <- levels(tbin)
dfA <- bind_rows(ppc_df(yrep1, grpA, "Model 1"), ppc_df(yrep2, grpA, "Model 2")) |>
  mutate(bin = factor(lab[as.integer(sub("\\|.*", "", group))], levels = lab),
         relatedness = factor(sub(".*\\|", "", group), labels = c("unrelated", "related")))
figA <- ggplot(dfA, aes(bin, colour = relatedness, group = relatedness)) +
  geom_pointrange(aes(y = mean, ymin = lo, ymax = hi), position = position_dodge(.5), shape = 1) +
  geom_point(aes(y = obs), position = position_dodge(.5), shape = 4, size = 3) +
  facet_wrap(~model) + labs(x = "Time since last practice (days)", y = "Proportion correct",
       caption = "Circles and bars: posterior predictive mean and 95% interval. Crosses: observed.") +
  theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave("ppc_time_by_relatedness.png", figA, width = 10, height = 4.5, dpi = 200)

# (b) by level of the predictor: practice (same statistic, by practice bin x relatedness)
pbin <- cut(ds$practice, c(0, 2, 5, 12, 30, Inf))
grpB <- factor(paste(as.integer(pbin), ds$relatedness, sep = "|")); labB <- levels(pbin)
dfB <- bind_rows(ppc_df(yrep1, grpB, "Model 1"), ppc_df(yrep2, grpB, "Model 2")) |>
  mutate(bin = factor(labB[as.integer(sub("\\|.*", "", group))], levels = labB),
         relatedness = factor(sub(".*\\|", "", group), labels = c("unrelated", "related")))
figB <- ggplot(dfB, aes(bin, colour = relatedness, group = relatedness)) +
  geom_pointrange(aes(y = mean, ymin = lo, ymax = hi), position = position_dodge(.5), shape = 1) +
  geom_point(aes(y = obs), position = position_dodge(.5), shape = 4, size = 3) +
  facet_wrap(~model) + labs(x = "Previous exposures (practice)", y = "Proportion correct") + theme_bw()
ggsave("ppc_practice_by_relatedness.png", figB, width = 10, height = 4.5, dpi = 200)

# (c) by participant: proportion correct per learner, observed vs predicted
dfC <- bind_rows(ppc_df(yrep1, factor(ds$subj), "Model 1"), ppc_df(yrep2, factor(ds$subj), "Model 2")) |>
  mutate(inside = obs >= lo & obs <= hi)
dfC |> group_by(model) |> summarise(coverage = mean(inside)) # share of learners inside the 95% interval
figC <- ggplot(dfC, aes(mean, obs, colour = inside)) +
  geom_abline(linetype = 2) + geom_pointrange(aes(xmin = lo, xmax = hi), size = .3) +
  facet_wrap(~model) + labs(x = "Predicted proportion correct", y = "Observed") + theme_bw()
ggsave("ppc_by_learner.png", figC, width = 10, height = 4.5, dpi = 200)
