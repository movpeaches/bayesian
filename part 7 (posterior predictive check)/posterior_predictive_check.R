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

# Prepare data for Stan
data_model <- list(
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


# Load fitted models
fit_model1 <- readRDS("fit_model1_standardized_final.rds")
fit_model2 <- readRDS("fit_model2_standardized_final.rds")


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
df_ppc <- df %>%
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


# Plot the results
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
  df$session_correct,
  yrep = yrep_retention1
) +
  labs(
    title = "Posterior predictive check Model 1: correct responses",
    x = "Correct responses per observation",
    y = "Count of observations"
  ) +
  theme_minimal()


ppc_bars(
  df$session_correct,
  yrep = yrep_retention2
) +
  labs(
    title = "Posterior predictive check Model 2: correct responses",
    x = "Correct responses per observation",
    y = "Count of observations"
  ) +
  theme_minimal()



# Plot replicated intervals and observed values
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

