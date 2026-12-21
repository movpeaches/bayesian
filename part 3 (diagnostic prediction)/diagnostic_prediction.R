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

# Used statistic: ratio of correct to the total number of questions in a session
df$R_t <- df$session_correct / df$session_seen

# split time_days into 9 quantiles
df$time_bins <- split_quantile(df$time_days, type = 9)

# Plot the proportion of correct answers over time bins
# plot_df <- df %>%
#   group_by(time_bins, relatedness) %>%
#   summarise(mean_R_t = mean(R_t, na.rm = TRUE), .groups = "drop")

plot_df <- df %>%
  group_by(time_bins, relatedness) %>%
  summarise(recall = sum(session_correct) / sum(session_seen),
            n_sessions = n(), .groups = "drop")

ggplot(plot_df, aes(
  x = time_bins,
  y = recall,
  color = factor(relatedness),
  group = relatedness
)) +
  geom_point(size = 2) +
  geom_line() +
  scale_color_manual(
    name = "Relatedness",
    values = c("0" = "#377EB8", "1" = "#E41A1C"),
    labels = c("0" = "Unrelated", "1" = "Related")
  ) +
  labs(
    x = "Time bin (lowest to highest)", 
    y = "Proportion correct",
    title = "Proportion of correct answers over time") +
  theme_minimal()


