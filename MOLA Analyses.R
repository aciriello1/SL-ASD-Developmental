#################################
#
# Finalized MOLA Analyses 2026
#
#################################


# BLAST Analyses - RT Slope (ASD vs. NT vs. Chance) ----------------------------------------
# Load required libraries
library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)

blast_data <- read.csv("/Users/ciriello.a/Blast Data/Matched_BLAST.csv")

# Calculate means by group for scaled RT slope
slope_means_child <- data %>%
  group_by(group) %>%
  summarise(
    mean_slope = mean(scaled_rt_slope, na.rm = TRUE),
    sd_slope = sd(scaled_rt_slope, na.rm = TRUE),
    n = n(),
    se_slope = sd_slope / sqrt(n),
    .groups = "drop"
  )

print("Mean Scaled RT Slope by Group:")
print(slope_means_child)

# Perform statistical tests
# Independent samples t-test
print("\nIndependent samples t-test:")
ttest_result <- t.test(scaled_rt_slope ~ group, data = data)
print(ttest_result)

# First, check the unique values in key columns to ensure correct filtering
print("\nUnique values in group column:")
print(unique(data$group))

# Check sample sizes for each group
print("\nSample sizes for each group:")
sample_sizes <- data %>%
  group_by(group) %>%
  summarise(n = n(), .groups = "drop")
print(sample_sizes)

# Get the actual unique values from the data
group_vals <- unique(data$group)

# Use the actual values from your data
asd_group <- group_vals[grep("ASD", group_vals, ignore.case = TRUE)][1]
td_group <- group_vals[!grepl("ASD", group_vals, ignore.case = TRUE)][1]

print(paste("\nUsing ASD group:", asd_group))
print(paste("Using TD group:", td_group))

# Extract data for each group
asd_slopes <- data %>% filter(group == asd_group) %>% pull(scaled_rt_slope)
td_slopes <- data %>% filter(group == td_group) %>% pull(scaled_rt_slope)

# Additional statistics
print("\nDescriptive statistics:")
print(paste("ASD mean:", round(mean(asd_slopes, na.rm = TRUE), 3)))
print(paste("ASD SD:", round(sd(asd_slopes, na.rm = TRUE), 3)))
print(paste("TD mean:", round(mean(td_slopes, na.rm = TRUE), 3)))
print(paste("TD SD:", round(sd(td_slopes, na.rm = TRUE), 3)))

# Effect size (Cohen's d)
cohens_d <- (mean(asd_slopes, na.rm = TRUE) - mean(td_slopes, na.rm = TRUE)) / 
  sqrt((var(asd_slopes, na.rm = TRUE) + var(td_slopes, na.rm = TRUE)) / 2)
print(paste("\nCohen's d effect size:", round(cohens_d, 3)))

# Create the plot matching your style
slope_plot <- ggplot(slope_means, aes(x = group, y = mean_slope, fill = group)) +
  geom_col(width = 0.6, alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_slope - se_slope,
                    ymax = mean_slope + se_slope),
                width = 0.1, size = 1) +
  scale_fill_manual(values = c("ASD" = "#FDB8B8",
                               "TD" = "#9FDEE0")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 1) +
  labs(
    title = "",
    x = "Group",
    y = "Scaled RT Slope",
    fill = "Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

print(slope_plot)

# Save the plot
ggsave("scaled_rt_slope_comparison.png", slope_plot, width = 8, height = 6, dpi = 300)

# Create boxplot for distribution

# Create boxplot matching the reference image
# Create boxplot matching the reference image
# Create bar plot with outlines
slope_barplot <- ggplot(data, aes(x = group, y = scaled_rt_slope, fill = group)) +
  stat_summary(fun = mean, geom = "bar", width = 0.6, alpha = 0.8, 
               color = "black", linewidth = 0.5) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 2, color = "gray50") +
  scale_fill_manual(values = c("ASD" = "#CAB7E3",
                               "TD" = "#FCEBA0")) +
  scale_x_discrete(labels = c("ASD" = "ASD", "TD" = "NT")) +
  scale_y_continuous(limits = c(-0.025, 0.025)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  labs(
    title = "ASD and NT Children",
    x = "",
    y = "Scaled Reaction Time Slope"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(size = 12, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.y = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    legend.position = "none",
    panel.grid = element_blank()
  )

print(slope_barplot)

library(dplyr)
library(broom)

# Test for each group and get tidy output
adult_data %>%
  group_by(group) %>%
  summarise(
    mean_slope = mean(scaled_rt_slope, na.rm = TRUE),
    sd_slope = sd(scaled_rt_slope, na.rm = TRUE),
    n = sum(!is.na(scaled_rt_slope)),
    t_statistic = mean(scaled_rt_slope, na.rm = TRUE) / (sd(scaled_rt_slope, na.rm = TRUE) / sqrt(n)),
    df = n - 1,
    p_value = 2 * pt(abs(t_statistic), df, lower.tail = FALSE)
  )










# Blast Analyses - 2AFC Combined (ASD vs. NT vs. Chance -------------------

# Load required libraries
library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)

# Read the data

# blast_data <- read.csv("/Users/ciriello.a/Blast Data/Matched_BLAST.csv")

library(dplyr)

data <- data %>%
  filter(hit_rate >= 10)

# write.csv(data, "/Users/ciriello.a/Blast Data/Matched_BLAST.csv")

# Check the structure of the data
print("Data structure:")
str(data)

# Check unique values in group column
print("\nUnique values in group column:")
print(unique(data$group))

# Calculate means by group for key variables
group_means <- blast_data %>%
  group_by(group) %>%
  summarise(
    mean_subj_corr = mean(subj_corr, na.rm = TRUE),
    sd_subj_corr = sd(subj_corr, na.rm = TRUE),
    mean_rt = mean(mean_rt, na.rm = TRUE),
    sd_rt = sd(mean_rt, na.rm = TRUE),
    mean_hit_rate = mean(hit_rate, na.rm = TRUE),
    sd_hit_rate = sd(hit_rate, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(
    se_subj_corr = sd_subj_corr / sqrt(n),
    se_rt = sd_rt / sqrt(n),
    se_hit_rate = sd_hit_rate / sqrt(n)
  )

print("\nMean values by group:")
print(group_means)

# Perform t-tests for group comparisons
print("\n=== T-TEST RESULTS ===")

# Subject Correctness comparison
print("\nSubject Correctness: Group Comparison")
subj_corr_test <- t.test(subj_corr ~ group, data = blast_data)
print(subj_corr_test)

# Mean RT comparison
print("\nMean Reaction Time: Group Comparison")
rt_test <- t.test(mean_rt ~ group, data = data)
print(rt_test)

# Hit Rate comparison
print("\nHit Rate: Group Comparison")
hit_rate_test <- t.test(hit_rate ~ group, data = data)
print(hit_rate_test)

# Create visualization for Subject Correctness
# Create visualization for Subject Correctness with individual data points
child_plot_offline <- ggplot(group_means, aes(x = group, y = mean_subj_corr, fill = group)) +
  # Add individual data points first (so they appear behind the bars)
  geom_jitter(data = blast_data,  # Use your original data frame here
              aes(x = group, y = subj_corr),
              width = 0.15,
              alpha = 0.4,
              size = 2,
              show.legend = FALSE) +
  # Add the bars
  geom_col(width = 0.6, alpha = 0.8, color = "black") +
  # Add error bars
  geom_errorbar(aes(ymin = mean_subj_corr - se_subj_corr,
                    ymax = mean_subj_corr + se_subj_corr),
                width = 0.2, linewidth = 1) +
  scale_fill_manual(values = c("ASD" = "#CAB7E3", "TD" = "#FCEBA0")) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "black", linewidth = 1) +
  labs(
    title = "Children",
    x = "Group",
    y = "Mean Subject Correctness",
    fill = "Group"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 12),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  ) +
  ylim(0, 1)

print(child_plot_offline)
ggsave("subj_correctness_comparison.png", plot_subj_corr, width = 8, height = 6, dpi = 300)

# Create visualization for Hit Rate
plot_hit_rate <- ggplot(group_means, aes(x = group, y = mean_hit_rate, fill = group)) +
  geom_col(width = 0.6, alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_hit_rate - se_hit_rate,
                    ymax = mean_hit_rate + se_hit_rate),
                width = 0.2, size = 1) +
  scale_fill_manual(values = c("ASD" = "#FDB8B8", "TD" = "#9FDEE0")) +
  labs(
    title = "Hit Rate by Group",
    x = "Group",
    y = "Mean Hit Rate",
    fill = "Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 12),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

print(plot_hit_rate)
ggsave("hit_rate_comparison.png", plot_hit_rate, width = 8, height = 6, dpi = 300)

# Create visualization for Mean RT
plot_rt <- ggplot(group_means, aes(x = group, y = mean_rt, fill = group)) +
  geom_col(width = 0.6, alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_rt - se_rt,
                    ymax = mean_rt + se_rt),
                width = 0.2, size = 1) +
  scale_fill_manual(values = c("ASD" = "#FDB8B8", "TD" = "#9FDEE0")) +
  labs(
    title = "Mean Reaction Time by Group",
    x = "Group",
    y = "Mean Reaction Time (ms)",
    fill = "Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 12),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

print(plot_rt)
ggsave("reaction_time_comparison.png", plot_rt, width = 8, height = 6, dpi = 300)

# Summary statistics table
summary_table <- data %>%
  group_by(group) %>%
  summarise(
    N = n(),
    Age_Mean = mean(age_numeric, na.rm = TRUE),
    Age_SD = sd(age_numeric, na.rm = TRUE),
    SubjCorr_Mean = mean(subj_corr, na.rm = TRUE),
    SubjCorr_SD = sd(subj_corr, na.rm = TRUE),
    HitRate_Mean = mean(hit_rate, na.rm = TRUE),
    HitRate_SD = sd(hit_rate, na.rm = TRUE),
    RT_Mean = mean(mean_rt, na.rm = TRUE),
    RT_SD = sd(mean_rt, na.rm = TRUE),
    .groups = "drop"
  )

print("\nSummary Statistics Table:")
print(summary_table)

mean_age <- mean(data$age_numeric)
sd_age <- sd(data$age_numeric)
print(mean_age)
print(sd_age)
library(dplyr)
library(broom)

# Test for each group if accuracy differs from chance (0.5)
blast_data %>%
  group_by(group) %>%
  summarise(
    mean_acc = mean(subj_corr, na.rm = TRUE),
    sd_acc = sd(subj_corr, na.rm = TRUE),
    n = sum(!is.na(subj_corr)),
    t_statistic = (mean_acc - 0.5) / (sd_acc / sqrt(n)),  # Changed: subtract 0.5
    df = n - 1,
    p_value = 2 * pt(abs(t_statistic), df, lower.tail = FALSE),
    sig = ifelse(p_value < 0.05, "***", "ns")
  )





# Blast Analyses - 2AFC by Triplet Type -----------------------------------

# Filter for children only
child_data <- mola_data %>%
  filter(Age_Group == "Child")

# Reshape data to long format for target vs nontarget comparison
child_long <- child_data %>%
  select(ID, group, target, nontarget) %>%
  pivot_longer(cols = c(target, nontarget),
               names_to = "trial_type",
               values_to = "accuracy")

# Calculate means and SEs by group and trial type
child_summary <- child_long %>%
  group_by(group, trial_type) %>%
  summarise(
    mean_acc = mean(accuracy, na.rm = TRUE),
    sd_acc = sd(accuracy, na.rm = TRUE),
    n = sum(!is.na(accuracy)),
    se_acc = sd_acc / sqrt(n),
    .groups = "drop"
  )

print("=== CHILDREN: Summary Statistics ===")
print(child_summary)

# T-tests for children
print("\n=== CHILDREN: Statistical Tests ===")

# 1. Within ASD: target vs nontarget
print("\n1. ASD Children: Target vs Nontarget")
asd_child_target <- child_data %>% filter(group == "ASD") %>% pull(target)
asd_child_nontarget <- child_data %>% filter(group == "ASD") %>% pull(nontarget)
asd_child_test <- t.test(asd_child_target, asd_child_nontarget, paired = TRUE)
print(asd_child_test)

# 2. Within NT: target vs nontarget
print("\n2. NT Children: Target vs Nontarget")
nt_child_target <- child_data %>% filter(group == "NT") %>% pull(target)
nt_child_nontarget <- child_data %>% filter(group == "NT") %>% pull(nontarget)
nt_child_test <- t.test(nt_child_target, nt_child_nontarget, paired = TRUE)
print(nt_child_test)

# 3. Between groups for target accuracy
print("\n3. ASD vs NT Children: Target Accuracy")
child_target_test <- t.test(target ~ group, data = child_data)
print(child_target_test)

# 4. Between groups for nontarget accuracy
print("\n4. ASD vs NT Children: Nontarget Accuracy")
child_nontarget_test <- t.test(nontarget ~ group, data = child_data)
print(child_nontarget_test)

# 5. Interaction: 2x2 repeated measures ANOVA
print("\n5. Children: Group × Trial Type Interaction")
child_anova <- aov(accuracy ~ group * trial_type + Error(ID/trial_type), 
                   data = child_long)
print(summary(child_anova))


# CALLS Analyses - RT Slope (ASD vs. NT vs. Chance)----------------------------------------
# Load required libraries
library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)
library(dplyr)
library(stringr)

adult_data <- read.csv("/Users/ciriello.a/All MOLA Data.csv")

adult_data <- adult_data %>%
  filter(str_detect(ID, "CALLS"))

# Calculate means by group for scaled RT slope
slope_means_adult <- adult_data_scaled %>%
  group_by(group) %>%
  summarise(
    mean_slope = mean(scaled_rt_slope, na.rm = TRUE),
    sd_slope = sd(scaled_rt_slope, na.rm = TRUE),
    n = n(),
    se_slope = sd_slope / sqrt(n),
    .groups = "drop"
  )

print("Mean Scaled RT Slope by Group:")
print(slope_means_adult)

# Perform statistical tests
# Independent samples t-test
print("\nIndependent samples t-test:")
ttest_result <- t.test(scaled_rt_slope ~ group, data = adult_data_scaled)
print(ttest_result)

print("\nOne-sample t-test against zero:")
ttest_result <- t.test(adult_data_scaled$scaled_rt_slope[adult_data_scaled$group == "TD"], mu = 0)
print(ttest_result)

# First, check the unique values in key columns to ensure correct filtering
print("\nUnique values in group column:")
print(unique(adult_data$group))

# Check sample sizes for each group
print("\nSample sizes for each group:")
sample_sizes <- adult_data %>%
  group_by(group) %>%
  summarise(n = n(), .groups = "drop")
print(sample_sizes)

# Get the actual unique values from the adult_data
group_vals <- unique(adult_data$group)

# Use the actual values from your data
asd_group <- group_vals[grep("ASD", group_vals, ignore.case = TRUE)][1]
td_group <- group_vals[!grepl("ASD", group_vals, ignore.case = TRUE)][1]

print(paste("\nUsing ASD group:", asd_group))
print(paste("Using TD group:", td_group))

# Extract adult_data for each group
asd_slopes <- adult_data %>% filter(group == asd_group) %>% pull(scaled_rt_slope)
td_slopes <- adult_data %>% filter(group == td_group) %>% pull(scaled_rt_slope)

# Additional statistics
print("\nDescriptive statistics:")
print(paste("ASD mean:", round(mean(asd_slopes, na.rm = TRUE), 3)))
print(paste("ASD SD:", round(sd(asd_slopes, na.rm = TRUE), 3)))
print(paste("TD mean:", round(mean(td_slopes, na.rm = TRUE), 3)))
print(paste("TD SD:", round(sd(td_slopes, na.rm = TRUE), 3)))

# Effect size (Cohen's d)
cohens_d <- (mean(asd_slopes, na.rm = TRUE) - mean(td_slopes, na.rm = TRUE)) / 
  sqrt((var(asd_slopes, na.rm = TRUE) + var(td_slopes, na.rm = TRUE)) / 2)
print(paste("\nCohen's d effect size:", round(cohens_d, 3)))

# Create the plot matching your style
slope_plot <- ggplot(slope_means_adult, aes(x = group, y = mean_slope, fill = group)) +
  geom_col(width = 0.6, alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_slope - se_slope,
                    ymax = mean_slope + se_slope),
                width = 0.2, size = 1) +
  scale_fill_manual(values = c("ASD" = "#FDB8B8",
                               "TD" = "#9FDEE0")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 1) +
  labs(
    title = "",
    x = "Group",
    y = "Scaled RT Slope",
    fill = "Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

print(slope_plot)

# Save the plot
ggsave("scaled_rt_slope_comparison.png", slope_plot, width = 8, height = 6, dpi = 300)

# Create boxplot for distribution

# Create boxplot matching the reference image
# Create boxplot matching the reference image
# Create bar plot with outlines
slope_barplot <- ggplot(adult_data, aes(x = group, y = scaled_rt_slope, fill = group)) +
  stat_summary(fun = mean, geom = "bar", width = 0.6, alpha = 0.8, 
               color = "black", linewidth = 0.5) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 2, color = "gray50") +
  scale_fill_manual(values = c("ASD" = "#CAB7E3",
                               "TD" = "#FCEBA0")) +
  scale_x_discrete(labels = c("ASD" = "ASD", "TD" = "NT")) +
  scale_y_continuous(limits = c(-0.025, 0.025)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  labs(
    title = "ASD and NT adults",
    x = "",
    y = "Scaled Reaction Time Slope"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(size = 12, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.y = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    legend.position = "none",
    panel.grid = element_blank()
  )

print(slope_barplot)

library(dplyr)
library(broom)

# Test for each group and get tidy output
adult_data %>%
  group_by(group) %>%
  summarise(
    mean_slope = mean(scaled_rt_slope, na.rm = TRUE),
    sd_slope = sd(scaled_rt_slope, na.rm = TRUE),
    n = sum(!is.na(scaled_rt_slope)),
    t_statistic = mean(scaled_rt_slope, na.rm = TRUE) / (sd(scaled_rt_slope, na.rm = TRUE) / sqrt(n)),
    df = n - 1,
    p_value = 2 * pt(abs(t_statistic), df, lower.tail = FALSE)
  )


# CALLS Analyses - 2AFC Combined (ASD vs. NT vs. Chance -------------------

# Load required libraries
library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)

# Read the data

# blast_data <- read.csv("/Users/ciriello.a/Blast Data/Matched_BLAST.csv")


# Check the structure of the data
print("Data structure:")
str(data)

# Check unique values in group column
print("\nUnique values in group column:")
print(unique(adult_data$group))

# Calculate means by group for key variables
group_means <- adult_data %>%
  group_by(group) %>%
  summarise(
    mean_subj_corr = mean(subj_corr, na.rm = TRUE),
    sd_subj_corr = sd(subj_corr, na.rm = TRUE),
    mean_rt = mean(mean_rt, na.rm = TRUE),
    sd_rt = sd(mean_rt, na.rm = TRUE),
    mean_hit_rate = mean(hit_rate, na.rm = TRUE),
    sd_hit_rate = sd(hit_rate, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(
    se_subj_corr = sd_subj_corr / sqrt(n),
    se_rt = sd_rt / sqrt(n),
    se_hit_rate = sd_hit_rate / sqrt(n)
  )

print("\nMean values by group:")
print(group_means)

# Perform t-tests for group comparisons
print("\n=== T-TEST RESULTS ===")

# Subject Correctness comparison
print("\nSubject Correctness: Group Comparison")
subj_corr_test <- t.test(subj_corr ~ group, data = adult_data)
print(subj_corr_test)



# Create visualization for Subject Correctness
# Create visualization for Subject Correctness with individual data points
adult_plot_offline <- ggplot(group_means, aes(x = group, y = mean_subj_corr, fill = group)) +
  # Add individual data points first (so they appear behind the bars)
  geom_jitter(data = adult_data,  # Use your original data frame here
              aes(x = group, y = subj_corr),
              width = 0.15,
              alpha = 0.4,
              size = 2,
              show.legend = FALSE) +
  # Add the bars
  geom_col(width = 0.6, alpha = 0.8, color = "black") +
  # Add error bars
  geom_errorbar(aes(ymin = mean_subj_corr - se_subj_corr,
                    ymax = mean_subj_corr + se_subj_corr),
                width = 0.2, linewidth = 1) +
  scale_fill_manual(values = c("ASD" = "#CAB7E3", "TD" = "#FCEBA0")) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "black", linewidth = 1) +
  labs(
    title = "Children",
    x = "Group",
    y = "Mean Subject Correctness",
    fill = "Group"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 12),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  ) +
  ylim(0, 1)

print(adult_plot_offline)
ggsave("subj_correctness_comparison.png", plot_subj_corr, width = 8, height = 6, dpi = 300)

# Summary statistics table
summary_table <- adult_data %>%
  group_by(group) %>%
  summarise(
    N = n(),
    Age_Mean = mean(age_numeric, na.rm = TRUE),
    Age_SD = sd(age_numeric, na.rm = TRUE),
    SubjCorr_Mean = mean(subj_corr, na.rm = TRUE),
    SubjCorr_SD = sd(subj_corr, na.rm = TRUE),
    HitRate_Mean = mean(hit_rate, na.rm = TRUE),
    HitRate_SD = sd(hit_rate, na.rm = TRUE),
    RT_Mean = mean(mean_rt, na.rm = TRUE),
    RT_SD = sd(mean_rt, na.rm = TRUE),
    .groups = "drop"
  )

print("\nSummary Statistics Table:")
print(summary_table)

mean_age <- mean(adult_data$age_numeric)
sd_age <- sd(adult_data$age_numeric)
print(mean_age)
print(sd_age)
library(dplyr)
library(broom)

# Test for each group if accuracy differs from chance (0.5)
adult_data %>%
  group_by(group) %>%
  summarise(
    mean_acc = mean(subj_corr, na.rm = TRUE),
    sd_acc = sd(subj_corr, na.rm = TRUE),
    n = sum(!is.na(subj_corr)),
    t_statistic = (mean_acc - 0.5) / (sd_acc / sqrt(n)),  # Changed: subtract 0.5
    df = n - 1,
    p_value = 2 * pt(abs(t_statistic), df, lower.tail = FALSE),
    sig = ifelse(p_value < 0.05, "***", "ns")
  )



# CALLS Analyses - 2AFC by Triplet Type -----------------------------------

# Filter for adults only
adult_data <- mola_data %>%
  filter(Age_Group == "Adult")

# Reshape data to long format for target vs nontarget comparison
adult_long <- adult_data %>%
  select(ID, group, target, nontarget) %>%
  pivot_longer(cols = c(target, nontarget),
               names_to = "trial_type",
               values_to = "accuracy")

# Calculate means and SEs by group and trial type
adult_summary <- adult_long %>%
  group_by(group, trial_type) %>%
  summarise(
    mean_acc = mean(accuracy, na.rm = TRUE),
    sd_acc = sd(accuracy, na.rm = TRUE),
    n = sum(!is.na(accuracy)),
    se_acc = sd_acc / sqrt(n),
    .groups = "drop"
  )

print("\n\n=== ADULTS: Summary Statistics ===")
print(adult_summary)

# T-tests for adults
print("\n=== ADULTS: Statistical Tests ===")

# 1. Within ASD: target vs nontarget
print("\n1. ASD Adults: Target vs Nontarget")
asd_adult_target <- adult_data %>% filter(group == "ASD") %>% pull(target)
asd_adult_nontarget <- adult_data %>% filter(group == "ASD") %>% pull(nontarget)
asd_adult_test <- t.test(asd_adult_target, asd_adult_nontarget, paired = TRUE)
print(asd_adult_test)

asd_target_chance <- t.test(asd_adult_target, mu = 0.5)
print(asd_target_chance)
asd_nontarget_chance <- t.test(asd_adult_nontarget, mu = 0.5)
print(asd_nontarget_chance)

# 2. Within NT: target vs nontarget
print("\n2. NT Adults: Target vs Nontarget")
nt_adult_target <- adult_data %>% filter(group == "NT") %>% pull(target)
nt_adult_nontarget <- adult_data %>% filter(group == "NT") %>% pull(nontarget)
nt_adult_test <- t.test(nt_adult_target, nt_adult_nontarget, paired = TRUE)
print(nt_adult_test)

nt_target_chance <- t.test(nt_adult_target, mu = 0.5)
print(nt_target_chance)
nt_nontarget_chance <- t.test(nt_adult_nontarget, mu = 0.5)
print(nt_nontarget_chance)

# 3. Between groups for target accuracy
print("\n3. ASD vs NT Adults: Target Accuracy")
adult_target_test <- t.test(target ~ group, data = adult_data)
print(adult_target_test)

# 4. Between groups for nontarget accuracy
print("\n4. ASD vs NT Adults: Nontarget Accuracy")
adult_nontarget_test <- t.test(nontarget ~ group, data = adult_data)
print(adult_nontarget_test)

# 5. Interaction: 2x2 repeated measures ANOVA
print("\n5. Adults: Group × Trial Type Interaction")
adult_anova <- aov(accuracy ~ group * trial_type + Error(ID/trial_type), 
                   data = adult_long)
print(summary(adult_anova))



# #CALLS Analyses - 2AFC By Triplet Type Children -------------------------

# Reshape data to long format for target vs nontarget comparison
# Calculate means and SEs by group and trial type
blast_summary <- blast_long %>%
  group_by(group, trial_type) %>%
  summarise(
    mean_acc = mean(accuracy, na.rm = TRUE),
    sd_acc = sd(accuracy, na.rm = TRUE),
    n = sum(!is.na(accuracy)),
    se_acc = sd_acc / sqrt(n),
    .groups = "drop"
  )

print("\n\n=== CHILDREN: Summary Statistics ===")
print(blast_summary)

# T-tests for children
print("\n=== CHILDREN: Statistical Tests ===")

# 1. Within ASD: target vs nontarget
print("\n1. ASD childrens: Target vs Nontarget")
asd_blast_target <- blast_data %>% filter(group == "ASD") %>% pull(target)
asd_blast_nontarget <- blast_data %>% filter(group == "ASD") %>% pull(nontarget)
asd_blast_test <- t.test(asd_blast_target, asd_blast_nontarget, paired = TRUE)
print(asd_blast_test)

asd_target_chance <- t.test(asd_blast_target, mu = 0.5)
print(asd_target_chance)
asd_nontarget_chance <- t.test(asd_blast_nontarget, mu = 0.5)
print(asd_nontarget_chance)

# 2. Within NT: target vs nontarget
print("\n2. NT childrens: Target vs Nontarget")
nt_blast_target <- blast_data %>% filter(group == "TD") %>% pull(target)
nt_blast_nontarget <- blast_data %>% filter(group == "TD") %>% pull(nontarget)
nt_blast_test <- t.test(nt_blast_target, nt_blast_nontarget, paired = TRUE)
print(nt_blast_test)

nt_target_chance <- t.test(nt_blast_target, mu = 0.5)
print(nt_target_chance)
nt_nontarget_chance <- t.test(nt_blast_nontarget, mu = 0.5)
print(nt_nontarget_chance)

# 3. Between groups for target accuracy
print("\n3. ASD vs NT childrens: Target Accuracy")
child_target_test <- t.test(target ~ group, data = blast_data)
print(child_target_test)

# 4. Between groups for nontarget accuracy
print("\n4. ASD vs NT childrens: Nontarget Accuracy")
child_nontarget_test <- t.test(nontarget ~ group, data = blast_data)
print(child_nontarget_test)

# 5. Interaction: 2x2 repeated measures ANOVA
print("\n5. childrens: Group × Trial Type Interaction")
adult_anova <- aov(accuracy ~ group * trial_type + Error(ID/trial_type), 
                   data = adult_long)
print(summary(adult_anova))


# Linear Regression Models ------------------------------------------------

---AGE x DIAGNOSIS---
model_2afc <- lm(subj_corr ~ Age_Group * diagnosis, data = mola_data)

model_rt <- lm(scaled_rt_slope ~ Age_Group * diagnosis, data = mola_data)

---SL Skills predicted---
  
child_model1.0 = lm(scaled_rt_slope ~ rsr1_std * group + age_numeric, data=blast_data)
summary(child_model1.0)

child_model1.1 = lm(accuracy~triplet_type*group*rsr1_std + age_numeric,data=blast_long)
summary(child_model1.1)

adult_model1.0 = lm(scaled_rt_slope ~ wj_fluency * group +age_numeric, data=adult_data)
summary(adult_model1.0)

adult_model1.1 = lm(mean_acc~ target_triplet*ASD*wj_fluency + age_numeric, data=calls_acc_triplet)
summary(adult_model1.1)

---Language skills predicted---

child_model2 = lm(rsr1_std ~ subj_corr*group + scaled_rt_slope*group + age_numeric, data=blast_data)
summary(child_model2)

adult_model2 = lm(wj_fluency ~ subj_corr*group + scaled_rt_slope*group +age_numeric, data=adult_data)
summary(adult_model2)





# Correlations b/w Language & SL ------------------------------------------

RSR predicting Scaled rt slope

p1 <- ggplot(blast_data, aes(x = rsr1_std, y = scaled_rt_slope, color = group)) +
  geom_point(alpha = 0.6, size = 3) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2, linewidth = 1.2) +
  scale_color_manual(values = c("ASD" = "#CAB7E3", "TD" = "#FCEBA0"),
                     labels = c("ASD", "TD")) +
  labs(x = "Language Skills (RSR Standard Score)",
       y = "RT Slope (scaled)",
       title = "Online Learning",
       subtitle = "b = -0.001, p = .029*") +
  theme_classic(base_size = 12) +
  theme(legend.position = "right",
        legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, color = "gray30"),
        axis.title = element_text(face = "bold"))
print(p1)

asd <- blast_data %>% filter(group == "ASD")

nt <- blast_data %>% filter(group == "TD")

cor.test(asd$rsr1_std, asd$scaled_rt_slope)
cor.test(nt$rsr1_std, nt$scaled_rt_slope)

cor.test(asd$rsr1_std, asd$subj_corr)
cor.test(nt$rsr1_std, nt$subj_corr)

p2 <- ggplot(blast_data, aes(x = rsr1_std, y = subj_corr, color = group)) +
  geom_point(alpha = 0.6, size = 3) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2, linewidth = 1.2) +
  scale_color_manual(values = c("ASD" = "#CAB7E3", "TD" = "#FCEBA0"),
                     labels = c("ASD", "TD")) +
  labs(x = "Language Skills (RSR Standard Score)",
       y = "2AFC Accuracy",
       title = "Offline Learning ",
       subtitle = "b = 0.007, p = .028*") +
  theme_classic(base_size = 12) +
  theme(legend.position = "right",
        legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, color = "gray30"),
        axis.title = element_text(face = "bold"))
print(p2)
combined_plot1 <- p1 + p2 + 
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Language Skills Predict Statistical Learning in Children",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5))
  )
print(combined_plot1)

p3 <- calls_acc_triplet %>%
  filter(target_triplet == "Attended Triplets") %>%
  ggplot(aes(x = wj_fluency, y = mean_acc, color = ASD)) +
  geom_point(alpha = 0.6, size = 3) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2, linewidth = 1.2) +
  scale_color_manual(values = c("ASD" = "#CAB7E3", "NT" = "#FCEBA0"),
                     labels = c("ASD", "NT")) +
  labs(x = "Language Skills (WJ Fluency)",
       y = "Accuracy",
       title = "Attended Triplets",
       subtitle = "") +
  theme_classic(base_size = 12) +
  theme(legend.position = "right",
        legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, color = "gray30"),
        axis.title = element_text(face = "bold"))
print(p3)

p4 <- calls_acc_triplet %>%
  filter(target_triplet == "Unattended Triplets") %>%
  ggplot(aes(x = wj_fluency, y = mean_acc, color = ASD)) +
  geom_point(alpha = 0.6, size = 3) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2, linewidth = 1.2) +
  scale_color_manual(values = c("ASD" = "#CAB7E3", "NT" = "#FCEBA0"),
                     labels = c("ASD", "NT")) +
  labs(x = "Language Skills (WJ Fluency)",
       y = "Accuracy",
       title = "Unattended Triplets",
       subtitle = "") +
  theme_classic(base_size = 12) +
  theme(legend.position = "right",
        legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, color = "gray30"),
        axis.title = element_text(face = "bold"))
print(p4)

asd_att <- calls_acc_triplet %>% filter(ASD == "ASD",
                                          target_triplet == "Attended Triplets")
asd_unatt <- calls_acc_triplet %>% filter(ASD == "ASD",
                                        target_triplet == "Unattended Triplets")

nt_att <- calls_acc_triplet %>% filter(ASD == "NT",
                                       target_triplet == "Attended Triplets")
nt_unatt <- calls_acc_triplet %>% filter(ASD == "NT",
                                       target_triplet == "Unattended Triplets")


cor.test(asd_att$wj_fluency, asd_att$mean_acc)
cor.test(nt_att$wj_fluency, nt_att$mean_acc)

cor.test(asd_unatt$wj_fluency, asd_unatt$mean_acc)
cor.test(nt_unatt$wj_fluency, nt_unatt$mean_acc)

combined_plot2 <- p3 + p4 + 
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Language Skills Predict Statistical Learning Adults",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
                  plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30"))
  )
print(combined_plot2)


# Demographics Table ------------------------------------------------------
library(dplyr)
library(knitr)
library(kableExtra)

# Get sample sizes
sample_info <- blast_data %>%
  group_by(group) %>%
  summarise(n_total = n())

# Extract values for each group
nt_n <- sample_info$n_total[sample_info$group == "TD"]
asd_n <- sample_info$n_total[sample_info$group == "ASD"]

# Calculate mean (SD) for each variable
nt_age <- blast_data %>% filter(group == "TD") %>% 
  summarise(result = paste0(round(mean(age_numeric, na.rm = TRUE), 1), 
                            " (", round(sd(age_numeric, na.rm = TRUE), 1), ")")) %>% pull(result)

asd_age <- blast_data %>% filter(group == "ASD") %>% 
  summarise(result = paste0(round(mean(age_numeric, na.rm = TRUE), 1), 
                            " (", round(sd(age_numeric, na.rm = TRUE), 1), ")")) %>% pull(result)

nt_rsr1 <- blast_data %>% filter(group == "TD") %>% 
  summarise(result = paste0(round(mean(rsr1_std, na.rm = TRUE), 1), 
                            " (", round(sd(rsr1_std, na.rm = TRUE), 1), ")")) %>% pull(result)

asd_rsr1 <- blast_data %>% filter(group == "ASD") %>% 
  summarise(result = paste0(round(mean(rsr1_std, na.rm = TRUE), 1), 
                            " (", round(sd(rsr1_std, na.rm = TRUE), 1), ")")) %>% pull(result)

nt_scq <- blast_data %>% filter(group == "TD") %>% 
  summarise(result = paste0(round(mean(scq_total, na.rm = TRUE), 1), 
                            " (", round(sd(scq_total, na.rm = TRUE), 1), ")")) %>% pull(result)

asd_scq <- blast_data %>% filter(group == "ASD") %>% 
  summarise(result = paste0(round(mean(scq_total, na.rm = TRUE), 1), 
                            " (", round(sd(scq_total, na.rm = TRUE), 1), ")")) %>% pull(result)

# Run t-tests
age_p <- t.test(age_numeric ~ group, data = blast_data)$p.value
rsr1_p <- t.test(rsr1_std ~ group, data = blast_data)$p.value
scq_p <- t.test(scq_total ~ group, data = blast_data)$p.value

# Format p-values
format_p <- function(p) {
  if (p < 0.0001) return("<0.0001")
  else return(round(p, 2))
}

# Create the table
demographics_table <- data.frame(
  Measure = c("Age (years)", "RSR1 Standard Score", "SCQ Total"),
  NT = c(nt_age, nt_rsr1, nt_scq),
  ASD = c(asd_age, asd_rsr1, asd_scq),
  p_value = c(format_p(age_p), format_p(rsr1_p), format_p(scq_p))
)

# Create column names with sample info
colnames(demographics_table) <- c(
  "Measure",
  paste0("TD n = ", nt_n),
  paste0("ASD n = ", asd_n),
  "p_value"
)

# Print the table
kable(demographics_table, align = c("l", "c", "c", "c")) %>%
  kable_styling(full_width = FALSE, position = "left")

## Adult Demographics Table

sample_info <- adult_data %>%
  group_by(group) %>%
  summarise(n_total = n())

# Extract values for each group
nt_n <- sample_info$n_total[sample_info$group == "NT"]
asd_n <- sample_info$n_total[sample_info$group == "ASD"]

# Calculate mean (SD) for each variable
nt_age <- blast_data %>% filter(group == "NT") %>% 
  summarise(result = paste0(round(mean(age_numeric, na.rm = TRUE), 1), 
                            " (", round(sd(age_numeric, na.rm = TRUE), 1), ")")) %>% pull(result)

asd_age <- blast_data %>% filter(group == "ASD") %>% 
  summarise(result = paste0(round(mean(age_numeric, na.rm = TRUE), 1), 
                            " (", round(sd(age_numeric, na.rm = TRUE), 1), ")")) %>% pull(result)

nt_rsr1 <- blast_data %>% filter(group == "NT") %>% 
  summarise(result = paste0(round(mean(rsr1_std, na.rm = TRUE), 1), 
                            " (", round(sd(rsr1_std, na.rm = TRUE), 1), ")")) %>% pull(result)

asd_rsr1 <- blast_data %>% filter(group == "ASD") %>% 
  summarise(result = paste0(round(mean(rsr1_std, na.rm = TRUE), 1), 
                            " (", round(sd(rsr1_std, na.rm = TRUE), 1), ")")) %>% pull(result)

nt_scq <- blast_data %>% filter(group == "NT") %>% 
  summarise(result = paste0(round(mean(scq_total, na.rm = TRUE), 1), 
                            " (", round(sd(scq_total, na.rm = TRUE), 1), ")")) %>% pull(result)

asd_scq <- blast_data %>% filter(group == "ASD") %>% 
  summarise(result = paste0(round(mean(scq_total, na.rm = TRUE), 1), 
                            " (", round(sd(scq_total, na.rm = TRUE), 1), ")")) %>% pull(result)

# Run t-tests
age_p <- t.test(age_numeric ~ group, data = adult_data)$p.value
rsr1_p <- t.test(rsr1_std ~ group, data = adult_data)$p.value
scq_p <- t.test(scq_total ~ group, data = adult_data)$p.value

# Format p-values
format_p <- function(p) {
  if (p < 0.0001) return("<0.0001")
  else return(round(p, 2))
}

# Create the table
demographics_table <- data.frame(
  Measure = c("Age (years)", "WJ Fluency Standard Score", "SCQ Total"),
  NT = c(nt_age, nt_rsr1, nt_scq),
  ASD = c(asd_age, asd_rsr1, asd_scq),
  p_value = c(format_p(age_p), format_p(rsr1_p), format_p(scq_p))
)

# Create column names with sample info
colnames(demographics_table) <- c(
  "Measure",
  paste0("TD n = ", nt_n),
  paste0("ASD n = ", asd_n),
  "p_value"
)

# Print the table
kable(demographics_table, align = c("l", "c", "c", "c")) %>%
  kable_styling(full_width = FALSE, position = "left")
# Scaled RT Slope Plots ---------------------------------------------------

library(patchwork)

# Determine the overall y-axis range from both datasets
y_min <- min(c(slope_means_adult$mean_slope - slope_means_adult$se_slope,
               slope_means_child$mean_slope - slope_means_child$se_slope))
y_max <- max(c(slope_means_adult$mean_slope + slope_means_adult$se_slope,
               slope_means_child$mean_slope + slope_means_child$se_slope))

# Add some padding
y_range <- c(y_min * 1.1, y_max * 1.1)

# Create adult plot with fixed y-axis
adult_plot <- ggplot(slope_means_adult, aes(x = group, y = mean_slope, fill = group)) +
  geom_col(width = 0.6, alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_slope - se_slope,
                    ymax = mean_slope + se_slope),
                width = 0.2, size = 1) +
  scale_fill_manual(values = c("ASD" = "#FDB9B9",
                               "TD" = "#9FDEE0")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 1) +
  ylim(y_range) +  # Set fixed y-axis
  labs(
    title = "Adults",
    x = "Group",
    y = "",
    fill = "Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

# Create child plot with same fixed y-axis
child_plot <- ggplot(slope_means_child, aes(x = group, y = mean_slope, fill = group)) +
  geom_col(width = 0.6, alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_slope - se_slope,
                    ymax = mean_slope + se_slope),
                width = 0.1, size = 1) +
  scale_fill_manual(values = c("ASD" = "#FDB8B8",
                               "TD" = "#9FDEE0")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 1) +
  ylim(y_range) +  # Set same fixed y-axis
  labs(
    title = "Children",
    x = "Group",
    y = "Scaled RT Slope",
    fill = "Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

# Combine plots side by side
combined_plot <- child_plot + adult_plot + 
  plot_layout(guides = "collect")

combined_plot




library(interactions)
model <- lm(subj_corr ~ Age_Group * diagnosis, data = mola_data)

# Test simple slopes
sim_slopes(model, pred = Age_Group, modx = diagnosis)

# This tells you:
# - For ASD: does accuracy increase from child to adult?
# - For NT: does accuracy increase from child to adult?
# - Are these slopes different?
# Corpora Wilcox Test -----------------------------------------------------

# Wilcoxon signed-rank tests: child vs adult norms across 4 nonwords
# BP_sum: child scores expected > adult (positive differences)
# ND_mean: child scores expected < adult (negative differences)

# --- Data from table ---
bp_adult  <- c(0.0122, 0.0103, 0.0231, 0.0032)
bp_child  <- c(0.0154, 0.0129, 0.0300, 0.0051)

nd_adult  <- c(5.50, 2.00, 4.50, 3.00)
nd_child  <- c(3.00, 1.50, 4.50, 0.50)

# --- Wilcoxon signed-rank tests ---
# BP: one-sided, child > adult (alternative = "greater" for child - adult)
bp_test <- wilcox.test(bp_child, bp_adult,
                       paired    = TRUE,
                       alternative = "greater",
                       exact     = TRUE)

# ND: one-sided, child < adult (alternative = "less" for child - adult)
nd_test <- wilcox.test(nd_child, nd_adult,
                       paired    = TRUE,
                       alternative = "less",
                       exact     = TRUE)

# --- Print results ---
cat("=== BP sum: child > adult ===\n")
print(bp_test)
cat("\n=== ND mean: child < adult ===\n")
print(nd_test)

# --- Summary table ---
results <- data.frame(
  Measure     = c("BP_sum", "ND_mean"),
  Direction   = c("child > adult", "child < adult"),
  V_statistic = c(bp_test$statistic, nd_test$statistic),
  p_value     = c(bp_test$p.value,    nd_test$p.value)
)
print(results, row.names = FALSE)

##ignore


# Hit Rate T-tests --------------------------------------------------------

t.test(hit_rate ~ group, data = adult_data)
t.test(hit_rate ~ group, data = child_data)
