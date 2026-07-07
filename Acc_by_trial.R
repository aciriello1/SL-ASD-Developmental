Accuracy by Trial Analyses


# By Trial Accuracy GLMER -------------------------------------------------

input_path3 <-
  "/Users/ciriello.a/Blast Data/Accuracy by Trial"

acclist_child <-
  list.files(path = input_path3,
             pattern = "*by_trial_blast|spoli.csv", full.names = T)

acclist_spoli <-
  list.files(path = input_path3,
             pattern = "*by_trial_spoli|.csv", full.names = T)


acclist_child <- bind_rows(acclist_blast, acclist_spoli)

acclist_adult <-
  list.files(path = input_path3,
             pattern = "*by_trial_calls.csv", full.names = T)



library("stringr")

tname_child <- str_extract(basename(acclist_child), "(?<=blast_|spoli_)\\S{3}")

tname_adult <- str_extract(basename(acclist_adult), "(?<=CALLS_)\\S{3}")

acc_trial_child <- lapply(acclist_child, read.csv)
acc_trial_adult <- lapply(acclist_adult, read.csv)

for (i in 1:length(acc_trial_child)) {
  acc_trial_child[[i]]$task <-tname_child[i]
}
acc_trial_child <- do.call(rbind, acc_trial_child)
acc_trial_child <- acc_trial_child[,!names(acc_trial_child) %in% "X"]

for (i in 1:length(acc_trial_adult)) {
  acc_trial_adult[[i]]$task <-tname_adult[i]
}
acc_trial_adult <- do.call(rbind, acc_trial_adult)
acc_trial_adult <- acc_trial_adult[,!names(acc_trial_adult) %in% "X"]


library(dplyr)

# Standardize BLAST data
blast_clean <- acc_trial_child %>%
  select(
    participant_id = subj,
    trial_number = trial_order,
    response = ans,
    correct_answer = key,
    accuracy = corr
  ) %>%
  mutate(sample = "blast")

# Standardize CALLS data
calls_clean <- acc_trial_adult %>%
  select(
    participant_id = Participant.Public.ID,
    trial_number = Trial.Number,
    response = Response,
    correct_answer = Spreadsheet..answer_key,
    accuracy = accuracy,
    target_triplet = target_triplet
  ) %>%
  mutate(sample = "calls")

calls_clean <- calls_clean %>%
  mutate(participant_id = gsub("CALLS_", "CALLS", participant_id))

demo <- read.csv("/Users/ciriello.a/All MOLA Data.csv")



# Combine them
combined_data <- bind_rows(blast_clean, calls_clean)

combined_data <- combined_data %>%
  left_join(
    demo %>% select(ID, Age_Group, group),
    by = c("participant_id" = "ID")
  )

combined_data <- combined_data %>%
  filter(!is.na(Age_Group), !is.na(group))

acc_trial <- combined_data

blast_demo <- read.csv("/Users/ciriello.a/Blast Data/blast_all.csv")
calls_demo <- read.csv("/Users/ciriello.a/Blast Data/calls_participant_ids.csv")

calls_demo <- calls_demo %>%
  mutate(participant_id = gsub("CALLS_", "CALLS", CALLS.ID))

library(dplyr)

acc_trial <- acc_trial %>%
  left_join(
    blast_demo %>% select(ID, age_numeric),  # Select only the columns you need
    by = c("participant_id" = "ID")  # Match participant_id in acc_trial to ID in blast_demo
  )

acc_trial <- acc_trial %>%
  left_join(
    calls_demo %>% select(participant_id, AGE),
    by = "participant_id"
  ) %>%
  mutate(
    # Fill age_numeric: use existing value if present, otherwise use AGE from calls_demo
    age_numeric = ifelse(is.na(age_numeric), AGE, age_numeric)
  ) %>%
  select(-AGE)  # Remove the temporary AGE column

write.csv(acc_trial, "/Users/ciriello.a/MOLA_acc_trial.csv")

```{r}

install.packages("lme4", type = "source")
library(lme4)

# Data preparation
acc_trial <- acc_trial %>%
  mutate(
    # Ensure factors are properly coded
    Age_Group = factor(Age_Group, levels = c("Child", "Adult")),
    group = factor(group, levels = c("NT", "ASD")),  # or TD if you have TD instead of NT
    participant_id = factor(participant_id),
    
    # Center trial number for easier interpretation (mean = 16.5)
    trial_centered = trial_number - 16.5
  )

# Check data structure
str(acc_trial)
table(acc_trial$Age_Group, acc_trial$group)

# Fit GLMER model
# Simpler model - remove trial slope from random effects
logacc_trial_simple <- glmer(
  accuracy ~ Age_Group * group * trial_centered + 
    (1 | participant_id),  # Only random intercept
  data = acc_trial,
  family = binomial,
  contrasts = list(
    Age_Group = c(-0.5, 0.5),
    group = c(-0.5, 0.5)
  ),
  control = glmerControl(optimizer = "bobyqa")
)

summary(logacc_trial_simple)

# Extract and save coefficients
accModel <- summary(logacc_trial)
accModel_coef <- round(accModel$coefficients, 3)

# Save to CSV
write.csv(as.data.frame(accModel_coef), "accModel_trial.csv", row.names = TRUE)

# Optional: Test simpler models if convergence issues occur
# Model without trial slope in random effects
logacc_trial_simple <- glmer(
  accuracy ~ Age_Group * group * trial_centered + 
    (1 | participant_id),
  data = acc_trial,
  family = binomial,
  contrasts = list(
    Age_Group = c(-0.5, 0.5),
    group = c(-0.5, 0.5)
  ),
  control = glmerControl(optimizer = "bobyqa")
)

summary(logacc_trial_simple)

#######
Looking at the interaction
#######

library(emmeans)

# Get estimated marginal means
emm <- emmeans(logacc_trial_simple, ~ group | Age_Group)
pairs(emm)

# Or get simple effects
emm2 <- emmeans(logacc_trial_simple, ~ Age_Group | group)
pairs(emm2)

# Get means
means_data <- acc_trial %>%
  group_by(Age_Group, group) %>%
  summarise(mean_acc = mean(accuracy), .groups = "drop")

# Simple plot
# Get means
means_data <- acc_trial %>%
  group_by(Age_Group, group) %>%
  summarise(mean_acc = mean(accuracy), .groups = "drop")

# View the data
print(means_data)

# Base R plot (no ggplot2 needed)
plot(c(1, 2), c(0, 1), type = "n", 
     xlab = "Age Group", ylab = "Mean Accuracy",
     main = "Age × Diagnosis Interaction",
     xaxt = "n", xlim = c(0.8, 2.2), ylim = c(0, 1))
axis(1, at = c(1, 2), labels = c("Child", "Adult"))

# Get values for each group
nt_child <- means_data$mean_acc[means_data$Age_Group == "Child" & means_data$group == "NT"]
nt_adult <- means_data$mean_acc[means_data$Age_Group == "Adult" & means_data$group == "NT"]
asd_child <- means_data$mean_acc[means_data$Age_Group == "Child" & means_data$group == "ASD"]
asd_adult <- means_data$mean_acc[means_data$Age_Group == "Adult" & means_data$group == "ASD"]

# Plot NT line
lines(c(1, 2), c(nt_child, nt_adult), col = "blue", lwd = 2)
points(c(1, 2), c(nt_child, nt_adult), col = "blue", pch = 19, cex = 1.5)

# Plot ASD line
lines(c(1, 2), c(asd_child, asd_adult), col = "red", lwd = 2)
points(c(1, 2), c(asd_child, asd_adult), col = "red", pch = 19, cex = 1.5)

# Add legend
legend("topright", legend = c("NT", "ASD"), 
       col = c("blue", "red"), lwd = 2, pch = 19)

# Add text labels with values
text(1, nt_child, labels = round(nt_child, 2), pos = 3, col = "blue")
text(2, nt_adult, labels = round(nt_adult, 2), pos = 3, col = "blue")
text(1, asd_child, labels = round(asd_child, 2), pos = 1, col = "red")
text(2, asd_adult, labels = round(asd_adult, 2), pos = 1, col = "red")


###########
Looking at Age as a Continuous variable
###########

# Replace Age_Group with continuous age
# Use the simpler model without quadratic term
logacc_age_linear <- glmer(
  accuracy ~ age_centered * group + trial_centered + 
    (1 | participant_id),
  data = acc_trial,
  family = binomial,
  contrasts = list(group = c(-0.5, 0.5)),
  control = glmerControl(optimizer = "bobyqa")
)

summary(logacc_age_linear)

## Visualizing Age Trajectories

# Calculate mean accuracy by age and group
acc_by_age <- acc_trial %>%
  group_by(participant_id, age_numeric, group) %>%
  summarise(mean_acc = mean(accuracy), .groups = "drop")

# Base R plot with trend lines
plot(mean_acc ~ age_numeric, data = acc_by_age, 
     col = ifelse(group == "NT", "blue", "red"),
     pch = 19, cex = 1.2,
     xlab = "Age (years)", ylab = "Accuracy",
     main = "Statistical Learning Accuracy by Age and Diagnosis")

# Add trend lines
nt_data <- acc_by_age %>% filter(group == "NT")
asd_data <- acc_by_age %>% filter(group == "ASD")

# Linear fits
nt_fit <- lm(mean_acc ~ age_numeric, data = nt_data)
asd_fit <- lm(mean_acc ~ age_numeric, data = asd_data)

# Draw lines
abline(nt_fit, col = "blue", lwd = 2)
abline(asd_fit, col = "red", lwd = 2)

legend("topright", legend = c("NT", "ASD"), 
       col = c("blue", "red"), pch = 19, lwd = 2)

# Add text with slopes
nt_slope <- round(coef(nt_fit)[2], 4)
asd_slope <- round(coef(asd_fit)[2], 4)
text(max(acc_by_age$age_numeric, na.rm = TRUE) * 0.7, 0.2, 
     paste0("NT slope: ", nt_slope, "\nASD slope: ", asd_slope))


library(emmeans)

# Get slopes for each group
emtrends(logacc_age_linear, ~ group, var = "age_centered")

# Test if slopes differ
emtrends(logacc_age_linear, pairwise ~ group, var = "age_centered")

