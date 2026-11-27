# Generate the Chapter 8 teaching cohort for treatment-effect modification by
# previous DMT efficacy. Treatment assignment is confounded by gender and prior
# relapses. Age predicts previous efficacy and relapse, confounding their
# association; age does not affect treatment assignment.

script_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_directory <- if (length(script_argument)) {
  dirname(normalizePath(sub("^--file=", "", script_argument[[1]])))
} else {
  normalizePath(".")
}

generate_chapter8_data <- function(
    n = 10000,
    seed = 1855,
    target_dmf_share = 0.74,
    target_relapse_prevalence = 0.10,
    beta_treatment = -0.80,
    beta_previous_efficacy = 0.25,
    beta_interaction = 0.65,
    beta_age = 0.25,
    beta_gender = 0.15,
    beta_prior_relapse = 0.55) {
  set.seed(seed)

  age <- round(truncnorm::rtruncnorm(n, a = 18, b = 64, mean = 48, sd = 12))
  # Center and scale age in decades. Age generates previous efficacy and also
  # predicts relapse, so it confounds the previous-efficacy/relapse association.
  age_c <- (age - 48) / 10

  gender <- factor(
    sample(c("Female", "Male"), n, replace = TRUE),
    levels = c("Female", "Male")
  )
  female <- as.integer(gender == "Female")
  prerelapseNum <- stats::rpois(n, lambda = 0.44)

  # Previous DMT efficacy depends on age alone, plus Bernoulli variation.
  p_prev_high <- stats::plogis(-0.25 + 0.45 * age_c)
  prev_high <- stats::rbinom(n, size = 1, prob = p_prev_high)
  prevDMTefficacy <- factor(
    ifelse(prev_high == 1, "High", "Low"),
    levels = c("Low", "High")
  )

  # Treatment assignment depends only on gender and prior relapse count.
  treatment_lp <- 0.45 * female + 0.35 * prerelapseNum
  treatment_intercept <- stats::uniroot(
    function(a) mean(stats::plogis(a + treatment_lp)) - target_dmf_share,
    interval = c(-10, 10)
  )$root
  p_dmf <- stats::plogis(treatment_intercept + treatment_lp)
  treatment <- factor(
    ifelse(stats::runif(n) < p_dmf, "DMF", "TERI"),
    levels = c("TERI", "DMF")
  )
  treat_dmf <- as.integer(treatment == "DMF")

  # The treatment effect varies by previous-efficacy group on the log-odds
  # scale through beta_interaction. Age is a common cause of efficacy and
  # relapse; gender and prior relapses confound treatment and relapse.
  outcome_lp <- beta_age * age_c + beta_gender * female +
    beta_prior_relapse * prerelapseNum +
    beta_previous_efficacy * prev_high +
    beta_treatment * treat_dmf +
    beta_interaction * treat_dmf * prev_high
  outcome_intercept <- stats::uniroot(
    function(a) mean(stats::plogis(a + outcome_lp)) - target_relapse_prevalence,
    interval = c(-20, 10)
  )$root
  p_relapse <- stats::plogis(outcome_intercept + outcome_lp)
  set.seed(seed + 1)
  y <- stats::rbinom(n, size = 1, prob = p_relapse)

  data.frame(
    age, age_c, gender, female, prerelapseNum, prevDMTefficacy, prev_high,
    treatment, treat_dmf, y
  )
}

chapter8_data <- generate_chapter8_data(n = 10000, seed = 1855)
data_directory <- file.path(script_directory, "data")
dir.create(data_directory, showWarnings = FALSE, recursive = TRUE)
output_path <- file.path(data_directory, "chapter8_effect_modification_data.rds")
saveRDS(chapter8_data, output_path)

cat("Saved", nrow(chapter8_data), "rows to", output_path, "\n")
cat("DMF share:", round(mean(chapter8_data$treat_dmf), 3), "\n")
cat("Any-relapse prevalence:", round(mean(chapter8_data$y), 3), "\n")
cat("Previous-efficacy group shares:\n")
print(round(prop.table(table(chapter8_data$prevDMTefficacy)), 3))
cat("Treatment assignment by previous-efficacy group:\n")
print(round(prop.table(table(chapter8_data$prevDMTefficacy,
                             chapter8_data$treatment), margin = 1), 3))
