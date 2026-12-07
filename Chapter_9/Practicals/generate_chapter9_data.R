# Reproducible, synthetic TERI-DMF teaching data; no patient data.
# The saved dataset contains only observed baseline covariates, treatment, and
# the observed outcome. Generation-only quantities are not saved.
set.seed(9029)
n <- 6000
dat <- data.frame(
  age = pmin(pmax(round(rnorm(n, 44, 9)), 18), 64),
  female = rbinom(n, 1, 0.75),
  high_prior_relapse_activity = rbinom(n, 1, 0.35),
  elevated_baseline_edss = rbinom(n, 1, 0.30),
  prevDMTefficacy = factor(
    sample(c("None", "Low_efficacy", "Medium_high_efficacy"), n, TRUE,
           prob = c(0.45, 0.44, 0.11)),
    levels = c("None", "Low_efficacy", "Medium_high_efficacy")
  ),
  disease_duration = pmax(0.5, rnorm(n, 8, 4)),
  mri_activity = rbinom(n, 1, 0.30)
)
# Treatment assignment is generated as TERI/DMF labels for the learner-facing data.
ps_generation <- plogis(-1.25 + 0.035 * (dat$age - 44) +
                          0.35 * dat$female +
                          0.65 * dat$high_prior_relapse_activity +
                          0.55 * dat$elevated_baseline_edss)
dmf_assigned <- rbinom(n, 1, ps_generation)
dat$treatment <- factor(ifelse(dmf_assigned == 1, "DMF", "TERI"),
                        levels = c("TERI", "DMF"))
lp0 <- -3.1 - 0.012 * (dat$age - 44) + 0.10 * dat$female +
  0.20 * (dat$prevDMTefficacy == "None") +
  0.12 * (dat$prevDMTefficacy == "Medium_high_efficacy") +
  0.15 * dat$disease_duration / 10 + 0.18 * dat$mri_activity +
  0.55 * dat$high_prior_relapse_activity +
  0.55 * dat$elevated_baseline_edss
p0_generation <- plogis(lp0)
p1_generation <- plogis(lp0 + 0.60)
y0_generation <- rbinom(n, 1, p0_generation)
y1_generation <- rbinom(n, 1, p1_generation)
dat$y <- ifelse(dat$treatment == "DMF", y1_generation, y0_generation)
# Keep the learner-facing file observational: no ID, true score, risks, or
# unobserved potential outcomes.
dat <- dat[c(
  "age", "female", "high_prior_relapse_activity",
  "elevated_baseline_edss", "prevDMTefficacy", "disease_duration",
  "mri_activity", "treatment", "y"
)]
dir.create("data", showWarnings = FALSE)
saveRDS(dat, "data/chapter9_synthetic_data.rds")
cat("Saved", nrow(dat), "synthetic records. DMF starters:",
    sum(dat$treatment == "DMF"), "| TERI starters:",
    sum(dat$treatment == "TERI"), "\n")
