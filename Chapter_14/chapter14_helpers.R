# Estimation helpers for Chapter 14 practicals.

estimate_chapter14_methods <- function(data) {
  month60 <- data[data$time_month == 60, ]

  # Match the chapter: both probability models use the month-60 risk set.
  fit_treat <- glm(treat_dmf ~ age + sex + edss0,
                   family = binomial(), data = month60)
  month60$ps <- predict(fit_treat, type = "response")
  month60$sw_treat <- ifelse(
    month60$treat_dmf == 1,
    mean(month60$treat_dmf) / month60$ps,
    (1 - mean(month60$treat_dmf)) / (1 - month60$ps)
  )

  fit_visit <- glm(visit ~ treat_dmf + age + sex + edss0,
                   family = binomial(), data = month60)
  month60$p_visit <- predict(fit_visit, type = "response")
  observed60 <- month60[month60$visit == 1 & !is.na(month60$edss), ]
  observed60$w_visit <- 1 / observed60$p_visit
  observed60$w_both <- observed60$sw_treat * observed60$w_visit

  estimate <- function(weight = NULL) {
    fit <- if (is.null(weight)) {
      lm(edss ~ treat_dmf, data = observed60)
    } else {
      lm(edss ~ treat_dmf, data = observed60,
         weights = observed60[[weight]])
    }
    unname(coef(fit)["treat_dmf"])
  }

  c(
    complete_case = estimate(),
    iptw = estimate("sw_treat"),
    iivw = estimate("w_visit"),
    combined = estimate("w_both")
  )
}

bootstrap_chapter14_crude <- function(data, B = 500, seed = 1416) {
  set.seed(seed)
  month60 <- data[data$time_month == 60 & !is.na(data$edss), ]
  crude_difference <- function(d) {
    means <- tapply(d$edss, d$treatment, mean)
    unname(means["DMF"] - means["TERI"])
  }
  point <- crude_difference(month60)
  centers <- unique(data$centerid)
  draws <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    sampled_centers <- sample(centers, length(centers), replace = TRUE)
    pieces <- lapply(sampled_centers, function(center) {
      data[data$centerid == center & data$time_month == 60 &
             !is.na(data$edss), ]
    })
    draws[b] <- tryCatch(crude_difference(do.call(rbind, pieces)),
                         error = function(e) NA_real_)
  }
  draws <- draws[is.finite(draws)]
  interval <- if (length(draws) >= 0.8 * B) {
    stats::quantile(draws, c(0.025, 0.975), names = FALSE)
  } else {
    c(NA_real_, NA_real_)
  }
  data.frame(
    estimate = point,
    lower_95 = interval[1],
    upper_95 = interval[2],
    successful_bootstraps = length(draws)
  )
}

# Center-level percentile bootstrap for the four month-60 estimates. Each draw
# samples centers with replacement, keeps each sampled center's patients and
# visits together, and refits the treatment and visit models. The returned
# intervals are the 2.5th and 97.5th percentiles of the bootstrap estimates.
bootstrap <- function(data, B = 500, seed = 1415) {
  set.seed(seed)
  center_ids <- unique(data$centerid)
  boot_estimates <- matrix(
    NA_real_, nrow = B, ncol = 4,
    dimnames = list(NULL, c("complete_case", "iptw", "iivw", "combined"))
  )

  for (b in seq_len(B)) {
    sampled_centers <- sample(center_ids, length(center_ids), replace = TRUE)
    pieces <- lapply(seq_along(sampled_centers), function(j) {
      center_rows <- data[data$centerid == sampled_centers[j], ]
      original_ids <- unique(center_rows$id)
      center_rows$id <- (j - 1L) * length(original_ids) +
        match(center_rows$id, original_ids)
      center_rows$centerid <- j
      center_rows
    })
    bootstrap_data <- do.call(rbind, pieces)
    boot_estimates[b, ] <- tryCatch(
      estimate_chapter14_methods(bootstrap_data),
      error = function(e) rep(NA_real_, ncol(boot_estimates))
    )
  }

  point_estimates <- estimate_chapter14_methods(data)
  intervals <- t(vapply(seq_along(point_estimates), function(j) {
    draws <- boot_estimates[, j]
    draws <- draws[is.finite(draws)]
    if (length(draws) < 0.8 * B) return(c(lower = NA_real_, upper = NA_real_))
    interval <- stats::quantile(draws, probs = c(0.025, 0.975), names = FALSE)
    stats::setNames(interval, c("lower", "upper"))
  }, numeric(2)))

  data.frame(
    method = names(point_estimates),
    estimate = unname(point_estimates),
    lower_95 = intervals[, 1],
    upper_95 = intervals[, 2],
    successful_bootstraps = colSums(is.finite(boot_estimates)),
    row.names = NULL
  )
}

