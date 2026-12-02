# Multilevel longitudinal EDSS imputation functions from the Chapter 14
# supporting code, adapted only for inclusion in this practical repository.
# Original source: https://github.com/smartdata-analysis-and-statistics/comparative-effectiveness/blob/main/resources/chapter_14/mlmi.r
# Method: Debray et al. (2023), doi:10.1177/09622802231172032.

# Small covariance helper called by the original imputation functions.
cor2cov <- function(sd, rho) {
  if (length(sd) != nrow(rho) || length(sd) != ncol(rho)) {
    stop("Invalid dimensions of 'sd' and/or 'rho'")
  }
  D <- diag(sd, nrow = length(sd), ncol = length(sd))
  D %*% rho %*% D
}

mice.impute.mlmi <- function(y, ry, x, type, wy = NULL, intercept = TRUE,
                             donors = 5L,
                             conversion = "pmm",
                             matchtype = 1L, ...)
{

  wy <- !ry
  x <- cbind(1, as.matrix(x))
  type <- c(2, type)
  names(type)[1] <- colnames(x)[1] <- "(Intercept)"

  clust <- names(type[type == -3]) # Clustering of patients
  rande <- names(type[type == 2]) # Random slopes - these are ignored
  group <- names(type[type == -2]) # Clustering of centers
  time <- names(type[type == 6]) # Time will be treated as a fixed effect and also be used to define the autocorrelation

  fixe <- names(type[type > 0])
  lev <- unique(x[, clust])
  X <- x[, fixe, drop = FALSE]
  Z <- x[, rande, drop = FALSE]
  xobs <- x[ry, , drop = FALSE]
  yobs <- y[ry]
  Xobs <- X[ry, , drop = FALSE]
  Zobs <- Z[ry, , drop = FALSE]

  fixmodel <- paste("yobs ~ ", paste(fixe[-1L], collapse = "+"))

  suppressWarnings(fit <- try(lme(formula(fixmodel),
                                  random =  formula(paste("~1|", group, "/", clust)),
                                  correlation = corExp(form = formula(paste("~", time, "|", group, "/", clust))),
                                  data = data.frame(yobs, xobs),
                                  control = list(returnObject = TRUE))))


  if (("try-error" %in% class(fit))) {
    stop("Estimation of multilevel model failed!")
  }

  # Extract the treatment effect
  #print(fixef(fit)["x"])

  vnames <- names(fixef(fit))

  # Store the observed predictions
  yhatobs <- predict(fit, level = 2)
  yimp_raw <- yimp_pmm <- y

  sigmahat <- fit$sigma # fit_intervals$sigma["est."]
  df <- nrow(fit$data) - length(fixef(fit))

  rancoef_group <- as.matrix(ranef(fit)[[group]])
  lambda_group <- t(rancoef_group) %*% rancoef_group
  psi_group_star <- lambda_group/rchisq(1, df = nrow(rancoef_group))

  rancoef_clust <- as.matrix(ranef(fit)[[clust]])
  lambda_clust <- t(rancoef_clust) %*% rancoef_clust
  psi_clust_star <- lambda_clust/rchisq(1, df = nrow(rancoef_clust))

  cs <- fit$modelStruct$corStruct
  range_star <- as.numeric(coef(cs, unconstrained = FALSE))


  fit_intervals <- try(intervals(fit), silent = TRUE)

  if (!("try-error" %in% class(fit_intervals))) {
    # Draw random sample for the range of the autocorrelation matrix
    se_log_range = (log(fit_intervals$corStruct[, "upper"]) - log(fit_intervals$corStruct[, "lower"])) / (2*qnorm(0.975))
    range_star <- exp(rnorm(1, mean = log(fit_intervals$corStruct[, "est."]), sd = se_log_range))

    se_log_tau_center <- (log(((fit_intervals$reStruct[[group]])["sd((Intercept))","upper"])) - log(((fit_intervals$reStruct[[group]])["sd((Intercept))","lower"])))/(2*qnorm(0.975))
    se_log_tau_patient <- (log(((fit_intervals$reStruct[[clust]])["sd((Intercept))","upper"])) - log(((fit_intervals$reStruct[[clust]])["sd((Intercept))","lower"])))/(2*qnorm(0.975))

    # Derive SE for the between-study SD directly from lme4
    tau_patient_star <- exp(rnorm(n = 1, mean = log((fit_intervals$reStruct[[clust]])["sd((Intercept))","est."]), sd = se_log_tau_patient))
    psi_clust_star <- tau_patient_star**2
  }

  psi_star <- as.numeric(psi_group_star + psi_clust_star)


  # Draw a random sample for the residual error
  sigma2star <- df * sigmahat^2/rchisq(n = 1, df = df)

  # Rescale the covariance matrix to the new draw of sigma
  covmat <- sigma2star * (vcov(fit)/sigmahat^2)
  rv <- t(chol(covmat))

  # Draw random sample for the beta coefficients
  beta_star <- fixef(fit) + rv %*% rnorm(ncol(rv))
  rownames(beta_star) <- vnames

  # Store predictions for all missing rows, then match donors from the full
  # observed outcome set as in Chapter 14's fast implementation.
  yhatmis_all <- rep(NA_real_, length(y))

  # Iterate over all patients
  for (jj in seq_along(lev)) {
    Xi <- as.matrix(Xobs[xobs[, clust] == lev[jj], ])

    if (sum(xobs[,clust] == lev[jj]) <= 1) {
      # If we only have one observation, Xi is a single-column matrix but should be a single-row
      Xi <- t(Xi)
    }

    # Check if we need to impute anything
    if (sum(is.na(y[x[,clust] == lev[jj]])) == 0) {
      next
    }

    # Identify all relevant time points
    spatDat <- data.frame(time = sort(unique(x[x[,clust] == lev[jj], time])))

    cs1Exp <- corExp(value = range_star, form = ~ time)
    cs1Exp <- Initialize(cs1Exp, spatDat)
    sigma_full <- cor2cov(sd = rep(sqrt(sigma2star), nrow(spatDat)), rho = corMatrix(cs1Exp))

    # Population-level predictions
    blup_pop_beta <- x[x[,clust] == lev[jj], vnames] %*% beta_star[vnames,]

    yi <- yobs[xobs[, clust] == lev[jj]]
    ti <- as.matrix(Xobs[xobs[, clust] == lev[jj], time])
    Zi <- as.matrix(Zobs[xobs[, clust] == lev[jj], ])
    idx <- spatDat$time %in% ti

    sigma_all_pat <- sigma_full[idx, idx]

    psistar_zi <- psi_star %*% t(Zi)
    zi_psistar_zi <- Zi %*% psistar_zi

    resid_pop_blup <- (yi - Xi[,vnames] %*% beta_star[vnames,])

    Mi <- psistar_zi %*% chol2inv(chol(zi_psistar_zi + sigma_all_pat))
    myi <- Mi %*% resid_pop_blup # Mean of the conditional random effect for each cluster
    vyi <- psi_star - Mi %*% Zi * psi_star

    # Draw random draws for the random effects
    bi_star <- myi + sqrt(vyi) * rnorm(length(myi))

    # Derive the linear predictor on the cluster level
    blup_clust_beta <- blup_pop_beta + rep(bi_star, each = nrow(spatDat))

    y_pred_resid <- y[x[,clust] == lev[jj]] - blup_clust_beta

    # Identify observed and missing residuals
    dependent.ind <- which(is.na(y_pred_resid))
    given.ind <- which(!is.na(y_pred_resid))

    C <- sigma_full[dependent.ind, given.ind, drop = FALSE]
    D <- sigma_full[given.ind, given.ind]

    CDinv <-  C %*% chol2inv(chol(D))

    # Derive the conditional residual errors
    cMu <- as.vector(CDinv %*% y_pred_resid[given.ind])

    y_pred_resid[dependent.ind] <- cMu

    # Store expected conditional predictions at this patient's missing visits.
    index_pat <- which(x[, clust] == lev[jj])
    index_missing_pat <- index_pat[wy[index_pat]]
    yhatmis_all[index_missing_pat] <-
      blup_clust_beta[wy[index_pat]] + y_pred_resid[wy[index_pat]]
  }

  idx_pmm <- mice:::matchindex(d = yhatobs, t = yhatmis_all[wy], k = 5L)
  yimp_pmm[wy] <- yobs[idx_pmm]
  # Return the imputed values
  yimp_pmm[wy]
}



# Memory-efficient wrapper for the practical's 5,000-patient panel. The
# original fast implementation assembled a dense 55,000 x 55,000 matrix,
# which exceeds ordinary workstation memory. The per-imputation helper above
# performs the same model-based draws patient by patient.
impute_y_mice_3l <- function(
    data,
    formula = ~ time + time:treat_dmf + time:age + age + sex + edss0,
    n.imp = 10,
    seed = NULL) {
  # Required columns describe the outcome, patient/center hierarchy, and visit
  # time. Users choose the fixed-effect covariates and interactions in formula.
  required <- c("id", "centerid", "time_month", "edss")
  if (!all(required %in% names(data))) {
    stop("data must contain: ", paste(required, collapse = ", "), call. = FALSE)
  }
  if (length(formula) != 2L || !inherits(formula, "formula")) {
    stop("formula must be a one-sided formula, for example ~ time + age + sex.",
         call. = FALSE)
  }

  original_order <- order(data$id, data$time_month)
  data <- data[original_order, , drop = FALSE]
  model_data <- data
  # The model uses visit index for its time trend and serial-correlation scale.
  model_data$time <- data$time_month / 6

  fixed_matrix <- stats::model.matrix(formula, data = model_data)
  fixed_matrix <- fixed_matrix[, colnames(fixed_matrix) != "(Intercept)", drop = FALSE]

  # Time is always included as a fixed effect and is also required by the
  # longitudinal correlation model, even if it is omitted from formula.
  if (!"time" %in% colnames(fixed_matrix)) {
    fixed_matrix <- cbind(time = model_data$time, fixed_matrix)
  }
  # The special time column is added once below and receives MLMI's time type.
  fixed_matrix <- fixed_matrix[, colnames(fixed_matrix) != "time", drop = FALSE]
  if (anyNA(fixed_matrix)) {
    stop("Covariates in formula must be observed for every scheduled row.",
         call. = FALSE)
  }

  x <- data.frame(
    patid = data$id,
    centerid = data$centerid,
    time = model_data$time,
    fixed_matrix,
    check.names = FALSE
  )
  type <- stats::setNames(rep(1, ncol(x)), names(x))
  type["patid"] <- -3
  type["centerid"] <- -2
  type["time"] <- 6

  set.seed(seed)

  y <- data$edss
  ry <- !is.na(y)

  imputations <- lapply(seq_len(n.imp), function(i) {
    completed <- y
    completed[!ry] <- mice.impute.mlmi(y = y, ry = ry, x = x, type = type)
    completed
  })
  result <- do.call(cbind, imputations)

  # Return rows in the same order as the supplied dataset.
  result[order(original_order), , drop = FALSE]
}
