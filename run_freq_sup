library(glmnet)
library(rms)
library(logistf)

# ============================================================
# Harrell step-down approximation
# ============================================================

prune_predictor_harrell <- function(x, eta_full, r2_threshold = 0.99) {
  x <- as.data.frame(x)
  eta_full <- as.numeric(eta_full)
  predictors <- names(x)
  p <- ncol(x)

  empty_b <- c("Intercept" = mean(eta_full), setNames(rep(0, p), predictors))
  empty_kept <- setNames(integer(p), predictors)

  if (p == 0L || stats::sd(eta_full) < 1e-12) {
    return(list(
      coefficients = empty_b,
      kept = empty_kept,
      r2 = 0,
      path = data.frame(step = 0L, r2 = 0)
    ))
  }

  # Fit auxiliary OLS using predictors
  dat <- data.frame(eta_full = eta_full, x[, predictors, drop = FALSE])
  fm <- reformulate(predictors, response = "eta_full")

  a <- rms::ols(fm, data = dat, sigma = 1, x = TRUE, y = TRUE)
  s <- rms::fastbw(a, aics = 10000)

  # Extract auxiliary OLS coefficients
  X <- model.matrix(fm, data = dat)
  cn <- colnames(X)
  cn[1] <- "Intercept"
  full_betas <- coef(a)[cn]

  # Extract fastbw coefficient history and prepend full model
  B <- as.matrix(s$Coefficients)
  B <- rbind(full_betas, B)

  # Approximate linear predictors and R-squared along step-down path
  eta_path <- X %*% t(B)
  r2 <- vapply(seq_len(ncol(eta_path)), function(j) {
    z <- eta_path[, j]
    if (stats::sd(z) < 1e-12) return(0)
    stats::cor(z, eta_full)^2
  }, numeric(1))

  path <- data.frame(step = seq_along(r2) - 1L, r2 = r2)

  # Select smallest model meeting R-squared threshold
  eligible <- which(r2 >= r2_threshold)
  best <- if (length(eligible) > 0L) max(eligible) else 1L

  b <- B[best, ]
  b_complete <- empty_b
  b_complete[names(b)] <- b

  selected <- names(which(abs(b_complete[predictors]) > 1e-12))
  kept <- as.integer(predictors %in% selected)
  names(kept) <- predictors

  list(
    coefficients = b_complete,
    kept = kept,
    r2 = unname(r2[best]),
    path = path
  )
}

# ============================================================
# Prediction helpers for step-down and Firth models
# ============================================================

predict_harrell_stepdown <- function(result, newdata) {
  b <- result$coefficients
  pred_cols <- setdiff(names(b), "Intercept")
  X <- if (length(pred_cols) > 0L) {
    cbind("Intercept" = 1, as.matrix(newdata[, pred_cols, drop = FALSE]))
  } else {
    matrix(1, nrow = nrow(newdata), ncol = 1L, dimnames = list(NULL, "Intercept"))
  }
  plogis(as.vector(X %*% b))
}

predict_firth <- function(fit, newdata, type = c("response", "link")) {
  type <- match.arg(type)
  betas <- coef(fit)
  pred_cols <- setdiff(names(betas), "(Intercept)")
  X <- if (length(pred_cols) > 0L) {
    cbind("(Intercept)" = 1, as.matrix(newdata[, pred_cols, drop = FALSE]))
  } else {
    matrix(1, nrow = nrow(newdata), ncol = 1L, dimnames = list(NULL, "(Intercept)"))
  }
  eta <- as.vector(X %*% betas)
  if (type == "link") eta else plogis(eta)
}

# ============================================================
# Run one simulation replication
# ============================================================

run_freq_sup <- function(i, scenario_id, ndev, n.para, beta0, beta, fixed_patients,
                         data_dir = "simulation_data") {

  # Read existing simulation dataset
  data_file <- simulation_file(scenario_id, ndev, i, data_dir)
  sim_data <- readRDS(data_file)
  data.dev <- sim_data$data.dev
  data.val <- sim_data$data.val

  predictor_names <- paste0("X", seq_len(n.para))
  x <- data.dev[, predictor_names, drop = FALSE]
  y <- as.numeric(data.dev$y)
  xval <- data.val[, predictor_names, drop = FALSE]
  yval <- as.numeric(data.val$y)
  fixed_x <- fixed_patients[, predictor_names, drop = FALSE]

  x_mat <- as.matrix(x)
  xval_mat <- as.matrix(xval)
  fixed_mat <- as.matrix(fixed_x)
  p_true_val <- plogis(as.numeric(beta0 + xval_mat %*% as.numeric(beta)))
  p_true_pat <- as.numeric(fixed_patients$p_true)

  prev <- 0.3
  auc <- 0.8
  methods <- c(
    "RG-opt",
    "RG-min",
    "Firth",
    "SD-RG-min",
    "SD-RG-opt",
    "SD-Firth",
    "ALS-Firth",
    "ALS-RG-min"
  )

  method_result <- matrix(NA_character_, nrow = length(methods), ncol = 10 + n.para)

  patient_result <- expand.grid(
    simulation = i,
    method = methods,
    patient_id = seq_len(nrow(fixed_patients)),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  patient_result$p_true <- p_true_pat[patient_result$patient_id]
  patient_result$p_estimated <- NA_real_

  # 1. Ridge with CV at lambda.min
  ridge_cv <- glmnet::cv.glmnet(
    x_mat, y,
    alpha = 0,
    family = "binomial",
    type.measure = "deviance",
    nfolds = 10
  )
  lambda_ridge_cv <- ridge_cv$lambda.min
  p_val <- as.numeric(predict(ridge_cv, newx = xval_mat, s = lambda_ridge_cv, type = "response"))
  p_pat <- as.numeric(predict(ridge_cv, newx = fixed_mat, s = lambda_ridge_cv, type = "response"))
  varsel_ridge_cv <- rep(1L, n.para)
  scores <- as.numeric(measures(yval, p_val, p_true_val))
  method_result[1, ] <- c(prev, auc, ndev, "RG-opt", scores, as.integer(varsel_ridge_cv), lambda_ridge_cv)
  patient_result$p_estimated[patient_result$method == "RG-opt"] <- p_pat

  # 2. Ridge without CV (smallest lambda on glmnet sequence)
  ridge_nocv <- glmnet::glmnet(x_mat, y, alpha = 0, family = "binomial")
  lambda_ridge_min <- min(ridge_nocv$lambda)
  p_val <- as.numeric(predict(ridge_nocv, newx = xval_mat, s = lambda_ridge_min, type = "response"))
  p_pat <- as.numeric(predict(ridge_nocv, newx = fixed_mat, s = lambda_ridge_min, type = "response"))
  varsel_ridge_min <- rep(1L, n.para)
  scores <- as.numeric(measures(yval, p_val, p_true_val))
  method_result[2, ] <- c(prev, auc, ndev, "RG-min", scores, as.integer(varsel_ridge_min), lambda_ridge_min)
  patient_result$p_estimated[patient_result$method == "RG-min"] <- p_pat

  # 3. Firth penalized logistic regression
  firth_form <- reformulate(predictor_names, response = "y")
  firth_fit <- logistf::logistf(firth_form, data = data.frame(y = y, x))
  p_val <- predict_firth(firth_fit, xval, type = "response")
  p_pat <- predict_firth(firth_fit, fixed_x, type = "response")
  varsel_firth <- rep(1L, n.para)
  scores <- as.numeric(measures(yval, p_val, p_true_val))
  method_result[3, ] <- c(prev, auc, ndev, "Firth", scores, as.integer(varsel_firth), NA_real_)
  patient_result$p_estimated[patient_result$method == "Firth"] <- p_pat

  # 4. Harrell step-down approximation to Ridge (without CV)
  eta_ridge_min <- as.numeric(predict(ridge_nocv, newx = x_mat, s = lambda_ridge_min, type = "link"))
  sd_ridge_min <- prune_predictor_harrell(x, eta_ridge_min, r2_threshold = 0.99)
  p_val <- predict_harrell_stepdown(sd_ridge_min, xval)
  p_pat <- predict_harrell_stepdown(sd_ridge_min, fixed_x)
  scores <- as.numeric(measures(yval, p_val, p_true_val))
  method_result[4, ] <- c(prev, auc, ndev, "SD-RG-min", scores, as.integer(sd_ridge_min$kept), sd_ridge_min$r2)
  patient_result$p_estimated[patient_result$method == "SD-RG-min"] <- p_pat

  # 5. Harrell step-down approximation to Ridge CV min
  eta_ridge_cv <- as.numeric(predict(ridge_cv, newx = x_mat, s = lambda_ridge_cv, type = "link"))
  sd_ridge_cv <- prune_predictor_harrell(x, eta_ridge_cv, r2_threshold = 0.99)
  p_val <- predict_harrell_stepdown(sd_ridge_cv, xval)
  p_pat <- predict_harrell_stepdown(sd_ridge_cv, fixed_x)
  scores <- as.numeric(measures(yval, p_val, p_true_val))
  method_result[5, ] <- c(prev, auc, ndev, "SD-RG-opt", scores, as.integer(sd_ridge_cv$kept), sd_ridge_cv$r2)
  patient_result$p_estimated[patient_result$method == "SD-RG-opt"] <- p_pat

  # 6. Harrell step-down approximation to Firth
  eta_firth <- predict_firth(firth_fit, x, type = "link")
  sd_firth <- prune_predictor_harrell(x, eta_firth, r2_threshold = 0.99)
  p_val <- predict_harrell_stepdown(sd_firth, xval)
  p_pat <- predict_harrell_stepdown(sd_firth, fixed_x)
  scores <- as.numeric(measures(yval, p_val, p_true_val))
  method_result[6, ] <- c(prev, auc, ndev, "SD-Firth", scores, as.integer(sd_firth$kept), sd_firth$r2)
  patient_result$p_estimated[patient_result$method == "SD-Firth"] <- p_pat

  # 7. Adaptive LASSO with Firth initial weights
  beta_firth_init <- as.numeric(coef(firth_fit)[predictor_names])
  weights_firth <- 1 / (abs(beta_firth_init) + 1e-6)
  alasso_firth <- glmnet::cv.glmnet(
    x_mat, y,
    alpha = 1,
    family = "binomial",
    penalty.factor = weights_firth,
    type.measure = "deviance",
    nfolds = 10
  )
  p_val <- as.numeric(predict(alasso_firth, newx = xval_mat, s = "lambda.min", type = "response"))
  p_pat <- as.numeric(predict(alasso_firth, newx = fixed_mat, s = "lambda.min", type = "response"))
  varsel_alasso_firth <- as.integer(as.numeric(coef(alasso_firth, s = "lambda.min"))[-1] != 0)
  scores <- as.numeric(measures(yval, p_val, p_true_val))
  method_result[7, ] <- c(prev, auc, ndev, "ALS-Firth", scores, as.integer(varsel_alasso_firth), alasso_firth$lambda.min)
  patient_result$p_estimated[patient_result$method == "ALS-Firth"] <- p_pat

  # 8. Adaptive LASSO with Ridge (without CV) initial weights
  beta_ridge_init <- as.numeric(coef(ridge_nocv, s = lambda_ridge_min))[-1]
  weights_ridge_min <- 1 / (abs(beta_ridge_init) + 1e-6)
  alasso_ridge_min <- glmnet::cv.glmnet(
    x_mat, y,
    alpha = 1,
    family = "binomial",
    penalty.factor = weights_ridge_min,
    type.measure = "deviance",
    nfolds = 10
  )
  p_val <- as.numeric(predict(alasso_ridge_min, newx = xval_mat, s = "lambda.min", type = "response"))
  p_pat <- as.numeric(predict(alasso_ridge_min, newx = fixed_mat, s = "lambda.min", type = "response"))
  varsel_alasso_ridge <- as.integer(as.numeric(coef(alasso_ridge_min, s = "lambda.min"))[-1] != 0)
  scores <- as.numeric(measures(yval, p_val, p_true_val))
  method_result[8, ] <- c(prev, auc, ndev, "ALS-RG-min", scores, as.integer(varsel_alasso_ridge), alasso_ridge_min$lambda.min)
  patient_result$p_estimated[patient_result$method == "ALS-RG-min"] <- p_pat

  # Format output tables
  colnames(method_result) <- c(
    "prevalence", "anticipated c-stat", "ndev", "method",
    "calibration slope", "calibration in the large", "auc",
    "brier", "mape", paste0("varsel", seq_len(n.para)), "option"
  )
  method_result <- as.data.frame(method_result, stringsAsFactors = FALSE)
  numeric_cols <- setdiff(names(method_result), "method")
  method_result[numeric_cols] <- lapply(method_result[numeric_cols], as.numeric)
  method_result$simulation <- i

  rownames(patient_result) <- NULL
  patient_result$simulation <- as.integer(patient_result$simulation)
  patient_result$patient_id <- as.integer(patient_result$patient_id)
  patient_result$p_true <- as.numeric(patient_result$p_true)
  patient_result$p_estimated <- as.numeric(patient_result$p_estimated)

  list(performance = method_result, patient_predictions = patient_result)
}
