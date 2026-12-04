library(rstanarm)
library(projpred)

orient_draws <- function(x, n_obs) {
  x <- as.matrix(x)
  if (ncol(x) == n_obs) return(x)
  if (nrow(x) == n_obs) return(t(x))
  stop("Unexpected draw dimensions: ", paste(dim(x), collapse = " x "))
}

make_gusto_split <- function(data, order_vec) {
  df <- as.data.frame(data)
  predictor_names <- names(df)[-1]
  for (v in predictor_names) {
    if (is.character(df[[v]]) || is.factor(df[[v]])) {
      df[[v]] <- factor(df[[v]])
    }
  }
  design <- model.matrix(reformulate(predictor_names), data = df)[, -1, drop = FALSE]
  xm <- design[order_vec, , drop = FALSE]
  xvm <- design[-order_vec, , drop = FALSE]
  all_vars <- colnames(xm)

  y_all <- as.numeric(if (is.factor(df[[1]])) as.character(df[[1]]) else df[[1]])
  y <- y_all[order_vec]
  yval <- y_all[-order_vec]

  list(
    ndev = length(order_vec),
    n_para = ncol(xm),
    all_vars = all_vars,
    data.dev = data.frame(y = y, xm, check.names = FALSE),
    xval = as.data.frame(xvm, check.names = FALSE),
    yval = yval
  )
}

run_single_prior_split <- function(
    i,
    data,
    order_vec,
    prior_type = c("nor", "hs", "la"),
    thresholds = seq(0.01, 0.50, by = 0.01),
    nterms_max = 30,
    prediction_draws = 400,
    projection_draws = 400,
    seed = 123L
) {
  prior_type <- match.arg(prior_type)
  sp_obj <- make_gusto_split(data, order_vec)

  ndev <- sp_obj$ndev
  n_para <- sp_obj$n_para
  all_vars <- sp_obj$all_vars
  data.dev <- sp_obj$data.dev
  xval <- sp_obj$xval
  yval <- sp_obj$yval

  prefix <- switch(
    prior_type,
    nor = "nor",
    hs  = "hs",
    la  = "la"
  )

  offset <- switch(
    prior_type,
    nor = 100000L,
    hs  = 200000L,
    la  = 300000L
  )

  base_seed <- as.integer(seed + i * 10000L + offset)
  ref_formula <- reformulate(all_vars, response = "y")

  ref_fit <- switch(
    prior_type,
    nor = stan_glm(
      formula = ref_formula,
      data = data.dev,
      family = binomial(link = "logit"),
      prior = normal(0, 1),
      prior_intercept = normal(0, 1),
      QR = TRUE,
      seed = base_seed + 2000L,
      adapt_delta = 0.99,
      iter = 4000,
      chains = 4,
      cores = 1,
      refresh = 0
    ),
    hs = stan_glm(
      formula = ref_formula,
      data = data.dev,
      family = binomial(link = "logit"),
      prior = hs(),
      prior_intercept = normal(0, 1),
      QR = TRUE,
      seed = base_seed + 2000L,
      adapt_delta = 0.99,
      iter = 4000,
      chains = 4,
      cores = 1,
      refresh = 0
    ),
    la = stan_glm(
      formula = ref_formula,
      data = data.dev,
      family = binomial(link = "logit"),
      prior = laplace(location = 0, scale = 1 / sqrt(2)),
      prior_intercept = normal(0, 1),
      QR = TRUE,
      seed = base_seed + 2000L,
      adapt_delta = 0.99,
      iter = 4000,
      chains = 4,
      cores = 1,
      refresh = 0
    )
  )

  ref_fit$call$formula <- ref_formula
  ref_fit$call$data <- data.dev
  ref_fit$call$seed <- base_seed + 2000L

  vs <- cv_varsel(
    object = ref_fit,
    method = "forward",
    cv_method = "kfold",
    K = 5,
    validate_search = TRUE,
    nterms_max = min(nterms_max, n_para),
    seed = base_seed + 3000L
  )

  get_selected <- function(vs_obj, k) {
    if (k <= 0L) {
      sel_vars <- character(0)
    } else {
      sel_vars <- ranking(vs_obj)$fulldata[seq_len(k)]
    }
    as.integer(all_vars %in% sel_vars)
  }

  size_suggested <- suggest_size(vs)
  perf <- performances(vs)$submodels
  size_best <- perf$size[which.max(replace(perf$elpd, is.na(perf$elpd), -Inf))]

  proj_suggest <- project(
    object = vs,
    nterms = size_suggested,
    ns = projection_draws,
    seed = base_seed + 40000L
  )
  proj_best <- project(
    object = vs,
    nterms = size_best,
    ns = projection_draws,
    seed = base_seed + 40001L
  )

  p_ref_val <- colMeans(plogis(orient_draws(
    posterior_linpred(ref_fit, newdata = xval, transform = FALSE, draws = prediction_draws),
    nrow(xval)
  )))
  p_1se_val <- colMeans(plogis(orient_draws(
    proj_linpred(proj_suggest, newdata = xval, integrated = FALSE, transform = FALSE)$pred,
    nrow(xval)
  )))
  p_best_val <- colMeans(plogis(orient_draws(
    proj_linpred(proj_best, newdata = xval, integrated = FALSE, transform = FALSE)$pred,
    nrow(xval)
  )))

  methods <- list(
    list(name = paste0(prefix, "-ref"),  p = p_ref_val,  varsel = rep(1L, n_para),              option = NA_real_),
    list(name = paste0(prefix, "-1se"),  p = p_1se_val,  varsel = get_selected(vs, size_suggested), option = as.numeric(size_suggested)),
    list(name = paste0(prefix, "-best"), p = p_best_val, varsel = get_selected(vs, size_best),      option = as.numeric(size_best))
  )

  rows <- lapply(methods, function(m_item) {
    m <- measures(yval, m_item$p)
    c(
      list(
        ndev = ndev,
        method = m_item$name,
        cal_slope = m[1],
        cal_in_large = m[2],
        auc = m[3],
        brier = m[4]
      ),
      as.list(setNames(as.numeric(m_item$varsel), paste0("varsel", seq_len(n_para)))),
      list(option = m_item$option, dataset_id = i)
    )
  })

  nb_list <- lapply(methods, function(m_item) {
    nb <- calc_net_benefit(yval, m_item$p, thresholds, m_item$name)
    nb$dataset_id <- i
    nb
  })

  method_result <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  net_benefit <- do.call(rbind, nb_list)
  rownames(method_result) <- NULL
  rownames(net_benefit) <- NULL

  list(method_result = method_result, net_benefit = net_benefit)
}
