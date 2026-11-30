# Data generation, estimation and evaluation for the STAT 527 simulation.
# All column numbers in this script and in the exported data are one-based.

P <- 500L
N_SOURCE <- 500L
N_TEST <- 5000L
ACTIVE <- 1:10
PROXIES <- 11:20
CHANGED <- list(A = 1:4, B = 11:14, C = 21:24, none = integer(0))
METHODS <- c("target_only", "pooled", "trans_lasso", "transfusion")
FACTORS <- c(8, 4, 2, 1.4, 1, 0.7, 0.5, 0.35, 0.25, 0.18, 0.125, 0.088, 0.0625)
FIRST_STAGE <- which(FACTORS >= 0.25 & FACTORS <= 4)
CORRECTION <- which(FACTORS >= 0.125)
THRESHOLDS <- c(1e-8, 0.01, 0.025, 0.05)
BASE_SEED <- 527001L

make_grid <- function() {
  main <- expand.grid(rho_target = c(0.5, 0.9), h = c(0.4, 0.8, 1.6),
                       structure = c("A", "B", "C"), design = c("same", "identity"),
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  main$group <- "main"
  main$n_target <- 100L
  no_correlation <- subset(main, rho_target == 0.5 & design == "same")
  no_correlation$rho_target <- 0
  no_correlation$group <- "no_correlation"
  no_shift <- unique(main[c("rho_target", "design", "group", "n_target")])
  no_shift <- rbind(no_shift, transform(no_shift[1, ], rho_target = 0, design = "same"))
  no_shift$h <- 0
  no_shift$structure <- "none"
  no_shift$group <- "zero_mismatch"
  size_core <- subset(main, rho_target == 0.9 & h == 0.8 & structure %in% c("B", "C"))
  size <- rbind(transform(size_core, n_target = 50L), transform(size_core, n_target = 200L))
  size$group <- "sample_size"
  grid <- rbind(main, no_correlation, no_shift[names(main)], size)
  grid$rho_source <- ifelse(grid$design == "same", grid$rho_target, 0)
  grid$scenario <- seq_len(nrow(grid))
  grid
}

normal_matrix <- function(n) matrix(rnorm(n * P), nrow = n, ncol = P)

correlate <- function(x, rho) {
  x[, PROXIES] <- rho * x[, ACTIVE] + sqrt(1 - rho^2) * x[, PROXIES]
  x
}

true_coefficients <- function(structure, h) {
  target <- numeric(P)
  target[ACTIVE] <- 0.5
  source <- target
  if (h > 0) source[CHANGED[[structure]]] <- source[CHANGED[[structure]]] +
    c(1, 1, -1, -1) * h / 4
  list(target = target, source = source)
}

quadratic <- function(beta, rho) {
  sum(beta^2) + 2 * rho * sum(beta[ACTIVE] * beta[PROXIES])
}

check_design <- function(grid) {
  set.seed(BASE_SEED - 1L)
  independent <- normal_matrix(5000L)
  correlations <- vapply(c(0, 0.5, 0.9), function(rho) {
    x <- correlate(independent, rho)
    stopifnot(abs(cor(x[, 1], x[, 11]) - rho) < 0.05,
              abs(cor(x[, 1], x[, 21])) < 0.05)
    cor(x[, 1], x[, 11])
  }, numeric(1))
  for (i in seq_len(nrow(grid))) {
    row <- grid[i, ]
    truth <- true_coefficients(row$structure, row$h)
    delta <- truth$source - truth$target
    stopifnot(sum(abs(delta) > 1e-12) == if (row$h > 0) 4L else 0L,
              abs(sum(delta)) < 1e-12,
              abs(sum(abs(delta)) - row$h) < 1e-12,
              abs(sqrt(sum(delta^2)) - row$h / 2) < 1e-12,
              abs(quadratic(delta, row$rho_target) - row$h^2 / 4) < 1e-12,
              abs(quadratic(truth$source, row$rho_source) - (2.5 + row$h^2 / 4)) < 1e-12,
              sum(truth$source != 0) == if (row$structure %in% c("B", "C")) 14L else 10L)
  }
  cat("Design checks passed for", nrow(grid), "scenarios.\n")
  cat("Realized target pair correlations for rho=0,0.5,0.9:",
      paste(round(correlations, 4), collapse = ", "), "\n")
}

lambda_grid <- function(x) FACTORS * sqrt(log(P) / nrow(x))

fit_path <- function(x, y, lambda, weights = rep(1, ncol(x))) {
  # glmnet normalizes penalty.factor to mean one. Compensate in lambda so
  # the requested objective uses exactly lambda * sum(weights * abs(beta)).
  effective <- lambda * mean(weights)
  # Pad one-lambda refits with a larger predecessor for a warm start.
  requested <- if (length(effective) == 1L) c(2 * effective, effective) else effective
  fit <- glmnet::glmnet(x, as.numeric(y), lambda = requested, penalty.factor = weights,
                        alpha = 1, intercept = FALSE, standardize = FALSE,
                        control = list(thresh = 1e-9, maxit = 100000L))
  if (!isTRUE(all.equal(as.numeric(fit$lambda), requested, tolerance = 1e-9))) {
    stop("glmnet returned an incomplete path or the solver failed")
  }
  as.matrix(fit$beta[, match(effective, requested), drop = FALSE])
}

fusion_path <- function(xt, yt, xs, ys, lambda) {
  # In paper Eq. 2 write source coefficients as target + difference.
  # The linear change of variables makes this a weighted Lasso.
  p <- ncol(xt)
  source_fraction <- nrow(xs) / (nrow(xs) + nrow(xt))
  design <- rbind(cbind(xt, matrix(0, nrow(xt), p)), cbind(xs, xs))
  penalty <- c(rep(1, p), rep(8 * sqrt(source_fraction), p))
  fit <- fit_path(design, c(yt, ys), lambda, penalty)
  fit[seq_len(p), , drop = FALSE] +
    source_fraction * fit[p + seq_len(p), , drop = FALSE]
}

check_solver <- function() {
  set.seed(BASE_SEED - 2L)
  xt <- matrix(rnorm(50 * 12), 50)
  xs <- matrix(rnorm(100 * 12), 100)
  yt <- drop(xt[, 1:2] %*% c(1, -1)) + rnorm(50)
  ys <- drop(xs[, 1:2] %*% c(1, -0.2)) + rnorm(100)
  d <- rbind(cbind(xt, matrix(0, nrow(xt), ncol(xt))), cbind(xs, xs))
  y <- c(yt, ys)
  weights <- c(rep(1, 12), rep(2, 12))
  lambda <- 0.09
  solution <- drop(fit_path(d, y, lambda, weights))
  gradient <- drop(crossprod(d, y - d %*% solution)) / nrow(d)
  selected <- abs(solution) > 1e-8
  stopifnot(any(selected), any(!selected),
            max(abs(gradient[selected] - lambda * weights[selected] *
                    sign(solution[selected]))) < 1e-4,
            all(abs(gradient[!selected]) <= lambda * weights[!selected] + 1e-4))
  cat("Weighted Lasso first-order optimality check passed.\n")
}

loss_path <- function(x, y, coef) colSums((x %*% coef - y)^2)

tune_models <- function(xt, yt, xs, ys, fold, target_fit) {
  # The source-only first stage can be shared across target folds. Its
  # candidate lambda is still selected on target CV error, jointly with
  # the second lambda. No target validation row enters a training fit.
  m <- length(FACTORS)
  source_path <- fit_path(xs, ys, lambda_grid(xs)[FIRST_STAGE])
  pooled_error <- numeric(m)
  trans_error <- fusion_error <- matrix(0, length(CORRECTION), length(FIRST_STAGE))
  for (k in 1:5) {
    train <- fold != k
    xa <- xt[train, , drop = FALSE]
    xv <- xt[!train, , drop = FALSE]
    ya <- yt[train]
    yv <- yt[!train]
    xp <- rbind(xa, xs)
    pooled_error <- pooled_error + loss_path(xv, yv, fit_path(xp, c(ya, ys), lambda_grid(xp)))
    fusion_initial <- fusion_path(xa, ya, xs, ys, lambda_grid(xp)[FIRST_STAGE])
    initial_paths <- list(source_path, fusion_initial)
    errors <- lapply(initial_paths, function(initial) {
      vapply(seq_along(FIRST_STAGE), function(j) {
        offset <- initial[, j]
        correction <- fit_path(xa, ya - drop(xa %*% offset), lambda_grid(xa)[CORRECTION])
        loss_path(xv, yv, correction + offset)
      }, numeric(length(CORRECTION)))
    })
    # Rows index the correction factor. Columns index the first-stage factor.
    trans_error <- trans_error + errors[[1]]
    fusion_error <- fusion_error + errors[[2]]
  }
  trans_pick <- arrayInd(which.min(trans_error), dim(trans_error))[1, ]
  fusion_pick <- arrayInd(which.min(fusion_error), dim(fusion_error))[1, ]
  params <- rbind(c(target_fit$index, NA_integer_),
                  c(which.min(pooled_error), NA_integer_),
                  c(FIRST_STAGE[trans_pick[2]], CORRECTION[trans_pick[1]]),
                  c(FIRST_STAGE[fusion_pick[2]], CORRECTION[fusion_pick[1]]))
  rownames(params) <- METHODS
  colnames(params) <- c("initial", "correction")
  list(params = params, cv = c(target_fit$cv, min(pooled_error) / length(yt),
                               min(trans_error) / length(yt), min(fusion_error) / length(yt)))
}

tune_target <- function(xt, yt, fold) {
  error <- numeric(length(FACTORS))
  for (k in 1:5) {
    train <- fold != k
    xa <- xt[train, , drop = FALSE]
    xv <- xt[!train, , drop = FALSE]
    error <- error + loss_path(xv, yt[!train], fit_path(xa, yt[train], lambda_grid(xa)))
  }
  list(index = which.min(error), cv = min(error) / length(yt))
}

refit_models <- function(xt, yt, xs, ys, params) {
  xp <- rbind(xt, xs)
  delta_lambda <- lambda_grid(xt)
  source_initial <- drop(fit_path(xs, ys, lambda_grid(xs)[params["trans_lasso", "initial"]]))
  fusion_initial <- drop(fusion_path(xt, yt, xs, ys,
                                    lambda_grid(xp)[params["transfusion", "initial"]]))
  adjust <- function(initial, method) {
    residual <- yt - drop(xt %*% initial)
    initial + drop(fit_path(xt, residual, delta_lambda[params[method, "correction"]]))
  }
  list(
    final = cbind(
      target_only = drop(fit_path(xt, yt, delta_lambda[params["target_only", "initial"]])),
      pooled = drop(fit_path(xp, c(yt, ys), lambda_grid(xp)[params["pooled", "initial"]])),
      trans_lasso = adjust(source_initial, "trans_lasso"),
      transfusion = adjust(fusion_initial, "transfusion")),
    initial = list(trans_lasso = source_initial, transfusion = fusion_initial))
}

selection <- function(b, threshold) {
  selected <- abs(b) > threshold
  tp <- sum(selected[ACTIVE])
  fp <- sum(selected) - tp
  c(f1 = 2 * tp / (length(ACTIVE) + tp + fp),
    precision = tp / max(tp + fp, 1), recall = tp / length(ACTIVE),
    fdp = fp / max(tp + fp, 1), tp = tp, fp = fp, size = sum(selected))
}

fit_scenario <- function(row, xt, yt, xs, ys, fold, x_test, y_test, y_mean, beta, target_fit) {
  tuning <- tune_models(xt, yt, xs, ys, fold, target_fit)
  evaluate_models(row, xt, yt, xs, ys, x_test, y_test, y_mean, beta, tuning)
}

evaluate_models <- function(row, xt, yt, xs, ys, x_test, y_test, y_mean, beta, tuning) {
  fit <- refit_models(xt, yt, xs, ys, tuning$params)
  keep <- setdiff(seq_len(P), PROXIES)
  # Refit without the ten proxy columns using the same chosen grid factors.
  # Keeping the tuning setting fixed isolates the removal of the features.
  removed <- refit_models(xt[, keep], yt, xs[, keep], ys, tuning$params)$final
  removed_full <- matrix(0, P, length(METHODS))
  removed_full[keep, ] <- removed
  pred <- x_test %*% fit$final
  result <- lapply(seq_along(METHODS), function(j) {
    method <- METHODS[j]
    b <- fit$final[, j]
    risk <- quadratic(b - beta, row$rho_target)
    zero_proxy <- b
    zero_proxy[PROXIES] <- 0
    f <- selection(b, THRESHOLDS[1])
    initial <- fit$initial[[method]]
    data.frame(method = method, risk = risk, test_mse = mean((pred[, j] - y_test)^2),
               test_excess = mean((pred[, j] - y_mean)^2),
               f1 = f[["f1"]], precision = f[["precision"]], recall = f[["recall"]],
               fdp = f[["fdp"]], selected = f[["size"]], tp = f[["tp"]], fp = f[["fp"]],
               f1_001 = selection(b, 0.01)[["f1"]], f1_0025 = selection(b, 0.025)[["f1"]],
               f1_005 = selection(b, 0.05)[["f1"]],
               cv_mse = tuning$cv[j], lambda_factor = FACTORS[tuning$params[j, 1]],
               correction_factor = FACTORS[tuning$params[j, 2]],
               initial_risk = if (is.null(initial)) NA_real_ else quadratic(initial - beta, row$rho_target),
               initial_f1 = if (is.null(initial)) NA_real_ else selection(initial, THRESHOLDS[1])[["f1"]],
               proxy_selected = sum(abs(b[PROXIES]) > THRESHOLDS[1]),
               flagged_proxies = sum(abs(b[PROXIES[1:4]]) > THRESHOLDS[1]),
               flagged_signals = sum(abs(b[ACTIVE[1:4]]) > THRESHOLDS[1]),
               proxy_zero_risk_change = quadratic(zero_proxy - beta, row$rho_target) - risk,
               proxy_refit_risk_change = quadratic(removed_full[, j] - beta, row$rho_target) - risk,
               proxy_refit_f1_change = selection(removed_full[, j], THRESHOLDS[1])[["f1"]] - f[["f1"]])
  })
  list(metrics = do.call(rbind, result), selected = abs(fit$final) > THRESHOLDS[1])
}

run_rep <- function(rep_id, grid, seed_base = BASE_SEED) {
  set.seed(seed_base + rep_id)
  n_max <- max(grid$n_target)
  base_xt <- normal_matrix(n_max)
  base_xs <- normal_matrix(N_SOURCE)
  base_test <- normal_matrix(N_TEST)
  target_noise <- rnorm(n_max)
  source_noise <- rnorm(N_SOURCE)
  test_noise <- rnorm(N_TEST)
  splits <- setNames(lapply(sort(unique(grid$n_target)), function(n) {
    sample(rep(1:5, length.out = n))
  }), sort(unique(grid$n_target)))
  beta <- true_coefficients("none", 0)$target
  source_designs <- setNames(lapply(sort(unique(grid$rho_source)), function(rho) {
    correlate(base_xs, rho)
  }), sort(unique(grid$rho_source)))
  all_metrics <- inclusion <- vector("list", nrow(grid))
  current_rho <- NA_real_
  current_n <- NA_integer_
  for (i in order(grid$rho_target, grid$n_target)) {
    row <- grid[i, ]
    if (!identical(row$rho_target, current_rho)) {
      x_test <- correlate(base_test, row$rho_target)
      y_mean <- drop(x_test %*% beta)
      y_test <- y_mean + test_noise
      current_rho <- row$rho_target
      current_n <- NA_integer_
    }
    if (!identical(row$n_target, current_n)) {
      n <- row$n_target
      xt <- correlate(base_xt[seq_len(n), , drop = FALSE], row$rho_target)
      yt <- drop(xt %*% beta) + target_noise[seq_len(n)]
      fold <- splits[[as.character(n)]]
      target_fit <- tune_target(xt, yt, fold)
      current_n <- n
    }
    xs <- source_designs[[as.character(row$rho_source)]]
    ys <- drop(xs %*% true_coefficients(row$structure, row$h)$source) + source_noise
    fit <- fit_scenario(row, xt, yt, xs, ys, fold, x_test, y_test, y_mean, beta, target_fit)
    all_metrics[[i]] <- cbind(row[rep(1L, length(METHODS)), ],
                               repetition = rep_id, seed = seed_base + rep_id, fit$metrics)
    inclusion[[i]] <- fit$selected
  }
  list(metrics = do.call(rbind, all_metrics), inclusion = inclusion)
}
