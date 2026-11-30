# The two information criteria score exactly the same full-training fits.
IC_GAMMA <- c(bic = 0, ebic = 0.5)
CRITERIA <- c("cv_mse", names(IC_GAMMA))

information_scores <- function(xt, yt, coefficients) {
  n <- length(yt)
  size <- colSums(abs(coefficients) > THRESHOLDS[1])
  rss <- loss_path(xt, yt, coefficients)
  bic <- n * log(pmax(rss / n, .Machine$double.xmin)) + size * log(n)
  model_space <- lchoose(ncol(xt), size)
  vapply(IC_GAMMA, function(gamma) bic + 2 * gamma * model_space, numeric(length(bic)))
}

target_information_scores <- function(xt, yt) {
  information_scores(xt, yt, fit_path(xt, yt, lambda_grid(xt)))
}

tune_information_criteria <- function(xt, yt, xs, ys, target_scores) {
  xp <- rbind(xt, xs)
  pooled_scores <- information_scores(xt, yt, fit_path(xp, c(yt, ys), lambda_grid(xp)))
  source <- fit_path(xs, ys, lambda_grid(xs)[FIRST_STAGE])
  fusion <- fusion_path(xt, yt, xs, ys, lambda_grid(xp)[FIRST_STAGE])
  correction_lambda <- lambda_grid(xt)[CORRECTION]
  score_two_step <- function(initial) {
    lapply(seq_len(ncol(initial)), function(j) {
      offset <- initial[, j]
      adjusted <- fit_path(xt, yt - drop(xt %*% offset), correction_lambda) + offset
      information_scores(xt, yt, adjusted)
    })
  }
  trans_scores <- score_two_step(source)
  fusion_scores <- score_two_step(fusion)
  pick_two_step <- function(scores, criterion) {
    matrix <- do.call(cbind, lapply(scores, function(path_scores) path_scores[, criterion]))
    index <- arrayInd(which.min(matrix), dim(matrix))[1, ]
    list(params = c(FIRST_STAGE[index[2]], CORRECTION[index[1]]), score = min(matrix))
  }
  results <- lapply(names(IC_GAMMA), function(criterion) {
    target <- target_scores[, criterion]
    pooled <- pooled_scores[, criterion]
    trans <- pick_two_step(trans_scores, criterion)
    fusion <- pick_two_step(fusion_scores, criterion)
    params <- rbind(c(which.min(target), NA_integer_),
                    c(which.min(pooled), NA_integer_), trans$params, fusion$params)
    rownames(params) <- METHODS
    colnames(params) <- c("initial", "correction")
    list(params = params, cv = rep(NA_real_, length(METHODS)),
         score = c(min(target), min(pooled), trans$score, fusion$score))
  })
  setNames(results, names(IC_GAMMA))
}

run_comparison_rep <- function(rep_id, grid) {
  set.seed(BASE_SEED + rep_id)
  # Preserve the original simulation's matrix sizes and draw order.
  n_sizes <- c(50L, 100L, 200L)
  base_xt <- normal_matrix(max(n_sizes))
  base_xs <- normal_matrix(N_SOURCE)
  base_test <- normal_matrix(N_TEST)
  target_noise <- rnorm(max(n_sizes))
  source_noise <- rnorm(N_SOURCE)
  test_noise <- rnorm(N_TEST)
  folds <- setNames(lapply(n_sizes, function(n) sample(rep(1:5, length.out = n))), n_sizes)
  beta <- true_coefficients("none", 0)$target
  source_rhos <- sort(unique(grid$rho_source))
  source_designs <- setNames(lapply(source_rhos, function(rho) correlate(base_xs, rho)), source_rhos)
  metrics <- selected <- list()
  for (rho in sort(unique(grid$rho_target))) {
    cases <- grid[grid$rho_target == rho, ]
    rows <- seq_len(unique(cases$n_target))
    stopifnot(length(rows) == 100L)
    xt <- correlate(base_xt[rows, , drop = FALSE], rho)
    yt <- drop(xt %*% beta) + target_noise[rows]
    fold <- folds[["100"]]
    x_test <- correlate(base_test, rho)
    y_mean <- drop(x_test %*% beta)
    y_test <- y_mean + test_noise
    target_cv <- tune_target(xt, yt, fold)
    target_scores <- target_information_scores(xt, yt)
    for (i in seq_len(nrow(cases))) {
      row <- cases[i, ]
      xs <- source_designs[[as.character(row$rho_source)]]
      ys <- drop(xs %*% true_coefficients(row$structure, row$h)$source) + source_noise
      tuning <- c(list(cv_mse = tune_models(xt, yt, xs, ys, fold, target_cv)),
                  tune_information_criteria(xt, yt, xs, ys, target_scores))
      for (criterion in CRITERIA) {
        choice <- tuning[[criterion]]
        fit <- evaluate_models(row, xt, yt, xs, ys, x_test, y_test, y_mean, beta, choice)
        key <- paste(criterion, row$scenario, sep = "/")
        metrics[[key]] <- cbind(row[rep(1L, length(METHODS)), ],
                                repetition = rep_id, seed = BASE_SEED + rep_id, fit$metrics,
                                criterion = criterion,
                                ic_score = if (criterion == "cv_mse") NA_real_ else choice$score)
        selected[[key]] <- fit$selected
      }
    }
  }
  list(metrics = do.call(rbind, metrics), inclusion = selected)
}

check_information_scores <- function() {
  xt <- matrix(c(1, -1, 0, 1, 1, 0), 3)
  yt <- c(1, 0, 1)
  coefficients <- cbind(c(0, 0), c(0.4, 0))
  scores <- information_scores(xt, yt, coefficients)
  expected_bic <- vapply(seq_len(ncol(coefficients)), function(i) {
    b <- coefficients[, i]
    length(yt) * log(mean((yt - drop(xt %*% b))^2)) + sum(b != 0) * log(length(yt))
  }, numeric(1))
  stopifnot(isTRUE(all.equal(scores[, "bic"], expected_bic)),
            isTRUE(all.equal(scores[, "ebic"] - scores[, "bic"], c(0, log(2)))))
  cat("Information criterion score checks passed.\n")
}
