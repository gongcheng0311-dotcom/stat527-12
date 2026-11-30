# Recreate the inputs of one archived repetition and condition on demand.
# Example: Rscript --vanilla export_inputs.R 1 10
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3 || any(!grepl("^[0-9]+$", args[1:2]))) {
  stop("Usage: Rscript --vanilla export_inputs.R <repetition> <scenario> [output.rds]")
}
repetition <- as.integer(args[1])
scenario <- as.integer(args[2])
source("simulation.R")
grid <- read.csv(file.path("results", "full", "scenarios.csv"))
row <- grid[grid$scenario == scenario, , drop = FALSE]
stopifnot(repetition %in% 1:200, nrow(row) == 1L)

seed <- BASE_SEED + repetition
set.seed(seed)
# Match the original run's draws before subsetting to the requested condition.
n_sizes <- c(50L, 100L, 200L)
n_max <- max(n_sizes)
base_xt <- normal_matrix(n_max)
base_xs <- normal_matrix(N_SOURCE)
base_test <- normal_matrix(N_TEST)
target_noise <- rnorm(n_max)
source_noise <- rnorm(N_SOURCE)
test_noise <- rnorm(N_TEST)
folds <- setNames(lapply(n_sizes, function(n) sample(rep(1:5, length.out = n))), n_sizes)
truth <- true_coefficients(row$structure, row$h)
rows <- seq_len(row$n_target)
x_target <- correlate(base_xt[rows, , drop = FALSE], row$rho_target)
x_source <- correlate(base_xs, row$rho_source)
x_test <- correlate(base_test, row$rho_target)
y_test_mean <- drop(x_test %*% truth$target)

data <- list(
  repetition = repetition,
  seed = seed,
  condition = row,
  X_target = x_target,
  y_target = drop(x_target %*% truth$target) + target_noise[rows],
  X_source = x_source,
  y_source = drop(x_source %*% truth$source) + source_noise,
  X_test = x_test,
  y_test = y_test_mean + test_noise,
  y_test_mean = y_test_mean,
  target_fold = folds[[as.character(row$n_target)]],
  beta_target = truth$target,
  beta_source = truth$source
)
path <- if (length(args) == 3L) args[3] else file.path(
  "results", "generated", sprintf("repetition-%03d_scenario-%03d.rds", repetition, scenario)
)
dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
if (file.exists(path)) stop("Output already exists: ", path)
saveRDS(data, path)
cat("Saved inputs for repetition", repetition, "| seed", seed, "| scenario", scenario, "\n")
cat(normalizePath(path), "\n")
