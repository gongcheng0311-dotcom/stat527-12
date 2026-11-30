# Invoke from this directory. The audit and formal runs use the same seeds.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "full"
workers <- if (length(args) >= 2L) as.integer(args[2]) else 6L
stopifnot(mode %in% c("audit", "full"), !is.na(workers), workers >= 1L)
.libPaths(c("r-library", .libPaths()))
source("simulation.R")
source("comparison.R")
dir.create("logs", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
out <- file.path("results", mode)
dir.create(out, showWarnings = FALSE)
cat("Started", format(Sys.time()), "mode =", mode, "workers =", workers, "\n")
cat(R.version.string, "| glmnet", as.character(packageVersion("glmnet")),
    "| information-criterion gamma:", IC_GAMMA, "\n")
writeLines(capture.output(sessionInfo()), file.path("logs", paste0(mode, "-session.txt")))

reference <- read.csv(file.path("reference", "scenarios.csv"))
grid <- subset(reference, fit_ebic, select = -c(fit_cv, fit_ebic))
stopifnot(nrow(grid) == 24L, all(grid$group == "main"), all(grid$n_target == 100L),
          length(unique(grid$scenario)) == 24L)
check_design(grid)
check_solver()
check_information_scores()
write.csv(grid, file.path(out, "scenarios.csv"), row.names = FALSE)
invisible(file.copy(file.path("reference", "lambda_grid.csv"), file.path(out, "lambda_grid.csv"),
                    overwrite = TRUE))
reps <- if (mode == "full") 1:200 else c(1L, 200L)
batch_size <- if (mode == "full") 10L else length(reps)

run_batches <- function() {
  cluster <- parallel::makePSOCKcluster(min(workers, length(reps)),
    outfile = file.path("logs", paste0(mode, "-workers.log")))
  on.exit(parallel::stopCluster(cluster))
  parallel::clusterEvalQ(cluster, {
    .libPaths(c("r-library", .libPaths()))
    source("simulation.R")
    source("comparison.R")
    NULL
  })
  parallel::clusterExport(cluster, "grid")
  batches <- split(reps, ceiling(seq_along(reps) / batch_size))
  paths <- file.path(out, sprintf("batch-%03d.rds", seq_along(batches)))
  for (i in seq_along(paths)) {
    ids <- batches[[i]]
    path <- paths[i]
    if (file.exists(path)) {
      batch <- readRDS(path)
      stopifnot(identical(batch$ids, ids), identical(batch$grid, grid),
                identical(batch$gamma, IC_GAMMA), identical(batch$seed_base, BASE_SEED),
                identical(batch$factors, FACTORS))
      cat("Reusing checkpoint", i, "through repetition", max(ids), "\n")
      next
    }
    started <- proc.time()[["elapsed"]]
    fits <- parallel::parLapplyLB(cluster, ids, function(id) run_comparison_rep(id, grid))
    metrics <- do.call(rbind, lapply(fits, "[[", "metrics"))
    selected <- lapply(names(fits[[1]]$inclusion), function(key) {
      Reduce("+", lapply(fits, function(one) one$inclusion[[key]]))
    })
    names(selected) <- names(fits[[1]]$inclusion)
    tmp <- paste0(path, ".tmp")
    saveRDS(list(ids = ids, grid = grid, gamma = IC_GAMMA, seed_base = BASE_SEED, factors = FACTORS,
                 metrics = metrics, inclusion = selected), tmp)
    stopifnot(file.rename(tmp, path))
    cat(sprintf("[%s] Completed batch %d/%d | %d repetitions | %.1fs\n",
                format(Sys.time(), "%H:%M:%S"), i, length(paths),
                sum(lengths(batches[seq_len(i)])), proc.time()[["elapsed"]] - started))
    flush.console()
  }
  paths
}

parts <- lapply(run_batches(), readRDS)
metrics <- do.call(rbind, lapply(parts, "[[", "metrics"))
stopifnot(nrow(metrics) == nrow(grid) * length(reps) * length(METHODS) * length(CRITERIA),
          !anyDuplicated(metrics[c("criterion", "scenario", "method", "repetition")]),
          all(metrics$seed == BASE_SEED + metrics$repetition),
          all(is.finite(metrics$risk)), all(metrics$f1 >= 0 & metrics$f1 <= 1),
          identical(is.finite(metrics$ic_score), metrics$criterion != "cv_mse"))
write.csv(metrics, file.path(out, "replicate_metrics.csv"), row.names = FALSE)

make_inclusion <- function(key) {
  fields <- strsplit(key, "/", fixed = TRUE)[[1]]
  row <- grid[match(as.integer(fields[2]), grid$scenario), ]
  counts <- Reduce("+", lapply(parts, function(batch) batch$inclusion[[key]]))
  d <- expand.grid(variable = seq_len(P), method = METHODS, stringsAsFactors = FALSE)
  d$scenario <- row$scenario
  d$criterion <- fields[1]
  d$selected_count <- as.vector(counts)
  d$selected_frequency <- d$selected_count / length(reps)
  d$role <- ifelse(d$variable %in% ACTIVE, "target_signal",
                   ifelse(d$variable %in% PROXIES, "proxy", "independent"))
  d$source_mismatch <- d$variable %in% CHANGED[[row$structure]]
  d
}
inclusion <- do.call(rbind, lapply(names(parts[[1]]$inclusion), make_inclusion))
stopifnot(nrow(inclusion) == length(METHODS) * P * nrow(grid) * length(CRITERIA),
          all(inclusion$selected_count >= 0 & inclusion$selected_count <= length(reps)))
write.csv(inclusion, file.path(out, "inclusion_frequency.csv"), row.names = FALSE)
cat("Finished", format(Sys.time()), "with", nrow(metrics), "fit records.\n")
