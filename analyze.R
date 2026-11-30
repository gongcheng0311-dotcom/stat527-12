args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "full"
stopifnot(mode %in% c("audit", "full"))
out <- file.path("results", mode)
reps <- if (mode == "full") 1:200 else c(1L, 200L)
methods <- c("target_only", "pooled", "trans_lasso", "transfusion")
criteria <- c("cv_mse", "bic", "ebic")
d <- read.csv(file.path(out, "replicate_metrics.csv"))
cases <- read.csv(file.path(out, "scenarios.csv"))
inclusion <- read.csv(file.path(out, "inclusion_frequency.csv"))
fields <- c("scenario", "group", "rho_target", "rho_source", "h", "structure", "design", "n_target")
key_fields <- c("criterion", "method", "scenario")
count_key <- function(x) with(x, paste(criterion, method, scenario, sep = "/"))
stopifnot(nrow(cases) == 24L, nrow(d) == 288L * length(reps), nrow(inclusion) == 144000L,
          setequal(d$repetition, reps), all(d$seed == 527001L + d$repetition),
          !anyDuplicated(d[c(key_fields, "repetition")]),
          !anyDuplicated(inclusion[c(key_fields, "variable")]),
          all(table(count_key(d)) == length(reps)), all(table(count_key(inclusion)) == 500L),
          all(d$risk >= 0 & is.finite(d$risk)), all(d$f1 >= 0 & d$f1 <= 1),
          all(inclusion$selected_frequency == inclusion$selected_count / length(reps)))
lookup <- cases[match(d$scenario, cases$scenario), fields]
stopifnot(all(vapply(fields, function(field) all(d[[field]] == lookup[[field]]), logical(1))),
          identical(tapply(inclusion$selected_count, count_key(inclusion), sum),
                    tapply(d$selected, count_key(d), sum)))

baseline <- subset(d, method == "target_only")
baseline_group <- with(baseline, interaction(criterion, rho_target, repetition, drop = TRUE))
for (field in c("risk", "f1", "test_mse", "test_excess")) {
  spread <- vapply(split(baseline[[field]], baseline_group), function(v) diff(range(v)), numeric(1))
  stopifnot(all(spread < 1e-11))
}
data_key <- function(x) with(x, paste(scenario, repetition, sep = "/"))
model_key <- function(x) paste(x$criterion, data_key(x), sep = "/")
reference <- baseline[match(model_key(d), model_key(baseline)), ]
cv_baseline <- subset(baseline, criterion == "cv_mse")
cv_reference <- cv_baseline[match(data_key(d), data_key(cv_baseline)), ]
stopifnot(!anyNA(reference$risk), !anyNA(cv_reference$risk))
d$prediction_gain <- reference$risk - d$risk
d$selection_gain <- d$f1 - reference$f1
d$disagreement <- d$prediction_gain > 0 & d$selection_gain < 0
d$both_improve <- d$prediction_gain > 0 & d$selection_gain > 0
d$prediction_gain_cv_baseline <- cv_reference$risk - d$risk
d$selection_gain_cv_baseline <- d$f1 - cv_reference$f1
d$disagreement_cv_baseline <- d$prediction_gain_cv_baseline > 0 & d$selection_gain_cv_baseline < 0
d$both_improve_cv_baseline <- d$prediction_gain_cv_baseline > 0 & d$selection_gain_cv_baseline > 0
d$null_model <- d$selected == 0
d$lambda_upper <- d$lambda_factor == ifelse(d$method %in% c("target_only", "pooled"), 8, 4)
d$lambda_lower <- d$lambda_factor == ifelse(d$method %in% c("target_only", "pooled"), 0.0625, 0.25)
d$correction_upper <- d$correction_factor == 8
d$correction_lower <- d$correction_factor == 0.125
d$size_at_least_target_n <- d$selected >= d$n_target
d <- d[order(match(d$criterion, criteria), d$scenario, d$repetition, match(d$method, methods)), ]
write.csv(d, file.path(out, "paired_metrics.csv"), row.names = FALSE)

group_summaries <- function(x, by, statistics) {
  groups <- split(x, interaction(x[by], drop = TRUE))
  do.call(rbind, unname(lapply(groups, function(g) {
    data.frame(g[1, by, drop = FALSE], statistics(g), row.names = NULL)
  })))
}

average_metrics <- function(x) {
  metrics <- c("risk", "test_mse", "test_excess", "f1", "precision", "recall", "fdp", "tp", "fp",
               "selected", "null_model", "lambda_factor", "lambda_upper", "lambda_lower",
               "correction_upper", "correction_lower", "size_at_least_target_n",
               "prediction_gain", "selection_gain", "disagreement", "both_improve",
               "disagreement_cv_baseline", "both_improve_cv_baseline")
  c(list(n = nrow(x), risk_improved = mean(x$prediction_gain > 0)),
    lapply(x[metrics], mean))
}

summary <- group_summaries(d, c("criterion", fields, "method"), average_metrics)
overall <- group_summaries(d, c("criterion", "method"), average_metrics)
overall <- overall[order(match(overall$criterion, criteria), match(overall$method, methods)), ]
write.csv(summary, file.path(out, "scenario_summary.csv"), row.names = FALSE)
write.csv(overall, file.path(out, "method_summary.csv"), row.names = FALSE)

interval <- function(x, metric) {
  half <- qt(0.975, length(x) - 1) * sd(x) / sqrt(length(x))
  setNames(as.list(mean(x) + c(0, -half, half)), paste0(metric, c(".mean", ".lower", ".upper")))
}

differences <- c("risk", "f1", "fp", "tp", "selected", "null_model", "disagreement", "both_improve",
                 "disagreement_cv_baseline", "both_improve_cv_baseline")
deltas_summary <- function(g) {
  intervals <- lapply(differences, function(metric) interval(g[[metric]], metric))
  c(n = nrow(g), unlist(intervals, recursive = FALSE))
}

make_pairs <- function(low, high, by) {
  z <- merge(low, high, by = by, suffixes = c(".low", ".high"))
  stopifnot(nrow(z) == nrow(low), nrow(z) == nrow(high))
  difference <- lapply(differences, function(metric) {
    as.numeric(z[[paste0(metric, ".high")]]) - as.numeric(z[[paste0(metric, ".low")]])
  })
  cbind(z[by], setNames(difference, differences))
}

contrasts <- list(c("cv_mse", "bic"), c("bic", "ebic"), c("cv_mse", "ebic"))
by_rep <- c(fields, "method", "repetition", "seed")
scenario_diffs <- overall_diffs <- vector("list", length(contrasts))
for (j in seq_along(contrasts)) {
  pair <- contrasts[[j]]
  paired <- make_pairs(d[d$criterion == pair[1], ], d[d$criterion == pair[2], ], by_rep)
  s <- group_summaries(paired, c(fields, "method"), deltas_summary)
  # Collapse the dependent conditions inside each repetition before computing a confidence interval.
  a <- aggregate(paired[differences], paired[c("method", "repetition")], mean)
  a <- group_summaries(a, "method", deltas_summary)
  scenario_diffs[[j]] <- cbind(criterion_low = pair[1], criterion_high = pair[2], s)
  overall_diffs[[j]] <- cbind(criterion_low = pair[1], criterion_high = pair[2], a)
}
write.csv(do.call(rbind, scenario_diffs), file.path(out, "paired_tuning_by_scenario.csv"), row.names = FALSE)
write.csv(do.call(rbind, overall_diffs), file.path(out, "paired_tuning_average.csv"), row.names = FALSE)

bc_keys <- c("criterion", "rho_target", "rho_source", "h", "method", "repetition", "seed")
bc <- make_pairs(subset(d, structure == "C"), subset(d, structure == "B"), bc_keys)
bc <- group_summaries(bc, setdiff(bc_keys, c("repetition", "seed")), deltas_summary)
write.csv(bc, file.path(out, "paired_B_vs_C.csv"), row.names = FALSE)

png(file.path(out, "cv_bic_ebic.png"), width = 1620, height = 1080, res = 155)
par(mfrow = c(2, 2), mar = c(5.2, 4.3, 2.2, 0.8), oma = c(0, 0, 4.3, 0))
panels <- c(risk = "Target excess risk (lower is better)", f1 = "Support F1 (higher is better)",
            fp = "False positives per fit", null_model = "Share of all-zero fits")
colors <- c("#167981", "#DAB651", "#AB5136")
for (field in names(panels)) {
  values <- sapply(methods, function(method_value) {
    z <- subset(overall, method == method_value)
    z[[field]][match(criteria, z$criterion)]
  })
  top <- if (field %in% c("f1", "null_model")) 1 else 1.1 * max(values)
  barplot(values, beside = TRUE, col = colors, border = NA, ylim = c(0, top), las = 1,
          cex.names = 0.85, names.arg = c("Target only", "Pooled", "Trans-Lasso", "TransFusion"),
          main = panels[[field]])
}
mtext("Tuning comparison on 24 matched conditions", outer = TRUE, line = 2.15, cex = 1.4)
mtext("Teal: target CV-MSE     Gold: target BIC-style     Rust: target EBIC-style",
      outer = TRUE, line = 0.7, cex = 0.92)
dev.off()

cat("Verified", nrow(d), "fit records and", nrow(inclusion), "inclusion records.\n")
cat("Seeds:", min(d$seed), "through", max(d$seed), "| unique:", length(unique(d$seed)), "\n")
print(overall[c("criterion", "method", "risk", "f1", "recall", "fp", "null_model",
                "risk_improved", "disagreement", "both_improve", "both_improve_cv_baseline")],
      row.names = FALSE, digits = 5)
