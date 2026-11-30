# Compare the new CV and EBIC fits with the corresponding previous-run rows.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "full"
stopifnot(mode %in% c("audit", "full"))
current <- read.csv(file.path("results", mode, "replicate_metrics.csv"))
reference <- read.csv(file.path("reference", "cv_ebic_metrics.csv"))
current <- subset(current, criterion %in% c("cv_mse", "ebic"))
reference <- subset(reference, repetition %in% current$repetition)
key <- function(x) with(x, paste(criterion, scenario, method, repetition, sep = "/"))
stopifnot(nrow(current) == nrow(reference), !anyDuplicated(key(current)),
          !anyDuplicated(key(reference)), setequal(key(current), key(reference)))
reference <- reference[match(key(current), key(reference)), ]
reference$ic_score <- reference$ebic_score
for (field in names(current)) {
  comparison <- all.equal(current[[field]], reference[[field]], tolerance = 1e-10)
  if (!isTRUE(comparison)) stop(field, ": ", paste(comparison, collapse = "; "))
}
cat("Matched previous CV and EBIC rows:", nrow(current),
    "| reps:", length(unique(current$repetition)), "\n")
cat("All result fields matched at tolerance 1e-10.\n")
cat("Max absolute target risk difference:", max(abs(current$risk - reference$risk)), "\n")
cat("Max absolute support F1 difference:", max(abs(current$f1 - reference$f1)), "\n")
