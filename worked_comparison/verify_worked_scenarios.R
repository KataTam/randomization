# Independent checks of saved scenarios, including direct null/alternative lm fits.
args <- commandArgs(trailingOnly = TRUE)
prefix <- if (length(args)) args[1] else "worked_comparison"
base <- readRDS(paste0(prefix, "_replicates.rds"))
run <- readRDS(paste0(prefix, "_scenarios_replicates.rds"))
M <- run$M
n <- nrow(base$data)
stopifnot(M == base$M, n == 100L, run$baseline_seed == base$seed,
          identical(run$baseline_data, base$data), run$selection_shift == 0.5,
          run$treatment_effect == 0.5,
          identical(run$alternative_data[c("id", "age", "gender", "stage_disease")],
                    base$data[c("id", "age", "gender", "stage_disease")]),
          identical(as.integer(table(run$alternative_data$center)), c(rep(13L, 4), rep(12L, 4))),
          isTRUE(all.equal(run$trend, seq(-1, 1, length.out = n))))
set.seed(run$seeds[["center_configuration"]])
stopifnot(identical(run$alternative_data$center,
                    sample(rep(seq_len(8), c(rep(13L, 4), rep(12L, 4))))))
summaries <- read.csv(paste0(prefix, "_scenarios_inference.csv"))
for (key in names(run$inference)) {
  x <- run$inference[[key]]
  expected <- summaries[summaries$group == key, ]
  v <- var(x[, "error"])
  fourth <- mean((x[, "error"] - mean(x[, "error"]))^4)
  stopifnot(nrow(x) == M, all(is.finite(x)), all(x[, "coverage"] == 1 - x[, "type1"]),
            isTRUE(all.equal(expected$estimate, unname(c(colMeans(x), sqrt(v))))),
            isTRUE(all.equal(expected$mcse, unname(c(apply(x, 2, sd) / sqrt(M),
              sqrt(max(0, fourth - v^2) / (4 * M * v)))))))
}
allocation <- read.csv(paste0(prefix, "_scenarios_allocation.csv"))
centers <- split(seq_len(n), run$alternative_data$center)
for (name in names(run$alternative_assignments)) {
  a <- run$alternative_assignments[[name]] == "A"
  x <- run$allocation[[name]]
  expected <- allocation[allocation$group == name, ]
  center_abs <- vapply(centers, function(index)
    abs(2 * rowSums(a[, index, drop = FALSE]) - length(index)), numeric(M))
  prediction <- matrix(0, M, n)
  for (index in centers) {
    for (j in seq_along(index)[-1]) {
      prediction[, index[j]] <- -sign(rowSums(2 * a[, index[seq_len(j - 1)], drop = FALSE] - 1))
    }
  }
  correct <- rowMeans(ifelse(prediction == 0, 0.5, prediction == 2 * a - 1))
  stopifnot(identical(dim(a), c(M, n)), !anyNA(a),
            all(x[, "final_abs"] == abs(2 * rowSums(a) - n)),
            isTRUE(all.equal(unname(x[, "mean_center_abs"]), unname(rowMeans(center_abs)))),
            isTRUE(all.equal(unname(x[, "convergence_guess"]), correct)),
            isTRUE(all.equal(expected$estimate, unname(colMeans(x)))),
            isTRUE(all.equal(expected$mcse, unname(apply(x, 2, sd) / sqrt(M)))))
}
stopifnot(identical(run$alternative_assignments$Complete, base$assignments$Complete),
          identical(run$alternative_assignments$Pooled_urn, base$assignments$Pooled_urn),
          all(rowSums(run$alternative_assignments$Minimization[, 1:4] == "A") == 2))
paired <- read.csv(paste0(prefix, "_scenarios_paired.csv"))
for (i in seq_len(nrow(paired))) {
  key <- paired$group[i]
  parts <- strsplit(key, ":", fixed = TRUE)[[1]]
  ref <- paste(c("Complete", parts[-1]), collapse = ":")
  delta <- run$inference[[key]][, "alternative_rejection"] - run$inference[[ref]][, "alternative_rejection"]
  stopifnot(isTRUE(all.equal(paired$estimate[i], mean(delta))),
            isTRUE(all.equal(paired$mcse[i], sd(delta) / sqrt(M))))
}

env <- list2env(list(dat = base$data, Z = base$Z, n = n,
                    center_rows = split(seq_len(n), base$data$center)))
for (expr in parse("worked_design_comparison.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name("function"))) eval(expr, env)
}
reps <- unique(as.integer(c(1, 3, ceiling(M / 2), M)))
oracle <- Minirand::Minirand
oracle_env <- new.env(parent = environment(oracle))
oracle_env$sample <- function(x, size, replace, prob) sum(prob[x == 1])
environment(oracle) <- oracle_env
for (m in reps) {
  for (name in names(base$assignments)) {
    a <- base$assignments[[name]][m, ] == "A"
    q <- run$baseline_probabilities[[name]][m, ]
    prediction <- run$baseline_convergence_predictions[[name]][m, ]
    stopifnot(isTRUE(all.equal(q, env$probabilities(a, name))), all(ifelse(a, q, 1 - q) > 0))
    stopifnot(isTRUE(all.equal(prediction, env$convergence_direction(a, env$center_rows))))
    for (i in c(2L, 4L, 5L, 50L, 100L)) {
      changed <- a
      changed[i:n] <- !changed[i:n]
      # Neither the prediction nor the selected prognostic shift uses this assignment or its future.
      stopifnot(identical(q[seq_len(i)], env$probabilities(changed, name)[seq_len(i)]))
      stopifnot(identical(prediction[seq_len(i)],
                         env$convergence_direction(changed, env$center_rows)[seq_len(i)]))
    }
  }
  a <- run$alternative_assignments$Minimization[m, ] == "A"
  q <- env$mini_prob(a, run$alternative_Z)
  for (i in 5:n) {
    actual <- oracle(covmat = run$alternative_Z, j = i, covwt = rep(1 / 3, 3),
      ratio = c(1, 1), ntrt = 2, trtseq = c(1, 2), method = "Range", result = ifelse(a, 1, 2), p = 0.64)
    stopifnot(isTRUE(all.equal(q[i], actual)))
  }
}
centers_base <- split(seq_len(n), base$data$center)
for (name in names(base$assignments)) {
  a <- base$assignments[[name]] == "A"
  expected <- matrix(0, M, n)
  for (index in centers_base) {
    for (j in seq_along(index)[-1]) {
      expected[, index[j]] <- -sign(rowSums(2 * a[, index[seq_len(j - 1)], drop = FALSE] - 1))
    }
  }
  stopifnot(isTRUE(all.equal(unname(run$baseline_convergence_predictions[[name]]), expected)))
}
stopifnot(all(run$baseline_probabilities$Complete == 0.5))
stopifnot(any(run$baseline_convergence_predictions$Complete != 0))
# Independent assignments stay unpredictable despite history-dependent recruitment.
a <- base$assignments$Complete == "A"
shift <- run$selection_shift * run$baseline_convergence_predictions$Complete
known_probability_contrast <- rowMeans(2 * (2 * a - 1) * shift)
stopifnot(abs(mean(known_probability_contrast)) <
            4 * sd(known_probability_contrast) / sqrt(M))
set.seed(base$seed + 1L)
errors <- matrix(rnorm(n * M), nrow = n)
for (key in names(run$inference)) {
  parts <- strsplit(key, ":", fixed = TRUE)[[1]]
  name <- parts[1]; scenario <- parts[2]; analysis <- parts[3]
  data <- if (scenario == "center_recruitment") run$alternative_data else base$data
  sequences <- if (scenario == "center_recruitment") run$alternative_assignments else base$assignments
  for (m in reps) {
    data$trt <- as.numeric(sequences[[name]][m, ] == "A")
    shift <- switch(scenario, time_trend = run$trend,
      selection_bias = run$selection_shift * run$baseline_convergence_predictions[[name]][m, ],
      center_recruitment = 0)
    data$y <- 0.04 * (data$age - 45) + 0.35 * (data$stage_disease - 2) +
      0.4 * (data$gender - 0.5) + 0.35 * (data$center - mean(data$center)) + errors[, m] + shift
    form <- if (analysis == "unadjusted") y ~ trt else if (analysis == "adjusted_time")
      y ~ trt + age + gender + stage_disease + factor(center) + id else
      y ~ trt + age + gender + stage_disease + factor(center)
    fit <- lm(form, data)
    est <- unname(coef(fit)["trt"])
    se <- unname(coef(summary(fit))["trt", "Std. Error"])
    crit <- qt(0.975, df.residual(fit))
    data$y <- data$y + 0.5 * data$trt
    alternative <- lm(form, data)
    alt_est <- unname(coef(alternative)["trt"])
    alt_se <- unname(coef(summary(alternative))["trt", "Std. Error"])
    stopifnot(abs(alt_est - est - 0.5) < 1e-10, abs(alt_se - se) < 1e-10)
    expected <- c(error = est, se = se, coverage = as.numeric(abs(est) <= crit * se),
      type1 = as.numeric(abs(est / se) > crit), alternative_rejection = as.numeric(abs(alt_est / alt_se) > crit))
    stopifnot(isTRUE(all.equal(run$inference[[key]][m, ], expected, tolerance = 1e-10)))
  }
}
cat("Verified scenario summaries, MCSEs, paired differences, center counts,\n",
    "center-local convergence predictions, allocation probabilities and nonanticipation,\n",
    "plus direct null/alternative lm fits.\n")
