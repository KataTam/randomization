# Called by worked_design_comparison.R after the unchanged baseline is saved.
extend_worked_comparison <- function(run, output_prefix) {
  M <- run$M
  dat <- run$data
  n <- nrow(dat)
  labels <- names(run$assignments)
  stopifnot(n == 100L, length(labels) == 4L)
  seeds <- c(center_configuration = 20261104L, center_allocations = 20261105L)
  trend <- 2 * (dat$id - 1) / (n - 1) - 1
  selection_shift <- 0.5

  # Only center labels change; the other measured covariates and order stay fixed.
  set.seed(seeds[["center_configuration"]])
  alternative <- dat
  alternative$center <- sample(rep(seq_len(8), c(rep(13L, 4), rep(12L, 4))))
  z_alt <- run$Z
  z_alt[, "center"] <- alternative$center
  centers_alt <- split(seq_len(n), alternative$center)
  set.seed(seeds[["center_allocations"]])
  allocations_alt <- run$assignments[c("Complete", "Pooled_urn")]
  allocations_alt$Center_urn <- matrix(NA_character_, M, n)
  for (index in centers_alt) {
    allocations_alt$Center_urn[, index] <- getRandList(genSeq(
      udPar(length(index), ini = 5, add = 2), r = M))
  }
  allocations_alt$Minimization <- matrix(NA_character_, M, n)
  for (m in seq_len(M)) {
    allocations_alt$Minimization[m, ] <- as.character(
      example$PS.minimization(z_alt, n.zero = 4, bc.prob = 0.64))
    if (m %% 500 == 0) cat("Alternative-center allocations:", m, "of", M, "\n")
  }
  allocations_alt <- allocations_alt[labels]
  stopifnot(identical(as.integer(table(alternative$center)), c(rep(13L, 4), rep(12L, 4))))

  set.seed(run$seed + 1L)
  errors <- matrix(rnorm(n * M), nrow = n)
  outcome_mean <- function(data) {
    0.04 * (data$age - 45) + 0.35 * (data$stage_disease - 2) +
      0.4 * (data$gender - 0.5) + 0.35 * (data$center - mean(data$center))
  }
  adjustment <- function(data, include_time = FALSE) {
    model <- if (include_time) ~ age + gender + stage_disease + factor(center) + id else
      ~ age + gender + stage_disease + factor(center)
    qr(model.matrix(model, data))
  }
  inference <- allocation <- probabilities_saved <- predictions_saved <- list()
  for (name in labels) {
    a <- run$assignments[[name]] == "A"
    centers <- split(seq_len(n), dat$center)
    q <- t(vapply(seq_len(M), function(m)
      probabilities(a[m, ], name, run$Z, centers), numeric(n)))
    probabilities_saved[[name]] <- q
    stopifnot(all(q >= 0 & q <= 1), all(ifelse(a, q, 1 - q) > 0))
    prediction <- t(vapply(seq_len(M), function(m)
      convergence_direction(a[m, ], centers), numeric(n)))
    predictions_saved[[name]] <- prediction
    for (scenario in c("time_trend", "center_recruitment", "selection_bias")) {
      cat("Assessing", name, scenario, "\n")
      data <- if (scenario == "center_recruitment") alternative else dat
      assignment <- if (scenario == "center_recruitment") allocations_alt[[name]] == "A" else a
      mu <- outcome_mean(data)
      analyses <- c("unadjusted", "adjusted")
      if (scenario == "time_trend") analyses <- c(analyses, "adjusted_time")
      if (scenario == "center_recruitment") {
        allocation[[name]] <- t(vapply(seq_len(M), function(m)
          allocation_metrics(assignment[m, ], name, alternative, z_alt, centers_alt), numeric(6)))
      }
      for (analysis in analyses) {
        key <- paste(name, scenario, analysis, sep = ":")
        adjusted <- analysis != "unadjusted"
        design_qr <- adjustment(data, analysis == "adjusted_time")
        inference[[key]] <- t(vapply(seq_len(M), function(m) {
          # The recruiter uses only earlier assignments within the current center.
          # Tied counts give no directional prediction and no prognostic shift.
          shift <- switch(scenario, time_trend = trend,
                          selection_bias = selection_shift * prediction[m, ],
                          center_recruitment = 0)
          y0 <- mu + errors[, m] + shift
          result <- evaluate_fit(assignment[m, ], y0, adjusted, design_qr)
          names(result)[names(result) == "power"] <- "alternative_rejection"
          if (m <= 3) {
            check <- transform(data, trt = as.numeric(assignment[m, ]), y = y0)
            form <- if (!adjusted) y ~ trt else if (analysis == "adjusted_time")
              y ~ trt + age + gender + stage_disease + factor(center) + id else
              y ~ trt + age + gender + stage_disease + factor(center)
            fit <- lm(form, check)
            stopifnot(isTRUE(all.equal(unname(result["error"]), unname(coef(fit)["trt"]), tolerance = 1e-10)),
                      isTRUE(all.equal(unname(result["se"]), unname(coef(summary(fit))["trt", "Std. Error"]), tolerance = 1e-10)))
          }
          result
        }, numeric(5)))
      }
    }
  }
  summarize_inference <- function(key) {
    x <- inference[[key]]
    v <- var(x[, "error"])
    fourth <- mean((x[, "error"] - mean(x[, "error"]))^4)
    rbind(summarize(x, key), data.frame(group = key, metric = "empirical_se",
      estimate = sqrt(v), mcse = sqrt(max(0, fourth - v^2) / (4 * M * v))))
  }
  infer_summary <- do.call(rbind, lapply(names(inference), summarize_inference))
  alloc_summary <- do.call(rbind, Map(summarize, allocation, names(allocation)))
  paired <- do.call(rbind, lapply(names(inference), function(key) {
    parts <- strsplit(key, ":", fixed = TRUE)[[1]]
    reference <- paste(c("Complete", parts[-1]), collapse = ":")
    delta <- inference[[key]][, "alternative_rejection"] - inference[[reference]][, "alternative_rejection"]
    data.frame(group = key, metric = "alternative_rejection_difference_vs_complete",
               estimate = mean(delta), mcse = sd(delta) / sqrt(M))
  }))
  stopifnot(all(is.finite(infer_summary$estimate)), all(is.finite(alloc_summary$estimate)))
  result <- list(M = M, seeds = seeds, baseline_seed = run$seed,
    baseline_data = dat, alternative_data = alternative, alternative_Z = z_alt,
    alternative_assignments = allocations_alt, baseline_probabilities = probabilities_saved,
    baseline_convergence_predictions = predictions_saved,
    trend = trend, selection_shift = selection_shift, treatment_effect = 0.5,
    allocation = allocation, inference = inference, session = sessionInfo())
  write.csv(alloc_summary, paste0(output_prefix, "_scenarios_allocation.csv"), row.names = FALSE)
  write.csv(infer_summary, paste0(output_prefix, "_scenarios_inference.csv"), row.names = FALSE)
  write.csv(paired, paste0(output_prefix, "_scenarios_paired.csv"), row.names = FALSE)
  saveRDS(result, paste0(output_prefix, "_scenarios_replicates.rds"))
  cat("\nSCENARIO INFERENCE\n")
  print(infer_summary, digits = 5, row.names = FALSE)
  invisible(result)
}
