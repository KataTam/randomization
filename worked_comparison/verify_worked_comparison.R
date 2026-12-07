# Check saved results independently of the simulation loop.
run <- readRDS("worked_comparison_replicates.rds")
stopifnot(run$M == 5000L, run$seed == 20261019L)
allocation <- read.csv("worked_comparison_allocation.csv")
inference <- read.csv("worked_comparison_inference.csv")
paired <- read.csv("worked_comparison_paired.csv")
for (key in names(run$allocation)) {
  x <- run$allocation[[key]]
  result <- allocation[allocation$group == key, ]
  stopifnot(identical(result$metric, colnames(x)),
            isTRUE(all.equal(result$estimate, unname(colMeans(x)))),
            isTRUE(all.equal(result$mcse, unname(apply(x, 2, sd) / sqrt(run$M)))))
}
for (key in names(run$inference)) {
  x <- run$inference[[key]]
  result <- inference[inference$group == key, ]
  stopifnot(identical(head(result$metric, -1), colnames(x)),
            isTRUE(all.equal(head(result$estimate, -1), unname(colMeans(x)))),
            isTRUE(all.equal(head(result$mcse, -1),
                             unname(apply(x, 2, sd) / sqrt(run$M)))),
            isTRUE(all.equal(tail(result$estimate, 1), sd(x[, "error"]))))
}
for (i in seq_len(nrow(paired))) {
  d <- run$inference[[paired$group[i]]][, "power"] -
    run$inference[["Complete:prognostic:adjusted"]][, "power"]
  stopifnot(isTRUE(all.equal(paired$estimate[i], mean(d))),
            isTRUE(all.equal(paired$mcse[i], sd(d) / sqrt(run$M))))
}
center_rows <- split(seq_len(nrow(run$data)), run$data$center)
stopifnot(length(center_rows) == 8L)
for (name in names(run$assignments)) {
  a <- run$assignments[[name]] == "A"
  stopifnot(all(dim(a) == c(run$M, 100)), !anyNA(a),
            all(run$allocation[[name]][, "final_abs"] == abs(2 * rowSums(a) - 100)))
  center_differences <- vapply(center_rows, function(index)
    abs(2 * rowSums(a[, index, drop = FALSE]) - length(index)), numeric(run$M))
  stopifnot(isTRUE(all.equal(
    unname(run$allocation[[name]][, "mean_center_abs"]),
    unname(rowMeans(center_differences)))))
  prediction <- matrix(0, run$M, ncol(a))
  for (index in center_rows) {
    for (j in seq_along(index)[-1]) {
      prediction[, index[j]] <- -sign(rowSums(2 * a[, index[seq_len(j - 1)], drop = FALSE] - 1))
    }
  }
  correct <- rowMeans(ifelse(prediction == 0, 0.5, prediction == 2 * a - 1))
  stopifnot(isTRUE(all.equal(unname(run$allocation[[name]][, "convergence_guess"]), correct)))
  stopifnot(isTRUE(all.equal(run$inference[[paste0(name, ":prognostic:adjusted")]],
                            run$inference[[paste0(name, ":no_prognostic_effects:adjusted")]])))
}
# Exact benchmarks for the small-center event and complete-randomization balance.
expected <- c(Complete = 2 * 0.5^5, Center_urn = 2 * prod(5 / (10 + 2 * (0:4))))
for (name in names(expected)) {
  result <- subset(allocation, group == name & metric == "center6_single_arm")
  stopifnot(abs(result$estimate - expected[name]) < 4 * result$mcse)
}
result <- subset(allocation, group == "Complete" & metric == "final_abs")
exact <- sum(abs(2 * (0:100) - 100) * dbinom(0:100, 100, 0.5))
stopifnot(abs(result$estimate - exact) < 4 * result$mcse)
result <- subset(allocation, group == "Complete" & metric == "mean_center_abs")
exact <- mean(vapply(lengths(center_rows), function(n)
  sum(abs(2 * (0:n) - n) * dbinom(0:n, n, 0.5)), numeric(1)))
stopifnot(abs(result$estimate - exact) < 4 * result$mcse)
result <- subset(allocation, group == "Complete" & metric == "convergence_guess")
stopifnot(nrow(result) == 1, abs(result$estimate - 0.5) < 4 * result$mcse)

# Recover only function definitions, without rerunning the allocation generator.
env <- list2env(list(dat = run$data, Z = run$Z, n = 100L))
for (expr in parse("worked_design_comparison.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name("function")))
    eval(expr, env)
}
oracle <- Minirand::Minirand
oracle_env <- new.env(parent = environment(oracle))
oracle_env$sample <- function(x, size, replace, prob) sum(prob[x == 1])
environment(oracle) <- oracle_env
for (m in c(1L, 91L, 500L, 1000L, 5000L)) {
  a <- run$assignments$Minimization[m, ] == "A"
  q <- env$mini_prob(a)
  stopifnot(sum(a[1:4]) == 2)
  for (i in 5:100) {
    actual <- oracle(covmat = run$Z, j = i, covwt = rep(1 / 3, 3),
                     ratio = c(1, 1), ntrt = 2, trtseq = c(1, 2),
                     method = "Range", result = ifelse(a, 1, 2), p = 0.64)
    stopifnot(isTRUE(all.equal(q[i], actual)))
  }
}

set.seed(run$seed + 1L)
errors <- matrix(rnorm(100 * run$M), nrow = 100)
dat <- run$data
mu <- 0.04 * (dat$age - 45) + 0.35 * (dat$stage_disease - 2) +
  0.4 * (dat$gender - 0.5) + 0.35 * (dat$center - mean(dat$center))
for (name in names(run$assignments)) {
  for (scenario in c("prognostic", "no_prognostic_effects")) {
    for (adjusted in c(FALSE, TRUE)) {
      key <- paste(name, scenario, if (adjusted) "adjusted" else "unadjusted", sep = ":")
      for (m in c(1L, 91L, 500L, 1000L, 5000L)) {
        dat$trt <- as.numeric(run$assignments[[name]][m, ] == "A")
        dat$y <- errors[, m] + if (scenario == "prognostic") mu else 0
        fit <- if (adjusted) lm(y ~ trt + age + gender + stage_disease + factor(center), dat) else
          lm(y ~ trt, dat)
        est <- unname(coef(fit)["trt"])
        se <- unname(coef(summary(fit))["trt", "Std. Error"])
        critical <- qt(0.975, df.residual(fit))
        check <- c(error = est, se = se,
                   coverage = as.numeric(abs(est) <= critical * se),
                   type1 = as.numeric(abs(est / se) > critical),
                   power = as.numeric(abs((est + 0.5) / se) > critical))
        stopifnot(isTRUE(all.equal(run$inference[[key]][m, ], check, tolerance = 1e-10)))
      }
    }
  }
}
cat("Verified summary estimates and MCSEs, within-center imbalance and convergence guessing,\n",
    "paired differences, exact benchmarks, covariate-adaptive probabilities,\n",
    "sensitivity identity, and lm() results.\n")
