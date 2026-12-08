# Run from paper/: Rscript worked_design_comparison.R [replicates]
# Baseline and prespecified robustness scenarios for the worked comparison.
suppressPackageStartupMessages(library(randomizeR))
suppressPackageStartupMessages(library(Minirand))
suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(trailingOnly = TRUE)
M <- if (length(args)) as.integer(args[1]) else 5000L
stopifnot(is.finite(M), M >= 20)
example <- new.env()
if (file.exists("randomization_tutorial_261208.tex")) {
  lines <- readLines("randomization_tutorial_261208.tex", warn = FALSE)
  for (label in c("lst:toy-data", "lst:car-setup", "lst:car-min")) {
    first <- grep(paste0("label={", label, "}"), lines, fixed = TRUE)
    stopifnot(length(first) == 1)
    last <- first + which(grepl("\\end{lstlisting}",
                               lines[(first + 1):length(lines)], fixed = TRUE))[1]
    invisible(eval(parse(text = lines[(first + 1):(last - 1)]), example))
  }
} else {
  sys.source("worked_example_setup.R", envir = example)
}
dat <- example$toy
Z <- example$Z
n <- nrow(dat)
stopifnot(n == 100, identical(dat$id, seq_len(n)))
center_rows <- split(seq_len(n), dat$center)
stopifnot(length(center_rows[["6"]]) == 5)
seed <- 20261019L
set.seed(seed)
designs <- list(
  Complete = getRandList(genSeq(crPar(n), r = M)),
  Pooled_urn = getRandList(genSeq(udPar(n, ini = 5, add = 2), r = M))
)
strat <- matrix(NA_character_, M, n)
for (index in center_rows) {
  strat[, index] <- if (length(index) == 1) sample(c("A", "B"), M, TRUE) else
    getRandList(genSeq(udPar(length(index), ini = 5, add = 2), r = M))
}
designs$Center_urn <- strat
mini <- matrix(NA_character_, M, n)
for (m in seq_len(M)) {
  mini[m, ] <- as.character(example$PS.minimization(Z, n.zero = 4, bc.prob = 0.64))
  if (m %% 250 == 0) cat("Minimization sequences:", m, "of", M, "\n")
}
designs$Minimization <- mini
stopifnot(all(vapply(designs, function(x) identical(dim(x), c(M, n)), logical(1))))
stopifnot(all(rowSums(mini[, 1:4] == "A") == 2))

# Conditional probabilities for an observer who knows the full allocation rule.
urn_prob <- function(a) {
  before_a <- c(0, head(cumsum(a), -1))
  before_n <- 0:(length(a) - 1)
  (5 + 2 * (before_n - before_a)) / (10 + 2 * before_n)
}
mini_prob <- function(a, covariates = Z) {
  q <- numeric(length(a))
  w <- rep(1 / ncol(covariates), ncol(covariates))
  for (i in seq_along(a)) {
    if (i <= 4) {
      q[i] <- (2 - sum(a[seq_len(i - 1)])) / (5 - i)
    } else {
      index <- seq_len(i - 1)
      d <- colSums((covariates[index, , drop = FALSE] ==
                    matrix(covariates[i, ], length(index), ncol(covariates), byrow = TRUE)) *
                   (2 * a[index] - 1))
      score_a <- sum(w %*% abs(d + 1))
      score_b <- sum(w %*% abs(d - 1))
      q[i] <- if (score_a < score_b) 0.64 else if (score_a > score_b) 0.36 else 0.5
    }
  }
  q
}
probabilities <- function(a, name, covariates = Z, center_index = center_rows) {
  if (name == "Complete") return(rep(0.5, length(a)))
  if (name == "Pooled_urn") return(urn_prob(a))
  if (name == "Minimization") return(mini_prob(a, covariates))
  q <- numeric(length(a))
  for (index in center_index) q[index] <- urn_prob(a[index])
  q
}
convergence_direction <- function(a, center_index = list(seq_along(a))) {
  prediction <- numeric(length(a))
  for (index in center_index) {
    before <- c(0, head(cumsum(2 * a[index] - 1), -1))
    prediction[index] <- -sign(before)
  }
  prediction
}
allocation_metrics <- function(a, name, data = dat, covariates = Z,
                               center_index = center_rows) {
  n <- length(a)
  differences <- vapply(c("age", "gender", "stage_disease"), function(key) {
    x <- data[[key]]
    pa <- mean(x[a]); pb <- mean(x[!a])
    v <- if (key == "gender") (pa * (1 - pa) + pb * (1 - pb)) / 2 else
      ((sum(a) - 1) * var(x[a]) + (sum(!a) - 1) * var(x[!a])) / (n - 2)
    abs(pa - pb) / sqrt(v)
  }, numeric(1))
  center_diff <- vapply(center_index, function(index) abs(sum(2 * a[index] - 1)), numeric(1))
  q <- probabilities(a, name, covariates, center_index)
  stopifnot(all(q >= 0 & q <= 1), all(ifelse(a, q, 1 - q) > 0))
  prediction <- convergence_direction(a, center_index)
  correct <- ifelse(prediction == 0, 0.5, prediction == 2 * a - 1)
  c(final_abs = abs(sum(2 * a - 1)), max_running = max(abs(cumsum(2 * a - 1))),
    center6_single_arm = as.numeric(center_diff["6"] == length(center_index[["6"]])),
    mean_center_abs = mean(center_diff), max_covariate_smd = max(differences),
    convergence_guess = mean(correct))
}

# Common errors pair procedures within a replicate; replicates are independent.
set.seed(seed + 1L)
errors <- matrix(rnorm(n * M), nrow = n)
mu <- 0.04 * (dat$age - 45) + 0.35 * (dat$stage_disease - 2) +
  0.4 * (dat$gender - 0.5) + 0.35 * (dat$center - mean(dat$center))
base <- model.matrix(~ age + gender + stage_disease + factor(center), dat)
qbase <- qr(base)
effect <- 0.5
evaluate_fit <- function(a, y0, adjusted, design_qr = qbase) {
  n <- length(a)
  x <- as.numeric(a)
  if (adjusted) {
    xr <- qr.resid(design_qr, x)
    yr <- qr.resid(design_qr, y0)
    df <- n - design_qr$rank - 1L
  } else {
    xr <- x - mean(x)
    yr <- y0 - mean(y0)
    df <- n - 2L
  }
  information <- sum(xr^2)
  stopifnot(information > 0, df > 0)
  estimate0 <- sum(xr * yr) / information
  se <- sqrt(sum((yr - estimate0 * xr)^2) / df / information)
  critical <- qt(0.975, df)
  c(error = estimate0, se = se,
    coverage = as.numeric(abs(estimate0) <= critical * se),
    type1 = as.numeric(abs(estimate0 / se) > critical),
    power = as.numeric(abs((estimate0 + effect) / se) > critical))
}
allocation <- list(); inference <- list()
for (name in names(designs)) {
  cat("Assessing", name, "\n")
  assignment <- designs[[name]] == "A"
  allocation[[name]] <- t(vapply(seq_len(M), function(m)
    allocation_metrics(assignment[m, ], name), numeric(6)))
  for (scenario in c("prognostic", "no_prognostic_effects")) {
    for (adjusted in c(FALSE, TRUE)) {
      key <- paste(name, scenario, if (adjusted) "adjusted" else "unadjusted", sep = ":")
      inference[[key]] <- t(vapply(seq_len(M), function(m) {
        y0 <- errors[, m] + if (scenario == "prognostic") mu else 0
        result <- evaluate_fit(assignment[m, ], y0, adjusted)
        if (m <= 3) {
          check <- transform(dat, trt = as.numeric(assignment[m, ]), y = y0)
          fit <- if (adjusted) lm(y ~ trt + age + gender + stage_disease + factor(center), check) else
            lm(y ~ trt, check)
          stopifnot(isTRUE(all.equal(unname(result["error"]), unname(coef(fit)["trt"]), tolerance = 1e-10)),
                    isTRUE(all.equal(unname(result["se"]), unname(coef(summary(fit))["trt", "Std. Error"]), tolerance = 1e-10)))
        }
        result
      }, numeric(5)))
    }
  }
}
summarize <- function(x, group) {
  data.frame(group = group, metric = colnames(x), estimate = colMeans(x),
             mcse = apply(x, 2, sd) / sqrt(nrow(x)), row.names = NULL)
}
alloc_summary <- do.call(rbind, Map(summarize, allocation, names(allocation)))
infer_summary <- do.call(rbind, lapply(names(inference), function(key) {
  x <- inference[[key]]
  result <- summarize(x, key)
  v <- var(x[, "error"])
  fourth <- mean((x[, "error"] - mean(x[, "error"]))^4)
  rbind(result, data.frame(group = key, metric = "empirical_se", estimate = sqrt(v),
                          mcse = sqrt(max(0, fourth - v^2) / (4 * M * v))))
}))
stopifnot(all(is.finite(alloc_summary$estimate)), all(is.finite(infer_summary$estimate)))
paired <- do.call(rbind, lapply(names(inference)[grepl(":prognostic:adjusted$", names(inference))], function(key) {
  delta <- inference[[key]][, "power"] - inference[["Complete:prognostic:adjusted"]][, "power"]
  data.frame(group = key, metric = "power_difference_vs_complete", estimate = mean(delta), mcse = sd(delta) / sqrt(M))
}))
prefix <- if (M == 5000) "worked_comparison" else paste0("worked_comparison_test_", M)
write.csv(alloc_summary, paste0(prefix, "_allocation.csv"), row.names = FALSE)
write.csv(infer_summary, paste0(prefix, "_inference.csv"), row.names = FALSE)
write.csv(paired, paste0(prefix, "_paired.csv"), row.names = FALSE)
saveRDS(list(M = M, seed = seed, data = dat, Z = Z, assignments = designs,
             allocation = allocation, inference = inference,
             session = sessionInfo()), paste0(prefix, "_replicates.rds"))
cat("\nALLOCATION\n"); print(alloc_summary, digits = 5, row.names = FALSE)
cat("\nINFERENCE\n"); print(infer_summary, digits = 5, row.names = FALSE)
cat("\nPAIRED POWER DIFFERENCES\n"); print(paired, digits = 5, row.names = FALSE)
cat("\nSESSION\n"); print(sessionInfo())
source("worked_comparison_scenarios.R")
extended <- extend_worked_comparison(readRDS(paste0(prefix, "_replicates.rds")), prefix)
if (M == 5000L) source("render_worked_comparison.R")
