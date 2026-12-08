# Run from this directory. The exported app.json can supply the same functions.
suppressPackageStartupMessages(library(dplyr))
code <- if (file.exists("app.R")) readLines("app.R", warn = FALSE) else {
  manifest <- jsonlite::fromJSON("app.json")
  manifest$content[manifest$name == "app.R"]
}
env <- new.env()
for (expr in parse(text = code)) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      (identical(expr[[2]], as.name("methods_available")) ||
       (is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name("function")))))
    eval(expr, env)
}
score <- env$convergence_guess_scores

# Independent stepwise implementation, using only prior assignments locally.
reference <- function(treatment, center) {
  vapply(seq_along(treatment), function(i) {
    previous <- which(seq_along(treatment) < i & center == center[i])
    imbalance <- sum(ifelse(treatment[previous] == "A", 1, -1))
    if (imbalance == 0) 0.5 else
      as.numeric(treatment[i] == if (imbalance < 0) "A" else "B")
  }, numeric(1))
}
stopifnot(identical(score(character(), character()), numeric()),
          identical(score("A", "one"), 0.5),
          identical(score(c("A", "B", "A", "B"), rep("one", 4)),
                    c(0.5, 1, 0.5, 1)))
sequences <- expand.grid(rep(list(c("A", "B")), 8), stringsAsFactors = FALSE)
centers <- rep(c("one", "two"), 4)
means <- apply(sequences, 1, function(x) {
  observed <- score(x, centers)
  stopifnot(identical(observed, reference(x, centers)))
  mean(observed)
})
stopifnot(abs(mean(means) - 0.5) < 1e-12, any(means < 0.5))

x <- c("A", "B", "A", "B", "B", "A", "A", "B")
local <- which(centers == "one")
changed <- x
changed[-local] <- ifelse(x[-local] == "A", "B", "A")
stopifnot(identical(score(x, centers)[local], score(changed, centers)[local]))
for (i in seq_along(x)) {
  changed <- x
  if (i < length(x)) changed[(i + 1):length(x)] <- "B"
  stopifnot(identical(score(x, centers)[seq_len(i)],
                      score(changed, centers)[seq_len(i)]))
}
set.seed(42)
rng <- .Random.seed
invisible(score(x, centers))
stopifnot(identical(rng, .Random.seed))

params <- list(p_A = 0.5, strata_vars = "center",
               adaptive_covs = c("center", "age_group", "stage"),
               favor_prob = 0.64, block_size = 4, true_p_A = 0.6,
               true_p_B = 0.5, time_trend_B = 0, burn_in = 10,
               outcome_delay = 0, adapt_strength = 1)
enrollment <- env$generate_enrollment(100, 8, 123)
sim <- env$simulate_one_trial(enrollment, env$methods_available, params, 456)
for (method in env$methods_available) {
  d <- sim[sim$method == method, ]
  stopifnot(identical(d$guess_score, reference(as.character(d$treatment), d$center)))
}
metrics <- env$trial_metrics(sim, 0.6, 0.5, 0)
stopifnot(all(is.finite(metrics$correct_guess_probability)),
          all(metrics$correct_guess_probability >= 0 & metrics$correct_guess_probability <= 1))
cat("Verified center-specific convergence scoring, exact 0.5 benchmark, ties,\n",
    "information restrictions, unchanged RNG state, and all five app procedures.\n")
