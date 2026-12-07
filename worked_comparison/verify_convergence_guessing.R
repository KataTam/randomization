# Check the common guessing rule without generating new simulation results.
env <- new.env()
for (file in c("worked_design_comparison.R", "figure1_balance_unpredictability_mcse.R")) {
  for (expr in parse(file)) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name("function"))) eval(expr, env)
  }
}
score <- function(a, centers = list(seq_along(a))) {
  prediction <- env$convergence_direction(a, centers)
  mean(ifelse(prediction == 0, 0.5, prediction == 2 * a - 1))
}
sequences <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), 6)))
centers <- list(c(1L, 3L, 5L), c(2L, 4L, 6L))
for (i in seq_len(nrow(sequences))) {
  a <- sequences[i, ]
  stopifnot(isTRUE(all.equal(score(a), env$correct_guess_probability(ifelse(a, "A", "B")))))
  prediction <- env$convergence_direction(a, centers)
  for (j in seq_along(a)) {
    own <- centers[[if (j %% 2 == 1) 1 else 2]]
    expected <- -sign(sum(2 * a[own[own < j]] - 1))
    stopifnot(prediction[j] == expected)
    changed <- a
    changed[j:length(a)] <- !changed[j:length(a)]
    stopifnot(identical(prediction[seq_len(j)],
                       env$convergence_direction(changed, centers)[seq_len(j)]))
    changed <- a
    changed[setdiff(seq_along(a), own)] <- !changed[setdiff(seq_along(a), own)]
    stopifnot(identical(prediction[own], env$convergence_direction(changed, centers)[own]))
  }
}
stopifnot(score(rep(c(TRUE, FALSE), 25)) == 0.75,
          score(rep(TRUE, 6)) == 0.5 / 6,
          score(rep(TRUE, 6), as.list(1:6)) == 0.5,
          mean(apply(sequences, 1, score)) == 0.5,
          mean(apply(sequences, 1, score, centers = centers)) == 0.5)
cat("Verified Figure 1 equivalence, tie handling, alternation, exact complete-randomization\n",
    "benchmarks, center-local information, and absence of current/future information.\n")
