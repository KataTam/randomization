# Generated from the unchanged manuscript code listings.
# Manuscript listing: lst:toy-data
set.seed(123142)
N <- 100
toy <- data.frame(id = seq_len(N))
toy$age <- rnorm(N, mean = 45, sd = 10)
toy$gender <- rbinom(N, 1, 0.5)
toy$stage_disease <- rpois(N, lambda = 2)
toy$center <- rpois(N, lambda = 2.5) + 1

# Manuscript listing: lst:car-setup
# install.packages("Minirand")
# install.packages("dplyr")
library(Minirand)
library(dplyr)

n.zero <- 4
bc.prob <- 0.64
my.data <- toy
Z <- cbind(
  age_group = as.integer(cut(my.data$age, c(-Inf, 40, 60, Inf))),
  stage_group = as.integer(cut(my.data$stage_disease, c(-Inf, 1, 3, Inf))),
  center = my.data$center
)

# Manuscript listing: lst:car-min
PS.minimization <- function(Z, n.zero = 8, bc.prob = 0.8, w = NULL){
  p <- ncol(Z)
  n <- nrow(Z)
  if (is.null(w)) w <- rep(1 / p, times = p)

  stopifnot(n.zero >= 2, n.zero <= n, n.zero %% 2 == 0,
            bc.prob >= 0.5, bc.prob <= 1)
  params <- pbrPar(n.zero, groups = c("1", "2"))
  rs <- genSeq(params)
  BRD <- getRandList(rs)

  res <- rep(NA, times = n)
  res[1:n.zero] <- as.numeric(BRD)

  for (i in seq_len(n - n.zero) + n.zero) {
    res[i] <- Minirand(covmat = Z, i, covwt = w, ratio = c(1, 1),
                       ntrt = 2, trtseq = c(1, 2), method = "Range",
                       result = res, p = bc.prob)
  }

  factor(ifelse(res == 1, "A", "B"), levels = c("A", "B"))
}

set.seed(123142)
toy$treatment_ps <- PS.minimization(Z = Z, n.zero = n.zero,
                                    bc.prob = bc.prob)

