# File written by Claude Fable 5.2

# feasibility.check() exposes dg_feasibility_penalty() (src/main.cpp), the term weighted by weights$feasibility.
# It is checked here against the same quantity rebuilt in R from the package's own helpers (root bisection for the
# Gaussian correlation of a pair, nearest correlation matrix, bivariate normal tail), barcode by barcode.

library(flipFISH)

G <- cbind(diag(4), matrix(c(0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0), 4, byrow = TRUE))
words <- t(sapply(0:15, function(i) (as.integer(intToBits(i))[1:4] %*% G) %% 2))
cb_mat <- words[rowSums(words) == 4, ]
storage.mode(cb_mat) <- "integer"
rownames(cb_mat) <- c(paste0("gene", 1:10), paste0("Blank", 1:4))
n_bits <- ncol(cb_mat); n_corr <- n_bits * (n_bits - 1) / 2

penalty_in_R <- function(FR, cbm) {
  nb <- ncol(cbm); np <- nb * (nb - 1) / 2
  r10 <- FR[1:nb]; r01 <- FR[nb + 1:nb]; c1 <- FR[2 * nb + 1:np]; c0 <- FR[2 * nb + np + 1:np]; d <- c()
  for (b in seq_len(nrow(cbm))) {
    bits <- cbm[b, ]; th <- ifelse(bits == 1L, qnorm(r10), qnorm(1 - r01)); p <- 1 - pnorm(th); s <- sqrt(p * (1 - p))
    raw <- diag(nb); want <- matrix(NA_real_, nb, nb)
    for (i in 2:nb) for (j in 1:(i - 1)) {
      k <- (i - 1) * (i - 2) / 2 + j; want[i, j] <- if (bits[i] == 1L) c1[k] else c0[k]
      raw[i, j] <- raw[j, i] <- flipFISH:::dg_find_sigma_RootBisection_test(th[i], th[j], want[i, j] * s[i] * s[j])
    }
    pr <- flipFISH:::dg_nearPD_native_test(raw)
    for (i in 2:nb) for (j in 1:(i - 1)) d <- c(d, (flipFISH:::bvn_cdf_uppertail_test(th[i], th[j], pr[i, j]) - p[i] * p[j]) / (s[i] * s[j]) - want[i, j])
  }
  mean(d^2)
}

test_that("feasibility.check is zero when every correlation is zero", {
  FR <- c(rep(0.10, n_bits), rep(0.05, n_bits), rep(0, 2 * n_corr))
  out <- feasibility.check(FR, cb_mat)
  expect_named(out, c("penalty", "rms_gap"))
  expect_lt(out$penalty, 1e-12)
})

test_that("feasibility.check matches the penalty rebuilt in R, for mild and for strong correlations", {
  set.seed(7)
  for (sdc in c(0.02, 0.3, 0.8)) {
    FR <- c(runif(n_bits, 0.05, 0.15), runif(n_bits, 0.02, 0.08), pmin(pmax(rnorm(2 * n_corr, 0, sdc), -0.95), 0.95))
    expect_equal(feasibility.check(FR, cb_mat)$penalty, penalty_in_R(FR, cb_mat), tolerance = 1e-6)
  }
})

test_that("feasibility.check grows with correlations no joint distribution can deliver, and takes a fit's list", {
  mild   <- c(rep(0.10, n_bits), rep(0.05, n_bits), rep(0.01, 2 * n_corr))
  strong <- c(rep(0.10, n_bits), rep(0.05, n_bits), rep(c(0.9, -0.9), n_corr))
  expect_gt(feasibility.check(strong, cb_mat)$penalty, feasibility.check(mild, cb_mat)$penalty + 0.01)
  expect_equal(feasibility.check(list(fliprates = setNames(strong, paste0("p", seq_along(strong)))), cb_mat)$penalty, feasibility.check(strong, cb_mat)$penalty)
  expect_error(feasibility.check(strong[1:10], cb_mat), "too short")
})
