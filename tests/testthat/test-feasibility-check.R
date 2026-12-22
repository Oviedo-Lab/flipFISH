# File written by Claude Fable 5.2

# feasibility.check() exposes dg_feasibility_penalty() (src/main.cpp), the term weighted by weights$feasibility.
# It is checked here against the same quantity rebuilt in R from the package's own helpers (root bisection for the
# Gaussian correlation of a pair, nearest correlation matrix, bivariate normal tail), barcode by barcode.
# The correlations of misread.qc() (method "CP") are first converted to correlations between reads; those of
# misread.qc.DG() (method "DG") are used as they stand.

library(flipFISH)

G <- cbind(diag(4), matrix(c(0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0), 4, byrow = TRUE))
words <- t(sapply(0:15, function(i) (as.integer(intToBits(i))[1:4] %*% G) %% 2))
cb_mat <- words[rowSums(words) == 4, ]
storage.mode(cb_mat) <- "integer"
rownames(cb_mat) <- c(paste0("gene", 1:10), paste0("Blank", 1:4))
n_bits <- ncol(cb_mat); n_corr <- n_bits * (n_bits - 1) / 2

# Pearson correlation between the reads of two bits (true values v_i, v_j; bit j the earlier), from the table of
# the four outcomes of the pair under the conditional probability model
read_corr <- function(f_i, f_j, c, v_i, v_j) {
  q  <- min(f_i / (1 - c), 1)
  pr <- c((1 - f_j) * (1 - f_i), (1 - f_j) * f_i, f_j * (1 - q), f_j * q)
  x_i <- abs(v_i - c(0, 1, 0, 1)); x_j <- abs(v_j - c(0, 0, 1, 1)) # reads: the true value, flipped or not
  m_i <- sum(pr * x_i); m_j <- sum(pr * x_j)
  sum(pr * (x_i - m_i) * (x_j - m_j)) / sqrt(sum(pr * (x_i - m_i)^2) * sum(pr * (x_j - m_j)^2))
}

penalty_in_R <- function(FR, cbm, method) {
  nb <- ncol(cbm); np <- nb * (nb - 1) / 2
  r10 <- FR[1:nb]; r01 <- FR[nb + 1:nb]; c1 <- FR[2 * nb + 1:np]; c0 <- FR[2 * nb + np + 1:np]; d <- c()
  for (b in seq_len(nrow(cbm))) {
    bits <- cbm[b, ]; th <- ifelse(bits == 1L, qnorm(r10), qnorm(1 - r01)); p <- 1 - pnorm(th); s <- sqrt(p * (1 - p))
    raw <- diag(nb); want <- matrix(NA_real_, nb, nb)
    for (i in 2:nb) for (j in 1:(i - 1)) {
      k <- (i - 1) * (i - 2) / 2 + j; want[i, j] <- if (bits[i] == 1L) c1[k] else c0[k]
      f <- ifelse(bits == 1L, r10, r01)
      if (method == "CP") want[i, j] <- read_corr(f[i], f[j], want[i, j], bits[i], bits[j])
      raw[i, j] <- raw[j, i] <- flipFISH:::dg_find_sigma_RootBisection_test(th[i], th[j], want[i, j] * s[i] * s[j])
    }
    pr <- flipFISH:::dg_nearPD_native_test(raw)
    for (i in 2:nb) for (j in 1:(i - 1)) d <- c(d, (flipFISH:::bvn_cdf_uppertail_test(th[i], th[j], pr[i, j]) - p[i] * p[j]) / (s[i] * s[j]) - want[i, j])
  }
  mean(d^2)
}

test_that("feasibility.check is zero when every correlation is zero", {
  FR <- c(rep(0.10, n_bits), rep(0.05, n_bits), rep(0, 2 * n_corr))
  for (method in c("CP", "DG")) {
    out <- feasibility.check(FR, cb_mat, method = method)
    expect_named(out, c("penalty", "rms_gap"))
    expect_lt(out$penalty, 1e-12)
  }
})

test_that("feasibility.check matches the penalty rebuilt in R, for mild and for strong correlations", {
  set.seed(7)
  for (sdc in c(0.02, 0.3, 0.8)) {
    FR <- c(runif(n_bits, 0.05, 0.15), runif(n_bits, 0.02, 0.08), pmin(pmax(rnorm(2 * n_corr, 0, sdc), -0.95), 0.95))
    for (method in c("CP", "DG")) {
      expect_equal(feasibility.check(FR, cb_mat, method = method)$penalty, penalty_in_R(FR, cb_mat, method), tolerance = 1e-6)
    }
  }
})

test_that("feasibility.check grows with correlations no joint distribution can deliver", {
  mild   <- c(rep(0.10, n_bits), rep(0.05, n_bits), rep(0.01, 2 * n_corr))
  strong <- c(rep(0.10, n_bits), rep(0.05, n_bits), rep(c(0.9, -0.9), n_corr))
  for (method in c("CP", "DG")) {
    expect_gt(feasibility.check(strong, cb_mat, method = method)$penalty, feasibility.check(mild, cb_mat, method = method)$penalty + 0.01)
  }
  expect_error(feasibility.check(strong[1:10], cb_mat, method = "CP"), "too short")
})

test_that("feasibility.check converts the correlations of misread.qc, and not those of misread.qc.DG", {
  set.seed(8)
  FR <- c(runif(n_bits, 0.05, 0.15), runif(n_bits, 0.02, 0.08), rnorm(2 * n_corr, 0, 0.15))
  # Correlations of this size are weak dependence under the conditional probability model, which a Gaussian can
  # deliver, but as correlations between reads some are out of reach at these flip rates
  expect_lt(feasibility.check(FR, cb_mat, method = "CP")$rms_gap, 1e-6)
  expect_gt(feasibility.check(FR, cb_mat, method = "DG")$rms_gap, 0.01)
  # The method is read from the fit, and must be given for a vector
  named <- setNames(FR, paste0("p", seq_along(FR)))
  expect_equal(feasibility.check(list(fliprates = named), cb_mat), feasibility.check(FR, cb_mat, method = "CP"))
  expect_equal(feasibility.check(list(fliprates = named, rate10_mean_by_step = 0.1), cb_mat), feasibility.check(FR, cb_mat, method = "DG"))
  expect_error(feasibility.check(FR, cb_mat), "method")
  expect_error(feasibility.check(FR, cb_mat, method = "other"))
})

test_that("feasibility.check reads the method from real output of both fitting functions", {
  # Same small example as in the help of misread.qc() and misread.qc.DG()
  small  <- matrix(c(0, 0, 1, 0, 1, 1,  0, 1, 0, 1, 0, 1,  1, 0, 0, 1, 1, 0,  1, 1, 1, 0, 0, 0), nrow = 4, byrow = TRUE)
  rownames(small) <- c("Gene1", "Gene2", "Blank1", "Blank2")
  STdata <- data.frame(rates = c(500, 800, 50, 30), variance = c(25, 25, 10, 10), counts = c(480, 790, 55, 25), row.names = rownames(small))
  cp <- misread.qc(STdata, small, n_forks = 1, max_flips = 2, maxeval = 5, verbose = FALSE)
  dg <- misread.qc.DG(STdata, small, resamples = 2, burnin = 2, FR_search = 2, N_cells = 5, n_forks = 1, seed = 1, verbose = FALSE)
  expect_equal(feasibility.check(cp, small), feasibility.check(unname(cp$fliprates), small, method = "CP"))
  expect_equal(feasibility.check(dg, small), feasibility.check(unname(dg$fliprates), small, method = "DG"))
})

test_that("the converted correlation is that of the pair's outcome table, with the right derivatives", {
  set.seed(9)
  for (n in 1:50) {
    x <- c(runif(2, 0.01, 0.3), runif(1, -0.95, 0.6)); h <- 1e-6
    out <- flipFISH:::cp_flip_corr_test(x[1], x[2], x[3])
    expect_equal(out[["phi"]],  read_corr(x[1], x[2], x[3], 0, 0), tolerance = 1e-10)
    expect_equal(out[["phi"]],  read_corr(x[1], x[2], x[3], 1, 1), tolerance = 1e-10)
    expect_equal(-out[["phi"]], read_corr(x[1], x[2], x[3], 1, 0), tolerance = 1e-10)
    num <- sapply(1:3, function(k) { e <- replace(numeric(3), k, h); (read_corr(x[1] + e[1], x[2] + e[2], x[3] + e[3], 0, 0) - read_corr(x[1] - e[1], x[2] - e[2], x[3] - e[3], 0, 0)) / (2 * h) })
    expect_equal(unname(out[c("d_rate_i", "d_rate_j", "d_c")]), num, tolerance = 1e-5)
  }
  expect_true(is.finite(flipFISH:::cp_flip_corr_test(0.1, 0.1, 0.99)[["phi"]])) # flip probability capped below one
})

test_that("the gradient of misread.qc's objective includes the feasibility penalty's, for flip rates and correlations", {
  # One pair of bits is out of reach (its flips more strongly correlated than its flip rates allow) and the rest are
  # independent, so that no matrix is projected and the gradient, which ignores the projection, should be exact
  FR <- c(rep(c(0.20, 0.05), n_bits / 2), rep(c(0.20, 0.05), n_bits / 2), rep(0, 2 * n_corr))
  FR[2 * n_bits + 1] <- 0.90; FR[2 * n_bits + n_corr + 1] <- 0.90 # bits 1 and 2
  counts <- cbind(rates = seq(50, 700, length.out = 14), variance = 5, counts = seq(50, 700, length.out = 14))
  rownames(counts) <- rownames(cb_mat)
  at <- function(FR, w, f) {
    capture.output(out <- f(FR, counts, cb_mat, 1L, 1L, 3L, list(), list(blank = 1, prior = 0, dispersion = 0, feasibility = w), 1000L))
    out
  }
  pen  <- function(FR) at(FR, 1, flipFISH:::mQC_msle_at) - at(FR, 0, flipFISH:::mQC_msle_at)
  expect_gt(pen(FR), 1e-4)
  expect_equal(pen(FR), feasibility.check(FR, cb_mat, method = "CP")$penalty, tolerance = 1e-6)
  grad <- as.numeric(at(FR, 1, flipFISH:::mQC_msle_grad_at)) - as.numeric(at(FR, 0, flipFISH:::mQC_msle_grad_at))
  ks   <- c(1, 2, n_bits + 1:2, 2 * n_bits + 1, 2 * n_bits + n_corr + 1)
  num  <- sapply(ks, function(k) { h <- 1e-5; (pen(replace(FR, k, FR[k] + h)) - pen(replace(FR, k, FR[k] - h))) / (2 * h) })
  expect_true(all(abs(num) > 1e-5))
  expect_equal(grad[ks], num, tolerance = 1e-3)
})
