# File written by Claude Fable 5.2

# feasibility.check() exposes dg_feasibility_penalty() (src/main.cpp), the term weighted by weights$feasibility.
# It is the mean squared gap between the correlations between reads asked for and the closest ones which any valid
# Gaussian correlation matrix delivers. It is checked here against the same minimum found by separate code in R
# (optim(), from independence and from random starting points), barcode by barcode, and its gradient against finite differences.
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

# For one barcode: the pairs of bits, what is asked of each, and what a Gaussian correlation delivers for each
pairs_in_R <- function(FR, bits, method) {
  nb <- length(bits); np <- nb * (nb - 1) / 2; ij <- which(upper.tri(diag(nb)), arr.ind = TRUE)[, 2:1] # i > j, in the package's order
  f <- ifelse(bits == 1L, FR[1:nb], FR[nb + 1:nb]); p <- ifelse(bits == 1L, 1 - f, f); th <- qnorm(1 - p); s <- sqrt(p * (1 - p))
  i <- ij[, 1]; j <- ij[, 2]
  want <- ifelse(bits[i] == 1L, FR[2 * nb + 1:np], FR[2 * nb + np + 1:np])
  if (method == "CP") want <- mapply(function(a, b, cc) read_corr(f[a], f[b], cc, bits[a], bits[b]), i, j, want)
  list(ij = ij, want = want, th = th, s = s,
       gives = function(rho) (mapply(flipFISH:::bvn_cdf_uppertail_test, th[i], th[j], rho) - p[i] * p[j]) / (s[i] * s[j]),
       slope = function(rho) exp(-(th[i]^2 - 2 * rho * th[i] * th[j] + th[j]^2) / (2 * (1 - rho^2))) / (2 * pi * sqrt(1 - rho^2)) / (s[i] * s[j]))
}

# The penalty by separate code: the smallest sum of squared gaps over all valid correlation matrices, for each barcode
penalty_in_R <- function(FR, cbm, method, starts = 3) {
  nb <- ncol(cbm)
  total <- sum(apply(cbm, 1, function(bits) {
    q  <- pairs_in_R(FR, bits, method); cap <- 1 - 1e-6
    U  <- function(x) { V <- matrix(x, nb); V / sqrt(rowSums(V^2)) }
    fn <- function(x) sum((q$gives(cap * tcrossprod(U(x))[q$ij]) - q$want)^2)
    gr <- function(x) {
      u <- U(x); rho <- cap * tcrossprod(u)[q$ij]; W <- matrix(0, nb, nb)
      W[q$ij] <- 2 * cap * (q$gives(rho) - q$want) * q$slope(rho); A <- (W + t(W)) %*% u
      as.numeric((A - u * rowSums(A * u)) / sqrt(rowSums(matrix(x, nb)^2)))
    }
    go <- function(x) optim(x, fn, gr, method = "BFGS", control = list(maxit = 800, reltol = 1e-13))$value
    min(go(as.numeric(diag(nb))), replicate(starts, go(rnorm(nb^2)))) # a random start can stop at a worse, local minimum
  }))
  total / (nrow(cbm) * nb * (nb - 1) / 2)
}

# What a simulation delivers: the nearest valid matrix to the pairwise solutions, a pair with no solution left uncorrelated
simulated_gap_in_R <- function(FR, cbm, method) {
  nb <- ncol(cbm)
  mean(apply(cbm, 1, function(bits) {
    q   <- pairs_in_R(FR, bits, method); raw <- diag(nb)
    raw[q$ij] <- mapply(function(a, b, w) flipFISH:::dg_find_sigma_RootBisection_test(q$th[a], q$th[b], w * q$s[a] * q$s[b]), q$ij[, 1], q$ij[, 2], q$want)
    raw[q$ij[, 2:1]] <- raw[q$ij]
    (q$gives(flipFISH:::dg_nearPD_native_test(raw)[q$ij]) - q$want)^2
  }))
}

test_that("feasibility.check is zero when every correlation is zero", {
  FR <- c(rep(0.10, n_bits), rep(0.05, n_bits), rep(0, 2 * n_corr))
  for (method in c("CP", "DG")) {
    out <- feasibility.check(FR, cb_mat, method = method)
    expect_named(out, c("penalty", "rms_gap"))
    expect_lt(out$penalty, 1e-12)
  }
})

test_that("feasibility.check is the smallest gap any valid correlation matrix leaves, and never more than a simulation leaves", {
  set.seed(7)
  sub <- cb_mat[c(1, 6, 12), ]
  for (sdc in c(0.02, 0.3, 0.8)) {
    FR <- c(runif(n_bits, 0.05, 0.15), runif(n_bits, 0.02, 0.08), pmin(pmax(rnorm(2 * n_corr, 0, sdc), -0.95), 0.95))
    for (method in c("CP", "DG")) {
      pen <- feasibility.check(FR, sub, method = method)$penalty
      expect_lt(abs(pen - penalty_in_R(FR, sub, method)), 1e-6 * pen + 1e-10)
      expect_lte(pen, simulated_gap_in_R(FR, sub, method) + 1e-10)
    }
  }
})

test_that("a flip rate at its lower limit leaves no gap where there is none", {
  # What such a bit's pairs ask for and what they can deliver are both zero up to roundoff
  FR <- c(rep(0.12, n_bits), rep(0.06, n_bits), rep(0.4, 2 * n_corr))
  FR[c(3, n_bits + 5)] <- .Machine$double.eps
  FR[2 * n_bits + c(1, n_corr + 1)] <- 0.85
  expect_lt(simulated_gap_in_R(FR, cb_mat, "CP"), 1e-12)
  expect_lt(feasibility.check(FR, cb_mat, method = "CP")$penalty, 1e-12)
})

test_that("feasibility.check does not fail at a flip rate of exactly one half", {
  FR   <- c(0.5, rep(0.10, n_bits - 1), 0.5, rep(0.05, n_bits - 1), rep(0.3, 2 * n_corr))
  near <- replace(FR, c(1, n_bits + 1), 0.5 + 1e-9)
  for (method in c("CP", "DG")) expect_equal(feasibility.check(FR, cb_mat, method = method)$penalty, feasibility.check(near, cb_mat, method = method)$penalty, tolerance = 1e-6)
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

# Central differences of the penalty itself
num_grad <- function(f, FR, ks, h = 1e-5) sapply(ks, function(k) (f(replace(FR, k, FR[k] + h)) - f(replace(FR, k, FR[k] - h))) / (2 * h))

test_that("the penalty's gradient matches finite differences, whatever the cause of the gap", {
  flat <- c(rep(0.30, 2 * n_bits), rep(0, 2 * n_corr))
  set.seed(11)
  cases <- list(
    # Every pair can be delivered by itself, but not all of them together
    CP = replace(flat, 2 * n_bits + c(1, 2, n_corr + 1, n_corr + 2), 0.68),
    # One pair out of reach
    CP = replace(c(rep(c(0.20, 0.05), n_bits), rep(0, 2 * n_corr)), 2 * n_bits + c(1, n_corr + 1), 0.93),
    # Both, over many pairs
    CP = c(runif(2 * n_bits, 0.02, 0.25), pmin(pmax(rnorm(2 * n_corr, 0, 0.6), -0.95), 0.95)),
    DG = c(runif(2 * n_bits, 0.02, 0.25), pmin(pmax(rnorm(2 * n_corr, 0, 0.3), -0.95), 0.95))
  )
  for (n in seq_along(cases)) {
    FR  <- cases[[n]]; cp <- names(cases)[n] == "CP"
    pen <- function(x) flipFISH:::mQC_feasibility_at(x, cb_mat, 1000L, cp)
    g   <- flipFISH:::mQC_feasibility_grad_at(FR, cb_mat, 1000L, cp)
    num <- num_grad(pen, FR, seq_along(FR))
    expect_gt(pen(FR), 1e-6)
    expect_gt(max(abs(num)), 1e-4)
    expect_lt(max(abs(g - num)), 1e-4 * max(abs(num)))
  }
  # Every pair of the first case can be delivered by itself
  for (b in seq_len(nrow(cb_mat))) {
    q <- pairs_in_R(cases[[1]], cb_mat[b, ], "CP")
    expect_true(all(q$want < q$gives(rep(0.999, n_corr)) & q$want > q$gives(rep(-0.999, n_corr))))
  }
})

test_that("the gradient of misread.qc's objective includes the penalty's, alone and with every other term", {
  FR <- c(rep(0.30, 2 * n_bits), rep(0, 2 * n_corr)); FR[2 * n_bits + c(1, 2, n_corr + 1, n_corr + 2)] <- 0.68
  counts <- cbind(rates = seq(50, 700, length.out = 14), variance = 5, counts = seq(50, 700, length.out = 14))
  rownames(counts) <- rownames(cb_mat)
  at <- function(FR, w, f) {
    capture.output(out <- f(FR, counts, cb_mat, 1L, 1L, 3L, list(), w, 1000L))
    out
  }
  w0   <- list(blank = 1, prior = 0, dispersion = 0, feasibility = 0); w1 <- replace(w0, "feasibility", 1)
  grad <- as.numeric(at(FR, w1, flipFISH:::mQC_msle_grad_at)) - as.numeric(at(FR, w0, flipFISH:::mQC_msle_grad_at))
  expect_equal(at(FR, w1, flipFISH:::mQC_msle_at) - at(FR, w0, flipFISH:::mQC_msle_at), feasibility.check(FR, cb_mat, method = "CP")$penalty, tolerance = 1e-6)
  expect_equal(grad, flipFISH:::mQC_feasibility_grad_at(FR, cb_mat, 1000L, TRUE), tolerance = 1e-6)
  w  <- list(blank = 10, prior = 0.5, dispersion = 0.5, feasibility = 20)
  ks <- c(1, 2, n_bits + 1:3, 2 * n_bits + 1:3, 2 * n_bits + n_corr + 1:3)
  expect_equal(as.numeric(at(FR, w, flipFISH:::mQC_msle_grad_at))[ks], num_grad(function(x) at(x, w, flipFISH:::mQC_msle_at), FR, ks), tolerance = 1e-4)
})

test_that("an optimizer can follow the penalty's gradient out of a gap which only the pairs together cause", {
  # Minimize distance to an undeliverable target plus the penalty. Before version 1.4.3 the gradient of the penalty
  # was zero here, and the optimizer stopped where it started
  target <- c(rep(0.30, 2 * n_bits), rep(0, 2 * n_corr)); target[2 * n_bits + c(1, 2, n_corr + 1, n_corr + 2)] <- 0.68
  pen <- function(x) flipFISH:::mQC_feasibility_at(x, cb_mat, 1000L, TRUE)
  fit <- nloptr::nloptr(target, function(x) list(
    objective = mean((x - target)^2) + 10 * pen(x),
    gradient  = 2 * (x - target) / length(x) + 10 * flipFISH:::mQC_feasibility_grad_at(x, cb_mat, 1000L, TRUE)
  ), lb = c(rep(1e-6, 2 * n_bits), rep(-0.999, 2 * n_corr)), ub = rep(0.999, length(target)), opts = list(algorithm = "NLOPT_LD_LBFGS", ftol_rel = 1e-8, maxeval = 200))
  expect_gt(fit$status, 0)
  expect_lt(pen(fit$solution), 0.05 * pen(target))
  expect_lt(fit$objective, 0.2 * 10 * pen(target))
})
