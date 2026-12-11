# File written by Claude Fable 5.2

# Tests for background from empty sites (misread.qc(empty_sites = TRUE)).
#
# An empty site is one more source of spots. Its true binary series is the zero word, so each of its bits
# flips at its 0->1 rate, with the corr0 correlations, and it becomes a background spot of barcode b when its
# read is corrected to b. The model gains one parameter, the number of empty sites, which the optimizer sees
# as x_bg, with number of empty sites = (total observed corrected count) * exp(x_bg).
#
# Checked here: the probability that an empty site is decoded as each barcode, against brute-force
# enumeration and against simulation; the objective's gradient, against finite differences, for both kinds
# of true count and with and without read counts; and the shape of what misread.qc() returns.

library(flipFISH)

# ---- fixture: the 14 weight-4 codewords of the extended Hamming [8,4,4] code ------------------------------

G <- cbind(diag(4), matrix(c(0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0), 4, byrow = TRUE))
words <- t(sapply(0:15, function(i) (as.integer(intToBits(i))[1:4] %*% G) %% 2))
cb_mat <- words[rowSums(words) == 4, ]
storage.mode(cb_mat) <- "integer"
rownames(cb_mat) <- c(paste0("gene", 1:10), paste0("Blank", 1:4))

n_bits    <- ncol(cb_mat)
n_corr    <- n_bits * (n_bits - 1) / 2
n_fr      <- 2 * n_bits + 2 * n_corr
maxHam    <- 1L
n_forks   <- 1L

# gene10 has a count far below what misreads and background supply
counts <- c(9000, 7000, 5000, 4000, 3000, 2500, 2000, 1500, 1000, 2, 60, 50, 45, 40)
bc_counts <- cbind(rates = counts / 100, variance = counts / 50 + 1, counts = counts)
rownames(bc_counts) <- rownames(cb_mat)
bc_counts_erc <- cbind(bc_counts, counts_uncorrected = round(counts * 0.7))

set.seed(2)
FR0 <- c(
  rep(0.03, n_bits) + runif(n_bits, -0.005, 0.005),
  rep(0.05, n_bits) + runif(n_bits, -0.01,  0.01),
  runif(n_corr, -0.1, 0.1),
  runif(n_corr, -0.1, 0.1)
)
zero_counts <- rep(0L, nrow(cb_mat))

# ---- probability that an empty site is decoded as each barcode ---------------------------------------------

test_that("expected background matches brute-force enumeration when flips are independent", {
  FR_ind <- c(FR0[1:(2 * n_bits)], rep(0, 2 * n_corr))
  p01    <- FR_ind[n_bits + seq_len(n_bits)]
  # Every one of the 2^8 reads of the zero word, its probability, and the barcode it is corrected to:
  # the nearest barcode within maxHam flips, provided exactly one barcode is nearest
  reads  <- as.matrix(expand.grid(rep(list(0:1), n_bits)))
  p_read <- apply(reads, 1, function(r) prod(ifelse(r == 1, p01, 1 - p01)))
  decode <- apply(reads, 1, function(r) {
    d <- colSums(t(cb_mat) != r)
    if (min(d) > maxHam || sum(d == min(d)) != 1) return(NA_integer_)
    which.min(d)
  })
  exact  <- apply(reads, 1, function(r) {
    hit <- which(colSums(t(cb_mat) != r) == 0)
    if (length(hit) == 1) hit else NA_integer_
  })
  A0 <- sapply(seq_len(nrow(cb_mat)), function(b) sum(p_read[!is.na(decode) & decode == b]))
  R0 <- sapply(seq_len(nrow(cb_mat)), function(b) sum(p_read[!is.na(exact) & exact == b]))
  k_empty <- 1e5
  e <- flipFISH:::mQC_expected_at(FR_ind, zero_counts, cb_mat, maxHam, n_forks, 8L, k_empty)
  expect_equal(colnames(e), c("erc", "ecc", "ehc", "ebc"))
  expect_equal(unname(e[, "ebc"]), k_empty * A0, tolerance = 1e-10)
  expect_equal(unname(e[, "ecc"]), k_empty * A0, tolerance = 1e-10)
  expect_equal(unname(e[, "erc"]), k_empty * R0, tolerance = 1e-10)
  expect_true(all(e[, "ehc"] == 0))
})

test_that("with no empty sites the forward model is unchanged", {
  tc <- as.integer(counts); tc[11:14] <- 0L
  e0 <- flipFISH:::mQC_expected_at(FR0, tc, cb_mat, maxHam, n_forks, 8L)
  e1 <- flipFISH:::mQC_expected_at(FR0, tc, cb_mat, maxHam, n_forks, 8L, 0)
  expect_equal(colnames(e0), c("erc", "ecc", "ehc"))
  expect_identical(e0, e1)
})

test_that("simulated empty sites give the expected background, with correlated flips", {
  k_empty <- 2e6L
  e <- flipFISH:::mQC_expected_at(FR0, zero_counts, cb_mat, maxHam, n_forks, 8L, k_empty)
  o <- flipFISH:::mQC_simulate_at(FR0, zero_counts, cb_mat, maxHam, n_forks, 11L, FALSE, k_empty)
  expect_equal(colnames(o), c("orc", "occ", "ohc", "obc"))
  expect_true(all(o[, "ohc"] == 0))
  expect_identical(o[, "occ"], o[, "obc"])
  # Poisson-scale agreement, barcode by barcode: |observed - expected| within 5 standard deviations
  expect_true(all(abs(o[, "obc"] - e[, "ebc"]) < 5 * sqrt(e[, "ebc"]) + 1))
  expect_true(all(abs(o[, "orc"] - e[, "erc"]) < 5 * sqrt(e[, "erc"]) + 1))
  expect_true(sum(e[, "ebc"]) > 1000) # the comparison is not vacuous
})

test_that("a negative number of empty sites is refused", {
  expect_error(flipFISH:::mQC_expected_at(FR0, zero_counts, cb_mat, maxHam, n_forks, 8L, -1), "non-negative")
  expect_error(flipFISH:::mQC_simulate_at(FR0, zero_counts, cb_mat, maxHam, n_forks, 1L, FALSE, -1L), "non-negative")
})

test_that("empty sites simulated as dichotomized Gaussians give the expected background when flips are independent", {
  # With no correlations, thresholded independent Gaussians are independent Bernoulli flips, so the two
  # noise models agree exactly and the conditional probability model's expectation applies to both
  FR_ind  <- c(FR0[1:(2 * n_bits)], rep(0, 2 * n_corr))
  k_empty <- 2e6L
  e <- flipFISH:::mQC_expected_at(FR_ind, zero_counts, cb_mat, maxHam, n_forks, 8L, k_empty)
  o <- flipFISH:::mQC_simulate_at(FR_ind, zero_counts, cb_mat, maxHam, n_forks, 5L, TRUE, k_empty)
  expect_equal(colnames(o), c("orc", "occ", "ohc", "obc"))
  expect_true(all(o[, "ohc"] == 0))
  expect_identical(o[, "occ"], o[, "obc"])
  expect_true(all(abs(o[, "obc"] - e[, "ebc"]) < 5 * sqrt(e[, "ebc"]) + 1))
  expect_true(all(abs(o[, "orc"] - e[, "erc"]) < 5 * sqrt(e[, "erc"]) + 1))
  expect_true(sum(e[, "ebc"]) > 1000)
})

# ---- gradient of the objective ------------------------------------------------------------------------------

# x_bg chosen so that the expected background is a sizeable part of the blank counts
x_bg0 <- log(4)
X0    <- c(FR0, x_bg0)
w     <- list(blank = 10, prior = 0.5, dispersion = 0.5)

msle_at <- function(X, counts_mat, weights, fitted, max_flips = 5L) {
  val <- NULL
  capture.output(val <- flipFISH:::mQC_msle_at(X, counts_mat, cb_mat, maxHam, n_forks, max_flips, list(), weights, 40L, fitted, TRUE))
  val
}
fd_gradient <- function(counts_mat, weights, fitted, eps = 1e-5) {
  sapply(seq_along(X0), function(k) {
    Xp <- X0; Xp[k] <- Xp[k] + eps
    Xm <- X0; Xm[k] <- Xm[k] - eps
    (msle_at(Xp, counts_mat, weights, fitted) - msle_at(Xm, counts_mat, weights, fitted)) / (2 * eps)
  })
}
analytic_gradient <- function(counts_mat, weights, fitted, max_flips = 5L) {
  g <- NULL
  capture.output(g <- flipFISH:::mQC_msle_grad_at(X0, counts_mat, cb_mat, maxHam, n_forks, max_flips, list(), weights, 40L, fitted, TRUE))
  g
}
expect_gradient_matches <- function(counts_mat, weights, fitted) {
  ga <- analytic_gradient(counts_mat, weights, fitted)
  gf <- fd_gradient(counts_mat, weights, fitted)
  expect_equal(attr(ga, "value"), msle_at(X0, counts_mat, weights, fitted), tolerance = 1e-12)
  expect_equal(as.numeric(ga), gf, tolerance = 1e-5)
  # the derivative with respect to the number of empty sites is not vacuous
  expect_true(abs(gf[n_fr + 1]) > 1e-6)
}

test_that("the background is a sizeable part of the blank counts in this fixture", {
  tc <- as.integer(counts); tc[11:14] <- 0L
  k_empty <- sum(counts) * exp(x_bg0)
  e <- flipFISH:::mQC_expected_at(FR0, tc, cb_mat, maxHam, n_forks, 5L, k_empty)
  share <- e[11:14, "ebc"] / counts[11:14]
  expect_true(all(share > 0.1 & share < 2))
})

test_that("gradient matches finite differences: scaled true counts", {
  expect_gradient_matches(bc_counts, w, FALSE)
})
test_that("gradient matches finite differences: scaled true counts, with read counts", {
  expect_gradient_matches(bc_counts_erc, c(w, erc = 1), FALSE)
})
test_that("gradient matches finite differences: fitted true counts", {
  expect_gradient_matches(bc_counts, w, TRUE)
})
test_that("gradient matches finite differences: fitted true counts, with read counts", {
  expect_gradient_matches(bc_counts_erc, c(w, erc = 1), TRUE)
})
test_that("gradient matches finite differences: no penalties, blank weight 1", {
  expect_gradient_matches(bc_counts, list(), TRUE)
  expect_gradient_matches(bc_counts, list(), FALSE)
})

test_that("a vanishing number of empty sites reproduces the fit without them (fitted true counts)", {
  off <- NULL
  capture.output(off <- flipFISH:::mQC_msle_at(FR0, bc_counts, cb_mat, maxHam, n_forks, 5L, list(), w, 40L, TRUE, FALSE))
  expect_equal(msle_at(c(FR0, -30), bc_counts, w, TRUE), off, tolerance = 1e-9)
})

test_that("the parameter vector must carry x_bg exactly when empty sites are modeled", {
  expect_error(capture.output(flipFISH:::mQC_msle_at(FR0, bc_counts, cb_mat, maxHam, n_forks, 5L, list(), w, 40L, TRUE, TRUE)))
  expect_error(capture.output(flipFISH:::mQC_msle_at(X0,  bc_counts, cb_mat, maxHam, n_forks, 5L, list(), w, 40L, TRUE, FALSE)))
})

# ---- misread.qc() -------------------------------------------------------------------------------------------

test_that("misread.qc returns the background table and the number of empty sites", {
  for (fitted in c(FALSE, TRUE)) {
    qc <- misread.qc(
      as.data.frame(bc_counts), as.data.frame(cb_mat), maxHam = 1, max_flips = 5, maxeval = 30,
      weights = w, fitted_true_counts = fitted, empty_sites = TRUE, verbose = FALSE
    )
    expect_true(is.numeric(qc$empty_sites) && length(qc$empty_sites) == 1 && is.finite(qc$empty_sites) && qc$empty_sites > 0)
    expect_equal(colnames(qc$background), c("ebc", "background_share", "misread_share"))
    expect_equal(rownames(qc$background), rownames(cb_mat))
    expect_true(all(qc$background$ebc >= 0))
    expect_equal(length(qc$fliprates), n_fr)
    ok <- qc$erctc_plus$ecc > 0
    expect_equal((qc$erctc_plus$PPV + qc$background$background_share + qc$background$misread_share)[ok], rep(1, sum(ok)), tolerance = 1e-8)
    expect_true(all(qc$background$misread_share[ok] > -1e-8))
    # blanks have no hits: everything expected on them is misreads or background
    expect_true(all(qc$erctc_plus$ehc[11:14] == 0))
    ci_ok <- !is.na(qc$erctc_plus$PPV_lower)
    expect_true(all(qc$erctc_plus$PPV_lower[ci_ok] <= qc$erctc_plus$PPV[ci_ok] + 1e-12))
    expect_true(all(qc$erctc_plus$PPV_upper[ci_ok] >= qc$erctc_plus$PPV[ci_ok] - 1e-12))
  }
})

test_that("empty sites are modeled by default", {
  qc <- misread.qc(as.data.frame(bc_counts), as.data.frame(cb_mat), maxHam = 1, max_flips = 5, maxeval = 5, verbose = FALSE)
  expect_false(is.null(qc$background))
  expect_true(qc$empty_sites > 0)
})

test_that("max_flips = 0 (no limit) gives the same fit and intervals as max_flips = N_bits", {
  for (fitted in c(FALSE, TRUE)) {
    fit <- function(mf) misread.qc(
      as.data.frame(bc_counts), as.data.frame(cb_mat), maxHam = 1, max_flips = mf, maxeval = 10,
      fitted_true_counts = fitted, verbose = FALSE
    )
    q0 <- fit(0); qn <- fit(n_bits)
    expect_equal(q0$erctc_plus, qn$erctc_plus, tolerance = 1e-10)
  }
})

test_that("misread.qc without empty sites returns neither", {
  qc <- misread.qc(as.data.frame(bc_counts), as.data.frame(cb_mat), maxHam = 1, max_flips = 5, maxeval = 5, empty_sites = FALSE, verbose = FALSE)
  expect_null(qc$background)
  expect_null(qc$empty_sites)
  expect_null(qc$ebc)
})

# ---- sim.benchmark() ----------------------------------------------------------------------------------------

test_that("sim.benchmark simulates stipulated empty sites and reports the fit's background", {
  bm <- sim.benchmark(
    as.data.frame(bc_counts), as.data.frame(cb_mat), n_sims = 2, maxHam = 1, max_flips = 8, maxeval = 20,
    weights = w, fitted_true_counts = TRUE, stip_empty_sites = 5e4, verbose = FALSE
  )
  expect_equal(bm$empty_sites_stip, 5e4)
  expect_true(sum(bm$ebc_exp) > 100)
  # simulated background agrees with its expectation, and is part of the simulated corrected counts
  expect_true(all(abs(colMeans(bm$obc_sim) - bm$ebc_exp) < 5 * sqrt(bm$ebc_exp / 2) + 1))
  expect_true(all(bm$occ_sim >= bm$obc_sim))
  # blanks: no hits, and their expected corrected count includes their expected background
  expect_true(all(bm$ehc_exp[11:14] == 0))
  expect_true(all(bm$ecc_exp[11:14] >= bm$ebc_exp[11:14]))
  expect_equal(dim(bm$ebc_est), c(2L, nrow(cb_mat)))
  expect_true(all(is.finite(bm$empty_sites_est)) && all(bm$empty_sites_est > 0))
  expect_true(all(is.finite(bm$msle_stip)) && all(is.finite(bm$msle_est)))
  expect_equal(ncol(bm$fr__est), n_fr)
})

test_that("sim.benchmark with no empty sites, and a fit which does not model them, is as before", {
  bm <- sim.benchmark(
    as.data.frame(bc_counts), as.data.frame(cb_mat), n_sims = 1, maxHam = 1, max_flips = 5, maxeval = 5,
    weights = w, empty_sites = FALSE, stip_empty_sites = 0, verbose = FALSE
  )
  expect_equal(bm$empty_sites_stip, 0)
  expect_true(all(bm$ebc_exp == 0) && all(bm$obc_sim == 0))
  expect_true(all(is.na(bm$ebc_est)) && all(is.na(bm$empty_sites_est)))
  expect_error(sim.benchmark(as.data.frame(bc_counts), as.data.frame(cb_mat), stip_empty_sites = -1, verbose = FALSE))
})

# ---- misread.qc.DG() ----------------------------------------------------------------------------------------

test_that("misread.qc.DG walks the number of empty sites and returns the background table", {
  dg <- function(...) misread.qc.DG(
    as.data.frame(bc_counts), as.data.frame(cb_mat), maxHam = 1, n_forks = 1, N_cells = 100,
    FR_search = 4, burnin = 4, resamples = 8, max_calls_per_step = 3, max_step_size = 0.02,
    fliprate_priors = list(sd10 = 0.05, sd01 = 0.1), verbose = FALSE, ...
  )
  qc <- dg()
  expect_true(is.numeric(qc$empty_sites) && length(qc$empty_sites) == 1 && is.finite(qc$empty_sites) && qc$empty_sites > 0)
  expect_equal(length(qc$empty_sites_by_step), 16L)
  expect_true(length(unique(qc$empty_sites_by_step)) > 1) # the number is being walked
  expect_equal(colnames(qc$background), c("ebc", "background_share", "misread_share"))
  expect_equal(rownames(qc$background), rownames(cb_mat))
  expect_true(all(qc$background$ebc >= 0))
  expect_true(all(qc$background$ebc <= qc$erctc_plus$ecc + 1e-8))
  expect_equal(length(qc$fliprates), n_fr)
  # the same seed gives the same walk
  expect_identical(dg()$empty_sites_by_step, qc$empty_sites_by_step)
  # without empty sites nothing about background is returned
  qc0 <- dg(empty_sites = FALSE)
  expect_null(qc0$background)
  expect_null(qc0$empty_sites)
})

test_that("by default sim.benchmark sets the number of empty sites so that blanks total what was observed", {
  blanks <- 11:14
  bm <- sim.benchmark(
    as.data.frame(bc_counts), as.data.frame(cb_mat), n_sims = 1, maxHam = 1, max_flips = 8, maxeval = 5,
    weights = w, verbose = FALSE
  )
  expect_true(bm$empty_sites_stip > 0)
  # expected blank total (misreads plus background) equals the observed one, up to rounding the number of sites
  expect_equal(sum(bm$ecc_exp[blanks]), sum(counts[blanks]), tolerance = 0.01)
  expect_true(sum(bm$ebc_exp[blanks]) > 0)
  # where misreads alone already exceed the observed blank total, no empty sites are simulated
  low <- bc_counts; low[blanks, "counts"] <- 0; low[blanks, "rates"] <- 0
  bm0 <- sim.benchmark(
    as.data.frame(low), as.data.frame(cb_mat), n_sims = 1, maxHam = 1, max_flips = 8, maxeval = 5,
    weights = w, verbose = FALSE
  )
  expect_equal(bm0$empty_sites_stip, 0)
  expect_true(all(bm0$obc_sim == 0))
})
