# File written by Claude Fable 5.2

# Tests for the two ways misread.qc() handles true counts:
#   scaled (fitted_true_counts = FALSE): observed count, less background, times one misread-loss scaler, set once
#   fitted (fitted_true_counts = TRUE, the default since December 2026): solved inside every objective evaluation so that each gene's expected
#     corrected count equals its observed count, or set to zero when misreads alone exceed the observed count
#
# With fitted true counts the objective's gradient includes the movement of the true counts with the flip
# rates (an adjoint solve in mQC_msle(), src/main.cpp). That gradient is checked here against central finite
# differences of mQC_msle_at(), with and without the read-count (erc) term.

library(flipFISH)

# ---- fixture: the 14 weight-4 codewords of the extended Hamming [8,4,4] code ------------------------------

G <- cbind(diag(4), matrix(c(0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0), 4, byrow = TRUE))
words <- t(sapply(0:15, function(i) (as.integer(intToBits(i))[1:4] %*% G) %% 2))
cb_mat <- words[rowSums(words) == 4, ]
storage.mode(cb_mat) <- "integer"
rownames(cb_mat) <- c(paste0("gene", 1:10), paste0("Blank", 1:4))

n_bits    <- ncol(cb_mat)
n_corr    <- n_bits * (n_bits - 1) / 2
maxHam    <- 1L
n_forks   <- 1L
max_flips <- 4L

# gene10 has a count far below what misreads from the other genes supply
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
w <- list(blank = 10, prior = 0.5, dispersion = 0.5)

# Both helpers print one progress line per call; capture it so the test log stays readable
msle_at <- function(FR, counts_mat, weights, fitted) {
  val <- NULL
  capture.output(val <- flipFISH:::mQC_msle_at(FR, counts_mat, cb_mat, maxHam, n_forks, max_flips, list(), weights, 40L, fitted))
  val
}
fd_gradient <- function(counts_mat, weights, fitted, eps = 1e-5) {
  sapply(seq_along(FR0), function(k) {
    FRp <- FR0; FRp[k] <- FRp[k] + eps
    FRm <- FR0; FRm[k] <- FRm[k] - eps
    (msle_at(FRp, counts_mat, weights, fitted) - msle_at(FRm, counts_mat, weights, fitted)) / (2 * eps)
  })
}
analytic_gradient <- function(counts_mat, weights, fitted) {
  g <- NULL
  capture.output(g <- flipFISH:::mQC_msle_grad_at(FR0, counts_mat, cb_mat, maxHam, n_forks, max_flips, list(), weights, 40L, fitted))
  g
}

# ---- gradient checks --------------------------------------------------------------------------------------

test_that("objective gradient matches finite differences with scaled true counts", {
  g <- analytic_gradient(bc_counts, w, FALSE)
  expect_equal(attr(g, "value"), msle_at(FR0, bc_counts, w, FALSE))
  expect_equal(as.numeric(g), fd_gradient(bc_counts, w, FALSE), tolerance = 1e-5)
})

test_that("objective gradient matches finite differences with fitted true counts", {
  g <- analytic_gradient(bc_counts, w, TRUE)
  expect_equal(attr(g, "value"), msle_at(FR0, bc_counts, w, TRUE))
  expect_equal(as.numeric(g), fd_gradient(bc_counts, w, TRUE), tolerance = 1e-5)
})

test_that("objective gradient matches finite differences with fitted true counts and the read-count term", {
  w_erc <- c(w, list(erc = 0.5))
  g <- analytic_gradient(bc_counts_erc, w_erc, TRUE)
  expect_equal(as.numeric(g), fd_gradient(bc_counts_erc, w_erc, TRUE), tolerance = 1e-5)
  # the read-count term changes the objective
  expect_false(isTRUE(all.equal(attr(g, "value"), attr(analytic_gradient(bc_counts, w, TRUE), "value"))))
})

# ---- fits -------------------------------------------------------------------------------------------------

STdata <- as.data.frame(bc_counts)
fit <- function(...) misread.qc(STdata, cb_mat, n_forks = 1, max_flips = max_flips, maxHam = maxHam, maxeval = 60, weights = w, verbose = FALSE, ...)

test_that("fitted true counts are the default; scaled true counts are proportional to observed counts less background", {
  qc_default <- fit()
  qc_fitted  <- fit(fitted_true_counts = TRUE)
  qc_scaled  <- fit(fitted_true_counts = FALSE)
  expect_identical(qc_default$erctc_plus, qc_fitted$erctc_plus)
  expect_false(isTRUE(all.equal(qc_default$erctc_plus$PPV, qc_scaled$erctc_plus$PPV)))
  expect_true(isTRUE(formals(misread.qc)$fitted_true_counts) && isTRUE(formals(sim.benchmark)$fitted_true_counts))
  # Without empty sites: one factor times the observed count (rounded to whole spots)
  s        <- fit(fitted_true_counts = FALSE, empty_sites = FALSE)$STdata
  is_blank <- grepl("Blank", s$species)
  expect_true(all(s$count_true[is_blank] == 0))
  big   <- !is_blank & s$count_observed >= 1000
  ratio <- s$count_true[big] / s$count_observed[big]
  expect_lt(diff(range(ratio)), 0.01)
  # With empty sites (the default): the same factor times the observed count less the expected background,
  # floored at zero
  s2 <- qc_scaled$STdata
  bg <- qc_scaled$background$ebc
  expect_true(all(s2$count_true[is_blank] == 0))
  ratio2 <- s2$count_true[big] / (s2$count_observed[big] - bg[big])
  expect_lt(diff(range(ratio2)), 1e-8)
  expect_equal(mean(ratio2), mean(ratio), tolerance = 0.01)
  floored <- !is_blank & s2$count_observed <= bg
  expect_true(all(s2$count_true[floored] == 0))
})

test_that("fitted true counts reproduce the observed gene counts or are zero", {
  qc       <- fit(fitted_true_counts = TRUE)
  s        <- qc$STdata
  e        <- qc$erctc_plus
  is_blank <- grepl("Blank", s$species)
  expect_true(all(s$count_true[is_blank] == 0))
  expect_true(all(s$count_true >= 0))
  positive <- !is_blank & s$count_true > 0
  expect_equal(e$ecc[positive], as.numeric(s$count_observed[positive]), tolerance = 1e-6)
  pinned <- !is_blank & s$count_true == 0
  expect_true(all(e$ecc[pinned] >= s$count_observed[pinned]))
  expect_true(all(e$PPV[pinned] == 0))
  # gene10's two spots are covered by misreads from the other genes
  expect_true(pinned[s$species == "gene10"])
  expect_true(all(e$PPV[!is_blank] >= 0 & e$PPV[!is_blank] <= 1))
  expect_true(all(e$PPV_lower <= e$PPV + 1e-12 & e$PPV_upper >= e$PPV - 1e-12, na.rm = TRUE))
})

test_that("sim.benchmark runs with fitted true counts", {
  bm <- sim.benchmark(STdata, cb_mat, n_sims = 1, n_forks = 1, max_flips = max_flips, maxHam = maxHam, maxeval = 20, weights = w, fitted_true_counts = TRUE, verbose = FALSE)
  expect_true(all(is.finite(bm$msle_est)))
  expect_true(all(is.finite(bm$msle_stip)))
})

# ---- sim.benchmark: independent draw of the truth, and barcodes with no observed spots ----------------------

test_that("sim.benchmark's stipulated truth is not the draw behind the scaling factor", {
  # The scaled true counts of a fit are the observed counts times a factor computed from flip rates drawn from
  # the prior. If sim.benchmark drew its truth from the same prior with the same seed, that factor would be the
  # one implied by the stipulated truth itself.
  bm <- sim.benchmark(STdata, cb_mat, n_sims = 1, n_forks = 1, max_flips = max_flips, maxHam = maxHam, maxeval = 5, weights = w, fitted_true_counts = FALSE, verbose = FALSE)
  qc <- fit(fitted_true_counts = FALSE)
  s  <- qc$STdata
  is_blank      <- grepl("Blank", s$species)
  big           <- !is_blank & s$count_observed >= 1000
  factor_fit    <- mean(s$count_true[big] / s$count_observed[big])
  cb_sorted     <- cb_mat[s$species, ]
  true_counts   <- as.integer(ifelse(is_blank, 0, s$count_observed))
  expected      <- flipFISH:::mQC_expected_at(unname(bm$fr_stip), true_counts, cb_sorted, maxHam, n_forks, max_flips)
  factor_truth  <- sum(true_counts) / sum(expected[, "ecc"])
  expect_gt(abs(factor_truth - factor_fit) / factor_fit, 1e-3)
})

test_that("a barcode with no observed spots is handled", {
  STdata0 <- STdata
  STdata0["gene10", c("rates", "counts")] <- 0
  bm <- sim.benchmark(STdata0, cb_mat, n_sims = 2, n_forks = 1, max_flips = max_flips, maxHam = maxHam, maxeval = 10, weights = w, verbose = FALSE)
  expect_true(all(is.finite(bm$msle_est)))
  expect_true(all(is.finite(bm$PPV_est[, colSums(bm$occ_sim) > 0])))
  qc <- misread.qc(STdata0, cb_mat, n_forks = 1, max_flips = max_flips, maxHam = maxHam, maxeval = 10, weights = w, verbose = FALSE)
  expect_true(all(is.finite(qc$STdata$barcode_rate)))
  qc_dg <- misread.qc.DG(
    STdata0, cb_mat, n_forks = 1, maxHam = maxHam, N_cells = 50, FR_search = 2, burnin = 2, resamples = 4,
    max_calls_per_step = 3, n_tracker_updates = 1, verbose = FALSE
  )
  expect_true(all(is.finite(qc_dg$fliprates)))
})

test_that("missing or negative summary statistics are refused", {
  bad <- STdata; bad["gene3", "counts"] <- NA
  expect_error(fit_bad <- misread.qc(bad, cb_mat, n_forks = 1, maxHam = maxHam, verbose = FALSE), "missing, non-finite, or negative")
  bad <- STdata; bad["gene3", "rates"] <- -1
  expect_error(sim.benchmark(bad, cb_mat, n_sims = 1, n_forks = 1, maxHam = maxHam, verbose = FALSE), "missing, non-finite, or negative")
})

# ---- starting point of the optimizer (init_seed) ---------------------------------------------------------

test_that("init_seed changes the optimizer's starting point and nothing else", {
  cb_df  <- as.data.frame(cb_mat)
  st_df  <- as.data.frame(bc_counts)
  fit_at <- function(seed, maxeval, ...) misread.qc(
    st_df, cb_df, n_forks = n_forks, max_flips = max_flips, maxHam = maxHam, maxeval = maxeval,
    weights = w, init_seed = seed, verbose = FALSE, ...
  )
  # The default is the package's fixed seed, so repeated calls agree, as do repeated calls with one seed
  expect_identical(fit_at(NULL, 3)$fliprates, fit_at(NULL, 3)$fliprates)
  expect_identical(fit_at(11, 3)$fliprates,   fit_at(11, 3)$fliprates)
  # A different seed starts the optimizer somewhere else: after a few evaluations the parameters still differ
  expect_false(isTRUE(all.equal(fit_at(NULL, 3)$fliprates, fit_at(11, 3)$fliprates)))
  # The seed does not touch the scaling factor behind scaled true counts, which comes from a separate, fixed
  # draw. Without empty sites the scaled true counts are therefore the same from any starting point; with
  # empty sites they also depend on the fitted background, and so on where the fit has got to.
  expect_identical(fit_at(NULL, 3, empty_sites = FALSE, fitted_true_counts = FALSE)$STdata$count_true, fit_at(11, 3, empty_sites = FALSE, fitted_true_counts = FALSE)$STdata$count_true)
  # Fits from different starting points end up at nearly the same PPV, for both kinds of true count
  for (fitted in c(FALSE, TRUE)) {
    a <- fit_at(NULL, 300, fitted_true_counts = fitted)$erctc_plus$PPV
    b <- fit_at(11,   300, fitted_true_counts = fitted)$erctc_plus$PPV
    expect_lt(max(abs(a - b)[1:10]), 0.02)
  }
  expect_error(fit_at(0, 3),        "init_seed")
  expect_error(fit_at(1.5, 3),      "init_seed")
  expect_error(fit_at(c(1, 2), 3),  "init_seed")
  expect_error(fit_at("a", 3),      "init_seed")
})
