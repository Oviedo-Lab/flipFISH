
# By Mike Barkasi
# GNU GPLv3: https://www.gnu.org/licenses/gpl-3.0.en.html
#   Copyright (c) 2026

# Tests for the forward-model diagnostics mQC_expected_at()/mQC_simulate_at(). When all bit-flip
# correlations are zero, the conditional probability model (misread.qc) and the dichotomized
# Gaussian model (misread.qc.DG) describe the same thing: every bit flips independently at its own
# rate. So, from the same flip rates and the same true counts, the counts simulated under either
# noise model must agree with the conditional probability model's analytically expected counts, up
# to sampling error. Seeds are fixed (the simulators use their own boost::random engine, not R's
# RNG), so these comparisons are deterministic.

codebook <- matrix(c(
  0, 0, 1, 0, 1, 1,
  0, 1, 0, 1, 0, 1,
  1, 0, 0, 1, 1, 0,
  1, 1, 1, 0, 0, 0
), nrow = 4, byrow = TRUE)
rownames(codebook) <- c("Gene1", "Gene2", "Blank1", "Blank2")
storage.mode(codebook) <- "integer"

N_bits      <- ncol(codebook)
corr_free   <- N_bits * (N_bits - 1) / 2
rate10      <- c(0.08, 0.05, 0.10, 0.06, 0.04, 0.09)
rate01      <- c(0.03, 0.06, 0.02, 0.05, 0.07, 0.04)
FR_indep    <- c(rate10, rate01, rep(0, 2 * corr_free))
true_counts <- c(200000L, 300000L, 0L, 0L)
maxHam      <- 1L

test_that("expected counts conserve spots and give blanks no hits", {
  ex <- flipFISH:::mQC_expected_at(FR_indep, true_counts, codebook, maxHam, 1L, 0L)
  expect_equal(colnames(ex), c("erc", "ecc", "ehc"))
  expect_equal(rownames(ex), rownames(codebook))
  expect_true(all(ex[, "erc"] <= ex[, "ecc"] + 1e-9))
  expect_true(all(ex[, "ehc"] <= ex[, "ecc"] + 1e-9))
  expect_equal(unname(ex[3:4, "ehc"]), c(0, 0))
  expect_lte(sum(ex[, "ecc"]), sum(true_counts)) # some spots are undecodable, none are created
  # Exact-match hits have a closed form with independent flips: true count times P(no bit flips)
  p_noflip <- apply(codebook[1:2, ], 1, function(b) prod(1 - ifelse(b == 1, rate10, rate01)))
  blank_misreads <- ex[1:2, "erc"] - true_counts[1:2] * p_noflip
  expect_true(all(blank_misreads >= -1e-6)) # read count = own exact matches + others' exact misreads
})

test_that("both noise models match the expected counts when bit flips are independent", {
  ex <- flipFISH:::mQC_expected_at(FR_indep, true_counts, codebook, maxHam, 1L, 0L)
  for (dg in c(FALSE, TRUE)) {
    sim <- flipFISH:::mQC_simulate_at(FR_indep, true_counts, codebook, maxHam, 1L, 4242L, dg)
    expect_equal(colnames(sim), c("orc", "occ", "ohc"))
    # Counts are sums of independent per-spot outcomes, so sd <= sqrt(expected); allow 5 sd (+1 for tiny counts)
    for (k in 1:3) {
      tol <- 5 * sqrt(ex[, k]) + 1
      expect_true(all(abs(sim[, k] - ex[, k]) <= tol), info = paste("dichotomized_gaussian =", dg, "column", k))
    }
  }
})

test_that("forward-model diagnostics reject malformed input", {
  expect_error(flipFISH:::mQC_expected_at(FR_indep[-1], true_counts, codebook, maxHam, 1L, 0L))
  expect_error(flipFISH:::mQC_simulate_at(FR_indep, true_counts[-1], codebook, maxHam, 1L, 1L, TRUE))
})
