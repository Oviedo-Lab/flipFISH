# File written by Claude Opus 5.5

# Correlations fixed by a prior sd of zero (added 12 December 2026, audit H9). A pair whose prior sd is zero has
# both of its correlations held at expectedcorr in misread.qc() (not drawn, not fitted, not penalized, and adding
# nothing to the interval) and, from 12 December 2026 (version 1.3), in misread.qc.DG() (not drawn and never moved by the walk).
# sd_other = 0 with bit_org, the default from version 1.3, leaves only pairs sharing a round or a channel free;
# sdcorr = 0 without bit_org gives independent flips.

library(flipFISH)

# ---- fixture: the 14 weight-4 codewords of the extended Hamming [8,4,4] code, read 2 bits per round -----------

G <- cbind(diag(4), matrix(c(0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0), 4, byrow = TRUE))
words <- t(sapply(0:15, function(i) (as.integer(intToBits(i))[1:4] %*% G) %% 2))
cb_mat <- words[rowSums(words) == 4, ]
storage.mode(cb_mat) <- "integer"
rownames(cb_mat) <- c(paste0("gene", 1:10), paste0("Blank", 1:4))
n_bits <- ncol(cb_mat)
n_corr <- n_bits * (n_bits - 1) / 2

counts <- c(9000, 7000, 5000, 4000, 3000, 2500, 2000, 1500, 1000, 200, 60, 50, 45, 40)
bc_counts <- data.frame(rates = counts / 100, variance = counts / 50 + 1, counts = counts, row.names = rownames(cb_mat))
# 4 rounds of 2 colors; pairs sharing neither: those across rounds and colors
bit_org <- data.frame(imagingRound = rep(1:4, each = 2), color = rep(c("a", "b"), 4))

fit <- function(...) misread.qc(
  bc_counts, as.data.frame(cb_mat), n_forks = 1, maxHam = 1, max_flips = 4, maxeval = 40,
  weights = list(blank = 10, prior = 0.5, dispersion = 0.5), fitted_true_counts = TRUE, empty_sites = TRUE,
  init_seed = 7L, verbose = FALSE, ...
)
corr_of <- function(fr) as.numeric(fr)[2 * n_bits + seq_len(2 * n_corr)]

test_that("sd_other = 0 holds the pairs sharing neither round nor channel at zero, and fits the rest", {
  sdp <- build_corr_priors(bit_org, list(sd_other = 0))$sdcorr_pairs
  expect_equal(sum(sdp == 0), 12)      # of 28 pairs: 4 share a round, 12 share only a color
  qc  <- fit(bit_org = bit_org, fliprate_priors = list(sd_other = 0))
  cr  <- corr_of(qc$fliprates)
  fixed <- rep(sdp == 0, 2)
  expect_true(all(cr[fixed] == 0))
  expect_true(any(cr[!fixed] != 0))
  ppv <- qc$erctc_plus[, "PPV"]; lo <- qc$erctc_plus[, "PPV_lower"]; up <- qc$erctc_plus[, "PPV_upper"]
  g <- !grepl("Blank", rownames(cb_mat)) & ppv > 0
  expect_true(all(is.finite(lo[g]) & is.finite(up[g]) & lo[g] <= ppv[g] & ppv[g] <= up[g]))
})

test_that("sdcorr = 0 without bit_org gives independent flips", {
  qc <- fit(fliprate_priors = list(sdcorr = 0))
  expect_true(all(corr_of(qc$fliprates) == 0))
  expect_true(all(is.finite(qc$erctc_plus[, "PPV"])))
})

test_that("starting values drawn from such a prior have the fixed pairs at expectedcorr", {
  pri <- build_corr_priors(bit_org, list(sd_other = 0, expectedcorr = 0.02))
  fr  <- flipFISH:::mQC_draw_fr_at(cb_mat, pri, 123L)
  cr  <- corr_of(fr)
  fixed <- rep(pri$sdcorr_pairs == 0, 2)
  expect_true(all(cr[fixed] == 0.02))
  expect_true(all(cr[!fixed] != 0.02))
})

test_that("sd_other = 0 is the default with bit_org", {
  expect_identical(build_corr_priors(bit_org)$sdcorr_pairs, build_corr_priors(bit_org, list(sd_other = 0))$sdcorr_pairs)
  expect_equal(sum(build_corr_priors(bit_org)$sdcorr_pairs == 0), 12)
})

test_that("misread.qc.DG() holds fixed correlations at expectedcorr through the walk", {
  dg <- function(...) misread.qc.DG(bc_counts, as.data.frame(cb_mat), maxHam = 1, n_forks = 1, N_cells = 100, FR_search = 4,
                                    burnin = 4, resamples = 4, n_tracker_updates = 0, max_calls_per_step = 3, verbose = FALSE,
                                    seed = 11, ...)
  sdp   <- build_corr_priors(bit_org)$sdcorr_pairs
  fixed <- rep(sdp == 0, 2)
  r <- dg(bit_org = bit_org)                                   # default: sd_other = 0
  cr <- corr_of(r$fliprates)
  expect_true(all(cr[fixed] == 0))
  expect_true(any(cr[!fixed] != 0))
  expect_true(all(is.finite(r$msle)))
  r2 <- dg(bit_org = bit_org, fliprate_priors = list(expectedcorr = 0.03))
  expect_true(all(corr_of(r2$fliprates)[fixed] == 0.03))
  r3 <- dg(fliprate_priors = list(sdcorr = 0))                 # independent flips
  expect_true(all(corr_of(r3$fliprates) == 0))
})
