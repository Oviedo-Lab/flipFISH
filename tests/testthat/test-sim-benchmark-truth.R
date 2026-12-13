# File written by Claude Opus 5.5

# sim.benchmark(): where the stipulated truth comes from.
#
# By default (stip_fliprate_priors = list()) the truth is drawn from the fitting prior itself, with or without
# bit_org, so that the benchmark is matched. The structured draw by imaging round and color channel (pairs sharing
# a round: w_round times a random correlation; pairs sharing only a channel: w_channel * channel_rho; all others:
# zero) is made only when stip_fliprate_priors contains use_latent_structure = TRUE. Before 12 December 2026 an
# empty stip_fliprate_priors with bit_org gave the structured draw.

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
bit_org <- data.frame(imagingRound = rep(1:4, each = 2), color = rep(c("a", "b"), 4))

bench <- function(...) sim.benchmark(
  bc_counts, as.data.frame(cb_mat), bit_org = bit_org, n_sims = 1, n_forks = 1, maxHam = 1, max_flips = 4,
  maxeval = 3, verbose = FALSE, ...
)
corr_of <- function(fr) fr[2 * n_bits + seq_len(2 * n_corr)]
truth_seed <- 24680L   # sim.benchmark()'s fixed seed for the stipulated truth (src/main.cpp, test_fr_recovery)

test_that("by default the truth is drawn from the fitting prior, with bit_org (a matched benchmark)", {
  fit_prior <- list(expected10 = 0.08, sd10 = 0.03, sd_other = 0.01)   # third tier free (default 0 from 1.3), to tell the draws apart
  bm        <- bench(fliprate_priors = fit_prior)
  expected  <- flipFISH:::mQC_draw_fr_at(cb_mat, build_corr_priors(bit_org, fit_prior), truth_seed)
  expect_equal(as.numeric(bm$fr_stip), as.numeric(expected))
  # not the structured draw: pairs sharing neither round nor channel are not all exactly zero, and pairs sharing
  # only a channel do not all share one value
  sdp <- build_corr_priors(bit_org, fit_prior)$sdcorr_pairs
  c1  <- corr_of(bm$fr_stip)[seq_len(n_corr)]
  expect_false(all(c1[sdp == 0.01] == 0))
  expect_gt(length(unique(c1[sdp == 0.1])), 1)
})

test_that("the structured truth is drawn only on request", {
  bm  <- bench(stip_fliprate_priors = list(use_latent_structure = TRUE))
  sdp <- build_corr_priors(bit_org, list())$sdcorr_pairs
  c1  <- corr_of(bm$fr_stip)[seq_len(n_corr)]
  expect_true(all(c1[sdp == 0.01] == 0))
  expect_equal(unique(c1[sdp == 0.1]), 0.1 * 0.5)   # w_channel * channel_rho at the defaults
  expect_error(sim.benchmark(bc_counts, as.data.frame(cb_mat), n_sims = 1, n_forks = 1, maxHam = 1, maxeval = 3,
                             stip_fliprate_priors = list(use_latent_structure = TRUE), verbose = FALSE),
               "needs bit_org")
})
