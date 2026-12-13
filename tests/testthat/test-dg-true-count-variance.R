# File written by Claude Opus 5.5

# misread.qc.DG(): the variance of a cell's true rate (audit L10, fixed 12 December 2026). An observed count which
# is Poisson with a gamma-distributed rate, thinned by the decoding rate d, has Var(X) = E[X] + Var(rate) / s^2 for
# s = 1/d, so the gamma variance on the scale of the kernel rate is s^2 (Var(X) - E[X]). Before the fix the observed
# variance was used as it stood. Checked through mQC_DG_objective_at's true counts for one simulated cell, over
# many seeds (no background, scaled true counts).

library(flipFISH)

G <- cbind(diag(4), matrix(c(0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0), 4, byrow = TRUE))
words <- t(sapply(0:15, function(i) (as.integer(intToBits(i))[1:4] %*% G) %% 2))
cb <- words[rowSums(words) == 4, ]
storage.mode(cb) <- "integer"
rownames(cb) <- c(paste0("gene", 1:10), paste0("Blank", 1:4))
nb <- ncol(cb)
FR <- c(rep(0.05, nb), rep(0.02, nb), rep(0, nb * (nb - 1)))   # independent flips
d  <- ppois(1, (0.05 * 4 + 0.02 * 4) / nb * nb)                # the method's decoding rate: maxHam 1, four 1s per barcode

true_counts_gene1 <- function(var1, n = 3000) {
  x <- cbind(rates = c(20, rep(1, 9), rep(0.1, 4)), variance = c(var1, rep(1, 9), rep(0.1, 4)), counts = c(20, rep(1, 9), rep(0.1, 4)))
  rownames(x) <- rownames(cb)
  sapply(seq_len(n), function(s) flipFISH:::mQC_DG_objective_at(FR, x, cb, 1L, 1L, 1L, 0, 10, FALSE, 0L, FALSE, s, s)$true[1])
}

test_that("a gene whose variance equals its mean gets Poisson true counts", {
  k <- true_counts_gene1(20)
  expect_equal(mean(k), 20 / d, tolerance = 0.03)
  expect_equal(var(k) / mean(k), 1, tolerance = 0.1)   # the old rule gave about 2 here
})

test_that("excess variance is carried to the scale of the true rate", {
  k <- true_counts_gene1(20 + 30)
  expect_equal(var(k) - mean(k), 30 / d^2, tolerance = 0.15)
})
