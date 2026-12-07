# The prior on flip rates is on one scale in both of its uses. The penalty (fr_prior_penalty) is Gaussian on
# the rate itself. Random draws (optimizer start, scaling factor for scaled true counts, benchmark truth,
# chain start in the DG method) are squares of Gaussians, parameterized so that the drawn rates have the
# stated mean and standard deviation. Before this was fixed the same numbers were used as the center and
# spread of the square root, so drawn rates had mean = expected + sd^2.

test_that("drawn flip rates have the stated mean and standard deviation", {
  for (pr in list(c(0.10, 0.05), c(0.05, 0.025), c(0.01, 0.004), c(0.3, 0.1))) {
    x <- flipFISH:::rate_prior_draw_test(seed = 1L, n = 400000L, mean = pr[1], sd = pr[2])
    expect_true(all(x >= 0 & x < 1))
    expect_equal(mean(x), pr[1], tolerance = 0.01)
    expect_equal(sd(x),   pr[2], tolerance = 0.02)
  }
})

test_that("a standard deviation beyond the square-root Gaussian's limit is drawn as that limit", {
  # widest case: center 0, so rate = mean * chi-square(1), with sd = sqrt(2) * mean
  x <- flipFISH:::rate_prior_draw_test(seed = 2L, n = 400000L, mean = 0.05, sd = 1)
  expect_equal(mean(x), 0.05, tolerance = 0.01)
  expect_equal(sd(x), sqrt(2) * 0.05, tolerance = 0.02)
})

test_that("invalid prior values are refused", {
  expect_error(flipFISH:::rate_prior_draw_test(1L, 5L, 0, 0.1))
  expect_error(flipFISH:::rate_prior_draw_test(1L, 5L, 0.1, -0.1))
})

test_that("a draw of all parameters from the prior is reproducible and has the stated flip-rate means", {
  # 28 bits, as in a MERFISH codebook; only the number of bits matters to the draw
  cb <- matrix(0L, nrow = 2, ncol = 28); cb[1, 1:4] <- 1L; cb[2, 5:8] <- 1L
  rownames(cb) <- c("gene1", "Blank1")
  pri <- list(expected10 = 0.10, expected01 = 0.05, sd10 = 0.05, sd01 = 0.025)
  d1 <- flipFISH:::mQC_draw_fr_at(cb, pri, 7L)
  d2 <- flipFISH:::mQC_draw_fr_at(cb, pri, 7L)
  d3 <- flipFISH:::mQC_draw_fr_at(cb, pri, 8L)
  expect_identical(d1, d2)
  expect_false(identical(d1, d3))
  expect_length(d1, 2 * 28 + 28 * 27)
  draws <- sapply(1:400, function(sd) flipFISH:::mQC_draw_fr_at(cb, pri, sd)[1:56])
  expect_equal(mean(draws[1:28, ]),  0.10, tolerance = 0.03)
  expect_equal(mean(draws[29:56, ]), 0.05, tolerance = 0.03)
  expect_true(all(abs(d1[57:length(d1)]) < 1))
  expect_error(flipFISH:::mQC_draw_fr_at(cb, pri, 0L))
})
