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
