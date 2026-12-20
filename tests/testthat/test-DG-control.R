# File written by Claude Fable 5.2

# Tests for the optional switches of misread.qc.DG() (its `control` argument, December 2026): fitted true counts
# by iteration, and the msle weighted and normalised as misread.qc() does it. Since version 1.2 these are the
# defaults; `control = list(legacy = TRUE)` gives the earlier walk. A test below checks that the defaults
# reproduce the paper's explicit settings.

library(flipFISH)

# The 14 weight-4 codewords of the extended Hamming [8,4,4] code: ten genes and four blanks
G <- cbind(diag(4), matrix(c(0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0), 4, byrow = TRUE))
words <- t(sapply(0:15, function(i) (as.integer(intToBits(i))[1:4] %*% G) %% 2))
cb <- words[rowSums(words) == 4, ]
storage.mode(cb) <- "integer"
rownames(cb) <- c(paste0("gene", 1:10), paste0("Blank", 1:4))
counts <- c(9000, 7000, 5000, 4000, 3000, 2500, 2000, 1500, 1000, 40, 60, 50, 45, 40)   # gene10 at the level of the blanks
X <- cbind(rates = counts / 100, variance = counts / 50 + 1, counts = counts)
rownames(X) <- rownames(cb)
FR <- c(rep(0.08, 8), rep(0.04, 8), rep(0, 2 * 28))                                      # independent flips
eval_at <- function(fitted, iters = 3L, cp = TRUE) flipFISH:::mQC_DG_objective_at(FR, X, cb, 1L, 1L, 400L, 3e4, 10, fitted, iters, cp, 11L, 22L)

test_that("fitted true counts bring simulated gene counts onto observed counts", {
  scaled <- eval_at(FALSE); fitted <- eval_at(TRUE)
  big <- 1:9                                                                             # the well-expressed genes
  err <- function(r) median(abs(log((r$corrected[big] + 1) / (r$observed[big] + 1))))
  expect_lt(err(fitted), err(scaled))
  expect_lt(err(fitted), 0.05)
  expect_true(all(fitted$true[11:14] == 0))                                              # blanks have no true spots
  expect_true(all(is.finite(fitted$msle_data), is.finite(scaled$msle_data)))
  # the same seeds give the same answer; more iterations change little once converged
  expect_identical(eval_at(TRUE)$corrected, fitted$corrected)
  expect_lt(abs(eval_at(TRUE, 6L)$msle_data - fitted$msle_data), 0.05)
})

test_that("the two normalisations of the msle differ only as documented", {
  a <- eval_at(FALSE, cp = TRUE); b <- eval_at(FALSE, cp = FALSE)
  expect_identical(a$corrected, b$corrected)                                             # same simulation either way
  le2 <- log((a$corrected + 1) / (a$observed + 1))^2
  expect_equal(a$msle_data, (sum(le2[1:10]) + 10 * sum(le2[11:14])) / (10 + 10 * 4), tolerance = 1e-10)
})

test_that("misread.qc.DG runs with the control switches and returns the data term by step", {
  res <- misread.qc.DG(
    as.data.frame(X), as.data.frame(cb), maxHam = 1, n_forks = 1, N_cells = 100, FR_search = 2, burnin = 2, resamples = 3,
    n_tracker_updates = 0, max_calls_per_step = 5, verbose = FALSE, weights = list(max_blank = 10, min_blank = 10),
    control = list(fitted_true_counts = TRUE, n_true_count_iter = 2, cp_objective = TRUE)
  )
  expect_length(res$msle_data, 7)
  expect_true(all(is.finite(res$msle_data)))
  expect_true(all(res$msle_data <= res$msle + 1e-12))                                    # penalties, when any, only add
})

test_that("the search switches run, and temperatures follow the measured noise without being raised", {
  res <- misread.qc.DG(
    as.data.frame(X), as.data.frame(cb), maxHam = 1, n_forks = 1, N_cells = 100, FR_search = 4, burnin = 6, resamples = 4,
    n_tracker_updates = 3, max_step_size = 0.01, min_step_size_divider = 5, verbose = FALSE, weights = list(max_blank = 10, min_blank = 10),
    control = list(legacy = TRUE, fitted_true_counts = TRUE, n_true_count_iter = 1, cp_objective = TRUE, shared_seed = TRUE, noise_temperature = TRUE,
                   n_noise_sims = 4, adapt_temperature = FALSE, burnin_from_search = TRUE, bg_step_factor = 1)
  )
  expect_true(all(is.finite(res$noise_sd)) && all(res$noise_sd > 0))
  tt <- res$temperature_by_step
  expect_equal(tt[1], 5 * res$noise_sd[1]); expect_equal(tt[4], 0.5 * res$noise_sd[1])       # search phase
  expect_equal(tt[5], 5 * res$noise_sd[2]); expect_equal(tt[14], 0.5 * res$noise_sd[2])      # burn-in, then held
  expect_true(all(diff(tt[1:4]) < 0) && all(diff(tt[5:10]) < 0) && all(abs(diff(tt[10:14])) < 1e-12)) # never raised
  expect_true(all(is.finite(res$msle_data)))
  expect_true(all(is.finite(res$erctc_plus$PPV[1:9])))
})

test_that("burn-in can cool to a set temperature and resampling be held at the prior's temperature", {
  res <- misread.qc.DG(
    as.data.frame(X), as.data.frame(cb), maxHam = 1, n_forks = 1, N_cells = 100, FR_search = 4, burnin = 6, resamples = 4,
    n_tracker_updates = 3, max_step_size = 0.01, min_step_size_divider = 5, max_calls_per_step = 5, verbose = FALSE,
    weights = list(prior = 0.5, dispersion = 0.5, max_blank = 10, min_blank = 10),
    control = list(legacy = TRUE, fitted_true_counts = TRUE, n_true_count_iter = 1, cp_objective = TRUE, shared_seed = TRUE, noise_temperature = TRUE,
                   n_noise_sims = 4, adapt_temperature = FALSE, burnin_from_search = TRUE, bg_step_factor = 1,
                   temp_log_ramp = TRUE, burnin_temp_end = 1e-5, resample_temp_prior = TRUE)
  )
  tt <- res$temperature_by_step; n_par <- 2 * 8 + 2 * choose(8, 2)
  expect_equal(tt[5], 5 * res$noise_sd[2]); expect_equal(tt[10], 1e-5)
  expect_equal(diff(log(tt[5:10])), rep(log(1e-5 / tt[5]) / 5, 5))   # geometric
  expect_equal(tt[11:14], rep(2 * 0.5 / n_par, 4))
})

test_that("a fixed share of the parameters can be proposed, with burn-in means free", {
  args <- list(as.data.frame(X), as.data.frame(cb), maxHam = 1, n_forks = 1, N_cells = 100, FR_search = 3, burnin = 4, resamples = 3,
               n_tracker_updates = 0, max_calls_per_step = 3, verbose = FALSE, seed = 5)
  r0 <- do.call(misread.qc.DG, c(args, list(control = list(legacy = TRUE))))
  r1 <- do.call(misread.qc.DG, c(args, list(control = list(legacy = TRUE, move_fraction = 0.25, hold_burnin_means = FALSE))))
  expect_true(all(is.finite(r1$msle)))
  expect_false(isTRUE(all.equal(r0$fliprates, r1$fliprates)))
  expect_gt(sd(r1$rate10_mean_by_step[4:7]), 0)   # burn-in means free to move
})

test_that("the default walk is the paper's, and legacy gives the earlier one", {
  args <- list(as.data.frame(X), as.data.frame(cb), maxHam = 1, n_forks = 1, N_cells = 100, FR_search = 10, burnin = 10, resamples = 10, max_calls_per_step = 5, verbose = FALSE, seed = 7)
  d <- do.call(misread.qc.DG, args)
  e <- do.call(misread.qc.DG, c(args, list(max_step_size = 0.01, min_step_size_divider = 5,
    fliprate_priors = list(sdcorr = 0.02, sd_round = 0.02, sd_channel = 0.01, sd_other = 0.001), weights = list(prior = 0.5, dispersion = 0.5, max_blank = 10, min_blank = 10),
    control = list(legacy = TRUE, fitted_true_counts = TRUE, n_true_count_iter = 3, cp_objective = TRUE, shared_seed = TRUE, noise_temperature = TRUE, temp_start_mult = 5, temp_end_mult = 0.5,
                   n_noise_sims = 10, adapt_temperature = FALSE, adapt_every = 10, burnin_from_search = TRUE, bg_step_factor = 1, temp_log_ramp = TRUE, burnin_temp_end = 0.02 / 72,
                   resample_temp_prior = TRUE, move_fraction = 0.1, hold_burnin_means = FALSE, count_rejections = TRUE))))
  expect_identical(d$fliprates, e$fliprates); expect_identical(d$msle_data, e$msle_data)
  n_par <- 8 * 9
  expect_equal(d$temperature_by_step[20], 0.02 / n_par); expect_equal(d$temperature_by_step[21:30], rep(2 * 0.5 / n_par, 10))
  l <- do.call(misread.qc.DG, c(args, list(control = list(legacy = TRUE))))
  expect_equal(l$temperature_by_step[1], 0.2); expect_true(all(is.na(l$noise_sd)))
  expect_false(isTRUE(all.equal(d$fliprates, l$fliprates)))
  expect_error(misread.qc.DG(as.data.frame(X), as.data.frame(cb), control = "legacy"), "control must be a list")
})

test_that("resampling records the current point again for each rejected proposal, and is summarized over the records", {
  run <- function(seed, ...) {   # a progress report at every step, so that the proposals made by each step can be read off
    tx <- capture.output(r <- misread.qc.DG(as.data.frame(X), as.data.frame(cb), maxHam = 1, n_forks = 1, N_cells = 100, FR_search = 10, burnin = 20, resamples = 30,
                                            n_tracker_updates = 60, seed = seed, ...))
    r$calls <- rep(NA_integer_, 60)
    r$calls[as.integer(sub("^Step (\\d+) /.*", "\\1", grep("^Step \\d+ /", tx, value = TRUE)))] <- as.integer(sub(".*Calls: ", "", grep("Calls:", tx, value = TRUE)))
    r
  }
  brute <- function(r, steps, times) {   # PPV quantiles over the given steps, each taken the given number of times
    P <- as.matrix(r$PPV_by_step)[rep(steps, times), ]
    unname(t(apply(P, 2, quantile, c(0.025, 0.975), na.rm = TRUE)))
  }
  reported <- function(r) unname(as.matrix(r$erctc_plus[colnames(r$PPV_by_step), c("PPV_lower", "PPV_upper")]))
  for (seed in 1:2) {
    r <- run(seed); n <- r$records_by_step
    expect_length(n, 60); expect_true(all(n[1:30] == 1)); expect_gt(sum(n[31:60]), 30)
    expect_false(anyNA(r$calls))
    expect_equal(n[31:59], diff(r$calls)[31:59])                                         # one record per proposal, from the first accepted in resampling
    expect_equal(n[60], 1)                                                               # the walk ends with its last accepted proposal
    expect_equal(reported(r), brute(r, 31:60, n[31:60]), tolerance = 1e-8)
    o <- run(seed, control = list(count_rejections = FALSE))                             # versions 1.2 and 1.3: every accepted step once, from the last of burn-in
    expect_true(all(o$records_by_step == 1))
    expect_equal(reported(o), brute(o, 30:60, 1), tolerance = 1e-8)
    expect_identical(o$msle_data[1:10], r$msle_data[1:10])                               # the search is the same; the walks can part at the first proposal of burn-in
  }
})

test_that("the default weights of misread.qc are those of the standard fit", {
  a <- misread.qc(as.data.frame(X), as.data.frame(cb), maxHam = 1, n_forks = 1, maxeval = 20, verbose = FALSE)
  b <- misread.qc(as.data.frame(X), as.data.frame(cb), maxHam = 1, n_forks = 1, maxeval = 20, verbose = FALSE, weights = list(blank = 10, prior = 0.5, dispersion = 0.5))
  u <- misread.qc(as.data.frame(X), as.data.frame(cb), maxHam = 1, n_forks = 1, maxeval = 20, verbose = FALSE, weights = list(blank = 1, prior = 0, dispersion = 0))
  expect_identical(a$fliprates, b$fliprates)
  expect_false(isTRUE(all.equal(a$fliprates, u$fliprates)))
  expect_error(misread.qc(as.data.frame(X), as.data.frame(cb), weights = 10), "weights must be a list")
})
