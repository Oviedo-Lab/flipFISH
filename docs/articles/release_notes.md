# Release Notes

## Version 1.4.3 (December 22, 2026)

- **The feasibility penalty has an exact gradient.** The penalty
  (weights\$feasibility) measures how far a fit’s correlations are from
  ones which correlated Gaussian noise could deliver. It now takes the
  difference from the *closest* correlations which any valid correlation
  matrix could deliver. Before, it took the difference from those which
  a simulation of the DG method delivers, which made the penalty jump
  where a pair’s correlation goes out of reach. The gradient could only
  be approximated, and was zero for any gap due to correlations which
  are possible pair by pair but not all together, so that misread.qc
  could see the penalty but not which way to move to reduce it.
- feasibility.check returns the new measure, which is zero in the same
  cases as the old one and otherwise no larger. Nonzero values are not
  comparable with those of earlier versions.
- feasibility.check no longer fails when a flip rate is exactly one
  half.
- The penalty’s weight is zero by default in both methods, as before.
  Fits which leave it at zero are identical to those of version 1.4.2.

## Version 1.4.2 (December 22, 2026)

- **feasibility.check and the feasibility penalty now convert the
  correlations of the conditional probability method.** Both compare a
  fit’s correlations with those which correlated Gaussian noise could
  deliver, as correlations between the reads of two bits. The
  correlations of misread.qc are not of that kind (each sets the factor
  by which one flip multiplies the probability of another), but were
  compared as if they were, which overstated the gap. They are now
  converted first, pair by pair, with the sign reversed where the true
  values of the two bits differ. The correlations of misread.qc.DG are
  between reads already, and its results are unchanged.
- **The gap is no longer offered as a sign of a bad fit.** Converted, it
  is zero at most fits, including most of the bad ones in the validation
  simulations. The help and tutorials say so.
- feasibility.check has a new argument, method. The output of either
  fitting function is recognized, but a bare numeric vector is not, and
  now needs method = “CP” or “DG”.
- The gradient which misread.qc uses for the feasibility penalty now
  includes how the penalty depends on the flip rates.
- The penalty’s weight is zero by default in both methods, as before.
  Fits which leave it at zero are identical to those of version 1.4.1.

## Version 1.4.1 (December 19, 2026)

- One of the package’s tests is changed, and nothing else: results are
  those of version 1.4. The test that max_calls_per_step bounds a walk
  of misread.qc.DG now counts the walk’s proposals. Before, it timed the
  walk against a limit of ten seconds, which failed on a slower machine
  whose walk was bounded as it should be, and would have passed on a
  faster one whose walk was not.

## Version 1.4 (December 19, 2026)

- **misread.qc.DG counts rejected proposals in resampling.** As in a
  Metropolis chain, the current point is now recorded again each time a
  proposal is rejected, so that each point is weighted by how long the
  walk stays at it; the medians and quantiles returned are taken over
  these records. Before, each accepted point counted once. The argument
  resamples is, as before, the number of proposals accepted in
  resampling, so a walk takes no longer. Results gain records_by_step,
  the number of times each accepted step was recorded; everything else
  returned by step still has one entry per accepted step.
- misread.qc.DG: the first proposal of burn-in is now accepted or
  rejected like any other (it was accepted without test), and the last
  step of burn-in no longer counts among the resamples.
- All three changes are switched off by control = list(count_rejections
  = FALSE), which gives the walk of version 1.3, and by control =
  list(legacy = TRUE). The conditional probability method (misread.qc,
  sim.benchmark) is unchanged. The chains shown in the methods tutorial
  were run before these changes.
- Wording in the help and tutorials: spots which hold no transcript are
  called *empty spots* throughout (they were called empty sites; the
  names of arguments and results are unchanged), and the help of N_cells
  gives the range suggested in the paper, one to five thousand cells.
- The [methods
  tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.md)
  compares the two models with the correlations of the conditional
  probability model converted to correlations between reads before they
  are given to the dichotomized Gaussian simulation, with the
  unconverted numbers alongside.

## Version 1.3 (December 12, 2026)

- **With bit_org, only bits which share an imaging round or a color
  channel have correlated flips by default.** The default prior sd for
  pairs sharing neither (sd_other) is now 0, in misread.qc,
  sim.benchmark and misread.qc.DG alike, which holds those pairs’
  correlations at expectedcorr; it was 0.01 (0.001 in misread.qc.DG). On
  the 28-bit codebook used in development this leaves 288 of 756
  correlations free. Fits by misread.qc to the paper’s data and to its
  simulations with the earlier default and the new one gave the same
  PPVs to within 0.0006.
- Correlations can be held fixed: a prior standard deviation of zero
  (for sdcorr, any of the three tiers, or any entry of sdcorr_pairs)
  holds that pair’s correlations at expectedcorr in both misread.qc and
  misread.qc.DG: they are not drawn, fitted, walked or penalized, and
  add nothing to the interval of misread.qc. With bit_org, sd_other = 0
  leaves only bits which share an imaging round or a color channel free
  to have correlated flips; sdcorr = 0 without it gives independent
  flips.
- misread.qc.DG: the variance of each cell’s true rate is now the
  observed variance across cells less its Poisson part (the observed
  mean), scaled by the square of the factor which takes the observed
  rate to the true rate. Before, the observed variance was used as it
  stood, which overstated how much true counts vary from cell to cell.
  This changes the simulated true counts, and so the walk; the chains
  shown in the methods tutorial were run before the change.

## Version 1.2 (December 11, 2026)

- **The walk of misread.qc.DG is rebuilt, and the rebuilt walk is the
  default.** With the settings of versions 1.0 and 1.1, the walk’s
  temperatures were too high for it to lower its objective on a codebook
  of several hundred barcodes. The default walk is now the one run in
  the paper: fitted true counts; the objective weighted and normalized
  as in misread.qc, with the same prior and dispersion penalties
  (weights of 0.5) and a blank weight of 10; each proposal compared with
  the current point on the same random numbers; temperatures set from
  the simulation noise, the number of parameters, and the prior; a
  random tenth of the bits and pairs perturbed at each step; proposals
  of standard deviation 0.01 falling to 0.002; and a prior on
  correlations translated from that of misread.qc (standard deviations
  of 0.02, 0.01, and 0.001 for the three tiers). Each of these can be
  changed through the control, weights, and fliprate_priors arguments,
  and control = list(legacy = TRUE) gives the earlier walk. Results of
  misread.qc.DG therefore differ from those of earlier versions. The
  conditional probability model itself is unchanged.
- **Default weights of misread.qc and sim.benchmark.** The default
  weights are now those of the recommended configuration, a blank weight
  of 10 and prior and dispersion weights of 0.5 (they were 1, 0, and 0).
  A call which sets these weights explicitly gives the same result as
  before; a call which leaves them out no longer makes an unpenalized
  fit. For that, set weights = list(blank = 1, prior = 0, dispersion =
  0).
- misread.qc.DG returns the data term of its objective at each step
  (msle_data), the measured simulation noise (noise_sd), and the
  temperature and proposal size at each step. plot_MCMCsteps traces the
  data term in its top panel.
- The [methods
  tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.md)
  no longer runs a chain. It loads the four chains run for the paper
  (over a day each) and checks them against the three criteria fixed for
  them there. They met two and missed the third, agreement between
  chains, and are not reported as a fit.
- misread.qc: with max_flips below 1 (no limit on the number of flips),
  the confidence intervals on PPV were computed as if every term with
  any flip were skipped, and so were wrong; the point estimates were not
  affected. Fixed. Calls with the default max_flips of 6, or any value
  of 1 or more, are unchanged.
- Help pages corrected: misread.qc.DG fits true counts by default (the
  help of misread.qc said it always scaled them), runs one more
  simulation per evaluation than n_true_count_iter, and has its own
  defaults for the prior on correlations; plot_MCMCsteps traces the data
  term; the help of misread.qc now notes that, with nonzero
  correlations, the conditional probability model depends on the order
  of the bits. The help of both fitting functions now describes the PPV
  intervals as what they are: the delta-method interval of misread.qc is
  a heuristic whose coverage is known only from simulation, and the
  quantiles reported by misread.qc.DG describe the chain and are not
  posterior intervals.
- Added 12 December 2026. sim.benchmark: by default the stipulated truth
  is now drawn from the fitting prior itself (fliprate_priors), with or
  without bit_org, so that a benchmark with the default
  stip_fliprate_priors is matched. Before, an empty stip_fliprate_priors
  together with bit_org drew the truth’s flip rates from the package’s
  default prior and its correlations from a simpler structure (pairs
  sharing an imaging round: random; pairs sharing only a color channel:
  all 0.05; all others: zero). That structured truth is still available,
  with stip_fliprate_priors = list(use_latent_structure = TRUE).
- Added 12 December 2026. With scaled true counts (fitted_true_counts =
  FALSE), the factor for spots lost in decoding summed the expected
  counts into an integer, truncating each barcode’s term; they are now
  summed exactly. Fits with fitted true counts, the default, are
  unaffected.
- Wording corrected in the help and tutorials: misread.qc is fit by
  L-BFGS, a quasi-Newton method (it was called gradient descent); which
  bit of a pair selects its correlation (the later one, in the order of
  the codebook’s columns); how CR relates to the confidence ratio of
  Moffitt and Zhuang (the same at single-bit correction, and offered by
  them as a qualitative measure); that four elements of fliprate_priors
  act only on the stipulated truth of sim.benchmark; and how the
  demonstration runs were decoded.

## Version 1.1 (December 9, 2026)

These changes were made after the first release, in the course of
validating the method against simulations with background (see the
accompanying paper). They change the results of a default call to
misread.qc, misread.qc.DG, and sim.benchmark.

- **Background from empty spots.** A spot need not come from a
  transcript. All three functions take an empty_sites argument, TRUE by
  default, under which spots with no transcript (empty spots) are part
  of the model: such a spot is read as bit flips from all zeros, and
  becomes a *background* spot of whatever barcode its read is corrected
  to. This adds one parameter, the number of empty spots, which is
  estimated with the rest. Results gain an empty_sites element (the
  estimate) and a background table giving, for each barcode, its
  expected background count and the shares of its expected count made up
  of background and of misreads; one minus PPV is the sum of the two
  shares. sim.benchmark takes a stip_empty_sites argument for the number
  of empty spots in the simulated truth, set from the data by default.
  Set empty_sites = FALSE for the earlier behavior, in which every spot
  on a blank is taken to be a misread of a transcript.
- **Default prior on flip rates.** The default prior means are now 0.10
  for 1\rightarrow 0 flips and 0.05 for 0\rightarrow 1 flips (they were
  0.01 and 0.05), following rates estimated from spot intensities in the
  literature, with standard deviations of 0.05 and 0.025 (they were 0.1
  and 0.2). The standard deviations are now those of the rate itself in
  both of the prior’s uses, the penalty during fitting and the random
  draw of starting values and simulated truths; before, the same numbers
  were used on two different scales.
- **Fitted true counts are the default.** fitted_true_counts now
  defaults to TRUE in misread.qc and sim.benchmark. The validation
  simulations were run with fitted true counts alone, and a fit with
  scaled true counts takes its overall level of misread loss from a
  single draw from the prior. Set fitted_true_counts = FALSE for scaled
  true counts, which now subtract the expected background of each
  barcode before scaling.
- feasibility.check: A new function which reports, for a finished fit of
  misread.qc, how far the fitted bit-flip correlations are from a set
  which correlated Gaussian noise could produce. In the validation
  simulations it was small wherever the data were produced by bit flips
  and an order of magnitude larger where they were not, and it is
  offered as a diagnostic.
- Fitting uncorrected counts as well as corrected counts (weights\$erc
  above zero) is not recommended at present: in the validation
  simulations it made estimates of PPV worse whenever background was not
  produced by the model itself.
- On macOS, R’s own parallel package, through which flipFISH distributes
  work over process forks, can occasionally crash or hang when another
  package’s background thread is running (we have seen it with the timer
  thread of the cli package, which is loaded with ggplot2). The fault is
  not in flipFISH and does not alter results; a run either finishes or
  fails visibly. Setting the environment variable CLI_NO_THREAD=1 before
  starting R, or using n_forks = 1, avoids it.

## Version 1.0 (November 30, 2026)

First release. flipFISH estimates the precision (positive predictive
value, PPV) of barcode decoding in FISH-based spatial transcriptomics
runs, from nothing more than the codebook and per-barcode summary
statistics of a run which included blank barcodes.

- misread.qc: Estimates bit-flip rates and bit-flip correlations with an
  analytical conditional probability model, fit by L-BFGS (via NLopt),
  and returns the read, corrected, and hit counts the fitted model
  implies for each barcode, along with each barcode’s confidence ratio
  (CR) and PPV, with a delta-method 95% confidence interval on PPV.
- misread.qc.DG: Estimates the same quantities by stochastic simulation
  instead, generating spots as dichotomized (thresholded) correlated
  Gaussians and searching over flip rates and correlations with Markov
  chain Monte Carlo simulated annealing.
- sim.benchmark: Benchmarks misread.qc against Bernoulli simulations
  with stipulated (known) flip rates and correlations, for a given data
  set and codebook.
- build_corr_priors: Builds a tiered prior on bit-flip correlations from
  the imaging-round and color-channel organization of a codebook’s bits.
- plot_PPV, plot_counts, plot_fr, and plot_MCMCsteps: Plot,
  respectively, estimated PPV by gene barcode, predicted against
  observed counts, estimated flip rates by bit, and step-by-step
  diagnostics for the Markov chain of misread.qc.DG.
- All three of misread.qc, misread.qc.DG, and sim.benchmark take a
  verbose argument; set it to FALSE to run silently.
- misread.qc and sim.benchmark take a fitted_true_counts argument. In
  this first release the default was FALSE (it has since changed; see
  above), under which the true count of each gene is *scaled*: set once,
  before fitting, to its observed count times a factor shared by all
  genes. If TRUE, true counts are *fitted*: solved for at every
  evaluation of the objective, so that each gene’s expected count equals
  its observed count, with a true count of zero for a gene whose count
  is already covered by misreads from other genes. The true counts used
  by a fit are returned in the column count_true of the result’s STdata.
- misread.qc takes an init_seed argument, which sets the seed for the
  random draw of the parameter values at which the optimizer starts. By
  default a fixed seed is used, so that repeated calls give the same
  fit. Supplying another seed is a way to check how much a fit depends
  on its starting point.
- Error correction follows the nearest-barcode rule: a read is corrected
  to the nearest barcode within maxHam bit flips of it, provided exactly
  one barcode is nearest. A read within maxHam of no barcode, or with
  two or more barcodes tied for nearest, is discarded. (Earlier builds
  discarded any read within maxHam of two or more barcodes, even when
  one was nearer than the others.) The default maxHam is \lfloor
  (d\_{\mathrm{min}}-1)/2 \rfloor, for d\_{\mathrm{min}} the minimum
  Hamming distance between codebook entries, which is the largest value
  at which no read can be within maxHam of two barcodes (earlier builds
  defaulted to d\_{\mathrm{min}}-1). Neither change affects results at
  or below the new default; in particular, results with maxHam = 1 on a
  codebook with minimum distance 4 are unchanged.
