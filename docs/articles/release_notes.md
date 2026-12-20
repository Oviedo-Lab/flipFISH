# Release Notes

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

## Version 1.1 (December 9, 2026)

These changes were made after the first release, in the course of
validating the method against simulations with background (see the
accompanying paper). They change the results of a default call to
misread.qc, misread.qc.DG, and sim.benchmark.

- **Background from empty spots.** A spot need not come from a
  transcript. All three functions take an empty_sites argument, TRUE by
  default, under which spots with no transcript (empty spots) are part of
  the model: such a spot is read as bit flips from all zeros, and becomes a
  *background* spot of whatever barcode its read is corrected to. This
  adds one parameter, the number of empty spots, which is estimated with
  the rest. Results gain an empty_sites element (the estimate) and a
  background table giving, for each barcode, its expected background
  count and the shares of its expected count made up of background and
  of misreads; one minus PPV is the sum of the two shares. sim.benchmark
  takes a stip_empty_sites argument for the number of empty spots in the
  simulated truth, set from the data by default. Set empty_sites = FALSE
  for the earlier behavior, in which every spot on a blank is taken to
  be a misread of a transcript.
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
