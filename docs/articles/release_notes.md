# Release Notes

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
- misread.qc and sim.benchmark take a fitted_true_counts argument. By
  default (FALSE), the true count of each gene is *scaled*: set once,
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
