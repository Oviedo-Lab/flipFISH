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
