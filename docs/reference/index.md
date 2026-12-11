# Package index

## Estimating precision

- [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
  : Run misread QC analysis on summary stats data from spatial
  transcriptomics experiment
- [`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md)
  : Run misread QC analysis using the dichotomized-Gaussian (DG)
  spot-simulation plus MCMCSA method
- [`feasibility.check()`](https://oviedolab.org/flipFISH/reference/feasibility.check.md)
  : Check how far a fit's bit-flip correlations are from a realizable
  set

## Priors

- [`build_corr_priors()`](https://oviedolab.org/flipFISH/reference/build_corr_priors.md)
  : Helper function to build a tiered Gaussian prior on bit-flip
  correlations from imaging-round plus channel structure

## Plotting functions

- [`plot_PPV()`](https://oviedolab.org/flipFISH/reference/plot_PPV.md) :

  Plot estimated PPV by barcode from `misread.qc` or `misread.qc.DG`
  results

- [`plot_counts()`](https://oviedolab.org/flipFISH/reference/plot_counts.md)
  :

  Plot predicted vs observed counts from `misread.qc` or `misread.qc.DG`
  results

- [`plot_fr()`](https://oviedolab.org/flipFISH/reference/plot_fr.md) :

  Plot estimated flip rates from `misread.qc`, `misread.qc.DG`, or
  `sim.benchmark` results

- [`plot_MCMCsteps()`](https://oviedolab.org/flipFISH/reference/plot_MCMCsteps.md)
  :

  Plot MCMCSA step diagnostics from `misread.qc.DG` results

## Benchmarking functions

- [`sim.benchmark()`](https://oviedolab.org/flipFISH/reference/sim.benchmark.md)
  :

  Benchmark `misread.qc` function with Bernoulli simulations
