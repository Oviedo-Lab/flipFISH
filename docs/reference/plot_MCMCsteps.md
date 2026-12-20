# Plot MCMCSA step diagnostics from `misread.qc.DG` results

This function takes the results from the `misread.qc.DG` function and
makes a plot tracing the Markov chain Monte Carlo simulated annealing
(MCMCSA) walk, step by step. Four quantities are shown in stacked panels
sharing a common step axis: the data term of the objective (the mean
squared log error of the simulated counts, without the penalties; the
penalized msle for results which do not record the data term), the mean
(across bits) 1\>0 flip rate, the mean 0\>1 flip rate, and the mean
(across gene barcodes) simulated PPV. Dashed vertical lines mark the two
phase boundaries of the walk: the end of the flip-rate search and the
end of burn-in. Only the steps to the right of the second line (the
resamples) are summarized in the `erctc_plus` and `fliprates` elements
of the `misread.qc.DG` results. A walk that has settled will show all
four traces flat and stationary to the right of that line.

## Usage

``` r
plot_MCMCsteps(qc)
```

## Arguments

- qc:

  List, results from the `misread.qc.DG` function.

## Value

ggplot object tracing the data term of the msle, mean flip rates, and
mean PPV across the steps of the MCMCSA walk.

## Examples

``` r
codebook <- matrix(c(
  0, 0, 1, 0, 1, 1,
  0, 1, 0, 1, 0, 1,
  1, 0, 0, 1, 1, 0,
  1, 1, 1, 0, 0, 0
), nrow = 4, byrow = TRUE)
rownames(codebook) <- c("Gene1", "Gene2", "Blank1", "Blank2")

STdata <- data.frame(
  rates     = c(500, 800, 50, 30),
  variance  = c(25, 25, 10, 10),
  counts    = c(480, 790, 55, 25),
  row.names = rownames(codebook)
)

# Tiny schedule and cell count, just to keep the example fast
dg <- misread.qc.DG(
  STdata, codebook,
  resamples = 4, burnin = 4, FR_search = 4, N_cells = 50,
  n_forks = 1, n_tracker_updates = 0, max_calls_per_step = 10, verbose = FALSE
)
plot_MCMCsteps(dg)
```
