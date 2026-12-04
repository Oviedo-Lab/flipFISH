# Run misread QC analysis using the dichotomized-Gaussian (DG) spot-simulation plus MCMCSA method

`misread.qc.DG()` implements correlated-Gaussian-noise spot simulations
("dichotomized Gaussians"), decoded and compared against `STdata`'s
observed barcode counts via a Markov Chain Monte Carlo with Simulated
Annealing (MCMCSA) search over bit-flip rates and bit-flip correlations.
The random-walk and annealing schedules use a two-phase
flip-rate-search-then-burn-in design, stochastic bit/pair pruning, and
burn-in mean-rate enforcement. True counts under this method are always
scaled: each gene's true rate is its observed rate divided by the
proportion of spots expected to survive decoding at the current flip
rates, the same proportion for every gene. There is no counterpart here
of
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
`fitted_true_counts`.

## Usage

``` r
misread.qc.DG(
  STdata,
  codebook,
  bit_org = NULL,
  n_forks = NULL,
  maxHam = NULL,
  max_fs_bc = 40,
  resamples = 1000,
  burnin = NULL,
  FR_search = NULL,
  max_calls_per_step = 0,
  max_step_size = 0.2,
  min_step_size_divider = 10,
  max_temperature = 0.2,
  min_temperature_scale = 0.5,
  n_tracker_updates = 100,
  N_cells = 1000,
  fliprate_priors = list(),
  weights = list(),
  seed = 726354819,
  verbose = TRUE
)
```

## Arguments

- STdata:

  Numeric matrix with rows as barcodes, columns labeled "rates",
  "variance", "counts", and optionally "counts_uncorrected". The
  "counts" column must provide the corrected count, the
  "counts_uncorrected" column can be used optionally to provide the read
  count. The column "rates" is assumed to hold the per-cell rates for
  counts, empirically estimated as corrected count over the number of
  cells. The "variance" column is assumed to hold the variance of the
  corrected count across cells. The matrix must have barcode names
  (e.g., gene or protein species) as row names, with blank species
  having "Blank" in their name.

- codebook:

  Numeric matrix with barcodes as row names and bits as columns. All
  entries should be 1 or 0, depending on whether an mRNA molecule of the
  species represented by the row is expected to luminescence in the bit
  represented by the column. All row names from `STdata` must be
  included in the row names for `codebook`.

- bit_org:

  Optional data frame (or matrix) with one row per bit (columns
  `imagingRound` and `color`) giving the imaging-round plus
  color-channel structure of the codebook, used to enrich
  `fliprate_priors` with tiered correlations (`sdcorr_pairs`) via
  [`build_corr_priors()`](https://oviedolab.org/flipFISH/reference/build_corr_priors.md).
  Default `NULL` leaves `sdcorr_pairs` empty (no correlation structure).
  Tiered values for use with `bit_org` structure are set via entries
  `sd_round`, `sd_channel`, and `sd_other` in `fliprate_priors` (see the
  "Flip-rate priors" section below).

- n_forks:

  Number of process forks to use for parallelizable computation
  (expected-count computation of
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md),
  spot simulation in `misread.qc.DG()`). Default `NULL` resolves to half
  the detected cores
  ([`parallel::detectCores()`](https://rdrr.io/r/parallel/detectCores.html),
  floored, minimum 1) on Mac/Linux, or 1 on Windows. Must be 1 on
  Windows; can be set higher than the default on Mac and Linux, up to
  the detected core count.

- maxHam:

  Maximum Hamming distance (number of bit flips) at which a misread is
  corrected. A read is corrected to the nearest barcode within `maxHam`
  of it, provided exactly one barcode is nearest; a read within `maxHam`
  of no barcode, or with two or more barcodes tied for nearest, is
  discarded as undecodable. Default `NULL` sets `maxHam` to \\\lfloor
  (d\_{min} - 1)/2 \rfloor\\, for \\d\_{min}\\ the minimum Hamming
  distance between codebook entries. This is the largest value at which
  no read can be within `maxHam` of two barcodes, and comes to 1
  (single-bit error correction) for a codebook with minimum distance 4
  and to 0 (no error correction) for one with minimum distance 1 or 2.
  Values up to \\d\_{min} - 1\\ are allowed. Set `maxHam` to match the
  decoder which produced the counts, if known. There is a trade-off
  between missing spots of barcode *b* misread as not *b* (low `maxHam`)
  and correcting spots not of barcode *b* as *b* (high `maxHam`). Also,
  lower `maxHam` will run faster and use less memory than higher
  `maxHam`.

- max_fs_bc:

  Cap on the number of (deterministically subsampled) barcodes used to
  estimate the feasibility penalty each time it's evaluated (per L-BFGS
  objective evaluation under this method; per MCMCSA step under the DG
  method, `misread.qc.DG()`), for speed on large codebooks. Ignored when
  `weights$feasibility` is 0. Default 40.

- resamples:

  Number of steps to take in the post-burn-in random walk (these are the
  steps summarized in the returned results).

- burnin:

  Number of burn-in steps before resampling begins. Default
  `resamples/2`.

- FR_search:

  Number of initial steps used to search for a reasonable overall (mean)
  flip rate before burn-in. Default `resamples/2`.

- max_calls_per_step:

  Cap on proposal attempts within a single step before it is
  force-accepted regardless of the simulated-annealing acceptance rule,
  bounding how long any one step (and so the whole walk) can run.
  Default 0 (unlimited – see `N_cells`'s own note on acceptance-rate
  collapse for why a step can otherwise need many proposals to advance.
  Intended as a safety valve for development/test use (small codebooks,
  small `N_cells`) rather than for routine production fits, where an
  unbounded search is normally preferable to a silently truncated one.

- max_step_size:

  Size of the largest per-step Gaussian proposal in the random walk.
  Default 0.2.

- min_step_size_divider:

  Step size is scaled down linearly to
  `max_step_size/min_step_size_divider` over burn-in. Default 10.

- max_temperature:

  Simulated-annealing temperature at the start of the walk. Default 0.2.

- min_temperature_scale:

  Temperature is scaled down linearly to
  `max_temperature/(min_step_size_divider/min_temperature_scale)` over
  burn-in. Default 0.5.

- n_tracker_updates:

  Number of progress updates to print over the full walk. Default 100.

- N_cells:

  Number of cells to simulate at each step. Default 1000. Lowering this
  trades simulation accuracy for speed – useful for quick/development
  runs. Caution: too small a value (a few dozen, on a codebook with many
  bits) can make the MCMCSA walk itself pathologically slow rather than
  just less accurate – the per-step simulation becomes so noisy that the
  acceptance rate can collapse to near zero once the annealing
  temperature cools, requiring many thousands of proposals to advance.
  If a run seems stuck (no progress message for a long time), try
  raising `N_cells` before assuming something is wrong.

- fliprate_priors:

  Structured prior list on flip rates and bit-flip correlations (mirrors
  the C++ `FlipRatePriors` struct, plus possibly additional terms to
  construct `sdcorr_pairs` from `bit_org`); see the "Flip-rate priors"
  section below for the full element list.

- weights:

  List with elements `max_blank`, `min_blank`, `prior`, `dispersion`,
  `feasibility`: `max_blank` and `min_blank` specify the weight given to
  blanks (vs. genes) in the fit objective, scheduled from `max_blank` at
  the start of `FR_search` down to `min_blank` (its final, held value)
  by the end of burn-in – defaults are `N_genes/N_blanks + 1` and 2,
  respectively, as `FR_search` needs a strong blank signal early on to
  find a reasonable flip rate; The weights `prior`, `dispersion`, and
  `feasibility` all default to 0. The weights `prior` and `dispersion`
  are the same Gaussian-prior and dispersion penalty `misread.qc` uses
  (added to the simulated-annealing energy); `feasibility` penalizes the
  matrices `corr1` and `corr2` for requiring a large correction before
  they could be realized as an actual (PSD) per-barcode Gaussian
  correlation structure, mirroring `misread.qc`'s own `feasibility`
  weight so the two methods' fitted correlations stay comparable.

- seed:

  Integer seed for the walk's random draws (proposals, stochastic
  bit/pair pruning, acceptance, and the per-step dichotomized-Gaussian
  spot simulation), via a dedicated `boost::random::mt19937` generator
  on the C++ side. Default is a fixed constant, so a single call is
  reproducible by default without needing
  [`set.seed()`](https://rdrr.io/r/base/Random.html). Note this is
  unrelated to R's own RNG: calling
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before
  `misread.qc.DG()` has no effect on its result, only `seed` does.

- verbose:

  Logical; if `TRUE` (the default), progress reports are printed to the
  console. Set to `FALSE` to run silently.

## Value

A list giving:

- `STdata`: a dataframe giving the summary data used in the simulation,
  one row per barcode (genes and blanks) – here the literal input
  `STdata` (after `check_data()`'s gene-then-blank reordering), with its
  own `rates`, `variance`, and `counts` columns and species as row
  names, rather than
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
  re-derived `barcode`, `species`, `barcode_rate`, `barcode_variance`,
  and `count_observed` columns.

- `fliprates`: a labeled vector matching
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
  own `fliprates` layout and names (one `rate10_bit`*i*/`rate01_bit`*i*
  entry per bit, one `corr_`*k* entry per bit pair) – but here each
  entry is the posterior median of that parameter over the post-burn-in
  `resamples` window, rather than an L-BFGS optimum.

- `erctc_plus`: a data frame, one row per barcode (genes and blanks),
  with the same seven columns as
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
  own `erctc_plus` ("erc", "ecc", "ehc", "CR", "PPV", "PPV_lower",
  "PPV_upper") – but `erc`, `ecc`, and `ehc` are the median simulated
  read/corrected/hit count over the post-burn-in `resamples` window (not
  an analytic expectation), `CR` and `PPV` are derived from those
  medians, and `PPV_lower` and `PPV_upper` are that window's own
  2.5%/97.5% empirical quantiles of the per-step PPV ratio – an
  empirical substitute for
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
  delta-method CI, taken directly from the chain's sampling distribution
  rather than a local Gaussian approximation. Blanks get real `erc`,
  `ecc`, and `CR` values (other barcodes misread into them), but `ehc`
  and `PPV` for blanks will be zero by construction, matching
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
  own analytic model: neither method ever assigns blanks any true signal
  to "hit".

- `msle`: a numeric vector, one value per accepted MCMCSA step, of that
  step's simulated-fit mean squared log error (the same quantity the
  MCMCSA acceptance rule minimizes) – `misread.qc.DG()`'s analogue of
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
  single `msle`, but across the whole walk rather than only at
  convergence.

- `PPV_by_step`: a data frame, one row per accepted MCMCSA step and one
  column per gene barcode, of the simulated PPV for that barcode at that
  step – `misread.qc.DG()`-specific;
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
  fits a single point and has no chain of steps to trace.

- `rate10_mean_by_step`, `rate01_mean_by_step`: numeric vectors, one
  value per accepted MCMCSA step, giving the mean (across bits) 1-to-0
  and 0-to-1 flip rate at that step. Used by
  [`plot_MCMCsteps()`](https://oviedolab.org/flipFISH/reference/plot_MCMCsteps.md).

- `settings`: a list recording the schedule and simulation size the walk
  was run with (`FR_search`, `burnin`, `resamples`, `N_cells`, and
  `maxHam`, each after any `NULL` default has been resolved). Note that
  simulated counts in `erctc_plus` are on the scale of `N_cells`
  simulated cells, so the matching observed count for a barcode is its
  `rates` value times `N_cells`.

## Flip-rate priors

`fliprate_priors` (and, where applicable, `stip_fliprate_priors`) is a
structured prior list on flip rates and bit-flip correlations (mirrors
the C++ `FlipRatePriors` struct, plus possibly additional terms to
construct `sdcorr_pairs` from `bit_org`), with elements:

- `expected10`: Expected rate at which 1 bits flip to 0s. Default 0.01.

- `expected01`: Expected rate at which 0 bits flip to 1s. Default 0.05.

- `sd10`: Standard deviation (sd) of the 1-to-0 flip rate. Default 0.1.

- `sd01`: sd of the 0-to-1 flip rate. Default 0.2.

- `expectedcorr`: Expected baseline flip-correlation between bits,
  before considering channels and rounds. Default 0.0.

- `sdcorr`: sd of flip-correlation between bits, before considering
  channels and rounds. Default 0.2.

- `round_corr_sd`: sd fed into each round's own local correlation draw.
  Default 0.2.

- `channel_rho`: Equicorrelation value shared by every pair within a
  channel, before w_channel scaling (must be \>= -1/(m-1) for the
  smallest channel group of size m). Default 0.5.

- `w_round`: Fraction of each bit's variance attributed to round
  membership (0 disables the round tier). Default 0.7.

- `w_channel`: Fraction attributed to channel membership (0 disables the
  channel tier); w_round + w_channel must be \<= 1. Default 0.1.

- `sd_round`: For use with bit_org; Prior sd for bit pairs sharing an
  imaging round (tier 1, widest/most permissive). Default 0.2 (matches
  the package's prior `sdcorr` default).

- `sd_channel`: For use with bit_org; Prior sd for bit pairs sharing a
  color channel but not a round (tier 2). Default 0.1.

- `sd_other`: For use with bit_org; Prior sd for all remaining bit pairs
  (tier 3, pinned near `expectedcorr`). Default 0.01.

Any element omitted from the supplied list falls back to its default.
These values are used as the Gaussian prior-penalty term (when
`weights$prior` or `weights$dispersion` are non-zero) and to draw the
initial parameter point(s) before fitting begins. When `bit_org` is also
supplied, `latent_bit_round` and `latent_bit_channel` will be extracted
automatically and `sdcorr_pairs` will be automatically built from these
two factors plus the values for `sd_round`, `sd_channel`, and `sd_other`
(see
[`build_corr_priors()`](https://oviedolab.org/flipFISH/reference/build_corr_priors.md)).

## Examples

``` r
# Toy 6-bit codebook with 2 genes and 2 blanks (min pairwise Hamming distance 4)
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
  resamples = 2, burnin = 2, FR_search = 2, N_cells = 50,
  n_forks = 1, n_tracker_updates = 0, max_calls_per_step = 10, verbose = FALSE
)
dg$fliprates
#>  rate10_bit1  rate10_bit2  rate10_bit3  rate10_bit4  rate10_bit5  rate10_bit6 
#>  0.023170677  0.072697307  0.054639294  0.194821013  0.051685222  0.141431265 
#>  rate01_bit1  rate01_bit2  rate01_bit3  rate01_bit4  rate01_bit5  rate01_bit6 
#>  0.094406340  0.175989655  0.084519804  0.036115098  0.139174614  0.102179458 
#>       corr_1       corr_2       corr_3       corr_4       corr_5       corr_6 
#>  0.107018551  0.002269239  0.155887527  0.183489101 -0.260752566 -0.254003493 
#>       corr_7       corr_8       corr_9      corr_10      corr_11      corr_12 
#>  0.299032031  0.175419513 -0.065719541 -0.097165096 -0.013303157  0.002007052 
#>      corr_13      corr_14      corr_15      corr_16      corr_17      corr_18 
#> -0.052069150 -0.298899300 -0.071938468 -0.098899588  0.173350729  0.255837868 
#>      corr_19      corr_20      corr_21      corr_22      corr_23      corr_24 
#> -0.263693248 -0.064505363 -0.154518947 -0.338091383  0.010145720  0.013282629 
#>      corr_25      corr_26      corr_27      corr_28      corr_29      corr_30 
#> -0.157816041  0.077812714 -0.093919663  0.270660072  0.225637460  0.055529263 
```
