# Benchmark `misread.qc` function with Bernoulli simulations

This function takes the same summary statistics (`STdata`) and barcode
codebook (`codebook`) as `misread.qc` and runs Bernoulli simulations
with stipulated bit-flip rates and bit-flip correlations in order to
estimate how well the L-BFGS algorithm recovers the bit-flip rates and
bit-flip correlations for the given data set and codebook.

## Usage

``` r
sim.benchmark(
  STdata,
  codebook,
  bit_org = NULL,
  n_sims = 5,
  n_forks = NULL,
  max_flips = 6,
  report_freq = 10,
  maxeval = 500,
  n_restarts = 1,
  maxHam = NULL,
  fliprate_priors = list(),
  stip_fliprate_priors = list(),
  weights = list(),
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
  Tiered values for use with `bit_org` structure is set via entries
  `sd_round`, `sd_channel`, and `sd_other` in `fliprate_priors` (see the
  "Flip-rate priors" section below).

- n_sims:

  Number of Bernoulli simulations to run. The default is 5.

- n_forks:

  Number of process forks to use for parallelizable computation
  (expected-count computation of
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md),
  spot simulation in
  [`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md)).
  Default `NULL` resolves to half the detected cores
  ([`parallel::detectCores()`](https://rdrr.io/r/parallel/detectCores.html),
  floored, minimum 1) on Mac/Linux, or 1 on Windows. Must be 1 on
  Windows; can be set higher than the default on Mac and Linux, up to
  the detected core count.

- max_flips:

  When analytically computing expected counts per barcode, the function
  will ignore misreads larger than this Hamming distance. A value less
  than 1 is interpreted as no limit, which is almost always
  prohibitively slow – profiling on a 28-bit/819-barcode codebook found
  the cost of each `expected_bc_counts()` evaluation grows steeply with
  `max_flips` (going from 4 to 8 was already a ~50x slowdown there), so
  this is a real speed/completeness trade-off, not just a safety valve.
  Default 6: empirically the lowest value that still gave informative
  (non-degenerate) fits on that same codebook, and within the range this
  package's own development notes called out as advisable (6 to 10 for
  production use, 3 or 4 for quick trouble-shooting). Lower it for
  faster, rougher exploratory runs; raise it (towards 10) if a fit seems
  to be missing real misread contributions, keeping in mind the cost
  grows fast as you do.

- report_freq:

  Divisor specifying report frequency during optimization; will print
  updates every `report_freq` accepted calls, default 10.

- maxeval:

  Maximum number of objective function evaluations for L-BFGS, default
  500.

- n_restarts:

  Number of L-BFGS multi-starts to run. Every restart's initial point is
  a random draw from `fliprate_priors`: the first restart always uses
  the same fixed seed (so a single run, the default, is reproducible
  across calls), while later restarts each use a different (but still
  deterministic, not system-random) seed. The best (lowest msle) result
  found across all restarts is kept. Default 1 (single, fixed-seed run).

- maxHam:

  Maximum Hamming distance for misreads to be corrected, default NULL
  sets it to one less than the minimum Hamming distance between codebook
  entries. This default value may or may not be too aggressive. There is
  a trade-off between missing spots of barcode *b* misread as not *b*
  (low `maxHam`) and correcting spots not of barcode *b* as *b* (high
  `maxHam`). Also, lower `maxHam` will run faster and use less memory
  than higher `maxHam`.

- fliprate_priors:

  Structured prior list on flip rates and bit-flip correlations (mirrors
  the C++ `FlipRatePriors` struct, plus possibly additional terms to
  construct `sdcorr_pairs` from `bit_org`); see the "Flip-rate priors"
  section below for the full element list.

- stip_fliprate_priors:

  Priors used ONLY for drawing the simulated "true" flip
  rates/correlations (the `fr_stip` returned value), as opposed to
  `fliprate_priors`, which is used for fitting as usual. Default
  [`list()`](https://rdrr.io/r/base/list.html) falls back to
  `fliprate_priors` itself, i.e. truth and fit share one prior (prior
  package behavior). Pass a different list here – e.g. from
  [`build_corr_priors()`](https://oviedolab.org/flipFISH/reference/build_corr_priors.md)
  with a near-zero `sd_other`, to simulate a correlation structure (such
  as bit pairs sharing an imaging round/channel) – while fitting with a
  different prior (e.g. an unstructured one, or one with different tier
  weights) via `fliprate_priors`. This is what lets `sim.benchmark` test
  whether a structured fitting prior actually helps when the simulated
  truth really has that structure, as opposed to when it doesn't.

- weights:

  List with elements `blank`, `prior`, `dispersion`, `erc`, and
  `feasibility` (defaults 1.0, 0.0, 0.0, 0.0, 0.0): `blank` up-weights
  blank barcodes' counts in the fit objective; `prior` and `dispersion`
  scale the Gaussian-prior and dispersion penalty (respectively) on flip
  rates and bit-flip correlations from `fliprate_priors` (0 disables);
  `erc` weights the read-count (i.e., uncorrected) msle term combined
  with the corrected-count msle when `STdata` includes
  `counts_uncorrected` (0 disables, so only the corrected-count msle is
  used); `feasibility` penalizes bit-flip correlations for requiring a
  large correction before they could be realized as an actual (PSD)
  per-barcode correlation structure (0 disables). Any element omitted
  from the supplied list falls back to its default.

- verbose:

  Logical; if `TRUE` (the default), progress reports are printed to the
  console. Set to `FALSE` to run silently.

## Value

A list with three groups of elements, distinguished by suffix. Elements
ending in `_exp` are the values analytically *expected* given the
stipulated flip rates and bit-flip correlations; elements ending in
`_sim` are the values actually *observed* in each Bernoulli simulation;
elements ending in `_est` are the values *estimated* by fitting
`misread.qc` to each simulation's observed corrected counts. Barcodes
(vector entries, matrix columns) are in the order used internally: genes
first, then blanks, each sorted by decreasing rate.

- `fr_stip`: A named vector giving the stipulated flip rates and
  bit-flip correlations used to generate the Bernoulli simulations
  (names "rate10_bit\*", "rate01_bit\*", and "corr\_\*"). All
  simulations use the same stipulated values.

- `erc_exp`, `ecc_exp`, `ehc_exp`: Vectors giving the read, corrected,
  and hit count analytically expected for each barcode, given `fr_stip`.

- `CR__exp`, `PPV_exp`: Vectors giving the confidence ratio and positive
  predictive value (PPV) analytically expected for each barcode, given
  `fr_stip`. `PPV_exp` is the "ground truth" PPV against which `PPV_est`
  should be compared.

- `orc_sim`, `occ_sim`, `ohc_sim`: Integer matrices giving the read,
  corrected, and hit count observed for each barcode (columns) in each
  simulation (rows).

- `CR__sim`, `PPV_sim`: Matrices giving the confidence ratio and PPV
  observed for each barcode (columns) in each simulation (rows).

- `fr__est`: A matrix giving the flip rates and bit-flip correlations
  estimated by `misread.qc` (columns, named as in `fr_stip`) for each
  simulation (rows).

- `erc_est`, `ecc_est`, `ehc_est`: Matrices giving the read, corrected,
  and hit count analytically implied by `fr__est`, for each barcode
  (columns) in each simulation (rows).

- `CR__est`, `PPV_est`: Matrices giving the confidence ratio and PPV
  analytically implied by `fr__est`, for each barcode (columns) in each
  simulation (rows).

- `msle_est`: A vector giving, for each simulation, the minimal mean
  squared log error found by `misread.qc`.

- `msle_stip`: A vector giving, for each simulation, the value of the
  same objective function evaluated at the stipulated values `fr_stip`.
  If `msle_stip` is lower than `msle_est`, the optimizer failed to find
  a point it should have preferred; if `msle_stip` is higher, the
  objective's optimum for that simulated data set is not at the
  stipulated values.

## Flip-rate priors

`fliprate_priors` (and, where applicable, `stip_fliprate_priors`) is a
structured prior list on flip rates and bit-flip correlations (mirrors
the C++ `FlipRatePriors` struct, plus possibly additional terms to
construct `sdcorr_pairs` from `bit_org`), with elements:

- `expected10`: Expected rate at which 1 bits flip to 0s, default 0.01.

- `expected01`: Expected rate at which 0 bits flip to 1s, default 0.05.

- `sd10`: Standard deviation (sd) of the 1-to-0 flip rate, default 0.1.

- `sd01`: sd of the 0-to-1 flip rate, default 0.2.

- `expectedcorr`: Expected baseline flip-correlation between bits,
  before considering channels and rounds, default 0.0.

- `sdcorr`: sd of flip-correlation between bits, before considering
  channels and rounds, default 0.2.

- `round_corr_sd`: sd fed into each round's own local correlation draw,
  default 0.2.

- `channel_rho`: Equicorrelation value shared by every pair within a
  channel, before w_channel scaling (must be \>= -1/(m-1) for the
  smallest channel group of size m), default 0.5.

- `w_round`: Fraction of each bit's variance attributed to round
  membership (0 disables the round tier), default 0.7.

- `w_channel`: Fraction attributed to channel membership (0 disables the
  channel tier); w_round + w_channel must be \<= 1, default 0.1.

- `sd_round`: For use with bit_org; Prior sd for bit pairs sharing an
  imaging round (tier 1, widest/most permissive), default 0.2 (matches
  the package's prior `sdcorr` default).

- `sd_channel`: For use with bit_org; Prior sd for bit pairs sharing a
  color channel but not a round (tier 2), default 0.1.

- `sd_other`: For use with bit_org; Prior sd for all remaining bit pairs
  (tier 3, pinned near `expectedcorr`), default 0.01.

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

bm <- sim.benchmark(
  STdata, codebook,
  n_sims = 2, n_forks = 1, max_flips = 2, maxeval = 20, verbose = FALSE
)
bm$fr_stip
#>  rate10_bit1  rate10_bit2  rate10_bit3  rate10_bit4  rate10_bit5  rate10_bit6 
#>  0.008158446  0.003475187  0.006534650  0.018783024  0.012652796  0.014906586 
#>  rate01_bit1  rate01_bit2  rate01_bit3  rate01_bit4  rate01_bit5  rate01_bit6 
#>  0.060546381  0.036215061  0.570639767  0.003795730  0.038731954  0.123191463 
#>       corr_1       corr_2       corr_3       corr_4       corr_5       corr_6 
#>  0.071427850  0.007529207 -0.102498592  0.136788637 -0.163770117 -0.138575152 
#>       corr_7       corr_8       corr_9      corr_10      corr_11      corr_12 
#>  0.225972057  0.282660786  0.234359581 -0.223987523 -0.100215004  0.061552245 
#>      corr_13      corr_14      corr_15      corr_16      corr_17      corr_18 
#>  0.023856771 -0.399261210 -0.038264895 -0.116250496  0.126743997  0.309977237 
#>      corr_19      corr_20      corr_21      corr_22      corr_23      corr_24 
#>  0.157260245  0.243747684  0.115032274  0.157708765 -0.340281343  0.106202961 
#>      corr_25      corr_26      corr_27      corr_28      corr_29      corr_30 
#>  0.142899686  0.050720376 -0.268259564 -0.243051013 -0.137588091 -0.189052122 
```
