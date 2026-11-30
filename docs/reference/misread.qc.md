# Run misread QC analysis on summary stats data from spatial transcriptomics experiment

This function takes summary statistics (`STdata`) from a FISH-based
spatial transcriptomics experiment and the barcode codebook (including
blanks labelled with "Blank") and runs L-BFGS (via nlopt) to make a
best-fit estimate of the bit-flip rates and correlations while using the
delta method to estimate 95% confidence intervals. The estimation uses
an analytic conditional probability model to compute, for each barcode
*b*, values expected based on bit-flip rates and bit-flip correlations,
for:

- **Read Count**: The number of spots labelled *b* before error
  correction.

- **Corrected Count**: The number of spots labelled *b* after error
  correction.

- **Hit Count**: The number of spots labelled *b* after error correction
  which are in fact *b*, i.e., the number of reads error-corrected to
  *b* which are correct, aka a "hit".

The "best fit" is defined as least mean squared log error (msle)
computed by comparing the analytically implied expected corrected counts
to the observed corrected counts included in `STdata`. If
`counts_uncorrected` are included in `STdata` and `weights$erc` \> 0,
then the msle is computed for the read count as well and combined with
the corrected-count msle, weighted by `weights$erc`. Counts (corrected
and read) for blank barcodes can be upweighted via `weights$blank`.
Penalty terms based on flip rate priors (expected value for flip rates,
expected values and dispersion for bit-flip correlations) and bit-flip
correlation feasibility can be added by setting non-zero values for
`weights$prior`, `weights$dispersion`, and `weights$feasibility`. For
each barcode, the expected "confidence ratio" (CR) and expected positive
predictive value (PPV) are computed, from these implied count values.
The CR is a quality control metric proposed by the original developers
of MERFISH (e.g., see DOI 10.1016/bs.mie.2016.03.020) defined per
barcode as the read count over the corrected count, while PPV is defined
as the hit count over the corrected count. That is, PPV tells us, for
each barcode *b*, the expected percentage of spots decoded as *b* which
are in fact *b*.

## Usage

``` r
misread.qc(
  STdata,
  codebook,
  bit_org = NULL,
  n_forks = NULL,
  max_flips = 6,
  report_freq = 10,
  maxeval = 500,
  n_restarts = 1,
  maxHam = NULL,
  max_fs_bc = 40,
  fliprate_priors = list(),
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

- n_forks:

  Number of process forks to use for parallelizable computation
  (expected-count computation of `misread.qc()`, spot simulation in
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

- max_fs_bc:

  Cap on the number of (deterministically subsampled) barcodes used to
  estimate the feasibility penalty each time it's evaluated (per L-BFGS
  objective evaluation under this method; per MCMCSA step under the DG
  method,
  [`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md)),
  for speed on large codebooks. Ignored when `weights$feasibility` is 0.
  Default 40.

- fliprate_priors:

  Structured prior list on flip rates and bit-flip correlations (mirrors
  the C++ `FlipRatePriors` struct, plus possibly additional terms to
  construct `sdcorr_pairs` from `bit_org`); see the "Flip-rate priors"
  section below for the full element list.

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

A list giving:

- `STdata`: a dataframe giving the summary data used in the fit, one row
  per barcode (genes and blanks) – re-derived in C++ with columns
  `barcode` (the bit-packed codeword), `species`, `barcode_rate`,
  `barcode_variance`, and `count_observed`, which carry the same values
  as the input `STdata`'s `rates`/`variance`/`counts`, just reshaped
  (species moved from row names into its own column).

- `fliprates`: a labeled vector giving the best-fit (L-BFGS optimum)
  flip rates and bit-flip correlations: one
  `rate10_bit`*i*/`rate01_bit`*i* entry per bit, and one `corr_`*k*
  entry per bit pair.

- `erctc_plus`: a data frame, one row per barcode (genes and blanks),
  giving the read, corrected, and hit counts (`erc`/`ecc`/`ehc`) and the
  `CR` and `PPV` values analytically implied by the conditional
  probability model at the fitted `fliprates`, plus a 95% confidence
  interval on `PPV` (`PPV_lower` and `PPV_upper`) from a delta-method
  (Laplace) approximation – this propagates uncertainty in the fitted
  flip-rate and correlation parameters through to PPV, via a
  Gauss-Newton information matrix truncated to its well-conditioned
  directions, rather than treating PPV as a simple binomial proportion.
  Column names are: "erc", "ecc", "ehc", "CR", "PPV", "PPV_lower",
  "PPV_upper".

- `msle`: a single numeric value, the minimal mean squared log error
  found by the L-BFGS optimization of the flip rates and bit-flip
  correlations.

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

qc <- misread.qc(STdata, codebook, n_forks = 1, max_flips = 2, maxeval = 20, verbose = FALSE)
qc$fliprates
#>   rate10_bit1   rate10_bit2   rate10_bit3   rate10_bit4   rate10_bit5 
#>  0.0685336647  0.0248478741  0.0942203225  0.0125192679  0.0773002844 
#>   rate10_bit6   rate01_bit1   rate01_bit2   rate01_bit3   rate01_bit4 
#>  0.0858499027  0.1202517505  0.0804462916  0.0301893097  0.0916794452 
#>   rate01_bit5   rate01_bit6        corr_1        corr_2        corr_3 
#>  0.2524003260  0.0078357355  0.0549368881 -0.2608441783 -0.1013425984 
#>        corr_4        corr_5        corr_6        corr_7        corr_8 
#>  0.2066576360 -0.0180077315 -0.2484621821 -0.2104576824  0.0165988164 
#>        corr_9       corr_10       corr_11       corr_12       corr_13 
#>  0.0838653682 -0.2675375119  0.2366094752  0.3833678056 -0.1309724935 
#>       corr_14       corr_15       corr_16       corr_17       corr_18 
#> -0.2799359734 -0.0060828791  0.1353368593  0.0847598776  0.0374971666 
#>       corr_19       corr_20       corr_21       corr_22       corr_23 
#>  0.1878217282 -0.0233054125 -0.1883375723  0.0471332900  0.0889357368 
#>       corr_24       corr_25       corr_26       corr_27       corr_28 
#>  0.1527841294  0.1873224954 -0.2256235410 -0.1224558759 -0.0009961997 
#>       corr_29       corr_30 
#> -0.1931455808 -0.0252951459 
qc$erctc_plus
#>        erc ecc ehc CR PPV PPV_lower PPV_upper
#> Gene2  790 790 790  1   1         1         1
#> Gene1  480 480 480  1   1         1         1
#> Blank1   0   0   0 NA  NA        NA        NA
#> Blank2   0   0   0 NA  NA        NA        NA
```
