# Run misread QC analysis on summary stats data from spatial transcriptomics experiment

This function takes summary statistics (`STdata`) from a FISH-based
spatial transcriptomics experiment and the barcode codebook (including
blanks labelled with "Blank") and runs L-BFGS (via NLopt) to make a
best-fit estimate of the bit-flip rates and correlations, and then uses
the delta method to estimate a 95% confidence interval for the positive
predictive value of each barcode. The estimation uses an analytic
conditional probability model to compute, for each barcode *b*, values
expected based on bit-flip rates and bit-flip correlations, for:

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
  fitted_true_counts = FALSE,
  init_seed = NULL,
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
  prohibitively slow. There is a real speed/completeness trade-off.
  Default 6: empirically the lowest value that still gave informative
  (non-degenerate) fits on the 28-bit/819-barcode codebook used in
  development. Lower it for faster, rougher exploratory or
  trouble-shooting runs (e.g., 3 or 4); raise it (towards 10) if a fit
  seems to be missing real misread contributions.

- report_freq:

  Divisor specifying report frequency during optimization; will print
  updates every `report_freq` accepted calls. Default 10.

- maxeval:

  Maximum number of objective function evaluations for L-BFGS. Default
  500.

- n_restarts:

  Number of L-BFGS multi-starts to run. Every restart's initial point is
  a random draw from `fliprate_priors`: the first restart uses a fixed
  seed (so a single run, the default, is reproducible across calls;
  `misread.qc()` lets that seed be changed with its `init_seed`
  argument), while later restarts each use a different (but still
  deterministic, not system-random) seed. The best (lowest msle) result
  found across all restarts is kept. Default 1 (single, fixed-seed run).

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
  used; available with both scaled and fitted true counts);
  `feasibility` penalizes bit-flip correlations for requiring a large
  correction before they could be realized as an actual (PSD)
  per-barcode correlation structure (0 disables). Any element omitted
  from the supplied list falls back to its default.

- fitted_true_counts:

  Logical; how the true count of each gene is handled (see the "True
  counts" section below). If `FALSE` (the default), true counts are
  *scaled*: set once, before fitting, to the observed corrected count
  times a single factor shared by all genes. If `TRUE`, true counts are
  *fitted*: solved for at every objective evaluation so that each gene's
  expected corrected count equals its observed corrected count, with a
  true count of zero for any gene whose observed count is already
  exceeded by the misreads expected from other genes. Blanks have a true
  count of zero either way.

- init_seed:

  Seed for the random draw (from `fliprate_priors`) of the parameter
  values at which the optimizer starts. Default `NULL` uses a fixed seed
  built into the package, so that repeated calls give the same fit.
  Supply a positive whole number to start the optimizer somewhere else,
  e.g., to check how much a fit depends on its starting point. The seed
  affects the starting point only: with scaled true counts, the draw
  from the prior behind the scaling factor has its own fixed seed.

- verbose:

  Logical; if `TRUE` (the default), progress reports are printed to the
  console. Set to `FALSE` to run silently.

## Value

A list giving:

- `STdata`: a dataframe giving the summary data used in the fit, one row
  per barcode (genes and blanks); gives the same values as the input
  `STdata`'s `rates`/`variance`/`counts`, just reshaped (species moved
  from row names into its own column), plus a column `count_true` giving
  the true count of each barcode used in the fit (scaled or fitted,
  depending on `fitted_true_counts`; zero for blanks).

- `fliprates`: a labeled vector giving the best-fit (L-BFGS optimum)
  flip rates and bit-flip correlations: one
  `rate10_bit`*i*/`rate01_bit`*i* entry per bit, and one `corr_`*k*
  entry per bit pair.

- `erctc_plus`: a data frame, one row per barcode (genes and blanks),
  giving the read, corrected, and hit counts (`erc`/`ecc`/`ehc`) and the
  `CR` and `PPV` values analytically implied by the conditional
  probability model at the fitted `fliprates`, plus a 95% confidence
  interval on `PPV` (`PPV_lower` and `PPV_upper`) from a delta-method
  (Laplace) approximation. This approximation works by propagating
  uncertainty in the fitted flip-rate and correlation parameters through
  to PPV, via a Gauss-Newton information matrix truncated to its
  well-conditioned directions, rather than treating PPV as a simple
  binomial proportion. With fitted true counts, the interval also
  accounts for how the true counts move with those parameters; in
  neither case does it include sampling noise in the observed counts.
  Column names are: "erc", "ecc", "ehc", "CR", "PPV", "PPV_lower",
  "PPV_upper".

- `msle`: a single numeric value, the minimal mean squared log error
  found by the L-BFGS optimization of the flip rates and bit-flip
  correlations.

## Details

The expected counts depend on the true count of each barcode, i.e., on
the number of its spots actually present before any are lost or gained
through misreads. True counts are not observed. They are either *scaled*
from the observed counts once, before fitting (the default), or *fitted*
along with the flip rates (`fitted_true_counts = TRUE`); see the "True
counts" section below.

## True counts

Blanks have a true count of zero. For genes there are two options, set
by `fitted_true_counts`:

- **Scaled true counts** (`FALSE`, the default): each gene's true count
  is its observed corrected count times a single factor, the same for
  every gene, which allows for the spots lost in decoding. The factor is
  computed once, before fitting, from one draw of flip rates from
  `fliprate_priors` (made with a fixed random seed, so that results are
  reproducible). True counts are thus assumed proportional to observed
  counts. For a gene which is absent or nearly absent from the tissue
  this assumption fails: its observed count, made up largely of misreads
  from other genes, is taken as evidence of true expression, and its PPV
  is overstated (typically coming out near 0.4 to 0.5 for a gene with a
  count at the level of the blanks).

- **Fitted true counts** (`TRUE`): at every evaluation of the objective,
  each gene's true count is solved for as the non-negative value at
  which its expected corrected count equals its observed corrected
  count, given the current flip rates and correlations. A gene whose
  observed count is already exceeded by the misreads expected from the
  other genes gets a true count of zero, and hence a PPV of zero. Gene
  counts are then matched exactly (or overshot, for genes with a true
  count of zero), so the flip rates and correlations are informed by the
  blanks and by the zero-count genes; up-weighting blanks
  (`weights$blank`) matters correspondingly more. The gradient used by
  L-BFGS accounts for the movement of the true counts with the
  parameters. Each evaluation costs about one and a half times as much,
  and fits took about one and a half to three times as long in
  development.

In simulations on the 28-bit/819-barcode codebook used in development,
fitted true counts gave lower error in PPV, removed most of an upward
bias in PPV, and gave much lower PPV (0.1 to 0.2 on average, and often
exactly zero) for genes with no true expression, where scaled true
counts gave about 0.5. Three cautions apply. First, under either option,
a gene with only a few spots, or with a count at or below the level of
the blanks, can occasionally receive a high PPV, when the model happens
to expect very few misreads for its barcode; a high PPV should not be
trusted for a gene whose count does not clearly exceed the blanks.
Second, fitted true counts trade bias for variance: in the same
simulations their estimates varied one and a half to two times as much
from one simulated run to the next, although their error in a single run
was still the lower. Third, fitted true counts make PPV more sensitive
to which blank barcodes are available. With scaled true counts, the
overall level of misread loss, and with it the overall level of the
fitted flip rates, is fixed in advance by the scaling factor, whatever
the data say; what the fit recovers is the pattern of flip rates across
bits. With fitted true counts the level is estimated from the data, and
was recovered more closely in simulation, though total true counts were
still off by a quarter to a half. The true counts themselves
(`count_true` in the returned `STdata`) should be read as rough under
either option. The DG method
([`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md))
always uses scaled true counts.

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

qc <- misread.qc(STdata, codebook, n_forks = 1, max_flips = 2, maxeval = 20, verbose = FALSE)
qc$fliprates
#>   rate10_bit1   rate10_bit2   rate10_bit3   rate10_bit4   rate10_bit5 
#>  0.0685336647  0.0178814043  0.0603284965  0.0117201731  0.0533970237 
#>   rate10_bit6   rate01_bit1   rate01_bit2   rate01_bit3   rate01_bit4 
#>  0.0654365806  0.0780175978  0.0681883009  0.0277693036  0.0672422765 
#>   rate01_bit5   rate01_bit6        corr_1        corr_2        corr_3 
#>  0.2223719815  0.0078357355  0.0547535402 -0.2605204549 -0.1012544314 
#>        corr_4        corr_5        corr_6        corr_7        corr_8 
#>  0.2063955149 -0.0180832077 -0.2485236014 -0.2103322161  0.0166405017 
#>        corr_9       corr_10       corr_11       corr_12       corr_13 
#>  0.0839534529 -0.2674929511  0.2370318878  0.3833200777 -0.1309391492 
#>       corr_14       corr_15       corr_16       corr_17       corr_18 
#> -0.2798706388 -0.0072607366  0.1356957774  0.0845368640  0.0373933723 
#>       corr_19       corr_20       corr_21       corr_22       corr_23 
#>  0.1885731221 -0.0232071586 -0.1881896044  0.0465715430  0.0884822617 
#>       corr_24       corr_25       corr_26       corr_27       corr_28 
#>  0.1522403011  0.1862746315 -0.2256235410 -0.1224558759 -0.0009961997 
#>       corr_29       corr_30 
#> -0.1931455808 -0.0252951459 
qc$erctc_plus
#>             erc      ecc      ehc        CR PPV PPV_lower PPV_upper
#> Gene2  529.2270 790.0000 790.0000 0.6699075   1         1         1
#> Gene1  338.4044 480.0001 480.0001 0.7050092   1         1         1
#> Blank1   0.0000   0.0000   0.0000        NA  NA        NA        NA
#> Blank2   0.0000   0.0000   0.0000        NA  NA        NA        NA
```
