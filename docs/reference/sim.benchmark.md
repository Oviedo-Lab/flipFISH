# Benchmark `misread.qc` function with Bernoulli simulations

This function takes the same summary statistics (`STdata`) and barcode
codebook (`codebook`) as `misread.qc` and runs Bernoulli simulations
with stipulated bit-flip rates and bit-flip correlations in order to
estimate how well the L-BFGS algorithm recovers the bit-flip rates and
bit-flip correlations for the given data set and codebook. The
stipulated values are drawn with their own fixed random seed, so that
they are never the same draw as one made inside the fits (the draw
behind the scaling factor of scaled true counts, or the optimizer's
starting point), even when `stip_fliprate_priors` and `fliprate_priors`
are the same. In the simulations, the count given for each gene in
`STdata` is taken as its true count and each blank's true count is zero.
If `STdata` holds the counts of a real run, then, no simulated gene is
absent and a gene with a low count is truly expressed at a low level by
construction, which makes the benchmark uninformative about the
estimates for low-count genes; to test those, pass an `STdata` whose
gene counts are a truth stipulated independently of any observed counts,
with some genes at zero (the benchmarking tutorial shows how). The
blanks' counts in `STdata` are used only to set the default number of
empty spots. Also, `fitted_true_counts` sets how the fits to the
simulated data handle true counts, exactly as in `misread.qc`.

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
  fitted_true_counts = TRUE,
  verbose = TRUE,
  empty_sites = TRUE,
  stip_empty_sites = NULL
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
  the detected core count. Forking goes through R's own `parallel`
  package. On macOS that package can, rarely, crash or hang the R
  session while forking if another loaded package is running a
  background thread (seen with the timer thread of the `cli` package,
  which is loaded with ggplot2, and so with flipFISH). The fault is not
  in flipFISH and does not alter results: a run either finishes or fails
  visibly. To avoid it, set the environment variable `CLI_NO_THREAD=1`
  before starting R (e.g., `CLI_NO_THREAD=1 Rscript myscript.R`, or a
  line `CLI_NO_THREAD=1` in `~/.Renviron`), or use `n_forks = 1`.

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
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
  lets that seed be changed with its `init_seed` argument), while later
  restarts each use a different (but still deterministic, not
  system-random) seed. The best (lowest msle) result found across all
  restarts is kept. Default 1 (single, fixed-seed run).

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

- fliprate_priors:

  Structured prior list on flip rates and bit-flip correlations (mirrors
  the C++ `FlipRatePriors` struct, plus possibly additional terms to
  construct `sdcorr_pairs` from `bit_org`); see the "Flip-rate priors"
  section below for the full element list.

- stip_fliprate_priors:

  Priors used ONLY for drawing the simulated "true" flip
  rates/correlations (the `fr_stip` returned value), as opposed to
  `fliprate_priors`, which is used for fitting as usual. Default
  [`list()`](https://rdrr.io/r/base/list.html): truth is drawn from
  `fliprate_priors` itself (with its tiered correlation sds when
  `bit_org` is given), i.e. truth and fit share one prior, a matched
  benchmark. A structured truth by imaging round and color channel is
  drawn instead if `stip_fliprate_priors` contains
  `use_latent_structure = TRUE` (needs `bit_org`; see `round_corr_sd`,
  `channel_rho`, `w_round` and `w_channel` under "Flip-rate priors" in
  the help of
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)):
  each pair sharing a round gets `w_round` times a random correlation,
  every pair sharing only a color channel gets `w_channel * channel_rho`
  (0.05 at the defaults), and every other pair gets zero. Up to 12
  December 2026 (version 1.2 as first released), an empty
  `stip_fliprate_priors` together with `bit_org` gave that structured
  truth, with the package's default flip-rate priors. Pass a different
  list here – e.g. from
  [`build_corr_priors()`](https://oviedolab.org/flipFISH/reference/build_corr_priors.md)
  with a near-zero `sd_other`, to simulate a correlation structure (such
  as bit pairs sharing an imaging round/channel) – while fitting with a
  different prior (e.g. an unstructured one, or one with different tier
  weights) via `fliprate_priors`. This is what lets `sim.benchmark` test
  whether a structured fitting prior actually helps when the simulated
  truth really has that structure, as opposed to when it doesn't.

- weights:

  List with elements `blank`, `prior`, `dispersion`, `erc`, and
  `feasibility` (defaults 10, 0.5, 0.5, 0, 0; any element not given
  takes its default): `blank` up-weights blank barcodes' counts in the
  fit objective; `prior` and `dispersion` scale the Gaussian-prior and
  dispersion penalty (respectively) on flip rates and bit-flip
  correlations from `fliprate_priors` (0 disables); `erc` weights the
  read-count (i.e., uncorrected) msle term combined with the
  corrected-count msle when `STdata` includes `counts_uncorrected` (0
  disables, so only the corrected-count msle is used; available with
  both scaled and fitted true counts); `feasibility` penalizes bit-flip
  correlations for requiring a large correction before they could be
  realized as an actual (PSD) per-barcode correlation structure (0
  disables). Any element omitted from the supplied list falls back to
  its default.

- fitted_true_counts:

  Logical; how the true count of each gene is handled (see the "True
  counts" section below). If `TRUE` (the default), true counts are
  *fitted*: solved for at every objective evaluation so that each gene's
  expected corrected count equals its observed corrected count, with a
  true count of zero for any gene whose observed count is already
  exceeded by the misreads and background expected on its barcode. If
  `FALSE`, true counts are *scaled*: the observed corrected count, less
  expected background, times a single factor shared by all genes and set
  once, before fitting. Blanks have a true count of zero either way.
  (The default was `FALSE` until December 2026.)

- verbose:

  Logical; if `TRUE` (the default), progress reports are printed to the
  console. Set to `FALSE` to run silently.

- empty_sites:

  Logical; whether to model background, i.e., spots which come from no
  transcript at all (see the "Background from empty spots" section
  below). If `TRUE` (the default), spots with no transcript (empty
  spots) are added to the model, which adds one parameter to the fit:
  the number of empty spots. If `FALSE`, every spot is taken to come
  from a transcript, so that every spot on a blank is a misread.

- stip_empty_sites:

  Number of empty spots in the simulated truth, i.e., of spots with no
  transcript, which are read as bit flips from all zeros and yield
  background spots on whatever barcode their read is corrected to (see
  the "Background from empty spots" section of
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)).
  The default, `NULL`, sets the number from the data: it is the number
  at which, under the stipulated flip rates and correlations, the blanks
  are expected to total what was observed, i.e., the observed blank
  total less the misreads expected on blanks, divided by the probability
  that an empty spot is decoded as a blank (zero if misreads alone
  already reach the observed total). The number used is returned as
  `empty_sites_stip`. Supply 0 to simulate no background, so that every
  simulated spot comes from a transcript. Whether the *fit* models empty
  spots is set separately, by `empty_sites`.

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

- `empty_sites_stip`, `ebc_exp`: The stipulated number of empty spots,
  and a vector giving the background count analytically expected for
  each barcode given it and `fr_stip` (included in `erc_exp` and
  `ecc_exp`).

- `obc_sim`: Integer matrix giving the background count observed for
  each barcode (columns) in each simulation (rows), i.e., the simulated
  empty spots decoded as that barcode (included in `orc_sim` and
  `occ_sim`).

- `ebc_est`, `empty_sites_est`: A matrix giving the background count
  implied by the fit for each barcode (columns) in each simulation
  (rows), and a vector giving the fitted number of empty spots in each
  simulation; `NA` when `empty_sites = FALSE`.

- `msle_est`: A vector giving, for each simulation, the minimal mean
  squared log error found by `misread.qc`.

- `msle_stip`: A vector giving, for each simulation, the value of the
  same objective function evaluated at the stipulated values `fr_stip`.
  If `msle_stip` is lower than `msle_est`, the optimizer failed to find
  a point it should have preferred; if `msle_stip` is higher, the
  objective's optimum for that simulated data set is not at the
  stipulated values.

## True counts

Blanks have a true count of zero. For genes there are two options, set
by `fitted_true_counts`:

- **Fitted true counts** (`TRUE`, the default): at every evaluation of
  the objective, each gene's true count is solved for as the
  non-negative value at which its expected corrected count equals its
  observed corrected count, given the current flip rates, correlations,
  and number of empty spots. A gene whose observed count is already
  exceeded by the misreads expected from the other genes, together with
  the background expected on its barcode, gets a true count of zero, and
  hence a PPV of zero. Gene counts are then matched exactly (or
  overshot, for genes with a true count of zero), so the flip rates and
  correlations are informed by the blanks and by the zero-count genes;
  up-weighting blanks (`weights$blank`) matters correspondingly more.
  The gradient used by L-BFGS accounts for the movement of the true
  counts with the parameters.

- **Scaled true counts** (`FALSE`): each gene's true count is its
  observed corrected count, less the background expected on its barcode
  (floored at zero), times a single factor, the same for every gene,
  which allows for the spots lost in decoding. The factor is computed
  once, before fitting, from one draw of flip rates from
  `fliprate_priors` (made with a fixed random seed, so that results are
  reproducible). True counts are thus assumed proportional to observed
  counts less background, and the overall level of misread loss, and
  with it the overall level of the fitted flip rates, is fixed in
  advance by that one draw, whatever the data say. For a gene which is
  absent or nearly absent from the tissue the assumption of
  proportionality fails: its observed count, made up of misreads and
  background, is taken as evidence of true expression, and its PPV is
  overstated.

Fitted true counts became the default in December 2026. They are the
option under which the method was validated: in simulations on the
28-bit/819-barcode codebook used in development, with truth set
independently of the observed counts and with background, a cutoff of
0.8 on PPV estimated with fitted true counts separated low-count genes
of high and low true PPV, which no cutoff on count can do, when the data
were simulated from the model itself, and, for fits to corrected counts
alone, when background was simulated in a way the model does not
describe. Scaled true counts were the original option and are kept for
comparison; on real data they gave PPV higher by about 0.07 on average,
nearly all of it among genes with counts at or below that of the most
numerous blank. Four cautions apply. First, a gene with a count at or
below the level of the blanks can still receive a PPV which is too high:
in the harder simulations estimates for such genes ran high, and in one,
built on a decoder and filter unlike anything the model describes,
nearly as many truly bad as truly good low-count genes had an estimate
of 0.8 or more. Second, with fitted true counts the gene counts leave no
residual, so the parameters rest on the blanks and the zero-count genes,
and PPV is more sensitive to the weight on the blanks and to which
blanks are available than with scaled true counts. Third, the overall
level of the flip rates is held by the prior more than by the counts
under either option. Fourth, fitting uncorrected counts as well
(`weights$erc` above zero) made the estimates worse, not better,
whenever background was not simulated from the model itself, because
background is decoded as an exact read far more often than the model
allows; fitting corrected counts alone is recommended. The true counts
themselves (`count_true` in the returned `STdata`) should be read as
rough under either option. The DG method
([`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md))
fits true counts by default as well, by repeated simulation (see its
`control$fitted_true_counts`);
`control = list(fitted_true_counts = FALSE)` gives scaled true counts
there.

## Flip-rate priors

`fliprate_priors` (and, where applicable, `stip_fliprate_priors`) is a
structured prior list on flip rates and bit-flip correlations (mirrors
the C++ `FlipRatePriors` struct, plus possibly additional terms to
construct `sdcorr_pairs` from `bit_org`), with elements:

- `expected10`: Expected rate at which 1 bits flip to 0s. Default 0.10.

- `expected01`: Expected rate at which 0 bits flip to 1s. Default 0.05.

- `sd10`: Standard deviation (sd) of the 1-to-0 flip rate, on the scale
  of the rate itself. Default 0.05.

- `sd01`: sd of the 0-to-1 flip rate, on the scale of the rate itself.
  Default 0.025.

- `expectedcorr`: Expected baseline flip-correlation between bits,
  before considering channels and rounds. Default 0.0.

- `sdcorr`: sd of flip-correlation between bits, before considering
  channels and rounds. Default 0.2.

- `round_corr_sd`: sd fed into each round's own local correlation draw.
  Default 0.2. This and the next three elements are used only to draw a
  structured truth for `sim.benchmark()`, when its
  `stip_fliprate_priors` contains `use_latent_structure = TRUE` (with
  `bit_org`); they play no part in the prior penalty or in the draws
  made for fitting.

- `channel_rho`: Equicorrelation value shared by every pair within a
  channel, before w_channel scaling (must be \>= -1/(m-1) for the
  smallest channel group of size m). Default 0.5.

- `w_round`: Fraction of each bit's variance attributed to round
  membership (0 disables the round tier). Default 0.7.

- `w_channel`: Fraction attributed to channel membership (0 disables the
  channel tier); w_round + w_channel must be \<= 1. Default 0.1.
  (Structured truth for `sim.benchmark()` only, as for `round_corr_sd`.)

- `sd_round`: For use with bit_org; Prior sd for bit pairs sharing an
  imaging round (tier 1, widest/most permissive). Default 0.2 (matches
  the package's prior `sdcorr` default).

- `sd_channel`: For use with bit_org; Prior sd for bit pairs sharing a
  color channel but not a round (tier 2). Default 0.1.

- `sd_other`: For use with bit_org; Prior sd for all remaining bit
  pairs, those sharing neither an imaging round nor a color channel
  (tier 3). Default 0 (from version 1.3; 0.01 before), which holds their
  correlations at `expectedcorr`.

A standard deviation of zero (for `sdcorr`, any of the three tiers, or
any entry of `sdcorr_pairs`) fixes that pair's two correlations at
`expectedcorr` in both
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
and
[`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md):
they are not drawn, not fitted or walked, and not penalized, and in
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
they add nothing to the interval for PPV. So `sd_other = 0` with
`bit_org`, the default, gives a model in which only bits sharing an
imaging round or a color channel have correlated flips, and `sdcorr = 0`
without `bit_org` (or all three tiers zero with it) gives independent
flips. A truth drawn for `sim.benchmark()` from such a prior has those
correlations at `expectedcorr` too.

Any element omitted from the supplied list falls back to its default.
These values are used as the Gaussian prior-penalty term (when
`weights$prior` or `weights$dispersion` are non-zero) and to draw the
initial parameter point(s) before fitting begins. In such draws each
correlation is not itself a Gaussian draw: one value per pair is drawn
with the pair's prior sd and placed below the unit diagonal of a
lower-triangular matrix \\L\\, and the correlations are read from
\\LL^T\\ scaled to a unit diagonal, which keeps them a valid correlation
matrix. This narrows wide tiers and widens narrow ones: with the default
tiers (sds 0.2, 0.1 and 0) on the 28-bit codebook used in development,
the drawn correlations have sds of about 0.18 and 0.093, and those of
the third tier are held at `expectedcorr` (with a third tier of 0.01,
the default before version 1.3, the sds were about 0.18, 0.094 and
0.016). Flip rates are on one scale in both uses: the penalty is
Gaussian on the rate itself, with mean `expected10` (`expected01`) and
standard deviation `sd10` (`sd01`), and random draws are made as squares
of Gaussians parameterized so that the drawn rates have that same mean
and standard deviation (a standard deviation above \\\sqrt{2}\\ times
the mean is drawn as that limit). The default means follow published
estimates for MERFISH, in which 1-to-0 flips are about twice as frequent
as 0-to-1 flips. When `bit_org` is also supplied, `latent_bit_round` and
`latent_bit_channel` will be extracted automatically and `sdcorr_pairs`
will be automatically built from these two factors plus the values for
`sd_round`, `sd_channel`, and `sd_other` (see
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
#>  0.088619092  0.231857708  0.088905078  0.104681106  0.057443633  0.103710540 
#>  rate01_bit1  rate01_bit2  rate01_bit3  rate01_bit4  rate01_bit5  rate01_bit6 
#>  0.062809332  0.043596706  0.022712047  0.057504491  0.062020767  0.073591522 
#>       corr_1       corr_2       corr_3       corr_4       corr_5       corr_6 
#> -0.174097758  0.080225969 -0.118933485  0.036452779 -0.387010401  0.044827080 
#>       corr_7       corr_8       corr_9      corr_10      corr_11      corr_12 
#>  0.385118488 -0.272573321  0.168976602  0.115560346 -0.062734955 -0.004654468 
#>      corr_13      corr_14      corr_15      corr_16      corr_17      corr_18 
#>  0.019231338  0.028631393 -0.082690185  0.164383122  0.036476237  0.062390933 
#>      corr_19      corr_20      corr_21      corr_22      corr_23      corr_24 
#> -0.054563166  0.197937672  0.082684902  0.300612261  0.278816114 -0.183068816 
#>      corr_25      corr_26      corr_27      corr_28      corr_29      corr_30 
#> -0.194857757  0.124969217 -0.068591435  0.076421368 -0.331944040  0.028212715 
```
