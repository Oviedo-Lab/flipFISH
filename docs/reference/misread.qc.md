# Run misread QC analysis on summary stats data from spatial transcriptomics experiment

This function takes summary statistics (`STdata`) from a FISH-based
spatial transcriptomics experiment and the barcode codebook (including
blanks labelled with "Blank") and runs L-BFGS (via NLopt) to make a
best-fit estimate of the bit-flip rates and correlations and, by
default, of the number of empty spots, i.e., spots with no transcript,
some of which are nonetheless decoded as a barcode (background; see the
"Background from empty spots" section below), and then uses the delta
method to estimate a 95% confidence interval for the positive predictive
value of each barcode. The estimation uses an analytic conditional
probability model to compute, for each barcode *b*, values expected
based on bit-flip rates and bit-flip correlations, for:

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
  fitted_true_counts = TRUE,
  init_seed = NULL,
  verbose = TRUE,
  empty_sites = TRUE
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

- empty_sites:

  Logical; whether to model background, i.e., spots which come from no
  transcript at all (see the "Background from empty spots" section
  below). If `TRUE` (the default), spots with no transcript (empty
  spots) are added to the model, which adds one parameter to the fit:
  the number of empty spots. If `FALSE`, every spot is taken to come
  from a transcript, so that every spot on a blank is a misread.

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
  probability model at the fitted `fliprates` (`CR` is the expected read
  count over the expected corrected count; with `maxHam = 1` it is the
  confidence ratio of Moffitt and Zhuang (2016), who offer it as a
  qualitative measure, not the proportion of a barcode's counts which
  are correct), plus a 95% confidence interval on `PPV` (`PPV_lower` and
  `PPV_upper`) from a delta-method (Laplace) approximation. This
  approximation works by propagating uncertainty in the fitted flip-rate
  and correlation parameters through to PPV, via a Gauss-Newton
  information matrix truncated to its well-conditioned directions,
  rather than treating PPV as a simple binomial proportion. With fitted
  true counts, the interval also accounts for how the true counts move
  with those parameters; in neither case does it include sampling noise
  in the observed counts. The interval is a heuristic: its variance is
  scaled by the final objective with no division by residual degrees of
  freedom, which by least-squares theory overstates it, while the
  directions dropped from the truncated information matrix, the bias the
  prior introduces, and the noise in the counts are not represented,
  which understate it. Its coverage is known only from simulation (near
  nominal where the model held). Column names are: "erc", "ecc", "ehc",
  "CR", "PPV", "PPV_lower", "PPV_upper".

- `msle`: a single numeric value, the minimal mean squared log error
  found by the L-BFGS optimization of the flip rates and bit-flip
  correlations.

- `empty_sites`: (only when `empty_sites = TRUE`) a single numeric
  value, the estimated number of empty spots.

- `background`: (only when `empty_sites = TRUE`) a data frame, one row
  per barcode (genes and blanks), giving the expected background count
  (`ebc`, the number of background spots expected on the barcode), and
  the shares of the expected corrected count made up of background
  (`background_share`) and of misreads of other genes' transcripts
  (`misread_share`). One minus `PPV` is the sum of the two shares.

## Details

From version 1.2 the default weights are those of the configuration
recommended and validated in simulation,
`weights = list(blank = 10, prior = 0.5, dispersion = 0.5)`; before,
they were 1, 0 and 0, i.e. no penalties and no up-weighting of the
blanks. For a codebook with many more parameters than blanks (as with
the 28-bit/819-barcode codebook used in development: 812 flip rates and
correlations, 344 of them fitted with `bit_org`, against 98 blanks), a
fit made without penalties can reproduce the blank counts all but
exactly without being right. The rest of the recommended configuration
is `bit_org` supplied where the imaging organization of the bits is
known, fitted true counts, empty spots, and corrected counts alone.
Fitting read counts as well (`weights$erc` above zero) is not
recommended at present; see the "True counts" section.
[`feasibility.check()`](https://oviedolab.org/flipFISH/reference/feasibility.check.md)
gives a diagnostic for a finished fit.

The expected counts depend on the true count of each barcode, i.e., on
the number of its spots actually present before any are lost or gained
through misreads. True counts are not observed. They are either *fitted*
along with the flip rates (the default) or *scaled* from the observed
counts (`fitted_true_counts = FALSE`); see the "True counts" section
below.

## Bit-flip correlations and the order of the bits

In the conditional probability model the bits are taken in order (the
order of the codebook's columns), and a correlation \\c\\ between bits
\\j' \< j\\ divides the probability that bit \\j\\ flips by \\1 - c\\
when bit \\j'\\ has flipped. A correlation is therefore not a Pearson
correlation, though it shares the sign of one, and with nonzero
correlations the model depends on the order of the bits: relabeling them
changes the expected counts. The dichotomized Gaussian method
([`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md))
has no such dependence. The two methods make the same predictions when
flips are independent, differ little at correlations of the size fitted
to real data, and gave close estimates of PPV when fit to the same real
data, which suggests that the dependence on bit order is small in
practice; it has not been tested directly by refitting with the bits
reordered.

## Background from empty spots

A spot need not come from a transcript: autofluorescence, unbound probe,
or the light of neighboring transcripts can lead a decoder to call a
barcode where there is no transcript of it. With `empty_sites = TRUE`,
such background is modeled with the same bit-flip parameters as
misreads. A spot with no transcript has a true binary series of all
zeros, so each of its bits flips at its 0-to-1 rate (with the
correlations which apply to bits that are truly 0), and it becomes a
background spot of a barcode if enough of its bits flip for its read to
be corrected to that barcode. The only new parameter is the number of
empty spots, which is estimated along with the flip rates and
correlations (it has no prior, and starts at the value at which
background accounts for half of the observed blank counts). The expected
corrected and read counts of every barcode then include its expected
background, and with scaled true counts the true count of a gene becomes
the scaling factor times its observed count less its expected background
(floored at zero), recomputed as the fit proceeds. A limitation:
decoders which normalize the luminance of a spot before matching it to a
barcode produce exact reads of background far more often than a sequence
of flips from all zeros allows, so the model can be expected to describe
how many background spots fall on each barcode better than what
proportion of them are exact reads. In
[`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md),
empty spots are simulated like any other spots, as dichotomized
Gaussians whose true series is all zeros, and their number is walked
along with the flip rates and correlations; as each step then simulates
the empty spots of the run (scaled to `N_cells`), a step costs more the
more of them there are.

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
  structured truth for
  [`sim.benchmark()`](https://oviedolab.org/flipFISH/reference/sim.benchmark.md),
  when its `stip_fliprate_priors` contains `use_latent_structure = TRUE`
  (with `bit_org`); they play no part in the prior penalty or in the
  draws made for fitting.

- `channel_rho`: Equicorrelation value shared by every pair within a
  channel, before w_channel scaling (must be \>= -1/(m-1) for the
  smallest channel group of size m). Default 0.5.

- `w_round`: Fraction of each bit's variance attributed to round
  membership (0 disables the round tier). Default 0.7.

- `w_channel`: Fraction attributed to channel membership (0 disables the
  channel tier); w_round + w_channel must be \<= 1. Default 0.1.
  (Structured truth for
  [`sim.benchmark()`](https://oviedolab.org/flipFISH/reference/sim.benchmark.md)
  only, as for `round_corr_sd`.)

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
`expectedcorr` in both `misread.qc()` and
[`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md):
they are not drawn, not fitted or walked, and not penalized, and in
`misread.qc()` they add nothing to the interval for PPV. So
`sd_other = 0` with `bit_org`, the default, gives a model in which only
bits sharing an imaging round or a color channel have correlated flips,
and `sdcorr = 0` without `bit_org` (or all three tiers zero with it)
gives independent flips. A truth drawn for
[`sim.benchmark()`](https://oviedolab.org/flipFISH/reference/sim.benchmark.md)
from such a prior has those correlations at `expectedcorr` too.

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

qc <- misread.qc(STdata, codebook, n_forks = 1, max_flips = 2, maxeval = 20, verbose = FALSE)
qc$fliprates
#>   rate10_bit1   rate10_bit2   rate10_bit3   rate10_bit4   rate10_bit5 
#>  0.1171897870  0.0843916614  0.1022391920  0.0920594067  0.0944723378 
#>   rate10_bit6   rate01_bit1   rate01_bit2   rate01_bit3   rate01_bit4 
#>  0.0894067975  0.0610264334  0.0292029337  0.0454343377  0.0412659830 
#>   rate01_bit5   rate01_bit6        corr_1        corr_2        corr_3 
#>  0.0823370413  0.0527139039 -0.0061421709  0.0295343613  0.0115140812 
#>        corr_4        corr_5        corr_6        corr_7        corr_8 
#> -0.0232833827  0.0020990169  0.0281354595  0.0238417608 -0.0018107856 
#>        corr_9       corr_10       corr_11       corr_12       corr_13 
#> -0.0094104727  0.0302905654 -0.0266673023 -0.0432478667  0.0148616281 
#>       corr_14       corr_15       corr_16       corr_17       corr_18 
#>  0.0316913273  0.0007517627 -0.0282880751 -0.0284972711 -0.0114293511 
#>       corr_19       corr_20       corr_21       corr_22       corr_23 
#>  0.0348152107  0.0038875088  0.0220619157  0.0312223936 -0.0086745734 
#>       corr_24       corr_25       corr_26       corr_27       corr_28 
#> -0.0149758394  0.0339469959  0.0231610849  0.0143977738  0.0015275448 
#>       corr_29       corr_30 
#>  0.0178105458 -0.0008021663 
qc$erctc_plus
#>             erc       ecc      ehc        CR       PPV PPV_lower PPV_upper
#> Gene2  517.0395 790.00000 772.4524 0.6544803 0.9777879 0.9680978 0.9874779
#> Gene1  303.8053 480.00000 441.6929 0.6329277 0.9201936 0.9058321 0.9345552
#> Blank1   0.0000  41.68018   0.0000 0.0000000 0.0000000 0.0000000 0.0000000
#> Blank2   0.0000  20.38193   0.0000 0.0000000 0.0000000 0.0000000 0.0000000
```
