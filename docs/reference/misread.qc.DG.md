# Run misread QC analysis using the dichotomized-Gaussian (DG) spot-simulation plus MCMCSA method

`misread.qc.DG()` implements correlated-Gaussian-noise spot simulations
("dichotomized Gaussians"), decoded and compared against `STdata`'s
observed barcode counts via a Markov Chain Monte Carlo with Simulated
Annealing (MCMCSA) search over bit-flip rates and bit-flip correlations.
The walk has three phases: a flip-rate search, in which simulated and
observed counts are compared by rank; burn-in, which cools the walk
until it ends near a minimum of its objective; and resampling, in which
the current point is recorded again each time a proposal is rejected,
and whose records are summarized in the results.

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
  max_step_size = 0.01,
  min_step_size_divider = 5,
  max_temperature = 0.2,
  min_temperature_scale = 0.5,
  n_tracker_updates = 100,
  N_cells = 1000,
  fliprate_priors = list(),
  weights = list(),
  seed = 726354819,
  verbose = TRUE,
  empty_sites = TRUE,
  control = list()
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
  the detected core count. Forking goes through R's own `parallel`
  package. On macOS that package can, rarely, crash or hang the R
  session while forking if another loaded package is running a
  background thread (seen with the timer thread of the `cli` package,
  which is loaded with ggplot2, and so with flipFISH). The fault is not
  in flipFISH and does not alter results: a run either finishes or fails
  visibly. To avoid it, set the environment variable `CLI_NO_THREAD=1`
  before starting R (e.g., `CLI_NO_THREAD=1 Rscript myscript.R`, or a
  line `CLI_NO_THREAD=1` in `~/.Renviron`), or use `n_forks = 1`.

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

  Number of steps to take in the post-burn-in random walk. A step is
  complete only when a proposal is accepted, so this is the number of
  proposals accepted in resampling; the current point is recorded again
  each time one is rejected, and the returned results summarize all of
  these records (see the section "The walk").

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

  Standard deviation of the largest Gaussian proposal for a flip rate;
  proposals for correlations are scaled by the pair's prior standard
  deviation relative to the largest, and the logarithm of the number of
  empty spots takes the flip-rate step. Default 0.01 (0.2 under
  `control$legacy`).

- min_step_size_divider:

  The proposal size falls linearly to
  `max_step_size/min_step_size_divider` over the flip-rate search, and
  again over burn-in. Default 5 (10 under `control$legacy`).

- max_temperature:

  Simulated-annealing temperature at the start of the walk, used only if
  `control$noise_temperature` is `FALSE` (as it is under
  `control$legacy`). Default 0.2.

- min_temperature_scale:

  Used only with `max_temperature`: the temperature is scaled down
  linearly to
  `max_temperature/(min_step_size_divider/min_temperature_scale)` over
  burn-in. Default 0.5.

- n_tracker_updates:

  Number of progress updates to print over the full walk. Default 100.

- N_cells:

  Number of cells to simulate at each step. Default 1000. The paper
  describing flipFISH suggests one to five thousand (its chains used
  3000): more cells make each simulation less noisy but slower. Lowering
  this trades simulation accuracy for speed – useful for
  quick/development runs. Caution: too small a value (a few dozen, on a
  codebook with many bits) can make the MCMCSA walk itself
  pathologically slow rather than just less accurate – the per-step
  simulation becomes so noisy that the acceptance rate can collapse to
  near zero once the annealing temperature cools, requiring many
  thousands of proposals to advance. If a run seems stuck (no progress
  message for a long time), try raising `N_cells` before assuming
  something is wrong.

- fliprate_priors:

  Structured prior list on flip rates and bit-flip correlations (mirrors
  the C++ `FlipRatePriors` struct, plus possibly additional terms to
  construct `sdcorr_pairs` from `bit_org`); see the "Flip-rate priors"
  section below for the full element list.

- weights:

  List with elements `max_blank`, `min_blank`, `prior`, `dispersion`,
  `feasibility`. `max_blank` and `min_blank` give the weight on blanks
  in the objective, which runs linearly from `max_blank` to `min_blank`
  over the flip-rate search, again over burn-in, and is held at
  `min_blank` for resampling. Both default to 10, but `max_blank` is
  capped at `N_genes/N_blanks + 1`, so with fewer than nine genes per
  blank the weight rises to 10 within each of the first two phases (from
  8.36 for the codebook of the paper). `prior` and `dispersion`, both
  0.5 by default, are the weights of the same Gaussian-prior and
  dispersion penalties as in
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md);
  the default temperature of the resampling phase is set from `prior`,
  and with `prior = 0` it stays at the temperature at which burn-in
  ended. `feasibility` (default 0) penalizes correlations which need a
  large correction before they can be realized as a Gaussian correlation
  structure. Under `control$legacy` the defaults are
  `N_genes/N_blanks + 1`, 2, 0, 0 and 0.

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

- empty_sites:

  Logical; whether to model background from empty spots (see the
  "Background from empty spots" section of
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)).
  If `TRUE` (the default), empty spots are simulated at every step, in
  the number currently proposed for the run scaled to `N_cells`, and the
  true rate of each gene is its observed rate less the rate of
  background simulated on its barcode. If `FALSE`, every simulated spot
  comes from a transcript.

- control:

  List of options for the walk; any not given takes the default stated
  here, which is the setting used in the paper. `legacy` (logical): if
  `TRUE`, the walk is that of versions 1.0 and 1.1: every option below
  is off or at its earlier value unless given explicitly (rejected
  proposals not counted, scaled true counts, the earlier weighting of
  the msle, no shared random numbers, temperatures from
  `max_temperature`, a fresh prior draw and held mean flip rates at
  burn-in, a rising number of parameters perturbed, and a step for empty
  spots ten times the flip-rate step), and the defaults of
  `max_step_size`, `min_step_size_divider`, `weights` and
  `fliprate_priors` are the earlier ones. `fitted_true_counts` (default
  `TRUE`): fit each gene's true rate at every simulation, by repeating
  the simulation on the same random numbers and rescaling the rate until
  the gene's simulated count matches its observed count, with a rate of
  zero for a gene whose observed count is already covered by simulated
  misreads and background (the counterpart of
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
  fitted true counts); if `FALSE`, true counts are scaled.
  `n_true_count_iter` (default 3): the number of times the true rates
  are rescaled per evaluation with fitted true counts; the simulation is
  run once more than this (four times at the default), and the last run
  is the one scored. `cp_objective` (default `TRUE`): weight and
  normalize the msle as
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
  does (gene weight 1, blank weight as set by `weights`, divided by the
  sum of the weights), so that the two methods' values are on one scale.
  `shared_seed` (default `TRUE`): compare each proposal with the current
  point simulated afresh on the same random numbers as the proposal (two
  evaluations per proposal), in place of the value the current point
  received when it was accepted. `noise_temperature` (default `TRUE`):
  set temperatures from the simulation noise of the data term, measured
  over `n_noise_sims` (default 10) simulations at the start of the
  flip-rate search and again at the start of burn-in, falling from
  `temp_start_mult` (default 5) to `temp_end_mult` (default 0.5) times
  it within a phase; `max_temperature` and `min_temperature_scale` are
  then ignored. `temp_log_ramp` (default `TRUE`): the temperature falls
  geometrically within a phase, not linearly. `burnin_temp_end` (default
  \\0.02/n\\, for \\n\\ the number of flip rates and correlations): the
  temperature at the end of burn-in. `resample_temp_prior` (default
  `TRUE`): hold the resampling phase at a temperature of \\2
  w\_{prior}/n\\. `adapt_temperature` (default `FALSE`): if `FALSE`, the
  periodic check of the acceptance rate changes the proposal size only
  (down 10% under an acceptance rate of 0.2, up 10% over 0.3) and never
  the temperature. `adapt_every` (default 10): about how many steps pass
  between those checks; 0 ties them to the progress reports.
  `burnin_from_search` (default `TRUE`): burn-in starts where the
  flip-rate search ended, with every correlation set to zero, in place
  of a fresh draw from the prior. `hold_burnin_means` (default `FALSE`):
  if `TRUE`, every burn-in proposal is shifted so that its mean flip
  rates equal those found by the search. `move_fraction` (default 0.1):
  the share of the bits, and of the bit pairs, perturbed in each
  proposal, chosen at random each time; unset, the number perturbed
  rises within each phase from one to all. `bg_step_factor` (default 1):
  the proposal size for the logarithm of the number of empty spots, as a
  multiple of the flip-rate step. `count_rejections` (default `TRUE`):
  in resampling, record the current point again each time a proposal is
  rejected, as a Metropolis chain does, so that each point is weighted
  by how long the walk stays at it; resampling then starts from its own
  first accepted proposal, and the first proposal of burn-in is accepted
  or rejected like any other. If `FALSE`, the walk is that of versions
  1.2 and 1.3: each accepted point counts once, the last step of burn-in
  counts among the resamples, and the first proposal of burn-in is
  accepted without test. (With `shared_seed = FALSE` that proposal is
  always accepted, because the current point's score is from the
  search's objective, not burn-in's.)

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
  entry is the median of that parameter over the records of the
  post-burn-in `resamples` window, rather than an L-BFGS optimum.

- `erctc_plus`: a data frame, one row per barcode (genes and blanks),
  with the same seven columns as
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
  own `erctc_plus` ("erc", "ecc", "ehc", "CR", "PPV", "PPV_lower",
  "PPV_upper") – but `erc`, `ecc`, and `ehc` are the median simulated
  read/corrected/hit count over the records of the post-burn-in
  `resamples` window (not an analytic expectation), `CR` and `PPV` are
  derived from those medians, and `PPV_lower` and `PPV_upper` are that
  window's own 2.5%/97.5% empirical quantiles of the PPV ratio over the
  same records – a description of the chain's spread over that window,
  not a posterior or confidence interval (see the section "The walk").
  Blanks get real `erc`, `ecc`, and `CR` values (other barcodes misread
  into them), but `ehc` and `PPV` for blanks will be zero by
  construction, matching
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
  own analytic model: neither method ever assigns blanks any true signal
  to "hit".

- `msle`: a numeric vector, one value per accepted MCMCSA step, of that
  step's simulated-fit mean squared log error (the same quantity the
  MCMCSA acceptance rule minimizes) – `misread.qc.DG()`'s analogue of
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)'s
  single `msle`, but across the whole walk rather than only at
  convergence.

- `msle_data`: the data term of `msle` at each step, i.e. the objective
  less its penalties. `noise_sd`: the standard deviation of the data
  term over repeated simulations, measured at the start of the flip-rate
  search and of burn-in (`NA` if not measured). `temperature_by_step`,
  `step_size_by_step`: the temperature and proposal size at each step,
  after any adjustment. `empty_sites`, `empty_sites_by_step`,
  `background`: the estimated number of empty spots, its value at each
  step, and the background count simulated on each barcode.

- `records_by_step`: an integer vector, one value per accepted MCMCSA
  step, giving the number of times that step's point was recorded: one,
  plus, in resampling, the number of proposals rejected before the next
  was accepted. It is one throughout the flip-rate search and burn-in,
  for the last step of the walk (which ends there), and everywhere with
  `control$count_rejections = FALSE`. The vectors and data frames given
  by step have one entry per accepted step, so to summarize resampling
  from them, repeat each entry this many times, e.g.
  `rep(msle_data, records_by_step)` over the steps of resampling.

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

## Details

From version 1.2 the default walk is the one built for, and run in, the
paper describing flipFISH, with the settings used there; it is described
in the section "The walk" below. Only the length of the chain and the
number of simulated cells are left to the user (and the tiered prior on
correlations used there needs `bit_org`), and the defaults for those are
short: the chains of the paper had `FR_search = 500`, `burnin = 3000`,
`resamples = 1000` and `N_cells = 3000`, and took over a day each for a
codebook of 28 bits and 819 barcodes. Even so, four such chains did not
agree with one another closely enough to meet the criterion set for
them, and
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
remains the recommended way to estimate PPV. The walk of versions 1.0
and 1.1 is available with `control = list(legacy = TRUE)`; its
temperatures are too high for it to lower its objective on a codebook of
several hundred barcodes.

## The walk

Each proposal perturbs a random tenth of the bits and of the bit pairs,
and the logarithm of the number of empty spots. It is compared with the
current point simulated on the same random numbers, and accepted with
probability \\\min(1, \exp(-\Delta E/T))\\, for \\\Delta E\\ the
difference in the penalized objective and \\T\\ the temperature. A walk
held at temperature \\T\\ over \\n\\ parameters does not sit at the
minimum of its objective but about \\T/2\\ above it for each direction
in which the objective curves, and it spreads a parameter the data say
nothing about to a variance of \\nT/(2 w\_{prior})\\, in units of that
parameter's prior variance. A temperature merely of the size of the
simulation noise therefore leaves a walk over several hundred parameters
far above its minimum. So burn-in cools to \\0.02/n\\, at which the walk
sits about 0.004 above the minimum (for the 28-bit codebook used in
development, with 345 parameters walked) and acts as an optimizer, and
resampling is held at \\2 w\_{prior}/n\\, the one temperature at which
the walk spreads an unconstrained parameter by exactly its prior. The
data term of the objective is thus expected to be somewhat higher in
resampling than at the end of burn-in. This reasoning holds for a
Metropolis chain at equilibrium on an objective evaluated without noise,
and the walk is none of these, though in resampling it records its
current point again whenever a proposal is rejected, as a Metropolis
chain does: the proposal size keeps being adjusted through resampling,
the objective is evaluated by simulation (shared random numbers reduce
the noise of the comparison but do not remove it), and successive
resamples are strongly dependent. The temperatures are chosen by it, but
it does not describe the distribution of the resampled steps.

The default prior on correlations differs from that of
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md),
because a correlation means a different thing in each method (a
correlation between reads here; a change in the conditional probability
of a flip there). The defaults here (a standard deviation of 0.02, or
0.02, 0.01 and 0 for the three tiers when `bit_org` is given) are those
of
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
(0.2; 0.2, 0.1 and 0) translated to correlations between reads at the
prior's mean flip rates, and rounded. As in
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md),
a standard deviation of zero holds a pair's correlations at
`expectedcorr`, so by default with `bit_org` only bits sharing an
imaging round or a color channel have correlated flips (0.001 for the
third tier before version 1.3). The section "Flip-rate priors" below is
shared with
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md),
and the correlation defaults it gives (`sdcorr` and the three tiers) are
that function's, not these.

Check a chain before using it: the data term (`msle_data`) should fall
over burn-in and show no trend over resampling, and chains run from
several seeds should agree. Successive resamples are strongly dependent,
so the intervals on PPV are unreliable for short chains.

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
`expectedcorr` in both
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
and `misread.qc.DG()`: they are not drawn, not fitted or walked, and not
penalized, and in
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
they add nothing to the interval for PPV. So `sd_other = 0` with
`bit_org`, the default, gives a model in which only bits sharing an
imaging round or a color channel have correlated flips, and `sdcorr = 0`
without `bit_org` (or all three tiers zero with it) gives independent
flips. A truth drawn for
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

# Tiny schedule and cell count, just to keep the example fast
dg <- misread.qc.DG(
  STdata, codebook,
  resamples = 2, burnin = 2, FR_search = 2, N_cells = 50,
  n_forks = 1, n_tracker_updates = 0, max_calls_per_step = 10, verbose = FALSE
)
dg$fliprates
#>   rate10_bit1   rate10_bit2   rate10_bit3   rate10_bit4   rate10_bit5 
#>  0.0602794969  0.1209916314  0.1064475691  0.1273890152  0.0852671828 
#>   rate10_bit6   rate01_bit1   rate01_bit2   rate01_bit3   rate01_bit4 
#>  0.1016226725  0.0284041465  0.0320048859  0.0182595103  0.0100349212 
#>   rate01_bit5   rate01_bit6        corr_1        corr_2        corr_3 
#>  0.1261384427  0.0313106100 -0.0038336205  0.0000000000  0.0000000000 
#>        corr_4        corr_5        corr_6        corr_7        corr_8 
#>  0.0000000000  0.0004744476  0.0000000000  0.0000000000  0.0048676350 
#>        corr_9       corr_10       corr_11       corr_12       corr_13 
#>  0.0000000000  0.0026659784  0.0000000000 -0.0087437823  0.0131047208 
#>       corr_14       corr_15       corr_16       corr_17       corr_18 
#>  0.0000000000  0.0000000000 -0.0005014293  0.0000000000  0.0000000000 
#>       corr_19       corr_20       corr_21       corr_22       corr_23 
#>  0.0000000000  0.0014724179  0.0000000000  0.0000000000 -0.0036044475 
#>       corr_24       corr_25       corr_26       corr_27       corr_28 
#>  0.0000000000  0.0015202258  0.0000000000 -0.0043599344 -0.0033691860 
#>       corr_29       corr_30 
#>  0.0000000000  0.0000000000 
```
