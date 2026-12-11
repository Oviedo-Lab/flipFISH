# Helper function to build a tiered Gaussian prior on bit-flip correlations from imaging-round plus channel structure

Helper function to build a tiered Gaussian prior on bit-flip
correlations from imaging-round plus channel structure

## Usage

``` r
build_corr_priors(bit_org = NULL, fliprate_priors = list())
```

## Arguments

- bit_org:

  Optional data frame (or matrix) with one row per bit (columns
  `imagingRound` and `color`) giving the imaging-round plus
  color-channel structure of the codebook, used to enrich
  `fliprate_priors` with tiered correlations (`sdcorr_pairs`) via
  `build_corr_priors()`. Default `NULL` leaves `sdcorr_pairs` empty (no
  correlation structure). Tiered values for use with `bit_org` structure
  are set via entries `sd_round`, `sd_channel`, and `sd_other` in
  `fliprate_priors` (see the "Flip-rate priors" section below).

- fliprate_priors:

  A `fliprate_priors` list (see the "Flip-rate priors" section below for
  the full element list). If it does not contain `sd_round`,
  `sd_channel`, or `sd_other`, default values (of 0.2, 0.1, and 0.01,
  respectively) are provided.

## Value

The original input `fliprate_priors`, minus `sd_round`, `sd_channel`,
and `sd_other` (if provided), and enriched with `latent_bit_round`,
`latent_bit_channel`, and `sdcorr_pairs` (if `bit_org` supplied).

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
initial parameter point(s) before fitting begins. Flip rates are on one
scale in both uses: the penalty is Gaussian on the rate itself, with
mean `expected10` (`expected01`) and standard deviation `sd10` (`sd01`),
and random draws are made as squares of Gaussians parameterized so that
the drawn rates have that same mean and standard deviation (a standard
deviation above \\\sqrt{2}\\ times the mean is drawn as that limit). The
default means follow published estimates for MERFISH, in which 1-to-0
flips are about twice as frequent as 0-to-1 flips. When `bit_org` is
also supplied, `latent_bit_round` and `latent_bit_channel` will be
extracted automatically and `sdcorr_pairs` will be automatically built
from these two factors plus the values for `sd_round`, `sd_channel`, and
`sd_other` (see `build_corr_priors()`).

## Examples

``` r
# Minimal three-round, two-channel bit organization for a 6-bit codebook
bit_org <- data.frame(
  imagingRound = c(0, 0, 1, 1, 2, 2),
  color        = c("A", "B", "A", "B", "A", "B")
)
build_corr_priors(
  bit_org         = bit_org,
  fliprate_priors = list(w_round = 0.6, w_channel = 0.2)
)
#> $w_round
#> [1] 0.6
#> 
#> $w_channel
#> [1] 0.2
#> 
#> $latent_bit_round
#> [1] 1 1 2 2 3 3
#> 
#> $latent_bit_channel
#> [1] 1 2 1 2 1 2
#> 
#> $sdcorr_pairs
#>  [1] 0.20 0.10 0.01 0.01 0.10 0.20 0.10 0.01 0.10 0.01 0.01 0.10 0.01 0.10 0.20
#> 
```
