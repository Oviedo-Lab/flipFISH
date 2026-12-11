# Check how far a fit's bit-flip correlations are from a realizable set

The conditional probability model of
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
is a valid probability model whatever the values of its bit-flip
correlations, since it builds the probability of a pattern of flips as a
product of conditional probabilities. Read as pairwise correlations,
however, the fitted values need not be ones which any joint distribution
of correlated Gaussian luminances could produce. This function measures
the gap. For each barcode it does what the dichotomized Gaussian method
of
[`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md)
would do with the fitted correlations: build the Gaussian correlation
matrix they call for, replace it with the nearest valid (positive
semi-definite) correlation matrix, and convert back to the correlations
between bit flips which that matrix actually delivers. The value
returned is the mean squared difference between the correlations asked
for and those delivered, i.e., the quantity which `weights$feasibility`
penalizes in both fitting functions.

## Usage

``` r
feasibility.check(qc, codebook, max_fs_bc = NULL)
```

## Arguments

- qc:

  Output of
  [`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
  or
  [`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md)
  (a list with a `fliprates` element), or a numeric vector laid out as
  that element is: one 1-to-0 rate per bit, one 0-to-1 rate per bit,
  then two correlations per pair of bits.

- codebook:

  Binary matrix or data frame of barcodes (rows) by bits (columns), as
  passed to the fitting function.

- max_fs_bc:

  Number of barcodes over which the gap is averaged. Default `NULL` uses
  every barcode, so that the value does not depend on the order of the
  codebook's rows. (Inside a fit the term is estimated on a subsample,
  set by the fitting function's own `max_fs_bc`.)

## Value

A list with elements `penalty`, the mean squared difference between the
correlations asked for and those delivered, and `rms_gap`, its square
root (on the scale of a correlation).

## Details

A value near zero says the fitted correlations are (almost) jointly
realizable. A large value says the fit has been driven to correlations
which could not arise from the noise model the package assumes, which is
one sign that the data depart from that model. In the simulations used
to validate the package, the root-mean-square gap (`rms_gap`) was under
0.01 at penalized fits to data produced by bit flips and at fits to real
data, and about ten times that at fits to data produced by a simulated
decoder and filter which the model does not describe, and at unpenalized
fits to real data. A small value does not show that the model is right.

## Examples

``` r
if (FALSE) { # \dontrun{
qc <- misread.qc(STdata, codebook)
feasibility.check(qc, codebook)
} # }
```
