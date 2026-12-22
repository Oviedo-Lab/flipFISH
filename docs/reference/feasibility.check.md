# Check how far a fit's bit-flip correlations are from a realizable set

The conditional probability model of
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
is a valid probability model whatever the values of its bit-flip
correlations, since it builds the probability of a pattern of flips as a
product of conditional probabilities. Read as pairwise correlations,
however, the fitted values need not be ones which any joint distribution
of correlated Gaussian luminances could produce. This function measures
the gap. For each barcode it takes the correlations between reads which
the fit asks for and finds, among all valid (positive semi-definite)
Gaussian correlation matrices, the one which delivers correlations
between reads as close to them as possible, by least squares over the
pairs of bits. The value returned is the mean squared difference between
the correlations asked for and those closest ones, i.e., the quantity
which `weights$feasibility` penalizes in both fitting functions. It is
zero when the dichotomized Gaussian method of
[`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md)
could deliver every correlation asked for. Where it could not, a
simulation of that method delivers correlations at least this far from
those asked for, and usually farther, as it uses a quicker approximation
(the nearest valid matrix to the one asked for, with any pair whose
correlation is out of reach left uncorrelated). (The closest matrix is
found by a local search, which in rare cases stops at one slightly
farther away.) Before version 1.4.3 the value returned was the
difference from what a simulation delivers.

## Usage

``` r
feasibility.check(qc, codebook, max_fs_bc = NULL, method = NULL)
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

- method:

  Whose correlations `qc` holds: `"CP"` for the conditional probability
  method
  ([`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md))
  or `"DG"` for the dichotomized Gaussian one
  ([`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md)).
  Default `NULL` tells them apart by the elements of `qc`. If `qc` is a
  numeric vector, which cannot be told apart, `method` must be given.

## Value

A list with elements `penalty`, the mean squared difference between the
correlations asked for and the closest ones which can be delivered, and
`rms_gap`, its square root (on the scale of a correlation).

## Details

The two methods mean different things by a correlation. In
[`misread.qc.DG()`](https://oviedolab.org/flipFISH/reference/misread.qc.DG.md)
it is a Pearson correlation between the reads of two bits, and is used
as it stands. In
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
a correlation \\c\\ says that a flip of the earlier bit multiplies the
probability that the later one flips by \\1/(1-c)\\, so it is first
converted to the correlation between reads it implies (roughly
\\\sqrt{f_jf_k}\\c/(1-c)\\ for flip rates \\f_j\\ and \\f_k\\, with the
sign reversed where the true values of the two bits differ), taking each
pair of bits by itself. Before version 1.4.2 no conversion was made, and
the gap at fits of
[`misread.qc()`](https://oviedolab.org/flipFISH/reference/misread.qc.md)
was overstated.

A value near zero says that the fitted correlations are (almost) jointly
realizable, and a large one that some of them are not. It is not a test
of whether a fit can be trusted: correlations which are far too large
can still be realizable, and in the simulations used to validate the
package the gap was zero at most fits to data produced in a way the
model does not describe, as it was at fits to data produced by bit
flips.

## Examples

``` r
if (FALSE) { # \dontrun{
qc <- misread.qc(STdata, codebook)
feasibility.check(qc, codebook)
} # }
```
