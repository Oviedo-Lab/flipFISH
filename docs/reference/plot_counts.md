# Plot predicted vs observed counts from `misread.qc` or `misread.qc.DG` results

This function takes the results from the `misread.qc` or `misread.qc.DG`
function and makes a plot comparing the predicted error-corrected counts
(ecc) to the observed counts for each barcode. Both predicted and
observed counts are plotted on a log scale for better visibility.
Barcodes are sorted by decreasing observed count, with gene barcodes
shown first and blank barcodes shown second. A dashed vertical line
indicates the separation between gene and blank barcodes. For
`misread.qc.DG` results, predicted counts are simulated counts from
`N_cells` simulated cells, so the observed count shown for each barcode
is its observed per-cell rate times `N_cells`.

## Usage

``` r
plot_counts(qc)
```

## Arguments

- qc:

  List, results from the `misread.qc` or `misread.qc.DG` function.

## Value

ggplot object showing predicted vs observed counts for each barcode.

## Examples

``` r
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
plot_counts(qc)
```
