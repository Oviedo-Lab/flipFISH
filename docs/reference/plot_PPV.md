# Plot estimated PPV by barcode from `misread.qc` or `misread.qc.DG` results

This function takes the results from the `misread.qc` or `misread.qc.DG`
function and makes a plot of the estimated positive predictive value
(PPV) for each gene barcode, along with its 95% confidence interval
(`PPV_lower`/`PPV_upper` from `erctc_plus`) shown as error bars. Blank
barcodes, which have a PPV of zero by construction, are not shown.
Barcodes are sorted by the lower bound of their confidence interval, in
decreasing order, and a dashed red line indicates the minimum PPV cutoff
for "good" barcodes. Barcodes whose entire confidence interval sits
above the cutoff are colored blue, while those that do not are colored
black.

## Usage

``` r
plot_PPV(qc, min_PPV = 0.8)
```

## Arguments

- qc:

  List, results from the `misread.qc` or `misread.qc.DG` function.

- min_PPV:

  Numeric, PPV cutoff for "good" barcodes, defaults to 0.8.

## Value

ggplot object showing estimated PPV, with its 95% confidence interval,
for each gene barcode with cutoff.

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
plot_PPV(qc)
```
