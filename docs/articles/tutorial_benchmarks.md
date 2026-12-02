# Benchmarking against ground truth

## Introduction

The [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.md) showed
how to estimate the precision (positive predictive value, PPV) of each
barcode in a MERFISH run with misread.qc. A natural question is whether
those estimates can be trusted. With real data there is no way to know,
as the true identity of each spot is exactly what’s not observed.

Simulated data is another matter. If spots are generated from flip rates
and bit-flip correlations which we stipulate, then the true PPV of every
barcode is known, and the estimates can be checked against it. flipFISH
provides a function for this, sim.benchmark. This tutorial explains how
it works and uses it to answer four questions. How well does misread.qc
recover flip rates? Bit-flip correlations? PPV? And are its confidence
intervals any good?

One caveat applies throughout, and it’s best stated up front. A
benchmark of this kind tests whether the method recovers the truth *when
its model of how misreads arise is right*. It cannot tell us whether
that model is right for a real MERFISH run.

## How the benchmark works

The function sim.benchmark takes the same input as misread.qc, i.e., a
codebook and summary statistics from a real run, and proceeds in five
steps:

1.  **Stipulate true counts.** Each gene’s observed count is taken as
    its true count. Each blank’s true count is set to zero. This keeps
    the simulation realistic in the one respect which can be: the
    simulated genes have the same wide spread of expression levels as
    the real ones.
2.  **Stipulate flip rates and correlations.** A 1\rightarrow 0 and a
    0\rightarrow 1 flip rate for each bit, and two correlations for each
    pair of bits, are drawn at random from the distributions described
    by the argument stip_fliprate_priors. These stipulated values are
    the ground truth.
3.  **Compute what’s expected.** The read, corrected, and hit counts
    expected for each barcode under the stipulated values are computed
    analytically, along with the PPV they imply. This is the true PPV of
    each barcode.
4.  **Simulate.** For every true spot, each bit is flipped or not at
    random, with the probability of a flip depending on the bit’s flip
    rate and on which earlier bits flipped, exactly as in the
    conditional probability model which misread.qc fits. (The [previous
    tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.md)
    spells that model out.) The resulting reads are decoded and counted.
    As the flips are drawn one bit at a time from Bernoulli
    distributions, we call this a *Bernoulli simulation*.
5.  **Fit.** The simulated corrected counts are handed to misread.qc, as
    if they were data from a real run. The fit does not get to see the
    true counts of step 1. It handles true counts as it would for real
    data, by [scaling the observed
    counts](https://oviedolab.org/flipFISH/articles/tutorial_methods.html#true-counts)
    unless told otherwise (see [below](#scaled-or-fitted-true-counts)).

Steps 4 and 5 are repeated n_sims times, each with a fresh simulation
from the same stipulated values.

## Running a benchmark

We’ll use the demo codebook and summary statistics for the first mouse,
as in the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.md), with
one difference. The basic demo used the counts from the whole brain
slice. Here we use only the cells in the primary auditory cortex of that
slice, which the package ships as a separate file: about 4{,}900 cells
and 6 million spots, as against about 272{,}000 cells and 225 million
spots for the whole slice. The reason is cost. The benchmark simulates
every spot individually, several times over, so its run time grows with
the number of spots.

``` r

library(flipFISH)
codebook           <- read.csv(system.file("extdata", "codebook_obs.csv", package = "flipFISH"), row.names = 1)
rownames(codebook) <- gsub("-", ".", rownames(codebook))
summary_stats_data <- read.csv(system.file("extdata", "summary_stats_ACx_all_mice.csv", package = "flipFISH"), row.names = 1)
STdata             <- summary_stats_data[summary_stats_data$mouse == 1, ]
rownames(STdata)   <- STdata$gene
STdata             <- STdata[, c("rates", "variance", "counts")]
```

The call looks just like a call to misread.qc, with the same settings
for the decoder and the fit as in the basic demo, plus the number of
simulations to run. Each simulation involves a full fit, so this takes
several times as long as a single call to misread.qc.

``` r

bm <- sim.benchmark(
  STdata      = STdata,
  codebook    = codebook,
  n_sims      = 4,
  maxHam      = 1,
  weights     = list(blank = 10, prior = 0.5, dispersion = 0.5),
  report_freq = 100
)
```

``` scroll-output
## 
## Benchmarking misread QC with Bernoulli simulations, using L-BFGS (NLopt)
## n_forks not specified, defaulting to 12
## Number of forks to use: 12
## ------ Running Pass Number 1/4 ------
## 
## Making Bernoulli simulation with given data ...
## Simulating and decoding spot counts for each barcode.
## 
## Running misread QC with L-BFGS (NLopt) to recover flip rates...
## 
## Codebook stats:
##   N_bits: 28
##   N_barcodes: 819
##   N_blanks: 98
##   Unique Hamming distances between barcodes: 4 6 8 
## Correction table built with max-correctable Hamming distance 1.
## Correction table size: 23751 correctable barcodes.
## Correction table inverted.
## True counts: scaled (observed counts times one misread-loss scaler)
## 
## Running L-BFGS (NLOPT_LD_LBFGS), maxeval=500, ftol_rel=1e-08, xtol_rel=1e-06, n_restarts=1
##   eval 1, msle: 3.03516
##   eval 100, msle: 0.218272
##   eval 200, msle: 0.0674758
##   eval 300, msle: 0.0556983
##   L-BFGS finished (result code 3), final msle: 0.0556981
##   eval 1, msle: 0.921122
## 
## ------ Running Pass Number 2/4 ------
## 
## Making Bernoulli simulation with given data ...
## Simulating and decoding spot counts for each barcode.
## 
## Running misread QC with L-BFGS (NLopt) to recover flip rates...
## 
## Codebook stats:
##   N_bits: 28
##   N_barcodes: 819
##   N_blanks: 98
##   Unique Hamming distances between barcodes: 4 6 8 
## Correction table built with max-correctable Hamming distance 1.
## Correction table size: 23751 correctable barcodes.
## Correction table inverted.
## True counts: scaled (observed counts times one misread-loss scaler)
## 
## Running L-BFGS (NLOPT_LD_LBFGS), maxeval=500, ftol_rel=1e-08, xtol_rel=1e-06, n_restarts=1
##   eval 1, msle: 3.08099
##   eval 100, msle: 0.192226
##   eval 200, msle: 0.0835696
##   L-BFGS finished (result code 3), final msle: 0.0628042
##   eval 1, msle: 0.933671
## 
## ------ Running Pass Number 3/4 ------
## 
## Making Bernoulli simulation with given data ...
## Simulating and decoding spot counts for each barcode.
## 
## Running misread QC with L-BFGS (NLopt) to recover flip rates...
## 
## Codebook stats:
##   N_bits: 28
##   N_barcodes: 819
##   N_blanks: 98
##   Unique Hamming distances between barcodes: 4 6 8 
## Correction table built with max-correctable Hamming distance 1.
## Correction table size: 23751 correctable barcodes.
## Correction table inverted.
## True counts: scaled (observed counts times one misread-loss scaler)
## 
## Running L-BFGS (NLOPT_LD_LBFGS), maxeval=500, ftol_rel=1e-08, xtol_rel=1e-06, n_restarts=1
##   eval 1, msle: 2.99606
##   eval 200, msle: 0.0766234
##   eval 300, msle: 0.0671066
##   L-BFGS finished (result code 3), final msle: 0.0670436
##   eval 1, msle: 0.900427
## 
## ------ Running Pass Number 4/4 ------
## 
## Making Bernoulli simulation with given data ...
## Simulating and decoding spot counts for each barcode.
## 
## Running misread QC with L-BFGS (NLopt) to recover flip rates...
## 
## Codebook stats:
##   N_bits: 28
##   N_barcodes: 819
##   N_blanks: 98
##   Unique Hamming distances between barcodes: 4 6 8 
## Correction table built with max-correctable Hamming distance 1.
## Correction table size: 23751 correctable barcodes.
## Correction table inverted.
## True counts: scaled (observed counts times one misread-loss scaler)
## 
## Running L-BFGS (NLOPT_LD_LBFGS), maxeval=500, ftol_rel=1e-08, xtol_rel=1e-06, n_restarts=1
##   eval 1, msle: 3.074
##   eval 200, msle: 0.0731441
##   eval 300, msle: 0.0619594
##   L-BFGS finished (result code 3), final msle: 0.0619594
##   eval 1, msle: 0.93899
```

We left both fliprate_priors and stip_fliprate_priors unspecified. The
first is the prior used in fitting, and so took its default values. The
second is the distribution from which the truth is drawn, and defaults
to whatever the first is. In this benchmark, then, the fit’s prior is a
correct description of where the truth came from. That’s the most
favorable case for the method; we’ll look at a less favorable one
[below](#what-if-the-prior-is-wrong).

### What comes back

A list is returned, with many elements:

``` r

print(names(bm))
```

``` scroll-output
##  [1] "fr_stip"   "erc_exp"   "ecc_exp"   "ehc_exp"   "CR__exp"   "PPV_exp"   "orc_sim"   "occ_sim"   "ohc_sim"   "CR__sim"   "PPV_sim"   "fr__est"   "erc_est"   "ecc_est"   "ehc_est"   "CR__est"   "PPV_est"   "msle_est"  "msle_stip"
```

They fall into three groups, told apart by their suffix:

- Elements ending in \_exp (and fr_stip) are the truth: the stipulated
  flip rates and correlations, and the counts, CR, and PPV *expected*
  under them.
- Elements ending in \_sim are what was *simulated*: the read,
  corrected, and hit counts actually observed in each simulation, one
  row per simulation.
- Elements ending in \_est are what was *estimated*: the flip rates and
  correlations fit to each simulation, and the counts, CR, and PPV those
  estimates imply, again one row per simulation.

All vectors and matrix columns are in the order flipFISH uses
internally, with genes first and blanks second, each sorted by
decreasing rate. Let’s reconstruct the barcode names in that order, for
later use:

``` r

blank_rows    <- grepl("Blank", rownames(STdata))
barcode_names <- c(
  rownames(STdata)[!blank_rows][order(STdata$rates[!blank_rows], decreasing = TRUE)],
  rownames(STdata)[blank_rows][order(STdata$rates[blank_rows],  decreasing = TRUE)]
)
is_blank <- grepl("Blank", barcode_names)
n_sims   <- nrow(bm$PPV_est)
m        <- ncol(codebook)
```

### Is the simulation behaving?

Before asking how well the fit recovers the truth, it’s worth confirming
that the simulations look like the truth from which they were generated.
The corrected counts in each simulation should scatter around the
expected corrected counts, tightly for numerous barcodes and loosely for
sparse ones:

``` r

sim_df <- data.frame(
  expected  = bm$ecc_exp,
  simulated = bm$occ_sim[1, ],
  type      = ifelse(is_blank, "Blank", "Gene")
)
# One is added to each count, as a count of zero cannot be drawn on a log scale
ggplot(sim_df, aes(x = expected + 1, y = simulated + 1, color = type)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 1) +
  scale_x_log10() + scale_y_log10() +
  scale_color_manual(values = c("Gene" = "skyblue4", "Blank" = "red3")) +
  labs(
    title = "Corrected counts: first simulation vs expectation",
    x     = "Expected corrected count + 1",
    y     = "Simulated corrected count + 1",
    color = "Barcode type"
  ) +
  theme_minimal() + white_bg
```

![](tutorial_benchmarks_files/figure-html/sim_vs_expected-1.png)

They do. Note where the blanks sit. Their true counts were zero, so
every one of these simulated blank spots is a misread, and in this
simulation blanks make up 0.1% of all decoded spots (as against 1% in
the real run). The stipulated flip rates behind this have a mean of
0.018 for 1\rightarrow 0 flips and 0.081 for 0\rightarrow 1 flips, and
give the 721 gene barcodes true PPV values which range from 0.3 to 1,
with a median of 0.982.

## Recovering flip rates

The function plot_fr, when given the output of sim.benchmark, plots the
distribution of the estimated flip rates for each bit across the
simulations, as violins. To these we add the stipulated values, as black
X’s:

``` r

truth_fr <- data.frame(
  bit   = factor(rep(seq_len(m), 2)),
  value = bm$fr_stip[seq_len(2 * m)],
  type  = rep(c("1>0", "0>1"), each = m)
)
plot_fr(bm) +
  geom_point(data = truth_fr, aes(x = bit, y = value), inherit.aes = FALSE, shape = 4, size = 2, stroke = 0.9) +
  white_bg
```

![](tutorial_benchmarks_files/figure-html/plot_fr_benchmark-1.png)

Each violin spans the estimates for one bit across the simulations. (All
are drawn to the same width, so only their height carries information.)
Most are short, meaning the estimates change little from one simulation
to the next, and most sit on or near the black X’s. Across the 28 bits,
the estimated 0\rightarrow 1 flip rates (averaged over simulations) have
a correlation of 0.97 with the stipulated ones, and the estimated
1\rightarrow 0 flip rates a correlation of 0.91. The overall level of
the rates is another matter:

``` r

knitr::kable(data.frame(
  flip_type  = c("1>0", "0>1"),
  stipulated = c(mean(true10), mean(true01)),
  estimated  = c(mean(est10), mean(est01)),
  correlation_across_bits = c(cor10, cor01)
), digits = 3, col.names = c("Flip type", "Mean stipulated rate", "Mean estimated rate", "Correlation across bits"))
```

| Flip type | Mean stipulated rate | Mean estimated rate | Correlation across bits |
|:----------|---------------------:|--------------------:|------------------------:|
| 1\>0      |                0.018 |               0.010 |                   0.908 |
| 0\>1      |                0.081 |               0.121 |                   0.974 |

The fit has the pattern across bits right and the level wrong: the mean
estimated 0\rightarrow 1 rate is 0.121, against a stipulated 0.081. The
cause is not in the bits. With the default handling of true counts, the
overall level of the flip rates is tied to a factor which is fixed
before the fit begins, as a [later
section](#scaled-or-fitted-true-counts) shows. What the counts pin down
is which bits flip more often than which.

Bit for bit, the 0\rightarrow 1 rates are recovered better than the
1\rightarrow 0 rates, and there’s a good reason. Every barcode in this
codebook has four 1s and twenty-four 0s, so there are six times as many
opportunities for a 0\rightarrow 1 flip as for a 1\rightarrow 0 flip,
and correspondingly more information about them in the counts.

## Recovering correlations

The bit-flip correlations are another story:

``` r

is_corr  <- grepl("^corr", names(bm$fr_stip))
corr_df  <- data.frame(
  stipulated = bm$fr_stip[is_corr],
  estimated  = colMeans(bm$fr__est[, is_corr])
)
ggplot(corr_df, aes(x = stipulated, y = estimated)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 0.8, alpha = 0.4, color = "skyblue4") +
  coord_cartesian(ylim = range(corr_df$stipulated)) +
  labs(
    title = "Bit-flip correlations: estimated vs stipulated",
    x     = "Stipulated correlation",
    y     = "Estimated correlation (mean over simulations)"
  ) +
  theme_minimal() + white_bg
```

![](tutorial_benchmarks_files/figure-html/corr_recovery-1.png)

``` r

cat("Correlation between estimated and stipulated values:", round(cor(corr_df$stipulated, corr_df$estimated), 3))
```

``` scroll-output
## Correlation between estimated and stipulated values: 0.143
```

The estimates are unrelated to the truth. The fit has left nearly all
756 correlations close to zero, which is where the prior puts them in
the absence of evidence.

This is not a failure of the optimizer. It’s a property of the problem,
and it can be shown directly. The fit has 1{,}568 parameters, but only
819 numbers to fit them to, namely the corrected count of each barcode.
So there must be directions in parameter space along which the
parameters can move without changing the expected counts at all. To find
out which, we can ask how sensitive the expected counts are to each
parameter, using an internal function which returns the matrix of
derivatives (the Jacobian) of every barcode’s expected corrected count
with respect to every parameter, here evaluated at the true values:

``` r

# Rebuild the data of the first simulation, in the order the fit used
sim_data <- STdata[barcode_names, ]
sim_data$counts <- bm$occ_sim[1, ]
codebook_matrix <- as.matrix(codebook[barcode_names, ])
storage.mode(codebook_matrix) <- "integer"
J <- flipFISH:::mQC_ecc_jacobian_at(
  unname(bm$fr_stip), as.matrix(sim_data), codebook_matrix,
  1L, # maxHam
  4L, # n_forks
  6L  # max_flips
)
# Sensitivity of log expected counts, which is what the fit's objective sees
J_log <- J / (bm$ecc_exp + 1)
print(dim(J_log))
```

``` scroll-output
## [1] 819 812
```

The singular values of this matrix measure how strongly the counts
respond to movement along each of a set of independent directions in
parameter space. A direction with a singular value near zero is one the
data cannot see. Let’s compute them separately for the block of columns
belonging to the flip rates and the block belonging to the correlations:

``` r

sv_rates <- svd(J_log[, seq_len(2 * m)], nu = 0, nv = 0)$d
sv_corrs <- svd(J_log[, -seq_len(2 * m)], nu = 0, nv = 0)$d
sv_df <- rbind(
  data.frame(rank = seq_along(sv_rates), value = sv_rates, block = "Flip rates (56 parameters)"),
  data.frame(rank = seq_along(sv_corrs), value = sv_corrs, block = "Correlations (756 parameters)")
)
sv_df$relative_value <- sv_df$value / max(sv_df$value)
ggplot(sv_df, aes(x = rank, y = relative_value, color = block)) +
  geom_line(linewidth = 1) +
  scale_y_log10() +
  scale_color_manual(values = c("Flip rates (56 parameters)" = "red3", "Correlations (756 parameters)" = "skyblue4")) +
  labs(
    title = "How strongly do the counts respond to the parameters?",
    x     = "Singular value rank",
    y     = "Singular value, relative to largest (log scale)",
    color = "Parameter block"
  ) +
  theme_minimal() + white_bg +
  theme(legend.position = "bottom")
```

![](tutorial_benchmarks_files/figure-html/jacobian_svd-1.png)

The two blocks live on different scales. Every one of the 56 directions
in the flip-rate block moves the counts more than the single most
influential direction in the correlation block (the weakest flip-rate
direction has a singular value 2.4 times that of the strongest
correlation direction). The counts are simply far less sensitive to
correlations than to flip rates, and whatever faint signal the
correlations do leave is no match for the prior holding them at zero.

This is the reason for the penalty terms. With no prior, the
correlations are free to drift wherever they make the fit a hair better,
including to the limits of their range, and they take the flip rates
with them.

## Recovering PPV

Flip rates and correlations are means to an end. What matters is PPV.
For each gene barcode, we compare the true PPV with the estimate,
averaged over the simulations:

``` r

ppv_df <- data.frame(
  truth     = bm$PPV_exp[!is_blank],
  estimate  = colMeans(bm$PPV_est[, !is_blank]),
  count     = STdata[barcode_names[!is_blank], "counts"],
  row.names = barcode_names[!is_blank]
)
ggplot(ppv_df, aes(x = truth, y = estimate, color = log10(count))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 1.2, alpha = 0.7) +
  scale_color_viridis_c() +
  labs(
    title = "PPV by gene barcode: estimated vs true",
    x     = "True PPV",
    y     = "Estimated PPV (mean over simulations)",
    color = "True count\n(log10)"
  ) +
  theme_minimal() + white_bg
```

![](tutorial_benchmarks_files/figure-html/ppv_recovery-1.png)

The estimates track the truth. Their Pearson correlation with the true
values is 0.92 and their Spearman (rank) correlation 0.97, with a mean
absolute error of 0.017. They also barely move between simulations (the
standard deviation of a barcode’s estimate across simulations averages
0.008), so the error that remains is not sampling noise. It’s
systematic.

Nor is it spread evenly. The estimates run high on average (by 0.013),
and the excess is concentrated among the barcodes with the lowest true
PPV, as binning by true PPV shows:

``` r

ppv_df$bin <- cut(ppv_df$truth, breaks = c(0, 0.6, 0.8, 0.9, 0.95, 1), include.lowest = TRUE)
calibration <- aggregate(cbind(truth, estimate) ~ bin, data = ppv_df, FUN = mean)
calibration$n_genes <- as.vector(table(ppv_df$bin)[as.character(calibration$bin)])
knitr::kable(
  calibration[, c("bin", "n_genes", "truth", "estimate")], digits = 3,
  col.names = c("True PPV", "Number of genes", "Mean true PPV", "Mean estimated PPV")
)
```

| True PPV    | Number of genes | Mean true PPV | Mean estimated PPV |
|:------------|----------------:|--------------:|-------------------:|
| \[0,0.6\]   |               9 |         0.516 |              0.795 |
| (0.6,0.8\]  |              25 |         0.714 |              0.846 |
| (0.8,0.9\]  |              64 |         0.857 |              0.896 |
| (0.9,0.95\] |              84 |         0.931 |              0.943 |
| (0.95,1\]   |             539 |         0.986 |              0.986 |

Two things push the estimates for these barcodes up. One is the
correlations. A barcode’s PPV is unusually low when misreads from other
barcodes are funneled onto it, and a funnel of that kind is partly the
work of the correlations: particular combinations of bits flipping
together more often than their individual rates would suggest. A fit
which has left every correlation near zero will reconstruct the part of
the funnel that’s due to flip rates and miss the part that’s due to
correlations. The other, which proves to be the larger of the two, is
the way the fit arrives at each gene’s true count. It’s taken up
[below](#scaled-or-fitted-true-counts). Either way, the worst barcodes
are still ranked as the worst, but they are not estimated to be as bad
as they are.

### Does it beat the usual cutoffs?

The practical use of PPV is deciding which genes to keep. Suppose the
aim is to keep the genes with a true PPV above 0.8. Three rules are on
offer:

- **Count cutoff:** keep the genes whose count exceeds that of the most
  numerous blank.
- **CR cutoff:** keep the genes whose confidence ratio (read count over
  corrected count) exceeds that of the blank with the highest confidence
  ratio. This rule needs uncorrected counts, which a simulation
  provides.
- **PPV cutoff:** keep the genes whose estimated PPV exceeds 0.8.

In a simulation, all three can be scored against the truth. For each
rule, the following code counts the genes kept, and reports the rule’s
*sensitivity* (the share of truly good genes it keeps) and *specificity*
(the share of truly bad genes it discards):

``` r

sim_corrected <- bm$occ_sim[1, ]
sim_read      <- bm$orc_sim[1, ]
sim_CR        <- sim_read / pmax(sim_corrected, 1)
truly_good    <- ppv_df$truth > 0.8
rules <- list(
  "Count above max blank count" = sim_corrected[!is_blank] > max(sim_corrected[is_blank]),
  "CR above max blank CR"       = sim_CR[!is_blank] > max(sim_CR[is_blank]),
  "Estimated PPV above 0.8"     = bm$PPV_est[1, !is_blank] > 0.8
)
classification <- do.call(rbind, lapply(names(rules), function(rule) {
  keep <- rules[[rule]]
  data.frame(
    rule           = rule,
    kept           = sum(keep),
    good_kept      = sum(keep & truly_good),
    good_discarded = sum(!keep & truly_good),
    bad_kept       = sum(keep & !truly_good),
    bad_discarded  = sum(!keep & !truly_good),
    sensitivity    = sum(keep & truly_good) / sum(truly_good),
    specificity    = sum(!keep & !truly_good) / sum(!truly_good)
  )
}))
knitr::kable(classification, digits = 2, col.names = c(
  "Rule", "Genes kept", "Good genes kept", "Good genes discarded", "Bad genes kept", "Bad genes discarded", "Sensitivity (higher is better)", "Specificity (higher is better)"
))
```

| Rule | Genes kept | Good genes kept | Good genes discarded | Bad genes kept | Bad genes discarded | Sensitivity (higher is better) | Specificity (higher is better) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Count above max blank count | 697 | 664 | 23 | 33 | 1 | 0.97 | 0.03 |
| CR above max blank CR | 720 | 687 | 0 | 33 | 1 | 1.00 | 0.03 |
| Estimated PPV above 0.8 | 707 | 684 | 3 | 23 | 11 | 1.00 | 0.32 |

Of the 687 genes with a true PPV above 0.8 in this simulation, the count
cutoff throws away 23, while keeping 33 of the 34 genes whose true PPV
is at or below 0.8. The CR cutoff throws away 0 of the good genes. The
rule based on estimated PPV throws away 3 of the good genes, and keeps
23 of the bad ones.

Neither of the established rules does well here, and the reason is the
same for both. Each takes its cutoff from a single blank, the most
extreme one, and where that blank falls among the genes has little to do
with precision. A blank attracts misreads at a rate set by the flip
rates of its particular bits and by how highly expressed its particular
neighbors in the codebook are. So the same rule can be far too strict in
one run and far too lenient in the next. (In the real run of the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.md), for
instance, every one of the 721 genes had a higher estimated CR than
every blank, so the CR cutoff would have kept them all.)

The PPV cutoff has a weakness too, and it’s the one already seen.
Because low PPV values are overestimated, it’s better at keeping good
genes than at discarding bad ones. In this simulation it lets through 23
of the 34 bad genes, fewer than the 33 which the count cutoff lets
through, but still most of them. A more demanding cutoff on the
estimate, say 0.9, buys most of that back, at the cost of discarding
some good genes.

A comparison at a single cutoff can hide a good deal, so it’s worth
asking the threshold-free question as well: how well does each score
*rank* the genes by their true PPV?

``` r

scores <- list(
  "Count"         = sim_corrected[!is_blank],
  "CR"            = sim_CR[!is_blank],
  "Estimated PPV" = bm$PPV_est[1, !is_blank]
)
knitr::kable(data.frame(
  score = names(scores),
  rank_correlation = sapply(scores, function(x) cor(x, ppv_df$truth, method = "spearman"))
), digits = 3, row.names = FALSE, col.names = c("Score", "Rank correlation with true PPV"))
```

| Score         | Rank correlation with true PPV |
|:--------------|-------------------------------:|
| Count         |                          0.664 |
| CR            |                          0.194 |
| Estimated PPV |                          0.951 |

Here the difference is plain. Estimated PPV orders the genes by their
true precision nearly perfectly. Count does so only loosely, and CR
hardly at all. Whatever cutoff one settles on, estimated PPV is the
score to put it on.

## Are the confidence intervals trustworthy?

sim.benchmark does not return the confidence intervals of its fits, but
they’re easy to get: fit the simulated counts of one simulation with
misread.qc directly.

``` r

qc_sim <- misread.qc(
  sim_data, codebook,
  maxHam  = 1,
  weights = list(blank = 10, prior = 0.5, dispersion = 0.5),
  verbose = FALSE
)
ci_df <- data.frame(
  truth = bm$PPV_exp[!is_blank],
  qc_sim$erctc_plus[barcode_names[!is_blank], c("PPV", "PPV_lower", "PPV_upper")]
)
ci_df$width   <- ci_df$PPV_upper - ci_df$PPV_lower
ci_df$covered <- ci_df$truth >= ci_df$PPV_lower & ci_df$truth <= ci_df$PPV_upper
cat(
  "Share of intervals containing the true PPV:", round(mean(ci_df$covered), 3),
  "\nMedian interval width:                   ", round(median(ci_df$width), 3),
  "\nMedian absolute error of the estimate:   ", round(median(abs(ci_df$PPV - ci_df$truth)), 3)
)
```

``` scroll-output
## Share of intervals containing the true PPV: 1 
## Median interval width:                    0.146 
## Median absolute error of the estimate:    0.005
```

A 95% confidence interval ought to contain the truth 95% of the time.
These contain it 100% of the time, and no wonder: the typical interval
is 32 times as wide as the typical error. The intervals are
conservative, by a wide margin.

The reason lies in how they’re computed. The delta method needs an
estimate of how uncertain the fitted parameters are. The textbook
estimate is built from two things: how far the fitted model still is
from the observations (the residual error), and how much information the
observations carry about the parameters. Each observation adds its own
share of information, so the total grows with the number of observations
n, and the uncertainty in the parameters shrinks accordingly, in
proportion to 1/(n-p) for a model with p parameters. (The p is
subtracted because fitting each parameter uses up one observation’s
worth of information. A model with as many parameters as observations
can match the data exactly, and the data then say nothing about how far
off it might be.) That formula makes sense only when n exceeds p. Here
there are n=819 barcodes and p=1{,}568 parameters, so flipFISH does not
apply it. It works with the *average* information per barcode in place
of the total, which amounts to leaving out the factor of 1/(n-p), so
that the uncertainty does not shrink with the number of barcodes at all.
The result errs on the safe side, which seems the right way to err for a
quality-control tool, but it should be understood for what it is. A
barcode whose whole interval clears a cutoff has cleared it with room to
spare. A barcode whose interval straddles the cutoff may well be fine.

The intervals do carry real information about which estimates are
fragile. Their widths have a rank correlation of 0.83 with the actual
size of the error:

``` r

ggplot(ci_df, aes(x = width, y = abs(PPV - truth))) +
  geom_point(size = 1, alpha = 0.5, color = "skyblue4") +
  labs(
    title = "Wider intervals mark the less accurate estimates",
    x     = "Width of 95% confidence interval",
    y     = "Absolute error of estimated PPV"
  ) +
  theme_minimal() + white_bg
```

![](tutorial_benchmarks_files/figure-html/ci_width_vs_error-1.png)

## Do the penalties help?

The fits above used the settings recommended in the basic demo: blanks
weighted ten times as heavily as genes, with the prior and dispersion
penalties turned on. All of these are off by default. Let’s rerun the
benchmark with the defaults to see what the recommendations buy. The
stipulated truth is the same in both runs, since it’s drawn with a fixed
random seed.

``` r

bm_default <- sim.benchmark(
  STdata   = STdata,
  codebook = codebook,
  n_sims   = 4,
  maxHam   = 1,
  verbose  = FALSE
)
```

``` r

recovery_metrics <- function(bm) {
  truth    <- bm$PPV_exp[!is_blank]
  estimate <- colMeans(bm$PPV_est[, !is_blank])
  rate10   <- grepl("rate10", names(bm$fr_stip))
  rate01   <- grepl("rate01", names(bm$fr_stip))
  corrs    <- grepl("^corr", names(bm$fr_stip))
  data.frame(
    rate10_cor  = cor(bm$fr_stip[rate10], colMeans(bm$fr__est[, rate10])),
    rate01_cor  = cor(bm$fr_stip[rate01], colMeans(bm$fr__est[, rate01])),
    corr_cor    = cor(bm$fr_stip[corrs],  colMeans(bm$fr__est[, corrs])),
    PPV_pearson = cor(truth, estimate),
    PPV_rank    = cor(truth, estimate, method = "spearman"),
    PPV_MAE     = mean(abs(estimate - truth))
  )
}
comparison <- rbind(
  data.frame(settings = "Blank weight 10, prior and dispersion penalties", recovery_metrics(bm)),
  data.frame(settings = "Defaults (no penalties)",                         recovery_metrics(bm_default))
)
knitr::kable(comparison, digits = 3, col.names = c(
  "Fit settings", "1>0 rates, correlation", "0>1 rates, correlation", "Bit-flip correlations, correlation",
  "PPV, Pearson", "PPV, Spearman", "PPV, mean absolute error"
))
```

| Fit settings | 1\>0 rates, correlation | 0\>1 rates, correlation | Bit-flip correlations, correlation | PPV, Pearson | PPV, Spearman | PPV, mean absolute error |
|:---|---:|---:|---:|---:|---:|---:|
| Blank weight 10, prior and dispersion penalties | 0.908 | 0.974 | 0.143 | 0.918 | 0.975 | 0.017 |
| Defaults (no penalties) | 0.721 | 0.202 | 0.045 | 0.784 | 0.911 | 0.025 |

Without the penalties, the bit-by-bit recovery of the flip rates falls
apart, and the estimates of PPV get worse by every measure. Neither set
of fits recovers the bit-flip correlations. What the penalties do is
stop the unidentifiable correlations from dragging the identifiable flip
rates off course.

## What if the prior is wrong?

So far the truth has been drawn from the very prior used to fit it. To
see how much the results lean on that, we can draw the truth from one
distribution and fit with another, using stip_fliprate_priors. Here we
draw a truth with overall higher flip rates than the fit’s prior
expects, and with correlations organized by the imaging rounds and color
channels of the bits (see the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#adding-what-you-know-about-the-experiment)),
while fitting with the same default prior as before, which knows nothing
of that organization:

``` r

bit_org <- read.csv(system.file("extdata", "bit_organization.csv", package = "flipFISH"))
bit_org <- bit_org[order(bit_org$bitNumber), ]
structured_truth <- build_corr_priors(
  bit_org         = bit_org,
  fliprate_priors = list(expected10 = 0.05, expected01 = 0.10)
)
bm_mismatch <- sim.benchmark(
  STdata   = STdata,
  codebook = codebook,
  n_sims   = 4,
  maxHam   = 1,
  weights  = list(blank = 10, prior = 0.5, dispersion = 0.5),
  stip_fliprate_priors = structured_truth,
  verbose  = FALSE
)
```

``` r

truth_summary <- function(bm) {
  data.frame(
    mean_rate10 = mean(bm$fr_stip[grepl("rate10", names(bm$fr_stip))]),
    mean_rate01 = mean(bm$fr_stip[grepl("rate01", names(bm$fr_stip))]),
    median_PPV  = median(bm$PPV_exp[!is_blank]),
    genes_below = sum(bm$PPV_exp[!is_blank] <= 0.8)
  )
}
comparison_mismatch <- rbind(
  data.frame(truth = "Drawn from the fit's own prior", truth_summary(bm),          recovery_metrics(bm)[, c("rate10_cor", "rate01_cor", "PPV_pearson", "PPV_rank", "PPV_MAE")]),
  data.frame(truth = "Higher flip rates, structured",  truth_summary(bm_mismatch), recovery_metrics(bm_mismatch)[, c("rate10_cor", "rate01_cor", "PPV_pearson", "PPV_rank", "PPV_MAE")])
)
# A table with many measures and few benchmarks reads better turned on its side, with one row per measure
measures_table <- function(
    d,        # data frame with one row per benchmark and one numeric column per measure
    measures, # a label for each measure
    columns,  # a label for each benchmark
    digits = 3
  ) {
    cells <- sapply(d, function(v) if (all(v == round(v))) as.character(v) else formatC(v, format = "f", digits = digits))
    knitr::kable(data.frame(measures, t(cells)), row.names = FALSE, col.names = c("", columns), align = c("l", rep("r", nrow(d))))
  }
measures_table(
  comparison_mismatch[, -1],
  measures = c(
    "True mean 1>0 rate", "True mean 0>1 rate", "True median PPV", "Genes with true PPV at or below 0.8",
    "1>0 rates, correlation", "0>1 rates, correlation", "PPV, Pearson", "PPV, Spearman", "PPV, mean absolute error"
  ),
  columns = c("Truth drawn from the fit's own prior", "Truth with higher flip rates, structured")
)
```

|  | Truth drawn from the fit’s own prior | Truth with higher flip rates, structured |
|:---|---:|---:|
| True mean 1\>0 rate | 0.018 | 0.058 |
| True mean 0\>1 rate | 0.081 | 0.132 |
| True median PPV | 0.982 | 0.843 |
| Genes with true PPV at or below 0.8 | 34 | 305 |
| 1\>0 rates, correlation | 0.908 | 0.741 |
| 0\>1 rates, correlation | 0.974 | 0.962 |
| PPV, Pearson | 0.918 | 0.896 |
| PPV, Spearman | 0.975 | 0.959 |
| PPV, mean absolute error | 0.017 | 0.075 |

Recovery is worse when the prior is wrong, as one would expect, but it
degrades gracefully. The 0\rightarrow 1 flip rates are still recovered
(a correlation of 0.96 across bits), and the genes are still ranked by
PPV well (a Spearman correlation of 0.96, down from 0.97). What suffers
is the accuracy of the individual estimates, whose mean absolute error
rises from 0.017 to 0.075. This truth has far more genes with low PPV
than the first one did, and it’s among those that the estimates run
high.

Supplying the structure to the fit as well, by passing bit_org to
sim.benchmark so that it fits with a tiered prior, makes little
difference to any of this. The tiered prior tells the fit which
correlations are free to move, but the counts still say almost nothing
about where they should move to.

## Scaled or fitted true counts?

Every fit so far has used the default handling of true counts, under
which the true count of each gene is taken to be its observed count
times a single factor (*scaled* true counts). misread.qc can instead
solve for the true counts as part of the fit (*fitted* true counts,
fitted_true_counts = TRUE; see the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#fitting-the-true-counts)
and, for the math, the [previous
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.html#true-counts)).
With real data there’s no saying which gives the better estimates. Here
there is.

sim.benchmark passes the argument along to its fits. As the stipulated
truth and the simulations are both drawn with fixed random seeds,
rerunning a benchmark with the option switched on fits the very same
simulated counts a second way. We do so for the two benchmarks above
which used the recommended settings, the one in which the prior was
right and the one in which it was wrong:

``` r

bm_fitted <- sim.benchmark(
  STdata   = STdata,
  codebook = codebook,
  n_sims   = 4,
  maxHam   = 1,
  weights  = list(blank = 10, prior = 0.5, dispersion = 0.5),
  fitted_true_counts = TRUE,
  verbose  = FALSE
)
bm_mismatch_fitted <- sim.benchmark(
  STdata   = STdata,
  codebook = codebook,
  n_sims   = 4,
  maxHam   = 1,
  weights  = list(blank = 10, prior = 0.5, dispersion = 0.5),
  stip_fliprate_priors = structured_truth,
  fitted_true_counts = TRUE,
  verbose  = FALSE
)
cat(
  "Same simulated counts, prior right:", identical(bm$occ_sim, bm_fitted$occ_sim),
  "\nSame simulated counts, prior wrong:", identical(bm_mismatch$occ_sim, bm_mismatch_fitted$occ_sim)
)
```

``` scroll-output
## Same simulated counts, prior right: TRUE 
## Same simulated counts, prior wrong: TRUE
```

To the measures of recovery used above we add several. So far, each
barcode’s estimate has been averaged over the simulations before being
compared with the truth. A user has only one run, so we also report the
mean absolute error of the estimates from a single simulation, along
with how much a barcode’s estimate varies from one simulation to the
next. The other additions are the mean error of the estimates (their
bias), and the sensitivity and specificity of the rule “keep the genes
with an estimated PPV above 0.8”, averaged over the simulations. The
table has a column for each of the four sets of fits: the benchmark in
which the truth was drawn from the fit’s own prior (“prior right”) and
the one in which it had higher flip rates and structured correlations
(“prior wrong”), each fit with scaled and with fitted true counts.

``` r

true_count_metrics <- function(bm) {
  truth    <- bm$PPV_exp[!is_blank]
  estimate <- colMeans(bm$PPV_est[, !is_blank])
  good     <- truth > 0.8
  kept     <- bm$PPV_est[, !is_blank] > 0.8 # one row per simulation
  rate01   <- grepl("rate01", names(bm$fr_stip))
  data.frame(
    true01      = mean(bm$fr_stip[rate01]),
    est01       = mean(bm$fr__est[, rate01]),
    recovery_metrics(bm)[, c("rate01_cor", "PPV_rank", "PPV_MAE")],
    MAE_single  = mean(apply(bm$PPV_est[, !is_blank], 1, function(est) mean(abs(est - truth)))), # error of one simulation's estimates
    spread      = mean(apply(bm$PPV_est[, !is_blank], 2, sd)),                                   # sd of a barcode's estimate across simulations
    PPV_bias    = mean(estimate - truth),
    low_truth   = mean(truth[!good]),
    low_est     = mean(estimate[!good]),
    sensitivity = mean(apply(kept, 1, function(k) sum(k & good) / sum(good))),
    specificity = mean(apply(kept, 1, function(k) sum(!k & !good) / sum(!good)))
  )
}
comparison_tc <- rbind(
  data.frame(truth = "Drawn from the fit's own prior", true_counts = "scaled", true_count_metrics(bm)),
  data.frame(truth = "Drawn from the fit's own prior", true_counts = "fitted", true_count_metrics(bm_fitted)),
  data.frame(truth = "Higher flip rates, structured",  true_counts = "scaled", true_count_metrics(bm_mismatch)),
  data.frame(truth = "Higher flip rates, structured",  true_counts = "fitted", true_count_metrics(bm_mismatch_fitted))
)
measures_table(
  comparison_tc[, -(1:2)],
  measures = c(
    "True mean 0>1 rate", "Estimated mean 0>1 rate", "0>1 rates, correlation", "PPV, Spearman", "PPV, mean absolute error (estimates averaged over simulations)",
    "PPV, mean absolute error (single simulation)", "PPV, sd across simulations", "PPV, mean error",
    "Mean true PPV, genes at or below 0.8", "Mean estimated PPV, same genes", "Sensitivity (higher is better)", "Specificity (higher is better)"
  ),
  columns = paste0(ifelse(comparison_tc$truth == "Drawn from the fit's own prior", "Prior right, ", "Prior wrong, "), comparison_tc$true_counts)
)
```

|  | Prior right, scaled | Prior right, fitted | Prior wrong, scaled | Prior wrong, fitted |
|:---|---:|---:|---:|---:|
| True mean 0\>1 rate | 0.081 | 0.081 | 0.132 | 0.132 |
| Estimated mean 0\>1 rate | 0.121 | 0.075 | 0.121 | 0.125 |
| 0\>1 rates, correlation | 0.974 | 0.983 | 0.962 | 0.977 |
| PPV, Spearman | 0.975 | 0.986 | 0.959 | 0.991 |
| PPV, mean absolute error (estimates averaged over simulations) | 0.017 | 0.009 | 0.075 | 0.027 |
| PPV, mean absolute error (single simulation) | 0.018 | 0.013 | 0.077 | 0.040 |
| PPV, sd across simulations | 0.008 | 0.012 | 0.018 | 0.038 |
| PPV, mean error | 0.013 | 0.003 | 0.063 | 0.010 |
| Mean true PPV, genes at or below 0.8 | 0.661 | 0.661 | 0.588 | 0.588 |
| Mean estimated PPV, same genes | 0.833 | 0.729 | 0.734 | 0.609 |
| Sensitivity (higher is better) | 0.998 | 0.986 | 0.967 | 0.966 |
| Specificity (higher is better) | 0.265 | 0.750 | 0.775 | 0.898 |

Recall the main weakness found above: low PPV values are overestimated,
so a cutoff on estimated PPV keeps too many bad genes. Fitted true
counts go a long way toward mending it. In the benchmark with the wrong
prior, where there are many genes with low PPV, the mean error of the
estimates falls from 0.063 to 0.01, and the specificity of the cutoff
rises from 0.78 to 0.9, for a sensitivity of 0.97 against 0.97. In the
benchmark with the right prior, in which few genes have a low PPV to
begin with, the bias was small already and all but vanishes, and the
specificity of the cutoff rises from 0.26 to 0.75. Note that all of this
happens while the bit-flip correlations remain as unrecovered as before,
so most of the upward bias seen earlier was never due to them.

The table also settles the matter left open earlier, of why the scaled
fits got the overall level of the flip rates wrong. Their mean estimated
0\rightarrow 1 rate is 0.121 in the first benchmark and 0.121 in the
second, though the true means are 0.081 and 0.132. The two benchmarks
start from the same real counts and fit with the same prior, so they
share one scaling factor, and with it one view of how many spots were
lost in decoding, whatever the truth happens to be. The level of the
flip rates follows from that. With fitted true counts the estimated
means are 0.075 and 0.125, each close to its truth.

The gain has a price, which the table shows too. With fitted true
counts, a barcode’s estimate varies more from one simulation to the
next: its standard deviation is 1.5 times as large in the first
benchmark and 2.1 times as large in the second. Bias has been traded for
noise. The trade is a good one on balance. The error of a single
simulation’s estimates, which is what a user with one run can expect,
falls from 0.077 to 0.04 in the second benchmark and from 0.018 to 0.013
in the first. But the noise takes back part of what removing the bias
gives: the error of the estimates averaged over simulations, from which
the noise has largely been averaged out, falls further (from 0.075 to
0.027 in the second benchmark).

Why should scaling the true counts push the estimates up? Take a gene
whose observed count is half misreads. Scaling treats the whole of that
count as a sign of true expression, and so credits the gene with about
twice the true spots it has. Its expected count then overshoots its
observed count, and its expected hits make up too large a share. The
lower a gene’s true PPV, the larger the overstatement.

### Genes which are not there

The extreme case is a gene with no true spots at all. No such gene
appears in the benchmarks above, in which every gene’s observed count
was taken as its true count. But a real panel may well include genes
which are not expressed in the tissue being imaged, and it’s for these
that the two options should differ most.

To see, we stipulate a truth in which a random tenth of the genes are
absent, keep the stipulated flip rates and correlations of the first
benchmark, and simulate once, using the internal functions introduced in
the [previous
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.md):

``` r

set.seed(42)
absent_genes       <- sample(barcode_names[!is_blank], round(0.1 * sum(!is_blank)))
is_absent          <- barcode_names %in% absent_genes
true_counts_absent <- as.integer(ifelse(is_blank | is_absent, 0, STdata[barcode_names, "counts"]))
expected_absent    <- flipFISH:::mQC_expected_at(unname(bm$fr_stip), true_counts_absent, codebook_matrix, 1L, 4L, 6L)
sim_absent         <- flipFISH:::mQC_simulate_at(unname(bm$fr_stip), true_counts_absent, codebook_matrix, 1L, 4L, 321L, FALSE)

# Summary statistics of the simulated run, in the format misread.qc expects
n_cells                <- median(STdata$counts / STdata$rates)
sim_data_absent        <- STdata[barcode_names, ]
sim_data_absent$counts <- sim_absent[, "occ"]
sim_data_absent$rates  <- sim_data_absent$counts / n_cells
cat(
  "Absent genes:", sum(is_absent),
  "\nMedian simulated count, absent genes:", median(sim_absent[is_absent, "occ"]),
  "\nMedian simulated count, blanks:      ", median(sim_absent[is_blank, "occ"])
)
```

``` scroll-output
## Absent genes: 72 
## Median simulated count, absent genes: 14 
## Median simulated count, blanks:       13
```

The absent genes pick up spots all the same, in numbers much like those
of the blanks. Every one of those spots is a misread, so the true PPV of
each absent gene is zero. Now the two fits:

``` r

qc_absent_scaled <- misread.qc(
  sim_data_absent, codebook,
  maxHam  = 1,
  weights = list(blank = 10, prior = 0.5, dispersion = 0.5),
  verbose = FALSE
)
qc_absent_fitted <- misread.qc(
  sim_data_absent, codebook,
  maxHam  = 1,
  weights = list(blank = 10, prior = 0.5, dispersion = 0.5),
  fitted_true_counts = TRUE,
  verbose = FALSE
)
```

``` r

gene_names  <- barcode_names[!is_blank]
gene_absent <- is_absent[!is_blank]
absent_df <- rbind(
  data.frame(true_counts = "Scaled true counts (default)", estimate = qc_absent_scaled$erctc_plus[gene_names, "PPV"]),
  data.frame(true_counts = "Fitted true counts",           estimate = qc_absent_fitted$erctc_plus[gene_names, "PPV"])
)
absent_df$true_counts <- factor(absent_df$true_counts, levels = c("Scaled true counts (default)", "Fitted true counts"))
absent_df$truth  <- rep((expected_absent[, "ehc"] / expected_absent[, "ecc"])[!is_blank], 2)
absent_df$absent <- rep(ifelse(gene_absent, "Absent (true PPV zero)", "Present"), 2)

# Every absent gene has a true PPV of zero, so on a plot of estimated against true PPV they'd all be stacked at
# one point of the horizontal axis. To keep them apart, each is given a place of its own in a strip to the left
# of zero, the same place in both panels, in order of its estimate under scaled true counts.
strip        <- c(-0.24, -0.05)
absent_order <- rank(qc_absent_scaled$erctc_plus[gene_names[gene_absent], "PPV"], ties.method = "first")
absent_df$x  <- absent_df$truth
absent_df$x[absent_df$absent != "Present"] <- rep(strip[1] + diff(strip) * (absent_order - 1) / (sum(gene_absent) - 1), 2)
zero_label   <- aggregate(estimate ~ true_counts, absent_df[absent_df$absent != "Present", ], function(e) sum(e == 0))
zero_label$label <- paste(zero_label$estimate, "at exactly zero")
ggplot(absent_df, aes(x = x, y = estimate, color = absent)) +
  annotate("rect", xmin = strip[1] - 0.02, xmax = strip[2] + 0.02, ymin = -Inf, ymax = Inf, fill = "grey93") +
  annotate("segment", x = 0, y = 0, xend = 1, yend = 1, linetype = "dashed") +
  geom_point(size = 1, alpha = 0.6) +
  geom_text(data = zero_label, aes(x = mean(strip), y = -0.08, label = label), inherit.aes = FALSE, size = 3, color = "red3") +
  facet_wrap(~ true_counts) +
  scale_x_continuous(breaks = c(mean(strip), 0, 0.25, 0.5, 0.75, 1), labels = c("Absent\ngenes", "0", "0.25", "0.5", "0.75", "1")) +
  scale_color_manual(values = c("Absent (true PPV zero)" = "red3", "Present" = "skyblue4")) +
  coord_cartesian(ylim = c(-0.1, 1)) +
  labs(
    title = "PPV by gene barcode, with a tenth of the genes absent",
    x     = "True PPV (the absent genes, all with a true PPV of zero, are spread over the strip at left)",
    y     = "Estimated PPV",
    color = "Gene"
  ) +
  theme_minimal() + white_bg +
  theme(legend.position = "bottom", panel.grid.minor.x = element_blank())
```

![](tutorial_benchmarks_files/figure-html/absent_results-1.png)

``` r

absent_table <- do.call(rbind, lapply(split(absent_df, absent_df$true_counts), function(d) {
  a <- d$absent != "Present"
  data.frame(
    true_counts      = d$true_counts[1],
    absent_mean      = mean(d$estimate[a]),
    absent_max       = max(d$estimate[a]),
    absent_zero      = sum(d$estimate[a] == 0),
    absent_half      = sum(d$estimate[a] > 0.5),
    absent_kept      = sum(d$estimate[a] > 0.8),
    present_MAE      = mean(abs(d$estimate - d$truth)[!a]),
    present_bias     = mean((d$estimate - d$truth)[!a])
  )
}))
measures_table(
  absent_table[, -1],
  measures = c(
    "Absent genes: mean estimated PPV", "Absent genes: highest estimated PPV", "Absent genes with an estimate of exactly zero",
    "Absent genes with an estimate above 0.5", "Absent genes with an estimate above 0.8", "Present genes: mean absolute error", "Present genes: mean error"
  ),
  columns = as.character(absent_table$true_counts)
)
```

|  | Scaled true counts (default) | Fitted true counts |
|:---|---:|---:|
| Absent genes: mean estimated PPV | 0.522 | 0.195 |
| Absent genes: highest estimated PPV | 0.820 | 0.800 |
| Absent genes with an estimate of exactly zero | 2 | 30 |
| Absent genes with an estimate above 0.5 | 47 | 7 |
| Absent genes with an estimate above 0.8 | 2 | 0 |
| Present genes: mean absolute error | 0.016 | 0.013 |
| Present genes: mean error | 0.011 | 0.004 |

In the plot, the absent genes are the red points in the shaded strip at
the left of each panel. Each has the same place in the strip in both
panels, and they are set out in order of their estimate under scaled
true counts. So the rising line of red points on the left is the scaled
estimates from lowest to highest, and the panel on the right shows where
each of those genes ends up with fitted true counts: 30 of them in a row
along the bottom, at exactly zero.

With scaled true counts, the absent genes are given a PPV of 0.52 on
average, and 47 of the 72 are given more than 0.5. No reading of those
numbers is right: these genes have no precision to speak of. With fitted
true counts the average is 0.2, 30 of the genes are given exactly zero,
and 7 are given more than 0.5. That’s far better, though still some way
from zero across the board. The estimates for the genes which are
present improve a little as well.

Now look at the worst cases. Under scaled true counts, 2 of the absent
genes are given an estimate above 0.8 (with 14 and 78 simulated spots,
where the median blank has 13), and would survive a cutoff there. Under
fitted true counts none does, but the highest estimate is 0.8, which is
no margin of safety. Under either option, the estimate for an absent
gene turns on how many misreads the fitted model expects for that one
barcode. When the model expects too few, the spots left over are
credited to the gene. Fitted true counts make this much rarer. They do
not rule it out, and in other simulations of this kind we have seen them
give an estimate above 0.8 to an absent gene with six spots. Hence the
advice in the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#fitting-the-true-counts)
not to trust a high PPV for a gene whose count does not clearly exceed
the blank counts, whichever option is used.

One more thing can be checked here which cannot be checked with real
data: the true counts themselves. Summed over the genes, the scaled true
counts come to 2.17 times the stipulated total, and the fitted true
counts to 0.73 times. Neither option is told how many spots were lost in
decoding, and neither works it out reliably. The scaled factor is
computed from flip rates drawn from the prior, before the data have had
any say, so how close it lands is a matter of how close that draw
happens to be to the truth. The fitted true counts answer to the data,
but the counts of a run say a good deal about how misreads are spread
over the barcodes, which is what PPV depends on, and much less about the
overall rate at which spots are lost.

## Summary

When data are simulated from known flip rates and correlations, and fit
with the settings recommended in the basic demo (with scaled true
counts, except where noted):

- **The pattern of flip rates across bits is recovered**, for the
  0\rightarrow 1 rates especially. **Their overall level is not**, with
  scaled true counts, which fix it in advance. With fitted true counts
  it is.
- **Bit-flip correlations are not recovered.** The counts are far less
  sensitive to them than to flip rates, and the fit leaves them where
  the prior puts them.
- **PPV is recovered well enough to rank barcodes reliably**, with rank
  correlations above 0.9 between estimated and true values, even when
  the prior is wrong.
- **Low PPV values are overestimated** with scaled true counts, the
  default. The least precise barcodes are identified as such, but are
  less precise than estimated.
- **Fitted true counts remove most of that overestimate**, give much
  lower estimates for genes which are absent, and make a cutoff on
  estimated PPV better at discarding bad genes. They take longer, and
  their estimates vary more from run to run.
- **An absent gene can still be given a high estimate**, when the fitted
  model expects too few misreads for its barcode. This is much rarer
  with fitted true counts, but happens under both options.
- **Estimated PPV tracks true precision better than count or CR does**,
  and cutoffs on count or CR set by blanks are erratic.
- **The confidence intervals are conservative**, containing the truth
  far more often than their nominal 95% and being correspondingly wide.
  Their widths do indicate which estimates are the more fragile.
- **The penalty terms matter.** Without them, recovery of both flip
  rates and PPV is worse.

All of this is conditional on the model being right about where misreads
come from. The simulations here generate misreads the same way the fit
assumes they arise, by bit flips of true transcripts, and they cannot
test that assumption. A real run may have sources of blank counts which
no pattern of bit flips describes. The closest thing to a test with real
data is the fit to the blank counts themselves (see the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#did-the-model-fit))
and, where uncorrected counts are available, a comparison of observed
confidence ratios to the ones the fitted model implies.
