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
provides a function for this, sim.benchmark. This tutorial uses it to
ask the question on which the value of the method turns. A cutoff on
count cannot tell two genes with the same count apart. Can a cutoff on
estimated PPV? That is: among genes with low counts, does it separate
those whose spots are mostly real from those whose spots are mostly not?

Two caveats apply throughout, and they’re best stated up front.

The first is about what the simulated genes are. Left to itself,
sim.benchmark takes each gene’s observed count as its true count. That
builds in the answer to the question just asked: no gene is absent, and
a gene with a low count is truly expressed at a low level by
construction. So this tutorial sets the truth *independently* of the
observed counts, with some genes absent, as the simulations behind the
paper do.

The second is that a benchmark of this kind tests whether the method
recovers the truth *when its model of how false spots arise is right*.
It cannot tell us whether that model is right for a real MERFISH run.
The paper goes further, with simulations in which background, or the
whole of decoding, arises in ways the model doesn’t describe. Those need
simulators of their own and are not reproduced here; their results are
summarized [at the end](#when-the-model-is-wrong).

## How the benchmark works

The function sim.benchmark takes the same input as misread.qc, i.e., a
codebook and a table of summary statistics, and proceeds in five steps:

1.  **Take the true counts.** The count given for each gene in the table
    is taken as its true count. Each blank’s true count is zero.
2.  **Stipulate the parameters.** A 1\rightarrow 0 and a 0\rightarrow 1
    flip rate for each bit, and two correlations for each pair of bits,
    are drawn at random from the prior (or from another distribution,
    given by the argument stip_fliprate_priors). The number of empty
    spots is set through stip_empty_sites. By default it’s the number at
    which, under the stipulated flip rates, the blanks are expected to
    total what the table says they total. These stipulated values are
    the ground truth.
3.  **Compute what’s expected.** The read, corrected, hit, and
    background counts expected for each barcode under the stipulated
    values are computed analytically.
4.  **Simulate.** For every spot, occupied or empty, each bit is flipped
    or not at random, with the probability of a flip depending on the
    bit’s flip rate and on which earlier bits flipped, exactly as in the
    conditional probability model which misread.qc fits. (The [previous
    tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.md)
    spells that model out.) The resulting reads are decoded and counted.
    As the flips are drawn one bit at a time from Bernoulli
    distributions, we call this a *Bernoulli simulation*.
5.  **Fit.** The simulated corrected counts are handed to misread.qc, as
    if they were data from a real run. The fit does not get to see the
    true counts of step 1, the parameters of step 2, or which spots were
    hits.

Steps 4 and 5 are repeated n_sims times, each with a fresh simulation
from the same stipulated values.

Step 1 is where the truth gets in, and it’s the step we take over.
Whatever counts are put in the table for the genes *are* the truth of
the simulation.

## Stipulating a truth

We’ll use the demo codebook, and the summary statistics for the cells in
the primary auditory cortex of the first mouse as a source of realistic
numbers: about 4{,}900 cells and 6 million spots. (The whole slice has
about 225 million. The benchmark simulates every spot individually, so
its run time grows with the number of spots.)

``` r

library(flipFISH)
codebook           <- read.csv(system.file("extdata", "codebook_obs.csv", package = "flipFISH"), row.names = 1)
rownames(codebook) <- gsub("-", ".", rownames(codebook))
summary_stats_data <- read.csv(system.file("extdata", "summary_stats_ACx_all_mice.csv", package = "flipFISH"), row.names = 1)
STdata             <- summary_stats_data[summary_stats_data$mouse == 1, ]
rownames(STdata)   <- STdata$gene
STdata             <- STdata[rownames(codebook), c("rates", "variance", "counts")]
bit_org            <- read.csv(system.file("extdata", "bit_organization.csv", package = "flipFISH"))
bit_org            <- bit_org[order(bit_org$bitNumber), ]
is_blank           <- grepl("Blank", rownames(codebook))
n_cells            <- median(STdata$counts / STdata$rates)
blank_level        <- mean(STdata$counts[is_blank])
cat("Mean count of a blank in the real data:", round(blank_level))
```

``` scroll-output
## Mean count of a blank in the real data: 603
```

The truth is drawn at random, without reference to which gene is which.
Each of the 721 genes is put in one of three groups:

- **Absent** (16% of genes): a true count of zero.
- **Low** (48%): a true count drawn between a tenth of the real blank
  level and five times it, evenly on a log scale.
- **Expressed** (36%): a true count drawn from the real counts of the
  genes above five times the blank level.

These proportions are a stipulation. In the real panel about 36% of
genes have counts above five times the blank level, and how the rest
divide between absent and low is not known.

``` r

make_truth <- function(seed) {
  set.seed(seed)
  genes   <- which(!is_blank)
  n       <- length(genes)
  n_group <- c(absent = round(0.16 * n), low = round(0.48 * n))
  n_group <- c(n_group, expressed = n - sum(n_group))
  group   <- sample(rep(names(n_group), n_group))
  truth   <- numeric(n)
  truth[group == "low"]       <- exp(runif(n_group[["low"]], log(0.1 * blank_level), log(5 * blank_level)))
  expressed_pool              <- STdata$counts[genes][STdata$counts[genes] > 5 * blank_level]
  truth[group == "expressed"] <- sample(expressed_pool, n_group[["expressed"]], replace = TRUE)
  # A table in the format sim.benchmark expects, with the stipulated true counts in place of the observed gene
  # counts. The blank rows keep their observed counts, which sim.benchmark uses only to set the number of empty spots.
  x               <- STdata
  x$counts[genes] <- round(truth)
  x$rates         <- x$counts / n_cells
  list(STdata = x, group = setNames(group, rownames(codebook)[genes]))
}
truth_1 <- make_truth(1)
print(table(truth_1$group))
```

``` scroll-output
## 
##    absent expressed       low 
##       115       260       346
```

## Running the benchmark

One draw of the truth gives a few dozen low-count genes which are well
decoded, which is too few to say much. So we draw the truth five times
and run the benchmark on each, with one simulation apiece. The fit is
the one recommended in the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.md).

``` r

fit_weights <- list(blank = 10, prior = 0.5, dispersion = 0.5)
n_draws     <- 5
truths      <- lapply(seq_len(n_draws), make_truth)
bench       <- lapply(truths, function(tr) sim.benchmark(
  STdata   = tr$STdata,
  codebook = codebook,
  bit_org  = bit_org,
  n_sims   = 1,
  maxHam   = 1,
  weights  = fit_weights,
  verbose  = FALSE
))
```

The stipulated flip rates and correlations are drawn with a fixed random
seed, so they are the same in all five. What differs between them is
which genes are absent, low, and expressed, and the simulated spots.

### What comes back

``` r

print(names(bench[[1]]))
```

``` scroll-output
##  [1] "fr_stip"          "erc_exp"          "ecc_exp"          "ehc_exp"          "CR__exp"          "PPV_exp"          "orc_sim"          "occ_sim"          "ohc_sim"          "CR__sim"          "PPV_sim"          "fr__est"          "erc_est"          "ecc_est"          "ehc_est"          "CR__est"          "PPV_est"          "msle_est"         "msle_stip"        "empty_sites_stip" "ebc_exp"          "obc_sim"          "ebc_est"          "empty_sites_est"
```

The names follow a pattern. Elements ending in \_exp are what’s
*expected* under the stipulated values, elements ending in \_sim are
what was *observed* in each simulation, and elements ending in \_est are
what misread.qc *estimated* from each simulation. The prefixes erc, ecc,
ehc, and ebc stand for expected read, corrected, hit, and background
count, and orc, occ, ohc, and obc for their observed counterparts. The
stipulated parameters are in fr_stip and empty_sites_stip.

Barcodes are in the order used internally: genes first, then blanks,
each sorted by decreasing rate. The following function recovers that
order and gathers what we need, for the genes, into one table per draw.
The true PPV of a gene is the share of its simulated spots which were
hits, counted in the simulation.

``` r

gather <- function(bm, tr, draw) {
  x      <- tr$STdata
  bl     <- grepl("Blank", rownames(x))
  ord    <- c(rownames(x)[!bl][order(x$rates[!bl], decreasing = TRUE)], rownames(x)[bl][order(x$rates[bl], decreasing = TRUE)])
  gene   <- !grepl("Blank", ord)
  count  <- bm$occ_sim[1, ]
  blanks <- count[!gene]
  data.frame(
    draw      = draw,
    gene      = ord[gene],
    group     = tr$group[ord[gene]],
    count     = count[gene],
    x_blank   = count[gene] / mean(blanks),                 # count as a multiple of the mean blank count
    PPV_true  = bm$ohc_sim[1, gene] / count[gene],
    PPV_est   = bm$PPV_est[1, gene],
    kept_count_strict = count[gene] > max(blanks),             # count cutoff: the most numerous blank
    kept_count_loose  = count[gene] > mean(blanks) + 2 * sd(blanks) # count cutoff: mean blank plus two standard deviations
  )
}
genes <- do.call(rbind, lapply(seq_len(n_draws), function(k) gather(bench[[k]], truths[[k]], k)))
genes <- genes[genes$count > 0, ]                            # a gene with no spots has no PPV
print(head(genes[order(genes$x_blank), ], 4), digits = 3, row.names = FALSE)
```

``` scroll-output
##  draw    gene  group count x_blank PPV_true PPV_est kept_count_strict kept_count_loose
##     4  Dlgap2 absent    52  0.0866        0  0.0812             FALSE            FALSE
##     3  Dlgap2 absent    96  0.1594        0  0.0000             FALSE            FALSE
##     5  Dlgap2 absent   100  0.1660        0  0.0000             FALSE            FALSE
##     5 Gprasp2 absent   116  0.1926        0  0.0000             FALSE            FALSE
```

### Is the simulation behaving?

``` r

sim_check <- do.call(rbind, lapply(seq_len(n_draws), function(k) {
  bm   <- bench[[k]]
  gene <- seq_len(sum(!is_blank))
  data.frame(
    draw             = k,
    gene_spots       = sum(bm$occ_sim[1, gene]),
    blank_spots      = sum(bm$occ_sim[1, -gene]),
    blank_expected   = sum(bm$ecc_exp[-gene]),
    background_share = sum(bm$obc_sim[1, -gene]) / sum(bm$occ_sim[1, -gene]),
    empty_sites      = bm$empty_sites_stip
  )
}))
knitr::kable(sim_check, digits = c(0, 0, 0, 0, 2, 0), format.args = list(big.mark = ","), col.names = c(
  "Draw", "Gene spots, simulated", "Blank spots, simulated", "Blank spots, expected", "Background as a share of blank spots", "Empty spots, stipulated"
))
```

| Draw | Gene spots, simulated | Blank spots, simulated | Blank spots, expected | Background as a share of blank spots | Empty spots, stipulated |
|---:|---:|---:|---:|---:|---:|
| 1 | 2,842,895 | 59,084 | 59,121 | 0.75 | 3,129,061 |
| 2 | 3,254,411 | 59,174 | 59,121 | 0.68 | 2,846,126 |
| 3 | 3,848,645 | 59,021 | 59,121 | 0.60 | 2,523,370 |
| 4 | 3,382,754 | 58,838 | 59,121 | 0.67 | 2,811,658 |
| 5 | 3,430,161 | 59,038 | 59,121 | 0.66 | 2,752,436 |

The simulated blank counts match what’s expected, as they should. In
these simulations background makes up 60% to 75% of the spots on blanks,
and misreads of transcripts the rest. (That share is a consequence of
the stipulated flip rates and the default number of empty spots. It can
be moved by setting stip_empty_sites.)

## Recovering the parameters

### Flip rates

``` r

m       <- ncol(codebook)
fr_stip <- bench[[1]]$fr_stip
fr_est  <- sapply(bench, function(bm) bm$fr__est[1, ])
is10    <- grepl("rate10", names(fr_stip))
is01    <- grepl("rate01", names(fr_stip))
iscorr  <- grepl("^corr", names(fr_stip))
fr_df <- rbind(
  data.frame(stipulated = fr_stip[is10], estimated = rowMeans(fr_est[is10, ]), type = "1>0 flips"),
  data.frame(stipulated = fr_stip[is01], estimated = rowMeans(fr_est[is01, ]), type = "0>1 flips")
)
lim <- c(0, max(fr_df$stipulated, fr_df$estimated))
ggplot(fr_df, aes(x = stipulated, y = estimated)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 2, color = "skyblue4") +
  facet_wrap(~ type) +
  coord_equal(xlim = lim, ylim = lim) +
  labs(title = "Flip rates, by bit: estimated (mean of five fits) vs stipulated", x = "Stipulated flip rate", y = "Estimated flip rate") +
  theme_minimal() + white_bg
```

![](tutorial_benchmarks_files/figure-html/plot_fr_benchmark-1.png)

``` r

fr_table <- data.frame(
  rate            = c("1>0", "0>1"),
  mean_stipulated = c(mean(fr_stip[is10]), mean(fr_stip[is01])),
  mean_estimated  = c(mean(fr_est[is10, ]), mean(fr_est[is01, ])),
  r_lowest        = c(min(apply(fr_est[is10, ], 2, cor, fr_stip[is10])), min(apply(fr_est[is01, ], 2, cor, fr_stip[is01]))),
  r_highest       = c(max(apply(fr_est[is10, ], 2, cor, fr_stip[is10])), max(apply(fr_est[is01, ], 2, cor, fr_stip[is01])))
)
knitr::kable(fr_table, digits = 3, col.names = c(
  "Flip rate", "Mean, stipulated", "Mean, estimated", "Correlation across bits, lowest of five fits", "Correlation across bits, highest"
))
```

| Flip rate | Mean, stipulated | Mean, estimated | Correlation across bits, lowest of five fits | Correlation across bits, highest |
|:---|---:|---:|---:|---:|
| 1\>0 | 0.10 | 0.097 | 0.454 | 0.797 |
| 0\>1 | 0.05 | 0.044 | 0.985 | 0.994 |

The pattern of 0\rightarrow 1 rates across bits is recovered closely,
and that of the 1\rightarrow 0 rates less so. Every barcode has
twenty-four 0s and four 1s, and background arises from 0\rightarrow 1
flips alone, so the counts hold far more information about the one than
the other.

The mean rates come out near the stipulated ones too, but that deserves
less credit than it seems to. The truth here was drawn from the same
prior the fit is penalized toward, so a fit which never moved the level
away from the prior would look just as good. What these numbers show is
that the fit doesn’t push the level somewhere wrong. They don’t show
that the counts could find it unaided.

### Correlations

``` r

corr_df <- data.frame(stipulated = fr_stip[iscorr], estimated = rowMeans(fr_est[iscorr, ]))
lim     <- c(-1, 1) * max(abs(corr_df))
ggplot(corr_df, aes(x = stipulated, y = estimated)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 0.6, alpha = 0.4, color = "skyblue4") +
  coord_equal(xlim = lim, ylim = lim) +
  labs(title = "Bit-flip correlations: estimated vs stipulated", x = "Stipulated correlation", y = "Estimated correlation (mean of five fits)") +
  theme_minimal() + white_bg
```

![](tutorial_benchmarks_files/figure-html/corr_recovery-1.png)

``` r

cat(
  "Standard deviation of the stipulated correlations:", round(sd(fr_stip[iscorr]), 3),
  "\nStandard deviation of the estimated correlations: ", round(sd(rowMeans(fr_est[iscorr, ])), 3),
  "\nCorrelation between the two:                      ", round(cor(corr_df$stipulated, corr_df$estimated), 2)
)
```

``` scroll-output
## Standard deviation of the stipulated correlations: 0.071 
## Standard deviation of the estimated correlations:  0.002 
## Correlation between the two:                       0.31
```

The correlations are not recovered. The estimates stay close to zero,
where the prior holds them, with a spread a small fraction of the
truth’s, and bear only a weak relation to the stipulated values. There
are 756 of them and the counts of 819 barcodes to go on, most of which
(the genes) are matched by construction, so this is no surprise. It’s
the reason the penalties are needed, and the reason a fitted correlation
should never be read as a measurement.

### Empty spots and background

``` r

bg_table <- do.call(rbind, lapply(seq_len(n_draws), function(k) {
  bm <- bench[[k]]
  data.frame(
    draw             = k,
    sites_stipulated = bm$empty_sites_stip,
    sites_estimated  = bm$empty_sites_est[1],
    bg_simulated     = sum(bm$obc_sim[1, ]),
    bg_estimated     = sum(bm$ebc_est[1, ])
  )
}))
bg_table$sites_ratio <- bg_table$sites_estimated / bg_table$sites_stipulated
bg_table$bg_ratio    <- bg_table$bg_estimated / bg_table$bg_simulated
knitr::kable(bg_table, digits = c(0, 0, 0, 0, 0, 2, 2), format.args = list(big.mark = ","), col.names = c(
  "Draw", "Empty spots, stipulated", "Empty spots, estimated", "Background spots, simulated", "Background spots, estimated", "Ratio, empty spots", "Ratio, background spots"
))
```

| Draw | Empty spots, stipulated | Empty spots, estimated | Background spots, simulated | Background spots, estimated | Ratio, empty spots | Ratio, background spots |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3,129,061 | 4,110,719 | 364,699 | 369,347 | 1.31 | 1.01 |
| 2 | 2,846,126 | 3,830,709 | 331,480 | 347,640 | 1.35 | 1.05 |
| 3 | 2,523,370 | 3,269,290 | 293,861 | 306,849 | 1.30 | 1.04 |
| 4 | 2,811,658 | 3,826,745 | 327,515 | 340,559 | 1.36 | 1.04 |
| 5 | 2,752,436 | 3,612,580 | 320,673 | 328,344 | 1.31 | 1.02 |

The number of empty spots and the amount of background are different
things, and the table shows why they are kept apart. How much background
lands on the barcodes is what the counts bear on. The number of empty
spots needed to produce it depends on the 0\rightarrow 1 flip rates, and
the two trade against each other: somewhat lower rates and somewhat more
empty spots give much the same background. The estimated number of empty
spots should be read accordingly.

## Recovering PPV

``` r

genes$truth <- ifelse(genes$PPV_true >= 0.8, "Truly good (true PPV at least 0.8)", ifelse(genes$PPV_true < 0.5, "Truly bad (true PPV below 0.5)", "In between"))
genes$truth <- factor(genes$truth, levels = c("Truly good (true PPV at least 0.8)", "In between", "Truly bad (true PPV below 0.5)"))
ggplot(genes, aes(x = PPV_true, y = PPV_est, color = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 0.7, alpha = 0.5) +
  scale_color_manual(values = c(absent = "red3", low = "orange3", expressed = "skyblue4")) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Estimated vs true PPV, every gene in five simulated runs", x = "True PPV", y = "Estimated PPV", color = "Stipulated group") +
  theme_minimal() + white_bg + theme(legend.position = "bottom")
```

![](tutorial_benchmarks_files/figure-html/ppv_recovery-1.png)

``` r

cat(
  "Rank correlation, estimated with true PPV:", round(cor(genes$PPV_est, genes$PPV_true, method = "spearman"), 3),
  "\nMean absolute error:                      ", round(mean(abs(genes$PPV_est - genes$PPV_true)), 3),
  "\nMean error (estimated minus true):        ", round(mean(genes$PPV_est - genes$PPV_true), 3)
)
```

``` scroll-output
## Rank correlation, estimated with true PPV: 0.977 
## Mean absolute error:                       0.038 
## Mean error (estimated minus true):         0.011
```

The absent genes are the red points stacked at a true PPV of zero. Every
spot decoded as one of them is false.

Over all genes the estimates track the truth closely. But “all genes”
flatters any method, since most of the panel is either well expressed,
with a PPV near one, or obviously not. A count cutoff would do well by
this measure too. The genes worth looking at are the ones with low
counts.

### Low-count genes

Call a gene *low-count* if its count is at most five times the mean
count of a blank in the same simulated run. Among these, call a gene
*truly good* if its true PPV is at least 0.8 and *truly bad* if it’s
below 0.5. (Genes in between are neither. We’ll come back to them.) A
rule keeps a gene or discards it. Our rule is to keep a gene if its
estimated PPV is at least 0.8. For comparison, there are the two count
cutoffs in common use: keep a gene if its count exceeds that of the most
numerous blank, or if it exceeds the mean blank count by more than two
standard deviations.

``` r

band        <- genes[genes$x_blank <= 5, ]
band$kept   <- band$PPV_est >= 0.8
kept_table  <- do.call(rbind, lapply(levels(band$truth), function(tr) {
  x <- band[band$truth == tr, ]
  data.frame(truth = tr, genes = nrow(x), kept_PPV = sum(x$kept), kept_strict = sum(x$kept_count_strict), kept_loose = sum(x$kept_count_loose))
}))
knitr::kable(kept_table, col.names = c(
  "Low-count genes, five runs pooled", "Number", "Kept by estimated PPV", "Kept by the count of the most numerous blank", "Kept by mean blank plus two sd"
))
```

| Low-count genes, five runs pooled | Number | Kept by estimated PPV | Kept by the count of the most numerous blank | Kept by mean blank plus two sd |
|:---|---:|---:|---:|---:|
| Truly good (true PPV at least 0.8) | 227 | 206 | 197 | 208 |
| In between | 555 | 13 | 301 | 345 |
| Truly bad (true PPV below 0.5) | 1809 | 0 | 189 | 282 |

Of the 227 truly good low-count genes, the PPV cutoff keeps 206. Of the
1809 truly bad ones, it keeps 0. The stricter count cutoff keeps 197 and
189, and the looser one 208 and 282. Of the 575 absent genes with any
spots, 575 are given an estimate below one half, and 278 an estimate of
exactly zero.

### Genes matched for count

The table above is not quite the comparison we set out to make. Even
among low-count genes, count carries information: the truly good ones
tend to have the higher counts. To ask whether estimated PPV knows
something count does not, the comparison should be made between genes
which count cannot tell apart. So, within each simulated run, we pair
each truly bad low-count gene with the truly good one nearest to it in
count, if there is one within 10% which hasn’t been used already. On the
paired genes, a rule’s *balanced accuracy* is the average of two shares:
the share of the truly good genes it keeps (its *sensitivity*) and the
share of the truly bad genes it discards (its *specificity*). A rule
which guesses scores 0.5, and a perfect rule scores 1.

``` r

match_pairs <- function(d, tolerance = 0.1) {
  bad_i  <- which(d$truth == "Truly bad (true PPV below 0.5)")
  good_i <- which(d$truth == "Truly good (true PPV at least 0.8)")
  bad_i  <- bad_i[order(d$count[bad_i])]
  pairs  <- NULL
  for (b in bad_i) {
    free <- setdiff(good_i, pairs$good)
    if (length(free) == 0) break
    g <- free[which.min(abs(d$count[free] - d$count[b]))]
    if (abs(d$count[g] - d$count[b]) <= tolerance * d$count[b]) pairs <- rbind(pairs, data.frame(bad = b, good = g))
  }
  pairs
}
paired <- do.call(rbind, lapply(split(band, band$draw), function(d) {
  p <- match_pairs(d)
  rbind(d[p$good, ], d[p$bad, ])
}))
is_good <- paired$truth == "Truly good (true PPV at least 0.8)"
balanced <- function(kept) c(
  sensitivity = mean(kept[is_good]),
  specificity = mean(!kept[!is_good]),
  balanced_accuracy = (mean(kept[is_good]) + mean(!kept[!is_good])) / 2
)
score_table <- rbind(
  "Estimated PPV at least 0.8"                      = balanced(paired$PPV_est >= 0.8),
  "Count above the most numerous blank"             = balanced(paired$kept_count_strict),
  "Count above mean blank plus two sd"              = balanced(paired$kept_count_loose)
)
cat("Matched pairs, five runs pooled:", sum(is_good), "\n")
```

``` scroll-output
## Matched pairs, five runs pooled: 122
```

``` r

knitr::kable(data.frame(rule = rownames(score_table), score_table), digits = 2, row.names = FALSE, col.names = c(
  "Rule", "Sensitivity (higher is better)", "Specificity (higher is better)", "Balanced accuracy (higher is better)"
))
```

| Rule | Sensitivity (higher is better) | Specificity (higher is better) | Balanced accuracy (higher is better) |
|:---|---:|---:|---:|
| Estimated PPV at least 0.8 | 0.85 | 1.00 | 0.93 |
| Count above the most numerous blank | 0.75 | 0.28 | 0.52 |
| Count above mean blank plus two sd | 0.84 | 0.20 | 0.52 |

On genes matched for count, the two count cutoffs score 0.52 and 0.52,
i.e., they guess, as any rule based on count must. The PPV cutoff scores
0.93 (run by run: 0.97, 0.9, 0.91, 0.92, 0.92). Its errors are nearly
all on one side. It keeps 0 of the 122 truly bad genes, and misses 18 of
the 122 truly good ones, whose true PPV has a median of 0.81, not far
above the cutoff.

This is the result the method needs: when the data arise as the model
assumes, estimated PPV separates low-count genes which count cannot. The
paper runs the same test at larger scale (ten truths, each with its own
stipulated parameters, and a resampling test fixed in advance) and comes
to the same conclusion.

### How far off are the estimates?

``` r

err_table <- do.call(rbind, lapply(levels(band$truth), function(tr) {
  x <- band[band$truth == tr, ]
  data.frame(truth = tr, mean_true = mean(x$PPV_true), mean_est = mean(x$PPV_est), rmse = sqrt(mean((x$PPV_est - x$PPV_true)^2)))
}))
knitr::kable(err_table, digits = 2, col.names = c("Low-count genes", "Mean true PPV", "Mean estimated PPV", "Root-mean-square error"))
```

| Low-count genes | Mean true PPV | Mean estimated PPV | Root-mean-square error |
|:---|---:|---:|---:|
| Truly good (true PPV at least 0.8) | 0.86 | 0.85 | 0.02 |
| In between | 0.66 | 0.65 | 0.04 |
| Truly bad (true PPV below 0.5) | 0.15 | 0.17 | 0.08 |

The genes in between, with a true PPV from 0.5 up to 0.8, were left out
of the comparison above. Of the 555 of them, the PPV cutoff keeps 13. A
cutoff of 0.8 on an estimate with an error of this size will put some
genes near the line on the wrong side of it. If the cost of keeping a
gene with a true PPV of 0.7 is high, a stricter cutoff on the estimate
is the remedy.

## Are the confidence intervals trustworthy?

sim.benchmark doesn’t return confidence intervals, so to check them we
refit the first simulated run with misread.qc directly. Its simulated
counts are turned back into a table of summary statistics. (Only the
counts matter to this method. The rates are filled in from them, and the
variances are not used.)

``` r

sim_STdata <- function(bm, tr) {
  x   <- tr$STdata
  bl  <- grepl("Blank", rownames(x))
  ord <- c(rownames(x)[!bl][order(x$rates[!bl], decreasing = TRUE)], rownames(x)[bl][order(x$rates[bl], decreasing = TRUE)])
  out <- data.frame(counts = bm$occ_sim[1, ], row.names = ord)
  out$rates    <- out$counts / n_cells
  out$variance <- x[ord, "variance"]
  out[, c("rates", "variance", "counts")]
}
qc_1 <- misread.qc(sim_STdata(bench[[1]], truths[[1]]), codebook, bit_org = bit_org, maxHam = 1, weights = fit_weights, verbose = FALSE)
g1   <- genes[genes$draw == 1, ]
ci   <- qc_1$erctc_plus[g1$gene, c("PPV", "PPV_lower", "PPV_upper")]
g1$covered <- g1$PPV_true >= ci$PPV_lower & g1$PPV_true <= ci$PPV_upper
g1$width   <- ci$PPV_upper - ci$PPV_lower
cat(
  "Same estimates as sim.benchmark's own fit:", isTRUE(all.equal(ci$PPV, g1$PPV_est, tolerance = 1e-6)),
  "\nShare of genes whose 95% interval contains the true PPV:  all", round(mean(g1$covered), 3), "  low-count", round(mean(g1$covered[g1$x_blank <= 5]), 3),
  "\nMedian width of the interval:                              all", round(median(g1$width), 2), "  low-count", round(median(g1$width[g1$x_blank <= 5]), 2)
)
```

``` scroll-output
## Same estimates as sim.benchmark's own fit: TRUE 
## Share of genes whose 95% interval contains the true PPV:  all 0.985   low-count 0.979 
## Median width of the interval:                              all 0.84   low-count 1
```

A 95% interval should contain the truth about 95% of the time. Here it
does so for 98% of genes, and for 98% of the low-count ones. That is not
the success it sounds like: the median width of the interval among the
low-count genes is 1, where the whole range of PPV is one. An interval
which spans most of what’s possible will contain the truth, and says
little. So here the intervals are safe, in that they don’t claim more
than the counts support, and for a single low-count gene they are close
to uninformative. That safety is measured, not built in: the formula is
a heuristic, with features which widen the interval and others which
narrow it (see the [methods
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.md)),
and this check is the only way to know how they balance. The point
estimates did far better than the intervals let on: among the low-count
genes their root-mean-square error was under 0.1. The intervals also
cover only the uncertainty which comes from the counts. In the paper’s
simulations they contained the truth less often under a decoder and
filter unlike the model (G3), and when read counts were fitted as well
and background was not the model’s.

## Do the penalties help?

The fits above up-weighted the blanks and penalized departures from the
prior. Here is the first simulated run again, fit with neither (a blank
weight of 1 and penalty weights of 0), and with the [feasibility
check](https://oviedolab.org/flipFISH/articles/tutorial_basic.md)
applied to both fits:

``` r

qc_1_unpen <- misread.qc(sim_STdata(bench[[1]], truths[[1]]), codebook, bit_org = bit_org, maxHam = 1, weights = list(blank = 1, prior = 0, dispersion = 0), verbose = FALSE)
compare_fits <- function(qc, label) {
  est  <- qc$erctc_plus[g1$gene, "PPV"]
  low  <- g1$x_blank <= 5
  good <- low & g1$PPV_true >= 0.8
  bad  <- low & g1$PPV_true < 0.5
  corr <- qc$fliprates[grepl("^corr", names(qc$fliprates))]
  data.frame(
    fit = label, msle = qc$msle, sd_corr = sd(corr), max_corr = max(abs(corr)), rms_gap = feasibility.check(qc, codebook)$rms_gap,
    rmse_low = sqrt(mean((est - g1$PPV_true)[low]^2)), good_kept = sum(est[good] >= 0.8), bad_kept = sum(est[bad] >= 0.8)
  )
}
pen_table <- rbind(compare_fits(qc_1, "Recommended weights"), compare_fits(qc_1_unpen, "No penalties, blanks not up-weighted"))
knitr::kable(pen_table, digits = c(0, 4, 3, 2, 3, 3, 0, 0), col.names = c(
  "Fit", "Final msle", "sd of fitted correlations", "Largest fitted correlation (absolute)", "Feasibility: RMS gap", "RMSE of PPV, low-count genes", "Truly good low-count genes kept", "Truly bad low-count genes kept"
))
```

| Fit | Final msle | sd of fitted correlations | Largest fitted correlation (absolute) | Feasibility: RMS gap | RMSE of PPV, low-count genes | Truly good low-count genes kept | Truly bad low-count genes kept |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Recommended weights | 0.0125 | 0.003 | 0.03 | 0.000 | 0.068 | 43 | 0 |
| No penalties, blanks not up-weighted | 0.0000 | 0.075 | 0.48 | 0.058 | 0.087 | 42 | 0 |

``` r

cat("Truly good low-count genes in this run:", sum(g1$x_blank <= 5 & g1$PPV_true >= 0.8), "  truly bad:", sum(g1$x_blank <= 5 & g1$PPV_true < 0.5))
```

``` scroll-output
## Truly good low-count genes in this run: 45   truly bad: 379
```

Without penalties the fit reaches a lower msle, which is no virtue:
there are enough free correlations to reproduce the blank counts
whatever the truth. In this run the cost was modest. The unpenalized
fit’s estimates for the low-count genes were somewhat less accurate, and
it kept about the same genes. Data simulated from the model are the
kindest case for an unpenalized fit, since there is nothing in them for
the free correlations to soak up except noise. With real data the
difference was larger: in the five runs of the paper, dropping the
penalties raised the estimates by 0.03 to 0.05 on average and sent
correlations to the limits of their range.

The last column but three is the one to notice. The fitted correlations
of the unpenalized fit have spread well beyond those of the penalized
one, and the feasibility check registers it, without any knowledge of
the truth.

## Fitted or scaled true counts?

Every fit so far used fitted true counts, the default. Running
sim.benchmark again with fitted_true_counts = FALSE fits the very same
simulated runs with scaled true counts. (The simulations are seeded, so
the simulated counts are identical.)

``` r

bench_scaled <- lapply(truths, function(tr) sim.benchmark(
  STdata             = tr$STdata,
  codebook           = codebook,
  bit_org            = bit_org,
  n_sims             = 1,
  maxHam             = 1,
  weights            = fit_weights,
  fitted_true_counts = FALSE,
  verbose            = FALSE
))
cat("Same simulated counts as before:", all(sapply(seq_len(n_draws), function(k) identical(bench[[k]]$occ_sim, bench_scaled[[k]]$occ_sim))))
```

``` scroll-output
## Same simulated counts as before: TRUE
```

``` r

genes_scaled <- do.call(rbind, lapply(seq_len(n_draws), function(k) gather(bench_scaled[[k]], truths[[k]], k)))
genes_scaled <- genes_scaled[genes_scaled$count > 0, ]
genes$PPV_scaled <- genes_scaled$PPV_est[match(paste(genes$draw, genes$gene), paste(genes_scaled$draw, genes_scaled$gene))]
band <- genes[genes$x_blank <= 5, ]
tc_summary <- function(est, label) {
  good <- band$truth == "Truly good (true PPV at least 0.8)"; bad <- band$truth == "Truly bad (true PPV below 0.5)"; absent <- band$group == "absent"
  data.frame(
    true_counts = label,
    rmse        = sqrt(mean((est - band$PPV_true)^2)),
    bias        = mean(est - band$PPV_true),
    good_kept   = sum(est[good] >= 0.8), bad_kept = sum(est[bad] >= 0.8),
    absent_mean = mean(est[absent]), absent_below_half = mean(est[absent] < 0.5), absent_zero = sum(est[absent] == 0)
  )
}
tc_table <- rbind(tc_summary(band$PPV_est, "Fitted (default)"), tc_summary(band$PPV_scaled, "Scaled"))
# A table with many measures and few rows reads better turned on its side, with one row per measure
tc_side <- data.frame(
  measure = c("RMSE of estimated PPV (lower is better)", "Mean error, estimated minus true", "Truly good genes kept", "Truly bad genes kept",
              "Absent genes: mean estimated PPV", "Absent genes: share with an estimate below 0.5", "Absent genes: estimates of exactly zero"),
  fitted  = unlist(tc_table[1, -1]), scaled = unlist(tc_table[2, -1])
)
whole          <- c(3, 4, 7)                                   # the rows which are counts of genes
tc_side$fitted <- ifelse(seq_len(nrow(tc_side)) %in% whole, format(round(tc_side$fitted)), sprintf("%.2f", tc_side$fitted))
tc_side$scaled <- ifelse(seq_len(nrow(tc_side)) %in% whole, format(round(tc_side$scaled)), sprintf("%.2f", tc_side$scaled))
knitr::kable(tc_side, row.names = FALSE, align = "lrr", col.names = c("Low-count genes, five runs pooled", "Fitted true counts (default)", "Scaled true counts"))
```

| Low-count genes, five runs pooled | Fitted true counts (default) | Scaled true counts |
|:---|---:|---:|
| RMSE of estimated PPV (lower is better) | 0.07 | 0.16 |
| Mean error, estimated minus true | 0.01 | 0.12 |
| Truly good genes kept | 206 | 212 |
| Truly bad genes kept | 0 | 0 |
| Absent genes: mean estimated PPV | 0.04 | 0.21 |
| Absent genes: share with an estimate below 0.5 | 1.00 | 1.00 |
| Absent genes: estimates of exactly zero | 278 | 6 |

``` r

fr_scaled <- sapply(bench_scaled, function(bm) bm$fr__est[1, ])
cat(
  "Mean 1>0 flip rate:  stipulated", round(mean(fr_stip[is10]), 3), " fitted true counts", round(mean(fr_est[is10, ]), 3), " scaled true counts", round(mean(fr_scaled[is10, ]), 3),
  "\nMean 0>1 flip rate:  stipulated", round(mean(fr_stip[is01]), 3), " fitted true counts", round(mean(fr_est[is01, ]), 3), " scaled true counts", round(mean(fr_scaled[is01, ]), 3)
)
```

``` scroll-output
## Mean 1>0 flip rate:  stipulated 0.1  fitted true counts 0.097  scaled true counts 0.079 
## Mean 0>1 flip rate:  stipulated 0.05  fitted true counts 0.044  scaled true counts 0.055
```

The two kept nearly the same low-count genes at a cutoff of 0.8. Where
they differ is in the values. For the low-count genes, the estimates
made with scaled true counts are higher (a mean error of +0.12, against
+0.01 with fitted true counts), and the absent genes show why: they
average 0.21 with scaled true counts and 0.04 with fitted. A scaled true
count is the observed count, less expected background, times a constant.
For a gene with no transcripts at all, whatever is left after
subtracting background is treated as evidence of expression.

The mean flip rates are worth a look as well. With scaled true counts
the overall level of the rates is fixed before fitting, by the scaling
factor, which comes from a single random draw from the prior. Where that
draw lands is where the fitted rates end up, whatever the truth.

## When the model is wrong

Everything above simulated data in just the way the model assumes: bit
flips for transcripts, bit flips from all 0s for background. The paper’s
simulations include two in which that’s not so, and since they can’t be
reproduced with sim.benchmark, here is what they found, using the same
test on low-count genes matched for count.

| Simulation | How it departs from the model | Balanced accuracy, PPV cutoff | Low-count genes kept: truly good, truly bad |
|----|----|----|----|
| As the model assumes (as in this tutorial) | not at all | 0.92 to 0.97 | 266 of 308 and 0 of 3{,}071; 317 of 339 and 0 of 4{,}882 |
| Background from a description of real background | background depends on neighboring barcodes, is only partly tied to the flip rates, and is an exact read 44% of the time | 0.76 | 195 of 314 and 5 of 3{,}014 |
| A simulated decoder and filter | continuous intensities, a normalizing decoder, and a filter; nothing the model fits exists | 0.59 | 504 of 757 and 370 of 2{,}820 |

(These are for fits to corrected counts alone, the fit used in these
tutorials. The count cutoffs scored 0.50 to 0.53 in every case. In the
first row the two entries are for two amounts of background.)

Three further findings bear on how to use the package:

- **Fitting read counts as well made things worse**, not better, in the
  second and third simulations: asked to explain why so much background
  is read exactly, the model distorted its other parameters, and kept
  almost no low-count genes at all. Hence the advice to fit corrected
  counts alone.
- **In the second simulation the method did as well as could be done.**
  A rule which knew that simulation’s true parameters scored the same
  0.76. In the third it fell far short of what was possible (0.98).
- **The third simulation can be told apart without knowing the truth.**
  Its fits pushed correlations to the limits of their range, and
  feasibility.check returned a gap about ten times that of the others.

Which of these real data resemble is the question the [next
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_markers.md)
takes up, without settling it.

## Summary

When data are simulated as the model assumes, with a truth set
independently of the counts and with some genes absent:

- **The pattern of 0\rightarrow 1 flip rates across bits is recovered**,
  and that of the 1\rightarrow 0 rates less well. The overall level of
  the rates is held by the prior.
- **Bit-flip correlations are not recovered.** They stay where the prior
  puts them.
- **The amount of background is recovered better than the number of
  empty spots**, which trades against the flip rates.
- **Estimated PPV separates low-count genes which count cannot.** On
  genes matched for count, a cutoff of 0.8 on the estimate does far
  better than chance, where count cutoffs do no better than chance, and
  it errs by discarding good genes, not by keeping bad ones.
- **Absent genes get low estimates**, and many get exactly zero.
- **The confidence intervals contain the truth, and for low-count genes
  are too wide to be of use.**
- **Fitted true counts give more accurate values than scaled ones for
  low-count genes**, absent ones above all, though at a cutoff of 0.8
  the two kept nearly the same genes here. **Dropping the penalties cost
  little in this simulation** and more with real data; the feasibility
  check flags the difference.

When the model is wrong, all of this weakens, in proportion to how wrong
it is. The benchmark in this tutorial is the easy case. It’s worth
running on your own codebook, as a check that the method can work at all
there, and it should not be mistaken for evidence that it does work on
your data.
