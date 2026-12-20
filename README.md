
<!-- README.md is generated from README.Rmd. Please edit that file -->

# flipFISH: An R package for barcode-decoding quality control in FISH-based spatial transcriptomics

Michael Barkasi, principal developer and final author

Claude, initial prose drafting, software cleanup and testing

December 12, 2026 (v1.3)

## Introduction

flipFISH is an R package for estimating how many of the spots decoded in a FISH-based spatial transcriptomics run, such as a MERFISH run, were decoded as the right gene.

<div class="figure">

<img src="man/figures/stack_0_1475_L1_truecolor.png" alt="True-color MERFISH image" width="90%">
<p class="caption">

True-color image of fluorescing probes bound to mRNA molecules in cortical cells, the raw data of spatial transcriptomics.
</p>

</div>

In MERFISH (multiplexed error-robust fluorescence *in situ* hybridization), the gene of an mRNA molecule is identified by imaging the molecule over many rounds of hybridization and reading off whether it fluoresced in each one. The result is a *barcode*, a series of 1s and 0s, and each gene in the panel is assigned its own barcode in a *codebook*. Reading a bit correctly is nontrivial: background luminescence, scattered light, variation in probe luminance, and hybridization failures all contribute to *bit flips*, a 1 read as a 0 or a 0 read as a 1. MERFISH codebooks are built so that any two barcodes differ on several bits (typically at least four), which allows a spot read one bit off a barcode to be corrected to that barcode. But correction is probabilistic. With enough flips, a molecule of one gene is read as, or corrected to, the barcode of another.

<div class="figure">

<img src="man/figures/fig_decoding.png" alt="Schematic of barcode decoding, bit flips, and error correction" width="90%">
<p class="caption">

Bit flips (outlined in red) and error correction, for a toy eight-bit codebook. Spots 1 to 4 hold molecules of gene A; the fifth spot is empty, so its bits are all truly 0. A spot counts toward a barcode's *read count* if it's read as that barcode exactly, toward its *corrected count* if it's read as that barcode or corrected to it, and toward its *hit count* if, in addition, it really is a molecule of that barcode's gene. A molecule decoded as the wrong barcode is a *transcript misread*, and an empty spot decoded as a barcode is a *background spot*.
</p>

</div>

The usual measures of MERFISH decoding describe what happens to a gene's molecules: the *calling rate* is the fraction of them decoded as the right gene, and the *misidentification rate* the fraction decoded as some other gene [(Chen et al. 2015)](https://doi.org/10.1126/science.aaa6090). Over a whole run these can look good. At the error rates of the early experiments, a barcode of $28$ bits with four $1$s is expected to be decoded correctly about $60\%$ of the time and as the wrong gene at most $8\%$ of the time, and run-wide misidentification rates of about $4\%$ have since been reported [(Xia et al. 2019)](https://doi.org/10.1073/pnas.1912459116). But whether a gene's count can be trusted depends on what lands on its barcode, not on where its own molecules go. Misreads of other genes, and background (spots decoded where there is no transcript), fall on a barcode whatever the abundance of its gene, so a rare gene can have a count made up mostly of false spots [(D'Alessio et al. 2021)](https://doi.org/10.48550/arXiv.2101.11123). These errors are not spread evenly over the gene panel. The rate at which a bit flips depends on the bit, and whether a bit flips is not independent of whether other bits flip, so some barcodes attract far more misreads than others. The standard defense is to include *blank* barcodes in the codebook, i.e., barcodes assigned to no gene, and trust the count for a gene only if it exceeds some cutoff set by the blank counts. This is indirect. When deciding whether to trust the count for a barcode $b$, what one wants to know is the barcode's *precision*, or *positive predictive value* (PPV): the proportion of spots decoded as $b$ which really are $b$,

$$\mathrm{PPV}(b) = \frac{k_h(b)}{k_c(b)}$$

for $k_c(b)$ the corrected count of $b$ and $k_h(b)$ its hit count.

flipFISH estimates PPV directly, for every barcode, from nothing more than the codebook and three summary statistics per barcode: its total count, its mean count per cell, and the variance of its count across cells. It does so by estimating the bit-flip rates and bit-flip correlations which best explain the observed counts, the blank counts especially, and then working out what those flip rates imply about where the spots decoded as each barcode came from. A decoded spot need not come from a molecule at all: background fluorescence is sometimes decoded as a barcode. flipFISH models such *background* with the same parameters, as bit flips at spots which hold no molecule, and reports for each barcode what share of its count is expected to be background and what share misreads of other genes. Two mathematically independent methods are provided:

1.  <span class="function">misread.qc</span> uses an analytical conditional probability model, which computes the expected read, corrected, and hit count of every barcode as an explicit function of the flip rates and correlations, fit by L-BFGS, a gradient-based quasi-Newton optimizer. This is the faster method and the one recommended for routine use. By default it solves for the true abundance of each gene as part of the fit (*fitted* true counts), so that a gene whose count can be explained by misreads and background alone is given a true abundance, and a PPV, of zero. It can instead take true abundances to be proportional to observed counts (*scaled* true counts, <span class="code_variable">fitted_true_counts = FALSE</span>), the option with which the package began.
2.  <span class="function">misread.qc.DG</span> uses a stochastic simulation of spot decoding, in which the luminance of each bit of each spot is drawn from a correlated Gaussian distribution and thresholded ("dichotomized") into a 1 or a 0, explored by a simulated-annealing random walk.

A third function, <span class="function">sim.benchmark</span>, checks how well the first method recovers known flip rates and PPV values, for a given data set and codebook, by simulating data from stipulated values and fitting it.

## Quick start

The package ships with a 28-bit MERFISH codebook (721 genes and 98 blanks) and summary statistics from five MERFISH runs on mouse brain slices. The following code estimates PPV for every gene barcode in the first run:

``` r
# Load flipFISH
library(flipFISH)

# Load demo codebook: one row per barcode, one column per bit
codebook <- read.csv(
  system.file("extdata", "codebook_obs.csv", package = "flipFISH"),
  row.names = 1
)
rownames(codebook) <- gsub("-", ".", rownames(codebook))

# Load demo summary statistics: one row per barcode, with columns:
#   "rates" (mean count per cell), "variance" (across cells), and "counts" (total)
summary_stats <- read.csv(
  system.file("extdata", "summary_stats_all_mice.csv", package = "flipFISH"),
  row.names = 1
)
STdata <- summary_stats[summary_stats$mouse == 1, ]
rownames(STdata) <- STdata$gene
STdata <- STdata[, c("rates", "variance", "counts")]

# Load the imaging round and color channel of each bit (optional, but recommended if known)
bit_org <- read.csv(system.file("extdata", "bit_organization.csv", package = "flipFISH"))
bit_org <- bit_org[order(bit_org$bitNumber), ]

# Estimate flip rates, background, and PPV
qc <- misread.qc(
  STdata, codebook,
  bit_org = bit_org,
  maxHam  = 1, # these runs were decoded with single-bit error correction
  weights = list(blank = 10, prior = 0.5, dispersion = 0.5)
)

# View estimated counts, confidence ratio, and PPV for each barcode
View(qc$erctc_plus)

# View the expected background count of each barcode, and its background and misread shares
View(qc$background)

# Plot results
plot_counts(qc) # how well does the fitted model reproduce the observed counts?
plot_fr(qc)     # estimated flip rates, by bit
plot_PPV(qc)    # estimated PPV, by gene barcode
```

The only requirements on the input are that the row names of the summary statistics match row names of the codebook, and that blank barcodes have "Blank" in their name.

<div class="figure">

<img src="man/figures/fig_PPV_vs_count.png" alt="Estimated PPV against observed count for each gene barcode" width="90%">
<p class="caption">

Estimated PPV against observed count for each of the 721 gene barcodes in the demo run. A common form of quality control keeps only the genes whose count exceeds that of the most numerous blank (vertical dashed line). Precision rises with count, but the count cutoff is not tied to any particular level of precision (horizontal dashed line, 0.8), and genes with similar counts can differ considerably in how precisely they are decoded.
</p>

</div>

How far these estimates can be trusted has been tested in simulations with known truth, with pass marks fixed in advance. In brief: a cutoff on estimated PPV separated low-count genes of high and low precision, which no cutoff on count can do, when data were simulated as the model assumes, and still did so when background was simulated in a way the model doesn't describe (for fits to corrected counts alone, under a pass mark amended after the result); it did poorly when a whole decoder and filter unlike the model's were simulated. Which of these a given run resembles is not settled, so estimates for genes with counts near the level of the blanks should be treated as provisional. The accompanying paper and the tutorials give the details.

The tutorials provide more detailed walkthroughs of the package and its options:

1.  [*Basic demo:*](https://oviedolab.org/flipFISH/articles/tutorial_basic.html) Introduction to the problem of barcode misreads, and a walkthrough of estimating PPV from a real MERFISH run with <span class="function">misread.qc</span>, including how to prepare the input and how to make and interpret the package's plots.
2.  [*Simulation versus conditional probabilities:*](https://oviedolab.org/flipFISH/articles/tutorial_methods.html) The mathematics behind the two methods, with code showing each piece at work, numerical checks of where the two agree and where they come apart, and benchmarks of their run time and memory use.
3.  [*Benchmarking against ground truth:*](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.html) Using <span class="function">sim.benchmark</span>, with a truth set independently of the observed counts, to test whether estimated PPV separates low-count genes which count cannot, how well flip rates, correlations, and background are recovered, and what happens when the model is wrong.
4.  [*Checking PPV against biology:*](https://oviedolab.org/flipFISH/articles/tutorial_markers.html) A check of the estimates against real data, using genes which should be absent from the tissue and genes confined to certain layers of the cortex, read by a rule fixed in advance.

For installation instructions, see [here](https://oviedolab.org/flipFISH/articles/install.html).

Copyright (C) 2026, Michael Barkasi
<barkasi@wustl.edu>
