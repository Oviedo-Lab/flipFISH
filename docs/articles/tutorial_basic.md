# Basic demo

## Introduction

MERFISH (multiplexed error-robust fluorescence *in situ* hybridization)
is a popular technique for identifying the genomic species of mRNA
molecules while they are still spatially embedded within their native
biological context. Thus, as the below image shows, a slice of tissue
containing many cells and preserving their spatial layout can be imaged
while successive rounds of hybridizing probes fluoresce.

![True-color MERFISH image](stack_0_1475_L1_truecolor.png)

True-color image of fluorescing probes bound to mRNA molecules in
cortical cells, the raw data of spatial transcriptomics.

After capturing the images and reidentifying the same spot over the many
rounds of hybridization, a “barcode” can be read off each spot. These
barcodes are a series of 1s and 0s, 1 if the spot fluoresced in a given
round, 0 if not. Which probes are used and their order are, of course,
not haphazard. Probes are selected so that mRNA molecules from genes of
interest will exhibit a known barcode. These barcodes are stored in a
*codebook*, i.e., a matrix with columns as bits, rows as gene
identities, and entries the bit values 1 or 0 according to whether an
mRNA molecule of the gene represented by the row is expected to
fluoresce in the hybridization round represented by the column.

As the above image might suggest, reading bits correctly is nontrivial:
background luminescence, scattered light, variation in probe luminance,
and hybridization failures all contribute to *bit flips*. A 1\rightarrow
0 bit flip happens when an mRNA molecule of species g is expected
(according to the code in the codebook and the underlying biology) to be
read as a 1, but is in fact read as a 0. Conversely, a 0\rightarrow 1
bit flip happens when the molecule is expected to be read as a 0, but is
read as a 1.

Typically, MERFISH codebooks are constructed so that the Hamming
distance between any two gene barcodes is at least four. That is, any
two gene barcodes differ on at least four bits. This allows for
probabilistic read correction: If a spot is, e.g., read as a barcode
that’s one off (i.e., one bit flip away from) the barcode for gene g and
more than one off the barcodes for all other genes g', then it’s likely
that the spot is an mRNA molecule of species g.

Of course, “likely” does not mean “guaranteed”. It’s been known since
the introduction of MERFISH that long barcodes, i.e., those more than
twenty bits, can be expected to have around half of spots decoded as the
wrong mRNA species [(Moffitt and Zhuang
2016)](https://doi.org/10.1016/bs.mie.2016.03.020). These errors are not
spread randomly. Some genes will have much higher error rates than
others. The reason is that bit flips themselves are not random or
uniform. The rate at which a bit flips from 1 to 0 or 0 to 1 depends on
the bit, and whether a bit flips is not independent of whether other
bits flip. There are bit-flip correlations.

![Schematic of barcode decoding, bit flips, and error
correction](fig_decoding.png)

Bit flips (outlined in red) and error correction, for a toy eight-bit
codebook. All four spots are molecules of gene A. Spot 1 is read
correctly. Spot 2 has one bit flip and is corrected back to gene A.
Spots 3 and 4 each have three bit flips, enough to land one bit off a
different barcode, to which they are (wrongly) corrected.

The figure above shows the three ways a spot can end up counted. For a
barcode b:

- The *read count* k_r(b) is the number of spots read as exactly b,
  before any error correction.
- The *corrected count* k_c(b) is the number of spots labelled b after
  error correction, i.e., those read as exactly b plus those read as
  something else and corrected to b. This is the count often reported by
  MERFISH preprocessing software.
- The *hit count* k_h(b) is the number of spots labelled b after error
  correction which are, in fact, of the gene species encoded by b.

The flipFISH package provides a tool for estimating bit-flip rates and
bit-flip correlations, and, in turn, the error rate. More specifically,
it allows for estimating *positive predictive value* (PPV), also known
as *precision*: \begin{equation\*} \mathrm{PPV}(b) = \frac{ k_h(b) } {
k_c(b) } \end{equation\*} That is, PPV tells us, for each barcode b, the
proportion of spots decoded as b which are in fact b. A second quantity,
the *confidence ratio* (CR), was proposed as a quality-control metric by
the developers of MERFISH: \begin{equation\*} \mathrm{CR}(b) = \frac{
k_r(b) } { k_c(b) } \end{equation\*} That is, CR tells us the proportion
of spots decoded as b which needed no correction. Unlike PPV, CR can be
computed directly from the output of a MERFISH run (if the preprocessing
software reports uncorrected counts), but it is PPV that says whether a
barcode’s count can be trusted. The rest of this tutorial gives a basic
overview of using flipFISH to calculate PPV.

## What flipFISH needs

flipFISH needs two things from a MERFISH run: (1) the codebook, and (2)
summary statistics (three total) for each barcode in it. It does not
need the images, the spot table, or the cell-by-gene count matrix. It
does need the run to have included *blank* barcodes, i.e., barcodes in
the codebook which were assigned to no gene. As no molecule can truly
have a blank barcode, every spot decoded as a blank is a misread, and
it’s the pattern of counts across the blanks that carries most of the
information about bit-flip rates.

### The codebook

The package ships with the codebook from a MERFISH panel run on the
Vizgen MERSCOPE platform. It’s stored as a csv file, with barcode (gene
or blank) names in the first column and one further column per bit:

``` r

file_path <- system.file(
  "extdata",
  "codebook_obs.csv",
  package = "flipFISH"
)
codebook <- read.csv(file_path, row.names = 1)
print(dim(codebook))
```

``` scroll-output
## [1] 819  28
```

``` r

print(codebook[c(1:3, 817:819), 1:12])
```

``` scroll-output
##          V0001T8B1 V0002T8B1 V0003T8B1 V0004T8B1 V0005T8B1 V0006T8B1 V0007T8B1 V0008T8B1 V0009T8B1 V0010T8B1 V0011T8B1 V0012T8B1
## Igf2             1         0         0         1         0         0         1         1         0         0         0         0
## Ncs1             0         0         0         0         0         0         0         0         0         0         0         1
## Nalcn            0         0         0         0         0         0         0         1         0         0         0         0
## Blank-96         0         0         0         0         0         0         1         0         0         0         0         0
## Blank-97         0         0         0         0         0         0         0         0         0         0         1         0
## Blank-98         0         0         0         0         0         1         1         0         0         0         1         0
```

The codebook has 28 bits and 819 barcodes. Blank barcodes must have
“Blank” in their names, which is how flipFISH tells them apart from
genes:

``` r

blank_mask <- grepl("Blank", rownames(codebook))
cat("Gene barcodes: ", sum(!blank_mask), "\nBlank barcodes:", sum(blank_mask))
```

``` scroll-output
## Gene barcodes:  721 
## Blank barcodes: 98
```

Two properties of a codebook matter for what follows. The *Hamming
weight* of a barcode is its number of 1s, and the *Hamming distance*
between two barcodes is the number of bits on which they differ.

``` r

cb <- as.matrix(codebook)
# Hamming weight of each barcode
print(table(rowSums(cb)))
```

``` scroll-output
## 
##   4 
## 819
```

``` r

# Hamming distance between each pair of barcodes: number of 1s in one or the other, but not both
shared_ones <- cb %*% t(cb)
hamming     <- outer(rowSums(cb), rowSums(cb), "+") - 2 * shared_ones
print(table(hamming[upper.tri(hamming)]))
```

``` scroll-output
## 
##      4      6      8 
##  29484 131040 174447
```

Every barcode in this codebook has exactly four 1s, and every pair of
barcodes differs on at least four bits. A consequence worth pausing on
is that a barcode has twenty-four bits which can flip from 0 to 1, but
only four which can flip from 1 to 0.

### Summary statistics

For each barcode, flipFISH needs a row of summary statistics with three
named columns:

- counts: the total (corrected) count of the barcode, summed over all
  cells.
- rates: the mean count of the barcode per cell.
- variance: the variance of the barcode’s count across cells.

These are easily computed from a cell-by-barcode count matrix, so long
as the blanks have not been dropped from it. For example, the following
function will take such a matrix (or data frame) and return summary
statistics in the format flipFISH expects. Here we try it on a small
random matrix of counts for three genes and two blanks in a hundred
cells:

``` r

# Extract summary statistics (mean, variance, summed counts) from data
summary_stats_from_data <- function(
    obs_data # matrix or data frame, columns as barcodes (genes or blanks), rows as cells, elements as spot counts
  ) {
    data <- data.frame(
      rates    = colMeans(obs_data),
      variance = apply(obs_data, 2, var),
      counts   = colSums(obs_data)
    )
    rownames(data) <- colnames(obs_data)
    return(data)
  }

# Try it on random counts
set.seed(123)
toy_counts <- cbind(
  GeneA   = rpois(100, 5),
  GeneB   = rpois(100, 1),
  GeneC   = rpois(100, 0.2),
  Blank.1 = rpois(100, 0.05),
  Blank.2 = rpois(100, 0.02)
)
print(summary_stats_from_data(toy_counts))
```

``` scroll-output
##         rates   variance counts
## GeneA    5.01 4.57565657    501
## GeneB    1.00 0.90909091    100
## GeneC    0.17 0.14252525     17
## Blank.1  0.10 0.11111111     10
## Blank.2  0.03 0.02939394      3
```

The package ships with summary statistics computed this way from five
MERFISH runs, one per mouse, each on a horizontal brain slice from a
mouse eighteen days old or younger. The statistics are computed over all
the cells in each slice, which gives the fit as many spots as possible
to work with. The more spots there are, the less the counts (the blank
counts especially) are blurred by sampling noise.

``` r

file_path <- system.file(
  "extdata",
  "summary_stats_all_mice.csv",
  package = "flipFISH"
)
summary_stats_data <- read.csv(file_path, row.names = 1)
print(head(summary_stats_data))
```

``` scroll-output
##              gene mouse     rates   variance counts
## Nxph1       Nxph1     1 0.2423009 0.57341663  66019
## Syt10       Syt10     1 0.4382182 1.95952796 119400
## Ubl7         Ubl7     1 0.7025842 0.88027354 191431
## Fndc7       Fndc7     1 0.0496684 0.05306658  13533
## Blank.81 Blank.81     1 0.0272143 0.02841898   7415
## Ccdc162   Ccdc162     1 0.0995827 0.19105878  27133
```

We’ll work with the first mouse. flipFISH expects the barcode names to
be the row names of the summary statistics, so we set them from the gene
column and keep only the three columns needed:

``` r

STdata           <- summary_stats_data[summary_stats_data$mouse == 1, ]
rownames(STdata) <- STdata$gene
STdata           <- STdata[, c("rates", "variance", "counts")]
cat("Cells (approx.):", round(median(STdata$counts / STdata$rates)), "\nTotal spots:    ", sum(STdata$counts))
```

``` scroll-output
## Cells (approx.): 272467 
## Total spots:     224550557
```

Every row name in the summary statistics must appear among the row names
of the codebook. (The order of the rows does not matter; flipFISH aligns
the two itself.) Here there is a snag of a kind that’s common in
practice. When barcode names were used as the column names of an R data
frame, R replaced the hyphens in them with periods, so that, e.g., the
codebook’s “Blank-1” became “Blank.1” in the summary statistics. We make
the same replacement in the codebook:

``` r

cat("Names matching before:", sum(rownames(STdata) %in% rownames(codebook)), "of", nrow(STdata))
```

``` scroll-output
## Names matching before: 720 of 819
```

``` r

rownames(codebook) <- gsub("-", ".", rownames(codebook))
cat("Names matching after: ", sum(rownames(STdata) %in% rownames(codebook)), "of", nrow(STdata))
```

``` scroll-output
## Names matching after:  819 of 819
```

Before fitting anything, it’s worth looking at the problem. Here are the
observed counts of all 819 barcodes, sorted from largest to smallest,
with blanks in red. As the blanks are hard to pick out along the curve,
each is also marked with a tick at the bottom of the plot, and a dashed
line marks the most numerous of them:

``` r

library(ggplot2)
raw_df <- data.frame(
  count = STdata$counts,
  type  = ifelse(grepl("Blank", rownames(STdata)), "Blank", "Gene")
)
raw_df      <- raw_df[order(raw_df$count, decreasing = TRUE), ]
raw_df$rank <- seq_len(nrow(raw_df))
genes_df    <- raw_df[raw_df$type == "Gene", ]
blanks_df   <- raw_df[raw_df$type == "Blank", ]
ggplot(raw_df, aes(x = rank, y = count, color = type)) +
  geom_point(data = genes_df, size = 0.8, alpha = 0.5) +
  geom_point(data = blanks_df, size = 1.6) +                          # blanks drawn last, on top of the genes
  geom_rug(data = blanks_df, sides = "b", show.legend = FALSE) +      # a tick for each blank
  geom_vline(xintercept = min(blanks_df$rank), linetype = "dashed") + # the most numerous blank
  annotate(
    "text", label = "Most numerous blank",
    x = min(blanks_df$rank) + 8, y = max(raw_df$count), hjust = 0, vjust = 1, size = 3.5
  ) +
  scale_y_log10() +
  scale_color_manual(values = c("Gene" = "skyblue3", "Blank" = "red3")) +
  labs(
    title = "Observed counts, mouse 1",
    x     = "Barcodes sorted by count",
    y     = "Spot count",
    color = "Barcode type"
  ) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
```

![](tutorial_basic_files/figure-html/plot_raw_counts-1.png)

Not one of these blank spots is real, and yet the most numerous blank
has a count of 66,270, which is higher than the count of 346 of the 721
genes. A common form of quality control is to trust a gene’s count only
if it exceeds that of the most numerous blank. Here that would mean
discarding 48% of the panel. The question flipFISH is built to answer is
whether that’s necessary: a gene with a low count might still be decoded
with high precision, and a gene with a high count might not be.

## Estimating PPV

### How many flips can the decoder correct?

flipFISH needs to know one thing about how the run was decoded: the
largest number of bit flips the decoder would correct, which it calls
maxHam (for “maximum Hamming distance”). A spot is corrected to the
barcode nearest to what was read, provided that barcode is within maxHam
bit flips and no other barcode is just as near. A spot read as something
within maxHam flips of no barcode, or equally near to two or more
barcodes, is thrown out as undecodable.

The answer depends on the software used to decode the run, and on how it
was configured, so it’s worth checking for your own data. The runs used
here were decoded with [MERlin](https://github.com/emanuega/MERlin) at
its default settings, which amount to correcting single-bit errors only.
(MERlin measures the distance between a spot and a barcode in normalized
pixel intensities, not in bit flips, but for a codebook like this one
its default threshold works out to a single flip.) So the right setting
for this demo is:

``` r

max_correctable_Hamming_distance <- 1
```

If maxHam is left unspecified, flipFISH defaults to the largest value at
which no read can be within maxHam flips of two barcodes: \lfloor
(d\_{\mathrm{min}}-1)/2 \rfloor, for d\_{\mathrm{min}} the smallest
Hamming distance between any two barcodes in the codebook. For this
codebook d\_{\mathrm{min}}=4, so the default is one, which happens to
match the decoder which produced the counts used here. That need not be
so for your data: the default is a guess at what your decoder corrects.
Larger values are allowed, up to d\_{\mathrm{min}}-1 (here, three), but
they make for much slower fits, as the number of misreads which could be
corrected to each barcode grows quickly with maxHam. If you know what
your decoder corrects, set maxHam to match.

### Fitting the model

The main function of the package is misread.qc. It searches for the
bit-flip rates and bit-flip correlations under which the corrected
counts expected for each barcode best match the corrected counts
observed, where “best” means least mean squared log error (msle). There
are a lot of these parameters for the large codebook used in this demo:
a 1\rightarrow 0 and a 0\rightarrow 1 flip rate for each of the 28 bits,
plus two correlations (one for when the first bit of the pair is truly
1, one for when it’s truly 0) for each of the 378 pairs of bits, for
1{,}568 in all.

``` r

library(flipFISH)
qc <- misread.qc(
  STdata   = STdata,
  codebook = codebook,
  maxHam   = max_correctable_Hamming_distance,
  weights  = list(blank = 10, prior = 0.5, dispersion = 0.5)
)
```

``` scroll-output
## 
## Running misread QC with L-BFGS (NLopt)
## Max evaluations: 500
## n_forks not specified, defaulting to 12
## Number of forks to use: 12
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
##   eval 1, msle: 3.68294
##   eval 10, msle: 0.344907
##   eval 20, msle: 0.195793
##   eval 40, msle: 0.0863936
##   eval 50, msle: 0.0834338
##   eval 60, msle: 0.0813751
##   eval 70, msle: 0.0813155
##   eval 80, msle: 0.0813051
##   eval 90, msle: 0.0813048
##   L-BFGS finished (result code 3), final msle: 0.0813048
## 
## Building summary tables
```

The printed report shows what misread.qc did. It checked the codebook,
built a table of every possible read which the decoder would correct to
some barcode, and then ran the optimizer, reporting the msle every tenth
time the optimizer improved it. The run ends either when the optimizer
converges or when it hits its cap on the number of evaluations (maxeval,
by default 500).

A few arguments deserve comment:

- weights controls the objective function. Its element blank sets how
  much more the count of a blank barcode matters to the fit than the
  count of a gene barcode. As blanks are both the cleanest signal of
  misreads and heavily outnumbered by genes, weighting them up is
  advisable. The elements prior and dispersion turn on two penalty terms
  which keep the flip rates and (especially) the bit-flip correlations
  from wandering far from plausible values without good reason. More on
  these [below](#adding-what-you-know-about-the-experiment), and in the
  [benchmarking
  tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md),
  which explains why they’re needed and tests whether they help. All
  penalties are off by default.
- n_forks sets how many processes the computation is spread over. We
  left it unspecified, so it defaulted to half the cores on the machine.
  Forking is not available on Windows, where this is always 1.
- max_flips caps how many simultaneous bit flips the model bothers to
  consider when working out where the spots decoded as a barcode came
  from. The default of 6 is a good trade-off for a codebook like this
  one; smaller values run faster but ignore more misreads.
- verbose can be set to FALSE to silence the report.

### What comes back

A list with four elements is returned:

``` r

print(names(qc))
```

``` scroll-output
## [1] "STdata"     "fliprates"  "erctc_plus" "msle"
```

The element of most interest is erctc_plus, a data frame with one row
per barcode:

``` r

print(head(qc$erctc_plus))
```

``` scroll-output
##               erc      ecc      ehc        CR       PPV PPV_lower PPV_upper
## Mbp     2439015.3 12444894 12442368 0.1959852 0.9997970 0.9974244         1
## Sparcl1 1186624.5  6011747  6006648 0.1973843 0.9991518 0.9917132         1
## Ptprs    854255.8  4095978  4080775 0.2085597 0.9962883 0.9776291         1
## Dlgap3   574457.0  2817185  2813272 0.2039117 0.9986109 0.9874866         1
## Grin1    606465.0  2928979  2919280 0.2070568 0.9966887 0.9681245         1
## Cyfip2   572342.9  2769086  2758604 0.2066902 0.9962148 0.9731596         1
```

The first three columns are the *expected* read count (erc), corrected
count (ecc), and hit count (ehc) of each barcode implied by the fitted
flip rates and correlations. The next two are the confidence ratio (CR)
and positive predictive value (PPV) computed from them. The last two
give a 95% confidence interval for PPV. Note that the rows are not in
the order of the input. Genes come first and blanks second, each sorted
by decreasing count rate.

The other three elements are STdata, a data frame with the summary
statistics used in the fit (in the same row order as erctc_plus, with
the barcode names in a column called species, and the true count the fit
assumed for each barcode in a column called count_true, of which more
[below](#fitting-the-true-counts)); fliprates, a named vector with the
fitted parameters; and msle, the final value of the objective function.

## Plotting the results

flipFISH has three functions for plotting the results of misread.qc,
each of which returns a ggplot object.

### Did the model fit?

The first thing to check is whether the fitted model reproduces the
data. The function plot_counts plots the corrected count the model
expects for each barcode (light points) over the corrected count
actually observed (dark points), with genes to the left of the dashed
line and blanks to the right, each sorted by observed count:

``` r

plot_counts(qc) +
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
```

![](tutorial_basic_files/figure-html/plot_counts-1.png)

For the genes, expected and observed counts should track each other
closely, and they do. That part comes nearly for free, as the model
takes each gene’s true count to be its observed count, scaled up by a
single factor (the same for every gene) to allow for the spots lost in
decoding, as the [next
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.html#expected-counts)
explains. (These are what flipFISH calls *scaled* true counts, and they
are the default. The alternative, *fitted* true counts, is taken up
[below](#fitting-the-true-counts).) (Where a light point sits visibly
above its dark one, most often among the least numerous genes, the model
expects a good share of that barcode’s count to be misreads of other
genes on top of its own spots.) The blanks are the real test. The true
count of every blank is zero, so the only way for the model to put
counts on the blanks is through misreads of genes, and the only way for
it to put the *right* count on each individual blank is to have the flip
rates about right. Here the model captures both the overall level of the
blank counts and much of the variation between blanks (the correlation
between expected and observed log counts is 0.93 among the blanks alone,
and 0.987 over all barcodes). A fit in which the light and dark blank
points formed two separate bands would not be worth interpreting.

### Flip rates

The function plot_fr plots the estimated flip rates for each bit, with
0\rightarrow 1 flips in the top panel and 1\rightarrow 0 flips in the
bottom panel:

``` r

plot_fr(qc) +
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
```

![](tutorial_basic_files/figure-html/plot_fr-1.png)

The estimates vary a good deal from bit to bit, which is the reason
misreads are not spread evenly over the gene panel. They can be pulled
out of the results by name:

``` r

fr     <- qc$fliprates
rate10 <- fr[grepl("rate10", names(fr))]
rate01 <- fr[grepl("rate01", names(fr))]
cat(
  "Mean 1>0 flip rate:", round(mean(rate10), 3),
  "\nMean 0>1 flip rate:", round(mean(rate01), 3)
)
```

``` scroll-output
## Mean 1>0 flip rate: 0.058 
## Mean 0>1 flip rate: 0.126
```

It’s important to understand what these numbers are. They are the flip
rates which, *if bit flips of true transcripts were the only source of
misreads*, would produce blank counts like those observed. Blank counts
may well have other sources (e.g., autofluorescent debris or off-target
probe binding which happens to form a valid barcode), in which case the
fitted flip rates will overstate the true rate at which the bits of a
real transcript are misread. For the purpose of estimating PPV this
matters less than one might think, since what PPV depends on is how many
spots land on each barcode by mistake, however they got there. But the
flip rates should be read as effective values, not as a direct
measurement of the imaging chemistry.

### Precision

Finally, plot_PPV plots the estimated PPV of each gene barcode, sorted
from highest to lowest, with its 95% confidence interval. (Blanks are
left out, as their PPV is zero by definition.)

``` r

plot_PPV(qc) +
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
```

![](tutorial_basic_files/figure-html/plot_PPV-1.png)

The dashed red line marks a cutoff for acceptable precision, by default
0.8 and adjustable through the argument min_PPV. Barcodes are colored
blue if their entire confidence interval sits above the cutoff. In this
run, 378 of the 721 genes have an estimated PPV above 0.8, and 97 have a
confidence interval entirely above it.

A word on those intervals, which are wide. They are computed by the
delta method: the uncertainty in the fitted parameters is approximated
from the curvature of the objective function at the optimum and then
propagated through to PPV. With more parameters than barcodes, there are
many combinations of parameters about which the counts say nothing, or
next to nothing: the parameters can be changed together, in the right
proportions, with little or no change in the expected count of any
barcode. These combinations (or “directions” in parameter space) are
left out of the calculation. For the remaining directions, the ones
which the counts do constrain, flipFISH errs on the side of caution,
assuming more uncertainty in the fitted parameters than the textbook
formula would. (The [benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.html#are-the-confidence-intervals-trustworthy)
explains how.) In [simulations where the true PPV is
known](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md),
the intervals contain the truth essentially every time and are several
times wider than they would need to be to do so 95% of the time. So they
should be read as conservative: a barcode colored blue is one whose
precision the model is confident about even on pessimistic assumptions,
while a barcode colored black with a high estimate is not thereby a bad
one. The point estimates are the better guide to the typical case, and
the width of an interval a guide to how fragile that barcode’s estimate
is compared with the others.

## Using PPV for quality control

The estimates can be extracted from erctc_plus for use in downstream
analysis. Here are the ten genes with the lowest estimated PPV,
alongside their observed counts:

``` r

results <- data.frame(
  count = qc$STdata$count_observed,
  round(qc$erctc_plus[, c("CR", "PPV", "PPV_lower", "PPV_upper")], 3),
  row.names = qc$STdata$species
)
gene_results <- results[!grepl("Blank", rownames(results)), ]
print(head(gene_results[order(gene_results$PPV), ], 10))
```

``` scroll-output
##         count    CR   PPV PPV_lower PPV_upper
## Sulf1    4996 0.079 0.334         0         1
## Kcnt2   12029 0.085 0.342         0         1
## Atp11c   5661 0.083 0.353         0         1
## Olah     7245 0.086 0.385         0         1
## Gtf3c2   9481 0.086 0.386         0         1
## Chrna9   6229 0.085 0.390         0         1
## Igfals  10115 0.090 0.393         0         1
## Nps      7625 0.091 0.394         0         1
## Kcnk4    5193 0.086 0.395         0         1
## Slc17a1 25533 0.095 0.399         0         1
```

How do these estimates compare with the usual quality control by count
cutoff? Recall that the most numerous blank had a higher count than 346
of the genes. Let’s cross-tabulate the two criteria, i.e., whether a
gene’s count exceeds that of the most numerous blank and whether its
estimated PPV exceeds 0.8:

``` r

max_blank_count <- max(results$count[grepl("Blank", rownames(results))])
print(table(
  "Count above max blank" = gene_results$count > max_blank_count,
  "PPV above 0.8"         = gene_results$PPV > 0.8
))
```

``` scroll-output
##                      PPV above 0.8
## Count above max blank FALSE TRUE
##                 FALSE   318   28
##                 TRUE     25  350
```

The two criteria disagree in both directions. Of the 346 genes which the
count cutoff would discard, 28 have an estimated PPV above 0.8. And of
the 375 genes which the count cutoff would keep, 25 have an estimated
PPV at or below 0.8. The reason is visible if PPV is plotted against
count:

``` r

ggplot(gene_results, aes(x = count, y = PPV)) +
  geom_point(size = 1, alpha = 0.6, color = "skyblue4") +
  geom_vline(xintercept = max_blank_count, linetype = "dashed") +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "red") +
  scale_x_log10() +
  labs(
    title = "Estimated PPV vs observed count, gene barcodes",
    x     = "Observed count (dashed line: most numerous blank)",
    y     = "Estimated PPV"
  ) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
```

![](tutorial_basic_files/figure-html/plot_ppv_vs_count-1.png)

Precision rises with count, as it must: the more true spots a barcode
has, the less a given number of misreads landing on it matters. To that
extent, a count cutoff is a sound idea. But two things are missing from
it. First, the count of the most numerous blank is not tied to any
particular level of precision, and where the line falls is an accident
of which blank happened to attract the most misreads. Here it happens to
fall near a PPV of 0.8; in another run it might not. Second, at any
given count there is a spread of PPV values, because how many misreads
land on a barcode depends on which bits it has set and which other
barcodes sit nearby in the codebook. A single count cutoff cannot
capture that; a per-barcode estimate of PPV can.

## Adding what you know about the experiment

The bits of a MERFISH barcode need not be imaged one at a time. In the
runs used here, each round of imaging read up to three bits, one in each
of three color channels. Bits which share an imaging round, or share a
color channel, are natural candidates for correlated flips, while bits
which share neither are not. If this organization is known, it can be
given to misread.qc through the argument bit_org, a data frame with one
row per bit and columns imagingRound and color. The package ships with
this table for the demo codebook:

``` r

file_path <- system.file(
  "extdata",
  "bit_organization.csv",
  package = "flipFISH"
)
bit_org <- read.csv(file_path)
bit_org <- bit_org[order(bit_org$bitNumber), ]
print(head(bit_org, 7))
```

``` scroll-output
##   bitNumber imagingRound color
## 1         1            0   560
## 2         2            0   650
## 3         3            0   750
## 4         4            1   560
## 5         5            1   650
## 6         6            1   750
## 7         7            2   560
```

When bit_org is supplied, the prior on bit-flip correlations becomes
tiered. Recall that setting weights\$prior above zero penalizes the fit
for moving a parameter away from its expected value, in proportion to
how many standard deviations away it moves. Without bit_org, the
correlation for every pair of bits has the same prior standard
deviation. With it, pairs sharing an imaging round get a wide prior
(free to move), pairs sharing only a color channel get a narrower one,
and all other pairs are held close to zero. The function which builds
the tiers, build_corr_priors, is called automatically by misread.qc, but
can also be called directly to see what it does:

``` r

priors <- build_corr_priors(bit_org = bit_org)
print(table("Prior sd, by bit pair" = priors$sdcorr_pairs))
```

``` scroll-output
## Prior sd, by bit pair
## 0.01  0.1  0.2 
##  234  117   27
```

Of the 378 pairs of bits, 27 share an imaging round, 117 share a color
channel only, and the remaining 234 share neither. The standard
deviations of the three tiers (0.2, 0.1, and 0.01 by default), along
with the expected values and standard deviations of the flip rates
themselves, can be changed through the argument fliprate_priors; see the
documentation of misread.qc for the full list. Let’s refit with the
tiered prior:

``` r

qc_tiered <- misread.qc(
  STdata   = STdata,
  codebook = codebook,
  bit_org  = bit_org,
  maxHam   = max_correctable_Hamming_distance,
  weights  = list(blank = 10, prior = 0.5, dispersion = 0.5),
  verbose  = FALSE
)
```

How much difference did it make to the estimates of PPV?

``` r

ppv_compare <- data.frame(
  uniform = qc$erctc_plus$PPV,
  tiered  = qc_tiered$erctc_plus[rownames(qc$erctc_plus), "PPV"]
)[!grepl("Blank", rownames(qc$erctc_plus)), ]
ggplot(ppv_compare, aes(x = uniform, y = tiered)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 1, alpha = 0.6, color = "skyblue4") +
  labs(
    title = "Estimated PPV under two priors on bit-flip correlations",
    x     = "PPV, uniform prior",
    y     = "PPV, tiered prior (from bit_org)"
  ) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
```

![](tutorial_basic_files/figure-html/compare_tiered-1.png)

``` r

cat("Correlation between the two sets of estimates:", round(cor(ppv_compare$uniform, ppv_compare$tiered), 3))
```

``` scroll-output
## Correlation between the two sets of estimates: 1
```

The two sets of estimates are nearly identical, with a mean absolute
difference of 0.003. This is typical, and reassuring: estimates of PPV
are driven mostly by the flip rates, whose pattern across bits the data
pin down well, and much less by the bit-flip correlations, which they do
not. The [benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md)
makes that claim precise, using simulations in which the true values are
known.

## Fitting the true counts

Everything above rests on an assumption which was mentioned only in
passing. To work out the count expected for each barcode, the model
needs to know how many spots of each gene were really there to be
decoded, i.e., each gene’s *true count*. That is not something a MERFISH
run reports. By default, misread.qc takes the true count of every gene
to be its observed count multiplied by a single factor, the same for
every gene, which allows for the spots lost in decoding. We call these
*scaled* true counts. They are returned with the results:

``` r

gene_rows <- !grepl("Blank", qc$STdata$species)
cat(
  "True count over observed count, genes: ", paste(round(range(qc$STdata$count_true[gene_rows] / qc$STdata$count_observed[gene_rows]), 2), collapse = " to "),
  "\nTrue count, blanks:                    ", paste(range(qc$STdata$count_true[!gene_rows]), collapse = " to ")
)
```

``` scroll-output
## True count over observed count, genes:  5.76 to 5.76 
## True count, blanks:                     0 to 0
```

Scaling is a fair guess for a gene with plenty of real expression. It’s
a poor one for a gene which is absent from the tissue, or nearly so.
Such a gene still has an observed count, made up of misreads of other
genes, just as a blank does. Scaled true counts take that count as
evidence of expression, and the gene comes out with a middling PPV where
the right answer is close to zero. (The [fourth
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_markers.md)
shows this happening to real genes, which is how the problem came to
light.)

The alternative is to treat the true counts as unknowns, and solve for
them along with the flip rates. When fitted_true_counts is set to TRUE,
then each time the optimizer tries a set of flip rates and correlations,
misread.qc finds the true count of each gene at which the count the
model expects for that gene equals the count observed. If the misreads
expected from other genes already account for the whole of a gene’s
observed count, its true count is set to zero. We call these *fitted*
true counts. (The [next
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.html#true-counts)
gives the details.) Nothing else about the call changes:

``` r

time_fitted <- system.time(
  qc_fitted <- misread.qc(
    STdata             = STdata,
    codebook           = codebook,
    maxHam             = max_correctable_Hamming_distance,
    weights            = list(blank = 10, prior = 0.5, dispersion = 0.5),
    fitted_true_counts = TRUE,
    verbose            = FALSE
  )
)
cat("Elapsed time (minutes):", round(time_fitted[["elapsed"]] / 60, 1))
```

``` scroll-output
## Elapsed time (minutes): 2
```

Fitted true counts cost time. Each evaluation of the objective takes
about one and a half times as long, and the optimizer tends to need more
of them, so expect a fit to take from one and a half to three times as
long as the same fit with scaled true counts.

### What changes

Start with the plot of expected against observed counts:

``` r

plot_counts(qc_fitted) +
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
```

![](tutorial_basic_files/figure-html/plot_counts_fitted-1.png)

For most genes the light points have vanished behind the dark ones, as
they must: the true counts were chosen to make the expected counts
match. The exceptions are at the far left end of the gene panel, where
some light points sit above their dark ones. Those are the genes given a
true count of zero, 57 of the 721 in this run. For each of them, the
model expects misreads from other genes to supply more spots than were
observed. Every one has an observed count below that of the most
numerous blank (the largest is 0.62 times that count), and their median
count is 1.01 times the median count of a blank. They are, in other
words, genes which look like blanks. The correlation between expected
and observed log counts among the blanks themselves is 0.93, much as
before.

The fitted true counts are no longer a fixed multiple of the observed
counts. Among the genes with a true count above zero, the ratio of true
to observed count has a median of 7, and runs from near zero, for genes
whose counts are almost all misreads, up to 12. These ratios should not
be leaned on. The counts say a good deal about how misreads are
distributed over the barcodes, and much less about the overall rate at
which spots are lost, so the true counts themselves are rough under
either option.

What we’re after is PPV. Here are the two sets of estimates, gene by
gene:

``` r

ppv_tc <- data.frame(
  scaled = qc$erctc_plus$PPV,
  fitted = qc_fitted$erctc_plus[rownames(qc$erctc_plus), "PPV"],
  count  = qc$STdata$count_observed
)[!grepl("Blank", rownames(qc$erctc_plus)), ]
ppv_tc$above_blanks <- ifelse(ppv_tc$count > max_blank_count, "Above most numerous blank", "At or below most numerous blank")
ggplot(ppv_tc, aes(x = scaled, y = fitted, color = above_blanks)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 1, alpha = 0.6) +
  scale_color_manual(values = c("Above most numerous blank" = "skyblue4", "At or below most numerous blank" = "orange3")) +
  labs(
    title = "Estimated PPV under the two ways of handling true counts",
    x     = "PPV, scaled true counts (default)",
    y     = "PPV, fitted true counts",
    color = "Observed count"
  ) +
  theme_minimal() +
  theme(
    legend.position  = "bottom",
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
```

![](tutorial_basic_files/figure-html/compare_true_counts-1.png)

``` r

cat(
  "Rank correlation between the two sets of estimates:", round(cor(ppv_tc$scaled, ppv_tc$fitted, method = "spearman"), 3),
  "\nMean change in PPV, fitted minus scaled:           ", round(mean(ppv_tc$fitted - ppv_tc$scaled), 3),
  "\nGenes with PPV above 0.8:  scaled", sum(ppv_tc$scaled > 0.8), " fitted", sum(ppv_tc$fitted > 0.8), " both", sum(ppv_tc$scaled > 0.8 & ppv_tc$fitted > 0.8)
)
```

``` scroll-output
## Rank correlation between the two sets of estimates: 0.99 
## Mean change in PPV, fitted minus scaled:            -0.113 
## Genes with PPV above 0.8:  scaled 378  fitted 365  both 357
```

The two options agree almost exactly on the order of the genes (a rank
correlation of 0.99). They differ on the level. With fitted true counts
the estimates are lower, by 0.11 on average, and the drop is largest
among the genes with the fewest spots. Among the genes with a count
above that of the most numerous blank, mean PPV goes from 0.92 to 0.91.
Among the rest, it goes from 0.61 to 0.39. At a cutoff of 0.8, 21 genes
which passed with scaled true counts no longer pass, and 8 which did not
now do.

### Which to use?

With real data there is no telling which set of estimates is closer to
the truth. With simulated data there is, and the [benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.html#scaled-or-fitted-true-counts)
runs the comparison. In short, in simulations fitted true counts gave
more accurate estimates of PPV, removed an upward bias which scaled true
counts have, and gave much lower PPV values (often exactly zero) to
genes which had no true spots at all, where scaled true counts gave them
about 0.5.

There are costs besides time, and they are why scaled true counts remain
the default:

- **The estimates are noisier.** In simulations, the estimate for a
  given barcode varied one and a half to two times as much from one
  simulated run to the next with fitted true counts as with scaled ones.
  The gain in accuracy survives that, but it is smaller for any one run
  than the removal of the bias alone would suggest.
- **Genes with very low counts can be erratic.** With fitted true
  counts, the PPV of a gene whose count is at or below the level of the
  blanks depends on exactly how many misreads the model expects for that
  one barcode. Usually the answer is “at least as many as were
  observed”, and the PPV is zero or close to it. Occasionally the model
  expects very few, and a gene with a handful of spots is handed a high
  PPV. (Scaled true counts are not immune to this either.) A high PPV
  should not be believed for a gene whose count does not clearly exceed
  the blank counts, whichever option is used. A PPV of exactly zero, for
  its part, means only that the observed count can be explained by
  misreads alone. It’s not proof that the gene is absent.
- **The blanks carry more of the load.** Gene counts are matched exactly
  by construction, so they no longer pull on the flip rates directly.
  The fit is steered by the blanks and by the genes with a true count of
  zero. That makes the estimates somewhat more sensitive to which blanks
  the codebook happens to include, and makes up-weighting the blanks
  (weights\$blank) more important.
- **It is the newer option.** Fitted true counts have been tested on the
  one codebook used in these tutorials.

A reasonable rule: if you want only to rank genes by how precisely they
are decoded, either option will do, and the default is quicker. If the
values themselves matter, e.g., because genes will be kept or dropped by
a cutoff on PPV, or if the panel includes genes which may not be
expressed in the tissue at all, fitted true counts are the better
choice, used together with a floor on count.

## Where to go next

This tutorial used misread.qc, which computes expected counts
analytically. The package has a second, independent method for
estimating the same quantities by stochastic simulation, misread.qc.DG.
The [next
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.md)
explains the mathematics of both and compares them. The [tutorial after
that](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md)
tests misread.qc against simulated data with known flip rates. The
[last](https://oviedolab.org/flipFISH/articles/tutorial_markers.md)
checks its estimates against what is known about where genes are
expressed in the brain.
