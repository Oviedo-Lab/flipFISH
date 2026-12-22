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

Of course, “likely” does not mean “guaranteed”. Two measures usually
describe MERFISH decoding: the *calling rate*, the fraction of a gene’s
molecules decoded as that gene, and the *misidentification rate*, the
fraction decoded as some other gene [(Chen et
al. 2015)](https://doi.org/10.1126/science.aaa6090). At the error rates
of the early experiments, a 28-bit code with four 1s in each barcode,
like the one in this demo, is expected to decode about 60\\ of molecules
correctly and at most 8\\ as the wrong gene, and run-wide
misidentification rates of about 4\\ have since been reported [(Xia et
al. 2019)](https://doi.org/10.1073/pnas.1912459116). That sounds
reassuring, but both are fractions of a gene’s molecules: they say where
its molecules go. Whether its count can be trusted depends on what lands
on its barcode: its own molecules, misreads of other genes, and
background (spots decoded where there is no transcript). Misreads and
background fall on a barcode whatever the abundance of its gene, so a
rare gene can lose few of its molecules and still have a count made up
mostly of false spots [(D’Alessio et
al. 2021)](https://doi.org/10.48550/arXiv.2101.11123). These errors are
not spread randomly. Some genes will have much higher error rates than
others. The reason is that bit flips themselves are not random or
uniform. The rate at which a bit flips from 1 to 0 or 0 to 1 depends on
the bit, and whether a bit flips is not independent of whether other
bits flip. There are bit-flip correlations.

![Schematic of barcode decoding, bit flips, and error
correction](fig_decoding.png)

Bit flips (outlined in red) and error correction, for a toy eight-bit
codebook. Spots 1 to 4 hold molecules of gene A; the fifth spot is
empty, so its bits are all truly 0. Spot 1 is read correctly. Spot 2 has
one bit flip and is corrected back to gene A. Spots 3 and 4 each have
three bit flips, enough to land one bit off a different barcode, to
which they are (wrongly) corrected. The empty spot has three bit flips,
which land it one bit off the barcode of gene B, making it a *background
spot*.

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
of spots decoded as b which needed no correction. With single-bit
correction (\mathrm{maxHam}=1, as in this tutorial) this is the
confidence ratio of [Moffitt and Zhuang
(2016)](https://doi.org/10.1016/bs.mie.2016.03.020), the count of exact
matches over the count of exact and single-bit-corrected matches; with a
larger \mathrm{maxHam} the corrected count includes corrections at any
distance up to it. Moffitt and Zhuang offer CR as a qualitative measure
(a CR of 0.3 does not mean that 30\\ of the counts are correct), and a
cutoff on it, set by the highest CR among the blanks, as a rule of
thumb. Unlike PPV, CR can be computed directly from the output of a
MERFISH run (if the preprocessing software reports uncorrected counts),
but it is PPV that says whether a barcode’s count can be trusted. The
rest of this tutorial gives a basic overview of using flipFISH to
calculate PPV.

## What flipFISH needs

flipFISH needs two things from a MERFISH run: (1) the codebook, and (2)
summary statistics (three total) for each barcode in it. It does not
need the images, the spot table, or the cell-by-gene count matrix. It
does need the run to have included *blank* barcodes, i.e., barcodes in
the codebook which were assigned to no gene. As no molecule can truly
have a blank barcode, every spot decoded as a blank is false, and it’s
the pattern of counts across the blanks that carries most of the
information about how false spots arise.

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

Not one of these blank spots is a real transcript of anything, and yet
the most numerous blank has a count of 66,270, which is higher than the
count of 346 of the 721 genes. A common form of quality control is to
trust a gene’s count only if it exceeds that of the most numerous blank.
Here that would mean discarding 48% of the panel. The question flipFISH
is built to answer is whether that’s necessary: a gene with a low count
might still be decoded with high precision, and a gene with a high count
might not be.

## Estimating PPV

### Where false spots come from

A spot decoded as a barcode b is one of three things:

- A *hit*: a transcript of the gene which b encodes, read correctly or
  corrected back to b.
- A *misread*: a transcript of some other gene, with enough bit flips to
  be corrected to b.
- *Background*: no transcript of any gene in the panel at all.
  Autofluorescence, unbound probe, or the light of neighboring
  transcripts can lead a decoder to call a barcode where there is none.

PPV is the share of hits. Every spot on a blank is a misread or
background, which is what makes the blanks informative. When we decoded
part of one of these runs again from its raw images, most of its blank
spots turned out to be background and not misreads of transcripts (the
paper gives the details), so a method which ignored background would be
explaining the blanks with the wrong mechanism.

flipFISH models both with one set of parameters. A spot which holds a
transcript starts from that transcript’s barcode, and each of its bits
may flip. A spot which holds no transcript, an *empty spot*, starts from
all 0s, and becomes a background spot of b if enough of its bits flip
from 0 to 1 for it to be read as, or corrected to, b. The only thing
background adds to the model is one number, the number of empty spots,
which is estimated along with the flip rates.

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
here were decoded with [MERlin](https://github.com/emanuega/MERlin), in
the version packaged with Vizgen’s MERSCOPE instrument. The run’s
recorded settings set no distance threshold, so the default applied; the
defaults of Vizgen’s version are not public, and those given below are
open-source MERlin’s. MERlin doesn’t count bit flips. It uses the
pixel-based decoding of [Moffitt et
al. (2016)](https://doi.org/10.1073/pnas.1612826113): the intensities of
each pixel across the bits are scaled to unit length, as is each
barcode, and the pixel is assigned to the nearest barcode, provided the
distance between the two is within a threshold. For a codebook with four
1s in every barcode, as here, Moffitt et al. set that threshold to
0.5176, the largest distance between a barcode and any of its single-bit
errors, so that single-bit errors are corrected and nothing farther is.
The default threshold in MERlin’s decoding task is nearly the same
(0.5167). Single-bit correction is thus the closest match, which makes
the right setting for this demo:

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

MERlin also filters what it has decoded, discarding the decoded spots
most likely to be false until the blank counts fall to a target level.
The counts used here, like the counts most users will have, are of spots
which passed that filter. flipFISH is applied to counts as they are
supplied, so the flip rates it estimates describe decoding and filtering
together.

### How the bits were imaged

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

### Fitting the model

The main function of the package is misread.qc. It searches for the
bit-flip rates, bit-flip correlations, and number of empty spots under
which the corrected counts expected for each barcode best match the
corrected counts observed, where “best” means least mean squared log
error (msle). There are a lot of these parameters for the large codebook
used in this demo: a 1\rightarrow 0 and a 0\rightarrow 1 flip rate for
each of the 28 bits, plus two correlations (one for when the later bit
of the pair, in the order of the codebook’s columns, is truly 1, one for
when it’s truly 0) for each of the 378 pairs of bits, plus the number of
empty spots, for 813 in all. When the imaging round and color channel of
each bit are supplied, as below, the correlations of pairs which share
neither are held at zero, which leaves 345 to be fitted.

``` r

library(flipFISH)
time_fit <- system.time(
  qc <- misread.qc(
    STdata   = STdata,
    codebook = codebook,
    bit_org  = bit_org,
    maxHam   = max_correctable_Hamming_distance,
    weights  = list(blank = 10, prior = 0.5, dispersion = 0.5)
  )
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
## True counts: fitted (solved at every evaluation)
## Background from empty sites: modeled (one more parameter, the number of empty sites)
## Fixed correlations: 468 of 756 held at 0
## 
## Running L-BFGS (NLOPT_LD_LBFGS), maxeval=500, ftol_rel=1e-08, xtol_rel=1e-06, n_restarts=1
##   eval 1, msle: 0.522157
##   eval 10, msle: 0.214484
##   eval 20, msle: 0.122596
##   eval 30, msle: 0.082474
##   eval 40, msle: 0.0717536
##   eval 50, msle: 0.060927
##   eval 60, msle: 0.0571018
##   eval 70, msle: 0.0544115
##   eval 80, msle: 0.0542698
##   eval 90, msle: 0.0542616
##   eval 100, msle: 0.0542487
##   eval 110, msle: 0.0542432
##   eval 120, msle: 0.0542417
##   eval 140, msle: 0.0542394
##   eval 150, msle: 0.0542393
##   eval 160, msle: 0.0542393
##   L-BFGS finished (result code 3), final msle: 0.0542393
## 
## Building summary tables
```

``` r

cat("Elapsed time (minutes):", round(time_fit[["elapsed"]] / 60, 1))
```

``` scroll-output
## Elapsed time (minutes): 3.3
```

The printed report shows what misread.qc did. It checked the codebook,
built a table of every possible read which the decoder would correct to
some barcode, and then ran the optimizer, reporting the msle every tenth
time the optimizer improved it. The run ends either when the optimizer
converges or when it hits its cap on the number of evaluations (maxeval,
by default 500).

This call is the one we recommend, and it’s the configuration which was
put to the test in the paper’s simulations. Its arguments deserve
comment, as do four which were left at their defaults:

- weights controls the objective function. Its element blank sets how
  much more the count of a blank barcode matters to the fit than the
  count of a gene barcode. As the blanks carry nearly all the
  information about false spots and are heavily outnumbered by genes,
  weighting them up is advisable. The elements prior and dispersion turn
  on two penalty terms which keep the flip rates and (especially) the
  bit-flip correlations from wandering far from plausible values without
  good reason. The values set here are also the defaults, as of version
  1.2 of the package; we write them out because they matter. With about
  as many parameters as barcodes, and only 98 blanks, an unpenalized fit
  (a blank weight of 1, and penalty weights of 0) will reproduce the
  blank counts exactly, and that shows nothing.
- bit_org makes the prior on bit-flip correlations *tiered*. The prior
  penalizes the fit for moving a parameter away from its expected value,
  in proportion to how many standard deviations away it moves. Without
  bit_org, the correlation for every pair of bits has the same prior
  standard deviation. With it, pairs sharing an imaging round get a wide
  prior (free to move), pairs sharing only a color channel get a
  narrower one, and the correlations of all other pairs are held at
  zero. More on this [below](#the-prior).
- empty_sites (default TRUE) turns the model of background on. With
  FALSE, every spot on a blank is taken to be a misread of a transcript.
- fitted_true_counts (default TRUE) sets how the model decides how many
  transcripts of each gene were really there. More on this
  [below](#fitting-the-true-counts).
- n_forks sets how many processes the computation is spread over. We
  left it unspecified, so it defaulted to half the cores on the machine.
  Forking is not available on Windows, where this is always 1. (On
  macOS, see the [release
  notes](https://oviedolab.org/flipFISH/articles/release_notes.md) for a
  rare crash in R’s own forking code, and how to avoid it.)
- max_flips caps how many simultaneous bit flips the model bothers to
  consider when working out where the spots decoded as a barcode came
  from. The default of 6 is a good trade-off for a codebook like this
  one; smaller values run faster but ignore more misreads.
- verbose can be set to FALSE to silence the report.

The data matter as much as the arguments. The fit here is to corrected
counts alone. If STdata has a column counts_uncorrected and weights\$erc
is set above zero, the read counts are fit as well. We advise against
that for now: in the paper’s simulations it made the estimates of PPV
worse whenever background did not arise exactly as the model assumes,
for a reason given [below](#background).

### What comes back

A list with six elements is returned:

``` r

print(names(qc))
```

``` scroll-output
## [1] "STdata"      "fliprates"   "erctc_plus"  "msle"        "empty_sites" "background"
```

The element of most interest is erctc_plus, a data frame with one row
per barcode:

``` r

print(head(qc$erctc_plus))
```

``` scroll-output
##             erc      ecc      ehc        CR       PPV PPV_lower PPV_upper
## Mbp     7475642 18421649 18416755 0.4058074 0.9997343 0.9978542         1
## Sparcl1 3492958  8639008  8632644 0.4043239 0.9992633 0.9945451         1
## Ptprs   2049993  4860168  4847515 0.4217947 0.9973966 0.9846917         1
## Dlgap3  1535840  3579291  3573672 0.4290905 0.9984302 0.9893344         1
## Grin1   1469983  3548851  3537550 0.4142138 0.9968156 0.9745050         1
## Cyfip2  1412087  3350801  3333878 0.4214177 0.9949496 0.9730171         1
```

The first three columns are the *expected* read count (erc), corrected
count (ecc), and hit count (ehc) of each barcode implied by the fitted
parameters. The next two are the confidence ratio (CR) and positive
predictive value (PPV) computed from them. The last two give a 95%
confidence interval for PPV. Note that the rows are not in the order of
the input. Genes come first and blanks second, each sorted by decreasing
count rate.

The other five elements are:

- STdata, a data frame with the summary statistics used in the fit, in
  the same row order as erctc_plus, with the barcode names in a column
  called species, and the true count the fit arrived at for each barcode
  in a column called count_true.
- fliprates, a named vector with the fitted flip rates and correlations.
- msle, the final value of the objective function.
- empty_sites, the fitted number of empty spots.
- background, a data frame with one row per barcode, of which more
  [below](#background).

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

For nearly all the genes the light points have vanished behind the dark
ones. That part comes for free. With fitted true counts, the true count
of each gene is whatever makes the count the model expects for that gene
equal the count observed, so there’s nothing left to compare. The
exceptions are at the far left end of the gene panel, where some light
points sit above their dark ones. Those are genes for which the model
expects misreads and background alone to supply more spots than were
observed. Such a gene is given a true count of zero. There are 62 of
them among the 721 genes in this run. Every one has an observed count
below that of the most numerous blank (the largest is 0.54 times that
count), and their median count is 0.87 times the median count of a
blank. They are, in other words, genes which look like blanks.

The blanks are the real test. The true count of every blank is zero, so
the only way for the model to put counts on the blanks is through
misreads and background, and the only way for it to put the *right*
count on each individual blank is to have the parameters about right.
Here the model captures both the overall level of the blank counts and
much of the variation between blanks (the correlation between expected
and observed log counts among the blanks is 0.89). A fit in which the
light and dark blank points formed two separate bands would not be worth
interpreting.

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

The estimates vary a good deal from bit to bit, which is one reason
false spots are not spread evenly over the gene panel. They can be
pulled out of the results by name:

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
## Mean 1>0 flip rate: 0.088 
## Mean 0>1 flip rate: 0.04
```

It’s important to understand what these numbers are, and three cautions
apply. First, their overall level owes more to the prior than to the
data. The prior’s default means are 0.10 for 1\rightarrow 0 flips and
0.05 for 0\rightarrow 1 flips, taken from rates which [D’Alessio et
al. (2021)](https://doi.org/10.48550/arXiv.2101.11123) estimated from
spot intensities, and the fitted means sit close to them. What the
counts do determine is how the rates differ from bit to bit, the
0\rightarrow 1 rates especially: every barcode has twenty-four 0s and
four 1s, so there are six times as many chances to see a 0\rightarrow 1
flip. Second, the rates describe spots which were decoded, passed the
decoder’s filter, and fell within segmented cells. They are effective
values, not a direct measurement of the imaging chemistry. Third, they
are the rates under a model in which flips are all there is, and real
decoders are not so simple, as the next section explains.

### Background

The fitted number of empty spots is returned as empty_sites, and the
background it implies for each barcode in background:

``` r

cat("Fitted number of empty spots:", format(round(qc$empty_sites), big.mark = ","), "\n")
```

``` scroll-output
## Fitted number of empty spots: 68,932,633
```

``` r

print(head(qc$background))
```

``` scroll-output
##               ebc background_share misread_share
## Mbp      493.7709     2.680384e-05  0.0002388631
## Sparcl1 1253.9178     1.451460e-04  0.0005915593
## Ptprs   4679.2033     9.627658e-04  0.0016405906
## Dlgap3  1815.1876     5.071361e-04  0.0010627113
## Grin1   2092.7116     5.896871e-04  0.0025947544
## Cyfip2  9096.4518     2.714710e-03  0.0023356744
```

For each barcode, ebc is the expected background count, background_share
the share of the barcode’s expected count which is background, and
misread_share the share which is misreads of other genes. One minus PPV
is the sum of the two shares, so this table says not only how precise a
barcode is but which kind of false spot is to blame.

``` r

bg         <- qc$background
is_blank_q <- grepl("Blank", rownames(bg))
cat(
  "Background as a share of all expected blank spots:", round(sum(bg$ebc[is_blank_q]) / sum(qc$erctc_plus$ecc[is_blank_q]), 2),
  "\nBackground as a share of all expected gene spots: ", round(sum(bg$ebc[!is_blank_q]) / sum(qc$erctc_plus$ecc[!is_blank_q]), 3)
)
```

``` scroll-output
## Background as a share of all expected blank spots: 0.43 
## Background as a share of all expected gene spots:  0.02
```

The fit puts 43% of the blank spots down to background and the rest to
misreads of transcripts. Among gene spots background is a small share
overall (2%), but it’s concentrated on the genes with the fewest spots,
which is where it matters.

Two things about these numbers should be kept in mind. The number of
empty spots is not a count of anything physical. It’s the number of
spots which, read through the fitted 0\rightarrow 1 flip rates, produce
that much background, and it trades against those rates: fewer empty
spots with higher rates, or more with lower rates, give much the same
background. What the counts constrain is the background itself.

And the model of background has a known fault. A pixel-based decoder
scales the intensities at a spot before matching them to barcodes, so a
patch of background which is decoded at all tends to be decoded as an
*exact* read of some barcode. Flips from all 0s don’t behave that way:
three flips are far likelier than four, so the model expects background
to consist mostly of reads with one bit missing. Fit to corrected counts
alone, as here, this does no harm, since the model is asked only how
many background spots land on each barcode. Fit to read counts as well,
it’s asked to explain the exact reads, cannot, and distorts everything
else in the attempt. That’s the reason for the advice above to leave
weights\$erc at zero.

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
run, 360 of the 721 genes have an estimated PPV of at least 0.8, and 128
have a confidence interval entirely above it. At the right-hand end are
the genes with a true count of zero, whose PPV is zero.

A word on those intervals, which are wide (the median width here is
0.81). They are computed by the delta method: the uncertainty in the
fitted parameters is approximated from the curvature of the objective
function at the optimum and then propagated through to PPV. There are
many combinations of parameters about which the counts say nothing, or
next to nothing: the parameters can be changed together, in the right
proportions, with little or no change in the expected count of any
barcode. These combinations (or “directions” in parameter space) are
left out of the calculation, which makes the intervals narrower than
they should be. For the remaining directions, the ones which the counts
do constrain, flipFISH assumes more uncertainty in the fitted parameters
than the textbook formula would, which makes them wider. The intervals
are thus a heuristic, and how the two balance out can only be measured:
in the paper’s simulations, fit to corrected counts alone, the intervals
contained the true PPV for 94% to 99% of genes when the data were
simulated from the model itself or with background of another kind (G2),
and for 82% to 87% under a decoder and filter unlike the model (G3).
They manage that largely by being wide: for most single genes an
interval is too wide to settle anything, and the point estimates were
far more accurate than the intervals would suggest. An interval also
says nothing about error which comes from the model being wrong. A
barcode colored blue is one whose precision the model is confident
about; a barcode colored black with a high estimate is not thereby a bad
one.

## Using PPV for quality control

The estimates can be extracted from erctc_plus for use in downstream
analysis. Here are the ten genes with the lowest estimated PPV above
zero, alongside their observed counts:

``` r

results <- data.frame(
  count = qc$STdata$count_observed,
  round(qc$erctc_plus[, c("CR", "PPV", "PPV_lower", "PPV_upper")], 3),
  round(qc$background[rownames(qc$erctc_plus), c("background_share", "misread_share")], 3),
  row.names = qc$STdata$species
)
gene_results <- results[!grepl("Blank", rownames(results)), ]
print(head(gene_results[gene_results$PPV > 0, ][order(gene_results$PPV[gene_results$PPV > 0]), ], 10))
```

``` scroll-output
##        count    CR   PPV PPV_lower PPV_upper background_share misread_share
## Kcnu1  22691 0.015 0.003         0         1            0.527         0.470
## Thsd7a 32619 0.022 0.013         0         1            0.677         0.310
## Ptprk  24129 0.019 0.016         0         1            0.582         0.403
## Gtf3c2  9481 0.018 0.020         0         1            0.240         0.740
## Cdkl3  21014 0.022 0.024         0         1            0.472         0.505
## Kcnj1  14026 0.022 0.026         0         1            0.273         0.701
## Ptger3 14415 0.025 0.030         0         1            0.413         0.557
## Chrnd  19371 0.026 0.035         0         1            0.368         0.597
## Gpc6   18070 0.027 0.035         0         1            0.362         0.603
## Kcnn4  12732 0.026 0.038         0         1            0.379         0.583
```

How do these estimates compare with the usual quality control by count
cutoff? Recall that the most numerous blank had a higher count than 346
of the genes. Let’s cross-tabulate the two criteria, i.e., whether a
gene’s count exceeds that of the most numerous blank and whether its
estimated PPV is at least 0.8:

``` r

max_blank_count <- max(results$count[grepl("Blank", rownames(results))])
print(table(
  "Count above max blank" = gene_results$count > max_blank_count,
  "PPV at least 0.8"      = gene_results$PPV >= 0.8
))
```

``` scroll-output
##                      PPV at least 0.8
## Count above max blank FALSE TRUE
##                 FALSE   322   24
##                 TRUE     39  336
```

The two criteria disagree in both directions. Of the 346 genes which the
count cutoff would discard, 24 have an estimated PPV of at least 0.8.
And of the 375 genes which the count cutoff would keep, 39 have an
estimated PPV below 0.8. The reason is visible if PPV is plotted against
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
has, the less a given number of false ones landing on it matters. To
that extent, a count cutoff is a sound idea. But two things are missing
from it. First, the count of the most numerous blank is not tied to any
particular level of precision, and where the line falls is an accident
of which blank happened to attract the most false spots. Second, at any
given count there is a spread of PPV values, because how many false
spots land on a barcode depends on which bits it has set and which other
barcodes sit nearby in the codebook. A single count cutoff cannot tell
two genes with the same count apart; a per-barcode estimate of PPV can.

Whether it tells them apart *correctly* is another matter, and it’s the
question the paper’s simulations were built to answer. In brief: when
data were simulated as the model assumes, a cutoff of 0.8 on estimated
PPV separated low-count genes which were mostly real from low-count
genes which were mostly not, where no count cutoff could, and kept none
of the bad ones. When background was simulated in a way the model
doesn’t describe, it still did so for fits to corrected counts alone
(under a pass mark amended after the result; fits which also used
uncorrected counts failed), though it missed nearly two in five of the
good genes. When the data came from a simulated decoder and filter
unlike anything in the model, it kept three bad low-count genes for
every four good ones after the simulated filter, and more bad than good
before it. Which of these real data most resemble is not settled. The
[benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md)
shows how to run a test of the first kind on your own codebook, and the
[last
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_markers.md)
checks the estimates against genes taken from the literature to be
absent from, or laminar in, the tissue. For a gene with a count near the
level of the blanks, an estimate of PPV, high or low, should be treated
as provisional.

## Could the fitted correlations be real?

The function feasibility.check asks how far the fitted bit-flip
correlations are from a set which correlated Gaussian noise in the bits’
intensities could actually produce (the [next
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.md)
explains what that means):

``` r

print(feasibility.check(qc, codebook))
```

``` scroll-output
## $penalty
## [1] 1.074391e-18
## 
## $rms_gap
## [1] 1.036528e-09
```

The element rms_gap is the typical size of the gap, in units of
correlation between the reads of two bits. (The correlations fitted by
misread.qc are converted to that scale first.) Here it is zero, up to
rounding: noise of that kind could produce every correlation in the fit.
This is a narrow question, and the answer says nothing about whether the
estimates are right. In the paper’s simulations the gap was zero at most
of the fits which did badly, too.

## The prior, and whether it matters

The function which builds the tiered prior on correlations,
build_corr_priors, is called automatically by misread.qc when bit_org is
supplied, but can also be called directly to see what it does:

``` r

priors <- build_corr_priors(bit_org = bit_org)
print(table("Prior sd, by bit pair" = priors$sdcorr_pairs))
```

``` scroll-output
## Prior sd, by bit pair
##   0 0.1 0.2 
## 234 117  27
```

Of the 378 pairs of bits, 27 share an imaging round, 117 share a color
channel only, and the remaining 234 share neither. The standard
deviations of the three tiers are 0.2, 0.1, and 0 by default. A standard
deviation of zero holds a pair’s correlations at their expected value,
zero, so by default only bits which share an imaging round or a color
channel have correlated flips, and 288 of the 756 correlations are
fitted. These standard deviations, along with the expected values and
standard deviations of the flip rates themselves, can be changed through
the argument fliprate_priors; see the documentation of misread.qc for
the full list.

How much do these choices matter? For the paper, each of the five runs
was refit with one thing changed at a time:

| Change from the fit above | Effect on estimated PPV, across the five runs |
|----|----|
| No tiers (bit_org left out) | Almost none: a mean absolute change under 0.01 |
| Blank weight of 5 or 20 in place of 10 (cortical subsets) | Small: a median change of about 0.005; 2 to 13 genes cross 0.8 |
| A different starting point for the optimizer (init_seed) | None to speak of |
| No background (empty_sites = FALSE) | Individual estimates move by 0.03 to 0.06 on average; the ranking of genes is largely kept |
| No penalties and no blank weight (weights = list(blank = 1, prior = 0, dispersion = 0)) | Estimates rise by 0.03 to 0.05 on average; the correlations run to the limits of their range |

So the tiers matter little, the weight on the blanks a little more, and
the penalties and the model of background a good deal. The estimates of
PPV are driven mostly by the flip rates, whose pattern across bits the
data pin down, and much less by the bit-flip correlations, which they do
not.

## True counts, fitted or scaled

To work out the count expected for each barcode, the model needs to know
how many transcripts of each gene were really there to be decoded, i.e.,
each gene’s *true count*. That is not something a MERFISH run reports.
By default, misread.qc treats the true counts as unknowns and solves for
them along with everything else. Each time the optimizer tries a set of
parameters, it finds the true count of each gene at which the count the
model expects for that gene equals the count observed. If the misreads
and background expected on a gene’s barcode already account for the
whole of its observed count, its true count is set to zero. We call
these *fitted* true counts. (The [next
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.html#true-counts)
gives the details.) They are returned with the results:

``` r

gene_rows <- !grepl("Blank", qc$STdata$species)
ratio     <- (qc$STdata$count_true / qc$STdata$count_observed)[gene_rows]
cat(
  "Genes with a true count of zero:                  ", sum(ratio == 0),
  "\nTrue count over observed count, the other genes:  median", round(median(ratio[ratio > 0]), 2), " range", paste(round(range(ratio[ratio > 0]), 2), collapse = " to "),
  "\nTrue count, blanks:                               ", paste(range(qc$STdata$count_true[!gene_rows]), collapse = " to ")
)
```

``` scroll-output
## Genes with a true count of zero:                   62 
## True count over observed count, the other genes:  median 1.35  range 0 to 1.74 
## True count, blanks:                                0 to 0
```

The ratio of true to observed count runs from near zero, for genes whose
counts are almost all false spots, to well above one, for genes which
lose more spots to bit flips than they gain. These ratios should not be
leaned on. The counts say a good deal about how false spots are
distributed over the barcodes, and much less about the overall rate at
which spots are lost, so the true counts themselves are rough.

The alternative, with which flipFISH began, is to take the true count of
every gene to be its observed count, less the background expected on its
barcode, multiplied by a single factor, the same for every gene, which
allows for the spots lost in decoding. We call these *scaled* true
counts. They are selected with fitted_true_counts = FALSE. Nothing else
about the call changes:

``` r

qc_scaled <- misread.qc(
  STdata             = STdata,
  codebook           = codebook,
  bit_org            = bit_org,
  maxHam             = max_correctable_Hamming_distance,
  weights            = list(blank = 10, prior = 0.5, dispersion = 0.5),
  fitted_true_counts = FALSE,
  verbose            = FALSE
)
```

Here are the two sets of estimates, gene by gene:

``` r

ppv_tc <- data.frame(
  fitted = qc$erctc_plus$PPV,
  scaled = qc_scaled$erctc_plus[rownames(qc$erctc_plus), "PPV"],
  count  = qc$STdata$count_observed
)[!grepl("Blank", rownames(qc$erctc_plus)), ]
ppv_tc$above_blanks <- ifelse(ppv_tc$count > max_blank_count, "Above most numerous blank", "At or below most numerous blank")
ggplot(ppv_tc, aes(x = fitted, y = scaled, color = above_blanks)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 1, alpha = 0.6) +
  scale_color_manual(values = c("Above most numerous blank" = "skyblue4", "At or below most numerous blank" = "orange3")) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    title = "Estimated PPV under the two ways of handling true counts",
    x     = "PPV, fitted true counts (default)",
    y     = "PPV, scaled true counts",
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
  "\nMean difference in PPV, scaled minus fitted:       ", round(mean(ppv_tc$scaled - ppv_tc$fitted), 3),
  "\nGenes with PPV of at least 0.8:  fitted", sum(ppv_tc$fitted >= 0.8), " scaled", sum(ppv_tc$scaled >= 0.8), " both", sum(ppv_tc$scaled >= 0.8 & ppv_tc$fitted >= 0.8)
)
```

``` scroll-output
## Rank correlation between the two sets of estimates: 0.995 
## Mean difference in PPV, scaled minus fitted:        0.067 
## Genes with PPV of at least 0.8:  fitted 360  scaled 373  both 357
```

The two options agree almost exactly on the order of the genes (a rank
correlation of 0.99). They differ on the level. With scaled true counts
the estimates are higher, by 0.07 on average, and nearly all of the
difference is among the genes with the fewest spots. Among the genes
with a count above that of the most numerous blank, mean PPV is 0.92
with fitted true counts and 0.92 with scaled. Among the rest, it’s 0.37
and 0.5. At a cutoff of 0.8, 16 genes which pass with scaled true counts
do not pass with fitted, and 3 go the other way. Scaled true counts give
a true count of zero to 5 genes, where fitted true counts gave it to 62.

### Why fitted is the default

Scaling is a fair guess for a gene with plenty of real expression. It’s
a poor one for a gene which is absent from the tissue, or nearly so.
Such a gene still has an observed count, made up of misreads and
background, just as a blank does. Scaled true counts take that count as
evidence of expression, and the gene comes out with a middling PPV where
the right answer is close to zero. This is how the problem came to
light: with scaled true counts, and before the model had background,
genes known not to be expressed in the brain were given a PPV of about
one half.

Scaled true counts have a second weakness. The scaling factor is
computed once, before fitting, from a single random draw of flip rates
from the prior, and it fixes in advance the overall proportion of spots
lost to bit flips. The level of the fitted flip rates is then whatever
that one draw implies. The mean rates of the scaled fit above are 0.058
(1\rightarrow 0) and 0.059 (0\rightarrow 1), against 0.088 and 0.04 with
fitted true counts.

Fitted true counts were the default from December 2026, and that
decision has a history worth knowing. When the option was first written,
we set criteria in advance, on simulations, for judging it better than
scaled true counts. It was the more accurate in every simulation, and
missed two of the three criteria by a hair, so scaled true counts stayed
the default. We later overrode that outcome, for two reasons: the
simulations which went on to validate the method were run with fitted
true counts alone, and the dependence of scaled fits on one draw from
the prior had by then come to light. The paper records the earlier
criteria, the miss, and the override.

Fitted true counts have costs of their own:

- **The blanks carry the load.** Gene counts are matched exactly by
  construction, so they no longer pull on the flip rates directly. The
  fit is steered by the blanks and by the genes with a true count of
  zero. That makes the estimates somewhat more sensitive to which blanks
  the codebook happens to include, and makes up-weighting the blanks
  (weights\$blank) more important.
- **Genes with very low counts can still be wrong.** The PPV of a gene
  whose count is at or below the level of the blanks depends on exactly
  how many false spots the model expects for that one barcode. In the
  harder of the paper’s simulations, estimates for such genes ran high.
  A PPV of exactly zero, for its part, means only that the observed
  count can be explained by misreads and background alone. It’s not
  proof that the gene is absent.
- **It has been tested on one codebook**, the one used in these
  tutorials.

## Where to go next

This tutorial used misread.qc, which computes expected counts
analytically. The package has a second, independent method for
estimating the same quantities by stochastic simulation, misread.qc.DG.
The [next
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.md)
explains the mathematics of both and compares them. The [tutorial after
that](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md)
tests misread.qc against simulated data in which the truth is known. The
[last](https://oviedolab.org/flipFISH/articles/tutorial_markers.md)
checks its estimates against what is known about where genes are
expressed in the brain.
