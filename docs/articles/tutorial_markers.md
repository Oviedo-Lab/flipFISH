# Checking PPV against biology

## Introduction

The [benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md)
tested the estimates of misread.qc against simulated data, for which the
truth is known. It closed on a caveat: simulations of that kind generate
misreads in just the way the model assumes they arise, and so cannot say
whether the model is right about a real MERFISH run.

This tutorial describes a test which uses real data. It’s a weaker test
than a simulation, as nothing in a real run comes labelled with its true
precision. But it draws on information which misread.qc never sees, and
so can catch errors which a simulation built on the model’s own
assumptions cannot.

The tutorial is written as an account of what we did, in the order we
did it, since the result changed the package. We ran the test on the
estimates misread.qc gave at the time, which took the true count of
every gene to be proportional to its observed count (what are now called
*scaled* true counts, still the default). The test came out well in one
respect and badly in another. The estimates ordered the marker genes
much as the positions of their spots in the tissue did. But for genes
with counts near the level of the blanks they were far too high, and
genes which are not expressed in the tissue at all were given a PPV of
about one half. Working out why led to a second way of handling true
counts, *fitted* true counts, now available through the argument
fitted_true_counts. The [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#fitting-the-true-counts)
shows how to use that option and the [second
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.html#true-counts)
gives the math behind it. Here we cover where it came from.

## The idea

misread.qc is given one number per barcode, its total count, along with
the codebook. It knows nothing of where in the tissue the spots were
found. The data used in these tutorials come from slices of mouse brain
which take in the cortex, and a good deal is known about where in the
cortex, and where in the brain at large, particular genes are expressed.
That knowledge can be turned into a check in two ways.

- **Genes confined to certain layers of the cortex.** The mammalian
  cortex is built in layers, and some genes are expressed in some layers
  and hardly at all in others. A spot decoded as such a gene but found
  in a layer where the gene is not expressed is, in all likelihood, a
  misread. The more of a gene’s spots turn up in the wrong layers, the
  lower its precision must be.
- **Genes which should not be there at all.** A large panel may include
  genes which are not expressed in the tissue imaged. Every spot decoded
  as one of these is a misread, and its PPV ought to be estimated at
  close to zero.

## The data

The five MERFISH runs behind the demo data were registered to the [Allen
mouse brain atlas](https://atlas.brain-map.org/), which assigns each
cell in the cortex to an area and a layer. We use two cortical areas,
the primary auditory cortex (A1) and the primary somatosensory cortex
(SSp). Each of the two was registered on its own, with a separate fit of
the atlas to the slice for each area, in place of a single registration
of the whole slice. That keeps the distortion of the layers within each
area to a minimum, which matters here, as the test turns on the layer
each cell is assigned to. The summary statistics for the cells of A1
ship with the package and were used in the last two tutorials. The
somatosensory area was captured in four of the five runs. The files
loaded below, which hold the counts by layer, the summary statistics for
SSp, and the list of marker genes, are not part of the installed
package. They sit alongside the source of this tutorial, in the folder
vignettes/articles/marker_data of the package’s repository.

``` r

library(flipFISH)
codebook           <- read.csv(system.file("extdata", "codebook_obs.csv", package = "flipFISH"), row.names = 1)
rownames(codebook) <- gsub("-", ".", rownames(codebook))
is_blank           <- grepl("Blank", rownames(codebook))
blanks             <- rownames(codebook)[is_blank]

# Spots decoded as each barcode, by cortical layer, for each area and run
layer_counts <- read.csv("marker_data/layer_counts.csv.gz")
layers       <- c("L1", "L2/3", "L4", "L5", "L6a", "L6b")
print(head(layer_counts, 3))
```

``` scroll-output
##   area mouse layer barcode count n_cells
## 1   A1     1    L1   Nxph1    34     189
## 2   A1     1    L1   Syt10    36     189
## 3   A1     1    L1    Ubl7    55     189
```

``` r

# Summary statistics for each area, in the format misread.qc expects
stats <- list(
  A1  = read.csv(system.file("extdata", "summary_stats_ACx_all_mice.csv", package = "flipFISH"), row.names = 1),
  SSp = read.csv("marker_data/summary_stats_SSp.csv")
)
get_STdata <- function(area, mouse) {
  x           <- stats[[area]]
  x           <- x[x$mouse == mouse, ]
  rownames(x) <- x$gene
  x[rownames(codebook), c("rates", "variance", "counts")]
}
area_runs <- data.frame(area = c(rep("A1", 5), rep("SSp", 4)), mouse = c(1:5, 1, 2, 4, 5))
area_runs$cells <- sapply(seq_len(nrow(area_runs)), function(i) {
  x <- unique(layer_counts[layer_counts$area == area_runs$area[i] & layer_counts$mouse == area_runs$mouse[i], c("layer", "n_cells")])
  sum(x$n_cells)
})
area_runs$spots <- sapply(seq_len(nrow(area_runs)), function(i) sum(get_STdata(area_runs$area[i], area_runs$mouse[i])$counts))
knitr::kable(area_runs, format.args = list(big.mark = ","), col.names = c("Area", "Run (mouse)", "Cells", "Spots"))
```

| Area | Run (mouse) |  Cells |      Spots |
|:-----|------------:|-------:|-----------:|
| A1   |           1 |  4,923 |  6,025,863 |
| A1   |           2 |  6,565 |  8,427,438 |
| A1   |           3 |  5,366 |  6,837,731 |
| A1   |           4 |  4,794 |  3,016,886 |
| A1   |           5 |  5,994 |  5,000,083 |
| SSp  |           1 | 13,940 | 16,602,788 |
| SSp  |           2 | 18,194 | 24,052,239 |
| SSp  |           4 | 11,116 |  8,025,936 |
| SSp  |           5 | 14,467 | 12,269,407 |

That makes nine data sets, each a cortical area in one run. Each is fit
separately below.

The counts by layer cover all six of the layers which the atlas
distinguishes in these areas, layer 1 included, and the summary
statistics of each area were computed over the same cells. So nothing
which goes into a fit is missing from the layer counts, or the other way
around. Summed over the layers, the counts of every barcode in the first
file equal its count in the summary statistics:

``` r

all(sapply(seq_len(nrow(area_runs)), function(i) {
  x <- layer_counts[layer_counts$area == area_runs$area[i] & layer_counts$mouse == area_runs$mouse[i], ]
  all(tapply(x$count, x$barcode, sum)[rownames(codebook)] == get_STdata(area_runs$area[i], area_runs$mouse[i])$counts)
}))
```

``` scroll-output
## [1] TRUE
```

### Marker genes

The list of marker genes was put together in three steps. First, we had
Claude (the AI model which also drafted these tutorials) draw up, from
memory, a list of genes in the panel with well-known expression
patterns. That gave forty-two candidates. Second, we had Claude search
the literature for a published source for each candidate, as a first
round of pruning. A gene was dropped if no source could be found for the
pattern claimed for it, or if a source contradicted that pattern, and
the layers claimed for several of the genes which stayed were revised to
match what the sources said. Sixteen candidates were dropped at this
step, leaving twenty-six. Third, we checked the list which remained by
hand. The list was settled before the layer distribution or the PPV of
any gene on it had been looked at.

``` r

markers <- read.csv("marker_data/marker_list.csv")
laminar <- markers[markers$group == "laminar", ]
absent  <- markers[markers$group %in% c("absent_from_cortex", "absent_from_brain"), ]
knitr::kable(
  laminar[, c("gene", "expected_layers", "off_target_layers", "citation")], row.names = FALSE,
  col.names = c("Gene", "Expressed in", "Taken as not expressed in", "Source")
)
```

| Gene | Expressed in | Taken as not expressed in | Source |
|:---|:---|:---|:---|
| Cux2 | L2/3;L4 | L5;L6a;L6b | Ferrere et al. 2006, Anat Rec A 288:158 |
| Rorb | L4;L5 | L1;L6a;L6b | Rowell et al. 2010, J Comp Neurol 518:3272 |
| Unc5d | L4;L2/3 | L5;L6a;L6b | Takemoto et al. 2011, Cereb Cortex 21:1925 |
| Rspo1 | L4 | L1;L6a;L6b | Tasic et al. 2018, Nature 563:72 |
| Fezf2 | L5;L6a | L1;L2/3 | Kwan et al. 2008, PNAS 105:16021 |
| Tle4 | L6a;L6b | L1;L2/3;L4 | Galazo et al. 2023, Cell Rep 42:112957 |
| Foxp2 | L6a | L1;L2/3;L4 | Chang & Kawai 2018, Brain Struct Funct 223:4187 |
| Syt6 | L6a | L1;L2/3;L4 | Rowell et al. 2010, J Comp Neurol 518:3272 |
| Nr4a2 | L6b;L6a;L5 | L2/3;L4 | Hoerder-Suabedissen et al. 2009, Cereb Cortex 19:1738 |
| Cplx3 | L6b | L2/3;L4;L5 | Chang et al. 2024, J Comp Neurol 532:e25594 |
| Nxph4 | L6b | L2/3;L4;L5 | Chang et al. 2024, J Comp Neurol 532:e25594 |

Eleven genes have a laminar pattern. For each there is a set of
“off-target” layers, which are the layers we take the gene not to be
expressed in. The evidence for that is of two grades. For some genes a
source says outright that expression is confined to other layers
(*Cux2*, for one, is described as restricted to layers 2 to 4). For
others the sources say where the gene is expressed without saying in so
many words where it’s not, and the off-target layers are ones in which
nothing we found reports it (*Rorb* is one of these). The second grade
is the weaker, and the full list, in the file loaded above, notes it
under each gene’s caveats. Layers in which a source reports some
expression, or about which the sources disagree, are left out of both
columns.

``` r

knitr::kable(
  absent[, c("gene", "group", "citation")], row.names = FALSE,
  col.names = c("Gene", "Group", "Source")
)
```

| Gene   | Group              | Source                                         |
|:-------|:-------------------|:-----------------------------------------------|
| Gbx2   | absent_from_cortex | Hevner et al. 2002, J Comp Neurol 447:8        |
| Otx2   | absent_from_cortex | Spatazza et al. 2013, Cell Rep 3:1815          |
| Nkx2.1 | absent_from_cortex | Nobrega-Pereira et al. 2008, Neuron 59:733     |
| Nps    | absent_from_cortex | Clark et al. 2011, J Comp Neurol 519:1867      |
| Prok2  | absent_from_cortex | Cheng et al. 2006, J Comp Neurol 498:796       |
| Adam2  | absent_from_brain  | Choi et al. 2013, Mol Biol Rep 40:787          |
| Actl9  | absent_from_brain  | Liu et al. 2026, Asian J Androl 28:871         |
| Cox7b2 | absent_from_brain  | Akter et al. 2021, Sci Rep 11:15438            |
| Chrna9 | absent_from_brain  | Morley et al. 2018, Front Cell Neurosci 12:104 |
| Igfals | absent_from_brain  | Kim et al. 2006, J Endocrinol 189:583          |
| Chrnd  | absent_from_brain  | Simon & Burden 1993, Mol Cell Biol 13:5133     |
| Chrng  | absent_from_brain  | Mileo et al. 1995, PNAS 92:2686                |
| Myl4   | absent_from_brain  | Barton et al. 1988, J Biol Chem 263:12669      |

Thirteen genes should have no spots in the cortex at all: five which are
expressed elsewhere in the brain but not in cortex, and eight which are
expressed outside the brain (in testis, muscle, liver, and so on). The
full list, with the evidence and the caveats for each gene, is in the
file loaded above. (Its remaining two genes, *Gad1* and *Mbp*, are
expressed in every layer and were kept only as a comparison.)

## A spatial estimate of PPV

For a laminar gene, the layers give a rough estimate of precision which
owes nothing to flip rates. Suppose a gene is truly expressed only
outside its off-target layers. Then every one of its spots in the
off-target layers is a misread. That alone doesn’t give the gene’s total
number of misreads, as misreads land in the other layers too. But the
blanks say how misreads are spread over the layers, since every blank
spot is a misread. If a share t\_{\mathrm{off}} of all blank spots falls
in the gene’s off-target layers, then the gene’s misreads in those
layers should be about that share of all its misreads. Writing
f\_{\mathrm{off}} for the share of the gene’s own spots which fall in
its off-target layers, the share of its spots which are misreads is
f\_{\mathrm{off}}/t\_{\mathrm{off}}, and
\mathrm{PPV}\_{\mathrm{spatial}} = 1 -
\frac{f\_{\mathrm{off}}}{t\_{\mathrm{off}}} A gene none of whose spots
are in its off-target layers gets an estimate of one. A gene whose spots
are spread over the layers just as the blank spots are gets an estimate
of zero.

Two assumptions are built in. One is that a gene’s misreads are spread
over the layers as blank spots are. The other is that the gene has no
real expression at all in its off-target layers.

The second assumption can fail in only one direction, and that makes
\mathrm{PPV}\_{\mathrm{spatial}} a *lower bound* on the gene’s PPV. To
see why, let u be the share of the gene’s spots which are misreads, so
that its PPV is 1-u, and let e be the share of its spots which are real
and yet lie in its off-target layers. The spots found in the off-target
layers are then of two kinds: misreads which happened to land there,
which under the first assumption are a share u\\t\_{\mathrm{off}} of the
gene’s spots, and real ones. So f\_{\mathrm{off}} =
u\\t\_{\mathrm{off}} + e Dividing through by t\_{\mathrm{off}} and
subtracting from one: \mathrm{PPV}\_{\mathrm{spatial}} = 1 - u -
\frac{e}{t\_{\mathrm{off}}} = \mathrm{PPV} - \frac{e}{t\_{\mathrm{off}}}
If the gene truly has no expression in its off-target layers, then e=0
and the spatial estimate equals the gene’s PPV. If it has some, then
e\>0 and the spatial estimate falls short of the gene’s PPV, because
real spots are being counted as misreads. It cannot come out above.
(This is so as long as the first assumption holds. If a gene’s misreads
favor other layers than blank spots do, the spatial estimate can be off
in either direction.)

``` r

spatial_ppv <- function(area, mouse) {
  lc          <- layer_counts[layer_counts$area == area & layer_counts$mouse == mouse, ]
  by_layer    <- xtabs(count ~ layer + barcode, lc)[layers, ]
  blank_share <- rowSums(by_layer[, blanks]) / sum(by_layer[, blanks])
  do.call(rbind, lapply(seq_len(nrow(laminar)), function(i) {
    gene  <- laminar$gene[i]
    off   <- strsplit(laminar$off_target_layers[i], ";")[[1]]
    f_off <- sum(by_layer[off, gene]) / sum(by_layer[, gene])
    t_off <- sum(blank_share[off])
    data.frame(area = area, mouse = mouse, gene = gene, f_off = f_off, t_off = t_off, PPV_spatial = min(1, max(0, 1 - f_off / t_off)))
  }))
}
spatial <- do.call(rbind, lapply(seq_len(nrow(area_runs)), function(i) spatial_ppv(area_runs$area[i], area_runs$mouse[i])))

# 95% intervals from resampling cells (computed beforehand, as they need the count of every barcode in every cell)
boot    <- read.csv("marker_data/spatial_ppv_bootstrap.csv")
spatial <- merge(spatial, boot[, c("area", "mouse", "gene", "ppv_spatial_lo", "ppv_spatial_hi")])
print(head(spatial[order(spatial$area, spatial$mouse), ], 4), digits = 3, row.names = FALSE)
```

``` scroll-output
##  area mouse  gene  f_off t_off PPV_spatial ppv_spatial_lo ppv_spatial_hi
##    A1     1 Cplx3 0.6181 0.765       0.192          0.135         0.2496
##    A1     1  Cux2 0.3219 0.519       0.380          0.340         0.4184
##    A1     1 Fezf2 0.0274 0.337       0.919          0.897         0.9380
##    A1     1 Foxp2 0.4850 0.481       0.000          0.000         0.0992
```

To see what the estimate is made of, here is how the spots of each
laminar gene are spread over the layers of A1, pooled over the five
runs, with the spread of the blank spots (black points) for comparison.
Off-target layers are in red.

``` r

pool    <- aggregate(count ~ layer + barcode, layer_counts[layer_counts$area == "A1", ], sum)
profile <- do.call(rbind, lapply(seq_len(nrow(laminar)), function(i) {
  x <- pool[pool$barcode == laminar$gene[i], ]
  data.frame(
    gene  = laminar$gene[i], layer = x$layer, share = x$count / sum(x$count),
    role  = ifelse(x$layer %in% strsplit(laminar$off_target_layers[i], ";")[[1]], "Off-target layer", "Other layer")
  )
}))
blank_pool    <- aggregate(count ~ layer, pool[pool$barcode %in% blanks, ], sum)
blank_profile <- data.frame(layer = blank_pool$layer, share = blank_pool$count / sum(blank_pool$count))
profile$layer       <- factor(profile$layer, levels = layers)
blank_profile$layer <- factor(blank_profile$layer, levels = layers)
ggplot(profile, aes(x = layer, y = share)) +
  geom_col(aes(fill = role)) +
  geom_point(data = blank_profile, size = 1.5) +
  facet_wrap(~ gene, nrow = 2) +
  scale_fill_manual(values = c("Off-target layer" = "red3", "Other layer" = "skyblue3")) +
  labs(
    title = "Where the spots of each laminar gene fall, primary auditory cortex",
    x     = "Cortical layer",
    y     = "Share of the gene's spots",
    fill  = NULL
  ) +
  theme_minimal() + white_bg +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 90, vjust = 0.5, size = 7))
```

![](tutorial_markers_files/figure-html/layer_profiles-1.png)

Some genes behave as the literature says they should, with next to
nothing in their off-target layers (*Fezf2*, for one). Others have spots
spread over the layers almost exactly as the blank spots are, which is
the signature of a count made up of misreads.

## The test

### Fits with scaled true counts

We fit each of the nine data sets with the settings used throughout
these tutorials. True counts are scaled, which is the default, and was
the only option when the test was first run.

``` r

fits_scaled <- lapply(seq_len(nrow(area_runs)), function(i) {
  misread.qc(
    get_STdata(area_runs$area[i], area_runs$mouse[i]), codebook,
    maxHam  = 1,
    weights = list(blank = 10, prior = 0.5, dispersion = 0.5),
    verbose = FALSE
  )
})
```

The following function gathers the estimates from a set of fits into one
table, adding each gene’s count as a multiple of the median blank count
in the same data set. That ratio says how far a gene stands above the
level of the blanks, and will matter below.

``` r

gather_ppv <- function(fits) {
  do.call(rbind, lapply(seq_along(fits), function(i) {
    e      <- fits[[i]]$erctc_plus
    s      <- fits[[i]]$STdata
    is_bl  <- grepl("Blank", s$species)
    data.frame(
      area    = area_runs$area[i], mouse = area_runs$mouse[i], gene = s$species,
      count   = s$count_observed,
      x_blank = s$count_observed / median(s$count_observed[is_bl]),
      ecc     = e$ecc, ehc = e$ehc, PPV = e$PPV
    )
  }))
}
ppv_scaled <- gather_ppv(fits_scaled)
```

### Laminar genes

With eleven genes in nine data sets there are ninety-nine comparisons to
make.

``` r

lam_scaled <- merge(spatial, ppv_scaled)
lam_scaled$level <- ifelse(lam_scaled$x_blank < 3, "Count under 3 times the median blank", "Count at least 3 times the median blank")
ggplot(lam_scaled, aes(x = PPV_spatial, y = PPV, color = level)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_errorbar(aes(xmin = ppv_spatial_lo, xmax = ppv_spatial_hi), orientation = "y", width = 0, alpha = 0.4) +
  geom_point(size = 1.8) +
  scale_color_manual(values = c("Count under 3 times the median blank" = "orange3", "Count at least 3 times the median blank" = "skyblue4")) +
  coord_fixed(ratio = 1, xlim = c(0, 1), ylim = c(0, 1)) + # equal scales on the two axes
  labs(
    title = "Laminar genes: estimated PPV vs the spatial estimate,\nscaled true counts",
    x     = "Spatial estimate of PPV (a lower bound), with 95% interval",
    y     = "PPV estimated by misread.qc",
    color = NULL
  ) +
  theme_minimal() + white_bg +
  theme(legend.position = "bottom", legend.direction = "vertical")
```

![](tutorial_markers_files/figure-html/laminar_scaled-1.png)

``` r

laminar_summary <- function(d) {
  one <- function(x, label) data.frame(
    genes         = label, comparisons = nrow(x),
    spearman      = cor(x$PPV, x$PPV_spatial, method = "spearman"),
    mean_spatial  = mean(x$PPV_spatial),
    mean_estimate = mean(x$PPV),
    below_bound   = sum(x$PPV < x$ppv_spatial_lo)
  )
  rbind(
    one(d, "All"),
    one(d[d$x_blank < 3, ],  "Count under 3 times the median blank"),
    one(d[d$x_blank >= 3, ], "Count at least 3 times the median blank")
  )
}
summary_scaled <- laminar_summary(lam_scaled)
knitr::kable(summary_scaled, digits = 2, col.names = c(
  "Genes", "Comparisons", "Rank correlation", "Mean spatial estimate", "Mean estimated PPV", "Estimates below the spatial interval"
))
```

| Genes | Comparisons | Rank correlation | Mean spatial estimate | Mean estimated PPV | Estimates below the spatial interval |
|:---|---:|---:|---:|---:|---:|
| All | 99 | 0.85 | 0.42 | 0.73 | 2 |
| Count under 3 times the median blank | 45 | 0.89 | 0.20 | 0.58 | 0 |
| Count at least 3 times the median blank | 54 | 0.51 | 0.61 | 0.86 | 2 |

In one respect the estimates do well. They put the genes in nearly the
same order as the spatial estimate does, with a rank correlation of 0.85
over all the comparisons, and almost none fall below the spatial
estimate, which they should not if it’s a lower bound. Recall that
misread.qc worked from total counts alone. That its estimates line up
with where the spots sit in the tissue is evidence that they are
tracking something real.

In another respect they do poorly. The estimates sit well above the
spatial ones, and the gap is widest for the genes with the lowest
counts. Among the comparisons in which the gene’s count is under three
times that of a typical blank, the spatial estimate averages 0.2 and the
estimated PPV 0.58. A gap is to be expected, since the spatial estimate
is a lower bound. A gap of that size, for genes whose spots are spread
over the layers much as blank spots are, is not so easily explained
away. Here are the means by gene:

``` r

by_gene_scaled <- aggregate(cbind(x_blank, PPV_spatial, PPV) ~ gene, lam_scaled, mean)
by_gene_scaled <- by_gene_scaled[order(by_gene_scaled$x_blank), ]
knitr::kable(by_gene_scaled, digits = 2, row.names = FALSE, col.names = c(
  "Gene", "Count, as a multiple of the median blank", "Spatial estimate", "Estimated PPV"
))
```

| Gene | Count, as a multiple of the median blank | Spatial estimate | Estimated PPV |
|:---|---:|---:|---:|
| Foxp2 | 0.74 | 0.00 | 0.38 |
| Unc5d | 1.04 | 0.14 | 0.59 |
| Nxph4 | 1.78 | 0.31 | 0.65 |
| Cplx3 | 1.87 | 0.46 | 0.73 |
| Rspo1 | 2.17 | 0.09 | 0.55 |
| Rorb | 5.83 | 0.30 | 0.77 |
| Cux2 | 6.92 | 0.44 | 0.77 |
| Fezf2 | 8.99 | 0.92 | 0.93 |
| Syt6 | 12.07 | 0.77 | 0.87 |
| Tle4 | 14.97 | 0.53 | 0.91 |
| Nr4a2 | 23.08 | 0.68 | 0.94 |

*Foxp2* is the telling case. It’s among the best-known markers of layer
6, and yet in these runs its count is 0.74 times that of a typical blank
and its spots show no preference for layer 6 at all. Whatever the reason
(one possibility is that its probes did not work in this panel), its
spots look like misreads by every measure available. Its estimated PPV
is 0.38.

### Absent genes

The thirteen absent genes make the same point more directly, as for them
no spatial estimate is needed. The right answer is zero.

``` r

abs_scaled <- ppv_scaled[ppv_scaled$gene %in% absent$gene, ]
by_gene_absent <- aggregate(cbind(x_blank, PPV) ~ gene, abs_scaled, mean)
by_gene_absent$highest <- aggregate(PPV ~ gene, abs_scaled, max)$PPV
by_gene_absent <- by_gene_absent[order(by_gene_absent$x_blank), ]
knitr::kable(by_gene_absent, digits = 2, row.names = FALSE, col.names = c(
  "Gene", "Count, as a multiple of the median blank", "Mean estimated PPV", "Highest estimated PPV"
))
```

| Gene | Count, as a multiple of the median blank | Mean estimated PPV | Highest estimated PPV |
|:---|---:|---:|---:|
| Otx2 | 0.38 | 0.39 | 0.53 |
| Chrna9 | 0.38 | 0.42 | 0.49 |
| Chrng | 0.49 | 0.45 | 0.48 |
| Igfals | 0.65 | 0.43 | 0.51 |
| Nps | 0.75 | 0.39 | 0.44 |
| Adam2 | 0.83 | 0.52 | 0.56 |
| Gbx2 | 1.01 | 0.61 | 0.65 |
| Actl9 | 1.35 | 0.52 | 0.62 |
| Nkx2.1 | 1.60 | 0.62 | 0.68 |
| Prok2 | 1.94 | 0.52 | 0.57 |
| Chrnd | 2.21 | 0.51 | 0.57 |
| Cox7b2 | 2.68 | 0.59 | 0.66 |
| Myl4 | 9.94 | 0.72 | 0.76 |

``` r

cat(
  "Comparisons:", nrow(abs_scaled),
  "\nMean estimated PPV:", round(mean(abs_scaled$PPV), 2),
  "\nEstimates above 0.8:", sum(abs_scaled$PPV > 0.8)
)
```

``` scroll-output
## Comparisons: 117 
## Mean estimated PPV: 0.51 
## Estimates above 0.8: 0
```

Most of these genes have counts at about the level of the blanks, as
genes with no true spots should. Their estimated PPV averages 0.51. As a
ranking, that’s fine: these genes are near the bottom of the panel, and
none of the estimates is above the cutoff of 0.8 used in these
tutorials, so a cutoff would discard them. As a statement about
precision, it’s wrong. It says that about half the spots of a gene which
is not there are real.

## What went wrong

The failure has a simple cause, which is easiest to see in a single
case. Here is *Foxp2* in the first run’s auditory cortex:

``` r

fx1 <- ppv_scaled[ppv_scaled$gene == "Foxp2" & ppv_scaled$area == "A1" & ppv_scaled$mouse == 1, ]
knitr::kable(data.frame(
  quantity = c("Spots observed", "Misreads of other genes the model expects on this barcode", "Hits the model expects (true spots, correctly decoded)", "Total the model expects"),
  spots    = c(fx1$count, fx1$ecc - fx1$ehc, fx1$ehc, fx1$ecc)
), digits = 0, col.names = c("", "Spots"))
```

|                                                           | Spots |
|:----------------------------------------------------------|------:|
| Spots observed                                            |   367 |
| Misreads of other genes the model expects on this barcode |   505 |
| Hits the model expects (true spots, correctly decoded)    |   337 |
| Total the model expects                                   |   842 |

The model expects 505 misreads of other genes to land on this barcode.
That’s more than the 367 spots observed. On the model’s own account of
the misreads, nothing is left over for the gene itself. But the model
also expects 337 hits, and so a total well above what was seen. The hits
come from the true count, and the true count was fixed before the fit
began, at the observed count times a constant. A scaled true count
cannot be zero for a gene with any spots at all, however well misreads
account for them. The model is then left expecting more spots than there
are, and PPV, computed as expected hits over expected total, lands in
the middle of its range.

For a gene with a high count none of this matters, as the misreads are a
small addition to a large number of true spots. It matters for genes
near the level of the blanks, which are exactly the genes a
quality-control method most needs to get right.

Seeing this, the first thing we tried was a patch. Keep the fitted flip
rates, take the misreads the model expects on each barcode, and compute
PPV as one minus those misreads over the *observed* count, which forces
hits and misreads to add up to what was seen. For *Foxp2* this gives
zero, and across the marker genes it closed much of the gap. But it was
a patch on the output of a fit whose flip rates had been estimated under
the very assumption being patched. The better course was to change the
fit.

## Fitted true counts

The change is to stop fixing the true counts in advance. For any flip
rates and correlations the optimizer tries, the true count of each gene
is solved for, as the value at which the gene’s expected count equals
its observed count, or zero if misreads from other genes already cover
it. PPV computed from such a fit is the patched quantity of the last
section, with nothing left to patch. The [second
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.html#true-counts)
has the details. Here we rerun the test with the option switched on:

``` r

fits_fitted <- lapply(seq_len(nrow(area_runs)), function(i) {
  misread.qc(
    get_STdata(area_runs$area[i], area_runs$mouse[i]), codebook,
    maxHam             = 1,
    weights            = list(blank = 10, prior = 0.5, dispersion = 0.5),
    fitted_true_counts = TRUE,
    verbose            = FALSE
  )
})
ppv_fitted <- gather_ppv(fits_fitted)
```

A warning before the results. These marker genes are what prompted the
change, so it would be no surprise if the change improved things for
them, and what follows is not an independent confirmation. It’s a check
that the option does what it was built to do. The independent evidence
is in the [benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.html#scaled-or-fitted-true-counts),
which compares the two options on simulated data they were not designed
around.

``` r

lam_fitted     <- merge(spatial, ppv_fitted)
summary_fitted <- laminar_summary(lam_fitted)
knitr::kable(
  rbind(cbind(true_counts = "scaled", summary_scaled), cbind(true_counts = "fitted", summary_fitted)), digits = 2, row.names = FALSE,
  col.names = c("True counts", "Genes", "Comparisons", "Rank correlation", "Mean spatial estimate", "Mean estimated PPV", "Estimates below the spatial interval")
)
```

| True counts | Genes | Comparisons | Rank correlation | Mean spatial estimate | Mean estimated PPV | Estimates below the spatial interval |
|:---|:---|---:|---:|---:|---:|---:|
| scaled | All | 99 | 0.85 | 0.42 | 0.73 | 2 |
| scaled | Count under 3 times the median blank | 45 | 0.89 | 0.20 | 0.58 | 0 |
| scaled | Count at least 3 times the median blank | 54 | 0.51 | 0.61 | 0.86 | 2 |
| fitted | All | 99 | 0.84 | 0.42 | 0.64 | 4 |
| fitted | Count under 3 times the median blank | 45 | 0.83 | 0.20 | 0.41 | 0 |
| fitted | Count at least 3 times the median blank | 54 | 0.66 | 0.61 | 0.83 | 4 |

``` r

by_gene_fitted <- aggregate(PPV ~ gene, lam_fitted, mean)
by_gene_both   <- merge(by_gene_scaled, by_gene_fitted, by = "gene", suffixes = c("_scaled", "_fitted"))
by_gene_both   <- by_gene_both[order(by_gene_both$x_blank), ]
knitr::kable(by_gene_both, digits = 2, row.names = FALSE, col.names = c(
  "Gene", "Count, as a multiple of the median blank", "Spatial estimate", "Estimated PPV, scaled", "Estimated PPV, fitted"
))
```

| Gene | Count, as a multiple of the median blank | Spatial estimate | Estimated PPV, scaled | Estimated PPV, fitted |
|:---|---:|---:|---:|---:|
| Foxp2 | 0.74 | 0.00 | 0.38 | 0.00 |
| Unc5d | 1.04 | 0.14 | 0.59 | 0.52 |
| Nxph4 | 1.78 | 0.31 | 0.65 | 0.51 |
| Cplx3 | 1.87 | 0.46 | 0.73 | 0.65 |
| Rspo1 | 2.17 | 0.09 | 0.55 | 0.35 |
| Rorb | 5.83 | 0.30 | 0.77 | 0.72 |
| Cux2 | 6.92 | 0.44 | 0.77 | 0.61 |
| Fezf2 | 8.99 | 0.92 | 0.93 | 0.96 |
| Syt6 | 12.07 | 0.77 | 0.87 | 0.84 |
| Tle4 | 14.97 | 0.53 | 0.91 | 0.92 |
| Nr4a2 | 23.08 | 0.68 | 0.94 | 0.93 |

``` r

abs_fitted <- ppv_fitted[ppv_fitted$gene %in% absent$gene, ]
absent_both <- merge(
  by_gene_absent[, c("gene", "x_blank", "PPV")],
  aggregate(PPV ~ gene, abs_fitted, mean), by = "gene", suffixes = c("_scaled", "_fitted")
)
absent_both$zero <- aggregate(PPV ~ gene, abs_fitted, function(x) sum(x == 0))$PPV
absent_both <- absent_both[order(absent_both$x_blank), ]
knitr::kable(absent_both, digits = 2, row.names = FALSE, col.names = c(
  "Gene", "Count, as a multiple of the median blank", "Mean estimated PPV, scaled", "Mean estimated PPV, fitted", "Data sets (of 9) with an estimate of exactly zero"
))
```

| Gene | Count, as a multiple of the median blank | Mean estimated PPV, scaled | Mean estimated PPV, fitted | Data sets (of 9) with an estimate of exactly zero |
|:---|---:|---:|---:|---:|
| Otx2 | 0.38 | 0.39 | 0.12 | 5 |
| Chrna9 | 0.38 | 0.42 | 0.02 | 7 |
| Chrng | 0.49 | 0.45 | 0.00 | 9 |
| Igfals | 0.65 | 0.43 | 0.25 | 2 |
| Nps | 0.75 | 0.39 | 0.05 | 6 |
| Adam2 | 0.83 | 0.52 | 0.10 | 3 |
| Gbx2 | 1.01 | 0.61 | 0.52 | 0 |
| Actl9 | 1.35 | 0.52 | 0.08 | 5 |
| Nkx2.1 | 1.60 | 0.62 | 0.51 | 0 |
| Prok2 | 1.94 | 0.52 | 0.21 | 1 |
| Chrnd | 2.21 | 0.51 | 0.23 | 3 |
| Cox7b2 | 2.68 | 0.59 | 0.28 | 2 |
| Myl4 | 9.94 | 0.72 | 0.55 | 0 |

``` r

cat(
  "Mean estimated PPV, absent genes:  scaled", round(mean(abs_scaled$PPV), 2), " fitted", round(mean(abs_fitted$PPV), 2),
  "\nEstimates of exactly zero:  scaled", sum(abs_scaled$PPV == 0), " fitted", sum(abs_fitted$PPV == 0), " of", nrow(abs_fitted),
  "\nEstimates above 0.8:  scaled", sum(abs_scaled$PPV > 0.8), " fitted", sum(abs_fitted$PPV > 0.8)
)
```

``` scroll-output
## Mean estimated PPV, absent genes:  scaled 0.51  fitted 0.22 
## Estimates of exactly zero:  scaled 0  fitted 43  of 117 
## Estimates above 0.8:  scaled 0  fitted 0
```

Among the laminar comparisons with low counts, the mean estimate falls
from 0.58 to 0.41, against a spatial estimate of 0.2. *Foxp2* goes to 0.
The absent genes fall from a mean of 0.51 to 0.22, with 43 of the 117
estimates at exactly zero.

Not everything improves, and some of what remains is worth looking at
squarely:

- **Rank agreement does not improve.** Over all the laminar comparisons
  the rank correlation with the spatial estimate is 0.84, against 0.85
  before. Among the comparisons with low counts it is 0.83, against
  0.89. Fitted true counts correct the level of the estimates. They do
  not order the genes any better, and among the genes with the fewest
  spots they order them a little less steadily. That fits with the
  caution in the [basic
  demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#fitting-the-true-counts):
  with fitted true counts, the estimate for a gene at the level of the
  blanks hangs on the model’s expected misreads for one barcode.
- **The estimates are still above the spatial ones.** Some of the
  remaining gap is the spatial estimate being a lower bound. Whether all
  of it is, these data cannot say.
- **Some absent genes keep a middling estimate.** With fitted true
  counts, *Gbx2*, *Nkx2.1*, *Myl4* still average above 0.4. There are
  two readings. One is that the model expects too few misreads on those
  barcodes, in which case the estimates are wrong. The other is that
  those spots are not misreads of other genes in the model’s sense: the
  sources for absence are mostly from adult tissue or other
  preparations, these mice were between one and three weeks old, and a
  probe set can bind something other than its target. Bit flips of other
  genes’ transcripts are the only source of false spots the model knows
  about.

## What to take from this

- **Estimated PPV tracks independent biological evidence.** Working from
  total counts alone, misread.qc ordered the marker genes much as the
  positions of their spots in the tissue did. That holds for both ways
  of handling true counts.
- **Scaled true counts overstate the PPV of genes with counts near the
  level of the blanks.** A gene with no real expression comes out at
  about 0.5. A cutoff of 0.8 still removes such genes, so the default is
  serviceable for deciding which genes to keep. The values themselves
  should not be taken at face value for low-count genes.
- **Fitted true counts were built to fix that, and on these genes they
  largely do.** As these are the genes which prompted the change, that’s
  a check, not a confirmation. In the
  [simulations](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.html#scaled-or-fitted-true-counts),
  fitted true counts were the more accurate of the two on most measures,
  though not on every one, which is among the reasons they are offered
  as an option and scaled true counts remain the default.
- **A test like this is worth running on your own data** if your panel
  includes genes with a known and restricted pattern of expression, or
  genes which should be absent from your tissue. It needs nothing beyond
  the position of each spot or cell, and it tests the one thing
  simulations cannot: whether the model’s account of misreads holds for
  a real run.

The limits of the test should be kept in view as well. The spatial
estimate is a lower bound which assumes that a gene’s misreads are
spread over the layers as blank spots are. The layer assigned to a cell
comes from registration to an atlas, and is approximate. Most of the
published sources for the laminar patterns describe adult cortex, not
the developing cortex imaged here. And eleven laminar genes and thirteen
absent ones are a small sample of a panel of 721.
