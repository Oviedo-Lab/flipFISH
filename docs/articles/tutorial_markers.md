# Checking PPV against biology

## Introduction

The [benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md)
tested the estimates of misread.qc against simulated data, for which the
truth is known. It closed on a caveat: a simulation generates false
spots in whatever way its author built it to, and cannot say how false
spots arise in a real MERFISH run. The simulations behind the paper make
the same point with more force. Where data were simulated as the model
assumes, estimated PPV separated good low-count genes from bad ones
almost perfectly. Where background was simulated in a way the model
doesn’t describe, it still did so, less sharply. Where a whole decoder
and filter were simulated, it did poorly. Which of these a real run
resembles is the question that matters, and no simulation can answer it.

This tutorial describes a check which uses real data. It’s a weaker test
than a simulation, as nothing in a real run comes labelled with its true
precision. But it draws on information which misread.qc never sees: what
is known about where genes are expressed.

Two things should be said at the start. First, the rule by which the
main result is read was fixed before any of the fits below was made, and
the result came out *indeterminate*. We report it as it fell out.
Second, an earlier version of this check, run when misread.qc had
neither background nor fitted true counts, is what showed that scaled
true counts fail for genes which are not expressed. That history is told
briefly [at the end](#history).

## The idea

misread.qc is given one number per barcode, its total count, along with
the codebook. It knows nothing of where in the tissue the spots were
found. The data used in these tutorials come from slices of mouse brain
which take in the cortex, and a good deal is known about where in the
cortex, and where in the brain at large, particular genes are expressed.
That knowledge can be turned into a check in two ways.

- **Genes which should not be there at all.** A large panel may include
  genes which are not expressed in the tissue imaged. Every spot decoded
  as one of these is false, a misread or background, and its PPV ought
  to be estimated at close to zero.
- **Genes confined to certain layers of the cortex.** The mammalian
  cortex is built in layers, and some genes are expressed in some layers
  and hardly at all in others. A spot decoded as such a gene but found
  in a layer where the gene is not expressed is, in all likelihood,
  false. The more of a gene’s spots turn up in the wrong layers, the
  lower its precision must be.

## The data

The five MERFISH runs behind the demo data were registered to the [Allen
mouse brain atlas](https://atlas.brain-map.org/), which assigns each
cell in the cortex to an area and a layer. We use two cortical areas,
the primary auditory cortex (A1) and the primary somatosensory cortex
(SSp). Each of the two was registered on its own, with a separate fit of
the atlas to the slice for each area, in place of a single registration
of the whole slice. That keeps the distortion of the layers within each
area to a minimum, which matters here, as the laminar part of the check
turns on the layer each cell is assigned to. The summary statistics for
the cells of A1 ship with the package and were used in the last two
tutorials. The somatosensory area was captured in four of the five runs.
The files loaded below, which hold the counts by layer, the summary
statistics for SSp, and the list of marker genes, are not part of the
installed package. They sit alongside the source of this tutorial, in
the folder vignettes/articles/marker_data of the package’s repository.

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

The list of marker genes was put together in stages, and it’s worth
being plain about who did what. First, we had Claude (the AI model which
also drafted these tutorials) draw up, from memory, a list of genes in
the panel with well-known expression patterns. That gave forty-two
candidates. Second, we had Claude search the literature for a published
source for each candidate. A gene was dropped if no source could be
found for the pattern claimed for it, or if a source contradicted that
pattern, and the layers claimed for several of the genes which stayed
were revised to match what the sources said. Sixteen candidates were
dropped at this step. Third, we checked the list which remained by hand.
Fourth, in December 2026, the genes taken to be absent were graded by
the strength of the evidence for their absence, and Claude surveyed the
rest of the panel for further genes absent from the brain, which added
one (*Atp6v1g3*). The list, the grades, and the rule below were settled
before any of the fits in this tutorial was made.

``` r

markers <- read.csv("marker_data/marker_list.csv")
laminar <- markers[markers$group == "laminar", ]
absent  <- markers[markers$absent_set != "", ]
absent$absent_set <- factor(absent$absent_set, levels = c("primary", "secondary", "location_only"))
absent  <- absent[order(absent$absent_set), ]
knitr::kable(
  absent[, c("gene", "absent_set", "citation")], row.names = FALSE,
  col.names = c("Gene", "Set", "Source")
)
```

| Gene     | Set           | Source                                         |
|:---------|:--------------|:-----------------------------------------------|
| Adam2    | primary       | Choi et al. 2013, Mol Biol Rep 40:787          |
| Actl9    | primary       | Liu et al. 2026, Asian J Androl 28:871         |
| Cox7b2   | primary       | Akter et al. 2021, Sci Rep 11:15438            |
| Chrna9   | primary       | Morley et al. 2018, Front Cell Neurosci 12:104 |
| Igfals   | primary       | Kim et al. 2006, J Endocrinol 189:583          |
| Atp6v1g3 | primary       | Kawamura et al. 2015, Sci Rep 5:14027          |
| Gbx2     | secondary     | Hevner et al. 2002, J Comp Neurol 447:8        |
| Otx2     | secondary     | Spatazza et al. 2013, Cell Rep 3:1815          |
| Nkx2.1   | secondary     | Nobrega-Pereira et al. 2008, Neuron 59:733     |
| Nps      | secondary     | Clark et al. 2011, J Comp Neurol 519:1867      |
| Prok2    | location_only | Cheng et al. 2006, J Comp Neurol 498:796       |
| Chrnd    | location_only | Simon & Burden 1993, Mol Cell Biol 13:5133     |
| Chrng    | location_only | Mileo et al. 1995, PNAS 92:2686                |
| Myl4     | location_only | Barton et al. 1988, J Biol Chem 263:12669      |

Fourteen genes are taken to be absent, in three sets:

- **Primary** (six genes). A published source states, on direct
  evidence, that the gene is not expressed in the brain. This set alone
  carries the reading of the result.
- **Secondary** (four genes). A source makes such a statement for the
  cortex, but not for the brain as a whole. These genes are expressed
  elsewhere in the brain.
- **Location only** (four genes). The sources say where the gene is
  expressed (testis, muscle, and so on) without saying in so many words
  that it’s absent elsewhere. This is weaker evidence.

A caution applies to all three. The sources are, for the most part,
about adult tissue, and often about other species or preparations. The
mice imaged here were between one and three weeks old. We do not treat
the sources as ground truth for this tissue, which is one reason the
result is read as a check and not as a test with a right answer for each
gene. The full list, with the evidence and the caveats for each gene, is
in the file loaded above. (Its two remaining genes, *Gad1* and *Mbp*,
are expressed in every layer and were kept only as a comparison.)

``` r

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
is the weaker, and the full list notes it under each gene’s caveats.
Layers in which a source reports some expression, or about which the
sources disagree, are left out of both columns.

## A spatial estimate of PPV

For a laminar gene, the layers give a rough estimate of precision which
owes nothing to flip rates. Suppose a gene is truly expressed only
outside its off-target layers. Then every one of its spots in the
off-target layers is false (a misread or background). That alone doesn’t
give the gene’s total number of false spots, as false spots land in the
other layers too. But the blanks say how false spots are spread over the
layers, since every blank spot is false. If a share t\_{\mathrm{off}} of
all blank spots falls in the gene’s off-target layers, then the gene’s
false spots in those layers should be about that share of all its false
spots. Writing f\_{\mathrm{off}} for the share of the gene’s own spots
which fall in its off-target layers, the share of its spots which are
false is f\_{\mathrm{off}}/t\_{\mathrm{off}}, and
\mathrm{PPV}\_{\mathrm{spatial}} = 1 -
\frac{f\_{\mathrm{off}}}{t\_{\mathrm{off}}} A gene none of whose spots
are in its off-target layers gets an estimate of one. A gene whose spots
are spread over the layers just as the blank spots are gets an estimate
of zero.

Two assumptions are built in. One is that a gene’s false spots are
spread over the layers as blank spots are. The other is that the gene
has no real expression at all in its off-target layers.

The second assumption can fail in only one direction, and that makes
\mathrm{PPV}\_{\mathrm{spatial}} a *lower bound* on the gene’s PPV. To
see why, let u be the share of the gene’s spots which are false, so that
its PPV is 1-u, and let e be the share of its spots which are real and
yet lie in its off-target layers. The spots found in the off-target
layers are then of two kinds: false spots which happened to land there,
which under the first assumption are a share u\\t\_{\mathrm{off}} of the
gene’s spots, and real ones. So f\_{\mathrm{off}} =
u\\t\_{\mathrm{off}} + e Dividing through by t\_{\mathrm{off}} and
subtracting from one: \mathrm{PPV}\_{\mathrm{spatial}} = 1 - u -
\frac{e}{t\_{\mathrm{off}}} = \mathrm{PPV} - \frac{e}{t\_{\mathrm{off}}}
If the gene truly has no expression in its off-target layers, then e=0
and the spatial estimate equals the gene’s PPV. If it has some, then
e\>0 and the spatial estimate falls short of the gene’s PPV, because
real spots are being counted as false. It cannot come out above. (This
is so as long as the first assumption holds. If a gene’s false spots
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
the signature of a count made up of false spots.

## The rule, fixed in advance

What should the estimates for absent genes look like? The paper’s
simulations give an answer which depends on how the data arose. In the
simulations where the data were produced as the model assumes, every
absent gene was given a PPV below one half. In the two harder ones, the
estimates for absent genes were higher, and rose with the gene’s count:
one in which background was simulated from a description of real
background instead of from the model (call it G2, as the paper does),
and one in which a whole decoder and filter were simulated (G3). On G2
the method’s estimates for low-count genes were sound. On G3 they were
not.

So real absent genes can be used to place real data against the
simulations. The rule we fixed was this:

1.  Fit each of the nine data sets with the settings used throughout
    these tutorials.
2.  Score an absent gene in a data set only if its count there is at
    most four times that of the median blank. (A gene with a higher
    count is not behaving like an absent gene, whatever the sources
    say.)
3.  Take the mean estimated PPV over the scored values of the primary
    set.
4.  Compare it with the range within which that mean should fall under
    G2, and under G3, for simulated absent genes with the same counts
    relative to the blanks. The ranges were computed two ways,
    resampling whole genes and resampling single values.
5.  Read the result as follows. A mean *above* G3’s range counts against
    the method. A mean inside one range and outside the other places the
    real data with that simulation. A mean inside both ranges, or
    between them, is indeterminate.

The ranges overlap, which we knew before fitting, so an indeterminate
result was possible from the start. They are taken from the paper’s
analysis and written in here:

``` r

ranges <- data.frame(
  unit    = c("Genes", "Single values"),
  G2_low  = c(0.008, 0.083), G2_high = c(0.255, 0.166),
  G3_low  = c(0.037, 0.148), G3_high = c(0.382, 0.263)
)
knitr::kable(ranges, col.names = c("Unit of resampling", "G2, lower", "G2, upper", "G3, lower", "G3, upper"))
```

| Unit of resampling | G2, lower | G2, upper | G3, lower | G3, upper |
|:-------------------|----------:|----------:|----------:|----------:|
| Genes              |     0.008 |     0.255 |     0.037 |     0.382 |
| Single values      |     0.083 |     0.166 |     0.148 |     0.263 |

For the laminar genes there is no rule. Their comparison with the
spatial estimate is reported as a description.

## The fits

``` r

bit_org <- read.csv(system.file("extdata", "bit_organization.csv", package = "flipFISH"))
bit_org <- bit_org[order(bit_org$bitNumber), ]
fits <- lapply(seq_len(nrow(area_runs)), function(i) {
  misread.qc(
    get_STdata(area_runs$area[i], area_runs$mouse[i]), codebook,
    bit_org = bit_org,
    maxHam  = 1,
    weights = list(blank = 10, prior = 0.5, dispersion = 0.5),
    verbose = FALSE
  )
})
```

The following function gathers the estimates from a set of fits into one
table, adding each gene’s count as a multiple of the median blank count
in the same data set. That ratio says how far a gene stands above the
level of the blanks.

``` r

gather_ppv <- function(fits) {
  do.call(rbind, lapply(seq_along(fits), function(i) {
    e      <- fits[[i]]$erctc_plus
    s      <- fits[[i]]$STdata
    b      <- fits[[i]]$background[rownames(e), ]
    is_bl  <- grepl("Blank", s$species)
    data.frame(
      area    = area_runs$area[i], mouse = area_runs$mouse[i], gene = s$species,
      count   = s$count_observed,
      x_blank = s$count_observed / median(s$count_observed[is_bl]),
      ecc     = e$ecc, ehc = e$ehc, ebc = b$ebc, PPV = e$PPV
    )
  }))
}
ppv <- gather_ppv(fits)
```

## Absent genes

``` r

abs_ppv        <- merge(ppv, absent[, c("gene", "absent_set")])
abs_ppv$scored <- abs_ppv$x_blank <= 4
by_gene <- do.call(rbind, lapply(split(abs_ppv, abs_ppv$gene), function(x) data.frame(
  set = x$absent_set[1], gene = x$gene[1], x_blank = mean(x$x_blank), PPV = mean(x$PPV),
  below_half = sum(x$PPV < 0.5), zero = sum(x$PPV == 0), scored = sum(x$scored)
)))
by_gene <- by_gene[order(by_gene$set, by_gene$x_blank), ]
knitr::kable(by_gene, digits = 2, row.names = FALSE, col.names = c(
  "Set", "Gene", "Count, as a multiple of the median blank", "Mean estimated PPV", "Data sets (of 9) with an estimate below 0.5", "Data sets with an estimate of exactly zero", "Data sets scored"
))
```

| Set | Gene | Count, as a multiple of the median blank | Mean estimated PPV | Data sets (of 9) with an estimate below 0.5 | Data sets with an estimate of exactly zero | Data sets scored |
|:---|:---|---:|---:|---:|---:|---:|
| primary | Chrna9 | 0.38 | 0.00 | 9 | 9 | 9 |
| primary | Igfals | 0.65 | 0.17 | 9 | 2 | 9 |
| primary | Atp6v1g3 | 0.71 | 0.01 | 9 | 8 | 9 |
| primary | Adam2 | 0.83 | 0.10 | 9 | 0 | 9 |
| primary | Actl9 | 1.35 | 0.25 | 9 | 0 | 9 |
| primary | Cox7b2 | 2.68 | 0.42 | 5 | 1 | 9 |
| secondary | Otx2 | 0.38 | 0.02 | 9 | 7 | 9 |
| secondary | Nps | 0.75 | 0.01 | 9 | 8 | 9 |
| secondary | Gbx2 | 1.01 | 0.33 | 9 | 0 | 9 |
| secondary | Nkx2.1 | 1.60 | 0.46 | 7 | 0 | 9 |
| location_only | Chrng | 0.49 | 0.00 | 9 | 9 | 9 |
| location_only | Prok2 | 1.94 | 0.23 | 9 | 0 | 9 |
| location_only | Chrnd | 2.21 | 0.28 | 8 | 2 | 9 |
| location_only | Myl4 | 9.94 | 0.66 | 0 | 0 | 0 |

``` r

abs_ppv$gene <- factor(abs_ppv$gene, levels = rev(by_gene$gene))
ggplot(abs_ppv, aes(x = PPV, y = gene, color = area, shape = scored)) +
  geom_vline(xintercept = c(0.5, 0.8), linetype = "dashed") +
  geom_point(size = 2, alpha = 0.7, position = position_jitter(height = 0.15, width = 0, seed = 1)) +
  facet_grid(absent_set ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = c(A1 = "skyblue4", SSp = "orange3")) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1), labels = c("TRUE" = "Scored", "FALSE" = "Count above 4 times the median blank")) +
  xlim(0, 1) +
  labs(
    title = "Estimated PPV of genes taken to be absent, by data set",
    x     = "PPV estimated by misread.qc (dashed lines: 0.5 and 0.8)",
    y     = NULL, color = "Area", shape = NULL
  ) +
  theme_minimal() + white_bg +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![](tutorial_markers_files/figure-html/absent_plot-1.png)

Now the rule:

``` r

set_summary <- do.call(rbind, lapply(levels(abs_ppv$absent_set), function(s) {
  x <- abs_ppv[abs_ppv$absent_set == s & abs_ppv$scored, ]
  data.frame(set = s, values = nrow(x), mean_PPV = mean(x$PPV), below_half = mean(x$PPV < 0.5), zero = sum(x$PPV == 0), kept = sum(x$PPV >= 0.8))
}))
knitr::kable(set_summary, digits = 3, col.names = c(
  "Set", "Scored values", "Mean estimated PPV", "Share below 0.5", "Exactly zero", "At or above 0.8"
))
```

| Set | Scored values | Mean estimated PPV | Share below 0.5 | Exactly zero | At or above 0.8 |
|:---|---:|---:|---:|---:|---:|
| primary | 54 | 0.158 | 0.926 | 20 | 0 |
| secondary | 36 | 0.206 | 0.944 | 15 | 0 |
| location_only | 27 | 0.170 | 0.963 | 11 | 0 |

``` r

primary_mean <- set_summary$mean_PPV[set_summary$set == "primary"]
reading <- sapply(seq_len(nrow(ranges)), function(i) {
  in_G2 <- primary_mean >= ranges$G2_low[i] & primary_mean <= ranges$G2_high[i]
  in_G3 <- primary_mean >= ranges$G3_low[i] & primary_mean <= ranges$G3_high[i]
  if (primary_mean > ranges$G3_high[i]) "above G3's range: against the method"
  else if (in_G2 && !in_G3) "with G2"
  else if (in_G3 && !in_G2) "with G3"
  else "indeterminate"
})
cat(paste0("Primary set, mean estimated PPV ", round(primary_mean, 3), "; reading with ", tolower(ranges$unit), " as the unit: ", reading, collapse = "\n"))
```

``` scroll-output
## Primary set, mean estimated PPV 0.158; reading with genes as the unit: indeterminate
## Primary set, mean estimated PPV 0.158; reading with single values as the unit: indeterminate
```

The mean for the primary set is 0.158, and the reading is indeterminate
whichever unit is used. It’s not above G3’s range, so by the rule the
result doesn’t count against the method. And it doesn’t place these data
with G2, where the method’s estimates for low-count genes were sound, or
with G3, where they weren’t. That is a disappointing answer, and it’s
the answer.

Described without the rule, the estimates are mostly low. Of the 54
scored values in the primary set, 93% are below one half and 20 are
exactly zero. (For genes with these counts, G2 would give about 94%
below one half and G3 about 81%.) No gene in any of the three sets has
an estimate of 0.8 or more in any data set, so a cutoff of 0.8 would
discard them all. The exceptions to “low” are the genes with the highest
counts: *Cox7b2* (2.7 times the median blank; mean estimate 0.42),
*Nkx2.1* (1.6 times the median blank; mean estimate 0.46), *Myl4* (9.9
times the median blank; mean estimate 0.66). For these there are two
readings. One is that the model expects too few false spots on those
barcodes, in which case the estimates are wrong. The other is that the
premise is wrong, and the gene has some spots of its own in this tissue:
the sources are mostly about adult tissue, and a probe set can bind
something other than its target. These data cannot say which.

## Laminar genes

With eleven genes in nine data sets there are ninety-nine comparisons to
make.

``` r

lam <- merge(spatial, ppv)
lam$level <- ifelse(lam$x_blank < 3, "Count under 3 times the median blank", "Count at least 3 times the median blank")
ggplot(lam, aes(x = PPV_spatial, y = PPV, color = level)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_errorbar(aes(xmin = ppv_spatial_lo, xmax = ppv_spatial_hi), orientation = "y", width = 0, alpha = 0.4) +
  geom_point(size = 1.8) +
  scale_color_manual(values = c("Count under 3 times the median blank" = "orange3", "Count at least 3 times the median blank" = "skyblue4")) +
  coord_fixed(ratio = 1, xlim = c(0, 1), ylim = c(0, 1)) + # equal scales on the two axes
  labs(
    title = "Laminar genes: estimated PPV vs the spatial estimate",
    x     = "Spatial estimate of PPV (a lower bound), with 95% interval",
    y     = "PPV estimated by misread.qc",
    color = NULL
  ) +
  theme_minimal() + white_bg +
  theme(legend.position = "bottom", legend.direction = "vertical")
```

![](tutorial_markers_files/figure-html/laminar_plot-1.png)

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
ls <- laminar_summary(lam)
knitr::kable(ls, digits = 2, col.names = c(
  "Genes", "Comparisons", "Rank correlation", "Mean spatial estimate", "Mean estimated PPV", "Estimates below the spatial interval"
))
```

| Genes | Comparisons | Rank correlation | Mean spatial estimate | Mean estimated PPV | Estimates below the spatial interval |
|:---|---:|---:|---:|---:|---:|
| All | 99 | 0.88 | 0.42 | 0.65 | 0 |
| Count under 3 times the median blank | 45 | 0.80 | 0.20 | 0.39 | 0 |
| Count at least 3 times the median blank | 54 | 0.72 | 0.61 | 0.87 | 0 |

The estimates put the genes in nearly the same order as the spatial
estimate does, with a rank correlation of 0.88 over all the comparisons,
and none falls below the interval of the spatial estimate, which they
should not if it’s a lower bound. Recall that misread.qc worked from
total counts alone. That its estimates line up with where the spots sit
in the tissue is evidence that they are tracking something real. In the
13 comparisons where the spatial estimate is, on its own, confidently at
least 0.8 (the lower end of its interval is 0.8 or more), misread.qc
gives at least 0.8 in 13.

The estimates do sit above the spatial ones, and the gap is widest for
the genes with the lowest counts. Among the comparisons in which the
gene’s count is under three times that of a typical blank, the spatial
estimate averages 0.2 and the estimated PPV 0.39. Some gap is to be
expected, since the spatial estimate is a lower bound. How much of this
one is error in the estimates can’t be told from these data, though the
simulations give reason to think some of it is: on G2 and G3 the
estimates for low-count genes ran high. Here are the means by gene:

``` r

knitr::kable(by_gene_l, digits = 2, row.names = FALSE, col.names = c(
  "Gene", "Count, as a multiple of the median blank", "Spatial estimate", "Estimated PPV"
))
```

| Gene | Count, as a multiple of the median blank | Spatial estimate | Estimated PPV |
|:---|---:|---:|---:|
| Foxp2 | 0.74 | 0.00 | 0.00 |
| Unc5d | 1.04 | 0.14 | 0.25 |
| Nxph4 | 1.78 | 0.31 | 0.57 |
| Cplx3 | 1.87 | 0.46 | 0.66 |
| Rspo1 | 2.17 | 0.09 | 0.46 |
| Rorb | 5.83 | 0.30 | 0.76 |
| Cux2 | 6.92 | 0.44 | 0.82 |
| Fezf2 | 8.99 | 0.92 | 0.96 |
| Syt6 | 12.07 | 0.77 | 0.89 |
| Tle4 | 14.97 | 0.53 | 0.90 |
| Nr4a2 | 23.08 | 0.68 | 0.92 |

*Foxp2* is the telling case, and one where the two estimates agree. It’s
among the best-known markers of layer 6, and yet in these runs its count
is 0.74 times that of a typical blank and its spots show no preference
for layer 6 at all. Whatever the reason (one possibility is that its
probes did not work in this panel), its spots look false by every
measure available. Its estimated PPV is 0. Here is why, in the first
run’s auditory cortex:

``` r

fx1 <- ppv[ppv$gene == "Foxp2" & ppv$area == "A1" & ppv$mouse == 1, ]
knitr::kable(data.frame(
  quantity = c("Spots observed", "Background the model expects on this barcode", "Misreads of other genes the model expects on this barcode", "Hits the model expects (true spots, correctly decoded)"),
  spots    = c(fx1$count, fx1$ebc, fx1$ecc - fx1$ehc - fx1$ebc, fx1$ehc)
), digits = 0, col.names = c("", "Spots"))
```

|                                                           | Spots |
|:----------------------------------------------------------|------:|
| Spots observed                                            |   367 |
| Background the model expects on this barcode              |   251 |
| Misreads of other genes the model expects on this barcode |   354 |
| Hits the model expects (true spots, correctly decoded)    |     0 |

The background and misreads which the model expects on this barcode come
to more than the spots observed. On the model’s own account of false
spots, nothing is left over for the gene itself, so its true count is
zero and so are its expected hits.

## History: how this check changed the package

The first version of this check was run in early December 2026, when
misread.qc had no background and took the true count of every gene to be
proportional to its observed count (what are now called *scaled* true
counts, then the only option). It came out well in one respect and badly
in another. The estimates ordered the laminar genes much as their
spatial estimates did. But genes which are not expressed in the tissue
were given a PPV of about one half, and *Foxp2* about 0.4.

The cause was the scaling. The true count of a gene was fixed before the
fit began, at its observed count times a constant, so it could not be
zero for a gene with any spots at all, however well false spots
accounted for them. The model was left expecting hits for a gene which
had none, and PPV, computed as expected hits over expected total, landed
in the middle of its range. For a gene with a high count none of this
matters. It matters for genes near the level of the blanks, which are
exactly the genes a quality-control method most needs to get right.
Fitted true counts were written in response, and are now the default
(the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#fitting-the-true-counts)
has the rest of that story, and the [second
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_methods.html#true-counts)
the math).

The same failure can still be seen by asking for scaled true counts,
though it’s milder now that background is subtracted before scaling:

``` r

fits_scaled <- lapply(seq_len(nrow(area_runs)), function(i) {
  misread.qc(
    get_STdata(area_runs$area[i], area_runs$mouse[i]), codebook,
    bit_org            = bit_org,
    maxHam             = 1,
    weights            = list(blank = 10, prior = 0.5, dispersion = 0.5),
    fitted_true_counts = FALSE,
    verbose            = FALSE
  )
})
ppv_scaled <- gather_ppv(fits_scaled)
abs_scaled <- merge(ppv_scaled, absent[, c("gene", "absent_set")])
abs_scaled <- abs_scaled[abs_scaled$x_blank <= 4, ]
fx_scaled  <- mean(ppv_scaled$PPV[ppv_scaled$gene == "Foxp2"])
both <- data.frame(
  true_counts = c("Fitted (default)", "Scaled"),
  primary     = c(mean(abs_ppv$PPV[abs_ppv$scored & abs_ppv$absent_set == "primary"]), mean(abs_scaled$PPV[abs_scaled$absent_set == "primary"])),
  all_sets    = c(mean(abs_ppv$PPV[abs_ppv$scored]), mean(abs_scaled$PPV)),
  zero        = c(sum(abs_ppv$PPV[abs_ppv$scored] == 0), sum(abs_scaled$PPV == 0)),
  Foxp2       = c(fx$PPV, fx_scaled)
)
knitr::kable(both, digits = 2, col.names = c(
  "True counts", "Mean estimated PPV, primary set", "Mean estimated PPV, all scored absent genes", "Estimates of exactly zero", "Mean estimated PPV, Foxp2"
))
```

| True counts | Mean estimated PPV, primary set | Mean estimated PPV, all scored absent genes | Estimates of exactly zero | Mean estimated PPV, Foxp2 |
|:---|---:|---:|---:|---:|
| Fitted (default) | 0.16 | 0.18 | 46 | 0.00 |
| Scaled | 0.38 | 0.37 | 2 | 0.12 |

These marker genes are what prompted fitted true counts, so that the
fitted estimates are lower for them is a check that the option does what
it was built to do, and no more. The evidence that it’s the better
option comes from simulations it was not designed around.

## What to take from this

- **Estimated PPV tracks independent biological evidence.** Working from
  total counts alone, misread.qc ordered the laminar genes much as the
  positions of their spots in the tissue did, and where the spatial
  evidence was strong enough to say a gene was precisely decoded,
  misread.qc agreed.
- **Genes which should be absent were given low estimates, for the most
  part, and none passed a cutoff of 0.8.** The ones with the highest
  counts kept middling estimates.
- **The check could not tell which simulation real data resemble.** The
  result was inside the ranges of both the simulation on which the
  method did well and the one on which it did poorly. So it’s not
  evidence against the method, and it’s not the independent confirmation
  one would want either.
- **A check like this is worth running on your own data** if your panel
  includes genes with a known and restricted pattern of expression, or
  genes which should be absent from your tissue. It needs nothing beyond
  the position of each spot or cell.

The limits of the check should be kept in view as well. The spatial
estimate is a lower bound which assumes that a gene’s false spots are
spread over the layers as blank spots are. The layer assigned to a cell
comes from registration to an atlas, and is approximate. Most of the
published sources describe adult tissue, not the developing cortex
imaged here. The ranges used by the rule come from simulations of our
own making, one of which missed its targets for resembling real data.
And eleven laminar genes and fourteen absent ones are a small sample of
a panel of 721.
