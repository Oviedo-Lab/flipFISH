# Simulation versus conditional probabilities

## Introduction

flipFISH has two functions for estimating the precision (positive
predictive value, PPV) of barcode decoding in a MERFISH run. Both take
the same input, the codebook and per-barcode summary statistics, and
both return the same kind of output, estimated bit-flip rates and
correlations along with the read, corrected, and hit counts they imply
for each barcode. (See the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.md) for an
introduction to these terms.) But they arrive there by entirely
different mathematics:

- misread.qc.DG *simulates* the decoding of individual spots. The
  luminance of each bit of each spot is drawn from a correlated Gaussian
  distribution and thresholded (“dichotomized”) into a 1 or a 0, the
  resulting reads are decoded, and the decoded spots are counted. Flip
  rates and correlations are found by trial and error, with a Markov
  chain Monte Carlo search.
- misread.qc *computes* the expected counts. It writes the probability
  of each possible pattern of bit flips as a product of conditional
  probabilities, sums those probabilities over every way a spot of one
  barcode could end up decoded as another, and finds flip rates and
  correlations by gradient descent on the result.

This tutorial reviews the math behind each method, shows the pieces at
work in code, checks numerically where the two agree and where they come
apart, and benchmarks their run time and memory use.

## Common ground

Both methods start from the same picture. A codebook \mathcal{C} is an
n\times m matrix of ones and zeros, with one row for each of n barcodes
and one column for each of m bits. A spot is a molecule with some true
barcode b=\langle b_1,\ldots,b_m\rangle from \mathcal{C}, which is
*read* as a series of bits r=\langle r_1,\ldots,r_m\rangle. Bit j has
*flipped* if r_j\neq b_j. Two rates describe how often that happens for
bit j: f^{\downarrow}\_j = \mathrm{P}(r_j = 0\mid b_j = 1)
f^{\uparrow}\_j = \mathrm{P}(r_j = 1\mid b_j = 0) the rate of
1\rightarrow 0 flips and the rate of 0\rightarrow 1 flips. (In the
package’s output these are named rate10_bitj and rate01_bitj.) Flips of
different bits need not be independent, and each method has a set of
pairwise *bit-flip correlations* to capture this, two for each pair of
bits j\>k: one, c^{1}\_{jk}, which applies to barcodes with b_j=1, and
another, c^{0}\_{jk}, which applies to barcodes with b_j=0. That makes
2m flip rates and m(m-1) correlations, for m(m+1) parameters in all. As
we’ll see, the two methods mean somewhat different things by
“correlation”.

A read r is then *decoded*. The spot is labelled with the barcode
nearest to r, provided that barcode is within maxHam bit flips of r and
no other barcode is just as near; otherwise it’s thrown out. Each spot
can thus contribute to up to three counts: the *read count* k_r(b) of
spots read as exactly b, the *corrected count* k_c(b) of spots labelled
b after decoding, and the *hit count* k_h(b) of spots labelled b whose
true barcode is b. The quantity we’re after is \mathrm{PPV}(b) =
\frac{k_h(b)}{k_c(b)} The corrected count is observed. The hit count is
not, which is why a model is needed.

Both methods also share a piece of bookkeeping: a table listing every
possible read which the decoder would correct, and the barcode it would
be corrected to. Building this table is the first thing either function
does.

## The dichotomized Gaussian method

### Spots as thresholded Gaussians

The dichotomized Gaussian (DG) method models the read of a spot as
what’s left after thresholding a continuous, noisy luminance signal. For
a spot with true barcode b, draw a vector z=\langle
z_1,\ldots,z_m\rangle from a multivariate normal distribution with mean
zero, unit variances, and some correlation matrix \Sigma_b. Bit j is
read as 1 if and only if z_j exceeds a threshold: r_j = \begin{cases} 1
& \text{if } z_j \> \tau_j(b) \\ 0 & \text{otherwise} \end{cases} The
thresholds are set so that each bit flips at the desired rate. If \Phi
is the standard normal cumulative distribution function, then: \tau_j(b)
= \begin{cases} \Phi^{-1}(f^{\downarrow}\_j) & \text{if } b_j = 1 \\
\Phi^{-1}(1 - f^{\uparrow}\_j) & \text{if } b_j = 0 \end{cases} When
b_j=1, the bit is read as 0 (a flip) just in case z_j\leq\tau_j, which
happens with probability \Phi(\tau_j)=f^{\downarrow}\_j. When b_j=0, the
bit is read as 1 (a flip) just in case z_j\>\tau_j, which happens with
probability 1-\Phi(\tau_j)=f^{\uparrow}\_j.

Let’s check that this works, for a single bit which is truly 1 and
should flip to 0 at a rate of 0.08:

``` r

set.seed(123)
f10 <- 0.08           # desired 1>0 flip rate
tau <- qnorm(f10)     # threshold for a bit which is truly 1
z   <- rnorm(1e6)     # a million spots
r   <- as.integer(z > tau)
cat("Threshold:", round(tau, 3), "\nSimulated 1>0 flip rate:", mean(r == 0))
```

``` scroll-output
## Threshold: -1.405 
## Simulated 1>0 flip rate: 0.079854
```

### Correlated bits

Correlations between bits come from the correlation matrix \Sigma_b of
the Gaussian. There is a subtlety here. The correlation between two
Gaussian variables is not the correlation between the two binary
variables which result from thresholding them. Thresholding always
weakens a correlation, and by an amount which depends on where the
thresholds sit.

The DG method takes its correlation parameters to describe the binary
reads, since those are what’s observed. So, for each pair of bits j\>k,
it must work backwards from the desired correlation between the reads
r_j and r_k to the Gaussian correlation \rho\_{jk} which will produce
it. Call the desired correlation c\_{jk} (it is c^{1}\_{jk} if b_j=1 and
c^{0}\_{jk} if b_j=0). The derivation takes three steps.

First, the correlation between any two variables is their covariance
divided by the product of their standard deviations:
\mathrm{cor}(r_j,r_k) =
\frac{\mathrm{cov}(r_j,r_k)}{\mathrm{sd}(r_j)\\\mathrm{sd}(r_k)}

Second, for binary variables both parts of this fraction are simple. Let
p_j=\mathrm{P}(r_j=1)=1-\Phi(\tau_j) be the probability that bit j is
read as 1. A variable which is 1 with probability p and 0 otherwise has
mean p and variance p(1-p), so \mathrm{sd}(r_j)=\sqrt{p_j(1-p_j)}. As
for the covariance, the product r_jr_k is 1 only when both reads are 1,
so its mean is the probability of that happening, and:
\mathrm{cov}(r_j,r_k) = \mathrm{E}\[r_jr_k\] -
\mathrm{E}\[r_j\]\\\mathrm{E}\[r_k\] = \mathrm{P}(r_j=1,r_k=1) - p_jp_k

Third, both reads are 1 just in case both Gaussians exceed their
thresholds. Write \Phi_2^{+}(\tau_j,\tau_k;\rho) for the probability
that two standard normal variables with correlation \rho exceed \tau_j
and \tau_k, respectively. This is the only place where the Gaussian
correlation enters. Setting the correlation between the reads equal to
the desired value c\_{jk}, and multiplying both sides by the two
standard deviations, gives the equation which \rho\_{jk} must solve:
\Phi_2^{+}(\tau_j,\tau_k;\rho\_{jk}) - p_jp_k =
c\_{jk}\sqrt{p_j(1-p_j)}\sqrt{p_k(1-p_k)\vphantom{p_j}} The left side is
the covariance between the reads which a Gaussian correlation of
\rho\_{jk} produces, and the right side is the covariance wanted.
Everything in the equation is known except \rho\_{jk}. There is no
closed-form solution, but the left side rises steadily with \rho\_{jk}
(the more strongly two Gaussians are correlated, the more often they
exceed their thresholds together), so a solution, if there is one, is
unique, and can be found by bisection. flipFISH starts with the interval
from -0.999 to 0.999 and halves it repeatedly, each time keeping the
half in which the two sides cross.

We can watch this at work. Take two bits, both truly 0, with
0\rightarrow 1 flip rates of 0.05 and 0.10, and suppose we want their
reads to have a correlation of 0.3. The package’s internal root finder
gives the Gaussian correlation needed:

``` r

f01     <- c(0.05, 0.10)
tau     <- qnorm(1 - f01)   # thresholds for bits which are truly 0
p       <- 1 - pnorm(tau)   # P(read = 1), here equal to the flip rates
c_want  <- 0.3
cov_want <- c_want * sqrt(p[1] * (1 - p[1])) * sqrt(p[2] * (1 - p[2]))
rho <- flipFISH:::dg_find_sigma_RootBisection_test(tau[1], tau[2], cov_want)
cat("Desired correlation between reads:", c_want, "\nGaussian correlation needed:      ", round(rho, 3))
```

``` scroll-output
## Desired correlation between reads: 0.3 
## Gaussian correlation needed:       0.616
```

The Gaussian correlation must be roughly twice the desired binary one.
Now simulate a million spots with that Gaussian correlation, threshold
them, and measure the correlation between the reads:

``` r

set.seed(123)
z1 <- rnorm(1e6)
z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(1e6) # standard normal, with correlation rho to z1
r1 <- as.integer(z1 > tau[1])
r2 <- as.integer(z2 > tau[2])
cat(
  "Correlation between Gaussians:", round(cor(z1, z2), 3),
  "\nCorrelation between reads:    ", round(cor(r1, r2), 3),
  "\nFlip rates:                   ", round(mean(r1), 3), round(mean(r2), 3)
)
```

``` scroll-output
## Correlation between Gaussians: 0.615 
## Correlation between reads:     0.3 
## Flip rates:                    0.05 0.099
```

Not every desired correlation is achievable. Two binary variables with
very different means cannot be perfectly correlated, for instance. When
the desired correlation for a pair of bits is out of reach, flipFISH
falls back to a Gaussian correlation of zero for that pair.

There is a second way in which the desired correlations might be out of
reach. Solving the equation above for each pair of bits, one pair at a
time, yields a symmetric m\times m matrix with ones on the diagonal. But
nothing guarantees that this matrix is a valid correlation matrix, i.e.,
that there exist m variables which are correlated with each other in the
way it says. (Validity requires that the matrix be positive
semidefinite.) So flipFISH replaces the matrix with the nearest valid
correlation matrix, found using the alternating-projections algorithm of
[Higham (2002)](https://doi.org/10.1093/imanum/22.3.329), the same one
behind Matrix::nearPD. The result is the matrix \Sigma_b from which
spots of barcode b are drawn. Note that it depends on the barcode: both
the thresholds and the choice between c^{1}\_{jk} and c^{0}\_{jk} depend
on the true values of the bits.

### From spots to counts

To simulate a whole MERFISH run, the DG method needs to know how many
spots of each barcode to simulate. Gene transcription produces
transcript counts which are approximately Poisson-distributed within a
cell, with a rate that varies from cell to cell following a gamma
distribution. So for each gene g and each of N simulated cells, a rate
is drawn from a gamma distribution, and then a count is drawn from a
Poisson distribution with that rate. Writing c for a cell, \Lambda\_{cg}
for the rate of gene g in cell c, and k_T(c,g) for the true count of
gene g in cell c: \Lambda\_{cg}\sim\mathrm{Gamma}(\lambda_g,\sigma_g^2)
k_T(c,g)\sim\mathrm{Poisson}(\Lambda\_{cg}) (The c here stands for
“cell”. It’s not the c of the corrected count k_c, which stands for
“corrected”.) The gamma distribution is parameterized by its mean
\lambda_g and its variance \sigma^2_g, both of which come from the
summary statistics. This is what the rates and variance columns of the
input are for. Blanks are given a true count of zero.

One adjustment is needed. The observed rate of a gene is the rate at
which its spots were *decoded*, and some spots are lost to bit flips, so
the true rate must have been higher. The method estimates the proportion
d of spots which survive decoding as the probability of having no more
flips than the decoder can always correct, treating the number of flips
in a spot as Poisson-distributed with mean m\bar{f}, where m is the
number of bits in a barcode (as [above](#common-ground)) and \bar{f} is
the average flip rate over the bits of a typical barcode. The mean
\lambda_g is then set to the observed rate of gene g divided by d.

Note that d is the same for every gene, so the DG method takes true
counts to be proportional to observed counts. In the terms introduced
[below](#true-counts) for misread.qc, the true counts of the DG method
are always scaled and never fitted. The two methods do differ in when
the scaling factor is computed. misread.qc computes its factor once,
before fitting, and holds it fixed. In the DG method the factor is 1/d,
and d depends on the flip rates, so it’s computed anew for every set of
flip rates the search tries.

With true counts in hand, each spot is drawn and thresholded as
described above, looked up in the correction table, and tallied.

### Searching for flip rates

A single simulation tells us what counts to expect from one particular
set of flip rates and correlations. To find the flip rates and
correlations which best explain the observed counts, misread.qc.DG runs
a Markov chain Monte Carlo search with simulated annealing (MCMCSA). At
each step of the chain:

1.  New values for the parameters are proposed, by adding Gaussian noise
    to the current values.
2.  A full simulation is run with the proposed values, and scored by the
    mean squared log error (msle) between the simulated corrected counts
    and the observed ones. Blanks and genes need not count equally
    toward this score. Their relative weight follows a schedule set by
    weights\$max_blank and weights\$min_blank, described below.
3.  The proposal is accepted if its score is better than the current
    one. If it’s worse by \Delta, it’s accepted anyway with probability
    \exp(-\Delta/T), for a “temperature” T. Otherwise the chain stays
    put and a new proposal is made.

The chain has three phases. The first (FR_search) is a rough search for
the right overall level of the flip rates, in which simulated and
observed counts are compared only by rank (the largest simulated count
against the largest observed count, and so on). The chain is then
restarted from a fresh draw for the second phase (burnin), with the mean
flip rates held at the level just found and counts compared gene by
gene. Over the course of each of these two phases, three things fall
steadily: the size of the proposals and the temperature, so that the
chain explores widely at first and settles later, and the weight of a
blank’s count in the score, which runs from weights\$max_blank down to
weights\$min_blank. Under the defaults, the blanks start out carrying
all the weight, since it’s the blank counts which say most about the
overall level of the flip rates, and end up with each blank weighted
about twice as heavily as each gene. (Setting weights\$min_blank to 1,
its lowest allowed value, would end with blanks and genes weighted
equally.) In the third phase (resamples), all three are held fixed at
their final values. Only the steps of this last phase are used for the
results: each reported count and parameter is its median over these
steps, and the confidence interval reported for PPV is the central 95%
of the PPV values seen over them.

## The conditional probability method

### Transformation rates

The conditional probability (CP) method never simulates a spot. It works
instead with the *transformation rate* T(b\rightarrow r), the
probability that a spot with true barcode b is read as r. If we write
x_j=1 when bit j must flip to turn b into r and x_j=0 when it must not,
then by the chain rule of probability: T(b\rightarrow r) =
\mathrm{P}(x_1,\ldots,x_m\mid b) = \mathrm{P}(x_1\mid
b)\prod\_{j=2}^{m}\mathrm{P}(x_j\mid x_1,\ldots,x\_{j-1},b) This much is
true of any model. If bits flipped independently, each factor would be
simply the flip rate of bit j (or one minus it, for a bit which does not
flip). The CP method’s assumption is about how the earlier bits change
that. Write f_j(b) for the flip rate of bit j which applies to barcode
b, i.e., f_j(b)=f^{\downarrow}\_j if b_j=1 and f_j(b)=f^{\uparrow}\_j if
b_j=0, and likewise c\_{jk}(b) for the correlation which applies. The
probability q_j that bit j flips, given what the earlier bits did, is
taken to be: q_j = \frac{f_j(b)}{\prod\_{k\<j,\\x_k=1}\left(1 -
c\_{jk}(b)\right)} That is, the flip rate of bit j is scaled up by a
factor of 1/(1-c\_{jk}) for each earlier bit k which flipped. (If the
correlation is negative, the factor is less than one and the rate is
scaled down.) Bits which did not flip leave it alone. The whole
transformation rate is then: T(b\rightarrow r) =
\prod\_{j:\\x_j=1}q_j\prod\_{j:\\x_j=0}(1-q_j) Two things follow from
this definition. First, f_j is the rate at which bit j flips *when no
earlier bit has*. With no earlier flips there is nothing in the
denominator, and q_j=f_j. Second, the correlation c\_{jk} has a direct
reading. Suppose bit k is the only earlier bit to have flipped. Then the
denominator has just one factor, and the probability that bit j flips is
f_j/(1-c\_{jk}). Solving that for the correlation: c\_{jk} = 1 -
\frac{f_j}{\mathrm{P}(\text{\$j\$ flips}\mid\text{only \$k\$ flipped})}
In words, c\_{jk} is the proportion by which bit j’s flip rate with no
earlier flips falls short of its flip rate after a flip of bit k. If a
flip of bit k makes no difference, the two rates are equal and
c\_{jk}=0. If c\_{jk}=0.5, the first rate is half the second, i.e., a
flip of bit k doubles the chance that bit j flips, as 1/(1-0.5)=2. A
negative value makes a flip of bit j less likely after a flip of bit k:
at c\_{jk}=-1, the chance is halved, as 1/(1+1)=1/2.

The formula is simple enough to write out in a few lines of R. This
function takes a true barcode and a pattern of flips, both as vectors of
ones and zeros, along with the flip rates and the two correlation
matrices (of which only the entries below the diagonal are used):

``` r

transformation_rate <- function(
    b,      # true barcode, vector of 0s and 1s
    x,      # flip pattern, vector of 0s and 1s (1 = bit flips)
    f10,    # 1>0 flip rates, one per bit
    f01,    # 0>1 flip rates, one per bit
    c1,     # correlations used when bit j is truly 1; matrix, entry [j,k] for k < j
    c0      # correlations used when bit j is truly 0
  ) {
    Tr <- 1
    for (j in seq_along(b)) {
      f_j    <- if (b[j] == 1) f10[j] else f01[j]
      c_j    <- if (b[j] == 1) c1[j, ] else c0[j, ]
      flipped_earlier <- which(x[seq_len(j - 1)] == 1)
      q_j    <- f_j / prod(1 - c_j[flipped_earlier])
      q_j    <- min(q_j, 1 - .Machine$double.eps) # keep it a probability
      Tr     <- Tr * (if (x[j] == 1) q_j else 1 - q_j)
    }
    return(Tr)
  }
```

Let’s try it on a six-bit barcode, with random flip rates and
correlations:

``` r

set.seed(123)
m   <- 6
b   <- c(1, 0, 0, 1, 1, 0)
f10 <- runif(m, 0.02, 0.10)
f01 <- runif(m, 0.02, 0.10)
c1  <- matrix(runif(m^2, -0.3, 0.3), m, m)
c0  <- matrix(runif(m^2, -0.3, 0.3), m, m)

# Probability of reading b with no flips, and with bits 2 and 5 flipped
cat(
  "No flips:          ", transformation_rate(b, c(0, 0, 0, 0, 0, 0), f10, f01, c1, c0),
  "\nBits 2 and 5 flip: ", transformation_rate(b, c(0, 1, 0, 0, 1, 0), f10, f01, c1, c0),
  "\n... if independent:", transformation_rate(b, c(0, 1, 0, 0, 1, 0), f10, f01, 0 * c1, 0 * c0)
)
```

``` scroll-output
## No flips:           0.6318684 
## Bits 2 and 5 flip:  0.007302216 
## ... if independent: 0.006690199
```

Since every factor in the product is a probability paired with its
complement, the transformation rates from a barcode to all 2^m possible
reads must sum to one. We can check, both with the function above and
with the package’s own implementation (which stores each correlation
matrix as a vector, running along the rows below the diagonal):

``` r

all_patterns  <- as.matrix(expand.grid(rep(list(0:1), m)))
total         <- sum(apply(all_patterns, 1, function(x) transformation_rate(b, x, f10, f01, c1, c0)))
lower         <- function(M) t(M)[upper.tri(M)] # entries [j,k], k < j, row by row
total_package <- flipFISH:::tr_sum_check(
  sum(b * 2^(seq_along(b) - 1)),                # the barcode, packed into an integer
  f10, f01, lower(c1), lower(c0)
)
cat("Sum over all", nrow(all_patterns), "flip patterns:", total, "\nSame, from the package:       ", total_package)
```

``` scroll-output
## Sum over all 64 flip patterns: 1 
## Same, from the package:        1
```

### Expected counts

Expected counts can be computed by adding up transformation rates.
Suppose the true count of each barcode b' in the codebook is k_T(b'),
and let \mathcal{D}^{-1}(b) be the set of all reads which the decoder
corrects to b (including b itself). The expected corrected count of b is
the sum, over every barcode b' and every read r which would be corrected
to b, of the number of spots of b' expected to be read as r:
\mathrm{E}\[k_c(b)\] =
\sum\_{b'\in\mathcal{C}}\left(k_T(b')\sum\_{r\in\mathcal{D}^{-1}(b)}T(b'\rightarrow
r)\right) The expected read count is the same sum restricted to the
single read r=b, and the expected hit count is the same sum restricted
to the single true barcode b'=b: \mathrm{E}\[k_r(b)\] =
\sum\_{b'\in\mathcal{C}}k_T(b')\\T(b'\rightarrow b) \mathrm{E}\[k_h(b)\]
= k_T(b)\sum\_{r\in\mathcal{D}^{-1}(b)}T(b\rightarrow r) For a real
codebook these sums have a great many terms, nearly all of them
negligible, as most reads which would be corrected to b are many flips
away from most other barcodes b'. The argument max_flips of misread.qc
skips any term which would require more than that many flips.

### True counts, scaled or fitted

The true counts k_T are not known, except for blanks, which have a true
count of zero. For genes they must come from somewhere, and misread.qc
offers two options.

**Scaled true counts** (the default). The true count of every gene is
taken to be its observed corrected count multiplied by a single factor,
k_T(g)=s\\k_c(g), to make up for the spots lost in decoding. The factor
s is computed once, before fitting. A set of flip rates is drawn from
the prior, the corrected counts expected under them are computed with
the observed gene counts standing in for the true counts, and s is the
number of spots which went in divided by the number which came out. The
factor also settles in advance how many spots the model takes to have
been lost in decoding, and the overall level of the fitted flip rates
has to agree with it, whatever the data say. (The [benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.html#scaled-or-fitted-true-counts)
shows this happening.) And scaling builds in an assumption, that true
counts are proportional to observed counts. For a gene which is well
expressed that’s close enough. For a gene whose observed count is mostly
misreads of other genes, it’s not: the misreads are scaled up along with
everything else and counted as evidence of true expression.

**Fitted true counts** (fitted_true_counts = TRUE). The formula above
for the expected corrected count is linear in the true counts. Write
A(b'\rightarrow b) for the probability that a spot of b' is decoded as
b, i.e., for the inner sum: A(b'\rightarrow
b)=\sum\_{r\in\mathcal{D}^{-1}(b)}T(b'\rightarrow r) The expected
corrected count of a barcode b is then: \mathrm{E}\[k_c(b)\] =
\sum\_{g}k_T(g)\\A(g\rightarrow b) where the sum runs over the genes
only, as blanks have no true spots. For any given flip rates and
correlations, then, we can ask, for every gene g, for the true counts at
which the expected count of g equals its observed count:
\sum\_{g'}k_T(g')\\A(g'\rightarrow g) = k_c(g) That’s one linear
equation for each gene, and so as many equations as there are unknowns.
One further condition is needed, which is that a count cannot be
negative. Suppose the misreads which the model expects to land on gene g
from the other genes come, on their own, to more than its observed
count. Then the equation for g could be satisfied only by a negative
true count. The nearest admissible value is zero, and its true count is
set to that. Its expected count is then nothing but those misreads from
other genes, which by supposition come to more than its observed count.
The model is left expecting more spots of g than were seen, and no
choice of true count for g can bring that down any further. So for every
gene, one of two things holds. Either: k_T(g)\>0\\ \text{ and }\\
\mathrm{E}\[k_c(g)\]=k_c(g) or: k_T(g)=0\\ \text{ and }\\
\mathrm{E}\[k_c(g)\]\geq k_c(g) flipFISH finds the solution by sweeping
through the genes, updating the true count of each in turn to satisfy
its own equation given the current true counts of the others (or to
zero, if that would take a negative value), and repeating until nothing
changes. As a spot is far more likely to be decoded as its own barcode
than as any other one, each gene’s equation is dominated by its own true
count, and a handful of sweeps is enough.

The true counts are solved for afresh at every set of flip rates and
correlations the optimizer tries. They are functions of those
parameters, not extra parameters. Two consequences are worth drawing
out.

The first concerns PPV, and what an estimate of it now rests on. A gene
with a positive true count has an expected corrected count equal to its
observed count. Its expected hits and expected misreads thus add up to
exactly the spots observed, and its PPV is one minus the misreads of
other genes which the model expects on its barcode, taken as a share of
its *observed* count. Two things follow which are not true of scaled
true counts. A gene whose spots the model can account for wholly as
misreads of other genes gets a true count of zero, and with it a PPV of
exactly zero. (A scaled true count is positive for any gene with spots,
so its PPV never is.) And the estimate for a gene comes to rest on a
single quantity, the number of misreads expected on its one barcode. For
a gene with few spots, a small error in that number is a large error in
PPV, which is why estimates for genes near the level of the blanks are
less steady with fitted true counts than with scaled ones (see the
[basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#fitting-the-true-counts)).

The second concerns what the fit is fitted to. With scaled true counts,
every barcode contributes to the objective function described next. With
fitted true counts, the genes with positive true counts are matched
exactly and contribute nothing. What’s left to fit are the blanks and
the genes with a true count of zero. The gene counts still matter, as
they determine the true counts and so the misreads landing on every
blank, but it’s the blanks which steer the search.

### Fitting

Because the expected counts are an explicit function of the flip rates
and correlations, so are their derivatives. misread.qc uses these to
minimize the mean squared log error between expected and observed
corrected counts: \mathrm{msle} = \frac{1}{\sum_b
w_b}\sum\_{b\in\mathcal{C}}w_b\left(\log\left(\mathrm{E}\[k_c(b)\]+1\right)-\log\left(k_c(b)+1\right)\right)^2
with a quasi-Newton optimizer, L-BFGS (as implemented in
[NLopt](https://nlopt.readthedocs.io/)). The weight w_b is one for genes
and weights\$blank for blanks. Optional penalty terms can be added to
the objective: a Gaussian prior on the parameters (weights\$prior), a
penalty on the spread of the correlations deviating from what the prior
expects (weights\$dispersion), a second msle term for read counts, if
uncorrected counts are available (weights\$erc), and a penalty on
correlations which the DG method could not realize as a valid
correlation matrix (weights\$feasibility).

With fitted true counts there is one more link in the chain: the true
counts move when the parameters do, and the derivatives of the objective
account for that movement. (It comes down to solving one more set of
linear equations at each evaluation.)

The same derivatives give a confidence interval for PPV by the delta
method. The curvature of the msle at the optimum gives an approximate
covariance matrix for the fitted parameters, and the derivatives of
\mathrm{PPV}(b)=\mathrm{E}\[k_h(b)\]/\mathrm{E}\[k_c(b)\] with respect
to the parameters translate that covariance into a variance for PPV.

## Do the two models agree?

The two methods rest on different models of how bit flips come about.
Before comparing what they say about real data, we can compare the
models themselves. If both are handed the same flip rates, the same
correlations, and the same true counts, do they predict the same read,
corrected, and hit counts?

The package has two internal functions for exactly this question. The
first, mQC_expected_at, returns the counts the CP model expects. The
second, mQC_simulate_at, returns the counts from a single simulation,
either with spots drawn as dichotomized Gaussians, or with spots drawn
by sampling flips bit by bit from the CP model’s own conditional
probabilities (which is how sim.benchmark generates data; see the
[benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md)).

We’ll use the demo codebook and summary statistics for the first mouse,
as in the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.md), with
one difference. The basic demo used the counts from the whole brain
slice. Here we use only the cells in the primary auditory cortex of that
slice, which the package ships as a separate file: about 4{,}900 cells
and 6 million spots, as against about 272{,}000 cells and 225 million
spots for the whole slice. The reason is cost. This tutorial simulates
spots one at a time, and the time and memory that takes grow with the
number of spots.

``` r

library(flipFISH)
codebook           <- read.csv(system.file("extdata", "codebook_obs.csv", package = "flipFISH"), row.names = 1)
rownames(codebook) <- gsub("-", ".", rownames(codebook))
summary_stats_data <- read.csv(system.file("extdata", "summary_stats_ACx_all_mice.csv", package = "flipFISH"), row.names = 1)
STdata             <- summary_stats_data[summary_stats_data$mouse == 1, ]
rownames(STdata)   <- STdata$gene
STdata             <- STdata[rownames(codebook), c("rates", "variance", "counts")]
```

For true counts, we take each gene’s observed count and give each blank
zero. For flip rates, we draw a value for each bit from a normal
distribution centered on 0.03:

``` r

codebook_matrix               <- as.matrix(codebook)
storage.mode(codebook_matrix) <- "integer"
is_blank                      <- grepl("Blank", rownames(codebook))
true_counts                   <- as.integer(ifelse(is_blank, 0, STdata$counts))
m                             <- ncol(codebook)
n_pairs                       <- m * (m - 1) / 2

set.seed(123)
f10 <- pmax(rnorm(m, 0.03, 0.01), 0.005)
f01 <- pmax(rnorm(m, 0.03, 0.01), 0.005)
```

The following function runs all three computations for a given set of
parameters and returns the PPV of each gene barcode under each:

``` r

forward_compare <- function(
    parameters,  # flip rates and correlations: f10, f01, c1, c0
    n_forks = 4
  ) {
    expected  <- flipFISH:::mQC_expected_at(parameters, true_counts, codebook_matrix, 1L, n_forks, 6L)
    sim_DG    <- flipFISH:::mQC_simulate_at(parameters, true_counts, codebook_matrix, 1L, n_forks, 99L, TRUE)
    sim_CP    <- flipFISH:::mQC_simulate_at(parameters, true_counts, codebook_matrix, 1L, n_forks, 99L, FALSE)
    data.frame(
      PPV_expected = expected[!is_blank, "ehc"] / expected[!is_blank, "ecc"],
      PPV_sim_DG   = sim_DG[!is_blank, "ohc"]   / sim_DG[!is_blank, "occ"],
      PPV_sim_CP   = sim_CP[!is_blank, "ohc"]   / sim_CP[!is_blank, "occ"],
      blanks       = c(sum(expected[is_blank, "ecc"]), sum(sim_DG[is_blank, "occ"]), sum(sim_CP[is_blank, "occ"]))[1]
    ) -> out
    attr(out, "blank_totals") <- c(
      expected = sum(expected[is_blank, "ecc"]),
      sim_DG   = sum(sim_DG[is_blank, "occ"]),
      sim_CP   = sum(sim_CP[is_blank, "occ"])
    )
    out$blanks <- NULL
    return(out)
  }
```

### Independent flips

If all the correlations are zero, the two models say the same thing:
each bit flips independently at its own rate. The simulated counts
should then match the expected counts, up to sampling noise, whichever
way the spots are drawn.

``` r

independent <- forward_compare(c(f10, f01, rep(0, 2 * n_pairs)))
cat("Blank spots, summed over all blanks:\n")
```

``` scroll-output
## Blank spots, summed over all blanks:
```

``` r

print(round(attr(independent, "blank_totals")))
```

``` scroll-output
## expected   sim_DG   sim_CP 
##     2715     2705     2756
```

``` r

cat("\nMean absolute difference in PPV from expected:\n")
```

``` scroll-output
## 
## Mean absolute difference in PPV from expected:
```

``` r

print(round(c(
  sim_DG = mean(abs(independent$PPV_sim_DG - independent$PPV_expected)),
  sim_CP = mean(abs(independent$PPV_sim_CP - independent$PPV_expected))
), 4))
```

``` scroll-output
## sim_DG sim_CP 
## 0.0043 0.0042
```

``` r

plot_df <- rbind(
  data.frame(expected = independent$PPV_expected, simulated = independent$PPV_sim_DG, model = "Dichotomized Gaussian spots"),
  data.frame(expected = independent$PPV_expected, simulated = independent$PPV_sim_CP, model = "Conditional probability spots")
)
ggplot(plot_df, aes(x = expected, y = simulated)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 0.8, alpha = 0.5, color = "skyblue4") +
  facet_wrap(~ model) +
  labs(
    title = "Independent bit flips: simulated vs expected PPV, by gene barcode",
    x     = "PPV expected (conditional probability model)",
    y     = "PPV in one simulation"
  ) +
  theme_minimal() + white_bg
```

![](tutorial_methods_files/figure-html/forward_independent_plot-1.png)

Both simulations land on the expected values, with scatter only among
the barcodes with the fewest spots, where a single simulation is noisy.
This is a strong check on the software as much as on the math. The
expected counts are computed by summing transformation rates over the
correction table, while the DG simulation never computes a
transformation rate at all, and the two agree.

### Correlated flips

With nonzero correlations, the models part ways, because they do not
mean the same thing by a correlation. In the DG model, c\_{jk} is the
correlation coefficient between the *reads* of bits j and k. In the CP
model, c\_{jk} sets how much a *flip* of bit k multiplies the chance of
a flip of bit j. Two differences follow.

The first is one of scale. Take two bits which are both truly 0 and each
flip at a rate of 0.03, and give them a correlation of 0.2 in each
model. In the CP model, the chance that the second flips given that the
first did rises from 0.03 to 0.03/(1-0.2)=0.0375. In the DG model, a
correlation coefficient of 0.2 between two such reads means the chance
that the second is 1 given that the first is rises to
0.03+0.2\times(1-0.03)=0.224, a far stronger dependence.

The second is one of sign. For two bits which are both truly 0, a read
of 1 is a flip, so reads which rise and fall together mean flips which
occur together. But for a bit which is truly 1 paired with a bit which
is truly 0, a positive correlation between the reads means that when one
bit flips (the 1 read as a 0), the other is *less* likely to (the 0 less
likely to be read as 1). This is physically sensible: anything which
brightens a whole spot will push its 0 bits toward flipping and hold its
1 bits in place. The CP model’s correlations, by contrast, are always
about flips, whatever the true values of the bits.

So the same parameter values describe different patterns of dependence
in the two models, and the predictions should drift apart as the
correlations grow. Let’s see how fast. We draw the correlations from a
normal distribution with mean zero, and increase its standard deviation
step by step:

``` r

set.seed(456)
corr_draw <- rnorm(2 * n_pairs)
corr_sds  <- c(0, 0.02, 0.05, 0.1, 0.2)
drift     <- do.call(rbind, lapply(corr_sds, function(s) {
  fc <- forward_compare(c(f10, f01, pmin(pmax(s * corr_draw, -0.9), 0.9)))
  data.frame(
    corr_sd         = s,
    DG_vs_expected  = mean(abs(fc$PPV_sim_DG - fc$PPV_expected)),
    CP_vs_expected  = mean(abs(fc$PPV_sim_CP - fc$PPV_expected)),
    cor_DG_expected = cor(fc$PPV_sim_DG, fc$PPV_expected),
    cor_CP_expected = cor(fc$PPV_sim_CP, fc$PPV_expected),
    blanks_expected = attr(fc, "blank_totals")[["expected"]],
    blanks_DG       = attr(fc, "blank_totals")[["sim_DG"]]
  )
}))
knitr::kable(
  drift, digits = c(2, 4, 4, 3, 3, 0, 0),
  col.names = c(
    "sd of correlations", "mean |PPV diff|, DG sim", "mean |PPV diff|, CP sim",
    "PPV correlation, DG sim", "PPV correlation, CP sim", "blank spots, expected", "blank spots, DG sim"
  )
)
```

| sd of correlations | mean \|PPV diff\|, DG sim | mean \|PPV diff\|, CP sim | PPV correlation, DG sim | PPV correlation, CP sim | blank spots, expected | blank spots, DG sim |
|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.0043 | 0.0042 | 0.975 | 0.977 | 2715 | 2705 |
| 0.02 | 0.0070 | 0.0042 | 0.931 | 0.977 | 2720 | 2778 |
| 0.05 | 0.0112 | 0.0043 | 0.899 | 0.976 | 2734 | 3366 |
| 0.10 | 0.0138 | 0.0042 | 0.845 | 0.977 | 2777 | 3537 |
| 0.20 | 0.0180 | 0.0046 | 0.730 | 0.975 | 2959 | 3341 |

The spots simulated from the CP model’s own conditional probabilities
track the expected values at every level of correlation, as they must.
The spots simulated as dichotomized Gaussians drift away steadily as the
correlations strengthen, with the DG model putting more spots on the
blanks than the CP model expects from the same parameter values.

It’s worth keeping the size of the drift in perspective. At these flip
rates, even when the correlations have a standard deviation of 0.2,
which is a lot of correlation, the PPV of a typical barcode differs
between the two models by only a couple of percentage points. Flip rates
do most of the work in determining PPV. Correlations are a correction to
it. The correction grows with the flip rates, though. At flip rates two
to four times higher, like those fitted to real data below, the same
correlations move PPV by several times as much.

## Do the two fits agree?

The comparison above fixed the parameters and asked whether the models
agree on the counts. The comparison which matters in practice runs the
other way: fix the counts, i.e., the data from a real MERFISH run, fit
each model to it, and ask whether the two methods agree on PPV. Since
the models interpret correlations differently, there is no reason to
expect the fitted correlations to match. But if both are doing their
job, the fitted flip rates and the estimated PPV values should.

### Fitting with conditional probabilities

We fit these counts with misread.qc, with the same settings as in the
[basic demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.md),
timing the fit:

``` r

time_CP <- system.time(
  qc_CP <- misread.qc(
    STdata, codebook,
    maxHam  = 1,
    weights = list(blank = 10, prior = 0.5, dispersion = 0.5),
    verbose = FALSE
  )
)
cat("Elapsed time (seconds):", round(time_CP[["elapsed"]]), "\nFinal msle:", round(qc_CP$msle, 4))
```

``` scroll-output
## Elapsed time (seconds): 51 
## Final msle: 0.0944
```

### Fitting by simulation

Now the same data with misread.qc.DG. The length of the chain is set by
the number of steps in each of its three phases, and the size of each
simulation by the number of cells, N_cells. The settings here are
modest, to keep the run time of this tutorial reasonable; the defaults
are 1{,}000 cells and 2{,}000 steps.

The remaining settings are there to keep the chain well behaved, which
with a full-size codebook takes some care. There are two hazards.

The first is cost. The higher the flip rates being tried, the more spots
are lost in decoding, and so the more true spots must be simulated to
end up with the observed number decoded. Left to itself, a chain will
wander into high flip rates early on, where a single simulation can take
minutes. So we start it in a plausible range, by narrowing the priors on
the flip rates from which its starting values are drawn
(fliprate_priors), and keep its proposals small (max_step_size, well
under its default of 0.2).

The second is getting stuck. Because each score comes from a simulation,
it’s noisy, and a proposal which happens to score well by luck becomes
the value to beat. Once the temperature has cooled, nearly every later
proposal is rejected. So we keep the final temperature warmer than the
default (min_temperature_scale; with the values here the temperature
falls from 0.2 to 0.04 rather than to 0.01), and cap the number of
proposals tried at any one step, after which the last one is accepted
regardless (max_calls_per_step).

Finally, we turn on the same prior and dispersion penalties used for the
conditional probability fit.

``` r

time_DG <- system.time(
  qc_DG <- misread.qc.DG(
    STdata, codebook,
    maxHam                = 1,
    N_cells               = 300,
    FR_search             = 100,
    burnin                = 100,
    resamples             = 200,
    max_step_size         = 0.02,
    min_temperature_scale = 2,
    max_calls_per_step    = 10,
    n_tracker_updates     = 8,
    fliprate_priors       = list(sd10 = 0.05, sd01 = 0.1),
    weights               = list(prior = 0.5, dispersion = 0.5)
  )
)
```

``` scroll-output
## 
## 
## Estimating misread QC metrics with Markov chain Monte Carlo simulated annealing (DG method)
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
## 
## 
## Running initial simulation with structured-prior-drawn flip rates and correlations
## 
## Initial msle: 7.759
## 
## 
## Running Markov chain steps: 
## 
## Running initial steps ...
## 
## 
## Step 1 / 400 complete
##  Current msle: 7.467
##  Acceptance rate (this batch): 1
##  Acceptance rate (overall): 1
##  Calls: 1
## 
## 
## Step 10 / 400 complete
##  Current msle: 6.276
##  Acceptance rate (this batch): 0.36
##  Acceptance rate (overall): 0.385
##  Calls: 26
## 
## 
## Step 51 / 400 complete
##  Current msle: 1.089
##  Acceptance rate (this batch): 0.586
##  Acceptance rate (overall): 0.531
##  Calls: 96
## 
## 
## Flip-rate search complete, mean flip rates:
##  1->0: 0.088
##  0->1: 0.091
## 
## 
## Step 100 / 400 complete
##  Current msle: 0.709
##  Acceptance rate (this batch): 0.803
##  Acceptance rate (overall): 0.637
##  Calls: 157
## 
## 
## Step 101 / 400 complete
##  Current msle: 9.995
##  Acceptance rate (this batch): 1
##  Acceptance rate (overall): 0.639
##  Calls: 158
## 
## 
## Step 151 / 400 complete
##  Current msle: 1.677
##  Acceptance rate (this batch): 0.515
##  Acceptance rate (overall): 0.592
##  Calls: 255
## 
## 
## Step 201 / 400 complete
##  Current msle: 1.084
##  Acceptance rate (this batch): 0.5
##  Acceptance rate (overall): 0.566
##  Calls: 355
## 
## 
## Step 250 / 400 complete
##  Current msle: 1.158
##  Acceptance rate (this batch): 0.377
##  Acceptance rate (overall): 0.515
##  Calls: 485
## 
## 
## Step 300 / 400 complete
##  Current msle: 1.105
##  Acceptance rate (this batch): 0.34
##  Acceptance rate (overall): 0.475
##  Calls: 632
## 
## 
## Step 350 / 400 complete
##  Current msle: 1.129
##  Acceptance rate (this batch): 0.5
##  Acceptance rate (overall): 0.478
##  Calls: 732
## 
## 
## Step 400 / 400 complete
##  Current msle: 1.095
##  Acceptance rate (this batch): 0.41
##  Acceptance rate (overall): 0.468
##  Calls: 854
```

``` r

cat("\n\nElapsed time (seconds):", round(time_DG[["elapsed"]]))
```

``` scroll-output
## 
## 
## Elapsed time (seconds): 145
```

The report shows the chain’s progress. Note the acceptance rate. Each
“call” is one full simulation, and a step is only complete when a
proposal is accepted, so a chain with an acceptance rate of one in four
runs four simulations per step.

The first thing to check with any Markov chain is whether it settled.
The function plot_MCMCsteps traces four quantities over the steps of the
chain, with dashed lines marking the boundaries between its three
phases:

``` r

plot_MCMCsteps(qc_DG) + white_bg
```

![](tutorial_methods_files/figure-html/plot_MCMCsteps-1.png)

The top panel shows the msle falling over the flip-rate search, jumping
when the chain is restarted (and the comparison of counts switches from
rank-matched to gene-matched) for burn-in, then falling again. A chain
which has settled is flat and stationary in all four panels to the right
of the second dashed line, as the steps there are the only ones used for
the results. If the traces are still trending there, the chain needs to
be longer.

That is the case here. The mean flip rates are still creeping upward
through the last phase, and the mean PPV downward. This is a short
chain, kept short so that this tutorial builds in reasonable time, and
what follows should be read with that in mind.

The other plotting functions work on the output of misread.qc.DG just as
they do on the output of misread.qc. For example, here are the simulated
counts against the observed ones:

``` r

plot_counts(qc_DG) + white_bg
```

![](tutorial_methods_files/figure-html/plot_counts_DG-1.png)

One difference to keep in mind when reading this plot is that its counts
are on the scale of the simulation, here 300 cells, not the scale of the
original data. The observed counts shown are each barcode’s observed
rate per cell multiplied by N_cells. On this scale many blanks have
counts in the single digits, which is the main source of noise in the DG
method.

The plot also shows that this fit is a loose one. The simulated counts
sit above the observed counts for most genes, and the simulated blank
counts are scattered widely around the observed ones, where a good fit
would track them from blank to blank (compare the same plot for a
conditional probability fit in the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#did-the-model-fit)).

### Comparing the estimates

Start with the flip rates, bit by bit:

``` r

is_rate <- grepl("^rate", names(qc_CP$fliprates))
fr_df <- data.frame(
  CP   = qc_CP$fliprates[is_rate],
  DG   = qc_DG$fliprates[is_rate],
  type = ifelse(grepl("rate10", names(qc_CP$fliprates)[is_rate]), "1>0 flips", "0>1 flips")
)
ggplot(fr_df, aes(x = CP, y = DG)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 2, color = "skyblue4") +
  facet_wrap(~ type) +
  labs(
    title = "Estimated flip rates, by bit",
    x     = "Conditional probability method",
    y     = "Dichotomized Gaussian method"
  ) +
  theme_minimal() + white_bg
```

![](tutorial_methods_files/figure-html/compare_fliprates-1.png)

``` r

cat(
  "Mean 1>0 flip rate:  CP", round(mean(fr_df$CP[fr_df$type == "1>0 flips"]), 3), " DG", round(mean(fr_df$DG[fr_df$type == "1>0 flips"]), 3),
  "\nMean 0>1 flip rate:  CP", round(mean(fr_df$CP[fr_df$type == "0>1 flips"]), 3), " DG", round(mean(fr_df$DG[fr_df$type == "0>1 flips"]), 3),
  "\nCorrelation across bits, 1>0:", round(cor(fr_df$CP[fr_df$type == "1>0 flips"], fr_df$DG[fr_df$type == "1>0 flips"]), 2),
  "\nCorrelation across bits, 0>1:", round(cor(fr_df$CP[fr_df$type == "0>1 flips"], fr_df$DG[fr_df$type == "0>1 flips"]), 2)
)
```

``` scroll-output
## Mean 1>0 flip rate:  CP 0.068  DG 0.095 
## Mean 0>1 flip rate:  CP 0.125  DG 0.099 
## Correlation across bits, 1>0: 0.1 
## Correlation across bits, 0>1: 0.12
```

And then the quantity of interest, PPV, gene by gene:

``` r

genes  <- rownames(qc_CP$erctc_plus)[!grepl("Blank", rownames(qc_CP$erctc_plus))]
ppv_df <- data.frame(
  CP    = qc_CP$erctc_plus[genes, "PPV"],
  DG    = qc_DG$erctc_plus[genes, "PPV"],
  count = STdata[genes, "counts"]
)
ggplot(ppv_df, aes(x = CP, y = DG, color = log10(count))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 1.2, alpha = 0.7) +
  scale_color_viridis_c() +
  labs(
    title = "Estimated PPV, by gene barcode",
    x     = "Conditional probability method",
    y     = "Dichotomized Gaussian method",
    color = "Observed\ncount (log10)"
  ) +
  theme_minimal() + white_bg
```

![](tutorial_methods_files/figure-html/compare_PPV-1.png)

``` r

cat(
  "Pearson correlation: ", round(cor(ppv_df$CP, ppv_df$DG, use = "complete.obs"), 3),
  "\nSpearman correlation:", round(cor(ppv_df$CP, ppv_df$DG, use = "complete.obs", method = "spearman"), 3),
  "\nMean absolute difference:", round(mean(abs(ppv_df$CP - ppv_df$DG), na.rm = TRUE), 3),
  "\nMedian PPV:  CP", round(median(ppv_df$CP), 3), " DG", round(median(ppv_df$DG, na.rm = TRUE), 3),
  "\nGenes with PPV above 0.8:  CP", sum(ppv_df$CP > 0.8), " DG", sum(ppv_df$DG > 0.8, na.rm = TRUE), " both", sum(ppv_df$CP > 0.8 & ppv_df$DG > 0.8, na.rm = TRUE)
)
```

``` scroll-output
## Pearson correlation:  0.707 
## Spearman correlation: 0.807 
## Mean absolute difference: 0.122 
## Median PPV:  CP 0.75  DG 0.881 
## Genes with PPV above 0.8:  CP 316  DG 472  both 300
```

The two methods agree, loosely, about which genes are decoded more
precisely than which: their estimates of PPV have a rank correlation of
0.81. They do not agree closely about the values, which differ by 0.12
on average, with the DG chain giving the higher estimates for most
genes. And they do not agree about the flip rates of individual bits at
all.

Some care is needed in reading even the agreement there is. Precision
rises with expression level, and any sensible model will pick that up.
Both sets of estimates are strongly rank-correlated with observed count
(0.95 for the CP fit, 0.82 for the DG chain), which accounts for much of
their correlation with each other.

Nor is this a disagreement between two equally good fits. The CP fit is
the better of the two by a distance. Across the blanks, the correlation
between observed log counts and those the CP model expects is 0.93. For
the DG chain it is 0.2. A longer chain with more cells per simulation
will do better than the short one run here, but in our experience not
enough better to close that gap in a practical amount of time: on this
codebook, chains of nearly twice this length with more cells per
simulation, taking the better part of an hour each, still fit the blanks
far less well than the CP model does in a few minutes.

### With fitted true counts

Both fits above take true counts to be proportional to observed counts,
misread.qc because that’s its default and misread.qc.DG because it has
no other way. The CP method (misread.qc) can do without that assumption.
Here is the same fit with [fitted true counts](#true-counts):

``` r

time_CP_fitted <- system.time(
  qc_CP_fitted <- misread.qc(
    STdata, codebook,
    maxHam             = 1,
    weights            = list(blank = 10, prior = 0.5, dispersion = 0.5),
    fitted_true_counts = TRUE,
    verbose            = FALSE
  )
)
cat("Elapsed time (seconds):", round(time_CP_fitted[["elapsed"]]), "\nFinal msle:", round(qc_CP_fitted$msle, 4))
```

``` scroll-output
## Elapsed time (seconds): 142 
## Final msle: 0.0446
```

The msle is lower than before, but the two values are not comparable:
with fitted true counts the genes are matched exactly, so what remains
is the error on the blanks and on the genes given a true count of zero.
The estimates of PPV can be compared, though, pair by pair across the
three fits:

``` r

ppv_df$CP_fitted <- qc_CP_fitted$erctc_plus[genes, "PPV"]
pair_summary <- function(x, y) c(
  spearman      = cor(x, y, use = "complete.obs", method = "spearman"),
  mean_abs_diff = mean(abs(x - y), na.rm = TRUE),
  mean_diff     = mean(y - x, na.rm = TRUE)
)
pairs_tab <- rbind(
  "CP scaled, then CP fitted"       = pair_summary(ppv_df$CP, ppv_df$CP_fitted),
  "CP scaled, then DG (scaled)"     = pair_summary(ppv_df$CP, ppv_df$DG),
  "CP fitted, then DG (scaled)"     = pair_summary(ppv_df$CP_fitted, ppv_df$DG)
)
knitr::kable(
  data.frame(pair = rownames(pairs_tab), pairs_tab), digits = 3, row.names = FALSE,
  col.names = c("Pair of fits", "Spearman correlation", "Mean absolute difference", "Mean difference (second minus first)")
)
```

| Pair of fits | Spearman correlation | Mean absolute difference | Mean difference (second minus first) |
|:---|---:|---:|---:|
| CP scaled, then CP fitted | 0.978 | 0.145 | -0.135 |
| CP scaled, then DG (scaled) | 0.807 | 0.122 | 0.080 |
| CP fitted, then DG (scaled) | 0.761 | 0.243 | 0.215 |

``` r

cat(
  "Median PPV:  CP scaled", round(median(ppv_df$CP), 3), " CP fitted", round(median(ppv_df$CP_fitted), 3), " DG", round(median(ppv_df$DG, na.rm = TRUE), 3),
  "\nGenes with PPV above 0.8:  CP scaled", sum(ppv_df$CP > 0.8), " CP fitted", sum(ppv_df$CP_fitted > 0.8), " DG", sum(ppv_df$DG > 0.8, na.rm = TRUE),
  "\nGenes given a true count of zero by the fitted option:", sum(qc_CP_fitted$STdata$count_true[!grepl("Blank", qc_CP_fitted$STdata$species)] == 0)
)
```

``` scroll-output
## Median PPV:  CP scaled 0.75  CP fitted 0.714  DG 0.881 
## Genes with PPV above 0.8:  CP scaled 316  CP fitted 307  DG 472 
## Genes given a true count of zero by the fitted option: 68
```

The two CP fits order the genes almost identically (a rank correlation
of 0.98) and differ in level, with the fitted true counts giving
estimates which are lower by 0.13 on average. The fit to the blanks is
much the same (a correlation of 0.94 between observed and expected log
counts, against 0.93 with scaled true counts). Fitting the true counts
moves the CP estimates further from those of the DG chain, not closer.
That should not be held against it. The DG chain shares the
proportionality assumption with the scaled CP fit, and it is in any case
a short chain which fits the blanks loosely. Which level is nearer the
truth is not something real data can settle, and the [benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.html#scaled-or-fitted-true-counts)
takes it up with simulations.

## Benchmarks

How do the two methods compare in cost? The fits above give one data
point each, on the machine used to build this tutorial. (The two CP fits
were made at different times, with other work running on the machine, so
their times are a rough guide only. Fitting the true counts adds about
half again to the cost of each evaluation, and the optimizer usually
needs more evaluations.)

``` r

knitr::kable(data.frame(
  method  = c("misread.qc (conditional probabilities), scaled true counts", "misread.qc (conditional probabilities), fitted true counts", "misread.qc.DG (dichotomized Gaussians)"),
  work    = c("L-BFGS, up to 500 evaluations", "L-BFGS, up to 500 evaluations", "MCMCSA, 400 steps of 300 cells"),
  elapsed = c(time_CP[["elapsed"]], time_CP_fitted[["elapsed"]], time_DG[["elapsed"]]) / 60
), digits = 1, col.names = c("Method", "Work done", "Elapsed time (minutes)"))
```

| Method | Work done | Elapsed time (minutes) |
|:---|:---|---:|
| misread.qc (conditional probabilities), scaled true counts | L-BFGS, up to 500 evaluations | 0.9 |
| misread.qc (conditional probabilities), fitted true counts | L-BFGS, up to 500 evaluations | 2.4 |
| misread.qc.DG (dichotomized Gaussians) | MCMCSA, 400 steps of 300 cells | 2.4 |

### Run time and forking

Both methods spend nearly all their time in a single repeated unit of
work: for the CP method, one evaluation of the expected counts and their
derivatives; for the DG method, one simulation. Both units are spread
over forked processes, as set by the argument n_forks. To see how each
scales, we time a single unit at several values of n_forks, with the
parameters fixed at the values fitted above. (One evaluation of the
objective is run through an internal function, mQC_ecc_jacobian_at,
which returns the derivatives of the expected corrected counts, with
scaled true counts.)

``` r

fitted_CP  <- unname(qc_CP$fliprates)
STdata_mat <- as.matrix(STdata)
N_cells    <- 300
sim_counts <- as.integer(ifelse(is_blank, 0, round(STdata$rates * N_cells)))
fork_grid  <- c(1, 2, 4, 8)
fork_times <- do.call(rbind, lapply(fork_grid, function(nf) {
  t_CP <- system.time(
    flipFISH:::mQC_ecc_jacobian_at(fitted_CP, STdata_mat, codebook_matrix, 1L, as.integer(nf), 6L)
  )[["elapsed"]]
  t_DG <- system.time(
    for (i in 1:5) flipFISH:::mQC_simulate_at(fitted_CP, sim_counts, codebook_matrix, 1L, as.integer(nf), i, TRUE)
  )[["elapsed"]] / 5
  data.frame(n_forks = nf, CP_evaluation = t_CP, DG_simulation = t_DG)
}))
knitr::kable(
  fork_times, digits = 2,
  col.names = c("n_forks", "CP: one evaluation with derivatives (s)", "DG: one simulation of 300 cells (s)")
)
```

| n_forks | CP: one evaluation with derivatives (s) | DG: one simulation of 300 cells (s) |
|---:|---:|---:|
| 1 | 8.53 | 0.19 |
| 2 | 4.33 | 0.13 |
| 4 | 2.20 | 0.08 |
| 8 | 1.16 | 0.07 |

A single DG simulation is much cheaper than a single CP evaluation. The
DG method is nonetheless the slower of the two overall, for two reasons.
It needs far more units of work, as a random walk through 1{,}568
dimensions is a much less efficient search than gradient descent: the CP
fit above converged in about a hundred evaluations, while the short DG
chain above ran many hundreds of simulations without settling. And the
cost of a DG simulation is not fixed. It grows with the number of spots
simulated, and so with N_cells and with the flip rates being tried (the
higher the flip rates, the more spots must be simulated to end up with
the observed number decoded). A chain allowed to wander into high flip
rates can spend minutes on a single simulation, which is why the
settings above keep it on a short leash.

### Memory

Peak memory is easiest to measure from outside the R session. The
following helper writes a short script, runs it in a fresh R process
under the system’s time utility, and reads off the peak resident memory
of that process. (It works on Mac and Linux.) To keep the measurement
clean, each script runs a shortened version of the fit on a single fork,
since peak memory does not depend on how long the optimizer or the chain
runs.

``` r

peak_memory_Mb <- function(code) {
  data_file   <- tempfile(fileext = ".rds")
  script_file <- tempfile(fileext = ".R")
  saveRDS(list(STdata = STdata, codebook = codebook), data_file)
  writeLines(c(
    paste0(".libPaths(c(", paste0("'", .libPaths(), "'", collapse = ", "), "))"),
    "library(flipFISH)",
    paste0("d <- readRDS('", data_file, "')"),
    code
  ), script_file)
  rscript <- file.path(R.home("bin"), "Rscript")
  if (Sys.info()[["sysname"]] == "Darwin") {
    out   <- suppressWarnings(system2("/usr/bin/time", c("-l", rscript, script_file), stdout = FALSE, stderr = TRUE))
    bytes <- as.numeric(sub("^\\s*([0-9]+)\\s+maximum resident set size.*$", "\\1", grep("maximum resident set size", out, value = TRUE)))
    return(bytes / 2^20)
  } else {
    out <- suppressWarnings(system2("/usr/bin/time", c("-v", rscript, script_file), stdout = FALSE, stderr = TRUE))
    kb  <- as.numeric(sub("^.*Maximum resident set size \\(kbytes\\): ([0-9]+).*$", "\\1", grep("Maximum resident set size", out, value = TRUE)))
    return(kb / 2^10)
  }
}
```

``` r

memory <- data.frame(
  task = c(
    "Load flipFISH and data only",
    "misread.qc, maxHam = 1",
    "misread.qc.DG, maxHam = 1, N_cells = 300",
    "misread.qc, maxHam = 3"
  ),
  peak_Mb = c(
    peak_memory_Mb("invisible(NULL)"),
    peak_memory_Mb("qc <- misread.qc(d$STdata, d$codebook, maxHam = 1, n_forks = 1, maxeval = 3, verbose = FALSE)"),
    peak_memory_Mb("qc <- misread.qc.DG(d$STdata, d$codebook, maxHam = 1, n_forks = 1, N_cells = 300, FR_search = 2, burnin = 2, resamples = 2, max_calls_per_step = 3, max_step_size = 0.02, fliprate_priors = list(sd10 = 0.05, sd01 = 0.1), verbose = FALSE)"),
    peak_memory_Mb("qc <- misread.qc(d$STdata, d$codebook, maxHam = 3, n_forks = 1, max_flips = 4, maxeval = 1, verbose = FALSE)")
  )
)
knitr::kable(memory, digits = 0, col.names = c("Task", "Peak memory (Mb)"))
```

| Task                                     | Peak memory (Mb) |
|:-----------------------------------------|-----------------:|
| Load flipFISH and data only              |              153 |
| misread.qc, maxHam = 1                   |              209 |
| misread.qc.DG, maxHam = 1, N_cells = 300 |              178 |
| misread.qc, maxHam = 3                   |              287 |

Neither method is memory-hungry. Subtracting the first row, which is the
cost of an R session with the package and data loaded, each needs on the
order of a hundred megabytes at maxHam = 1. The CP method’s largest
structure is the matrix of derivatives of every barcode’s expected count
with respect to every parameter (819\times 1{,}568 numbers, a few copies
of which are held at once). The DG method’s is the batch of Gaussian
draws for the most numerous barcode. The last row shows the cost of a
larger table of correctable reads, which grows quickly with maxHam, from
about 24{,}000 entries at maxHam = 1 to about 710{,}000 at maxHam = 3,
the largest value this codebook allows. Forks are created by the
operating system as copies of the parent process which share its memory
until they write to it, so the table is not duplicated for each fork.

## Which to use?

For estimating PPV, misread.qc. It is faster, it is deterministic (the
same input gives the same output, with no chain to tune or diagnose), it
fits real data far more closely, and its accuracy can be [benchmarked
against known ground
truth](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md).

The DG method is the more literal model of the physical process, in
which correlated luminance noise is thresholded into bits, and it makes
no assumption about how the conditional probability of a flip depends on
earlier flips. Its weakness is the search: a random walk through this
many dimensions, steered by a noisy and expensive score. Where it earns
its place is as an independent check. The two models agree exactly when
bits flip independently, which is a strong test of both, and a
simulation of dichotomized Gaussian spots is a way of generating data
with known truth which the conditional probability model did not itself
produce.
