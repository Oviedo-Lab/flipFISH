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
  correlations by minimizing the resulting objective with L-BFGS, a
  gradient-based quasi-Newton optimizer.

This tutorial reviews the math behind each method, shows the pieces at
work in code, checks numerically where the two agree and where they come
apart, and benchmarks their run time and memory use.

## Common ground

Both methods start from the same picture. A codebook \mathcal{C} is an
n\times m matrix of ones and zeros, with one row for each of n barcodes
and one column for each of m bits. A spot which holds a molecule has
some true barcode b=\langle b_1,\ldots,b_m\rangle from \mathcal{C}, and
is *read* as a series of bits r=\langle r_1,\ldots,r_m\rangle. Bit j has
*flipped* if r_j\neq b_j. Two rates describe how often that happens for
bit j: f^{\downarrow}\_j = \mathrm{P}(r_j = 0\mid b_j = 1)
f^{\uparrow}\_j = \mathrm{P}(r_j = 1\mid b_j = 0) the rate of
1\rightarrow 0 flips and the rate of 0\rightarrow 1 flips. (In the
package’s output these are named rate10_bitj and rate01_bitj.) Flips of
different bits need not be independent, and each method has a set of
pairwise *bit-flip correlations* to capture this, two for each pair of
bits j\>k: one, c^{1}\_{jk}, which applies to barcodes with b_j=1, and
another, c^{0}\_{jk}, which applies to barcodes with b_j=0. That makes
2m flip rates and m(m-1) correlations, for m(m+1) parameters. As we’ll
see, the two methods mean somewhat different things by “correlation”.

Not every decoded spot is a molecule. Autofluorescence, unbound probe,
or the light of neighboring molecules can lead a decoder to call a
barcode where there is no molecule of any gene in the panel. Both
methods treat such *background* with the parameters already introduced.
A spot is a location in the tissue which is read; it is *occupied* if it
holds a molecule and *empty* if it doesn’t. An empty spot has a true
series of bits too, namely all 0s, which we write \mathbf{0} and which
is not a barcode. Each of its bits may flip from 0 to 1 at the rate
f^{\uparrow}\_j, with the correlations c^{0}\_{jk} which apply to bits
that are truly 0, and if enough of them flip, the spot is decoded as
some barcode. Background thus adds a single parameter, the number of
empty spots, which we write k_T(\mathbf{0}), for m(m+1)+1 in all.

A read r is then *decoded*. The spot is labelled with the barcode
nearest to r, provided that barcode is within maxHam bit flips of r and
no other barcode is just as near; otherwise it’s thrown out. Each spot
can thus contribute to up to three counts: the *read count* k_r(b) of
spots read as exactly b, the *corrected count* k_c(b) of spots labelled
b after decoding, and the *hit count* k_h(b) of spots labelled b whose
true barcode is b. A spot labelled b which is not a hit is either a
*misread* (a molecule of another gene) or background (an empty spot).
The quantity we’re after is \mathrm{PPV}(b) = \frac{k_h(b)}{k_c(b)} The
corrected count is observed. The hit count is not, which is why a model
is needed.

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
input are for. The mean is the observed rate per cell less background,
scaled up for spots lost in decoding. The variance is not the observed
variance as it stands: an observed count which is Poisson with a
gamma-distributed rate has a variance equal to its mean plus the
variance of that rate, so the observed mean is subtracted first, and
what is left is scaled by the square of the factor which took the
observed rate to \lambda_g. A gene whose variance across cells does not
exceed its mean gets plain Poisson counts. Blanks are given a true count
of zero.

Empty spots are simulated in just the same way as molecules. Their
thresholds and their matrix \Sigma\_{\mathbf{0}} are built from the
0\rightarrow 1 flip rates and the correlations c^{0}\_{jk}, the number
of empty spots proposed for the run is scaled down to the N simulated
cells, and that many spots are drawn, thresholded, and decoded. Those
which are decoded as a barcode are its background spots.

Two adjustments are needed. The observed rate of a gene is the rate at
which spots were decoded *as* that gene, and some of those are
background, so the background just simulated on its barcode, per cell,
is subtracted from it first (with a floor of zero). And some of a gene’s
own spots are lost to bit flips, so the true rate must have been higher
than what’s left. The method estimates the proportion d of spots which
survive decoding as the probability of having no more flips than the
decoder can always correct, treating the number of flips in a spot as
Poisson-distributed with mean m\bar{f}, where m is the number of bits in
a barcode (as [above](#common-ground)) and \bar{f} is the average flip
rate over the bits of a typical barcode. The mean \lambda_g is then set
to the observed rate of gene g, less background, divided by d.

That gives every gene the same factor, 1/d, so these starting true
counts are *scaled*, in the terms introduced [below](#true-counts) for
misread.qc: proportional to observed counts less background. By default
the DG method then *fits* them, as misread.qc does. The simulation is
run, and the rate of each gene is multiplied by the ratio of the hits it
still needs (its observed count less the misreads and background which
landed on its barcode) to the hits it got, or set to zero if it needs
none; this is repeated, on the same random numbers, three times in all.
(With control = list(fitted_true_counts = FALSE) the true counts stay
scaled, with the factor computed anew for every set of flip rates the
search tries.)

With true counts in hand, each spot is drawn and thresholded as
described above, looked up in the correction table, and tallied.

### Searching for flip rates

A single simulation tells us what counts to expect from one particular
set of flip rates and correlations. To find the flip rates and
correlations which best explain the observed counts, misread.qc.DG runs
a Markov chain Monte Carlo search with simulated annealing (MCMCSA). At
each step of the chain:

1.  New values are proposed for a random tenth of the bits and of the
    pairs of bits, by adding Gaussian noise to their current values, and
    for the number of empty spots (on a log scale).
2.  A simulation is run with the proposed values, and another with the
    current values *on the same random numbers*, so that the two differ
    through their parameters and not through the luck of their draws.
    Each is scored by the mean squared log error (msle) between
    simulated and observed corrected counts, weighted and normalized as
    in misread.qc, plus the same prior and dispersion penalties. True
    counts are fitted, as in misread.qc: within each simulation, the
    rate of every gene is adjusted until its simulated count matches its
    observed count, so the score is carried almost entirely by the
    blanks.
3.  The proposal is accepted if its score is better than the current
    one. If it’s worse by \Delta, it’s accepted anyway with probability
    \exp(-\Delta/T), for a “temperature” T. Otherwise the proposal is
    discarded and a new one is made. A step of the chain is complete
    only when a proposal is accepted.

The chain has three phases. The first (FR_search) is a rough search for
the right overall level of the flip rates, in which simulated and
observed counts are compared only by rank (the largest simulated count
against the largest observed count, and so on). The second (burnin)
starts where the first ended, with the correlations set back to zero and
counts now compared barcode by barcode. In the third (resamples) the
temperature is held fixed. Only this last phase is used for the results.
It begins with its first accepted proposal, and here, as in a textbook
Metropolis chain, the current parameters and their simulated counts are
recorded again each time a proposal is rejected, so that each is
weighted by how long the walk stays there. Each reported count and
parameter is its median over these records, and the interval reported
for PPV is the central 95% of the PPV values among them. (Results listed
step by step have one entry per accepted proposal; records_by_step gives
the number of times each was recorded.)

The temperature is what makes or breaks a walk like this, and it’s worth
seeing why. A walk held at temperature T doesn’t sit at the minimum of
its score. It sits above it, by about T/2 for every direction in which
the score curves. With 344 flip rates and correlations walked (not
counting the number of empty spots, and with the pairs of bits which
share neither an imaging round nor a color channel held at zero), a
temperature of even 0.006 (about the size of the simulation noise in the
score for these data) leaves the walk more than one unit above the
minimum, when a good fit has a score near 0.05. The prior penalty makes
the same point exactly: a parameter about which the data say nothing
gets spread by the walk to a variance of

\frac{nT}{2w\_{\mathrm{prior}}}

in units of its prior variance, for n the number of parameters and
w\_{\mathrm{prior}} the weight on the prior penalty. So the temperature
is set in three parts:

- Over the flip-rate search, it falls from 5 times to 0.5 times the
  simulation noise of the score, which is measured at the start.
- Over burn-in, it falls from 5 times the noise (measured again) to
  0.02/n, at which the walk sits about 0.01 above the minimum. Here the
  walk is an optimizer.
- For resampling, it is held at 2w\_{\mathrm{prior}}/n, the one
  temperature at which the walk spreads an unconstrained parameter by
  exactly its prior. Here the walk is a sampler, and the score is
  expected to sit a little higher than where burn-in left it.

This reasoning is exact for a Metropolis chain at equilibrium on a score
computed without noise, and the walk is not quite that. It keeps
adjusting the size of its proposals through resampling, its score comes
from simulations (running the two on the same random numbers shrinks the
noise in their comparison, but doesn’t remove it), and its resampling
phase is short compared to how slowly it wanders (see the caution about
intervals below). So the reasoning is a good guide to setting the
temperatures, but not a description of what the resampled steps are a
sample of.

The size of the proposals falls over each of the first two phases as
well (from a standard deviation of 0.01 to 0.002, by default), and every
ten steps or so it is nudged down if fewer than 20\\ of proposals are
being accepted, and up if more than 30\\ are. The weight of a blank’s
count in the score is 10, as in the conditional probability fits
(strictly, it is capped at the number of genes per blank plus one, which
for this codebook is 8.36, at the start of each of the first two phases,
and rises to 10 over the phase).

This is the walk as of version 1.4 of the package, and it is the one
used in the paper. (In versions 1.2 and 1.3 resampling counted each
accepted proposal once, however long the walk stayed there; control =
list(count_rejections = FALSE) gives that walk.) The walk of earlier
versions (control = list(legacy = TRUE)) took its temperatures from
fixed defaults, 0.2 falling to 0.01, which are far above the differences
in score that separate good parameters from poor ones for a codebook of
this size. It accepted nearly every proposal and wandered, without
lowering its score at all.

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
at c\_{jk}=-1, the chance is halved, as 1/(1+1)=1/2. A third consequence
is that the model depends on the order of the bits (here, the order of
the codebook’s columns): with nonzero correlations, relabeling the bits
changes the transformation rates. The DG model has no such dependence.
As shown below, the two models make the same predictions when flips are
independent and differ little at correlations of the size fitted to real
data, and the paper finds the two methods’ estimates of PPV close on the
same real data, which suggests the dependence is small in practice; it
has not been tested directly by refitting with the bits reordered.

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

None of this requires b to be a barcode. For an empty spot, b is the
series of all 0s: T(\mathbf{0}\rightarrow r) is the probability that an
empty spot is read as r, every bit which is 1 in r is a flip, every flip
rate is a 0\rightarrow 1 rate, and every correlation is a c^{0}\_{jk}.

### Expected counts

Expected counts can be computed by adding up transformation rates.
Suppose the true count of each barcode b' in the codebook is k_T(b') and
the number of empty spots is k_T(\mathbf{0}), and let
\mathcal{D}^{-1}(b) be the set of all reads which the decoder corrects
to b (including b itself). The expected corrected count of b is the sum,
over every true series b' (each barcode, and the series of all 0s) and
every read r which would be corrected to b, of the number of spots with
true series b' expected to be read as r: \mathrm{E}\[k_c(b)\] =
\sum\_{b'\in\mathcal{C}\cup\\\mathbf{0}\\}\left(k_T(b')\sum\_{r\in\mathcal{D}^{-1}(b)}T(b'\rightarrow
r)\right) The expected read count is the same sum restricted to the
single read r=b, the expected hit count is the same sum restricted to
the single true barcode b'=b, and the expected *background count*, which
we write \mathrm{E}\[k_0(b)\], is the same sum restricted to the empty
spots, b'=\mathbf{0}: \mathrm{E}\[k_r(b)\] =
\sum\_{b'\in\mathcal{C}\cup\\\mathbf{0}\\}k_T(b')\\T(b'\rightarrow b)
\mathrm{E}\[k_h(b)\] =
k_T(b)\sum\_{r\in\mathcal{D}^{-1}(b)}T(b\rightarrow r)
\mathrm{E}\[k_0(b)\] =
k_T(\mathbf{0})\sum\_{r\in\mathcal{D}^{-1}(b)}T(\mathbf{0}\rightarrow r)
What’s left of the expected corrected count, once hits and background
are taken away, is the expected count of misreads. misread.qc returns
the background and misread shares of each barcode’s expected count
separately; one minus PPV is their sum.

For the codebook used in these tutorials, with four 1s in every barcode
and single-bit correction, an empty spot becomes a background spot of b
in one of three ways: exactly the four bits of b flip (an exact read),
exactly three of them do (a read with one bit missing), or all four and
one other do (a read with one bit added). For a real codebook these sums
have a great many terms, nearly all of them negligible, as most reads
which would be corrected to b are many flips away from most other
barcodes b'. The argument max_flips of misread.qc skips any term which
would require more than that many flips.

### True counts, fitted or scaled

The true counts k_T are not known, except for blanks, which have a true
count of zero. For genes they must come from somewhere, and misread.qc
offers two options. (The number of empty spots is not known either, but
it’s a parameter, estimated with the flip rates under both options.)

**Fitted true counts** (the default). The formula above for the expected
corrected count is linear in the true counts. Write A(b'\rightarrow b)
for the probability that a spot with true series b' is decoded as b,
i.e., for the inner sum: A(b'\rightarrow
b)=\sum\_{r\in\mathcal{D}^{-1}(b)}T(b'\rightarrow r) The expected
corrected count of a barcode b is then: \mathrm{E}\[k_c(b)\] =
\sum\_{g}\left(k_T(g)\\A(g\rightarrow b)\right) +
k_T(\mathbf{0})\\A(\mathbf{0}\rightarrow b) where the sum runs over the
genes only, as blanks have no true spots, and the last term is the
expected background on b. For any given flip rates, correlations, and
number of empty spots, then, we can ask, for every gene g, for the true
counts at which the expected count of g equals its observed count:
\sum\_{g'}\left(k_T(g')\\A(g'\rightarrow g)\right) +
k_T(\mathbf{0})\\A(\mathbf{0}\rightarrow g) = k_c(g) That’s one linear
equation for each gene, and so as many equations as there are unknowns.
One further condition is needed, which is that a count cannot be
negative. Suppose the misreads which the model expects to land on gene g
from the other genes, together with the background it expects there,
come to more than the observed count of g. Then the equation for g could
be satisfied only by a negative true count. The nearest admissible value
is zero, and its true count is set to that. Its expected count is then
nothing but those misreads and that background, which by supposition
come to more than its observed count. The model is left expecting more
spots of g than were seen, and no choice of true count for g can bring
that down any further. So for every gene, one of two things holds.
Either: k_T(g)\>0\\ \text{ and }\\ \mathrm{E}\[k_c(g)\]=k_c(g) or:
k_T(g)=0\\ \text{ and }\\ \mathrm{E}\[k_c(g)\]\geq k_c(g) flipFISH finds
the solution by sweeping through the genes, updating the true count of
each in turn to satisfy its own equation given the current true counts
of the others (or to zero, if that would take a negative value), and
repeating until nothing changes. As a spot is far more likely to be
decoded as its own barcode than as any other one, each gene’s equation
is dominated by its own true count, and a handful of sweeps is enough.

The true counts are solved for afresh at every set of parameters the
optimizer tries. They are functions of those parameters, not extra
parameters. Two consequences are worth drawing out.

The first concerns PPV, and what an estimate of it rests on. A gene with
a positive true count has an expected corrected count equal to its
observed count. Its expected hits, misreads, and background thus add up
to exactly the spots observed, and its PPV is one minus the misreads and
background which the model expects on its barcode, taken as a share of
its *observed* count. A gene whose spots the model can account for
wholly as misreads and background gets a true count of zero, and with it
a PPV of exactly zero. And the estimate for a gene comes to rest on a
single quantity, the number of false spots expected on its one barcode.
For a gene with few spots, a small error in that number is a large error
in PPV.

The second concerns what the fit is fitted to. The genes with positive
true counts are matched exactly and contribute nothing to the objective
function described next. What’s left to fit are the blanks and the genes
with a true count of zero. The gene counts still matter, as they
determine the true counts and so the misreads landing on every blank,
but it’s the blanks which steer the search.

**Scaled true counts** (fitted_true_counts = FALSE). This is the option
with which the method began. The true count of every gene is taken to be
its observed corrected count, less the background expected on its
barcode (with a floor of zero), multiplied by a single factor s to make
up for the spots lost in decoding:
k_T(g)=s\\\max\left(k_c(g)-\mathrm{E}\[k_0(g)\],\\0\right) The factor s
is computed once, before fitting. A set of flip rates is drawn from the
prior, the corrected counts expected under them are computed with the
observed gene counts standing in for the true counts, and s is the
number of spots which went in divided by the number which came out. The
factor settles in advance how many spots the model takes to have been
lost in decoding, and the overall level of the fitted flip rates has to
agree with it, whatever the data say. And scaling builds in an
assumption, that true counts are proportional to observed counts less
background. For a gene which is well expressed that’s close enough. For
a gene whose observed count is mostly misreads of other genes, it’s not:
the misreads are scaled up along with everything else and counted as
evidence of true expression. With scaled true counts every barcode, gene
or blank, contributes to the objective.

Fitted true counts became the default in December 2026; the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#fitting-the-true-counts)
says why.

### Fitting

Because the expected counts are an explicit function of the flip rates,
the correlations, and the number of empty spots, so are their
derivatives. misread.qc uses these to minimize the mean squared log
error between expected and observed corrected counts: \mathrm{msle} =
\frac{1}{\sum_b
w_b}\sum\_{b\in\mathcal{C}}w_b\left(\log\left(\mathrm{E}\[k_c(b)\]+1\right)-\log\left(k_c(b)+1\right)\right)^2
with a quasi-Newton optimizer, L-BFGS (as implemented in
[NLopt](https://nlopt.readthedocs.io/)). The weight w_b is one for genes
and weights\$blank for blanks. Optional penalty terms can be added to
the objective: a Gaussian prior on the parameters (weights\$prior), a
penalty on the spread of the correlations deviating from what the prior
expects (weights\$dispersion), a second msle term for read counts, if
uncorrected counts are available (weights\$erc), and a penalty on
correlations which the DG method could not realize as a valid
correlation matrix (weights\$feasibility). The number of empty spots has
no prior. It starts at the value at which background would account for
half of the observed blank counts.

Two of these terms need a word. The read-count term is best left off for
now: a real decoder turns background into exact reads far more often
than flips from all 0s can, and a fit asked to reproduce the read counts
distorts its other parameters trying (see the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#background)).
The feasibility term measures how far the fitted correlations are from
the closest set the DG method could deliver with any valid correlation
matrices, once they are converted to correlations between reads (see
[below](#correlated-flips)). It is the mean squared difference between
the two sets, over pairs of bits and barcodes, so it is zero when every
correlation can be delivered and grows smoothly from there. The CP model
itself needs no such check, as it’s a valid probability model whatever
its correlations are, and the term is off by default. The same measure
can be read off any finished fit with feasibility.check. misread.qc.DG
offers the same term, also off by default; its correlations are between
reads already, and are used as they stand.

With fitted true counts, the default, there is one more link in the
chain: the true counts move when the parameters do, and the derivatives
of the objective account for that movement. (It comes down to solving
one more set of linear equations at each evaluation.)

The same derivatives give a confidence interval for PPV by the delta
method. The curvature of the msle at the optimum gives an approximate
covariance matrix for the fitted parameters, and the derivatives of
\mathrm{PPV}(b)=\mathrm{E}\[k_h(b)\]/\mathrm{E}\[k_c(b)\] with respect
to the parameters translate that covariance into a variance for PPV. The
result is a heuristic rather than a textbook interval: it is scaled by
the final value of the objective without dividing by residual degrees of
freedom, which makes it wider, while the directions the counts can’t
constrain are left out of it, and the prior’s pull on the estimates is
not a variance, which make it narrower. How the two balance out can only
be measured, and the [benchmarks
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md)
does so.

## Do the two models agree?

The two methods rest on different models of how bit flips come about.
Before comparing what they say about real data, we can compare the
models themselves. If both are handed the same flip rates, the same
correlations, the same true counts, and the same number of empty spots,
do they predict the same read, corrected, and hit counts?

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
bit_org            <- read.csv(system.file("extdata", "bit_organization.csv", package = "flipFISH"))
bit_org            <- bit_org[order(bit_org$bitNumber), ]
```

For true counts, we take each gene’s observed count and give each blank
zero. We stipulate two million empty spots, about the number fitted to
these data below. For flip rates, we draw a value for each bit from a
normal distribution centered on 0.03:

``` r

codebook_matrix               <- as.matrix(codebook)
storage.mode(codebook_matrix) <- "integer"
is_blank                      <- grepl("Blank", rownames(codebook))
true_counts                   <- as.integer(ifelse(is_blank, 0, STdata$counts))
m                             <- ncol(codebook)
n_pairs                       <- m * (m - 1) / 2
n_empty                       <- 2e6

set.seed(123)
f10 <- pmax(rnorm(m, 0.03, 0.01), 0.005)
f01 <- pmax(rnorm(m, 0.03, 0.01), 0.005)
```

The following function runs all three computations for a given set of
parameters and returns the PPV of each gene barcode under each:

``` r

forward_compare <- function(
    parameters,                  # flip rates and correlations: f10, f01, c1, c0
    parameters_DG = parameters,  # the same, as given to the DG simulation (see "Correlated flips")
    n_forks = 4
  ) {
    expected  <- flipFISH:::mQC_expected_at(parameters, true_counts, codebook_matrix, 1L, n_forks, 6L, n_empty)
    sim_DG    <- flipFISH:::mQC_simulate_at(parameters_DG, true_counts, codebook_matrix, 1L, n_forks, 99L, TRUE, n_empty)
    sim_CP    <- flipFISH:::mQC_simulate_at(parameters, true_counts, codebook_matrix, 1L, n_forks, 99L, FALSE, n_empty)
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
each bit flips independently at its own rate, at spots with a molecule
and at empty spots alike. The simulated counts should then match the
expected counts, up to sampling noise, whichever way the spots are
drawn.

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
##    14697    14581    14560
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
## 0.0064 0.0065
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

With nonzero correlations, the models no longer mean the same thing by
their parameters. In the DG model, c\_{jk} is the correlation
coefficient between the *reads* of bits j and k. In the CP model,
c\_{jk} sets how much a *flip* of bit k multiplies the chance of a flip
of bit j. Two differences follow.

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

So the same numbers describe different patterns of dependence in the two
models. To compare the models fairly, the DG simulation should be asked
for the dependence the CP model has, in its own unit. For a pair of bits
with the same true value, the conversion has a closed form. In the CP
model, bit j flips with probability f_j if bit k didn’t flip and with
probability f_j/(1-c) if it did. The chance that j flips at all is then
p_j=f_j\left(1+f_kc/(1-c)\right), and the Pearson correlation between
the two flips is \phi =
\frac{f_jf_k(1-f_k)\\c}{(1-c)\sqrt{p_j(1-p_j)\\f_k(1-f_k)}} which is
roughly \sqrt{f_jf_k}\\c/(1-c). For two bits with the same true value, a
correlation between flips is a correlation between reads, so \phi is the
value to give the DG model. For the two bits above, flipping at 0.03
with a CP correlation of 0.2, it comes to about 0.0075.

``` r

# CP correlations as correlations between reads, pair by pair. The correlations are stored pair by pair,
# for bits i > j, at position (i - 1)(i - 2)/2 + j; c1 applies when bit i is truly 1, c0 when it's truly 0.
flip_correlation <- function(f_j, f_k, c) {
  p_j <- f_j * (1 + f_k * c / (1 - c))
  f_j * f_k * (1 - f_k) * c / ((1 - c) * sqrt(p_j * (1 - p_j) * f_k * (1 - f_k)))
}
pairs    <- which(lower.tri(matrix(0, m, m)), arr.ind = TRUE)
pairs    <- pairs[order(pairs[, 1], pairs[, 2]), ]
cp_to_dg <- function(parameters) {
  f10 <- parameters[1:m]
  f01 <- parameters[m + 1:m]
  c1  <- parameters[2 * m + 1:n_pairs]
  c0  <- parameters[2 * m + n_pairs + 1:n_pairs]
  c(
    f10, f01,
    flip_correlation(f10[pairs[, 1]], f10[pairs[, 2]], c1),
    flip_correlation(f01[pairs[, 1]], f01[pairs[, 2]], c0)
  )
}
```

The conversion is approximate, in two ways. It treats one pair at a
time, while in the CP model the chance of a flip is multiplied once for
every earlier bit which flipped. And it can’t be right for a pair of
bits with different true values, where, as just described, a correlation
between reads has the opposite sign to a correlation between flips.

Let’s see how the models compare as the correlations grow, both ways:
with the DG simulation given the converted correlations, and with it
given the same numbers as the CP model. We draw the correlations from a
normal distribution with mean zero, and increase its standard deviation
step by step:

``` r

set.seed(456)
corr_draw <- rnorm(2 * n_pairs)
corr_sds  <- c(0, 0.02, 0.05, 0.1, 0.2)
drift     <- do.call(rbind, lapply(corr_sds, function(s) {
  parameters <- c(f10, f01, pmin(pmax(s * corr_draw, -0.9), 0.9))
  fc         <- forward_compare(parameters, cp_to_dg(parameters))  # DG given converted correlations
  fc_same    <- forward_compare(parameters)                        # DG given the same numbers
  data.frame(
    corr_sd           = s,
    DG_vs_expected    = mean(abs(fc$PPV_sim_DG - fc$PPV_expected)),
    DGsame_vs_expected = mean(abs(fc_same$PPV_sim_DG - fc_same$PPV_expected)),
    CP_vs_expected    = mean(abs(fc$PPV_sim_CP - fc$PPV_expected)),
    blanks_expected   = attr(fc, "blank_totals")[["expected"]],
    blanks_DG         = attr(fc, "blank_totals")[["sim_DG"]],
    blanks_DGsame     = attr(fc_same, "blank_totals")[["sim_DG"]]
  )
}))
knitr::kable(
  drift, digits = c(2, 4, 4, 4, 0, 0, 0),
  col.names = c(
    "sd of correlations", "mean |PPV diff|, DG sim", "mean |PPV diff|, DG sim, same numbers", "mean |PPV diff|, CP sim",
    "blank spots, expected", "blank spots, DG sim", "blank spots, DG sim, same numbers"
  )
)
```

| sd of correlations | mean \|PPV diff\|, DG sim | mean \|PPV diff\|, DG sim, same numbers | mean \|PPV diff\|, CP sim | blank spots, expected | blank spots, DG sim | blank spots, DG sim, same numbers |
|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.0064 | 0.0064 | 0.0065 | 14697 | 14581 | 14581 |
| 0.02 | 0.0065 | 0.0390 | 0.0065 | 14674 | 14531 | 14236 |
| 0.05 | 0.0069 | 0.0525 | 0.0066 | 14676 | 14517 | 16561 |
| 0.10 | 0.0074 | 0.0561 | 0.0064 | 14781 | 14517 | 16512 |
| 0.20 | 0.0101 | 0.0611 | 0.0065 | 15443 | 14378 | 15143 |

The spots simulated from the CP model’s own conditional probabilities
track the expected values at every level of correlation, as they must.
So, very nearly, do the spots simulated as dichotomized Gaussians, once
the correlations are converted: the PPV of a typical barcode differs
from the CP model’s expectation by about 1 percentage points when the
correlations have a standard deviation of 0.2, against 0.6 when there
are none. Given the same numbers unconverted, the DG simulation drifts
away at once: by 3.9 points at a standard deviation of 0.02, which is
about the spread of the correlations fitted to real data below, and by
6.1 points at 0.2.

Two things are worth taking from this. The models themselves are close:
asked for the same dependence, they predict nearly the same counts, and
what difference remains at strong correlations is within what the limits
of the conversion would lead one to expect. But their parameters are not
interchangeable. A correlation between reads is far stronger dependence
than a CP correlation of the same size, which is why the default prior
on correlations of misread.qc.DG is a tenth as wide as that of
misread.qc. Either way, flip rates do most of the work in determining
PPV, and correlations are a correction to it.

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
    bit_org = bit_org,
    maxHam  = 1,
    weights = list(blank = 10, prior = 0.5, dispersion = 0.5),
    verbose = FALSE
  )
)
cat(
  "Elapsed time (seconds):", round(time_CP[["elapsed"]]),
  "\nFinal msle:", round(qc_CP$msle, 4),
  "\nFitted number of empty spots:", format(round(qc_CP$empty_sites), big.mark = ",")
)
```

``` scroll-output
## Elapsed time (seconds): 97 
## Final msle: 0.0636 
## Fitted number of empty spots: 1,783,452
```

True counts can be scaled instead of fitted (see [above](#true-counts)),
and we also fit the CP method that way, for reference:

``` r

time_CP_scaled <- system.time(
  qc_CP_scaled <- misread.qc(
    STdata, codebook,
    bit_org            = bit_org,
    maxHam             = 1,
    weights            = list(blank = 10, prior = 0.5, dispersion = 0.5),
    fitted_true_counts = FALSE,
    verbose            = FALSE
  )
)
cat("Elapsed time (seconds):", round(time_CP_scaled[["elapsed"]]), "\nFinal msle:", round(qc_CP_scaled$msle, 4))
```

``` scroll-output
## Elapsed time (seconds): 104 
## Final msle: 0.0943
```

The two msle values are not comparable. With fitted true counts the
genes are matched exactly, so what remains is the error on the blanks
and on the genes given a true count of zero; with scaled true counts
every barcode contributes.

### Fitting by simulation

Now the same data with misread.qc.DG. Its defaults are the settings of
the walk used in the paper, so the only things to choose are the length
of the chain (the number of steps in each of its three phases) and the
size of each simulation (the number of cells, N_cells). This is the call
for one of the paper’s chains:

``` r

qc_DG <- misread.qc.DG(
  STdata, codebook,
  bit_org   = bit_org,
  maxHam    = 1,
  N_cells   = 3000,
  FR_search = 500,
  burnin    = 3000,
  resamples = 1000,
  seed      = 101
)
```

We don’t run it here, because it takes over a day. Each step needs
several simulations of 3{,}000 cells (two for every proposal, each
repeated to fit the true counts, and about four proposals for every one
accepted), and there are 4{,}500 steps. Four such chains were run for
the paper, differing only in their seeds (101, 202, 303, and 404), on
sixteen forks each of a 64-thread workstation. Their results are stored
alongside the source of this tutorial (in the folder
vignettes/articles/dg_chains of the package’s repository, not in the
installed package), trimmed to keep them small: the PPV of every gene at
every step is replaced by its mean over genes at each step. The chains
shown here were run before version 1.4, so their results count each
accepted proposal once; they are to be replaced by chains run with
version 1.4. We load them:

``` r

dg_seeds  <- c(101, 202, 303, 404)
dg_chains <- lapply(dg_seeds, function(s) readRDS(sprintf("dg_chains/chain_%d.rds", s)))
names(dg_chains) <- paste("Chain", 1:4)
stopifnot(all(sapply(dg_chains, function(x) isTRUE(all.equal(x$STdata[rownames(STdata), "counts"], STdata$counts))))) # same data as above
qc_DG <- dg_chains[[1]]
cat("Hours per chain:", paste(round(sapply(dg_chains, function(x) x$minutes) / 60), collapse = ", "))
```

``` scroll-output
## Hours per chain: 28, 26, 28, 26
```

The first thing to check with any Markov chain is whether it settled.
The function plot_MCMCsteps traces one chain’s progress over its steps,
with dashed lines marking the boundaries between its three phases:

``` r

plot_MCMCsteps(qc_DG) + white_bg
```

![](tutorial_methods_files/figure-html/plot_MCMCsteps_paper-1.png)

The top panel shows the data term of the score, i.e., the score without
its penalties. During the flip-rate search it is low and means little,
as counts are matched by rank. It jumps when burn-in begins and counts
are matched barcode by barcode, and then falls steadily as the walk
cools.

Here is the whole walk for all four chains, with the number of empty
spots added:

``` r

walk_panels <- c("msle (data term)", "Empty spots (millions)", "Mean flip rate (1>0)", "Mean flip rate (0>1)", "Mean PPV (genes)")
walk_df <- do.call(rbind, lapply(names(dg_chains), function(n) {
  x       <- dg_chains[[n]]
  n_steps <- length(x$msle_data)
  data.frame(
    chain = n,
    step  = rep(seq_len(n_steps), times = 5),
    value = c(x$msle_data, x$empty_sites_by_step / 1e6, x$rate10_mean_by_step, x$rate01_mean_by_step, rowMeans(as.matrix(x$PPV_by_step))),
    panel = factor(rep(walk_panels, each = n_steps), levels = walk_panels)
  )
}))
ggplot(walk_df, aes(x = step, y = value, color = chain)) +
  geom_line(linewidth = 0.3, alpha = 0.8) +
  geom_vline(xintercept = c(qc_DG$settings$FR_search, qc_DG$settings$FR_search + qc_DG$settings$burnin) + 0.5, linetype = "dashed") +
  facet_grid(panel ~ ., scales = "free_y") +
  labs(title = "The four chains, step by step", x = "Step", y = "Value", color = NULL) +
  theme_minimal() + white_bg + theme(legend.position = "bottom")
```

![](tutorial_methods_files/figure-html/plot_DG_full_walk-1.png)

The data term traces of the four chains lie nearly on top of one
another. The other panels don’t: the chains settle on different numbers
of empty spots and different mean flip rates, which we come back to
below. And here is the data term alone over burn-in and resampling, on a
log scale:

``` r

trace_df <- do.call(rbind, lapply(names(dg_chains), function(n) {
  x <- dg_chains[[n]]
  data.frame(chain = n, step = seq_along(x$msle_data), data_term = x$msle_data)
}))
trace_df <- trace_df[trace_df$step > qc_DG$settings$FR_search, ]
# The same quantity for the CP fit: squared log error of expected against observed corrected counts, blanks weighted 10
is_blank_bc  <- grepl("Blank", rownames(qc_CP$erctc_plus))
w_bc         <- ifelse(is_blank_bc, 10, 1)
cp_data_term <- sum(w_bc * (log1p(qc_CP$erctc_plus$ecc) - log1p(STdata[rownames(qc_CP$erctc_plus), "counts"]))^2) / sum(w_bc)
ggplot(trace_df, aes(x = step, y = data_term, color = chain)) +
  geom_line(linewidth = 0.3, alpha = 0.8) +
  geom_vline(xintercept = qc_DG$settings$FR_search + qc_DG$settings$burnin + 0.5, linetype = "dashed") +
  geom_hline(yintercept = cp_data_term, linetype = "dotted") +
  scale_y_log10() +
  labs(
    title = "Data term of the score, four chains",
    x     = "Step",
    y     = "msle (data term)",
    color = NULL
  ) +
  theme_minimal() + white_bg
```

![](tutorial_methods_files/figure-html/plot_DG_chains-1.png)

``` r

cat(
  "Data term of the CP fit:", round(cp_data_term, 3),
  "\nData term of the DG chains, median over the last 50 steps of burn-in:",
  paste(round(sapply(dg_chains, function(x) median(x$msle_data[qc_DG$settings$FR_search + qc_DG$settings$burnin - 49:0])), 3), collapse = ", "),
  "\nData term of the DG chains, median over resampling:",
  paste(round(sapply(dg_chains, function(x) median(tail(x$msle_data, qc_DG$settings$resamples))), 3), collapse = ", ")
)
```

``` scroll-output
## Data term of the CP fit: 0.045 
## Data term of the DG chains, median over the last 50 steps of burn-in: 0.055, 0.061, 0.052, 0.054 
## Data term of the DG chains, median over resampling: 0.067, 0.068, 0.064, 0.063
```

The dotted line is the same quantity for the conditional probability fit
above, computed from its expected counts (it is exact, where the chains’
values come from simulations of 3{,}000 cells and so carry sampling
noise of their own). The chains come down to within about 0.01 of it by
the end of burn-in, and sit a little higher through resampling, as the
warmer temperature of that phase implies.

### Did the chains pass?

For the paper, three criteria were fixed before the four chains were
run, all of which had to be met for the result to be reported as a fit
of the dichotomized Gaussian method. They make a good checklist for any
run of this method. Each uses the simulation noise of the data term,
which the function measures at the start of burn-in and returns as the
second element of noise_sd.

1.  *Descent.* In every chain, the median data term over the last 50
    steps of burn-in is below its median over the first 50 by more than
    five times the noise.
2.  *No trend in resampling.* In every chain, its medians over the first
    and last thirds of resampling differ by less than twice the noise.
3.  *Chains agree.* The standard deviation across the chains of a gene’s
    estimated PPV is at most 0.05 for at least 95\\ of genes.

``` r

st       <- qc_DG$settings
burn     <- st$FR_search + seq_len(st$burnin)
resamp   <- st$FR_search + st$burnin + seq_len(st$resamples)
third    <- floor(st$resamples / 3)
criteria <- t(sapply(dg_chains, function(x) {
  m <- x$msle_data
  c(
    start_burnin = median(m[head(burn, 50)]),
    end_burnin   = median(m[tail(burn, 50)]),
    descent      = (median(m[head(burn, 50)]) - median(m[tail(burn, 50)])) / x$noise_sd[2],
    trend        = (median(m[tail(resamp, third)]) - median(m[head(resamp, third)])) / x$noise_sd[2]
  )
}))
knitr::kable(
  data.frame(chain = rownames(criteria), criteria), digits = c(0, 3, 3, 1, 1), row.names = FALSE,
  col.names = c("Chain", "Data term, start of burn-in", "Data term, end of burn-in", "Descent (in units of noise; must exceed 5)", "Change over resampling (in units of noise; must be within 2)")
)
```

| Chain | Data term, start of burn-in | Data term, end of burn-in | Descent (in units of noise; must exceed 5) | Change over resampling (in units of noise; must be within 2) |
|:---|---:|---:|---:|---:|
| Chain 1 | 0.299 | 0.055 | 54.7 | 1.0 |
| Chain 2 | 0.329 | 0.061 | 44.7 | 1.0 |
| Chain 3 | 0.324 | 0.052 | 50.3 | 0.1 |
| Chain 4 | 0.296 | 0.054 | 32.9 | 1.6 |

``` r

genes     <- rownames(qc_CP$erctc_plus)[!grepl("Blank", rownames(qc_CP$erctc_plus))]
ppv_DG    <- sapply(dg_chains, function(x) x$erctc_plus[genes, "PPV"])
sd_chains <- apply(ppv_DG, 1, sd)
cat(
  "Criterion 1 met:", all(criteria[, "descent"] > 5),
  "\nCriterion 2 met:", all(abs(criteria[, "trend"]) < 2),
  "\nCriterion 3 met:", mean(sd_chains <= 0.05) >= 0.95,
  "\n  Genes with a standard deviation across chains of at most 0.05:", sum(sd_chains <= 0.05), "of", length(sd_chains),
  paste0("(", round(100 * mean(sd_chains <= 0.05)), "%)"),
  "\n  Median standard deviation:", round(median(sd_chains), 3), " 95th percentile:", round(quantile(sd_chains, 0.95), 3)
)
```

``` scroll-output
## Criterion 1 met: TRUE 
## Criterion 2 met: TRUE 
## Criterion 3 met: FALSE 
##   Genes with a standard deviation across chains of at most 0.05: 516 of 721 (72%) 
##   Median standard deviation: 0.021  95th percentile: 0.106
```

The first two criteria are met, and the third is not: the chains descend
and hold steady, but they don’t agree with one another closely enough.
By the rule fixed beforehand, then, the paper does not report these
chains as a fit of the dichotomized Gaussian method, and their estimates
should not be used as one. What follows describes what the chains found,
with that caution.

### Comparing the estimates

Each chain, taken singly, is close to the conditional probability fit:

``` r

blank_names <- rownames(qc_CP$erctc_plus)[grepl("Blank", rownames(qc_CP$erctc_plus))]
is_rate     <- grepl("^rate", names(qc_CP$fliprates))
is10        <- grepl("rate10", names(qc_CP$fliprates)[is_rate])
bg_share    <- function(x) sum(x$background[blank_names, "ebc"]) / sum(x$erctc_plus[blank_names, "ecc"])
ppv_CP      <- qc_CP$erctc_plus[genes, "PPV"]
fit_row <- function(x, is_DG) {
  obs <- if (is_DG) STdata[blank_names, "rates"] * x$settings$N_cells else STdata[blank_names, "counts"]
  ppv <- x$erctc_plus[genes, "PPV"]
  fr  <- x$fliprates[is_rate]
  c(
    mean_f10      = mean(fr[is10]),
    mean_f01      = mean(fr[!is10]),
    empty_sites_M = x$empty_sites / 1e6,
    bg_share      = bg_share(x),
    blank_fit     = cor(log1p(obs), log1p(x$erctc_plus[blank_names, "ecc"])),
    median_PPV    = median(ppv, na.rm = TRUE),
    n_PPV_0.8     = sum(ppv >= 0.8, na.rm = TRUE),
    r_f10         = cor(fr[is10], qc_CP$fliprates[is_rate][is10]),
    r_f01         = cor(fr[!is10], qc_CP$fliprates[is_rate][!is10]),
    rho_PPV       = cor(ppv, ppv_CP, use = "complete.obs", method = "spearman"),
    mad_PPV       = mean(abs(ppv - ppv_CP), na.rm = TRUE)
  )
}
fit_tab <- cbind("CP fit" = fit_row(qc_CP, FALSE), sapply(dg_chains, fit_row, is_DG = TRUE))
rownames(fit_tab) <- c(
  "Mean 1>0 flip rate", "Mean 0>1 flip rate", "Empty spots (millions)", "Background, share of blank counts", "Blank fit (r)",
  "Median PPV", "Genes with PPV of at least 0.8", "1>0 rates against CP fit, r across bits", "0>1 rates against CP fit, r across bits",
  "PPV against CP fit, Spearman correlation", "PPV against CP fit, mean absolute difference"
)
fit_tab[8:11, "CP fit"] <- NA
fit_show <- apply(fit_tab, 2, function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = 3)))
fit_show[7, ] <- formatC(fit_tab[7, ], format = "d")
knitr::kable(data.frame(Quantity = rownames(fit_tab), fit_show, check.names = FALSE), row.names = FALSE, align = c("l", rep("r", ncol(fit_show))))
```

| Quantity | CP fit | Chain 1 | Chain 2 | Chain 3 | Chain 4 |
|:---|---:|---:|---:|---:|---:|
| Mean 1\>0 flip rate | 0.099 | 0.098 | 0.107 | 0.093 | 0.108 |
| Mean 0\>1 flip rate | 0.043 | 0.050 | 0.053 | 0.051 | 0.048 |
| Empty spots (millions) | 1.783 | 1.063 | 0.437 | 1.116 | 0.750 |
| Background, share of blank counts | 0.383 | 0.309 | 0.138 | 0.327 | 0.196 |
| Blank fit (r) | 0.895 | 0.894 | 0.876 | 0.892 | 0.893 |
| Median PPV | 0.698 | 0.711 | 0.702 | 0.698 | 0.697 |
| Genes with PPV of at least 0.8 | 301 | 302 | 302 | 300 | 299 |
| 1\>0 rates against CP fit, r across bits |  | 0.435 | 0.379 | 0.608 | 0.535 |
| 0\>1 rates against CP fit, r across bits |  | 0.974 | 0.976 | 0.978 | 0.954 |
| PPV against CP fit, Spearman correlation |  | 0.990 | 0.990 | 0.995 | 0.989 |
| PPV against CP fit, mean absolute difference |  | 0.037 | 0.036 | 0.025 | 0.038 |

(“Blank fit” is the correlation, across the blanks, between observed log
counts and those the model expects or simulates.) Every chain orders the
genes almost exactly as the CP fit does, with estimates of PPV that
differ from its by a few hundredths on average, and reproduces the blank
counts about as well. Here is PPV gene by gene, the mean of the four
chains against the CP fit, and then two of the chains against each
other:

``` r

ppv_df <- rbind(
  data.frame(x = ppv_CP, y = rowMeans(ppv_DG), panel = "Mean of four DG chains (y) against CP fit (x)"),
  data.frame(x = ppv_DG[, "Chain 2"], y = ppv_DG[, "Chain 3"], panel = "DG chain 3 (y) against DG chain 2 (x)")
)
ppv_df$panel <- factor(ppv_df$panel, levels = unique(ppv_df$panel))
ggplot(ppv_df, aes(x = x, y = y)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 1, alpha = 0.6, color = "skyblue4") +
  facet_wrap(~ panel) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Estimated PPV, by gene barcode", x = "Estimated PPV", y = "Estimated PPV") +
  theme_minimal() + white_bg
```

![](tutorial_methods_files/figure-html/compare_PPV-1.png)

``` r

mean_DG <- rowMeans(ppv_DG)
cat(
  "Median standard deviation across chains, by the mean estimate of the four:",
  "\n  at least 0.8:", round(median(sd_chains[mean_DG >= 0.8]), 3),
  "\n  0.2 to 0.8:  ", round(median(sd_chains[mean_DG >= 0.2 & mean_DG < 0.8]), 3),
  "\n  below 0.2:   ", round(median(sd_chains[mean_DG < 0.2]), 3),
  "\nGenes with PPV of at least 0.8 in all four chains:", sum(rowSums(ppv_DG >= 0.8) == 4), " in at least one:", sum(rowSums(ppv_DG >= 0.8) >= 1)
)
```

``` scroll-output
## Median standard deviation across chains, by the mean estimate of the four: 
##   at least 0.8: 0.006 
##   0.2 to 0.8:   0.047 
##   below 0.2:    0.063 
## Genes with PPV of at least 0.8 in all four chains: 283  in at least one: 317
```

Two cautions about this agreement. First, it is not independent
confirmation of the estimates. The two methods were given the same data,
the same prior on flip rates, the same weights, and the same way of
fitting true counts; what differs is the model of a spot and the means
of fitting it. Second, the chains disagree with one another where it
matters most. For genes of high precision they agree to within a
hundredth, but for genes of middling and low precision the estimates of
different chains differ by about 0.05 as a matter of course (chains 2
and 3, plotted above, are the two furthest apart in their account of the
background).

That account is the other thing the chains don’t agree on. They end with
quite different numbers of empty spots, all below the number in the CP
fit, and so attribute different shares of the blank counts to
background:

``` r

knitr::kable(data.frame(
  fit         = colnames(fit_tab),
  empty_sites = format(round(fit_tab["Empty spots (millions)", ] * 1e6), big.mark = ","),
  bg_share    = paste0(round(100 * fit_tab["Background, share of blank counts", ]), "%"),
  f10         = round(fit_tab["Mean 1>0 flip rate", ], 3)
), row.names = FALSE, col.names = c("Fit", "Empty spots", "Blank counts attributed to background", "Mean 1>0 flip rate"))
```

| Fit | Empty spots | Blank counts attributed to background | Mean 1\>0 flip rate |
|:---|:---|:---|---:|
| CP fit | 1,783,452 | 38% | 0.099 |
| Chain 1 | 1,062,694 | 31% | 0.098 |
| Chain 2 | 437,339 | 14% | 0.107 |
| Chain 3 | 1,115,809 | 33% | 0.093 |
| Chain 4 | 750,190 | 20% | 0.108 |

The chains with fewer empty spots have the higher 1\rightarrow 0 flip
rates, and all four reach nearly the same value of the data term. Four
chains make a pattern, not a test, but it is what one would see if the
counts pinned down the total of false spots on the blanks better than
its division between background and misreads. Whether a chain keeps hold
of the background, and whether chains from different seeds agree on it,
is worth checking whenever this method is used.

One more caution, about the intervals. Successive steps of a random walk
are strongly dependent, and the 1{,}000 accepted proposals of resampling
in one of these chains carry the information of about ten independent
draws for a typical gene. The intervals which misread.qc.DG reports for
PPV are quantiles over that phase, and can’t be relied on at this
length. Nor would they be posterior intervals at any length, for the
reasons given above under the temperature; they describe the chain.

The other plotting functions work on the output of misread.qc.DG just as
they do on the output of misread.qc. For example, here are the simulated
counts of the first chain against the observed ones:

``` r

plot_counts(qc_DG) + white_bg
```

![](tutorial_methods_files/figure-html/plot_counts_DG_paper-1.png)

One difference to keep in mind when reading this plot is that its counts
are on the scale of the simulation, here 3{,}000 cells, not the scale of
the original data (about 4{,}900 cells). The observed counts shown are
each barcode’s observed rate per cell multiplied by N_cells. With fitted
true counts the genes sit on the diagonal by construction, as they do
for the conditional probability fit in the [basic
demo](https://oviedolab.org/flipFISH/articles/tutorial_basic.html#did-the-model-fit),
and the fit is to be judged by the blanks.

As for the two CP fits, they order the genes almost identically (a rank
correlation of 0.99) and differ in level, with scaled true counts giving
estimates which are higher by 0.08 on average. Which level is nearer the
truth is not something real data can settle. The [benchmarking
tutorial](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md)
takes it up with simulations.

## Benchmarks

How do the two methods compare in cost? The fits above give one data
point each. The conditional probability fits were made on the machine
used to build this tutorial (one after another, with other work possibly
running, so their times are a rough guide only); the chains of the
dichotomized Gaussian method were run for the paper on a workstation.

``` r

knitr::kable(data.frame(
  method  = c("misread.qc (conditional probabilities), fitted true counts", "misread.qc (conditional probabilities), scaled true counts", "misread.qc.DG (dichotomized Gaussians), one chain"),
  work    = c("L-BFGS, up to 500 evaluations", "L-BFGS, up to 500 evaluations", "MCMCSA, 4,500 steps of 3,000 cells"),
  machine = c("this one", "this one", "64-thread workstation, 16 forks"),
  elapsed = c(
    paste(round(time_CP[["elapsed"]] / 60, 1), "minutes"), paste(round(time_CP_scaled[["elapsed"]] / 60, 1), "minutes"),
    paste(paste(range(round(sapply(dg_chains, function(x) x$minutes) / 60)), collapse = " to "), "hours")
  )
), col.names = c("Method", "Work done", "Machine", "Elapsed time"))
```

| Method | Work done | Machine | Elapsed time |
|:---|:---|:---|:---|
| misread.qc (conditional probabilities), fitted true counts | L-BFGS, up to 500 evaluations | this one | 1.6 minutes |
| misread.qc (conditional probabilities), scaled true counts | L-BFGS, up to 500 evaluations | this one | 1.7 minutes |
| misread.qc.DG (dichotomized Gaussians), one chain | MCMCSA, 4,500 steps of 3,000 cells | 64-thread workstation, 16 forks | 26 to 28 hours |

### Run time and forking

Both methods spend nearly all their time in a single repeated unit of
work: for the CP method, one evaluation of the expected counts and their
derivatives; for the DG method, one simulation. Both units are spread
over forked processes, as set by the argument n_forks. To see how each
scales, we time a single unit at several values of n_forks, with the
flip rates and correlations fixed at the values fitted above. (One
evaluation of the objective is run through an internal function,
mQC_ecc_jacobian_at, which returns the derivatives of the expected
corrected counts, with scaled true counts and no empty spots; the
simulation includes the fitted number of empty spots, scaled to 300
cells.)

``` r

fitted_CP  <- unname(qc_CP$fliprates)
STdata_mat <- as.matrix(STdata)
N_cells    <- 300
n_cells_run <- median(STdata$counts / STdata$rates)
sim_counts <- as.integer(ifelse(is_blank, 0, round(STdata$rates * N_cells)))
sim_empty  <- round(qc_CP$empty_sites * N_cells / n_cells_run)
fork_grid  <- c(1, 2, 4, 8)
fork_times <- do.call(rbind, lapply(fork_grid, function(nf) {
  t_CP <- system.time(
    flipFISH:::mQC_ecc_jacobian_at(fitted_CP, STdata_mat, codebook_matrix, 1L, as.integer(nf), 6L)
  )[["elapsed"]]
  t_DG <- system.time(
    for (i in 1:5) flipFISH:::mQC_simulate_at(fitted_CP, sim_counts, codebook_matrix, 1L, as.integer(nf), i, TRUE, sim_empty)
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
| 1 | 7.80 | 0.21 |
| 2 | 3.92 | 0.15 |
| 4 | 2.03 | 0.11 |
| 8 | 1.06 | 0.09 |

A single DG simulation is much cheaper than a single CP evaluation. The
DG method is nonetheless by far the more expensive route to a fit, for
two reasons. It needs far more units of work, as a random walk through
several hundred dimensions is a much less efficient search than gradient
descent: each of the chains above ran tens of thousands of simulations,
of ten times as many cells as the simulations timed here. And the cost
of a DG simulation is not fixed. It grows with the number of spots
simulated, and so with N_cells, with the number of empty spots, and with
the flip rates being tried (the higher the flip rates, the more spots
must be simulated to end up with the observed number decoded).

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
    peak_memory_Mb("qc <- misread.qc.DG(d$STdata, d$codebook, maxHam = 1, n_forks = 1, N_cells = 300, FR_search = 2, burnin = 2, resamples = 2, max_calls_per_step = 3, verbose = FALSE)"),
    peak_memory_Mb("qc <- misread.qc(d$STdata, d$codebook, maxHam = 3, n_forks = 1, max_flips = 4, maxeval = 1, verbose = FALSE)")
  )
)
knitr::kable(memory, digits = 0, col.names = c("Task", "Peak memory (Mb)"))
```

| Task                                     | Peak memory (Mb) |
|:-----------------------------------------|-----------------:|
| Load flipFISH and data only              |              160 |
| misread.qc, maxHam = 1                   |              223 |
| misread.qc.DG, maxHam = 1, N_cells = 300 |              250 |
| misread.qc, maxHam = 3                   |              357 |

Neither method is memory-hungry. Subtracting the first row, which is the
cost of an R session with the package and data loaded, each needs on the
order of a hundred megabytes at maxHam = 1. The CP method’s largest
structure is the matrix of derivatives of every barcode’s expected count
with respect to every parameter (819\times 813 numbers, the 813
parameters including the number of empty spots; a few copies of which
are held at once). The DG method’s is the batch of Gaussian draws for
the most numerous kind of spot, which may be the empty ones. The last
row shows the cost of a larger table of correctable reads, which grows
quickly with maxHam, from about 24{,}000 entries at maxHam = 1 to about
710{,}000 at maxHam = 3, the largest value this codebook allows. Forks
are created by the operating system as copies of the parent process
which share its memory until they write to it, so the table is not
duplicated for each fork.

## Which to use?

For estimating PPV, misread.qc. It reaches a fit in minutes where the DG
method takes a day or more, it is deterministic (the same input gives
the same output, with no chain to tune or diagnose), and it’s the method
which was [tested against known ground
truth](https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.md).
Chains of the DG method, run long enough and at the right temperatures,
came close to its fit, but did not agree with one another closely enough
to be reported as a fit in their own right.

The DG method is the more literal model of the physical process, in
which correlated luminance noise is thresholded into bits, and it makes
no assumption about how the conditional probability of a flip depends on
earlier flips. Its weakness is the search: a random walk through this
many dimensions, steered by a noisy and expensive score. Where it earns
its place is as an independent check. The two models agree exactly when
bits flip independently, for molecules and for empty spots alike, which
is a strong test of both, and a simulation of dichotomized Gaussian
spots is a way of generating data with known truth which the conditional
probability model did not itself produce.
