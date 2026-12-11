# Installation instructions

1.  Clone and `cd` into this git repo
2.  Make `build_install.sh` executable by running
    `chmod +x build_install.sh` in bash terminal\
3.  In terminal, run `./build_install.sh` to build and install the
    package\
4.  To ensure a clean start, run:

``` bash
rm -f src/*.o src/*.so
rm -rf flipFISH.Rcheck
rm -f flipFISH_*.tar.gz
./build_install.sh
```

Note that a C++ toolchain is required *before* the building process.
Below are instructions for Mac and Linux (Ubuntu/Debian). The package
also builds on Windows (with
[Rtools](https://cran.r-project.org/bin/windows/Rtools/)), but without
forking, so all computation there runs on a single core.

## Mac

Ensure your Mac has the Xcode developer tools: In terminal, run
`xcode-select --install` and follow the instructions.

(NLopt itself comes from the CRAN package `nloptr`, installed
automatically as a dependency – no separate
`brew install nlopt`/`pkg-config` step needed. `nloptr` builds its own
copy of NLopt via CMake if no suitable system one is found, so a `cmake`
install may be needed the first time `nloptr` itself installs.)

## Linux

Need to install the following system dependencies:

- `libxml2` for roxygen2
- `r-base-dev` for Rcpp, RcppEigen, and BH
- `cmake`, only needed the first time the CRAN package `nloptr` itself
  installs, and only if no suitable system NLopt (\>= 2.7.0) is already
  present for it to use instead

For PDF documentation generation, `pdflatex` should also be installed

``` bash
sudo apt install \
    libxml2 \
    r-base-dev \
    cmake \
    texlive-latex-base \
    texlive-fonts-recommended \
    texlive-fonts-extra \
    texlive-latex-extra
```

## Build documentation

In R, run:

``` r

devtools::document()
devtools::build_readme()
pkgdown::build_site()
pkgdown::build_article("<article name>")
```

`build_readme()` knits `README.Rmd` into `README.md` (via
[`devtools::build_readme()`](https://devtools.r-lib.org/reference/build_readme.html));
edit `README.Rmd`, not `README.md` directly – the latter is generated
and gets overwritten.

The tutorials cache their results (via `knitr`) in a folder next to each
article, named `<article name>_cache`. A tutorial rebuilt with its cache
in place only reruns the chunks whose code has changed. To rerun a
tutorial from scratch, delete its cache folder first. Be aware that the
tutorials fit models to a full-size codebook, so a from-scratch build of
all three takes on the order of an hour on a multi-core machine.

## Running the test suite

flipFISH has a `testthat` suite under `tests/testthat`. It uses small
synthetic codebooks and a small subset of the bundled sample data, so it
runs in a few seconds and on a single core. This is what runs
automatically with `R CMD check` or:

``` r

devtools::test()
```

## System requirements

flipFISH is computationally intense. Both of its methods estimate two
flip rates per bit and two bit-flip correlations per pair of bits, so a
28-bit codebook means 812 parameters (813 with the number of empty
sites), and each evaluation of either model touches every barcode in the
codebook. On Mac and Linux this work is spread across process forks (see
the n_forks argument); on a modern multi-core machine, fitting a
full-size MERFISH run takes minutes with the conditional probability
method (misread.qc) and tens of minutes with the dichotomized Gaussian
method (misread.qc.DG). Memory use is modest: a few hundred Mb for a
full-size codebook, most of it the table of correctable barcodes. The
[tutorial comparing the two
methods](https://oviedolab.org/flipFISH/articles/tutorial_methods.md)
reports measured run times and memory use.

## A rare crash on macOS when using several forks

flipFISH spreads its work over process forks (the argument n_forks)
through R’s own parallel package. On macOS, that package can
occasionally crash or hang the R session while forking if another loaded
package is running a background thread. We have seen it with the timer
thread of the cli package, which is loaded with ggplot2 and so with
flipFISH. In our tests it struck roughly once in a hundred runs of a
script which forks heavily, and not at all with the thread switched off.
The fault is not in flipFISH and does not alter results: a run either
finishes or fails visibly, with a message such as “caught segfault”, or
by hanging.

To avoid it, do one of the following:

- Set the environment variable CLI_NO_THREAD=1 before R starts, e.g., by
  running a script as CLI_NO_THREAD=1 Rscript myscript.R, or by adding
  the line CLI_NO_THREAD=1 to the file ~/.Renviron. This switches off
  the timer behind some progress bars and nothing else.
- Use n_forks = 1, which avoids forking at the cost of speed.

We have not seen the fault on Linux.
