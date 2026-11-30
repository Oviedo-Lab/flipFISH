# Dependency licenses

This package uses code from the following packages, which are
distributed under the licenses listed below.

- Updated October 13, 2026, by Claude Sonnet 5; checked by MB.
- Updated October 16, 2026, by Claude Sonnet 5, to add BH (new LinkingTo
  dependency), and to add parallel and mvtnorm, both already in use
  (parallel in R/main.R and R/dg_legacy.R; mvtnorm in tests/testthat/)
  but missing from this file until now; checked by MB
- Updated October 27, 2026, by Claude Sonnet 5: switched the NLopt
  dependency from the system library to the nloptr package (new
  LinkingTo/Imports dependency, entry added below); removed MASS,
  gridExtra, grid, and dplyr (declared dependencies that turned out not
  to be used anywhere in the current code); and reclassified Matrix as a
  test-only dependency (used only in tests/testthat/test-nearPD.R, like
  mvtnorm) rather than a runtime one.

# Rcpp

by: Dirk Eddelbuettel, Romain Francois, JJ Allaire, Kevin Ushey, Qiang
Kou, Nathan Russell, Iñaki Ucar, Doug Bates, and John Chambers

<https://cran.r-project.org/web/packages/Rcpp/index.html>\
<https://github.com/RcppCore/Rcpp/tree/master>

GNU General Public License v2.0\
<https://github.com/RcppCore/Rcpp/blob/master/LICENSE>\
<https://github.com/RcppCore/Rcpp/blob/0905d92e0046de5f171d4fde752d97e8733738be/LICENSE>

# Eigen

The Eigen project was started by Benoît Jacob (founder) and Gaël
Guennebaud (guru). Many other people have since contributed their
talents to help make Eigen successful.

<https://eigen.tuxfamily.org/>\
<https://gitlab.com/libeigen/eigen>

MPL2 (Mozilla Public License)\
<https://www.mozilla.org/en-US/MPL/2.0/FAQ/>

# BH

by: Dirk Eddelbuettel, John W. Emerson, and Michael J. Kane (packaging
the Boost C++ libraries’ header files for use via LinkingTo)

<https://cran.r-project.org/web/packages/BH/index.html>\
<https://github.com/eddelbuettel/bh>

Boost Software License 1.0 (BSL-1.0)\
<https://www.boost.org/LICENSE_1_0.txt>

# nlopt

Steven G. Johnson\
The NLopt nonlinear-optimization package

<http://github.com/stevengj/nlopt>\
<https://nlopt.readthedocs.io/en/latest/>

GNU Lesser General Public License (LGPL)\
<https://nlopt.readthedocs.io/en/latest/NLopt_License_and_Copyright/>

# nloptr

by: Jelmer Ypma, Steven G. Johnson (author of the NLopt C library
above), Aymeric Stamm, and contributors (R interface to NLopt; this
package links against nloptr’s bundled NLopt build rather than a system
library, via LinkingTo)

<https://cran.r-project.org/web/packages/nloptr/index.html>\
<https://github.com/astamm/nloptr>

LGPL (\>= 3)\
<https://www.r-project.org/Licenses/LGPL-3>

# ggplot2

by: ggplot2 core developer team

<https://ggplot2.tidyverse.org/>

The MIT license\
<https://github.com/tidyverse/ggplot2>

# Matrix

by: Douglas Bates, Martin Maechler, and Mikael Jagan (test-only
dependency, via Suggests – not used by the package itself at runtime,
only in tests/testthat/test-nearPD.R as a reference implementation to
check against)

<https://cran.r-project.org/web/packages/Matrix/index.html>\
<https://codeberg.org/jaganmn/Matrix>

GPL (\>= 2) \| file LICENCE\
<https://www.r-project.org/Licenses/GPL-2>

# parallel

by: R Core Team (part of the base R distribution)

<https://stat.ethz.ch/R-manual/R-devel/library/parallel/html/00Index.html>

Part of R – GPL-2 \| GPL-3\
<https://www.r-project.org/Licenses/>

# mvtnorm

by: Alan Genz, Frank Bretz, Tetsuhisa Miwa, Xuefei Mi, Friedrich Leisch,
Fabian Scheipl, Bjoern Bornkamp, Martin Maechler, and Torsten Hothorn
(test-only dependency, via Suggests – not used by the package itself at
runtime)

<https://cran.r-project.org/web/packages/mvtnorm/index.html>\
<https://codeberg.org/thothorn/mvtnorm>

GPL-2\
<https://www.r-project.org/Licenses/GPL-2>
