# CRAN comments

## Test environments

* local: macOS Tahoe 26.6.2 (aarch64-apple-darwin20), R 4.5.2
* (win-builder / R-hub / mac-builder / Debian CI not yet run -- to be added before actual submission)

## R CMD check results

`R CMD check --as-cran` reports 0 ERRORs, 1 WARNING, and 2 NOTEs locally (the second NOTE has two
parts, listed separately below). Notes on each:

### WARNING: compiler warning during install (local environment artifact)

```
/Library/Frameworks/R.framework/Resources/include/R_ext/Boolean.h:62:36: warning: unknown warning
group '-Wfixed-enum-extension', ignored [-Wunknown-warning-option]
```

This originates from R's own installed header (`R_ext/Boolean.h`), not from this package's code or
`src/Makevars` (which sets no custom warning flags). It stems from a version mismatch on this local
machine between the Apple clang R itself was built with (16.0.0) and the newer Apple clang on `$PATH`
used to compile packages (21.0.0; Xcode has been updated since this R binary was built); the header's
`#pragma clang diagnostic ignored "-Wfixed-enum-extension"` targets a warning-group name the newer
clang no longer recognizes under that spelling. Not expected to reproduce on CRAN's own build
machines, where the R binary and compiler toolchain are matched; to be confirmed via
win-builder/R-hub/mac-builder before submission.

### NOTE: New submission

Expected and informational for a first submission.

### NOTE: (possibly) invalid URLs in README.md

```
URL: https://oviedolab.org/flipFISH/articles/tutorial_methods.html      Status: 404
URL: https://oviedolab.org/flipFISH/articles/tutorial_benchmarks.html   Status: 404
```

These two tutorials are new in this version of the package website. The links resolve once the rebuilt
site (`docs/`) is deployed, which must happen before submission.

### NOTE: unable to verify current time

```
checking for future file timestamps ... NOTE
unable to verify current time
```

A limitation of the local check environment (the check could not reach an external time server), not
the package.

## Notes for reviewers

* **`nloptr` is imported but never called from R.** The package's C++ code calls NLopt only through
  nloptr's registered C routines (`nloptrAPI.h`, resolved via `R_GetCCallable()` at first use) rather
  than linking a system `libnlopt`. Those routines are registered only once nloptr's namespace is
  loaded, so `NAMESPACE` carries `importFrom(nloptr, nloptr)` purely to guarantee that it is loaded
  before this package's own shared object.
* **Parallelism.** Work is distributed across processes with `parallel::mcparallel()` /
  `parallel::mccollect()` (no direct calls to `fork()`), is disabled on Windows, and is controlled by
  an `n_forks` argument. All examples and tests set `n_forks = 1`.
* **Console output.** All progress reports, from both R and C++, can be silenced with `verbose = FALSE`
  in `misread.qc()`, `misread.qc.DG()`, and `sim.benchmark()`. The examples run silently.
* **Random numbers.** The compiled code uses its own `boost::random::mt19937` engines, seeded from
  function arguments with fixed defaults, and never touches R's RNG state (in part because draws are
  made inside forked children). No system RNG is used.
* **Examples and tests** use small synthetic codebooks (six bits, four barcodes) or a small subset of
  the bundled sample data; all examples together run in under two seconds and the test suite in under
  five.
* **Tutorials are not shipped.** The long-form tutorials live under `vignettes/articles/`, are listed in
  `.Rbuildignore`, and are built only for the package website (<https://oviedolab.org/flipFISH/>).

## Downstream dependencies

None (new submission).
