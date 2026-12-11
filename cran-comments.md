# CRAN comments

## Test environments

* local: macOS 27.2.1 (aarch64-apple-darwin20), R 4.5.2 (version 1.2, 11 December 2026)
* win-builder: Windows Server 2022 x64 (x86_64-w64-mingw32, GCC 14.3.0), R-devel (2026-11-17 r90926 ucrt) (version 1.0; to be rerun for 1.2)
* win-builder: Windows Server 2022 x64 (x86_64-w64-mingw32, GCC 14.3.0), R-release (4.6.2) (version 1.0; to be rerun for 1.2)

## R CMD check results

On win-builder (R-devel and R-release, version 1.0): 0 ERRORs, 0 WARNINGs, 1 NOTE (new submission; see below).

Locally, `R CMD check --as-cran` reports 0 ERRORs, 1 WARNING, and 2 NOTEs. Neither the WARNING nor the
timestamp NOTE appears on win-builder. Notes on each:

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
machines, where the R binary and compiler toolchain are matched; the package installs without
warnings on win-builder.

### NOTE: New submission

Expected and informational for a first submission. The words flagged as possibly misspelled in
`DESCRIPTION` are spelled correctly: "Transcriptomic" and "transcriptomics" are standard terms in the
field, and "Moffitt" and "Zhuang" are the authors of the work cited, "Moffitt and Zhuang (2016)".

### NOTE: unable to verify current time

```
checking for future file timestamps ... NOTE
unable to verify current time
```

A limitation of the local check environment (the check could not reach an external time server), not
the package. The same check passes on win-builder.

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
  the bundled sample data; all examples together run in about seven seconds (the longest, `plot_MCMCsteps()` and
  `misread.qc.DG()`, about four and three seconds) and the test suite in about a minute.
* **Tutorials are not shipped.** The long-form tutorials live under `vignettes/articles/`, are listed in
  `.Rbuildignore`, and are built only for the package website (<https://oviedolab.org/flipFISH/>).

## Downstream dependencies

None (new submission).
