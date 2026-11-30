# Archived development notes

`benchmarking_notes.Rmd` is a set of development notes written against an earlier version of the flipFISH API
(it calls arguments and helpers, such as `blank_weight`, `use_mcmcsa`, and `build_structured_corrs()`, which no
longer exist). It will not knit against the current package and is kept here, out of the package build and the
pkgdown site, only as a record. The cached results it loads are in `vignette_cache/`.

The current, runnable treatment of the same questions (how well `misread.qc()` recovers stipulated flip rates,
which directions of the parameter space the data can and cannot identify) is the
"Benchmarking against ground truth" tutorial, `vignettes/articles/tutorial_benchmarks.Rmd`.
