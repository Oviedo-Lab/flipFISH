# Chains of the dichotomized Gaussian walk run for the flipFISH paper

Four chains of `misread.qc.DG()` on the primary auditory cortex counts of the first demo run
(`inst/extdata/summary_stats_ACx_all_mice.csv`, mouse 1), run on 10 and 11 December 2026 with flipFISH commit
`8201f11` on a 64-thread Linux workstation (16 forks per chain; 26 to 28 hours each). They differ only in their
seeds (101, 202, 303, 404). The call is the one shown, unevaluated, in the methods tutorial; under flipFISH 1.2 its
settings are the defaults.

The files are the objects `misread.qc.DG()` returned, with one change to keep them small: `PPV_by_step`, which holds
the PPV of every gene barcode at every step, is replaced by its mean over gene barcodes at each step. The untrimmed
chains, the run script and the settings and criteria fixed before the run are kept with the paper's analysis
(`analysis/validation/dg_chain_2026-12-09/`).
