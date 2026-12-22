
# By Mike Barkasi
# GNU GPLv3: https://www.gnu.org/licenses/gpl-3.0.en.html
#   Copyright (c) 2026

#' @useDynLib flipFISH, .registration = TRUE
#' @import Rcpp
#' @import ggplot2
#' @importFrom nloptr nloptr
NULL

# Note on the nloptr import above: nloptr() is never called from this package's R code. Our compiled
# code calls NLopt only through nloptr's registered C routines (nloptrAPI.h, resolved via
# R_GetCCallable() at first use) rather than linking a system libnlopt. Those routines are only
# registered once nloptr's own namespace has been loaded, which merely listing nloptr in Imports does
# not by itself trigger. Importing one of its functions in NAMESPACE does: R loads every imported
# namespace before it loads this package's own shared object.

# Helper function to check STdata and codebook 
check_data <- function(
    STdata, 
    codebook,
    bit_org,
    maxHam
  ) {
    # Check bit size 
    if (is.null(dim(codebook)))                      stop("codebook must be a matrix or data frame.")
    N_bits <- ncol(codebook)
    if (N_bits > 64)                                 stop("Codebook has more than the max-allowed 64 bits.")
    if (!is.null(bit_org)) {
      if (is.null(dim(bit_org)))                     stop("bit_org must be a matrix or data frame.")
      if (nrow(bit_org) != N_bits)                   stop("Bit organization provided, but does not match the number of bits in the codebook.")
    }
   
    # Prep codebook and STdata
    if (is.null(dim(STdata)))                        stop("STdata must be a matrix or data frame.") 
    # ... get species names
    species_names <- rownames(STdata)
    if (is.null(species_names))                      stop("STdata must have row names as barcode species names")
    # ... align rows of codebook to STdata
    if (is.null(rownames(codebook)))                 stop("codebook must have row names as barcode species names")
    if (!all(species_names %in% rownames(codebook))) stop("All barcode species in STdata must be present in codebook")
    codebook      <- codebook[species_names,]
    # ... make blank mask
    blank_mask    <- grepl("Blank", species_names, ignore.case = FALSE)
    if (sum(blank_mask) == 0)                        stop("No blanks found in STdata row names, make sure blank species have 'Blank' in their names")
    if (sum(blank_mask) == length(species_names))    stop("All species are blanks. Make sure non-blank species do not have 'Blank' in their names")
    # ... sort species by decreasing rates, with genes first and blanks second 
    gene_rate_order  <- order(STdata$rates[!blank_mask], decreasing = TRUE)
    blank_rate_order <- order(STdata$rates[blank_mask],  decreasing = TRUE)
    # ... remake STdata and codebook with this order
    STdata   <- rbind(
      STdata[!blank_mask,][gene_rate_order, ],
      STdata[ blank_mask,][blank_rate_order,]
    )
    codebook <- rbind(
      codebook[!blank_mask,][gene_rate_order, ],
      codebook[ blank_mask,][blank_rate_order,]
    )
    
    # Check STdata columns
    req_cols <- c("rates", "variance", "counts")
    if (is.null(colnames(STdata)))                   stop("STdata must have named columns.")
    if (!all(req_cols %in% colnames(STdata)))        stop("STdata must have columns 'rates', 'variance', and 'counts'.")
    # ... and their values: finite and non-negative (a count of zero is fine; a missing or negative one is not)
    num_cols <- intersect(c(req_cols, "counts_uncorrected"), colnames(STdata))
    for (col in num_cols) {
      vals <- STdata[, col]
      if (!is.numeric(vals))                         stop(paste0("STdata column '", col, "' must be numeric."))
      bad  <- !is.finite(vals) | vals < 0
      if (any(bad)) stop(paste0(
        "STdata column '", col, "' has missing, non-finite, or negative values for: ",
        paste(utils::head(rownames(STdata)[bad], 5), collapse = ", "), if (sum(bad) > 5) ", ..." else "", "."
      ))
    }
   
    # Check and set maxHam (max correctable Hamming distance)
    codebook_distances <- unique_Hamming_cb(as.matrix(codebook))
    if (is.null(maxHam)) {
      # Largest value at which no read can be within maxHam of two barcodes
      maxHam <- floor((min(codebook_distances) - 1) / 2)
    } else if (!is.numeric(maxHam) || length(maxHam) != 1) {
      stop("maxHam must be a numeric of length 1.")
    } else if (maxHam >= min(codebook_distances)) {
      stop(paste0("maxHam must be less than the minimum Hamming distance between codebook entries (", min(codebook_distances), ")"))
    }
    
    return(
      list(
        STdata   = STdata,
        codebook = codebook,
        bit_org  = bit_org,
        maxHam   = maxHam
      )
    )
  }

# Helper function to check forks 
check_forks <- function(
    n_forks = NULL,
    verbose = TRUE
  ) {
    is_unix <- Sys.info()["sysname"] %in% c("Darwin", "Linux")
    if (is.null(n_forks)) {
      # Default: half the detected cores (floor, minimum 1) on Mac/Linux, 1 on Windows. Forking is
      # fork-safe and parallelizable here, but we leave the other half of the machine free by
      # default since this is a library call, not a dedicated batch job.
      cores <- parallel::detectCores()
      if (is.na(cores)) {cores <- 1L}
      n_forks <- if (is_unix) max(1L, cores %/% 2L) else 1L
      if (verbose) cat("\nn_forks not specified, defaulting to", n_forks)
    }
    if (!is_unix) {
      if (n_forks > 1) {
        if (verbose) cat("\nForking not available on Windows, setting n_forks to 1")
        n_forks <- 1
      }
    } else if (n_forks > parallel::detectCores()) {
      if (verbose) cat("\nn_forks exceeds available cores, setting n_forks to", parallel::detectCores())
      n_forks <- parallel::detectCores()
    } else {
      if (verbose) cat("\nNumber of forks to use:", n_forks)
    }
    return(n_forks)
  }

#' Helper function to build a tiered Gaussian prior on bit-flip correlations from imaging-round plus channel structure
#'
#' @inheritParams misread.qc
#' @param fliprate_priors A \code{fliprate_priors} list (see the "Flip-rate priors" section below for the full element list). If it does not contain \code{sd_round}, \code{sd_channel}, or \code{sd_other}, default values (of 0.2, 0.1, and 0, respectively) are provided: by default, then, only bits which share an imaging round or a color channel have correlated flips, and the correlations of all other pairs are held at \code{expectedcorr}.
#' @return The original input \code{fliprate_priors}, minus \code{sd_round}, \code{sd_channel}, and \code{sd_other} (if provided), and enriched with \code{latent_bit_round}, \code{latent_bit_channel}, and \code{sdcorr_pairs} (if \code{bit_org} supplied).
#' @inheritSection misread.qc Flip-rate priors
#' @examples
#' # Minimal three-round, two-channel bit organization for a 6-bit codebook
#' bit_org <- data.frame(
#'   imagingRound = c(0, 0, 1, 1, 2, 2),
#'   color        = c("A", "B", "A", "B", "A", "B")
#' )
#' build_corr_priors(
#'   bit_org         = bit_org,
#'   fliprate_priors = list(w_round = 0.6, w_channel = 0.2)
#' )
#' @export
build_corr_priors <- function(
    bit_org         = NULL,
    fliprate_priors = list()
  ) {
   
    # Initialize list for flip rate priors
    fr_priors <- list()
    if (length(fliprate_priors) > 0) {
      if (!inherits(fliprate_priors, "list")) stop("fliprate_priors must be a list")
      if (all(c("w_round", "w_channel") %in% names(fliprate_priors))) {
        if (fliprate_priors$w_round + fliprate_priors$w_channel > 1) stop("w_round + w_channel must be <= 1")
      }
      fr_priors <- c(fr_priors, as.list(fliprate_priors))
    }
    N_bits <- 0
    
    # Extract bit structure, integer-coded via factor() so arbitrary label types (character, numeric, ...) work
    if (!is.null(bit_org)) {
      if (is.null(dim(bit_org)))                                   stop("bit_org must be a matrix or data frame with N_bit rows")
      if (!all(c("imagingRound", "color") %in% colnames(bit_org))) stop("bit_org must have columns imagingRound and color")
      N_bits                       <- nrow(bit_org)
      fr_priors$latent_bit_round   <- as.integer(factor(bit_org$imagingRound))
      fr_priors$latent_bit_channel <- as.integer(factor(bit_org$color))
    } else {
      return(fr_priors)
    }
   
    # Compute number of free correlation parameters
    corr_free    <- N_bits * (N_bits - 1) / 2
    sdcorr_pairs <- numeric(corr_free)
    
    # Get sd values for sdcorr_pairs
    sd_round   <- 0.2
    sd_channel <- 0.1
    sd_other   <- 0    # pairs sharing neither a round nor a channel: correlations held at expectedcorr (from version 1.3)
    if ("sd_round" %in% names(fr_priors)) {
      sd_round             <- fr_priors$sd_round
      fr_priors$sd_round   <- NULL
    }
    if ("sd_channel" %in% names(fr_priors)) {
      sd_channel           <- fr_priors$sd_channel
      fr_priors$sd_channel <- NULL
    }
    if ("sd_other" %in% names(fr_priors)) {
      sd_other             <- fr_priors$sd_other
      fr_priors$sd_other   <- NULL
    }
    
    # Build sdcorr_pairs via lower_tri_pairs()'s canonical pair order (1-based i, j)
    pairs <- lower_tri_pairs(N_bits)
    for (k in seq_len(corr_free)) {
      i <- pairs[k, "i"]
      j <- pairs[k, "j"]
      if (fr_priors$latent_bit_round[i] == fr_priors$latent_bit_round[j]) {
        sdcorr_pairs[k] <- sd_round
      } else if (fr_priors$latent_bit_channel[i] == fr_priors$latent_bit_channel[j]) {
        sdcorr_pairs[k] <- sd_channel
      } else {
        sdcorr_pairs[k] <- sd_other
      }
    }
    fr_priors$sdcorr_pairs <- sdcorr_pairs
   
    # Return parameters
    return(fr_priors)
  }

#' Run misread QC analysis on summary stats data from spatial transcriptomics experiment
#'
#' This function takes summary statistics (\code{STdata}) from a FISH-based spatial transcriptomics experiment and the barcode codebook (including blanks labelled with "Blank") and runs L-BFGS (via NLopt) to make a best-fit estimate of the bit-flip rates and correlations and, by default, of the number of empty spots, i.e., spots with no transcript, some of which are nonetheless decoded as a barcode (background; see the "Background from empty spots" section below), and then uses the delta method to estimate a 95\% confidence interval for the positive predictive value of each barcode. The estimation uses an analytic conditional probability model to compute, for each barcode \emph{b}, values expected based on bit-flip rates and bit-flip correlations, for: \itemize{
#'   \item \strong{Read Count}: The number of spots labelled \emph{b} before error correction.
#'   \item \strong{Corrected Count}: The number of spots labelled \emph{b} after error correction.
#'   \item \strong{Hit Count}: The number of spots labelled \emph{b} after error correction which are in fact \emph{b}, i.e., the number of reads error-corrected to \emph{b} which are correct, aka a "hit". 
#' }
#' The "best fit" is defined as least mean squared log error (msle) computed by comparing the analytically implied expected corrected counts to the observed corrected counts included in \code{STdata}. If \code{counts_uncorrected} are included in \code{STdata} and \code{weights$erc} > 0, then the msle is computed for the read count as well and combined with the corrected-count msle, weighted by \code{weights$erc}. Counts (corrected and read) for blank barcodes can be upweighted via \code{weights$blank}. Penalty terms based on flip rate priors (expected value for flip rates, expected values and dispersion for bit-flip correlations) and bit-flip correlation feasibility can be added by setting non-zero values for \code{weights$prior}, \code{weights$dispersion}, and \code{weights$feasibility}. For each barcode, the expected "confidence ratio" (CR) and expected positive predictive value (PPV) are computed, from these implied count values. The CR is a quality control metric proposed by the original developers of MERFISH (e.g., see DOI 10.1016/bs.mie.2016.03.020) defined per barcode as the read count over the corrected count, while PPV is defined as the hit count over the corrected count. That is, PPV tells us, for each barcode \emph{b}, the expected percentage of spots decoded as \emph{b} which are in fact \emph{b}. 
#' 
#' From version 1.2 the default weights are those of the configuration recommended and validated in simulation, \code{weights = list(blank = 10, prior = 0.5, dispersion = 0.5)}; before, they were 1, 0 and 0, i.e. no penalties and no up-weighting of the blanks. For a codebook with many more parameters than blanks (as with the 28-bit/819-barcode codebook used in development: 812 flip rates and correlations, 344 of them fitted with \code{bit_org}, against 98 blanks), a fit made without penalties can reproduce the blank counts all but exactly without being right. The rest of the recommended configuration is \code{bit_org} supplied where the imaging organization of the bits is known, fitted true counts, empty spots, and corrected counts alone. Fitting read counts as well (\code{weights$erc} above zero) is not recommended at present; see the "True counts" section. \code{feasibility.check()} says whether the correlations of a finished fit could have been produced by correlated Gaussian noise.
#' 
#' The expected counts depend on the true count of each barcode, i.e., on the number of its spots actually present before any are lost or gained through misreads. True counts are not observed. They are either \emph{fitted} along with the flip rates (the default) or \emph{scaled} from the observed counts (\code{fitted_true_counts = FALSE}); see the "True counts" section below.
#'
#' @param STdata Numeric matrix with rows as barcodes, columns labeled "rates", "variance", "counts", and optionally "counts_uncorrected". The "counts" column must provide the corrected count, the "counts_uncorrected" column can be used optionally to provide the read count. The column "rates" is assumed to hold the per-cell rates for counts, empirically estimated as corrected count over the number of cells. The "variance" column is assumed to hold the variance of the corrected count across cells. The matrix must have barcode names (e.g., gene or protein species) as row names, with blank species having "Blank" in their name.
#' @param codebook Numeric matrix with barcodes as row names and bits as columns. All entries should be 1 or 0, depending on whether an mRNA molecule of the species represented by the row is expected to luminescence in the bit represented by the column. All row names from \code{STdata} must be included in the row names for \code{codebook}.
#' @param bit_org Optional data frame (or matrix) with one row per bit (columns \code{imagingRound} and \code{color}) giving the imaging-round plus color-channel structure of the codebook, used to enrich \code{fliprate_priors} with tiered correlations (\code{sdcorr_pairs}) via \code{build_corr_priors()}. Default \code{NULL} leaves \code{sdcorr_pairs} empty (no correlation structure). Tiered values for use with \code{bit_org} structure are set via entries \code{sd_round}, \code{sd_channel}, and \code{sd_other} in \code{fliprate_priors} (see the "Flip-rate priors" section below).
#' @param n_forks Number of process forks to use for parallelizable computation (expected-count computation of \code{misread.qc()}, spot simulation in \code{misread.qc.DG()}). Default \code{NULL} resolves to half the detected cores (\code{parallel::detectCores()}, floored, minimum 1) on Mac/Linux, or 1 on Windows. Must be 1 on Windows; can be set higher than the default on Mac and Linux, up to the detected core count. Forking goes through R's own \code{parallel} package. On macOS that package can, rarely, crash or hang the R session while forking if another loaded package is running a background thread (seen with the timer thread of the \code{cli} package, which is loaded with ggplot2, and so with flipFISH). The fault is not in flipFISH and does not alter results: a run either finishes or fails visibly. To avoid it, set the environment variable \code{CLI_NO_THREAD=1} before starting R (e.g., \code{CLI_NO_THREAD=1 Rscript myscript.R}, or a line \code{CLI_NO_THREAD=1} in \code{~/.Renviron}), or use \code{n_forks = 1}.
#' @param max_flips When analytically computing expected counts per barcode, the function will ignore misreads larger than this Hamming distance. A value less than 1 is interpreted as no limit, which is almost always prohibitively slow. There is a real speed/completeness trade-off. Default 6: empirically the lowest value that still gave informative (non-degenerate) fits on the 28-bit/819-barcode codebook used in development. Lower it for faster, rougher exploratory or trouble-shooting runs (e.g., 3 or 4); raise it (towards 10) if a fit seems to be missing real misread contributions.
#' @param report_freq Divisor specifying report frequency during optimization; will print updates every \code{report_freq} accepted calls. Default 10.
#' @param maxeval Maximum number of objective function evaluations for L-BFGS. Default 500.
#' @param n_restarts Number of L-BFGS multi-starts to run. Every restart's initial point is a random draw from \code{fliprate_priors}: the first restart uses a fixed seed (so a single run, the default, is reproducible across calls; \code{misread.qc()} lets that seed be changed with its \code{init_seed} argument), while later restarts each use a different (but still deterministic, not system-random) seed. The best (lowest msle) result found across all restarts is kept. Default 1 (single, fixed-seed run).
#' @param init_seed Seed for the random draw (from \code{fliprate_priors}) of the parameter values at which the optimizer starts. Default \code{NULL} uses a fixed seed built into the package, so that repeated calls give the same fit. Supply a positive whole number to start the optimizer somewhere else, e.g., to check how much a fit depends on its starting point. The seed affects the starting point only: with scaled true counts, the draw from the prior behind the scaling factor has its own fixed seed.
#' @param maxHam Maximum Hamming distance (number of bit flips) at which a misread is corrected. A read is corrected to the nearest barcode within \code{maxHam} of it, provided exactly one barcode is nearest; a read within \code{maxHam} of no barcode, or with two or more barcodes tied for nearest, is discarded as undecodable. Default \code{NULL} sets \code{maxHam} to \eqn{\lfloor (d_{min} - 1)/2 \rfloor}{floor((d_min - 1)/2)}, for \eqn{d_{min}}{d_min} the minimum Hamming distance between codebook entries. This is the largest value at which no read can be within \code{maxHam} of two barcodes, and comes to 1 (single-bit error correction) for a codebook with minimum distance 4 and to 0 (no error correction) for one with minimum distance 1 or 2. Values up to \eqn{d_{min} - 1}{d_min - 1} are allowed. Set \code{maxHam} to match the decoder which produced the counts, if known. There is a trade-off between missing spots of barcode \emph{b} misread as not \emph{b} (low \code{maxHam}) and correcting spots not of barcode \emph{b} as \emph{b} (high \code{maxHam}). Also, lower \code{maxHam} will run faster and use less memory than higher \code{maxHam}.
#' @param fliprate_priors Structured prior list on flip rates and bit-flip correlations (mirrors the C++ \code{FlipRatePriors} struct, plus possibly additional terms to construct \code{sdcorr_pairs} from \code{bit_org}); see the "Flip-rate priors" section below for the full element list.
#' @param weights List with elements \code{blank}, \code{prior}, \code{dispersion}, \code{erc}, and \code{feasibility} (defaults 10, 0.5, 0.5, 0, 0; any element not given takes its default): \code{blank} up-weights blank barcodes' counts in the fit objective; \code{prior} and \code{dispersion} scale the Gaussian-prior and dispersion penalty (respectively) on flip rates and bit-flip correlations from \code{fliprate_priors} (0 disables); \code{erc} weights the read-count (i.e., uncorrected) msle term combined with the corrected-count msle when \code{STdata} includes \code{counts_uncorrected} (0 disables, so only the corrected-count msle is used; available with both scaled and fitted true counts); \code{feasibility} penalizes bit-flip correlations by how far the correlations between reads they imply are from the closest ones which correlated Gaussian luminances could deliver (0 disables; see \code{feasibility.check()}). Any element omitted from the supplied list falls back to its default.
#' @param fitted_true_counts Logical; how the true count of each gene is handled (see the "True counts" section below). If \code{TRUE} (the default), true counts are \emph{fitted}: solved for at every objective evaluation so that each gene's expected corrected count equals its observed corrected count, with a true count of zero for any gene whose observed count is already exceeded by the misreads and background expected on its barcode. If \code{FALSE}, true counts are \emph{scaled}: the observed corrected count, less expected background, times a single factor shared by all genes and set once, before fitting. Blanks have a true count of zero either way. (The default was \code{FALSE} until December 2026.)
#' @param verbose Logical; if \code{TRUE} (the default), progress reports are printed to the console. Set to \code{FALSE} to run silently.
#' @param empty_sites Logical; whether to model background, i.e., spots which come from no transcript at all (see the "Background from empty spots" section below). If \code{TRUE} (the default), spots with no transcript (empty spots) are added to the model, which adds one parameter to the fit: the number of empty spots. If \code{FALSE}, every spot is taken to come from a transcript, so that every spot on a blank is a misread.
#' @param max_fs_bc Cap on the number of (deterministically subsampled) barcodes used to estimate the feasibility penalty each time it's evaluated (per L-BFGS objective evaluation under this method; per MCMCSA step under the DG method, \code{misread.qc.DG()}), for speed on large codebooks. Ignored when \code{weights$feasibility} is 0. Default 40.
#' @return A list giving:\itemize{
#'    \item \code{STdata}: a dataframe giving the summary data used in the fit, one row per barcode (genes and blanks); gives the same values as the input \code{STdata}'s \code{rates}/\code{variance}/\code{counts}, just reshaped (species moved from row names into its own column), plus a column \code{count_true} giving the true count of each barcode used in the fit (scaled or fitted, depending on \code{fitted_true_counts}; zero for blanks).
#'    \item \code{fliprates}: a labeled vector giving the best-fit (L-BFGS optimum) flip rates and bit-flip correlations: one \code{rate10_bit}\emph{i}/\code{rate01_bit}\emph{i} entry per bit, and one \code{corr_}\emph{k} entry per bit pair.
#'    \item \code{erctc_plus}: a data frame, one row per barcode (genes and blanks), giving the read, corrected, and hit counts (\code{erc}/\code{ecc}/\code{ehc}) and the \code{CR} and \code{PPV} values analytically implied by the conditional probability model at the fitted \code{fliprates} (\code{CR} is the expected read count over the expected corrected count; with \code{maxHam = 1} it is the confidence ratio of Moffitt and Zhuang (2016), who offer it as a qualitative measure, not the proportion of a barcode's counts which are correct), plus a 95\% confidence interval on \code{PPV} (\code{PPV_lower} and \code{PPV_upper}) from a delta-method (Laplace) approximation. This approximation works by propagating uncertainty in the fitted flip-rate and correlation parameters through to PPV, via a Gauss-Newton information matrix truncated to its well-conditioned directions, rather than treating PPV as a simple binomial proportion. With fitted true counts, the interval also accounts for how the true counts move with those parameters; in neither case does it include sampling noise in the observed counts. The interval is a heuristic: its variance is scaled by the final objective with no division by residual degrees of freedom, which by least-squares theory overstates it, while the directions dropped from the truncated information matrix, the bias the prior introduces, and the noise in the counts are not represented, which understate it. Its coverage is known only from simulation (near nominal where the model held). Column names are: "erc", "ecc", "ehc", "CR", "PPV", "PPV_lower", "PPV_upper".
#'    \item \code{msle}: a single numeric value, the minimal mean squared log error found by the L-BFGS optimization of the flip rates and bit-flip correlations.
#'    \item \code{empty_sites}: (only when \code{empty_sites = TRUE}) a single numeric value, the estimated number of empty spots.
#'    \item \code{background}: (only when \code{empty_sites = TRUE}) a data frame, one row per barcode (genes and blanks), giving the expected background count (\code{ebc}, the number of background spots expected on the barcode), and the shares of the expected corrected count made up of background (\code{background_share}) and of misreads of other genes' transcripts (\code{misread_share}). One minus \code{PPV} is the sum of the two shares.
#' }
#' @section Bit-flip correlations and the order of the bits:
#' In the conditional probability model the bits are taken in order (the order of the codebook's columns), and a correlation \eqn{c} between bits \eqn{j' < j} divides the probability that bit \eqn{j} flips by \eqn{1 - c} when bit \eqn{j'} has flipped. A correlation is therefore not a Pearson correlation, though it shares the sign of one, and with nonzero correlations the model depends on the order of the bits: relabeling them changes the expected counts. The dichotomized Gaussian method (\code{misread.qc.DG()}) has no such dependence. The two methods make the same predictions when flips are independent, differ little at correlations of the size fitted to real data, and gave close estimates of PPV when fit to the same real data, which suggests that the dependence on bit order is small in practice; it has not been tested directly by refitting with the bits reordered.
#' @section Background from empty spots:
#' A spot need not come from a transcript: autofluorescence, unbound probe, or the light of neighboring transcripts can lead a decoder to call a barcode where there is no transcript of it. With \code{empty_sites = TRUE}, such background is modeled with the same bit-flip parameters as misreads. A spot with no transcript has a true binary series of all zeros, so each of its bits flips at its 0-to-1 rate (with the correlations which apply to bits that are truly 0), and it becomes a background spot of a barcode if enough of its bits flip for its read to be corrected to that barcode. The only new parameter is the number of empty spots, which is estimated along with the flip rates and correlations (it has no prior, and starts at the value at which background accounts for half of the observed blank counts). The expected corrected and read counts of every barcode then include its expected background, and with scaled true counts the true count of a gene becomes the scaling factor times its observed count less its expected background (floored at zero), recomputed as the fit proceeds. A limitation: decoders which normalize the luminance of a spot before matching it to a barcode produce exact reads of background far more often than a sequence of flips from all zeros allows, so the model can be expected to describe how many background spots fall on each barcode better than what proportion of them are exact reads. In \code{misread.qc.DG()}, empty spots are simulated like any other spots, as dichotomized Gaussians whose true series is all zeros, and their number is walked along with the flip rates and correlations; as each step then simulates the empty spots of the run (scaled to \code{N_cells}), a step costs more the more of them there are.
#' @section True counts:
#' Blanks have a true count of zero. For genes there are two options, set by \code{fitted_true_counts}: \itemize{
#'    \item \strong{Fitted true counts} (\code{TRUE}, the default): at every evaluation of the objective, each gene's true count is solved for as the non-negative value at which its expected corrected count equals its observed corrected count, given the current flip rates, correlations, and number of empty spots. A gene whose observed count is already exceeded by the misreads expected from the other genes, together with the background expected on its barcode, gets a true count of zero, and hence a PPV of zero. Gene counts are then matched exactly (or overshot, for genes with a true count of zero), so the flip rates and correlations are informed by the blanks and by the zero-count genes; up-weighting blanks (\code{weights$blank}) matters correspondingly more. The gradient used by L-BFGS accounts for the movement of the true counts with the parameters.
#'    \item \strong{Scaled true counts} (\code{FALSE}): each gene's true count is its observed corrected count, less the background expected on its barcode (floored at zero), times a single factor, the same for every gene, which allows for the spots lost in decoding. The factor is computed once, before fitting, from one draw of flip rates from \code{fliprate_priors} (made with a fixed random seed, so that results are reproducible). True counts are thus assumed proportional to observed counts less background, and the overall level of misread loss, and with it the overall level of the fitted flip rates, is fixed in advance by that one draw, whatever the data say. For a gene which is absent or nearly absent from the tissue the assumption of proportionality fails: its observed count, made up of misreads and background, is taken as evidence of true expression, and its PPV is overstated.
#' }
#' Fitted true counts became the default in December 2026. They are the option under which the method was validated: in simulations on the 28-bit/819-barcode codebook used in development, with truth set independently of the observed counts and with background, a cutoff of 0.8 on PPV estimated with fitted true counts separated low-count genes of high and low true PPV, which no cutoff on count can do, when the data were simulated from the model itself, and, for fits to corrected counts alone, when background was simulated in a way the model does not describe. Scaled true counts were the original option and are kept for comparison; on real data they gave PPV higher by about 0.07 on average, nearly all of it among genes with counts at or below that of the most numerous blank. Four cautions apply. First, a gene with a count at or below the level of the blanks can still receive a PPV which is too high: in the harder simulations estimates for such genes ran high, and in one, built on a decoder and filter unlike anything the model describes, nearly as many truly bad as truly good low-count genes had an estimate of 0.8 or more. Second, with fitted true counts the gene counts leave no residual, so the parameters rest on the blanks and the zero-count genes, and PPV is more sensitive to the weight on the blanks and to which blanks are available than with scaled true counts. Third, the overall level of the flip rates is held by the prior more than by the counts under either option. Fourth, fitting uncorrected counts as well (\code{weights$erc} above zero) made the estimates worse, not better, whenever background was not simulated from the model itself, because background is decoded as an exact read far more often than the model allows; fitting corrected counts alone is recommended. The true counts themselves (\code{count_true} in the returned \code{STdata}) should be read as rough under either option. The DG method (\code{misread.qc.DG()}) fits true counts by default as well, by repeated simulation (see its \code{control$fitted_true_counts}); \code{control = list(fitted_true_counts = FALSE)} gives scaled true counts there.
#' @section Flip-rate priors:
#' \code{fliprate_priors} (and, where applicable, \code{stip_fliprate_priors}) is a structured prior list on flip rates and bit-flip correlations (mirrors the C++ \code{FlipRatePriors} struct, plus possibly additional terms to construct \code{sdcorr_pairs} from \code{bit_org}), with elements: \itemize{
#'    \item \code{expected10}: Expected rate at which 1 bits flip to 0s. Default 0.10.
#'    \item \code{expected01}: Expected rate at which 0 bits flip to 1s. Default 0.05.
#'    \item \code{sd10}: Standard deviation (sd) of the 1-to-0 flip rate, on the scale of the rate itself. Default 0.05.
#'    \item \code{sd01}: sd of the 0-to-1 flip rate, on the scale of the rate itself. Default 0.025.
#'    \item \code{expectedcorr}: Expected baseline flip-correlation between bits, before considering channels and rounds. Default 0.0.
#'    \item \code{sdcorr}: sd of flip-correlation between bits, before considering channels and rounds. Default 0.2.
#'    \item \code{round_corr_sd}: sd fed into each round's own local correlation draw. Default 0.2. This and the next three elements are used only to draw a structured truth for \code{sim.benchmark()}, when its \code{stip_fliprate_priors} contains \code{use_latent_structure = TRUE} (with \code{bit_org}); they play no part in the prior penalty or in the draws made for fitting.
#'    \item \code{channel_rho}: Equicorrelation value shared by every pair within a channel, before w_channel scaling (must be >= -1/(m-1) for the smallest channel group of size m). Default 0.5.
#'    \item \code{w_round}: Fraction of each bit's variance attributed to round membership (0 disables the round tier). Default 0.7.
#'    \item \code{w_channel}: Fraction attributed to channel membership (0 disables the channel tier); w_round + w_channel must be <= 1. Default 0.1. (Structured truth for \code{sim.benchmark()} only, as for \code{round_corr_sd}.)
#'    \item \code{sd_round}: For use with bit_org; Prior sd for bit pairs sharing an imaging round (tier 1, widest/most permissive). Default 0.2 (matches the package's prior \code{sdcorr} default).
#'    \item \code{sd_channel}: For use with bit_org; Prior sd for bit pairs sharing a color channel but not a round (tier 2). Default 0.1.
#'    \item \code{sd_other}: For use with bit_org; Prior sd for all remaining bit pairs, those sharing neither an imaging round nor a color channel (tier 3). Default 0 (from version 1.3; 0.01 before), which holds their correlations at \code{expectedcorr}.
#' }
#' A standard deviation of zero (for \code{sdcorr}, any of the three tiers, or any entry of \code{sdcorr_pairs}) fixes that pair's two correlations at \code{expectedcorr} in both \code{misread.qc()} and \code{misread.qc.DG()}: they are not drawn, not fitted or walked, and not penalized, and in \code{misread.qc()} they add nothing to the interval for PPV. So \code{sd_other = 0} with \code{bit_org}, the default, gives a model in which only bits sharing an imaging round or a color channel have correlated flips, and \code{sdcorr = 0} without \code{bit_org} (or all three tiers zero with it) gives independent flips. A truth drawn for \code{sim.benchmark()} from such a prior has those correlations at \code{expectedcorr} too.
#'
#' Any element omitted from the supplied list falls back to its default. These values are used as the Gaussian prior-penalty term (when \code{weights$prior} or \code{weights$dispersion} are non-zero) and to draw the initial parameter point(s) before fitting begins. In such draws each correlation is not itself a Gaussian draw: one value per pair is drawn with the pair's prior sd and placed below the unit diagonal of a lower-triangular matrix \eqn{L}, and the correlations are read from \eqn{LL^T} scaled to a unit diagonal, which keeps them a valid correlation matrix. This narrows wide tiers and widens narrow ones: with the default tiers (sds 0.2, 0.1 and 0) on the 28-bit codebook used in development, the drawn correlations have sds of about 0.18 and 0.093, and those of the third tier are held at \code{expectedcorr} (with a third tier of 0.01, the default before version 1.3, the sds were about 0.18, 0.094 and 0.016). Flip rates are on one scale in both uses: the penalty is Gaussian on the rate itself, with mean \code{expected10} (\code{expected01}) and standard deviation \code{sd10} (\code{sd01}), and random draws are made as squares of Gaussians parameterized so that the drawn rates have that same mean and standard deviation (a standard deviation above \eqn{\sqrt{2}} times the mean is drawn as that limit). The default means follow published estimates for MERFISH, in which 1-to-0 flips are about twice as frequent as 0-to-1 flips. When \code{bit_org} is also supplied, \code{latent_bit_round} and \code{latent_bit_channel} will be extracted automatically and \code{sdcorr_pairs} will be automatically built from these two factors plus the values for \code{sd_round}, \code{sd_channel}, and \code{sd_other} (see \code{build_corr_priors()}).
#' @examples
#' # Toy 6-bit codebook with 2 genes and 2 blanks (min pairwise Hamming distance 4)
#' codebook <- matrix(c(
#'   0, 0, 1, 0, 1, 1,
#'   0, 1, 0, 1, 0, 1,
#'   1, 0, 0, 1, 1, 0,
#'   1, 1, 1, 0, 0, 0
#' ), nrow = 4, byrow = TRUE)
#' rownames(codebook) <- c("Gene1", "Gene2", "Blank1", "Blank2")
#'
#' STdata <- data.frame(
#'   rates     = c(500, 800, 50, 30),
#'   variance  = c(25, 25, 10, 10),
#'   counts    = c(480, 790, 55, 25),
#'   row.names = rownames(codebook)
#' )
#'
#' qc <- misread.qc(STdata, codebook, n_forks = 1, max_flips = 2, maxeval = 20, verbose = FALSE)
#' qc$fliprates
#' qc$erctc_plus
#' @export
misread.qc <- function(
    STdata,
    codebook,
    bit_org            = NULL,
    n_forks            = NULL,
    max_flips          = 6, # lowest value found to still give informative fits; see @param max_flips -- cost grows steeply above it
    report_freq        = 10,
    maxeval            = 500, 
    n_restarts         = 1,
    maxHam             = NULL,
    max_fs_bc          = 40,
    fliprate_priors    = list(),
    weights            = list(),
    fitted_true_counts = TRUE,
    init_seed          = NULL,
    verbose            = TRUE,
    empty_sites        = TRUE
  ) {
    if (!is.null(init_seed) && !(is.numeric(init_seed) && length(init_seed) == 1 && is.finite(init_seed) && init_seed >= 1 && init_seed == round(init_seed) && init_seed <= .Machine$integer.max)) {
      stop("init_seed must be NULL or a single positive whole number")
    }
    if (verbose) {
      cat("\nRunning misread QC with L-BFGS (NLopt)")
      cat("\nMax evaluations:", maxeval)
    }
    
    # Prep inputs
    n_forks         <- check_forks(n_forks, verbose)                          # Confirm forking settings
    data_check      <- check_data(STdata, codebook, bit_org, maxHam)          # Prep data
    fliprate_priors <- build_corr_priors(data_check$bit_org, fliprate_priors) # Build flip rate priors from bit_org
    weights         <- resolve_cp_weights(weights)                            # Defaults: the standard fit's weights
   
    # Run misread QC algorithm with L-BFGS
    if (verbose) cat("\n")
    qc <- mQC(
      as.matrix(data_check$STdata),
      as.matrix(data_check$codebook),
      as.integer(data_check$maxHam),
      as.integer(n_forks),
      as.integer(max_flips),
      as.integer(report_freq),
      as.integer(maxeval),
      as.list(fliprate_priors),
      as.list(weights),
      as.integer(n_restarts),
      as.integer(max_fs_bc),
      isTRUE(verbose),
      isTRUE(fitted_true_counts),
      if (is.null(init_seed)) 0L else as.integer(init_seed),
      isTRUE(empty_sites)
    )
    
    # Annotate result output
    if (verbose) cat("\nBuilding summary tables")
    N_bits                   <- ncol(codebook)
    qc$erctc_plus            <- as.data.frame(qc$erctc_plus)
    row.names(qc$erctc_plus) <- qc$STdata$species
    # Background from empty spots: per-barcode expected background count, and the shares of the expected
    # corrected count made up of background and of misreads (one minus PPV is their sum)
    ebc    <- qc$ebc
    qc$ebc <- NULL
    if (isTRUE(empty_sites)) {
      ecc <- qc$erctc_plus$ecc
      qc$background <- data.frame(
        ebc              = ebc,
        background_share = ifelse(ecc > 0, ebc / ecc, NA_real_),
        misread_share    = ifelse(ecc > 0, (ecc - qc$erctc_plus$ehc - ebc) / ecc, NA_real_),
        row.names        = qc$STdata$species
      )
    } else {
      qc$empty_sites <- NULL
    }
    names(qc$fliprates)      <- c(
      paste0("rate10_bit", seq_len(N_bits)),
      paste0("rate01_bit", seq_len(N_bits)),
      paste0("corr_",      seq_len(length(qc$fliprates) - 2*N_bits))
    )
    
    return(qc)
   
  }

# Weights of the conditional probability fit. Any not given takes the value of the standard fit of the flipFISH
# paper (blank 10, prior 0.5, dispersion 0.5; the rest 0). Before version 1.2 the defaults were 1, 0 and 0.
resolve_cp_weights <- function(weights) {
    if (!inherits(weights, "list")) stop("weights must be a list")
    utils::modifyList(list(blank = 10, prior = 0.5, dispersion = 0.5), weights)
  }

#' Run misread QC analysis using the dichotomized-Gaussian (DG) spot-simulation plus MCMCSA method
#'
#' \code{misread.qc.DG()} implements correlated-Gaussian-noise spot simulations ("dichotomized Gaussians"), decoded and compared against \code{STdata}'s observed barcode counts via a Markov Chain Monte Carlo with Simulated Annealing (MCMCSA) search over bit-flip rates and bit-flip correlations. The walk has three phases: a flip-rate search, in which simulated and observed counts are compared by rank; burn-in, which cools the walk until it ends near a minimum of its objective; and resampling, in which the current point is recorded again each time a proposal is rejected, and whose records are summarized in the results.
#'
#' From version 1.2 the default walk is the one built for, and run in, the paper describing flipFISH, with the settings used there; it is described in the section "The walk" below. Only the length of the chain and the number of simulated cells are left to the user (and the tiered prior on correlations used there needs \code{bit_org}), and the defaults for those are short: the chains of the paper had \code{FR_search = 500}, \code{burnin = 3000}, \code{resamples = 1000} and \code{N_cells = 3000}, and took over a day each for a codebook of 28 bits and 819 barcodes. Even so, four such chains did not agree with one another closely enough to meet the criterion set for them, and \code{misread.qc()} remains the recommended way to estimate PPV. The walk of versions 1.0 and 1.1 is available with \code{control = list(legacy = TRUE)}; its temperatures are too high for it to lower its objective on a codebook of several hundred barcodes.
#'
#' @inheritParams misread.qc
#' @param resamples Number of steps to take in the post-burn-in random walk. A step is complete only when a proposal is accepted, so this is the number of proposals accepted in resampling; the current point is recorded again each time one is rejected, and the returned results summarize all of these records (see the section "The walk").
#' @param burnin Number of burn-in steps before resampling begins. Default \code{resamples/2}.
#' @param FR_search Number of initial steps used to search for a reasonable overall (mean) flip rate before burn-in. Default \code{resamples/2}.
#' @param max_calls_per_step Cap on proposal attempts within a single step before it is force-accepted regardless of the simulated-annealing acceptance rule, bounding how long any one step (and so the whole walk) can run. Default 0 (unlimited -- see \code{N_cells}'s own note on acceptance-rate collapse for why a step can otherwise need many proposals to advance. Intended as a safety valve for development/test use (small codebooks, small \code{N_cells}) rather than for routine production fits, where an unbounded search is normally preferable to a silently truncated one.
#' @param max_step_size Standard deviation of the largest Gaussian proposal for a flip rate; proposals for correlations are scaled by the pair's prior standard deviation relative to the largest, and the logarithm of the number of empty spots takes the flip-rate step. Default 0.01 (0.2 under \code{control$legacy}).
#' @param min_step_size_divider The proposal size falls linearly to \code{max_step_size/min_step_size_divider} over the flip-rate search, and again over burn-in. Default 5 (10 under \code{control$legacy}).
#' @param max_temperature Simulated-annealing temperature at the start of the walk, used only if \code{control$noise_temperature} is \code{FALSE} (as it is under \code{control$legacy}). Default 0.2.
#' @param min_temperature_scale Used only with \code{max_temperature}: the temperature is scaled down linearly to \code{max_temperature/(min_step_size_divider/min_temperature_scale)} over burn-in. Default 0.5.
#' @param n_tracker_updates Number of progress updates to print over the full walk. Default 100.
#' @param N_cells Number of cells to simulate at each step. Default 1000. The paper describing flipFISH suggests one to five thousand (its chains used 3000): more cells make each simulation less noisy but slower. Lowering this trades simulation accuracy for speed -- useful for quick/development runs. Caution: too small a value (a few dozen, on a codebook with many bits) can make the MCMCSA walk itself pathologically slow rather than just less accurate -- the per-step simulation becomes so noisy that the acceptance rate can collapse to near zero once the annealing temperature cools, requiring many thousands of proposals to advance. If a run seems stuck (no progress message for a long time), try raising \code{N_cells} before assuming something is wrong.
#' @param empty_sites Logical; whether to model background from empty spots (see the "Background from empty spots" section of \code{misread.qc()}). If \code{TRUE} (the default), empty spots are simulated at every step, in the number currently proposed for the run scaled to \code{N_cells}, and the true rate of each gene is its observed rate less the rate of background simulated on its barcode. If \code{FALSE}, every simulated spot comes from a transcript.
#' @param control List of options for the walk; any not given takes the default stated here, which is the setting used in the paper. \code{legacy} (logical): if \code{TRUE}, the walk is that of versions 1.0 and 1.1: every option below is off or at its earlier value unless given explicitly (rejected proposals not counted, scaled true counts, the earlier weighting of the msle, no shared random numbers, temperatures from \code{max_temperature}, a fresh prior draw and held mean flip rates at burn-in, a rising number of parameters perturbed, and a step for empty spots ten times the flip-rate step), and the defaults of \code{max_step_size}, \code{min_step_size_divider}, \code{weights} and \code{fliprate_priors} are the earlier ones. \code{fitted_true_counts} (default \code{TRUE}): fit each gene's true rate at every simulation, by repeating the simulation on the same random numbers and rescaling the rate until the gene's simulated count matches its observed count, with a rate of zero for a gene whose observed count is already covered by simulated misreads and background (the counterpart of \code{misread.qc()}'s fitted true counts); if \code{FALSE}, true counts are scaled. \code{n_true_count_iter} (default 3): the number of times the true rates are rescaled per evaluation with fitted true counts; the simulation is run once more than this (four times at the default), and the last run is the one scored. \code{cp_objective} (default \code{TRUE}): weight and normalize the msle as \code{misread.qc()} does (gene weight 1, blank weight as set by \code{weights}, divided by the sum of the weights), so that the two methods' values are on one scale. \code{shared_seed} (default \code{TRUE}): compare each proposal with the current point simulated afresh on the same random numbers as the proposal (two evaluations per proposal), in place of the value the current point received when it was accepted. \code{noise_temperature} (default \code{TRUE}): set temperatures from the simulation noise of the data term, measured over \code{n_noise_sims} (default 10) simulations at the start of the flip-rate search and again at the start of burn-in, falling from \code{temp_start_mult} (default 5) to \code{temp_end_mult} (default 0.5) times it within a phase; \code{max_temperature} and \code{min_temperature_scale} are then ignored. \code{temp_log_ramp} (default \code{TRUE}): the temperature falls geometrically within a phase, not linearly. \code{burnin_temp_end} (default \eqn{0.02/n}, for \eqn{n} the number of flip rates and correlations): the temperature at the end of burn-in. \code{resample_temp_prior} (default \code{TRUE}): hold the resampling phase at a temperature of \eqn{2 w_{prior}/n}. \code{adapt_temperature} (default \code{FALSE}): if \code{FALSE}, the periodic check of the acceptance rate changes the proposal size only (down 10\% under an acceptance rate of 0.2, up 10\% over 0.3) and never the temperature. \code{adapt_every} (default 10): about how many steps pass between those checks; 0 ties them to the progress reports. \code{burnin_from_search} (default \code{TRUE}): burn-in starts where the flip-rate search ended, with every correlation set to zero, in place of a fresh draw from the prior. \code{hold_burnin_means} (default \code{FALSE}): if \code{TRUE}, every burn-in proposal is shifted so that its mean flip rates equal those found by the search. \code{move_fraction} (default 0.1): the share of the bits, and of the bit pairs, perturbed in each proposal, chosen at random each time; unset, the number perturbed rises within each phase from one to all. \code{bg_step_factor} (default 1): the proposal size for the logarithm of the number of empty spots, as a multiple of the flip-rate step. \code{count_rejections} (default \code{TRUE}): in resampling, record the current point again each time a proposal is rejected, as a Metropolis chain does, so that each point is weighted by how long the walk stays at it; resampling then starts from its own first accepted proposal, and the first proposal of burn-in is accepted or rejected like any other. If \code{FALSE}, the walk is that of versions 1.2 and 1.3: each accepted point counts once, the last step of burn-in counts among the resamples, and the first proposal of burn-in is accepted without test. (With \code{shared_seed = FALSE} that proposal is always accepted, because the current point's score is from the search's objective, not burn-in's.)
#' @param seed Integer seed for the walk's random draws (proposals, stochastic bit/pair pruning, acceptance, and the per-step dichotomized-Gaussian spot simulation), via a dedicated \code{boost::random::mt19937} generator on the C++ side. Default is a fixed constant, so a single call is reproducible by default without needing \code{set.seed()}. Note this is unrelated to R's own RNG: calling \code{set.seed()} before \code{misread.qc.DG()} has no effect on its result, only \code{seed} does.
#' @param weights List with elements \code{max_blank}, \code{min_blank}, \code{prior}, \code{dispersion}, \code{feasibility}. \code{max_blank} and \code{min_blank} give the weight on blanks in the objective, which runs linearly from \code{max_blank} to \code{min_blank} over the flip-rate search, again over burn-in, and is held at \code{min_blank} for resampling. Both default to 10, but \code{max_blank} is capped at \code{N_genes/N_blanks + 1}, so with fewer than nine genes per blank the weight rises to 10 within each of the first two phases (from 8.36 for the codebook of the paper). \code{prior} and \code{dispersion}, both 0.5 by default, are the weights of the same Gaussian-prior and dispersion penalties as in \code{misread.qc()}; the default temperature of the resampling phase is set from \code{prior}, and with \code{prior = 0} it stays at the temperature at which burn-in ended. \code{feasibility} (default 0) penalizes correlations by how far they are from the closest ones which correlated Gaussian luminances could deliver (see \code{feasibility.check()}). Under \code{control$legacy} the defaults are \code{N_genes/N_blanks + 1}, 2, 0, 0 and 0.
#' @return A list giving: \itemize{
#'    \item \code{STdata}: a dataframe giving the summary data used in the simulation, one row per barcode (genes and blanks) -- here the literal input \code{STdata} (after \code{check_data()}'s gene-then-blank reordering), with its own \code{rates}, \code{variance}, and \code{counts} columns and species as row names, rather than \code{misread.qc()}'s re-derived \code{barcode}, \code{species}, \code{barcode_rate}, \code{barcode_variance}, and \code{count_observed} columns.
#'    \item \code{fliprates}: a labeled vector matching \code{misread.qc()}'s own \code{fliprates} layout and names (one \code{rate10_bit}\emph{i}/\code{rate01_bit}\emph{i} entry per bit, one \code{corr_}\emph{k} entry per bit pair) -- but here each entry is the median of that parameter over the records of the post-burn-in \code{resamples} window, rather than an L-BFGS optimum.
#'    \item \code{erctc_plus}: a data frame, one row per barcode (genes and blanks), with the same seven columns as \code{misread.qc()}'s own \code{erctc_plus} ("erc", "ecc", "ehc", "CR", "PPV", "PPV_lower", "PPV_upper") -- but \code{erc}, \code{ecc}, and \code{ehc} are the median simulated read/corrected/hit count over the records of the post-burn-in \code{resamples} window (not an analytic expectation), \code{CR} and \code{PPV} are derived from those medians, and \code{PPV_lower} and \code{PPV_upper} are that window's own 2.5\%/97.5\% empirical quantiles of the PPV ratio over the same records -- a description of the chain's spread over that window, not a posterior or confidence interval (see the section "The walk"). Blanks get real \code{erc}, \code{ecc}, and \code{CR} values (other barcodes misread into them), but \code{ehc} and \code{PPV} for blanks will be zero by construction, matching \code{misread.qc()}'s own analytic model: neither method ever assigns blanks any true signal to "hit".
#'    \item \code{msle}: a numeric vector, one value per accepted MCMCSA step, of that step's simulated-fit mean squared log error (the same quantity the MCMCSA acceptance rule minimizes) -- \code{misread.qc.DG()}'s analogue of \code{misread.qc()}'s single \code{msle}, but across the whole walk rather than only at convergence.
#'    \item \code{msle_data}: the data term of \code{msle} at each step, i.e. the objective less its penalties. \code{noise_sd}: the standard deviation of the data term over repeated simulations, measured at the start of the flip-rate search and of burn-in (\code{NA} if not measured). \code{temperature_by_step}, \code{step_size_by_step}: the temperature and proposal size at each step, after any adjustment. \code{empty_sites}, \code{empty_sites_by_step}, \code{background}: the estimated number of empty spots, its value at each step, and the background count simulated on each barcode.
#'    \item \code{records_by_step}: an integer vector, one value per accepted MCMCSA step, giving the number of times that step's point was recorded: one, plus, in resampling, the number of proposals rejected before the next was accepted. It is one throughout the flip-rate search and burn-in, for the last step of the walk (which ends there), and everywhere with \code{control$count_rejections = FALSE}. The vectors and data frames given by step have one entry per accepted step, so to summarize resampling from them, repeat each entry this many times, e.g. \code{rep(msle_data, records_by_step)} over the steps of resampling.
#'    \item \code{PPV_by_step}: a data frame, one row per accepted MCMCSA step and one column per gene barcode, of the simulated PPV for that barcode at that step -- \code{misread.qc.DG()}-specific; \code{misread.qc()} fits a single point and has no chain of steps to trace.
#'    \item \code{rate10_mean_by_step}, \code{rate01_mean_by_step}: numeric vectors, one value per accepted MCMCSA step, giving the mean (across bits) 1-to-0 and 0-to-1 flip rate at that step. Used by \code{plot_MCMCsteps()}.
#'    \item \code{settings}: a list recording the schedule and simulation size the walk was run with (\code{FR_search}, \code{burnin}, \code{resamples}, \code{N_cells}, and \code{maxHam}, each after any \code{NULL} default has been resolved). Note that simulated counts in \code{erctc_plus} are on the scale of \code{N_cells} simulated cells, so the matching observed count for a barcode is its \code{rates} value times \code{N_cells}.
#' }
#' @section The walk:
#' Each proposal perturbs a random tenth of the bits and of the bit pairs, and the logarithm of the number of empty spots. It is compared with the current point simulated on the same random numbers, and accepted with probability \eqn{\min(1, \exp(-\Delta E/T))}{min(1, exp(-dE/T))}, for \eqn{\Delta E}{dE} the difference in the penalized objective and \eqn{T} the temperature. A walk held at temperature \eqn{T} over \eqn{n} parameters does not sit at the minimum of its objective but about \eqn{T/2} above it for each direction in which the objective curves, and it spreads a parameter the data say nothing about to a variance of \eqn{nT/(2 w_{prior})}{nT/(2 w_prior)}, in units of that parameter's prior variance. A temperature merely of the size of the simulation noise therefore leaves a walk over several hundred parameters far above its minimum. So burn-in cools to \eqn{0.02/n}, at which the walk sits about 0.004 above the minimum (for the 28-bit codebook used in development, with 345 parameters walked) and acts as an optimizer, and resampling is held at \eqn{2 w_{prior}/n}{2 w_prior/n}, the one temperature at which the walk spreads an unconstrained parameter by exactly its prior. The data term of the objective is thus expected to be somewhat higher in resampling than at the end of burn-in. This reasoning holds for a Metropolis chain at equilibrium on an objective evaluated without noise, and the walk is none of these, though in resampling it records its current point again whenever a proposal is rejected, as a Metropolis chain does: the proposal size keeps being adjusted through resampling, the objective is evaluated by simulation (shared random numbers reduce the noise of the comparison but do not remove it), and successive resamples are strongly dependent. The temperatures are chosen by it, but it does not describe the distribution of the resampled steps.
#'
#' The default prior on correlations differs from that of \code{misread.qc()}, because a correlation means a different thing in each method (a correlation between reads here; a change in the conditional probability of a flip there). The defaults here (a standard deviation of 0.02, or 0.02, 0.01 and 0 for the three tiers when \code{bit_org} is given) are those of \code{misread.qc()} (0.2; 0.2, 0.1 and 0) translated to correlations between reads at the prior's mean flip rates, and rounded. As in \code{misread.qc()}, a standard deviation of zero holds a pair's correlations at \code{expectedcorr}, so by default with \code{bit_org} only bits sharing an imaging round or a color channel have correlated flips (0.001 for the third tier before version 1.3). The section "Flip-rate priors" below is shared with \code{misread.qc()}, and the correlation defaults it gives (\code{sdcorr} and the three tiers) are that function's, not these.
#'
#' Check a chain before using it: the data term (\code{msle_data}) should fall over burn-in and show no trend over resampling, and chains run from several seeds should agree. Successive resamples are strongly dependent, so the intervals on PPV are unreliable for short chains.
#' @inheritSection misread.qc Flip-rate priors
#' @examples
#' # Toy 6-bit codebook with 2 genes and 2 blanks (min pairwise Hamming distance 4)
#' codebook <- matrix(c(
#'   0, 0, 1, 0, 1, 1,
#'   0, 1, 0, 1, 0, 1,
#'   1, 0, 0, 1, 1, 0,
#'   1, 1, 1, 0, 0, 0
#' ), nrow = 4, byrow = TRUE)
#' rownames(codebook) <- c("Gene1", "Gene2", "Blank1", "Blank2")
#'
#' STdata <- data.frame(
#'   rates     = c(500, 800, 50, 30),
#'   variance  = c(25, 25, 10, 10),
#'   counts    = c(480, 790, 55, 25),
#'   row.names = rownames(codebook)
#' )
#'
#' # Tiny schedule and cell count, just to keep the example fast
#' dg <- misread.qc.DG(
#'   STdata, codebook,
#'   resamples = 2, burnin = 2, FR_search = 2, N_cells = 50,
#'   n_forks = 1, n_tracker_updates = 0, max_calls_per_step = 10, verbose = FALSE
#' )
#' dg$fliprates
#' @export
misread.qc.DG <- function(
    STdata,
    codebook,
    bit_org               = NULL,
    n_forks               = NULL,
    maxHam                = NULL,
    max_fs_bc             = 40,
    resamples             = 1000,
    burnin                = NULL,
    FR_search             = NULL,
    max_calls_per_step    = 0,
    max_step_size         = 0.01,
    min_step_size_divider = 5,
    max_temperature       = 0.2,
    min_temperature_scale = 0.5,
    n_tracker_updates     = 100,
    N_cells               = 1e3,
    fliprate_priors       = list(),
    weights               = list(),
    seed                  = 726354819,
    verbose               = TRUE,
    empty_sites           = TRUE,
    control               = list()
  ) {
    if (verbose) cat("\n\nEstimating misread QC metrics with Markov chain Monte Carlo simulated annealing (DG method)")
   
    # Prep inputs
    n_forks         <- check_forks(n_forks, verbose)                          # Confirm forking settings
    data_check      <- check_data(STdata, codebook, bit_org, maxHam)          # Check data
   
    # Settings of the walk. By default the walk is the one rebuilt for, and run in, the flipFISH paper (version 1.2 on);
    # control = list(legacy = TRUE) gives the walk of versions 1.0 and 1.1, whose temperatures are too high for it to
    # lower its objective on a codebook of several hundred barcodes.
    if (!inherits(control, "list"))         stop("control must be a list")
    if (!inherits(weights, "list"))         stop("weights must be a list")
    if (!inherits(fliprate_priors, "list")) stop("fliprate_priors must be a list")
    legacy         <- isTRUE(control$legacy)
    user_max_blank <- !is.null(weights$max_blank)
    control$legacy <- NULL
    if (legacy) {
      if (missing(max_step_size))         max_step_size         <- 0.2
      if (missing(min_step_size_divider)) min_step_size_divider <- 10
    } else {
      n_par   <- ncol(data_check$codebook) * (ncol(data_check$codebook) + 1) # flip rates and correlations
      control <- utils::modifyList(list(
        fitted_true_counts  = TRUE,  n_true_count_iter  = 3,    cp_objective      = TRUE,
        shared_seed         = TRUE,  noise_temperature  = TRUE, temp_start_mult   = 5,     temp_end_mult = 0.5, n_noise_sims = 10,
        temp_log_ramp       = TRUE,  burnin_temp_end    = 0.02 / n_par,                    resample_temp_prior = TRUE,
        adapt_temperature   = FALSE, adapt_every        = 10,
        burnin_from_search  = TRUE,  hold_burnin_means  = FALSE,
        move_fraction       = 0.1,   bg_step_factor     = 1,    count_rejections  = TRUE
      ), control)
      weights         <- utils::modifyList(list(prior = 0.5, dispersion = 0.5, max_blank = 10, min_blank = 10), weights)
      fliprate_priors <- utils::modifyList(list(sdcorr = 0.02, sd_round = 0.02, sd_channel = 0.01, sd_other = 0), fliprate_priors)
    }
    fliprate_priors <- build_corr_priors(data_check$bit_org, fliprate_priors) # Build flip rate priors from bit_org
   
    # Resolve NULL schedule defaults
    if (is.null(FR_search)) FR_search <- as.integer(round(resamples / 2))
    if (is.null(burnin))    burnin    <- as.integer(round(resamples / 2))
    blank_mask <- grepl("Blank", rownames(data_check$STdata), ignore.case = FALSE)
    N_genes    <- sum(!blank_mask)
    N_blanks   <- sum(blank_mask)
    max_blank  <- N_genes / N_blanks + 1
    if (is.null(weights$max_blank)) {
      weights$max_blank <- max_blank
    } else if (weights$max_blank > max_blank) {
      # Mathematical necessity for keeping total weight constant
      if (verbose && user_max_blank) cat("\n\nRequested max blank weight too high, resetting to limit:", max_blank)
      weights$max_blank <- max_blank
    }
    if (is.null(weights$min_blank)) {
      weights$min_blank <- 2
    } else if (weights$min_blank < 1) {
      # Design choice: Blanks provide best signal, so don't weight less than genes
      if (verbose) cat("\n\nRequested min blank weight too low, resetting to limit: 1")
      weights$min_blank <- 1
    }
   
    # Run the MCMCSA walk
    if (verbose) cat("\n")
    res <- mQC_DG(
      as.matrix(data_check$STdata),
      as.matrix(data_check$codebook),
      as.integer(data_check$maxHam),
      as.integer(resamples),
      as.integer(burnin),
      as.integer(FR_search),
      as.double(max_step_size),
      as.integer(min_step_size_divider),
      as.double(max_temperature),
      as.double(min_temperature_scale),
      as.integer(n_tracker_updates),
      as.integer(n_forks),
      as.integer(N_cells),
      as.list(fliprate_priors),
      as.list(weights),
      as.integer(max_fs_bc),
      as.integer(max_calls_per_step),
      as.integer(seed),
      isTRUE(verbose),
      isTRUE(empty_sites),
      as.list(control)
    )
   
    # Annotate results
    gene_names                 <- rownames(data_check$STdata)[res$gene_idx + 1]
    PPV_by_step                <- as.data.frame(res$PPV_by_step)
    colnames(PPV_by_step)      <- gene_names
    erctc_plus                 <- as.data.frame(res$erctc_plus)
    row.names(erctc_plus)      <- rownames(data_check$STdata)
    N_bits                     <- ncol(data_check$codebook)
    fliprates                  <- res$fliprates
    names(fliprates)           <- c(
      paste0("rate10_bit", seq_len(N_bits)),
      paste0("rate01_bit", seq_len(N_bits)),
      paste0("corr_",      seq_len(length(fliprates) - 2*N_bits))
    )
   
    out <- list(
      STdata              = data_check$STdata,
      fliprates           = fliprates,
      erctc_plus          = erctc_plus,
      msle                = res$msle,
      msle_data           = res$msle_data,
      noise_sd            = res$noise_sd,
      temperature_by_step = res$temperature_by_step,
      step_size_by_step   = res$step_size_by_step,
      records_by_step     = res$records_by_step,
      PPV_by_step         = PPV_by_step,
      rate10_mean_by_step = res$rate10_mean_by_step,
      rate01_mean_by_step = res$rate01_mean_by_step,
      settings            = list(
        FR_search = as.integer(FR_search),
        burnin    = as.integer(burnin),
        resamples = as.integer(resamples),
        N_cells   = as.integer(N_cells),
        maxHam    = as.integer(data_check$maxHam)
      )
    )
    # Background from empty spots: number of empty spots (median over the resamples window, and by step),
    # per-barcode background count, and the shares of the corrected count made up of background and of misreads
    if (isTRUE(empty_sites)) {
      ecc <- erctc_plus$ecc
      out$empty_sites         <- res$empty_sites
      out$empty_sites_by_step <- res$empty_sites_by_step
      out$background          <- data.frame(
        ebc              = res$ebc,
        background_share = ifelse(ecc > 0, res$ebc / ecc, NA_real_),
        misread_share    = ifelse(ecc > 0, (ecc - erctc_plus$ehc - res$ebc) / ecc, NA_real_),
        row.names        = rownames(data_check$STdata)
      )
    }
    return(out)
   
  }

#' Benchmark \code{misread.qc} function with Bernoulli simulations
#' 
#' This function takes the same summary statistics (\code{STdata}) and barcode codebook (\code{codebook}) as \code{misread.qc} and runs Bernoulli simulations with stipulated bit-flip rates and bit-flip correlations in order to estimate how well the L-BFGS algorithm recovers the bit-flip rates and bit-flip correlations for the given data set and codebook. The stipulated values are drawn with their own fixed random seed, so that they are never the same draw as one made inside the fits (the draw behind the scaling factor of scaled true counts, or the optimizer's starting point), even when \code{stip_fliprate_priors} and \code{fliprate_priors} are the same. In the simulations, the count given for each gene in \code{STdata} is taken as its true count and each blank's true count is zero. If \code{STdata} holds the counts of a real run, then, no simulated gene is absent and a gene with a low count is truly expressed at a low level by construction, which makes the benchmark uninformative about the estimates for low-count genes; to test those, pass an \code{STdata} whose gene counts are a truth stipulated independently of any observed counts, with some genes at zero (the benchmarking tutorial shows how). The blanks' counts in \code{STdata} are used only to set the default number of empty spots. Also, \code{fitted_true_counts} sets how the fits to the simulated data handle true counts, exactly as in \code{misread.qc}. 
#' 
#' @inheritParams misread.qc
#' @param n_sims Number of Bernoulli simulations to run. The default is 5.
#' @param stip_empty_sites Number of empty spots in the simulated truth, i.e., of spots with no transcript, which are read as bit flips from all zeros and yield background spots on whatever barcode their read is corrected to (see the "Background from empty spots" section of \code{misread.qc()}). The default, \code{NULL}, sets the number from the data: it is the number at which, under the stipulated flip rates and correlations, the blanks are expected to total what was observed, i.e., the observed blank total less the misreads expected on blanks, divided by the probability that an empty spot is decoded as a blank (zero if misreads alone already reach the observed total). The number used is returned as \code{empty_sites_stip}. Supply 0 to simulate no background, so that every simulated spot comes from a transcript. Whether the \emph{fit} models empty spots is set separately, by \code{empty_sites}.
#' @param stip_fliprate_priors Priors used ONLY for drawing the simulated "true" flip rates/correlations (the \code{fr_stip} returned value), as opposed to \code{fliprate_priors}, which is used for fitting as usual. Default \code{list()}: truth is drawn from \code{fliprate_priors} itself (with its tiered correlation sds when \code{bit_org} is given), i.e. truth and fit share one prior, a matched benchmark. A structured truth by imaging round and color channel is drawn instead if \code{stip_fliprate_priors} contains \code{use_latent_structure = TRUE} (needs \code{bit_org}; see \code{round_corr_sd}, \code{channel_rho}, \code{w_round} and \code{w_channel} under "Flip-rate priors" in the help of \code{misread.qc()}): each pair sharing a round gets \code{w_round} times a random correlation, every pair sharing only a color channel gets \code{w_channel * channel_rho} (0.05 at the defaults), and every other pair gets zero. Up to 12 December 2026 (version 1.2 as first released), an empty \code{stip_fliprate_priors} together with \code{bit_org} gave that structured truth, with the package's default flip-rate priors. Pass a different list here -- e.g. from \code{build_corr_priors()} with a near-zero \code{sd_other}, to simulate a correlation structure (such as bit pairs sharing an imaging round/channel) -- while fitting with a different prior (e.g. an unstructured one, or one with different tier weights) via \code{fliprate_priors}. This is what lets \code{sim.benchmark} test whether a structured fitting prior actually helps when the simulated truth really has that structure, as opposed to when it doesn't.
#' @return A list with three groups of elements, distinguished by suffix. Elements ending in \code{_exp} are the values analytically \emph{expected} given the stipulated flip rates and bit-flip correlations; elements ending in \code{_sim} are the values actually \emph{observed} in each Bernoulli simulation; elements ending in \code{_est} are the values \emph{estimated} by fitting \code{misread.qc} to each simulation's observed corrected counts. Barcodes (vector entries, matrix columns) are in the order used internally: genes first, then blanks, each sorted by decreasing rate. \itemize{
#'    \item \code{fr_stip}: A named vector giving the stipulated flip rates and bit-flip correlations used to generate the Bernoulli simulations (names "rate10_bit*", "rate01_bit*", and "corr_*"). All simulations use the same stipulated values.
#'    \item \code{erc_exp}, \code{ecc_exp}, \code{ehc_exp}: Vectors giving the read, corrected, and hit count analytically expected for each barcode, given \code{fr_stip}.
#'    \item \code{CR__exp}, \code{PPV_exp}: Vectors giving the confidence ratio and positive predictive value (PPV) analytically expected for each barcode, given \code{fr_stip}. \code{PPV_exp} is the "ground truth" PPV against which \code{PPV_est} should be compared.
#'    \item \code{orc_sim}, \code{occ_sim}, \code{ohc_sim}: Integer matrices giving the read, corrected, and hit count observed for each barcode (columns) in each simulation (rows).
#'    \item \code{CR__sim}, \code{PPV_sim}: Matrices giving the confidence ratio and PPV observed for each barcode (columns) in each simulation (rows).
#'    \item \code{fr__est}: A matrix giving the flip rates and bit-flip correlations estimated by \code{misread.qc} (columns, named as in \code{fr_stip}) for each simulation (rows).
#'    \item \code{erc_est}, \code{ecc_est}, \code{ehc_est}: Matrices giving the read, corrected, and hit count analytically implied by \code{fr__est}, for each barcode (columns) in each simulation (rows).
#'    \item \code{CR__est}, \code{PPV_est}: Matrices giving the confidence ratio and PPV analytically implied by \code{fr__est}, for each barcode (columns) in each simulation (rows).
#'    \item \code{empty_sites_stip}, \code{ebc_exp}: The stipulated number of empty spots, and a vector giving the background count analytically expected for each barcode given it and \code{fr_stip} (included in \code{erc_exp} and \code{ecc_exp}).
#'    \item \code{obc_sim}: Integer matrix giving the background count observed for each barcode (columns) in each simulation (rows), i.e., the simulated empty spots decoded as that barcode (included in \code{orc_sim} and \code{occ_sim}).
#'    \item \code{ebc_est}, \code{empty_sites_est}: A matrix giving the background count implied by the fit for each barcode (columns) in each simulation (rows), and a vector giving the fitted number of empty spots in each simulation; \code{NA} when \code{empty_sites = FALSE}.
#'    \item \code{msle_est}: A vector giving, for each simulation, the minimal mean squared log error found by \code{misread.qc}.
#'    \item \code{msle_stip}: A vector giving, for each simulation, the value of the same objective function evaluated at the stipulated values \code{fr_stip}. If \code{msle_stip} is lower than \code{msle_est}, the optimizer failed to find a point it should have preferred; if \code{msle_stip} is higher, the objective's optimum for that simulated data set is not at the stipulated values.
#'    }
#' @inheritSection misread.qc True counts
#' @inheritSection misread.qc Flip-rate priors
#' @examples
#' # Toy 6-bit codebook with 2 genes and 2 blanks (min pairwise Hamming distance 4)
#' codebook <- matrix(c(
#'   0, 0, 1, 0, 1, 1,
#'   0, 1, 0, 1, 0, 1,
#'   1, 0, 0, 1, 1, 0,
#'   1, 1, 1, 0, 0, 0
#' ), nrow = 4, byrow = TRUE)
#' rownames(codebook) <- c("Gene1", "Gene2", "Blank1", "Blank2")
#'
#' STdata <- data.frame(
#'   rates     = c(500, 800, 50, 30),
#'   variance  = c(25, 25, 10, 10),
#'   counts    = c(480, 790, 55, 25),
#'   row.names = rownames(codebook)
#' )
#'
#' bm <- sim.benchmark(
#'   STdata, codebook,
#'   n_sims = 2, n_forks = 1, max_flips = 2, maxeval = 20, verbose = FALSE
#' )
#' bm$fr_stip
#' @export
sim.benchmark <- function(
    STdata,
    codebook,
    bit_org              = NULL,
    n_sims               = 5,
    n_forks              = NULL,
    max_flips            = 6, # lowest value found to still give informative fits; see misread.qc()'s @param max_flips -- cost grows steeply above it
    report_freq          = 10,
    maxeval              = 500,
    n_restarts           = 1,
    maxHam               = NULL,
    fliprate_priors      = list(),
    stip_fliprate_priors = list(),
    weights              = list(),
    fitted_true_counts   = TRUE,
    verbose              = TRUE,
    empty_sites          = TRUE,
    stip_empty_sites     = NULL
  ) {
    if (!is.null(stip_empty_sites) && !(is.numeric(stip_empty_sites) && length(stip_empty_sites) == 1 && is.finite(stip_empty_sites) && stip_empty_sites >= 0)) {
      stop("stip_empty_sites must be NULL or a single non-negative number")
    }
    if (verbose) cat("\nBenchmarking misread QC with Bernoulli simulations, using L-BFGS (NLopt)")
   
    # Confirm forking is possible and check number of cores
    n_forks    <- check_forks(n_forks, verbose)
    
    # Check bit size, prep codebook and STdata, and set maxHam
    data_check <- check_data(STdata, codebook, bit_org, maxHam)
    
    weights              <- resolve_cp_weights(weights)                       # Defaults: the standard fit's weights
   
    # Build flip rate priors from bit_org
    N_bits               <- ncol(codebook)
    fliprate_priors      <- build_corr_priors(bit_org = data_check$bit_org, fliprate_priors = fliprate_priors)
    # Truth is drawn from the fitting prior itself (a matched benchmark) unless a separate stipulated prior is given.
    # The structured draw by imaging round and color channel is made only on request (use_latent_structure = TRUE).
    # Until 12 December 2026 an empty stip_fliprate_priors with bit_org gave package-default flip-rate priors and the
    # structured draw, so that the "matched" benchmark was not matched in its correlations.
    want_structured      <- isTRUE(stip_fliprate_priors$use_latent_structure)
    stip_fliprate_priors <- if (length(stip_fliprate_priors) > 0) {
      build_corr_priors(bit_org = data_check$bit_org, fliprate_priors = stip_fliprate_priors)
    } else fliprate_priors
    stip_fliprate_priors$use_latent_structure <- NULL
    if (want_structured) {
      if (is.null(stip_fliprate_priors$latent_bit_round) || is.null(stip_fliprate_priors$latent_bit_channel)) {
        stop("stip_fliprate_priors$use_latent_structure = TRUE needs bit_org")
      }
      stip_fliprate_priors$use_latent_structure <- TRUE
    }
   
    # Run misread QC algorithm with L-BFGS (or MCMCSA)
    resids <- test_fr_recovery(
      as.matrix(data_check$STdata),
      as.matrix(data_check$codebook),
      as.integer(n_sims), 
      as.integer(data_check$maxHam),
      as.integer(n_forks),
      as.integer(max_flips),
      as.integer(report_freq),
      as.integer(maxeval),
      as.list(fliprate_priors),
      as.list(stip_fliprate_priors),
      as.list(weights),
      as.integer(n_restarts),
      isTRUE(verbose),
      isTRUE(fitted_true_counts),
      if (is.null(stip_empty_sites)) -1 else as.numeric(stip_empty_sites), # negative: set from the data
      isTRUE(empty_sites)
    )
   
    # Name flip-rate/correlation parameters (columns of fr__est, entries of fr_stip)
    fr_param_names           <- c(
      paste0("rate10_bit", seq_len(N_bits)),
      paste0("rate01_bit", seq_len(N_bits)),
      paste0("corr_",      seq_len(ncol(resids$fr__est) - 2*N_bits))
    )
    colnames(resids$fr__est) <- fr_param_names
    names(resids$fr_stip)    <- fr_param_names
    
    return(resids)
    
  }

#' Check how far a fit's bit-flip correlations are from a realizable set
#' 
#' The conditional probability model of \code{misread.qc()} is a valid probability model whatever the values of its bit-flip correlations, since it builds the probability of a pattern of flips as a product of conditional probabilities. Read as pairwise correlations, however, the fitted values need not be ones which any joint distribution of correlated Gaussian luminances could produce. This function measures the gap. For each barcode it takes the correlations between reads which the fit asks for and finds, among all valid (positive semi-definite) Gaussian correlation matrices, the one which delivers correlations between reads as close to them as possible, by least squares over the pairs of bits. The value returned is the mean squared difference between the correlations asked for and those closest ones, i.e., the quantity which \code{weights$feasibility} penalizes in both fitting functions. It is zero when the dichotomized Gaussian method of \code{misread.qc.DG()} could deliver every correlation asked for. Where it could not, a simulation of that method delivers correlations at least this far from those asked for, and usually farther, as it uses a quicker approximation (the nearest valid matrix to the one asked for, with any pair whose correlation is out of reach left uncorrelated). (The closest matrix is found by a local search, which in rare cases stops at one slightly farther away.) Before version 1.4.3 the value returned was the difference from what a simulation delivers.
#' 
#' The two methods mean different things by a correlation. In \code{misread.qc.DG()} it is a Pearson correlation between the reads of two bits, and is used as it stands. In \code{misread.qc()} a correlation \eqn{c} says that a flip of the earlier bit multiplies the probability that the later one flips by \eqn{1/(1-c)}, so it is first converted to the correlation between reads it implies (roughly \eqn{\sqrt{f_jf_k}\,c/(1-c)} for flip rates \eqn{f_j} and \eqn{f_k}, with the sign reversed where the true values of the two bits differ), taking each pair of bits by itself. Before version 1.4.2 no conversion was made, and the gap at fits of \code{misread.qc()} was overstated.
#' 
#' A value near zero says that the fitted correlations are (almost) jointly realizable, and a large one that some of them are not. It is not a test of whether a fit can be trusted: correlations which are far too large can still be realizable, and in the simulations used to validate the package the gap was zero at most fits to data produced in a way the model does not describe, as it was at fits to data produced by bit flips.
#' 
#' @param qc Output of \code{misread.qc()} or \code{misread.qc.DG()} (a list with a \code{fliprates} element), or a numeric vector laid out as that element is: one 1-to-0 rate per bit, one 0-to-1 rate per bit, then two correlations per pair of bits.
#' @param codebook Binary matrix or data frame of barcodes (rows) by bits (columns), as passed to the fitting function.
#' @param method Whose correlations \code{qc} holds: \code{"CP"} for the conditional probability method (\code{misread.qc()}) or \code{"DG"} for the dichotomized Gaussian one (\code{misread.qc.DG()}). Default \code{NULL} tells them apart by the elements of \code{qc}. If \code{qc} is a numeric vector, which cannot be told apart, \code{method} must be given.
#' @param max_fs_bc Number of barcodes over which the gap is averaged. Default \code{NULL} uses every barcode, so that the value does not depend on the order of the codebook's rows. (Inside a fit the term is estimated on a subsample, set by the fitting function's own \code{max_fs_bc}.)
#' @return A list with elements \code{penalty}, the mean squared difference between the correlations asked for and the closest ones which can be delivered, and \code{rms_gap}, its square root (on the scale of a correlation).
#' @examples
#' \dontrun{
#' qc <- misread.qc(STdata, codebook)
#' feasibility.check(qc, codebook)
#' }
#' @export
feasibility.check <- function(
    qc,
    codebook,
    max_fs_bc = NULL,
    method    = NULL
  ) {
    if (is.null(method)) {
      if (!is.list(qc)) stop("method (\"CP\" or \"DG\") must be given when qc is a numeric vector, as a correlation means a different thing in each")
      method <- if ("rate10_mean_by_step" %in% names(qc)) "DG" else "CP" # only misread.qc.DG() returns results by step
    }
    method <- match.arg(method, c("CP", "DG"))
    FR  <- if (is.list(qc)) qc$fliprates else qc
    if (is.null(FR) || !is.numeric(FR)) stop("qc must be output from misread.qc or misread.qc.DG (with $fliprates), or a numeric vector of flip rates and correlations")
    cbm <- as.matrix(codebook)
    storage.mode(cbm) <- "integer"
    N_bits <- ncol(cbm)
    n_fr   <- 2 * N_bits + N_bits * (N_bits - 1)
    if (length(FR) < n_fr) stop("fliprates is too short for this codebook: expected ", n_fr, " values (two rates per bit, two correlations per pair of bits)")
    if (is.null(max_fs_bc)) max_fs_bc <- nrow(cbm)
    penalty <- mQC_feasibility_at(unname(as.numeric(FR[seq_len(n_fr)])), cbm, as.integer(max_fs_bc), method == "CP")
    list(penalty = penalty, rms_gap = sqrt(penalty))
  }

#' Plot estimated PPV by barcode from \code{misread.qc} or \code{misread.qc.DG} results
#'
#' This function takes the results from the \code{misread.qc} or \code{misread.qc.DG} function and makes a plot of the estimated positive predictive value (PPV) for each gene barcode, along with its 95\% confidence interval (\code{PPV_lower}/\code{PPV_upper} from \code{erctc_plus}) shown as error bars. Blank barcodes, which have a PPV of zero by construction, are not shown. Barcodes are sorted by the lower bound of their confidence interval, in decreasing order, and a dashed red line indicates the minimum PPV cutoff for "good" barcodes. Barcodes whose entire confidence interval sits above the cutoff are colored blue, while those that do not are colored black.
#'
#' @param qc List, results from the \code{misread.qc} or \code{misread.qc.DG} function.
#' @param min_PPV Numeric, PPV cutoff for "good" barcodes. Default 0.8.
#' @return ggplot object showing estimated PPV, with its 95\% confidence interval, for each gene barcode with cutoff.
#' @examples
#' codebook <- matrix(c(
#'   0, 0, 1, 0, 1, 1,
#'   0, 1, 0, 1, 0, 1,
#'   1, 0, 0, 1, 1, 0,
#'   1, 1, 1, 0, 0, 0
#' ), nrow = 4, byrow = TRUE)
#' rownames(codebook) <- c("Gene1", "Gene2", "Blank1", "Blank2")
#'
#' STdata <- data.frame(
#'   rates     = c(500, 800, 50, 30),
#'   variance  = c(25, 25, 10, 10),
#'   counts    = c(480, 790, 55, 25),
#'   row.names = rownames(codebook)
#' )
#'
#' qc <- misread.qc(STdata, codebook, n_forks = 1, max_flips = 2, maxeval = 20, verbose = FALSE)
#' plot_PPV(qc)
#' @export
plot_PPV <- function(
    qc,
    min_PPV = 0.8
  ) {
   
    # Grab data, genes only (blanks have PPV of zero by construction)
    if (is.null(qc$erctc_plus)) stop("qc must be output from misread.qc or misread.qc.DG (with $erctc_plus)")
    gene_mask <- !grepl("Blank", rownames(qc$erctc_plus))
    PPV       <- qc$erctc_plus$PPV[gene_mask]
    PPV_lower <- qc$erctc_plus$PPV_lower[gene_mask]
    PPV_upper <- qc$erctc_plus$PPV_upper[gene_mask]
   
    # Sort by decreasing values
    above_cutoff <- rep("Bad", length(PPV))
    above_cutoff[which(PPV_lower > min_PPV)] <- "Good"
    ord <- order(PPV_lower, decreasing = TRUE)
    df <- data.frame(
      x            = seq_along(PPV),
      PPV          = PPV[ord],
      PPV_lower    = PPV_lower[ord],
      PPV_upper    = PPV_upper[ord],
      above_cutoff = above_cutoff[ord]
      )
   
    # Plot
    PPV_plot <- ggplot(df, aes(x = .data$x, y = .data$PPV)) +
      geom_errorbar(aes(ymin = .data$PPV_lower, ymax = .data$PPV_upper, color = .data$above_cutoff), width = 0, alpha = 0.5) +
      geom_point(aes(color = .data$above_cutoff), size = 3) +
      geom_hline(yintercept = min_PPV, linetype = "dashed", color = "red") +
      theme_minimal() +
      theme(
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.text.x        = element_blank(),
        axis.ticks.x       = element_blank()) +
      scale_color_manual(values = c("Good" = "blue", "Bad" = "black")) +
      guides(color = "none") +
      labs(
        y     = paste0("Estimated PPV"),
        x     = paste0("Gene barcodes by PPV value"),
        title = "Estimated Precision (PPV) by Gene Barcode, with 95% CI")
   
    return(PPV_plot)
   
  }

#' Plot predicted vs observed counts from \code{misread.qc} or \code{misread.qc.DG} results
#' 
#' This function takes the results from the \code{misread.qc} or \code{misread.qc.DG} function and makes a plot comparing the predicted error-corrected counts (ecc) to the observed counts for each barcode. Both predicted and observed counts are plotted on a log scale for better visibility. Barcodes are sorted by decreasing observed count, with gene barcodes shown first and blank barcodes shown second. A dashed vertical line indicates the separation between gene and blank barcodes. For \code{misread.qc.DG} results, predicted counts are simulated counts from \code{N_cells} simulated cells, so the observed count shown for each barcode is its observed per-cell rate times \code{N_cells}.
#' 
#' @param qc List, results from the \code{misread.qc} or \code{misread.qc.DG} function.
#' @return ggplot object showing predicted vs observed counts for each barcode.
#' @examples
#' codebook <- matrix(c(
#'   0, 0, 1, 0, 1, 1,
#'   0, 1, 0, 1, 0, 1,
#'   1, 0, 0, 1, 1, 0,
#'   1, 1, 1, 0, 0, 0
#' ), nrow = 4, byrow = TRUE)
#' rownames(codebook) <- c("Gene1", "Gene2", "Blank1", "Blank2")
#'
#' STdata <- data.frame(
#'   rates     = c(500, 800, 50, 30),
#'   variance  = c(25, 25, 10, 10),
#'   counts    = c(480, 790, 55, 25),
#'   row.names = rownames(codebook)
#' )
#'
#' qc <- misread.qc(STdata, codebook, n_forks = 1, max_flips = 2, maxeval = 20, verbose = FALSE)
#' plot_counts(qc)
#' @export
plot_counts <- function(
    qc
  ) {
    
    # Set colors
    bc_type_colors <- c(
      "Gene (pred)" = "skyblue1", "Blank (pred)" = "gray",
      "Gene (obs)"  = "skyblue4", "Blank (obs)"  = "gray20"
    )
    
    # Grab data
    if (is.null(qc$erctc_plus) || is.null(qc$STdata)) stop("qc must be output from misread.qc or misread.qc.DG")
    count_pred <- qc$erctc_plus$ecc
    if (!is.null(qc$STdata$count_observed)) {
      # ... misread.qc output: observed counts and species names are columns of STdata
      count_obs <- qc$STdata$count_observed
      species   <- qc$STdata$species
    } else {
      # ... misread.qc.DG output: predictions are on the scale of N_cells simulated cells
      if (is.null(qc$settings$N_cells)) stop("qc looks like misread.qc.DG output, but is missing $settings$N_cells")
      count_obs <- qc$STdata$rates * qc$settings$N_cells
      species   <- rownames(qc$STdata)
    }
    
    # Mask data
    blank_mask              <- grepl("Blank", species)
    bc_type                 <- rep("Gene (pred)", length(count_pred))
    bc_type[blank_mask]     <- "Blank (pred)"
    bc_type_obs             <- rep("Gene (obs)", length(count_obs))
    bc_type_obs[blank_mask] <- "Blank (obs)"
    
    # Prepare data frame for plotting
    df <- data.frame(
      index   = c(seq_along(count_pred), seq_along(count_obs)), 
      Count   = c(count_pred, count_obs),
      bc_type = c(bc_type, bc_type_obs)
    )
    df$Count[which(df$Count < 1)] <- 1
    df$bc_type <- factor(
      df$bc_type, 
      levels = c(
        "Gene (pred)", "Gene (obs)", 
        "Blank (pred)", "Blank (obs)"
      )
    )
    
    # Make plot
    N_genes <- sum(!blank_mask)
    counts_sorted_plot <- ggplot(df) +
      geom_point(size = 1.5, aes(x = .data$index, y = .data$Count, color = .data$bc_type)) +
      geom_vline(
        xintercept = mean(c(N_genes, N_genes+1)), 
        color = "black", 
        linetype = "dashed", 
        linewidth = 0.5
      ) +
      scale_y_log10() +  # Log scale for better visibility
      scale_color_manual(values = bc_type_colors) +
      labs(title = "Predicted vs Observed Counts", x = "Barcodes sorted by observed count", y = "Spot count", color = "Count type") +
      theme_minimal() +
      theme(legend.position = "right")
    
    return(counts_sorted_plot)
    
  }

#' Plot estimated flip rates from \code{misread.qc}, \code{misread.qc.DG}, or \code{sim.benchmark} results
#' 
#' This function takes the results from the \code{misread.qc} or \code{misread.qc.DG} function (a single point estimate of the bit-flip rates) or the \code{sim.benchmark} function (bit-flip rates estimated across simulation replicates) and makes a plot showing the estimated bit-flip rates for each bit, separated by flip type (1>0 vs 0>1). When given \code{sim.benchmark} output, the plot shows the distribution (violin plots) of estimates across replicates; when given \code{misread.qc} or \code{misread.qc.DG} output, it shows the single point estimate for each bit. The violins are all drawn to the same width, so only their vertical extent is informative.
#' 
#' @param qc List, results from the \code{misread.qc}, \code{misread.qc.DG}, or \code{sim.benchmark} function.
#' @return ggplot object showing estimated flip rates for each bit and flip type; a distribution (violin plots) when \code{qc} comes from \code{sim.benchmark}, or point estimates when \code{qc} comes from \code{misread.qc} or \code{misread.qc.DG}.
#' @examples
#' codebook <- matrix(c(
#'   0, 0, 1, 0, 1, 1,
#'   0, 1, 0, 1, 0, 1,
#'   1, 0, 0, 1, 1, 0,
#'   1, 1, 1, 0, 0, 0
#' ), nrow = 4, byrow = TRUE)
#' rownames(codebook) <- c("Gene1", "Gene2", "Blank1", "Blank2")
#'
#' STdata <- data.frame(
#'   rates     = c(500, 800, 50, 30),
#'   variance  = c(25, 25, 10, 10),
#'   counts    = c(480, 790, 55, 25),
#'   row.names = rownames(codebook)
#' )
#'
#' # Point estimates from a single misread.qc fit
#' qc <- misread.qc(STdata, codebook, n_forks = 1, max_flips = 2, maxeval = 20, verbose = FALSE)
#' plot_fr(qc)
#'
#' # Distribution across replicates from sim.benchmark
#' bm <- sim.benchmark(
#'   STdata, codebook,
#'   n_sims = 2, n_forks = 1, max_flips = 2, maxeval = 20, verbose = FALSE
#' )
#' plot_fr(bm)
#' @export
plot_fr <- function(
    qc
  ) {
    # Identify source and extract flip-rate/correlation matrix (rows = samples, 
    # columns = parameters). sim.benchmark gives multiple estimates (one row per 
    # simulation replicate) in $fr__est; misread.qc and misread.qc.DG give a single 
    # point estimate as a named vector in $fliprates, treated here as a one-row matrix.
    if (!is.null(qc$fr__est)) {
      fr_mat   <- qc$fr__est
      fr_names <- colnames(fr_mat)
      if (is.null(fr_names)) stop("qc$fr__est must have column names identifying each flip-rate/correlation parameter (see sim.benchmark)")
    } else if (!is.null(qc$fliprates)) {
      fr_names <- names(qc$fliprates)
      if (is.null(fr_names)) stop("qc$fliprates must have names identifying each flip-rate/correlation parameter (see misread.qc)")
      fr_mat   <- matrix(qc$fliprates, nrow = 1, dimnames = list(NULL, fr_names))
    } else {
      stop("qc must be output from misread.qc or misread.qc.DG (with $fliprates) or sim.benchmark (with $fr__est)")
    }
    
    # Make masks
    mask10    <- grepl("rate10", fr_names)
    mask01    <- grepl("rate01", fr_names)
    n_samples <- nrow(fr_mat)
    N_bits    <- sum(mask10)
    if (sum(mask01) != N_bits) stop("Number of rate10 and rate01 entries must be the same")
    # Grab data
    fr           <- matrix(NA, nrow = 2*n_samples*N_bits, ncol = 3)
    colnames(fr) <- c("value", "bit", "type")
    fr           <- as.data.frame(fr)
    for (i in seq_len(N_bits)) {
      # Indexing stipulated by the misread.qc / sim.benchmark functions
      idx10              <- (i-1)*n_samples + seq_len(n_samples)
      idx01              <- (N_bits + i-1)*n_samples + seq_len(n_samples)
      fr[idx10, "value"] <- fr_mat[, paste0("rate10_bit", i) == fr_names]
      fr[idx10, "bit"]   <- i
      fr[idx10, "type"]  <- "1>0"
      fr[idx01, "value"] <- fr_mat[, paste0("rate01_bit", i) == fr_names]
      fr[idx01, "bit"]   <- i
      fr[idx01, "type"]  <- "0>1"
    }
    fr$bit <- as.factor(fr$bit)
    # Make plot: violin distributions across replicates for sim.benchmark output, 
    # points for a single point estimate. Violins are scaled to a common width 
    # (scale = "width") and outlined in their fill color, as under the default 
    # equal-area scaling a tall violin is drawn too thin for its fill to show. geom_point() doesn't render `fill`, so 
    # it's mapped to `color` instead in that case.
    if (n_samples > 1) {
      plt <- ggplot(fr, aes(.data$bit, .data$value, fill = .data$type, color = .data$type)) +
        geom_violin(scale = "width", width = 0.8, alpha = 0.6, linewidth = 0.3) +
        labs(title = "Estimated Flip Rate Distributions Across Simulations", x = "Bit", y = "Flip Rate", fill = "Flip Type", color = "Flip Type")
    } else {
      plt <- ggplot(fr, aes(.data$bit, .data$value, color = .data$type)) +
        geom_point(size = 3) +
        labs(title = "Estimated Flip Rates", x = "Bit", y = "Flip Rate", color = "Flip Type")
    }
    plt <- plt +
      theme_minimal() +
      facet_grid(type ~ .)
    return(plt)
  }

#' Plot MCMCSA step diagnostics from \code{misread.qc.DG} results
#' 
#' This function takes the results from the \code{misread.qc.DG} function and makes a plot tracing the Markov chain Monte Carlo simulated annealing (MCMCSA) walk, step by step. Four quantities are shown in stacked panels sharing a common step axis: the data term of the objective (the mean squared log error of the simulated counts, without the penalties; the penalized msle for results which do not record the data term), the mean (across bits) 1>0 flip rate, the mean 0>1 flip rate, and the mean (across gene barcodes) simulated PPV. Dashed vertical lines mark the two phase boundaries of the walk: the end of the flip-rate search and the end of burn-in. Only the steps to the right of the second line (the resamples) are summarized in the \code{erctc_plus} and \code{fliprates} elements of the \code{misread.qc.DG} results. A walk that has settled will show all four traces flat and stationary to the right of that line.
#' 
#' @param qc List, results from the \code{misread.qc.DG} function.
#' @return ggplot object tracing the data term of the msle, mean flip rates, and mean PPV across the steps of the MCMCSA walk.
#' @examples
#' codebook <- matrix(c(
#'   0, 0, 1, 0, 1, 1,
#'   0, 1, 0, 1, 0, 1,
#'   1, 0, 0, 1, 1, 0,
#'   1, 1, 1, 0, 0, 0
#' ), nrow = 4, byrow = TRUE)
#' rownames(codebook) <- c("Gene1", "Gene2", "Blank1", "Blank2")
#'
#' STdata <- data.frame(
#'   rates     = c(500, 800, 50, 30),
#'   variance  = c(25, 25, 10, 10),
#'   counts    = c(480, 790, 55, 25),
#'   row.names = rownames(codebook)
#' )
#'
#' # Tiny schedule and cell count, just to keep the example fast
#' dg <- misread.qc.DG(
#'   STdata, codebook,
#'   resamples = 4, burnin = 4, FR_search = 4, N_cells = 50,
#'   n_forks = 1, n_tracker_updates = 0, max_calls_per_step = 10, verbose = FALSE
#' )
#' plot_MCMCsteps(dg)
#' @export
plot_MCMCsteps <- function(
    qc
  ) {
   
    # Check input
    needed <- c("msle", "PPV_by_step", "rate10_mean_by_step", "rate01_mean_by_step", "settings")
    if (!all(needed %in% names(qc))) stop("qc must be output from misread.qc.DG")
   
    # Assemble traces, one row per step and panel
    n_steps     <- length(qc$msle)
    has_data    <- !is.null(qc$msle_data) && length(qc$msle_data) == n_steps
    panel_names <- c(if (has_data) "msle (data term)" else "msle", "Mean flip rate (1>0)", "Mean flip rate (0>1)", "Mean PPV (genes)")
    df <- data.frame(
      step  = rep(seq_len(n_steps), times = 4),
      value = c(
        if (has_data) qc$msle_data else qc$msle,
        qc$rate10_mean_by_step,
        qc$rate01_mean_by_step,
        rowMeans(as.matrix(qc$PPV_by_step), na.rm = TRUE)
      ),
      panel = factor(rep(panel_names, each = n_steps), levels = panel_names)
    )
   
    # Set v-line points, half a step past the last step of each phase
    vline_points <- c(qc$settings$FR_search, qc$settings$FR_search + qc$settings$burnin) + 0.5
   
    # Make plot
    steps_plot <- ggplot(df, aes(x = .data$step, y = .data$value)) +
      geom_line() +
      geom_vline(
        xintercept = vline_points,
        color      = "black",
        linetype   = "dashed",
        linewidth  = 0.5
      ) +
      facet_grid(panel ~ ., scales = "free_y") +
      labs(title = "MCMCSA Step Diagnostics", x = "Step", y = "Value") +
      theme_minimal()
   
    return(steps_plot)
   
  }
