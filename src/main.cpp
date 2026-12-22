
// Rcpp
// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::depends(BH)]]
// [[Rcpp::depends(nloptr)]]
#include <Rcpp.h>
#include <RcppEigen.h>
#include <cmath>
#include <unordered_set>
#include <map>          // std::map, used by draw_structured_corr() to group bits by round/channel
#include <numeric>      // std::accumulate
#include "mc_parallel_utils.h" // batch map-reduce dispatched via parallel::mcparallel()/mccollect(), Windows-guarded
#include <nloptrAPI.h>  // L-BFGS and other gradient-based optimizers, via nloptr's bundled NLopt --
                        // plain C API only: nloptrAPI.h proxies each call through R's CCallable
                        // registry (R_GetCCallable("nloptr", ...)) rather than linking a system
                        // libnlopt, but nloptr does not register nlopt_set_munge, which the C++
                        // nlopt.hpp wrapper needs -- see nlopt_msle_trampoline below for the hand
                        // -rolled replacement for what that wrapper would otherwise do for us.
#include <boost/math/distributions/normal.hpp>       // norm_cdf() -- native (no R callback) normal CDF/quantile
#include <boost/math/special_functions/owens_t.hpp>  // bvn_cdf_uppertail() -- native bivariate normal CDF
#include <boost/math/distributions/poisson.hpp>      // dg_ppois_lower() -- native (no R callback) Poisson CDF
#include <boost/random/mersenne_twister.hpp>         // boost::random::mt19937 -- portable RNG engine
#include <boost/random/normal_distribution.hpp>      // boost::random::normal_distribution
#include <boost/random/bernoulli_distribution.hpp>   // boost::random::bernoulli_distribution
#include <boost/random/gamma_distribution.hpp>       // boost::random::gamma_distribution
#include <boost/random/poisson_distribution.hpp>     // boost::random::poisson_distribution
#include <boost/random/uniform_01.hpp>               // boost::random::uniform_01
#include <boost/random/uniform_int_distribution.hpp> // boost::random::uniform_int_distribution
using namespace Rcpp;
using namespace Eigen;

// Hamming distance
// int dist = __builtin_popcountll(a ^ b);

/*
 * Outline: 
 *  1. Basic data structures 
 *  2. Helper functions 
 *  3. Dichotomized-Gaussian (DG) correlation-matrix helpers
 *  4. Functions for spot decoding
 *  5. Functions to analytically compute expected counts 
 *  6. mQC and helpers (conditional probability model)
 *  7. Diagnostic and benchmarking functions related to mQC
 *  8. Bernoulli simulation functions (mQC)
 *  9. DG simulation functions (mQC_DG)
 *  10. Forward-model diagnostics (both methods)
 *  11. testthat helpers
 */

// Define aliases for compact code
using V64  = std::vector<uint64_t>;
using Vint = std::vector<int>;
using Vdbl = std::vector<double>;
using Vboo = std::vector<bool>;
using Vstr = std::vector<std::string>;
using LUT  = std::unordered_map<uint64_t, int>;
using LUTr = std::unordered_map<int, V64>;

/*
 * *********************************************************************************************************************
 * Console output switch
 */

// All progress printing in this file goes through ff_out() rather than Rcpp::Rcout directly, so the
// R-level `verbose` argument of misread.qc()/misread.qc.DG()/sim.benchmark() can silence it.
static bool ff_verbose = true;

// Returns Rcpp::Rcout when verbose, else a stream with no buffer (every << on it is a no-op).
static std::ostream& ff_out() {
    static std::ostream null_stream(nullptr);
    return ff_verbose ? static_cast<std::ostream&>(Rcpp::Rcout) : null_stream;
  }

// RAII guard: sets ff_verbose for the lifetime of one exported call and restores the previous value on
// every exit path (including exceptions), so a quiet call can never leave later calls silenced.
struct VerboseGuard {
    bool prev;
    explicit VerboseGuard(bool v) : prev(ff_verbose) {ff_verbose = v;}
    ~VerboseGuard() {ff_verbose = prev;}
    VerboseGuard(const VerboseGuard&)            = delete;
    VerboseGuard& operator=(const VerboseGuard&) = delete;
  };

/*
 * *********************************************************************************************************************
 * Basic data structures
 */

// Barcode codebook
struct Codebook {
    // ... Note: Experimental structure (rounds and channels) captured in FlipRatePriors
    int  N_bits;
    V64  barcodes; // list of barcodes
    Vstr species;  // list of species (gene or blank) names, order matches barcodes
    Vint blanks;   // list of indexes of barcodes and species, giving which are blanks
    Vint genes;    // same, but giving indexes of genes
  };

// Optimizer results tracking
struct EvalResults {
    Vdbl msle_hist;   // covering each optimizer step
    Vdbl ehc;         // expected hit count, for each barcode (best optimizer step)
    Vdbl ecc;         // expected corrected count, ... 
    Vdbl erc;         // expected read count, ... 
    Vdbl true_counts; // true counts used for each barcode (best optimizer step): scaled or fitted, see ST_data.fitted_true_counts
    Vdbl ebc;         // expected background count, for each barcode (best optimizer step); empty unless ST_data.empty_sites
    double k_empty = 0.0; // number of empty spots (best optimizer step); zero unless ST_data.empty_sites
    int  n_evals = 0; // length of msle_hist
  };

// Flip rates
struct FlipRates {
    Vdbl rate10;      // P(1 -> 0) for each bit, so length = N_bits
    Vdbl rate01;      // P(0 -> 1) for each bit, so length = N_bits
    Vdbl log_rate10;  // Pre-computed log(rate10): log P(1->0) for each bit, used in TR
    Vdbl log_rate01;  // Pre-computed log(rate01): log P(0->1) for each bit, used in TR
    Vdbl corr1;       // Strict lower triangle of luminance noise correlations when bit i (i.e., column bit) is 1 
    Vdbl corr0;       // ... when bit i is 0
  }; 

// Flip rate priors
struct FlipRatePriors {
    double expected10           = 0.10;  // expected rate at which 1 bits flip to 0s
    double expected01           = 0.05;  // expected rate at which 0 bits flip to 1s
    double sd10                 = 0.05;  // standard deviation of the 1-to-0 flip rate (of the rate itself)
    double sd01                 = 0.025; // standard deviation of the 0-to-1 flip rate (of the rate itself)
    double expectedcorr         = 0.0;  // expected baseline flip-correlation between bits, before considering channels and rounds
    double sdcorr               = 0.2;  // standard deviation of flip-correlation between bits, before considering channels and rounds
    double round_corr_sd        = 0.2;  // standard deviation fed into each round's own local correlation draw
    double channel_rho          = 0.5;  // equicorrelation value shared by every pair within a channel, before w_channel scaling (must be >= -1/(m-1) for the smallest channel group of size m)
    double w_round              = 0.7;  // fraction of each bit's variance attributed to round membership (0 disables the round tier)
    double w_channel            = 0.1;  // fraction attributed to channel membership (0 disables the channel tier); w_round + w_channel must be <= 1
    bool   use_latent_structure = false;
    Vdbl   sdcorr_pairs;
    Vint   latent_bit_round;
    Vint   latent_bit_channel;
    /*
     * Structured priors: 
     *    sdcorr_pairs: Optional per-pair override of sdcorr (same strict-lower-triangle pair index as corr1 and corr0,
     *      i.e. pair (i,j), j<i, at lower_tri_index(i, j)). Empty (default) means "not set" and falls back to sdcorr.
     *      Lets a caller express a tiered correlation prior (e.g. a wide prior for bit-pairs sharing an imaging round,
     *      a narrower one for pairs only sharing a color channel, and a tight near-zero prior for everything else)
     *      via R's build_corr_priors(), instead of one global sd for all pairs.
     *      
     *    latent_bit_round and latent_bit_channel: Two-level latent-factor structured-truth generative mode, used only 
     *      by draw_random_fr() -- NOT used by the fitting penalty above (that's sdcorr or sdcorr_pairs). Active 
     *      when use_latent_structure is true. latent_bit_round and latent_bit_channel are both length N_bits each, 
     *      arbitrary integer group codes; set by R's build_corr_priors() from bit_org, and switched on only by
     *      sim.benchmark() for its stipulated priors). Lets sim.benchmark() simulate a "true" 
     *      correlation structure organized by, e.g., imaging round and color channel, instead of i.i.d. draws across 
     *      all pairs.
     *
     *    Fixed correlations: a pair whose prior sd (its entry of sdcorr_pairs, or sdcorr when sdcorr_pairs is empty)
     *      is zero has both of its correlations fixed at expectedcorr in misread.qc(): they are not drawn, not fitted,
     *      not penalized, and add no variance to the interval. So sd_other = 0 in build_corr_priors() gives a model in
     *      which only bits sharing an imaging round or a color channel correlate, and sdcorr = 0 (no bit_org) gives
     *      independent flips. (Added 12 December 2026, audit H9.)
     */
  };

// Prior sd of correlation pair i, and whether that pair is fixed at expectedcorr (sd of zero; see FlipRatePriors)
inline double corr_prior_sd(const FlipRatePriors& p, int i) {return p.sdcorr_pairs.empty() ? p.sdcorr : p.sdcorr_pairs[i];}
inline bool   corr_is_fixed(const FlipRatePriors& p, int i) {return corr_prior_sd(p, i) <= 0.0;}

// Spatial transcriptomics data
struct ST_data {
    // ST data, vectors of length N_barcodes
    Vdbl           bc_rates;            // Expected count, per cell
    Vdbl           bc_variance;         // Expected variance in count, among cells
    Vint           bc_counts;           // Total counts for each barcode across all cells
    // Codebook and look-up tables
    Codebook       cb;
    int            maxHam;              // Max correctable Hamming distance
    LUT            correction_table;
    LUTr           correction_table_inverted;
    // Parameter estimation
    EvalResults    eval_results;
    Vint           bc_counts_true;      // Expected true counts for each barcode, based on estimated misread loss
    double         best_msle;
    int            n_forks;             // For computing expected counts in parallel
    int            max_flips;           // For approximating expected counts estimate by ignoring highly unlikely misreads
    int            report_freq;
    // Regularization
    Vdbl           msle_weights;
    FlipRatePriors fr_priors;
    double         prior_weight       = 0.0;
    double         dispersion_weight  = 0.0;
    // Exact-match read counts
    bool           has_erc_obs        = false;
    Vint           bc_counts_erc_obs;
    double         erc_weight         = 0.0;
    // Feasibility penalty (shared with mQC_DG's MCMCSA objective; see dg_feasibility_penalty())
    double         feasibility_weight = 0.0;
    int            max_fs_bc          = 40;
    // Number of bit flips the correction table is guaranteed to correct (set by load_STdata())
    int            n_correctable      = 0;
    // True-count handling in mQC(). Scaled (false, the default): bc_counts_true is set once, before fitting, as the
    // observed count times one misread-loss scaler. Fitted (true): every objective evaluation solves for the
    // non-negative true counts that reproduce the observed gene counts at the current flip rates (blanks fixed
    // at zero), and bc_counts_true is not used.
    bool           fitted_true_counts = false;
    Vint           is_gene_source;      // 1 for genes, 0 for blanks
    Vdbl           true_counts_fit;     // fitted true counts: last solution (warm start for the next evaluation)
    // Background from empty spots. An empty spot holds no transcript: its true binary series is the zero
    // word, so each of its bits flips at its 0->1 rate (with the corr0 correlations), and it becomes a background
    // spot of barcode b when its read is corrected to b (see empty_site_rates()). The one new parameter is the
    // number of empty spots, k_empty = bg_scale * exp(x_bg), with x_bg the last element of the optimizer's
    // parameter vector (after the flip rates and correlations) and bg_scale the total observed corrected count.
    bool           empty_sites         = false;
    double         bg_scale            = 1.0;
    double         misread_loss_scaler = 1.0; // scaled true counts: the scaler, kept so that true counts can be recomputed as scaler * max(observed - expected background, 0)
    /*
     * Regularization terms:
     *
     *   1. per-barcode weights for the corrected-count MSLE term (used to up-weight blank barcodes,
     *   whose true hit count is known to be zero and which therefore carry information
     *   about misassignment/cross-talk that would otherwise be swamped by well-expressed genes).
     *
     *   2. a Gaussian prior pulling flip rates/correlations toward plausible values (mainly to regularize
     *   the otherwise unidentifiable pairwise bit-flip correlation terms).
     *
     *   3. dispersion_weight penalizes the empirical variance of corr1 (and, separately, corr0) across
     *   bit-pairs for deviating from sdcorr^2. Without this, a degenerate solution where all corr1[i] (or
     *   corr0[i]) collapse to the same value -- including all zero -- incurs no extra cost beyond the
     *   pointwise term, even though a nonzero sdcorr says we expect heterogeneity across bit-pairs.
     *
     *   4. feasibility_weight penalizes corr1/corr0 for asking for correlations between reads which no
     *   (PSD) per-barcode Gaussian correlation structure could deliver -- see
     *   dg_feasibility_penalty(), which first converts them to correlations between reads -- so this
     *   fit stays comparable to what the DG method (mQC_DG) could actually simulate.
     *
     * Exact-match read counts:
     *
     *   Optional joint fit on exact-match (uncorrected) read counts, in addition to the corrected-count fit.
     *   This gives the optimizer a second, independent observable that constrains how much of each barcode's
     *   corrected count came from exact matches vs. correction, which is otherwise invisible to a
     *   corrected-count-only objective.
     */
  };

// Weights controlling the fit objective's up-weighting and regularization terms
struct Weights {
    double blank       = 1.0; // upweight blank barcodes' corrected/read-count MSLE contribution
    double prior       = 0.0; // Gaussian prior-penalty strength on flip rates/correlations (0 disables)
    double dispersion  = 0.0; // dispersion-penalty strength matching empirical variance of corr1/corr0 to sdcorr^2 (0 disables)
    double erc         = 0.0; // joint exact-match (uncorrected) read-count MSLE term strength (0 disables; ignored if bc_counts has no "counts_uncorrected" column)
    double feasibility = 0.0; // feasibility-penalty strength for corr1/corr0 asking for correlations between reads which correlated Gaussians cannot deliver (0 disables)
    double max_blank   = 1.0; // mQC_DG() only: blank weight at the start of the FR_search/burn-in schedule
    double min_blank   = 1.0; // mQC_DG() only: blank weight by the end of burn-in (the schedule's held value)
    /*
     * Note: max_blank and min_blank are mQC_DG()-only (the blank-weight schedule's start and end); R always resolves 
     * these from the data before calling, since a sensible value depends on the gene/blank counts, but they still 
     * need some literal fallback here for a direct C++-side call that omits them.
     */
  };

// Spot simulation
struct SpotSim {
    Vint read_counts;      // For each barcode, the total number of spots read as that barcode,
    Vint corrected_counts; // ... corrected to that barcode
    Vint hit_counts;       // ... and correctly read as that barcode
  };

// One MCMCSA step's simulation-fit result
struct DGStepResult {
    double sim_msle;
    Vdbl   PPV_genes;        // length N_genes, may contain NaN
    Vdbl   read_counts;      // length N_barcodes, natural order (genes then blanks)
    Vdbl   corrected_counts; // length N_barcodes, natural order
    Vdbl   hit_counts;       // length N_barcodes, natural order
    Vdbl   background_counts; // length N_barcodes, natural order: simulated empty spots decoded as that barcode (zeros when none are simulated)
    Vdbl   true_counts;       // length N_barcodes, natural order: true spots simulated for each barcode this step (over the N_cells simulated cells)
    /*
     * This is the scalar sim-msle objective that drives MCMCSA acceptance (and is reported out as misread.qc.DG()'s 
     * "msle"), this step's per-gene PPV (reported out as "PPV_by_step"), and this step's per-barcode read, corrected, 
     * and hit counts in natural STdata row order (genes and blanks, consumed by mQC_DG() to build "erctc_plus" -- never 
     * themselves returned to R, so the only things crossing the R/C++ boundary per step stay small). PPV_genes is NaN 
     * for any gene with zero corrected spots this step, which is expected and legitimate at small N_cells.
     */
  };

/*
 * *********************************************************************************************************************
 * Helper functions
 */

// Objective: mean squared log error
double compute_msle(
    const Vint& obs_counts,   // observed corrected counts
    const Vdbl& pred_counts,  // predicted corrected counts
    const Vdbl& weights       // per-barcode weight (e.g., to up-weight blanks)
  ) {
    int N_barcodes = obs_counts.size();
    if (pred_counts.size() != N_barcodes) {Rcpp::stop("obs_counts and pred_counts must be the same length.");}
    if (weights.size()     != N_barcodes) {Rcpp::stop("obs_counts and weights must be the same length.");}
    double msle       = 0.0;
    double weight_sum = 0.0;
    for (int b = 0; b < N_barcodes; ++b) {
      double le = std::log((pred_counts[b] + 1.0) / (static_cast<double>(obs_counts[b]) + 1.0)); // log(A) - log(B) = log(A/B)
      msle       += weights[b] * le * le;
      weight_sum += weights[b];
    }
    msle /= weight_sum;
    return msle;
  }

// Linearly spaced sequence of n values from `from` to `to`, inclusive
Vdbl lin_seq(
    double from,
    double to,
    int    n
  ) {
    Vdbl out(n);
    if (n == 1) {out[0] = from; return out;}
    for (int i = 0; i < n; ++i) {out[i] = from + (to - from) * static_cast<double>(i) / static_cast<double>(n - 1);}
    // ^ ... same semantics as R's seq(from, to, length.out = n), including returning `from` (not `to`) when n == 1.
    return out;
  }

// Integer version of lin_seq(): the same linear sequence, rounded to the nearest integer.
Vint lin_seq_int(
    int from,
    int to,
    int n
  ) {
    Vdbl seq = lin_seq(static_cast<double>(from), static_cast<double>(to), n);
    Vint out(n);
    std::transform(seq.begin(), seq.end(), out.begin(), [](double x) {return static_cast<int>(std::lround(x));});
    return out;
  }

// Two-phase (FR_search-then-burn-in) annealing schedule
Vdbl build_annealing_schedule(
    double max_val,
    double min_val,
    int    FR_search,
    int    burnin,
    int    resamples
  ) {
    Vdbl schedule = lin_seq(max_val, min_val, FR_search);
    Vdbl burn_in  = lin_seq(max_val, min_val, burnin);
    schedule.insert(schedule.end(), burn_in.begin(), burn_in.end());
    schedule.insert(schedule.end(), resamples, min_val);
    return schedule;
    /*
     * lin_seq() from max_val to min_val over FR_search steps, the same ramp repeated over burnin steps, 
     * then held at min_val for resamples steps. Used by mQC_DG() to build its step-size, temperature, 
     * and blank-weight schedules.
     */
  }

// Integer version of build_annealing_schedule(), for mQC_DG()'s bit/pair-retention schedules.
Vint build_annealing_schedule_int(
    int max_val,
    int min_val,
    int FR_search,
    int burnin,
    int resamples
  ) {
    Vint schedule = lin_seq_int(max_val, min_val, FR_search);
    Vint burn_in  = lin_seq_int(max_val, min_val, burnin);
    schedule.insert(schedule.end(), burn_in.begin(), burn_in.end());
    schedule.insert(schedule.end(), resamples, min_val);
    return schedule;
  }

// String search returning indexes
Vint grep_idx(
    CharacterVector x,
    std::string     s,
    bool            neg = false
  ) {
    Vint idx;
    for (int i = 0; i < x.size(); ++i) {
      std::string xi = Rcpp::as<std::string>(x[i]);
      if (xi.find(s) != std::string::npos) {
        if (!neg) {
          idx.push_back(i);  
        }
      } else if (neg) {
        idx.push_back(i);
      }
    }
    return idx;
  }

// Index of pair (i, j), j < i, within the strict lower triangle's canonical linear order.
inline int lower_tri_index(
    int i,
    int j
  ) {
    return i * (i - 1) / 2 + j;
   
    /*
     * This is the canonical linear order corr1/corr0/sdcorr_pairs all use throughout this file
     * (and that lower_tri_pairs_raw()/its R-facing export below enumerate in that same order).
     * Single source of truth for this formula: every other site that needs it (TR(),
     * dg_raw_gaussian_corr(), dg_feasibility_penalty(), draw_structured_corr()) calls this instead
     * of writing i*(i-1)/2+j itself, so the formula can't drift between call sites.
     */
  }

// Enumerate the strict lower triangle's canonical pair order for N_bits bits.
std::pair<Vint, Vint> lower_tri_pairs_raw(
    int N_bits
  ) {
    int  corr_free = N_bits * (N_bits - 1) / 2;
    Vint is(corr_free), js(corr_free);
    int  k = 0;
    for (int i = 1; i < N_bits; ++i) {
      for (int j = 0; j < i; ++j) {
        is[k] = i;
        js[k] = j;
        ++k;
      }
    }
    return {is, js};
   
    /*
     * Pair (i, j) sits at linear index lower_tri_index(i, j), and walking i = 1..N_bits-1,
     * j = 0..i-1 visits those indices in increasing order, so a plain running counter matches
     * lower_tri_index() without computing it. Returns that enumeration as two parallel 0-based
     * index vectors (is[k], js[k] give the pair at linear index k) of length N_bits*(N_bits-1)/2.
     * This is the one place that order is built; draw_random_fr() and correlation_from_params()
     * (both below) call it instead of re-deriving the same nested loop, as does lower_tri_pairs()
     * (the R-facing export just below this), so none of them can drift out of sync with each other
     * or with lower_tri_index().
     */
  }

// R-facing export of lower_tri_pairs_raw(), as a 1-based i/j index matrix.
// [[Rcpp::export]]
IntegerMatrix lower_tri_pairs(
    int N_bits
  ) {
    auto pairs     = lower_tri_pairs_raw(N_bits);
    int  corr_free = pairs.first.size();
    IntegerMatrix out(corr_free, 2);
    colnames(out) = CharacterVector::create("i", "j");
    for (int k = 0; k < corr_free; ++k) {
      out(k, 0) = pairs.first[k]  + 1;
      out(k, 1) = pairs.second[k] + 1;
    }
    return out;
   
    /*
     * The strict lower triangle's canonical pair order, as a corr_free x 2 integer matrix with
     * 1-based (R-style) "i"/"j" columns -- row k (1-based) gives the pair at linear index k,
     * matching corr1/corr0's/sdcorr_pairs' own layout. Lets build_corr_priors() (R/main.R)
     * enumerate these pairs directly instead of hand-rolling the matching nested loop.
     */
  }

// Precompute log(rate10) and log(rate01) on a FlipRates whose rate10 and rate01 are already set
void fill_log_rates(FlipRates& fr) {
    int N_bits = fr.rate10.size();
    fr.log_rate10.assign(N_bits, 0.0);
    fr.log_rate01.assign(N_bits, 0.0);
    for (int i = 0; i < N_bits; ++i) {
      fr.log_rate10[i] = std::log(fr.rate10[i]);
      fr.log_rate01[i] = std::log(fr.rate01[i]);
    }
    /*
     * used by TR(). Shared by pack_fr() (building a FlipRates from a flat parameter vector) and by mQC_DG() 
     * (building one directly from its own already-structured per-bit/per-pair proposal vectors).
     */
  }

// Convert flip rate vector into structured FR object
FlipRates pack_fr(
    const Vdbl& rates_plus_corr,
    int         N_bits
  ) {
    // Initialize flip-rate structure
    FlipRates fr;
    // Assign flip rates
    fr.rate10.assign(rates_plus_corr.begin(), rates_plus_corr.begin() + N_bits);
    fr.rate01.assign(rates_plus_corr.begin() + N_bits, rates_plus_corr.begin() + 2*N_bits);
    // Find number of correlations (strict lower triangle) ... corr(i,j) = corrXXXX(lower_tri_index(i, j))
    int N_corrs = N_bits * (N_bits - 1) / 2;
    // Assign correlations
    fr.corr1.assign(rates_plus_corr.begin() + 2*N_bits, rates_plus_corr.begin() + 2*N_bits + N_corrs);
    fr.corr0.assign(rates_plus_corr.begin() + 2*N_bits + N_corrs, rates_plus_corr.end());
    // Precompute log flip rates used in TR
    fill_log_rates(fr);
    return fr;
  }

// Inverse of pack_fr(): flattens a FlipRates struct back to [rate10 | rate01 | corr1 | corr0].
// Used to pass the current trial point across the fork boundary when dispatching batches via
// parallel::mcparallel() (the packed struct itself isn't a plain R-serializable vector).
Vdbl unpack_fr(
    const FlipRates& fr
  ) {
    Vdbl out;
    out.reserve(fr.rate10.size() + fr.rate01.size() + fr.corr1.size() + fr.corr0.size());
    out.insert(out.end(), fr.rate10.begin(), fr.rate10.end());
    out.insert(out.end(), fr.rate01.begin(), fr.rate01.end());
    out.insert(out.end(), fr.corr1.begin(),  fr.corr1.end());
    out.insert(out.end(), fr.corr0.begin(),  fr.corr0.end());
    return out;
  }

// Extract flip rate priors from input
FlipRatePriors pack_fr_priors(
    const List& fliprate_priors
  ) {
    FlipRatePriors fr_priors; // Initializes with all defaults
    if (fliprate_priors.containsElementNamed("expected10"))
      fr_priors.expected10           = as<double>(fliprate_priors["expected10"]);
    if (fliprate_priors.containsElementNamed("expected01"))
      fr_priors.expected01           = as<double>(fliprate_priors["expected01"]);
    if (fliprate_priors.containsElementNamed("sd10"))
      fr_priors.sd10                 = as<double>(fliprate_priors["sd10"]);
    if (fliprate_priors.containsElementNamed("sd01"))
      fr_priors.sd01                 = as<double>(fliprate_priors["sd01"]);
    if (fliprate_priors.containsElementNamed("expectedcorr"))
      fr_priors.expectedcorr         = as<double>(fliprate_priors["expectedcorr"]);
    if (fliprate_priors.containsElementNamed("sdcorr"))
      fr_priors.sdcorr               = as<double>(fliprate_priors["sdcorr"]);
    // Optional tiered prior: per-pair sdcorr override (see FlipRatePriors::sdcorr_pairs)
    if (fliprate_priors.containsElementNamed("sdcorr_pairs")) {
      NumericVector sp               = as<NumericVector>(fliprate_priors["sdcorr_pairs"]);
      fr_priors.sdcorr_pairs         = Vdbl(sp.begin(), sp.end());
    }
    // Optional structured-truth generative mode (see FlipRatePriors::latent_bit_round etc.)
    if (fliprate_priors.containsElementNamed("latent_bit_round")) {
      IntegerVector lr               = as<IntegerVector>(fliprate_priors["latent_bit_round"]);
      fr_priors.latent_bit_round     = Vint(lr.begin(), lr.end());
    }
    if (fliprate_priors.containsElementNamed("latent_bit_channel")) {
      IntegerVector lc               = as<IntegerVector>(fliprate_priors["latent_bit_channel"]);
      fr_priors.latent_bit_channel   = Vint(lc.begin(), lc.end());
    }
    if (fliprate_priors.containsElementNamed("round_corr_sd"))
      fr_priors.round_corr_sd        = as<double>(fliprate_priors["round_corr_sd"]);
    if (fliprate_priors.containsElementNamed("channel_rho"))
      fr_priors.channel_rho          = as<double>(fliprate_priors["channel_rho"]);
    if (fliprate_priors.containsElementNamed("w_round"))
      fr_priors.w_round              = as<double>(fliprate_priors["w_round"]);
    if (fliprate_priors.containsElementNamed("w_channel"))
      fr_priors.w_channel            = as<double>(fliprate_priors["w_channel"]);
    if (fliprate_priors.containsElementNamed("use_latent_structure"))
      fr_priors.use_latent_structure = as<bool>(fliprate_priors["use_latent_structure"]);
    return fr_priors;
  }

// Extract weights from input (same containsElementNamed pattern as pack_fr_priors())
Weights pack_weights(
    const List& weights
  ) {
    Weights w; // Initializes with all defaults
    if (weights.containsElementNamed("blank"))       w.blank       = as<double>(weights["blank"]);
    if (weights.containsElementNamed("prior"))       w.prior       = as<double>(weights["prior"]);
    if (weights.containsElementNamed("dispersion"))  w.dispersion  = as<double>(weights["dispersion"]);
    if (weights.containsElementNamed("erc"))         w.erc         = as<double>(weights["erc"]);
    if (weights.containsElementNamed("feasibility")) w.feasibility = as<double>(weights["feasibility"]);
    if (weights.containsElementNamed("max_blank"))   w.max_blank   = as<double>(weights["max_blank"]);
    if (weights.containsElementNamed("min_blank"))   w.min_blank   = as<double>(weights["min_blank"]);
    return w;
  }

// Invert lookup table
LUTr invert_lookup_table(
    const LUT& lut
  ) {
    LUTr inverted;
    for (const auto& kv : lut) {
      uint64_t barcode = kv.first;
      int      label   = kv.second;
      inverted[label].push_back(barcode);
    }
    return inverted;
  }

// Pack vector barcode into integer
uint64_t pack(
    Vint bits
  ) {
    uint64_t packed = 0;
    for (int i = 0; i < bits.size(); ++i) {packed |= (uint64_t(bits[i]) << i);} 
    return packed;
  }

// Helper for generating barcodes near x
void generate_neighbors(
    uint64_t x,
    int      n_bits,
    int      dist,
    int      start_bit,
    V64&     out
  ) {
    if (dist == 0) {
      out.push_back(x);
      return;
    }
    for (int b = start_bit; b < n_bits; ++b) {
      uint64_t flipped = x ^ (1ULL << b); // Flip bit b
      generate_neighbors(
        flipped,
        n_bits,
        dist - 1,
        b + 1,
        out
      );
    }
  }

// Generate all barcodes near x
V64 neighbors(
    uint64_t x,
    int      n_bits,
    int      hamming_dist
  ) {
    V64 out;
    generate_neighbors(
      x,
      n_bits,
      hamming_dist,
      0, // start bit
      out
    );
    return out;
  }

// Create valid correlation matrix from random parameter draw
Eigen::MatrixXd correlation_from_params(
    const Vdbl& theta,
    int         n
  ) {
    Eigen::MatrixXd L = Eigen::MatrixXd::Identity(n, n);
    auto pairs = lower_tri_pairs_raw(n); // same canonical (i, j) order in which theta is laid out
    for (size_t k = 0; k < pairs.first.size(); ++k) {
      L(pairs.first[k], pairs.second[k]) = theta[k];
    }
    Eigen::MatrixXd S  = L * L.transpose();
    Eigen::VectorXd sd = S.diagonal().cwiseSqrt();
    Eigen::MatrixXd R  = S.array().colwise() / sd.array();
    R                  = R.array().rowwise() / sd.transpose().array();
    return R;
    // ... written by ChatGPT
  }

/*
 * *********************************************************************************************************************
 * Dichotomized-Gaussian (DG) correlation-matrix helpers
 *
 * corr1 and corr0 (FlipRates) are correlations of the *dichotomized* (post-threshold, 0/1) bit-read
 * outcomes -- the same quantity TR() already treats them as. Simulating from an actual dichotomized
 * Gaussian needs the underlying *Gaussian* correlation that reproduces a target dichotomized
 * correlation once thresholded; that inversion is what dg_find_sigma_RootBisection() does, via the
 * bivariate-normal-CDF identity Cov(1[X>h],1[Y>k]) = P(X>h,Y>k) - P(X>h)P(Y>k).
 *
 * bvn_cdf_uppertail() computes P(X>h, Y>k) natively (Owen's T function, boost::math::owens_t) rather
 * than calling back into R's mvtnorm::pmvnorm -- the bivariate case has a closed form, unlike the
 * general N-dimensional case mvtnorm handles, so this stays fully native and fast inside the hot
 * per-pair inversion loop. Verified against R's mvtnorm::pmvnorm (exact agreement, |diff| < 1e-10)
 * over a grid spanning both signs of h and k and rho in [-0.9, 0.9].
 */

static boost::math::normal_distribution<double> dg_std_normal(0.0, 1.0);

// Normal CDF, with inverse (native; no R callback)
double norm_cdf(
    double x,
    double mu,
    double sd,
    bool   inverse
  ) {
    if (inverse) {
      double xc  = x;
      double eps = std::numeric_limits<double>::epsilon();
      if (xc < eps)       {xc = eps;}
      if (xc > 1.0 - eps) {xc = 1.0 - eps;}
      boost::math::normal_distribution<double> dist(mu, sd);
      return boost::math::quantile(dist, xc);
    } else {
      boost::math::normal_distribution<double> dist(mu, sd);
      return boost::math::cdf(dist, x);
    }
  }

// Bivariate standard-normal upper-tail probability P(X>h, Y>k) with correlation rho.
double bvn_cdf_uppertail(
    double h,
    double k,
    double rho
  ) {
    double denom      = std::sqrt(1.0 - rho * rho);
    double a          = (k - rho * h) / (h * denom);
    double b          = (h - rho * k) / (k * denom);
    double delta      = h * k < 0.0 || (h * k == 0.0 && (h + k) < 0.0) ? 0.5 : 0.0;
    double Phi_h      = boost::math::cdf(dg_std_normal, h);
    double Phi_k      = boost::math::cdf(dg_std_normal, k);
    double phi2_lower = 0.5 * (Phi_h + Phi_k) - boost::math::owens_t(h, a) - boost::math::owens_t(k, b) - delta;
    return 1.0 - Phi_h - Phi_k + phi2_lower;
   
    /*
     * Via the Owen (1956) lower-tail identity Phi2(h,k;rho) = 0.5*(Phi(h)+Phi(k)) - T(h,a) - T(k,b)
     * - delta, then upper = 1 - Phi(h) - Phi(k) + Phi2(h,k;rho). Assumes h != 0 and k != 0 (always
     * true here: h/k are qnorm() of a flip rate, which is never exactly 0.5).
     */
  }

// Residual for dg_find_sigma_RootBisection(): desired_cov minus the achieved dichotomized covariance.
double dg_sigma_formula_scalar(
    double threshold_i,
    double threshold_j,
    double desired_cov,
    double rho
  ) {
    double Phi2_upper = bvn_cdf_uppertail(threshold_i, threshold_j, rho);
    double p_i        = 1.0 - boost::math::cdf(dg_std_normal, threshold_i); // P(read_i = 1)
    double p_j        = 1.0 - boost::math::cdf(dg_std_normal, threshold_j); // P(read_j = 1)
    return desired_cov - Phi2_upper + p_i * p_j;
  }

// Find the Gaussian correlation rho whose dichotomization reproduces a desired covariance.
double dg_find_sigma_RootBisection(
    double threshold_i,
    double threshold_j,
    double desired_cov
  ) {
    const int    max_iter = 60;
    const double tol      = 1e-10;
    double       lo       = -0.999;
    double       hi       = 0.999;
    // If uncorrelated Gaussians already hit the target, take them. Checked first because when one of the two
    // bits (almost) never flips its read is (almost) constant, every correlation then yields (almost) zero
    // covariance, and the bound checks just below would return an extreme correlation for a pair which
    // should simply be left independent.
    if (std::fabs(dg_sigma_formula_scalar(threshold_i, threshold_j, desired_cov, 0.0)) < tol) {return 0.0;}
    double       f_lo     = dg_sigma_formula_scalar(threshold_i, threshold_j, desired_cov, lo);
    double       f_hi     = dg_sigma_formula_scalar(threshold_i, threshold_j, desired_cov, hi);
    if (std::fabs(f_lo) < tol) {return lo;}
    if (std::fabs(f_hi) < tol) {return hi;}
    if (f_lo * f_hi > 0.0)     {return 0.0;} // target covariance infeasible for these marginals
    double mid   = 0.0;
    double f_mid = std::numeric_limits<double>::infinity();
    int    iter  = 0;
    while (std::fabs(f_mid) > tol && iter < max_iter) {
      mid   = 0.5 * (lo + hi);
      f_mid = dg_sigma_formula_scalar(threshold_i, threshold_j, desired_cov, mid);
      if ((f_mid > 0.0) == (f_lo > 0.0)) {lo = mid; f_lo = f_mid;} else {hi = mid;}
      iter++;
    }
    return mid;
   
    /*
     * desired_cov is the raw covariance of the two dichotomized (0/1) outcomes at thresholds
     * (threshold_i, threshold_j), i.e. desired_corr * sqrt(p_i*(1-p_i)) * sqrt(p_j*(1-p_j)). Falls
     * back to rho = 0 when desired_cov lies outside what's achievable for these marginals at all
     * (the classic Frechet-Hoeffding bound on correlation given fixed marginals) -- same convention
     * as the historical implementation this is restored from. Verified end-to-end against the exact
     * achieved-vs-target correlation (not just the residual formula) for asymmetric marginals
     * (|diff| < 1e-10 whenever the target was feasible).
     */
  }

// Per-bit threshold tau such that "read = 1" iff Z > tau (Z ~ N(0,1)), given this bit's true value.
double dg_bit_threshold(
    int    bit_value,
    double rate10_i,
    double rate01_i
  ) {
    return bit_value == 1 ? norm_cdf(rate10_i, 0.0, 1.0, true) : norm_cdf(1.0 - rate01_i, 0.0, 1.0, true);
    // Matches TR()'s own flip-rate semantics: P(read=0|true=1) = rate10 and P(read=1|true=0) = rate01.
  }

// Build the raw (not yet guaranteed valid/PSD) Gaussian correlation matrix for one barcode's bits.
Eigen::MatrixXd dg_raw_gaussian_corr(
    const Vint&      barcode_bits, // length N_bits, values 0/1
    const FlipRates& fr,
    const Vdbl&      thresholds    // length N_bits, this barcode's own dg_bit_threshold() per bit
  ) {
    int             N_bits = barcode_bits.size();
    Eigen::MatrixXd Sigma  = Eigen::MatrixXd::Identity(N_bits, N_bits);
    for (int i = 1; i < N_bits; ++i) {
      for (int j = 0; j < i; ++j) {
        int    k            = lower_tri_index(i, j);
        double desired_corr = barcode_bits[i] == 1 ? fr.corr1[k] : fr.corr0[k];
        double p_i          = 1.0 - boost::math::cdf(dg_std_normal, thresholds[i]);
        double p_j          = 1.0 - boost::math::cdf(dg_std_normal, thresholds[j]);
        double desired_cov  = desired_corr * std::sqrt(p_i * (1.0 - p_i)) * std::sqrt(p_j * (1.0 - p_j));
        double rho          = dg_find_sigma_RootBisection(thresholds[i], thresholds[j], desired_cov);
        Sigma(i, j) = rho;
        Sigma(j, i) = rho;
      }
    }
    return Sigma;
   
    /*
     * Selects corr1[ij]/corr0[ij] per pair using the same convention TR() already uses (keyed on
     * the larger-indexed bit's value in this barcode -- see TR(), "fr.corr1[ij] : fr.corr0[ij]").
     */
  }

// Table of every Gaussian correlation dg_raw_gaussian_corr() could return for a given FlipRates.
Vdbl dg_build_rho_table(
    const FlipRates& fr
  ) {
    int  N_bits    = fr.rate10.size();
    int  corr_free = N_bits * (N_bits - 1) / 2;
    Vdbl thr(2 * N_bits), p_one(2 * N_bits); // [2*i + v]: bit i's threshold and P(read = 1) when its true value is v
    for (int i = 0; i < N_bits; ++i) {
      for (int v = 0; v < 2; ++v) {
        thr[2*i + v]   = dg_bit_threshold(v, fr.rate10[i], fr.rate01[i]);
        p_one[2*i + v] = 1.0 - boost::math::cdf(dg_std_normal, thr[2*i + v]);
      }
    }
    Vdbl rho_table(4 * corr_free);
    for (int i = 1; i < N_bits; ++i) {
      for (int j = 0; j < i; ++j) {
        int k = lower_tri_index(i, j);
        for (int vi = 0; vi < 2; ++vi) {
          for (int vj = 0; vj < 2; ++vj) {
            double desired_corr = vi == 1 ? fr.corr1[k] : fr.corr0[k];
            double p_i          = p_one[2*i + vi];
            double p_j          = p_one[2*j + vj];
            double desired_cov  = desired_corr * std::sqrt(p_i * (1.0 - p_i)) * std::sqrt(p_j * (1.0 - p_j));
            rho_table[4*k + 2*vi + vj] = dg_find_sigma_RootBisection(thr[2*i + vi], thr[2*j + vj], desired_cov);
          }
        }
      }
    }
    return rho_table;
   
    /*
     * The Gaussian correlation dg_raw_gaussian_corr() assigns to a bit pair (i, j), j < i, depends
     * on the barcode only through the true values of those two bits, so for a given FlipRates there
     * are just four possibilities per pair. This computes all of them once -- entry
     * [4*lower_tri_index(i, j) + 2*v_i + v_j] -- by exactly the same arithmetic, in exactly the same
     * order, as dg_raw_gaussian_corr() itself, so a matrix assembled from this table by
     * dg_raw_gaussian_corr_from_table() is bit-for-bit the matrix dg_raw_gaussian_corr() would
     * return. Lets make_SpotSim_DG() run the root-bisection 4*corr_free times per simulation rather
     * than corr_free times per active barcode (several hundred-fold fewer on a full-size codebook,
     * where that inversion otherwise dominates each MCMCSA step's run time).
     */
  }

// Same matrix as dg_raw_gaussian_corr(), assembled by lookup from dg_build_rho_table()'s output.
Eigen::MatrixXd dg_raw_gaussian_corr_from_table(
    const Vint& barcode_bits, // length N_bits, values 0/1
    const Vdbl& rho_table
  ) {
    int             N_bits = barcode_bits.size();
    Eigen::MatrixXd Sigma  = Eigen::MatrixXd::Identity(N_bits, N_bits);
    for (int i = 1; i < N_bits; ++i) {
      for (int j = 0; j < i; ++j) {
        double rho  = rho_table[4*lower_tri_index(i, j) + 2*barcode_bits[i] + barcode_bits[j]];
        Sigma(i, j) = rho;
        Sigma(j, i) = rho;
      }
    }
    return Sigma;
  }

// Native port of R's Matrix::nearPD() -- Higham (2002)'s alternating-projections algorithm.
Eigen::MatrixXd dg_nearPD_native(
    const Eigen::MatrixXd& x,
    bool                   corr      = true,
    bool                   keepDiag  = true,
    bool                   do2eigen  = true,
    bool                   doDykstra = true,
    int                    maxit     = 100,
    double                 eig_tol   = 1e-6,
    double                 conv_tol  = 1e-7,
    double                 posd_tol  = 1e-8
  ) {
    int  n        = x.rows();
    auto inf_norm = [](const Eigen::MatrixXd& M) {
      return M.cwiseAbs().rowwise().sum().maxCoeff(); // R's norm(., "I"): max absolute row sum
    };
   
    Eigen::VectorXd diagX0    = x.diagonal();         // only read back when keepDiag && !corr
    Eigen::MatrixXd D_S       = Eigen::MatrixXd::Zero(n, n);
    Eigen::MatrixXd X         = x;
    int             iter      = 0;
    bool            converged = false;
    while (iter < maxit && !converged) {
      Eigen::MatrixXd Y         = X;
      Eigen::MatrixXd Rk        = doDykstra ? (Y - D_S) : Y;
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Rk);
      Eigen::VectorXd d         = es.eigenvalues();   // ascending
      Eigen::MatrixXd Q         = es.eigenvectors();
      double          threshold = eig_tol * d(n - 1); // d(n-1) here == R's d[1] (largest)
      Eigen::MatrixXd Xnew      = Eigen::MatrixXd::Zero(n, n);
      bool            any_kept  = false;
      for (int k = 0; k < n; ++k) {
        if (d(k) > threshold) {
          any_kept = true;
          Xnew    += d(k) * (Q.col(k) * Q.col(k).transpose());
        }
      }
      if (!any_kept) {Rcpp::stop("dg_nearPD_native: matrix seems negative semi-definite.");}
      X = Xnew;
      if (doDykstra)     {D_S = X - Rk;}
      if (corr)          {X.diagonal().setOnes();}
      else if (keepDiag) {X.diagonal() = diagX0;}
      double conv = inf_norm(Y - X) / inf_norm(Y);
      ++iter;
      converged = (conv <= conv_tol);
    }
    if (do2eigen) {
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es2(X);
      Eigen::VectorXd d = es2.eigenvalues();       // ascending
      Eigen::MatrixXd Q = es2.eigenvectors();
      double Eps = posd_tol * std::fabs(d(n - 1)); // d(n-1) here == R's d[1] (largest)
      if (d(0) < Eps) {                            // d(0) here == R's d[n] (smallest)
        Eigen::VectorXd dclipped = d;
        for (int k = 0; k < n; ++k) {if (dclipped(k) < Eps) {dclipped(k) = Eps;}}
        Eigen::VectorXd o_diag = X.diagonal();
        X = Q * dclipped.asDiagonal() * Q.transpose();
        Eigen::VectorXd Dscale(n);
        for (int i = 0; i < n; ++i) {Dscale(i) = std::sqrt(std::max(Eps, o_diag(i)) / X(i, i));}
        for (int i = 0; i < n; ++i) {
          for (int j = 0; j < n; ++j) {X(i, j) *= Dscale(i) * Dscale(j);}
        }
      }
      if (corr)          {X.diagonal().setOnes();}
      else if (keepDiag) {X.diagonal() = diagX0;}
    }
    return X;
   
    /*
     * Matches Matrix::nearPD()'s own defaults/logic exactly (eigen() there returns eigenvalues
     * descending; Eigen::SelfAdjointEigenSolver returns them ascending, so every reference to R's
     * d[1]/d[n] above is reindexed to this function's d(n-1)/d(0) accordingly).
     *
     * Replaces an R callback that used to sit in make_SpotSim_DG()'s hot loop -- called once per
     * distinct active barcode on every single MCMCSA proposal, accepted or not, so each
     * R-interpreter round trip was paid many times per step once the annealing's acceptance rate
     * collapsed (see draw_random_fr() et al. for the RNG side of that same loop). Being native also
     * removes the fork-unsafety the R callback used to impose on dg_precompute_barcode_noise() (see
     * make_SpotSim_DG()'s own comment on why that precompute pass used to have to run serially, in
     * the parent process, before forking).
     *
     * Verified against R's Matrix::nearPD(corr=TRUE, keepDiag=TRUE, do2eigen=TRUE) (its call
     * signature here) over random indefinite/invalid correlation-like matrices, including
     * dg_raw_gaussian_corr()'s actual output shape (up to 28x28): agrees to the same magnitude as
     * float round-off, with the same number of iterations and the same achieved correlations.
     */
  }

// Project a (possibly invalid) correlation matrix to the nearest valid one (see dg_nearPD_native()).
// ... corr/keepDiag/do2eigen = TRUE, as this package has always used
Eigen::MatrixXd dg_nearest_corr_matrix(const Eigen::MatrixXd& raw) {return dg_nearPD_native(raw, true, true, true);}

// Pearson correlation between the flips of two bits which a correlation of the conditional probability model implies.
double cp_flip_corr(
    double  rate_i,          // flip rate of the later bit (i > j), whose flip probability the correlation adjusts
    double  rate_j,          // flip rate of the earlier bit
    double  c,               // correlation of the conditional probability model for the pair
    double* d_c    = nullptr, // if non-null, the derivatives of the result by c and by each rate
    double* d_ri   = nullptr,
    double* d_rj   = nullptr
  ) {
    const double cap    = 1.0 - std::numeric_limits<double>::epsilon(); // as in TR()
    double       q      = rate_i / (1.0 - c); // probability that bit i flips once bit j has
    bool         capped = !(q < cap);
    if (capped) {q = cap;}
    double u   = q - rate_i;
    double p   = rate_i + rate_j * u;          // probability that bit i flips, whether or not bit j does
    double v_i = p * (1.0 - p);
    double v_j = rate_j * (1.0 - rate_j);
    double s   = std::sqrt(v_j / v_i);
    double phi = u * s;                        // covariance v_j * u, over sqrt(v_i * v_j)
    if (d_c != nullptr && d_ri != nullptr && d_rj != nullptr) {
      double dq_c  = capped ? 0.0 : q / (1.0 - c);
      double dq_ri = capped ? 0.0 : 1.0 / (1.0 - c);
      double dv    = 0.5 * phi * (1.0 - 2.0 * p) / v_i;
      *d_c         = s * dq_c - dv * rate_j * dq_c;
      *d_ri        = s * (dq_ri - 1.0) - dv * (1.0 + rate_j * (dq_ri - 1.0));
      *d_rj        = 0.5 * phi * (1.0 - 2.0 * rate_j) / v_j - dv * u;
    }
    return phi;
   
    /*
     * In the conditional probability model (see TR()) a correlation c is not a Pearson correlation: once bit j
     * has flipped, bit i flips with probability rate_i / (1 - c) instead of rate_i. For the pair taken by itself,
     * this gives the Pearson correlation between the two flips returned here, roughly sqrt(rate_i * rate_j) *
     * c / (1 - c), and so far smaller than c at realistic flip rates. (The derivation is in the paper's appendix on
     * correlations in the two methods.) Between the READS of the two bits, which is what a correlation of the DG
     * method is, the correlation is the same if the bits have the same true value and of opposite sign if not.
     */
  }

// One pair of bits as the DG construction sees it: probability that each reads one, the threshold this gives, and the
// correlation between their reads which is asked for
struct DGPair {
    double p_i, p_j;     // P(read = 1)
    double tau_i, tau_j; // thresholds
    double sds;          // product of the standard deviations of the two reads
    double asked;        // correlation asked for
    double rho;          // Gaussian correlation which delivers it, or the nearest end of the range searched if none does
    bool   solvable;     // whether one does
  };

// Correlation between the reads of a pair delivered by a given Gaussian correlation, with its derivatives by that
// correlation and (at a fixed Gaussian correlation) by the probabilities that each bit reads one
double dg_delivered_corr(
    const DGPair& pr,
    double        rho,
    double*       d_rho = nullptr,
    double*       d_pi  = nullptr,
    double*       d_pj  = nullptr
  ) {
    double g = (bvn_cdf_uppertail(pr.tau_i, pr.tau_j, rho) - pr.p_i * pr.p_j) / pr.sds;
    double r = std::sqrt(1.0 - rho * rho);
    if (d_rho != nullptr) {
      // The derivative of a bivariate normal orthant probability by the correlation is the bivariate density
      double q = (pr.tau_i * pr.tau_i - 2.0 * rho * pr.tau_i * pr.tau_j + pr.tau_j * pr.tau_j) / (r * r);
      *d_rho   = std::exp(-0.5 * q) / (2.0 * M_PI * r) / pr.sds;
    }
    if (d_pi != nullptr && d_pj != nullptr) {
      // ... and by P(read_i = 1), the probability that bit j reads one given that bit i sits at its threshold
      double cj = boost::math::cdf(dg_std_normal, (rho * pr.tau_i - pr.tau_j) / r);
      double ci = boost::math::cdf(dg_std_normal, (rho * pr.tau_j - pr.tau_i) / r);
      *d_pi     = (cj - pr.p_j) / pr.sds - g * 0.5 * (1.0 - 2.0 * pr.p_i) / (pr.p_i * (1.0 - pr.p_i));
      *d_pj     = (ci - pr.p_i) / pr.sds - g * 0.5 * (1.0 - 2.0 * pr.p_j) / (pr.p_j * (1.0 - pr.p_j));
    }
    return g;
  }

// Find the Gaussian correlation which delivers the correlation between reads asked of a pair
void dg_solve_pair(
    DGPair& pr
  ) {
    const double end = 0.999; // as dg_find_sigma_RootBisection()
    // An uncorrelated pair first: when one of the two bits (almost) never flips, what is asked and all that can be
    // delivered are (almost) zero, and which side of which is larger is a matter of roundoff
    if (std::fabs(dg_delivered_corr(pr, 0.0) - pr.asked) < 1e-7) {pr.rho = 0.0;  pr.solvable = true;  return;}
    if (pr.asked >= dg_delivered_corr(pr,  end))                 {pr.rho =  end; pr.solvable = false; return;}
    if (pr.asked <= dg_delivered_corr(pr, -end))                 {pr.rho = -end; pr.solvable = false; return;}
    // Bisection on the correlation itself, not on the covariance as in dg_find_sigma_RootBisection(), whose fixed
    // tolerance is a coarse one for a pair with a small flip rate
    double lo = -end, hi = end;
    for (int iter = 0; iter < 60; ++iter) {
      pr.rho     = 0.5 * (lo + hi);
      double off = dg_delivered_corr(pr, pr.rho) - pr.asked;
      if (std::fabs(off) < 1e-11) {break;}
      if (off < 0.0) {lo = pr.rho;} else {hi = pr.rho;}
    }
    pr.solvable = true;
  }

// Data and callback for dg_closest_delivered(): sum of squared gaps as a function of N_bits rows of N_bits numbers,
// whose normalized inner products are the Gaussian correlations
struct DGClosestData {
    int                               N_bits;
    const std::vector<const DGPair*>* pairs; // by lower_tri_index()
  };
static const double dg_max_abs_rho = 1.0 - 1e-6; // keeps every Gaussian correlation off +/-1, where the bivariate normal degenerates
double dg_closest_objective(unsigned n, const double* x, double* grad, void* data_) {
    const DGClosestData* data = static_cast<const DGClosestData*>(data_);
    int N = data->N_bits;
    typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> RowMat;
    Eigen::Map<const RowMat> V(x, N, N);
    Eigen::VectorXd norms = V.rowwise().norm();
    for (int i = 0; i < N; ++i) {if (!(norms(i) > 0.0)) {return HUGE_VAL;}}
    RowMat          U     = norms.cwiseInverse().asDiagonal() * V;
    Eigen::MatrixXd R     = U * U.transpose();
    Eigen::MatrixXd W     = Eigen::MatrixXd::Zero(N, N); // derivative of the sum by each inner product
    double total = 0.0;
    for (int i = 1; i < N; ++i) {
      for (int j = 0; j < i; ++j) {
        const DGPair& pr = *(*(data->pairs))[lower_tri_index(i, j)];
        double d_rho;
        double gap = dg_delivered_corr(pr, dg_max_abs_rho * R(i, j), &d_rho) - pr.asked;
        total += gap * gap;
        W(i, j) = W(j, i) = 2.0 * gap * d_rho * dg_max_abs_rho;
      }
    }
    if (grad != nullptr) {
      Eigen::Map<RowMat> G(grad, N, N);
      RowMat          WU = W * U;
      Eigen::VectorXd c  = (WU.array() * U.array()).rowwise().sum();
      G = norms.cwiseInverse().asDiagonal() * (WU - RowMat(c.asDiagonal() * U)); // each row's own length does not matter
    }
    return total;
  }

// Of all valid Gaussian correlation matrices, the one which delivers the correlations between reads closest to those
// asked for, by least squares; returns its entries by lower_tri_index()
// ... A local search, from the nearest valid matrix to the pairwise solutions, with a pair whose correlation is out of
//     reach put at the end of its range and, in a second search, left uncorrelated, as in a simulation. The better
//     result is kept, so that the gap is never larger than the one a simulation leaves.
Vdbl dg_closest_delivered(
    int                               N_bits,
    const std::vector<const DGPair*>& pairs
  ) {
    typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> RowMat;
    DGClosestData data{N_bits, &pairs};
    bool all_solvable = std::all_of(pairs.begin(), pairs.end(), [](const DGPair* pr) {return pr->solvable;});
    double best = HUGE_VAL;
    Vdbl   rho(pairs.size());
    for (int start = 0; start < (all_solvable ? 1 : 2); ++start) {
      Eigen::MatrixXd raw = Eigen::MatrixXd::Identity(N_bits, N_bits);
      for (int i = 1; i < N_bits; ++i) {
        for (int j = 0; j < i; ++j) {
          const DGPair* pr = pairs[lower_tri_index(i, j)];
          raw(i, j) = raw(j, i) = (pr->solvable || start == 0) ? pr->rho : 0.0;
        }
      }
      Eigen::MatrixXd valid = (1.0 - 1e-6) * dg_nearest_corr_matrix(raw) + 1e-6 * Eigen::MatrixXd::Identity(N_bits, N_bits);
      Eigen::MatrixXd L     = valid.llt().matrixL();
      Vdbl x(static_cast<size_t>(N_bits) * N_bits);
      for (int i = 0; i < N_bits; ++i) {for (int j = 0; j < N_bits; ++j) {x[i * N_bits + j] = L(i, j);}}
      // Minimize
      nlopt_opt opt = nlopt_create(NLOPT_LD_LBFGS, static_cast<unsigned>(x.size()));
      if (!opt) {throw std::runtime_error("nlopt_create() failed");}
      nlopt_set_min_objective(opt, dg_closest_objective, &data);
      nlopt_set_ftol_rel(opt, 1e-13);
      nlopt_set_xtol_rel(opt, 1e-10);
      nlopt_set_vector_storage(opt, 50); // a longer memory than the default, without which the search stalls short of the minimum where the gap is small
      nlopt_set_maxeval(opt, 5000);
      double value = 0.0;
      nlopt_optimize(opt, x.data(), &value); // a stop on roundoff still leaves the best point found in x
      nlopt_destroy(opt);
      value = dg_closest_objective(static_cast<unsigned>(x.size()), x.data(), nullptr, &data);
      if (!(value < best)) {continue;}
      best = value;
      // Read off the Gaussian correlations
      RowMat          U = Eigen::Map<RowMat>(x.data(), N_bits, N_bits).rowwise().normalized();
      Eigen::MatrixXd R = U * U.transpose();
      for (int i = 1; i < N_bits; ++i) {
        for (int j = 0; j < i; ++j) {rho[lower_tri_index(i, j)] = dg_max_abs_rho * R(i, j);}
      }
    }
    return rho;
  }

// How far the correlations between reads which corr1/corr0 ask for are from the closest ones that correlated Gaussians can deliver
double dg_feasibility_penalty(
    const FlipRates& fr,
    const Codebook&  cb,
    bool             cp_corr,              // true if corr1/corr0 are those of the conditional probability model
    int              max_barcodes = 40,
    bool             do_grad      = false,
    Vdbl*            grad         = nullptr
  ) {
    int N_bits     = fr.rate10.size();
    int corr_free  = N_bits * (N_bits - 1) / 2;
    if (corr_free == 0) {return 0.0;}
   
    int N_barcodes = cb.barcodes.size();
    int step       = std::max(1, N_barcodes / max_barcodes);
    
    // A barcode enters a pair only through the true values of the pair's two bits, so there are four cases per pair,
    // [4*k + 2*v_i + v_j], worked out as they are first needed
    std::vector<DGPair> cases(4 * static_cast<size_t>(corr_free));
    Vboo                have(cases.size(), false);
    auto get_case = [&](int i, int j, int v_i, int v_j) -> const DGPair* {
      int    k   = lower_tri_index(i, j);
      size_t idx = 4 * static_cast<size_t>(k) + 2 * v_i + v_j;
      if (!have[idx]) {
        DGPair& pr    = cases[idx];
        double rate_i = v_i == 1 ? fr.rate10[i] : fr.rate01[i];
        double rate_j = v_j == 1 ? fr.rate10[j] : fr.rate01[j];
        double corr   = v_i == 1 ? fr.corr1[k]  : fr.corr0[k];
        pr.tau_i      = dg_bit_threshold(v_i, fr.rate10[i], fr.rate01[i]);
        pr.tau_j      = dg_bit_threshold(v_j, fr.rate10[j], fr.rate01[j]);
        if (pr.tau_i == 0.0) {pr.tau_i = 1e-15;} // a flip rate of exactly one half: bvn_cdf_uppertail() needs a nonzero threshold
        if (pr.tau_j == 0.0) {pr.tau_j = 1e-15;}
        pr.p_i        = v_i == 1 ? 1.0 - rate_i : rate_i;
        pr.p_j        = v_j == 1 ? 1.0 - rate_j : rate_j;
        pr.sds        = std::sqrt(rate_i * (1.0 - rate_i)) * std::sqrt(rate_j * (1.0 - rate_j));
        // corr1/corr0 are taken as they stand for the DG method, and converted for the conditional probability method
        pr.asked      = corr;
        if (cp_corr) {
          double phi = cp_flip_corr(rate_i, rate_j, corr);
          pr.asked   = v_i == v_j ? phi : -phi;
        }
        dg_solve_pair(pr);
        have[idx] = true;
      }
      return &cases[idx];
    };
    
    double total_sq = 0.0;
    int    n_terms  = 0;
    std::vector<const DGPair*> pairs(corr_free);
    for (int b = 0; b < N_barcodes; b += step) {
      n_terms += corr_free;
      auto bit = [&](int i) {return static_cast<int>((cb.barcodes[b] >> i) & 1ULL);};
      bool            deliverable = true;
      Eigen::MatrixXd raw         = Eigen::MatrixXd::Identity(N_bits, N_bits);
      for (int i = 1; i < N_bits; ++i) {
        for (int j = 0; j < i; ++j) {
          const DGPair* pr = get_case(i, j, bit(i), bit(j));
          pairs[lower_tri_index(i, j)] = pr;
          raw(i, j) = raw(j, i) = pr->rho;
          deliverable = deliverable && pr->solvable;
        }
      }
      // If every pair has a solution and together they make a valid matrix, what is asked for is delivered exactly
      if (deliverable && raw.llt().info() == Eigen::Success) {continue;}
      Vdbl rho = dg_closest_delivered(N_bits, pairs);
      for (int i = 1; i < N_bits; ++i) {
        for (int j = 0; j < i; ++j) {
          int           k  = lower_tri_index(i, j);
          const DGPair& pr = *pairs[k];
          double d_pi, d_pj;
          double gap = dg_delivered_corr(pr, rho[k], nullptr, &d_pi, &d_pj) - pr.asked;
          total_sq  += gap * gap;
          if (do_grad) {
            int  v_i  = bit(i), v_j = bit(j);
            int  at_i = v_i == 1 ? i : N_bits + i;
            int  at_j = v_j == 1 ? j : N_bits + j;
            int  at_c = v_i == 1 ? 2*N_bits + k : 2*N_bits + corr_free + k;
            // Through the probabilities that the bits read one: P(read = 1) falls with the 1->0 rate and rises with the 0->1 rate
            (*grad)[at_i] += 2.0 * gap * d_pi * (v_i == 1 ? -1.0 : 1.0);
            (*grad)[at_j] += 2.0 * gap * d_pj * (v_j == 1 ? -1.0 : 1.0);
            // Through the correlation asked for
            if (cp_corr) {
              double rate_i = v_i == 1 ? fr.rate10[i] : fr.rate01[i];
              double rate_j = v_j == 1 ? fr.rate10[j] : fr.rate01[j];
              double d_c, d_ri, d_rj;
              cp_flip_corr(rate_i, rate_j, v_i == 1 ? fr.corr1[k] : fr.corr0[k], &d_c, &d_ri, &d_rj);
              double front   = -2.0 * gap * (v_i == v_j ? 1.0 : -1.0);
              (*grad)[at_c] += front * d_c;
              (*grad)[at_i] += front * d_ri;
              (*grad)[at_j] += front * d_rj;
            } else {
              (*grad)[at_c] += -2.0 * gap;
            }
          }
        }
      }
    }
    if (n_terms == 0) {return 0.0;}
    if (do_grad) {
      for (int k = 0; k < 2*N_bits + 2*corr_free; ++k) {(*grad)[k] /= static_cast<double>(n_terms);}
    }
    return total_sq / static_cast<double>(n_terms);
   
    /*
     * Measured as a correlation between reads, which is what a correlation of the DG method is. The corr1/corr0 of the
     * conditional probability model are of another kind, and so with cp_corr they are first converted, pair by pair
     * and barcode by barcode (cp_flip_corr(), with the sign reversed where the two bits have different true values).
     * As in the DG method itself, each bit's threshold is set from its flip rate.
     *
     * For a deterministic subsample of up to about max_barcodes distinct barcodes, the penalty is the mean, over
     * barcodes and pairs of bits, of the squared difference between the correlation asked for and the one delivered by
     * the valid Gaussian correlation matrix which, over all pairs of that barcode together, comes closest
     * (dg_closest_delivered()). It is zero exactly where the construction can deliver what is asked, and grows
     * smoothly from there. Shared by mQC_msle() and mQC_DG()'s MCMCSA objective.
     *
     * Until version 1.4.3 the difference was taken from what a simulation delivers: a pair with no solution left
     * uncorrelated, and the matrix projected to the nearest valid one by the Frobenius norm (dg_nearest_corr_matrix()).
     * That made the penalty jump where a pair's solution ceases to exist, and its gradient could not be computed: it was
     * taken as if there were no projection, and so was zero for any gap the projection alone caused.
     *
     * Gradient (when do_grad): exact. As the delivered correlations are a minimum over the Gaussian correlations, a
     * small change in the parameters changes the penalty, to first order, only through the correlations asked for and
     * the thresholds, with the Gaussian correlations held where they are (the envelope theorem), so that the minimization
     * need not be differentiated.
     */
  }

/*
 * *********************************************************************************************************************
 * Functions for spot decoding
 */

// Extract unique Hamming distances between barcodes
Vint unique_Hamming(
    const V64& barcodes
  ) {
    int N_barcodes = barcodes.size();
    Vint hamming_distances;
    for (int i = 0; i < N_barcodes; ++i) {
      for (int j = i + 1; j < N_barcodes; ++j) {
        int dist = __builtin_popcountll(barcodes[i] ^ barcodes[j]);
        hamming_distances.push_back(dist);
      }
    }
    std::sort(hamming_distances.begin(), hamming_distances.end());
    auto last = std::unique(hamming_distances.begin(), hamming_distances.end());
    hamming_distances.erase(last, hamming_distances.end());
    return hamming_distances;
  }

// Convert codebook matrix into CodeBook object
Codebook pack_codebook(
    const IntegerMatrix& codebook,
    bool verbose = true
  ) {
    // Extract basic info
    int             N_bits     = codebook.ncol();
    int             N_barcodes = codebook.nrow();
    CharacterVector species    = rownames(codebook);
    // Initialize new Codebook
    Codebook cb;
    cb.N_bits = N_bits;
    // Make index for blanks and genes
    cb.blanks = grep_idx(species, "Blank");
    cb.genes  = grep_idx(species, "Blank", true);
    // Extract barcodes as packed bits
    cb.barcodes.reserve(N_barcodes);
    cb.species.reserve(N_barcodes);
    for (int i = 0; i < N_barcodes; ++i) {
      Vint bits(N_bits);
      for (int j = 0; j < N_bits; ++j) {bits[j] = codebook(i, j);}
      cb.barcodes.push_back(pack(bits));
      cb.species.push_back(as<std::string>(species[i]));
    }
    // Find all unique Hamming distances between barcodes 
    Vint hamming_distances = unique_Hamming(cb.barcodes);
    // Print codebook stats
    if (verbose) {
      ff_out() << "Codebook stats:\n";
      ff_out() << "  N_bits: " << N_bits << "\n";
      ff_out() << "  N_barcodes: " << N_barcodes << "\n";
      ff_out() << "  N_blanks: " << cb.blanks.size() << "\n";
      ff_out() << "  Unique Hamming distances between barcodes: ";
      for (int d : hamming_distances) {ff_out() << d << " ";}
      ff_out() << std::endl;
    }
    // Return packed codebook
    return cb;
  }

// Quick extract unique Hamming distances from codebook
// [[Rcpp::export]]
IntegerVector unique_Hamming_cb(
    const IntegerMatrix& codebook
  ) {
    Codebook cb                = pack_codebook(codebook, false);
    Vint     hamming_distances = unique_Hamming(cb.barcodes);
    return wrap(hamming_distances);
  }

// Build table used to correct read spot barcodes
// ... A read is corrected to the nearest barcode within maxHam of it, provided exactly one barcode is nearest. 
//     A read within maxHam of no barcode, or with two or more barcodes tied for nearest, is not in the table 
//     (i.e., is undecodable).
LUT build_correction_table(
    const Codebook& cb,
    int maxHam
  ) {
    // For each read within maxHam of some barcode: the distance to, and index of, the nearest barcode 
    // found so far, and whether another barcode has been found at that same distance
    struct Nearest {int dist; int idx; bool tied;};
    std::unordered_map<uint64_t, Nearest> nearest;
    for (size_t i = 0; i < cb.barcodes.size(); ++i) {
      for (int d = 0; d <= maxHam; ++d) {
        V64 n = neighbors(cb.barcodes[i], cb.N_bits, d); // all reads exactly d flips from barcode i
        for (size_t j = 0; j < n.size(); ++j) {
          auto it = nearest.find(n[j]);
          if (it == nearest.end()) {
            nearest[n[j]] = {d, (int)i, false};
          } else if (it->second.idx != (int)i) {
            if (d < it->second.dist) {
              it->second = {d, (int)i, false}; // strictly nearer barcode found
            } else if (d == it->second.dist) {
              it->second.tied = true;          // another barcode just as near
            }
          }
        }
      }
    }
    // Fill the table barcode by barcode, each barcode's reads from nearest to farthest, so that the order in  
    // which entries are added (and hence the order in which the table is later walked) doesn't depend on the 
    // bookkeeping above
    LUT correction_table;
    for (size_t i = 0; i < cb.barcodes.size(); ++i) {
      for (int d = 0; d <= maxHam; ++d) {
        V64 n = neighbors(cb.barcodes[i], cb.N_bits, d);
        for (size_t j = 0; j < n.size(); ++j) {
          const Nearest& nr = nearest[n[j]];
          if (nr.idx == (int)i && !nr.tied) {correction_table[n[j]] = (int)i;}
        }
      }
    }
    return correction_table;
  }

/*
 * *********************************************************************************************************************
 * Functions to analytically compute expected counts
 */

// Draw one set of bit-flip correlations
static Vdbl draw_structured_corr(
    int                     N_bits,
    const Vint&             bit_round,
    const Vint&             bit_channel,
    double                  round_corr_sd,
    double                  channel_rho,
    double                  w_round,
    double                  w_channel,
    boost::random::mt19937& rng
  ) {
    int  corr_free = N_bits * (N_bits - 1) / 2;
    Vdbl corr(corr_free, 0.0);
   
    // Group bit indices (0-based) by round and by channel
    std::map<int, Vint> rounds, channels;
    for (int i = 0; i < N_bits; ++i) {
      rounds[bit_round[i]].push_back(i);
      channels[bit_channel[i]].push_back(i);
    }
   
    // Round tier
    boost::random::normal_distribution<double> theta_draw(0.0, round_corr_sd);
    for (auto& kv : rounds) {
      const Vint& members = kv.second;
      int         m       = (int)members.size();
      if (m < 2 || w_round <= 0.0) continue;
      Vdbl theta(m * (m - 1) / 2);
      for (double& t : theta) t = theta_draw(rng);
      auto local_mat = correlation_from_params(theta, m);
      for (int a = 1; a < m; ++a) {
        for (int b = 0; b < a; ++b) {
          int hi  = std::max(members[a], members[b]);
          int lo  = std::min(members[a], members[b]);
          int idx = lower_tri_index(hi, lo);
          corr[idx] = w_round * local_mat(a, b);
        }
      }
    }
   
    // Channel tier: one shared, homogeneous value per channel, skipping any pair that already got
    // a round-tier value above (for this package's intended use that never happens -- a round's
    // bits always differ in channel -- but the check keeps this safe to reuse on a codebook where
    // it might).
    for (auto& kv : channels) {
      const Vint& members = kv.second;
      int         m       = (int)members.size();
      if (m < 2 || w_channel <= 0.0) continue;
      for (int a = 1; a < m; ++a) {
        for (int b = 0; b < a; ++b) {
          if (bit_round[members[a]] == bit_round[members[b]]) continue;
          int hi  = std::max(members[a], members[b]);
          int lo  = std::min(members[a], members[b]);
          int idx = lower_tri_index(hi, lo);
          corr[idx] = w_channel * channel_rho;
        }
      }
    }
   
    return corr;
    
    /*
     * Draw one set of bit-flip correlations (corr1 or corr0, depending on caller) via the two-level 
     * latent-factor model on FlipRatePriors::latent_bit_round/latent_bit_channel. This is provably a 
     * valid correlation structure -- not approximately, not pending a PSD check -- because it is
     * literally the covariance of
     *    X_i = sqrt(w_round)*(round-local term) + sqrt(w_channel)*(channel-shared term)
     *        + sqrt(1 - w_round - w_channel)*(idiosyncratic term),
     * three independent, zero-mean, unit-variance pieces, so Var(X_i) = 1 always, and for i != j:
     *    - sharing a round:  Cov(X_i,X_j) = w_round * (that round's own local correlation for the pair)
     *    - sharing a channel (not a round): Cov(X_i,X_j) = w_channel * channel_rho
     *    - neither: Cov(X_i,X_j) = 0 exactly (no cross-tier leakage at all)
     * The round-local term reuses correlation_from_params() (the package's existing Cholesky trick)
     * but restricted to just that round's own bits, so it's fully flexible (can be positive or
     * negative, heterogeneous per pair) without touching anything outside that round. The channel term
     * is a single shared (homogeneous) equicorrelation value per channel, which is why channel_rho
     * must satisfy the standard equicorrelation PSD bound, channel_rho >= -1/(m-1), for the smallest
     * channel group of size m (not checked here; pick a non-negative value and this never binds).
     * 
     * Initial draft of this function written by Claude Sonnet 5. 
     */
  }

// Center and spread of a Gaussian on the square root of a flip rate, such that the rate drawn (its square)
// has the stated mean and standard deviation. With x ~ N(a, s^2): E[x^2] = a^2 + s^2 and
// Var[x^2] = 4 a^2 s^2 + 2 s^4, so s^2 = mean - sqrt(mean^2 - sd^2/2) and a^2 = mean - s^2. This puts the
// draw on the same scale as the prior penalty (fr_prior_penalty), which is Gaussian on the rate itself.
// A square-root Gaussian cannot give sd > sqrt(2) * mean; a larger sd is drawn as that limit (a = 0).
static std::pair<double, double> sqrt_gaussian_for_rate(
    double mean,
    double sd
  ) {
    if (!(mean > 0.0)) Rcpp::stop("Expected flip rates in fliprate_priors must be positive.");
    if (sd < 0.0)      Rcpp::stop("Flip-rate standard deviations in fliprate_priors must be non-negative.");
    double disc = mean * mean - 0.5 * sd * sd;
    double s2   = mean - std::sqrt(std::max(disc, 0.0));
    return {std::sqrt(mean - s2), std::sqrt(s2)};
  }

// Select random flip rates and bit-flip correlations
Vdbl draw_random_fr(
    const ST_data&        STdata,
    const FlipRatePriors& fr_prior,
    unsigned int          seed = 12345 // Fixed default preserves prior deterministic behavior at existing call sites
  ) {
    // Initialize normal distributions
    boost::random::mt19937                     rng(seed);
    // Flip rates are drawn as squares of Gaussians, parameterized so that the rates themselves have mean
    // expected10 (expected01) and standard deviation sd10 (sd01), i.e., the same scale as the prior penalty.
    auto sq10 = sqrt_gaussian_for_rate(fr_prior.expected10, fr_prior.sd10);
    auto sq01 = sqrt_gaussian_for_rate(fr_prior.expected01, fr_prior.sd01);
    boost::random::normal_distribution<double> norm10(sq10.first, sq10.second);
    boost::random::normal_distribution<double> norm01(sq01.first, sq01.second);
    boost::random::normal_distribution<double> normCorr(fr_prior.expectedcorr, fr_prior.sdcorr);
    
    // Randomly select flip rates
    int    N_bits     = STdata.cb.N_bits;
    int    corr_free  = N_bits * (N_bits - 1) / 2;
    size_t n          = 2*N_bits + 2*corr_free;
    double near_one   = 1.0 - std::numeric_limits<double>::epsilon();
    double FRsqrt;
    Vdbl FR(n, 0.0);
    for (int i = 0; i < N_bits; ++i) {
      FRsqrt         = norm10(rng);
      FR[i]          = std::min(FRsqrt*FRsqrt, near_one);
      FRsqrt         = norm01(rng);
      FR[N_bits + i] = std::min(FRsqrt*FRsqrt, near_one);
    }
    // ... and random bit-flip correlations, by one of two routes:
    Vdbl corr1_final(corr_free), corr0_final(corr_free);
    if (fr_prior.use_latent_structure) {
      // Structured-truth generative mode (see FlipRatePriors::latent_bit_round and
      // draw_structured_corr() above). Draws corr1/corr0 directly in final, already-valid form --
      // no global Cholesky-normalize step, so no cross-tier leakage.
      if ((int)fr_prior.latent_bit_round.size()   != N_bits ||
          (int)fr_prior.latent_bit_channel.size() != N_bits) {
        Rcpp::stop("fr_prior.latent_bit_round/latent_bit_channel must each have length N_bits.");
      }
      if (fr_prior.w_round + fr_prior.w_channel > 1.0) {
        Rcpp::stop("fr_prior.w_round + fr_prior.w_channel must be <= 1.");
      }
      corr1_final = draw_structured_corr(
        N_bits, fr_prior.latent_bit_round, fr_prior.latent_bit_channel,
        fr_prior.round_corr_sd, fr_prior.channel_rho, fr_prior.w_round, fr_prior.w_channel, rng
      );
      corr0_final = draw_structured_corr(
        N_bits, fr_prior.latent_bit_round, fr_prior.latent_bit_channel,
        fr_prior.round_corr_sd, fr_prior.channel_rho, fr_prior.w_round, fr_prior.w_channel, rng
      );
    } else {
      // Original route: draw each pair (i.i.d., or per-pair sd when fr_prior.sdcorr_pairs is set --
      // see R's build_corr_priors()), then run the result through the package's global Cholesky
      // trick (correlation_from_params) to guarantee a valid correlation matrix. normCorr's
      // distribution object is reused via its param_type overload so per-pair sd costs nothing
      // extra when sdcorr_pairs is empty (the common case).
      bool has_pair_sd = !fr_prior.sdcorr_pairs.empty();
      if (has_pair_sd && (int)fr_prior.sdcorr_pairs.size() != corr_free) {
        Rcpp::stop("fr_prior.sdcorr_pairs must have length N_bits*(N_bits-1)/2 (one sd per bit pair).");
      }
      Vdbl corr1(corr_free);
      Vdbl corr0(corr_free);
      bool any_fixed = false;
      for (int i = 0; i < corr_free; ++i) {
        double draw1, draw0;
        if (corr_is_fixed(fr_prior, i)) {
          // Fixed pair: nothing drawn; its entry of L is expectedcorr, and its final value is set below
          any_fixed = true;
          draw1 = draw0 = fr_prior.expectedcorr;
        } else if (has_pair_sd) {
          boost::random::normal_distribution<double>::param_type p(fr_prior.expectedcorr, fr_prior.sdcorr_pairs[i]);
          draw1 = normCorr(rng, p);
          draw0 = normCorr(rng, p);
        } else {
          draw1 = normCorr(rng);
          draw0 = normCorr(rng);
        }
        corr1[i] = std::max(std::min(draw1, near_one), -near_one);
        corr0[i] = std::max(std::min(draw0, near_one), -near_one);
      }
      auto corr1_mat = correlation_from_params(corr1, N_bits);
      auto corr0_mat = correlation_from_params(corr0, N_bits);
      auto pairs     = lower_tri_pairs_raw(N_bits);
      for (size_t m = 0; m < pairs.first.size(); ++m) {
        corr1_final[m] = corr1_mat(pairs.first[m], pairs.second[m]);
        corr0_final[m] = corr0_mat(pairs.first[m], pairs.second[m]);
      }
      // Fixed pairs take expectedcorr exactly (the Cholesky step gives them a value through the other pairs)
      if (any_fixed) {
        for (int i = 0; i < corr_free; ++i) {
          if (corr_is_fixed(fr_prior, i)) {corr1_final[i] = fr_prior.expectedcorr; corr0_final[i] = fr_prior.expectedcorr;}
        }
      }
    }
    // ... fill into FR (both routes produce corr1_final/corr0_final already in lower_tri_index()'s
    // canonical order, matching the loop order below)
    int k = N_bits * 2;
    for (int idx = 0; idx < corr_free; ++idx) {FR[k++] = corr1_final[idx];}
    for (int idx = 0; idx < corr_free; ++idx) {FR[k++] = corr0_final[idx];}
    return FR;
  }

// Parse count data and codebook into ST_data structure
ST_data load_STdata(
    NumericMatrix bc_count_data,
    IntegerMatrix codebook,
    int           max_flips,
    int           maxHam,
    bool          verbose
  ) {
    
    // Load codebook as packed integers
    Codebook cb = pack_codebook(codebook, verbose);
    
    // Check max_flips value: < 1 (e.g. an explicit 0, or a direct Rcpp-level call bypassing the R
    // wrapper's own default) means "no limit", i.e. every misread the correction table admits gets
    // a full TR() evaluation. This is almost always prohibitively slow on a real codebook -- cost
    // grows steeply with max_flips (going from 4 to 8 on a 28-bit/819-barcode codebook was already a
    // ~50x slowdown), which is why misread.qc()/sim.benchmark() in R now default max_flips to 6
    // rather than relying on this fallback (see their own @param max_flips for the reasoning).
    if (max_flips < 1) {max_flips = cb.N_bits;}
    
    // Get info from bc_count_data
    int             N_barcodes    = bc_count_data.nrow();
    int             rate_col      = -1;
    int             variance_col  = -1;
    int             count_col     = -1;
    int             erc_col       = -1; // optional: observed exact-match (uncorrected) read counts
    CharacterVector data_colnames = colnames(bc_count_data);
    for (int i = 0; i < bc_count_data.ncol(); ++i) {
      if (data_colnames[i] == "rates") {rate_col = i;}
      else if (data_colnames[i] == "variance") {variance_col = i;}
      else if (data_colnames[i] == "counts") {count_col = i;}
      else if (data_colnames[i] == "counts_uncorrected") {erc_col = i;}
    }
    if (rate_col == -1 || variance_col == -1 || count_col == -1) {
      Rcpp::stop("bc_count_data must have columns named 'rates', 'variance', and 'counts'.");
    }
   
    // Extract rate, variance, and count data into vectors
    Vdbl bc_rates(N_barcodes);
    Vdbl bc_variance(N_barcodes);
    Vint bc_counts(N_barcodes);
    for (int i = 0; i < N_barcodes; ++i) {
      bc_rates[i]    = static_cast<double>(bc_count_data(i, rate_col));
      bc_variance[i] = static_cast<double>(bc_count_data(i, variance_col));
      bc_counts[i]   = static_cast<int>(bc_count_data(i, count_col));
    }
   
    // Build correction table
    LUT correction_table = build_correction_table(cb, maxHam);
    if (verbose) {
      ff_out() << "Correction table built with max-correctable Hamming distance " << maxHam << "." << std::endl;
      ff_out() << "Correction table size: " << correction_table.size() << " correctable barcodes." << std::endl;
    }
   
    // Invert correction table
    LUTr correction_table_inverted = invert_lookup_table(correction_table);
    if (verbose) {
      ff_out() << "Correction table inverted." << std::endl;
    }
   
    // Assemble parsed ST data
    ST_data STdata = {
      bc_rates, bc_variance, bc_counts,
      cb,
      maxHam,
      correction_table, correction_table_inverted,
      EvalResults(), Vint(N_barcodes, 0),           // placeholders
      std::numeric_limits<double>::infinity(),
      1, max_flips, 10                              // n_forks, max_flips, report_freq
    };
   
    // Number of flips guaranteed correctable: a read with this many flips or fewer is within maxHam
    // of its true barcode and (being less than half the minimum Hamming distance away) nearer to it than to any other.
    {
      Vint hamming_distances = unique_Hamming(cb.barcodes); // sorted ascending
      int  min_Hamming       = hamming_distances.empty() ? cb.N_bits : hamming_distances.front();
      STdata.n_correctable   = std::max(0, std::min(maxHam, (min_Hamming - 1) / 2));
    }
   
    // Optional exact-match (uncorrected) read counts for the erc fit term, carried as a column of
    // bc_count_data (rather than a separate argument) so they can never be a different length than
    // the other columns. prepare_STdata_for_mQC() additionally gates has_erc_obs on weights.erc > 0.
    if (erc_col != -1) {
      STdata.has_erc_obs = true;
      STdata.bc_counts_erc_obs.assign(N_barcodes, 0);
      for (int i = 0; i < N_barcodes; ++i) {
        STdata.bc_counts_erc_obs[i] = static_cast<int>(std::round(bc_count_data(i, erc_col)));
      }
    }
   
    return STdata;
   
  }

// Transformation rate: The probability that transform_flips occurs for a spot with true barcode bc, given fr.
double TR(
    const uint64_t   bc,
    const uint64_t   transform_flips,
    const FlipRates& fr,
    double           grad_scale = 1.0,
    Vdbl*            grad       = nullptr,
    Vdbl*            grad2      = nullptr,
    Vdbl*            grad3      = nullptr
  ) {
   
    /*
     * Assumed conditional probability model:
     *   for each bit i (processed in order), the correlation-adjusted flip probability is
     *      p_adj[i] = rate_flip[i] / prod_{j<i, flip[j]=1}(1 - corr(i,j))
     *  The no-flip probability is then 1 - p_adj[i], ensuring the per-bit probabilities sum to 1.
     *  The correction is applied only to the flip branch; the no-flip branch is derived from it.
     *
     * grad (optional): flat parameter gradient vector [rate10 | rate01 | corr1 | corr0]. When non-null,
     *    grad_scale * ∂TR/∂params is accumulated additively into *grad. The caller is responsible for
     *    pre-zeroing *grad before the first accumulating call.
     *
     * grad2 (optional): a second accumulator, added to with the same grad_scale as grad. Used so that
     *    a single backward pass can simultaneously accumulate into both the corrected-count gradient
     *    (always) and the read-count (exact-match) gradient (only for the i where the candidate misread
     *    barcode equals the barcode of interest), without recomputing TR twice.
     *
     * grad3 (optional): a third accumulator, added to with the same grad_scale as grad/grad2. Used by
     *    expected_bc_count() to also accumulate the hit-count gradient (only for the j where the true
     *    barcode equals the barcode of interest) in the same backward pass, again without recomputing TR.
     */
    
    int    N_bits    = fr.rate10.size();
    int    corr_free = N_bits * (N_bits - 1) / 2;
    double log_tr    = 0.0;
    
    // Per-bit quantities: compute log inverse correlation, stored for backward pass.
    Vdbl log_inv_corr(N_bits, 0.0);
    Vdbl log_adj_flip_vec(N_bits);
    Vboo clamped(N_bits, false);
    Vint bit_vec(N_bits), flip_vec(N_bits);
    
    // Forward pass
    for (int i = 0; i < N_bits; ++i) {
      bit_vec[i]  = (bc              >> i) & 1ULL;
      flip_vec[i] = (transform_flips >> i) & 1ULL;
      for (int j = 0; j < i; ++j) {
        if (flip_vec[j]) {
          // Conditional "if (flip_vec[j])" added by Claude Sonnet 4.6; adjustment by log_inv_corr applied only if the flip happens
          int ij = lower_tri_index(i, j);
          log_inv_corr[i] += bit_vec[i] ? std::log(1.0 - fr.corr1[ij]) : std::log(1.0 - fr.corr0[ij]);
        }
      }
      // Log of the correlation-adjusted flip rate for bit i:
      //   log(rate_flip[i]) - sum_{j<i, flip[j]=1} log(1 - corr(i,j))
      double laf = (bit_vec[i] ? fr.log_rate10[i] : fr.log_rate01[i]) - log_inv_corr[i];
      // Guard (added by Claude Sonnet 4.6): clamp adjusted flip probability to (0, 1) so both branches
      //   remain defined. If correlations push the adjusted rate above 1 the model is undefined; 
      //   clamp to the largest representable value strictly below 1 so log1p(-p) stays finite.
      clamped[i]          = (laf >= 0.0);
      log_adj_flip_vec[i] = clamped[i] ? std::log(1.0 - std::numeric_limits<double>::epsilon()) : laf;
      if (flip_vec[i]) {
        log_tr += log_adj_flip_vec[i];
      } else {
        log_tr += std::log1p(-std::exp(log_adj_flip_vec[i]));
      }
    }
    double tr = std::exp(log_tr);
    
    // Backward pass (only when gradient is requested)
    if (grad || grad2 || grad3) {
      for (int i = 0; i < N_bits; ++i) {
        if (clamped[i]) continue;  // δ_i = 0 in the clamped region
        double p_i     = std::exp(log_adj_flip_vec[i]);
        // δ_i = ∂log(TR)/∂log(p_i)
        double delta_i = flip_vec[i] ? 1.0 : (-p_i / (1.0 - p_i));
        double base    = grad_scale * tr * delta_i;
        // Gradient w.r.t. rate_flip[i]: ∂log(p_i)/∂rate_flip = 1/rate_flip
        if (bit_vec[i]) {
          double contrib = base / fr.rate10[i];
          if (grad)  (*grad)[i]  += contrib;
          if (grad2) (*grad2)[i] += contrib;
          if (grad3) (*grad3)[i] += contrib;
        } else {
          double contrib = base / fr.rate01[i];
          if (grad)  (*grad)[N_bits + i]  += contrib;
          if (grad2) (*grad2)[N_bits + i] += contrib;
          if (grad3) (*grad3)[N_bits + i] += contrib;
        }
        // Gradient w.r.t. corr parameters: ∂log(p_i)/∂corr_relevant[k] = 1/(1-corr)
        for (int j = 0; j < i; ++j) {
          if (!flip_vec[j]) continue;  // corr[i,j] only appears when flip_j = 1
          int k = lower_tri_index(i, j);
          if (bit_vec[i]) {
            double contrib = base / (1.0 - fr.corr1[k]);
            if (grad)  (*grad)[2*N_bits + k]  += contrib;
            if (grad2) (*grad2)[2*N_bits + k] += contrib;
            if (grad3) (*grad3)[2*N_bits + k] += contrib;
          } else {
            double contrib = base / (1.0 - fr.corr0[k]);
            if (grad)  (*grad)[2*N_bits + corr_free + k]  += contrib;
            if (grad2) (*grad2)[2*N_bits + corr_free + k] += contrib;
            if (grad3) (*grad3)[2*N_bits + corr_free + k] += contrib;
          }
        }
      }
    }
    
    return tr;
  }

// Function to compute the expected count for a given barcode of interest (BOI)
std::tuple<double, double, double> expected_bc_count(
    const uint64_t   BOI,                     // Barcode of interest (BOI) for which we want to compute expected count after correction
    const FlipRates& fr,                      // FlipRates struct holding rate10, rate01, and corr
    const Vdbl&      bc_counts,               // Vector of same length as barcodes, giving the ground-truth number of spots with each barcode
    const V64&       barcodes,                // Vector giving all possible true spot barcodes (genes, not blanks)
    const V64&       corrected_to_BOI,        // Vector of barcodes that would be corrected to barcode of interest (BOI)
    int              max_flips,
    Vdbl*            grad_ecc_b = nullptr,    // pre-zeroed flat vector [rate10|rate01|corr1|corr0] of length n_params. When non-null, ∂count_corrected/∂params is accumulated additively into *grad_ecc_b.
    Vdbl*            grad_erc_b = nullptr,    // pre-zeroed flat vector of the same shape as grad_ecc_b. When non-null, ∂count_read/∂params (i.e., the exact-match/uncorrected-read gradient) is accumulated additively into *grad_erc_b.
    Vdbl*            grad_ehc_b = nullptr     // pre-zeroed flat vector of the same shape as grad_ecc_b. When non-null, ∂count_hit/∂params is accumulated additively into *grad_ehc_b.
  ) {
    int    N_bits          = fr.rate10.size();
    int    N_barcodes      = barcodes.size();
    int    N_correctable   = corrected_to_BOI.size();
    double count_corrected = 0.0;
    double count_read      = 0.0;
    double count_hit       = 0.0;
    // Index i ranges over barcodes corrected to BOI, index j ranges over all codebook barcodes
    for (int j = 0; j < N_barcodes; ++j) {
      if (bc_counts[j] > 0.0) {
        double scale          = bc_counts[j];
        double tr             = 0.0;
        bool   is_hit_barcode = (barcodes[j] == BOI); // this j's spots are the ones truly of species BOI
        for (int i = 0; i < N_correctable; ++i) {
          // Get bit-flips required to transform the true barcode into the (mis)read barcode
          uint64_t flips_to_BOI = (barcodes[j] ^ corrected_to_BOI[i]) & (N_bits >= 64 ? ~0ULL : ((1ULL << N_bits) - 1)); // 1ULL << 64 is undefined
          // Check hamming distance
          if (__builtin_popcountll(flips_to_BOI) > max_flips) {continue;}
          bool   is_exact_match = (corrected_to_BOI[i] == BOI);
          // TR call: also accumulates scale * ∂TR/∂params into grad_ecc_b when non-null, into
          // grad_erc_b when non-null (exact-match term only), and into grad_ehc_b when non-null
          // (true-barcode-is-BOI term only).
          // ... grad_ecc_b tracks ∂count_corrected/∂params because count_corrected = Σ_j Σ_i scale * TR.
          // ... grad_erc_b tracks ∂count_read/∂params because count_read = Σ_j scale * TR (i = exact-match term only).
          // ... grad_ehc_b tracks ∂count_hit/∂params because count_hit = Σ_i scale * TR, for the single j = BOI.
          double tr_ = TR(
            barcodes[j], flips_to_BOI, fr, scale,
            grad_ecc_b,
            is_exact_match ? grad_erc_b : nullptr,
            is_hit_barcode ? grad_ehc_b : nullptr
          );
          tr += tr_;
          if (is_exact_match) {count_read += tr_ * scale;}
        }
        count_corrected += tr * scale;
        if (is_hit_barcode) {count_hit += tr * scale;}
      }
    }
    return {count_read, count_corrected, count_hit};
  }

// Per-batch worker shared by expected_bc_counts()'s serial (n_forks<=1) and parallel paths: plain
// C++ types throughout (no Rcpp marshalling) since the serial path -- the common case -- runs this
// directly in-process on every nlopt evaluation.
struct EccBatchResult {
    Vdbl erc, ecc, ehc;                        // size = batch_indices.size()
    Vdbl grad_ecc_flat, grad_erc_flat, grad_ehc_flat; // size = batch_indices.size() * n_params when requested, else empty
  };

EccBatchResult compute_ecc_batch(
    const FlipRates& fr,
    const Vdbl&      bc_counts,
    const V64&       barcodes,
    const LUTr&      cti,
    const Vint&      batch_indices,
    int              max_flips,
    int              n_params,
    bool             do_grad,
    bool             do_grad_erc,
    bool             do_grad_ehc
  ) {
    int bsize = batch_indices.size();
    EccBatchResult res;
    res.erc.assign(bsize, 0.0);
    res.ecc.assign(bsize, 0.0);
    res.ehc.assign(bsize, 0.0);
    if (do_grad)     res.grad_ecc_flat.assign(static_cast<size_t>(bsize) * n_params, 0.0);
    if (do_grad_erc) res.grad_erc_flat.assign(static_cast<size_t>(bsize) * n_params, 0.0);
    if (do_grad_ehc) res.grad_ehc_flat.assign(static_cast<size_t>(bsize) * n_params, 0.0);

    Vdbl grad_ecc_b(do_grad     ? n_params : 0, 0.0);
    Vdbl grad_erc_b(do_grad_erc ? n_params : 0, 0.0);
    Vdbl grad_ehc_b(do_grad_ehc ? n_params : 0, 0.0);

    for (int bi = 0; bi < bsize; ++bi) {
      int b = batch_indices[bi];
      if (do_grad)     std::fill(grad_ecc_b.begin(), grad_ecc_b.end(), 0.0);
      if (do_grad_erc) std::fill(grad_erc_b.begin(), grad_erc_b.end(), 0.0);
      if (do_grad_ehc) std::fill(grad_ehc_b.begin(), grad_ehc_b.end(), 0.0);
      std::tuple<double, double, double> erchc = expected_bc_count(
        barcodes[b], fr, bc_counts, barcodes, cti.at(b), max_flips,
        do_grad     ? &grad_ecc_b : nullptr,
        do_grad_erc ? &grad_erc_b : nullptr,
        do_grad_ehc ? &grad_ehc_b : nullptr
      );
      res.erc[bi] = std::get<0>(erchc);
      res.ecc[bi] = std::get<1>(erchc);
      res.ehc[bi] = std::get<2>(erchc);
      if (do_grad)     std::copy(grad_ecc_b.begin(), grad_ecc_b.end(), res.grad_ecc_flat.begin() + bi * n_params);
      if (do_grad_erc) std::copy(grad_erc_b.begin(), grad_erc_b.end(), res.grad_erc_flat.begin() + bi * n_params);
      if (do_grad_ehc) std::copy(grad_ehc_b.begin(), grad_ehc_b.end(), res.grad_ehc_flat.begin() + bi * n_params);
    }
    return res;
  }

// Shared, read-only, non-owning context for one expected_bc_counts() call's worth of batches: just
// pointers into the caller's own (longer-lived) bc_counts/barcodes/cti, so building this context to
// fork across costs nothing beyond the pointers themselves -- no copy of cti (which can hold many
// thousands of entries) is ever made.
struct EccBatchCtx {
    const Vdbl* bc_counts;
    const V64*  barcodes;
    const LUTr* cti;
  };

// Computes one batch, for dispatch via parallel::mcparallel() (mc_parallel_utils.h) from a forked
// child -- see compute_ecc_batch() above for the actual math, shared with the serial path.
// [[Rcpp::export]]
List mc_batch_expected_bc_counts(
    SEXP                       ctx_sexp,
    const std::vector<double>& FR,
    int                        N_bits,
    IntegerVector              indices,
    int                        max_flips,
    bool                       do_grad,
    bool                       do_grad_erc,
    bool                       do_grad_ehc
  ) {
    XPtr<EccBatchCtx> ctx(ctx_sexp);
    FlipRates fr        = pack_fr(Vdbl(FR.begin(), FR.end()), N_bits);
    int       n_params  = static_cast<int>(FR.size());
    Vint      batch_indices(indices.begin(), indices.end());

    EccBatchResult res = compute_ecc_batch(
      fr, *(ctx->bc_counts), *(ctx->barcodes), *(ctx->cti), batch_indices, max_flips, n_params,
      do_grad, do_grad_erc, do_grad_ehc
    );

    int bsize = batch_indices.size();
    NumericMatrix grad_ecc_mat(do_grad     ? bsize : 0, do_grad     ? n_params : 0);
    NumericMatrix grad_erc_mat(do_grad_erc ? bsize : 0, do_grad_erc ? n_params : 0);
    NumericMatrix grad_ehc_mat(do_grad_ehc ? bsize : 0, do_grad_ehc ? n_params : 0);
    for (int bi = 0; bi < bsize; ++bi) {
      if (do_grad)     for (int k = 0; k < n_params; ++k) {grad_ecc_mat(bi, k) = res.grad_ecc_flat[bi * n_params + k];}
      if (do_grad_erc) for (int k = 0; k < n_params; ++k) {grad_erc_mat(bi, k) = res.grad_erc_flat[bi * n_params + k];}
      if (do_grad_ehc) for (int k = 0; k < n_params; ++k) {grad_ehc_mat(bi, k) = res.grad_ehc_flat[bi * n_params + k];}
    }

    return List::create(
      _["erc"] = wrap(res.erc), _["ecc"] = wrap(res.ecc), _["ehc"] = wrap(res.ehc),
      _["grad_ecc"] = grad_ecc_mat, _["grad_erc"] = grad_erc_mat, _["grad_ehc"] = grad_ehc_mat
    );
  }

// Estimate expected barcode counts (read, expected, and hit), as a function of flip rates and true barcode counts, for all barcodes.
std::tuple<Vdbl, Vdbl, Vdbl> expected_bc_counts(
    const FlipRates& fr,                      // FlipRates struct holding rate10, rate01, and corr
    const Vdbl&      bc_counts,               // Vector of same length as barcodes, giving the ground-truth number of spots with each barcode
    const V64&       barcodes,                // Vector giving all possible true spot barcodes (genes, not blanks)
    const LUTr&      cti,                     // Inverted correction table mapping each barcode index to vector of misread barcodes that would be corrected to it
    int              n_forks,
    int              max_flips,
    Vdbl*            grad_ecc = nullptr,      // pre-zeroed flat matrix stored row-major, size N_barcodes * n_params. When grad_ecc is non-null, ∂ecc[b]/∂params is accumulated into the slice (*grad_ecc)[b*n_params .. (b+1)*n_params-1].
    Vdbl*            grad_erc = nullptr,      // pre-zeroed flat matrix of the same shape as grad_ecc. When non-null (and grad_ecc is also non-null), ∂erc[b]/∂params (the exact-match/uncorrected-read gradient) is accumulated into the analogous slice.
    Vdbl*            grad_ehc = nullptr       // pre-zeroed flat matrix of the same shape as grad_ecc. When non-null (and grad_ecc is also non-null), ∂ehc[b]/∂params (the hit-count gradient, needed for the delta-method PPV CI) is accumulated into the analogous slice. Independent of grad_erc -- either, both, or neither may be requested.
  ) {
    int N_barcodes  = barcodes.size();
    int N_bits      = fr.rate10.size();
    int corr_free   = N_bits * (N_bits - 1) / 2;
    int n_params    = 2*N_bits + 2*corr_free;
    bool do_grad     = (grad_ecc != nullptr);
    bool do_grad_erc = do_grad && (grad_erc != nullptr);
    bool do_grad_ehc = do_grad && (grad_ehc != nullptr);

    int n_use = n_forks;
#ifdef _WIN32
    n_use = 1; // parallel::mcparallel() has no Windows equivalent (no fork())
#endif

    // Serial (n_use<=1): run compute_ecc_batch() directly in-process, on every barcode, no forking.
    if (n_use <= 1) {
      Vint all_indices(N_barcodes);
      for (int i = 0; i < N_barcodes; ++i) {all_indices[i] = i;}
      EccBatchResult res = compute_ecc_batch(fr, bc_counts, barcodes, cti, all_indices, max_flips, n_params, do_grad, do_grad_erc, do_grad_ehc);
      if (do_grad)     *grad_ecc = res.grad_ecc_flat;
      if (do_grad_erc) *grad_erc = res.grad_erc_flat;
      if (do_grad_ehc) *grad_ehc = res.grad_ehc_flat;
      return {res.erc, res.ecc, res.ehc};
    }

    // Parallel: split barcodes into n_use contiguous batches, dispatch each via
    // parallel::mcparallel()/mccollect() (mc_parallel_utils.h), then reduce into erc/ecc/ehc/grad_*.
    std::vector<Vint> batches(n_use);
    for (int batch = 0; batch < n_use; ++batch) {
      int start = (batch * N_barcodes) / n_use;
      int end   = ((batch + 1) * N_barcodes) / n_use;
      for (int i = start; i < end; ++i) {batches[batch].push_back(i);}
    }

    EccBatchCtx* raw_ctx = new EccBatchCtx{&bc_counts, &barcodes, &cti};
    XPtr<EccBatchCtx> ctx_ptr(raw_ctx, true);
    Vdbl     FR_flat  = unpack_fr(fr);
    Function batch_fn = Environment::namespace_env("flipFISH")["mc_batch_expected_bc_counts"];

    Vdbl erc(N_barcodes, 0.0), ecc(N_barcodes, 0.0), ehc(N_barcodes, 0.0);
    if (do_grad)     grad_ecc->assign(static_cast<size_t>(N_barcodes) * n_params, 0.0);
    if (do_grad_erc) grad_erc->assign(static_cast<size_t>(N_barcodes) * n_params, 0.0);
    if (do_grad_ehc) grad_ehc->assign(static_cast<size_t>(N_barcodes) * n_params, 0.0);

    run_mc_batches(
      n_use,
      // build_call
      [&](int i) -> Language {
        IntegerVector idx(batches[i].begin(), batches[i].end());
        return Language(batch_fn, ctx_ptr, FR_flat, N_bits, idx, max_flips, do_grad, do_grad_erc, do_grad_ehc);
      },
      // reduce
      [&](int i, SEXP result) {
        List          res   = result;
        NumericVector r_erc = res["erc"], r_ecc = res["ecc"], r_ehc = res["ehc"];
        int bsize = batches[i].size();
        for (int bi = 0; bi < bsize; ++bi) {
          int bidx  = batches[i][bi];
          erc[bidx] = r_erc[bi];
          ecc[bidx] = r_ecc[bi];
          ehc[bidx] = r_ehc[bi];
        }
        if (do_grad) {
          NumericMatrix gm = res["grad_ecc"];
          for (int bi = 0; bi < bsize; ++bi) {
            int bidx = batches[i][bi];
            for (int k = 0; k < n_params; ++k) {(*grad_ecc)[bidx * n_params + k] = gm(bi, k);}
          }
        }
        if (do_grad_erc) {
          NumericMatrix gm = res["grad_erc"];
          for (int bi = 0; bi < bsize; ++bi) {
            int bidx = batches[i][bi];
            for (int k = 0; k < n_params; ++k) {(*grad_erc)[bidx * n_params + k] = gm(bi, k);}
          }
        }
        if (do_grad_ehc) {
          NumericMatrix gm = res["grad_ehc"];
          for (int bi = 0; bi < bsize; ++bi) {
            int bidx = batches[i][bi];
            for (int k = 0; k < n_params; ++k) {(*grad_ehc)[bidx * n_params + k] = gm(bi, k);}
          }
        }
      }
    );

    return {erc, ecc, ehc};
  }

// Integer-count overload (the original interface): converts and forwards.
std::tuple<Vdbl, Vdbl, Vdbl> expected_bc_counts(
    const FlipRates& fr,
    const Vint&      bc_counts,
    const V64&       barcodes,
    const LUTr&      cti,
    int              n_forks,
    int              max_flips,
    Vdbl*            grad_ecc = nullptr,
    Vdbl*            grad_erc = nullptr,
    Vdbl*            grad_ehc = nullptr
  ) {
    Vdbl counts_dbl(bc_counts.begin(), bc_counts.end());
    return expected_bc_counts(fr, counts_dbl, barcodes, cti, n_forks, max_flips, grad_ecc, grad_erc, grad_ehc);
  }

/*
 * Background from empty spots (the zero word as a source).
 *
 * A0[b] is the probability that an empty spot is decoded (after correction) as barcode b: the sum, over
 * the reads r corrected to b, of the transformation rate from the zero word to r. R0[b] is the probability
 * that it is read as b exactly. Every bit of the zero word is truly zero, so only the 0->1 rates and the
 * corr0 correlations enter. Reads needing more than max_flips flips are skipped, as elsewhere. The expected
 * background count of b is k_empty * A0[b]; see mQC_msle().
 *
 * When grad_A0 (grad_R0) is non-null it is filled with dA0[b]/dparams (dR0[b]/dparams) as a flat row-major
 * matrix, N_barcodes x n_fr, with params = [rate10 | rate01 | corr1 | corr0]. grad_R0 requires grad_A0.
 */
void empty_site_rates(
    const FlipRates& fr,
    const V64&       barcodes,
    const LUTr&      cti,
    int              max_flips,
    Vdbl&            A0,
    Vdbl&            R0,
    Vdbl*            grad_A0 = nullptr,
    Vdbl*            grad_R0 = nullptr
  ) {
    int      N_bits     = fr.rate10.size();
    int      N_barcodes = barcodes.size();
    int      n_fr       = 2*N_bits + N_bits * (N_bits - 1);
    uint64_t mask       = (N_bits >= 64 ? ~0ULL : ((1ULL << N_bits) - 1)); // 1ULL << 64 is undefined
    bool     do_gA      = (grad_A0 != nullptr);
    bool     do_gR      = do_gA && (grad_R0 != nullptr);
    A0.assign(N_barcodes, 0.0);
    R0.assign(N_barcodes, 0.0);
    if (do_gA) grad_A0->assign(static_cast<size_t>(N_barcodes) * n_fr, 0.0);
    if (do_gR) grad_R0->assign(static_cast<size_t>(N_barcodes) * n_fr, 0.0);
    Vdbl gA(do_gA ? n_fr : 0, 0.0), gR(do_gR ? n_fr : 0, 0.0);
    for (int b = 0; b < N_barcodes; ++b) {
      if (do_gA) std::fill(gA.begin(), gA.end(), 0.0);
      if (do_gR) std::fill(gR.begin(), gR.end(), 0.0);
      const V64& corrected_to_b = cti.at(b);
      for (uint64_t r : corrected_to_b) {
        uint64_t flips = r & mask; // flips taking the zero word to read r are the lit bits of r
        if (__builtin_popcountll(flips) > max_flips) {continue;}
        bool   is_exact = (r == barcodes[b]);
        double tr = TR(0ULL, flips, fr, 1.0, do_gA ? &gA : nullptr, (is_exact && do_gR) ? &gR : nullptr, nullptr);
        A0[b] += tr;
        if (is_exact) {R0[b] += tr;}
      }
      if (do_gA) std::copy(gA.begin(), gA.end(), grad_A0->begin() + static_cast<size_t>(b) * n_fr);
      if (do_gR) std::copy(gR.begin(), gR.end(), grad_R0->begin() + static_cast<size_t>(b) * n_fr);
    }
  }

/*
 * Transition probabilities and the true-count solve (fitted true counts).
 *
 * Expected counts are linear in the true counts: ecc_b = sum_j T_j * A(j,b), where A(j,b) is the
 * probability that a spot whose true barcode is j is decoded (after correction) as barcode b, and
 * erc_b = sum_j T_j * R(j,b), where R(j,b) is the probability that such a spot is read exactly as b
 * (before correction). transition_matrix() returns A, stored target-major: At[b*N + j] = A(j,b), and
 * optionally R in the same layout. Only genes are sources.
 */
struct TransBatchCtx {
    const Vint* is_source;
    const V64*  barcodes;
    const LUTr* cti;
  };

// Per-batch worker for transition_matrix(). Returns A for the batch's target barcodes (bsize x N_barcodes,
// row-major), followed by R in the same layout when with_read is true.
Vdbl compute_transition_batch(
    const FlipRates& fr,
    const Vint&      is_source,
    const V64&       barcodes,
    const LUTr&      cti,
    const Vint&      batch_indices,
    int              max_flips,
    bool             with_read
  ) {
    int N_bits     = fr.rate10.size();
    int N_barcodes = barcodes.size();
    int bsize      = batch_indices.size();
    uint64_t mask  = (N_bits >= 64 ? ~0ULL : ((1ULL << N_bits) - 1)); // 1ULL << 64 is undefined
    size_t block   = static_cast<size_t>(bsize) * N_barcodes;
    Vdbl out((with_read ? 2 : 1) * block, 0.0);
    for (int bi = 0; bi < bsize; ++bi) {
      int b = batch_indices[bi];
      const V64& corrected_to_BOI = cti.at(b);
      int N_correctable = corrected_to_BOI.size();
      for (int j = 0; j < N_barcodes; ++j) {
        if (!is_source[j]) continue;
        double tr = 0.0;
        double rd = 0.0;
        for (int i = 0; i < N_correctable; ++i) {
          uint64_t flips_to_BOI = (barcodes[j] ^ corrected_to_BOI[i]) & mask;
          if (__builtin_popcountll(flips_to_BOI) > max_flips) {continue;}
          double tr_ = TR(barcodes[j], flips_to_BOI, fr);
          tr += tr_;
          if (corrected_to_BOI[i] == barcodes[b]) {rd += tr_;}
        }
        out[static_cast<size_t>(bi) * N_barcodes + j] = tr;
        if (with_read) {out[block + static_cast<size_t>(bi) * N_barcodes + j] = rd;}
      }
    }
    return out;
  }

// Fork-batch entry point for transition_matrix() (called through parallel::mcparallel(); see run_mc_batches()).
// [[Rcpp::export]]
NumericVector mc_batch_transition(
    SEXP                       ctx_sexp,
    const std::vector<double>& FR,
    int                        N_bits,
    IntegerVector              indices,
    int                        max_flips,
    bool                       with_read
  ) {
    XPtr<TransBatchCtx> ctx(ctx_sexp);
    FlipRates fr = pack_fr(Vdbl(FR.begin(), FR.end()), N_bits);
    Vint      batch_indices(indices.begin(), indices.end());
    Vdbl      res = compute_transition_batch(fr, *(ctx->is_source), *(ctx->barcodes), *(ctx->cti), batch_indices, max_flips, with_read);
    return wrap(res);
  }

// Transition probabilities for all barcodes: At[b*N + j] = A(j,b), and (when Rt is non-null) (*Rt)[b*N + j] = R(j,b).
Vdbl transition_matrix(
    const FlipRates& fr,
    const Vint&      is_source,
    const V64&       barcodes,
    const LUTr&      cti,
    int              n_forks,
    int              max_flips,
    Vdbl*            Rt = nullptr
  ) {
    int    N_barcodes = barcodes.size();
    int    N_bits     = fr.rate10.size();
    bool   with_read  = (Rt != nullptr);
    size_t NN         = static_cast<size_t>(N_barcodes) * N_barcodes;
    int    n_use      = n_forks;
#ifdef _WIN32
    n_use = 1;
#endif
    if (n_use <= 1) {
      Vint all_indices(N_barcodes);
      for (int i = 0; i < N_barcodes; ++i) {all_indices[i] = i;}
      Vdbl res = compute_transition_batch(fr, is_source, barcodes, cti, all_indices, max_flips, with_read);
      if (!with_read) {return res;}
      Rt->assign(res.begin() + NN, res.end());
      res.resize(NN);
      return res;
    }
    std::vector<Vint> batches(n_use);
    for (int batch = 0; batch < n_use; ++batch) {
      int start = (batch * N_barcodes) / n_use;
      int end   = ((batch + 1) * N_barcodes) / n_use;
      for (int i = start; i < end; ++i) {batches[batch].push_back(i);}
    }
    TransBatchCtx* raw_ctx = new TransBatchCtx{&is_source, &barcodes, &cti};
    XPtr<TransBatchCtx> ctx_ptr(raw_ctx, true);
    Vdbl     FR_flat  = unpack_fr(fr);
    Function batch_fn = Environment::namespace_env("flipFISH")["mc_batch_transition"];
    Vdbl At(NN, 0.0);
    if (with_read) {Rt->assign(NN, 0.0);}
    run_mc_batches(
      n_use,
      [&](int i) -> Language {
        IntegerVector idx(batches[i].begin(), batches[i].end());
        return Language(batch_fn, ctx_ptr, FR_flat, N_bits, idx, max_flips, with_read);
      },
      [&](int i, SEXP result) {
        NumericVector r = result;
        int      bsize = batches[i].size();
        R_xlen_t block = static_cast<R_xlen_t>(bsize) * N_barcodes;
        for (int bi = 0; bi < bsize; ++bi) {
          size_t bidx = batches[i][bi];
          for (int j = 0; j < N_barcodes; ++j) {
            At[bidx * N_barcodes + j] = r[static_cast<R_xlen_t>(bi) * N_barcodes + j];
            if (with_read) {(*Rt)[bidx * N_barcodes + j] = r[block + static_cast<R_xlen_t>(bi) * N_barcodes + j];}
          }
        }
      }
    );
    return At;
  }

// Projected Gauss-Seidel solve of: for every gene g, sum_j T_j * A(j,g) = obs_g with T_g > 0, or
// T_g = 0 and sum_j T_j * A(j,g) >= obs_g (the gene's observed count is already covered by misreads
// from other genes). Blanks stay at zero. T is used as a warm start when it already has one entry
// per barcode. When bg is non-null it gives the expected background count of each barcode (empty spots
// decoded as it), which is subtracted from the observed count: the equations become
// sum_j T_j * A(j,g) + bg_g = obs_g, or T_g = 0 where misreads and background together already exceed
// obs_g. Returns the number of sweeps used.
int solve_true_counts(
    const Vdbl& At,
    const Vint& obs,
    const Vint& genes,
    int         N_barcodes,
    Vdbl&       T,
    int         max_sweeps = 2000,
    double      tol        = 1e-12,
    const Vdbl* bg         = nullptr
  ) {
    if ((int)T.size() != N_barcodes) {
      T.assign(N_barcodes, 0.0);
      for (int g : genes) {
        double diag   = At[static_cast<size_t>(g) * N_barcodes + g];
        double target = static_cast<double>(obs[g]) - (bg ? (*bg)[g] : 0.0);
        T[g] = diag > 0.0 ? std::max(0.0, target) / diag : 0.0;
      }
    }
    int sweep = 0;
    for (; sweep < max_sweeps; ++sweep) {
      double max_change = 0.0;
      for (int g : genes) {
        const double* row  = &At[static_cast<size_t>(g) * N_barcodes];
        double        diag = row[g];
        double        t_new = 0.0;
        if (diag > 1e-300) {
          double inflow = 0.0;
          for (int j : genes) {if (j != g) inflow += T[j] * row[j];}
          if (bg) inflow += (*bg)[g];
          t_new = std::max(0.0, (static_cast<double>(obs[g]) - inflow) / diag);
        }
        double change = std::abs(t_new - T[g]) / std::max(1.0, std::abs(T[g]));
        if (change > max_change) max_change = change;
        T[g] = t_new;
      }
      if (max_change < tol) {++sweep; break;}
    }
    return sweep;
  }

// Estimate misread loss scalar 
double estimate_misread_loss(
    const ST_data& STdata,
    int            max_flips,
    const List&    fliprate_priors
  ) {
    // Grab and set counts ... uses observed corrected counts as ground-truth counts
    Vint BCcounts = STdata.bc_counts;
    for (int i : STdata.cb.blanks) {BCcounts[i] = 0;}
    int total_spots_gt = std::accumulate(BCcounts.begin(), BCcounts.end(), 0);
    // Draw and pack random flip rates 
    int       N_bits     = STdata.cb.N_bits;
    int       N_barcodes = STdata.cb.barcodes.size(); 
    auto      FR         = draw_random_fr(STdata, pack_fr_priors(fliprate_priors));
    FlipRates fr         = pack_fr(FR, N_bits);
    // Compute expected counts
    auto expected_counts = expected_bc_counts(
      fr, 
      BCcounts, 
      STdata.cb.barcodes, 
      STdata.correction_table_inverted, 
      STdata.n_forks, 
      max_flips
    );
    // Summed as doubles: an int accumulator truncated each barcode's expected count (audit L16, fixed 12 December 2026)
    double total_spots_ecc = 0.0;
    for (int i = 0; i < N_barcodes; ++i) {
      total_spots_ecc += std::get<1>(expected_counts)[i];
    }
    return static_cast<double>(total_spots_gt) / total_spots_ecc;
  }

// Estimate the misread-loss scaler and apply it to bc_counts_true (zeroing blanks), in place.
static void apply_misread_loss_rescaling(
    ST_data&    STdata,
    const List& fliprate_priors
  ) {
    double misread_loss_scaler = estimate_misread_loss(STdata, STdata.max_flips, fliprate_priors);
    int    N_barcodes          = STdata.cb.barcodes.size();
    STdata.misread_loss_scaler = misread_loss_scaler;
    for (int i = 0; i < N_barcodes; ++i) {
      STdata.bc_counts_true[i] = static_cast<int>(std::round(static_cast<double>(STdata.bc_counts[i]) * misread_loss_scaler));
    }
    for (int idx : STdata.cb.blanks) {
      STdata.bc_counts_true[idx] = 0;
    }
   
    /*
     * Shared by prepare_STdata_at() (called with an empty fliprate_priors, matching its
     * pre-existing behavior) and prepare_STdata_for_mQC() (called with the caller's real
     * fliprate_priors).
     */
  }

// Shared setup for mQC() and mQC_msle_at()
static ST_data prepare_STdata_for_mQC(
    NumericMatrix  bc_counts,
    IntegerMatrix  codebook,
    int            maxHam,
    int            n_forks,
    int            max_flips,
    bool           verbose,
    const List&    fliprate_priors,
    const Weights& weights,
    int            max_fs_bc          = 40,
    bool           fitted_true_counts = false,
    bool           empty_sites        = false
  ) {
   
    auto STdata = load_STdata(bc_counts, codebook, max_flips, maxHam, verbose);
    STdata.n_forks = n_forks;

    // Background from empty spots: the number of empty spots is parameterized on the log scale, relative to
    // the total observed corrected count (see ST_data.empty_sites)
    STdata.empty_sites = empty_sites;
    STdata.bg_scale    = std::max(1.0, static_cast<double>(std::accumulate(STdata.bc_counts.begin(), STdata.bc_counts.end(), 0LL)));
   
    // Set up MSLE weights and the flip-rate/correlation prior.
    STdata.msle_weights.assign(STdata.cb.barcodes.size(), 1.0);
    for (int idx : STdata.cb.blanks) {
      STdata.msle_weights[idx] = weights.blank;
    }
    STdata.fr_priors               = pack_fr_priors(fliprate_priors);
    STdata.prior_weight            = weights.prior;
    STdata.dispersion_weight       = weights.dispersion;
    STdata.feasibility_weight      = weights.feasibility;
    STdata.max_fs_bc = max_fs_bc;
   
    // Set up the optional joint erc-fit term: load_STdata() already parsed bc_counts' optional
    // "counts_uncorrected" column into has_erc_obs/bc_counts_erc_obs, if present; just gate it on
    // the fit weight here.
    STdata.erc_weight  = weights.erc;
    STdata.has_erc_obs = STdata.has_erc_obs && weights.erc > 0.0;
   
    // True-count handling: scaled (estimate the misread-loss scaler once and rescale the observed counts) or
    // fitted (true counts are solved inside every objective evaluation; see mQC_msle())
    STdata.fitted_true_counts = fitted_true_counts;
    STdata.is_gene_source.assign(STdata.cb.barcodes.size(), 0);
    for (int g : STdata.cb.genes) {STdata.is_gene_source[g] = 1;}
    STdata.true_counts_fit.clear();
    if (!fitted_true_counts) {apply_misread_loss_rescaling(STdata, fliprate_priors);}
   
    return STdata;
   
    /*
     * Function description:
     *
     * Shared setup for mQC() and mQC_msle_at(): load ST_data and configure everything the penalized MSLE
     * objective (mQC_msle(), via its ST_data* argument) depends on -- msle_weights/fr_priors/prior_weight/
     * dispersion_weight, the optional joint erc-fit term, and the true-count handling (the misread-loss
     * rescaling of bc_counts_true for scaled true counts, or the flags for fitted true counts).
     * The erc term's observed counts come from bc_counts' optional "counts_uncorrected" column (parsed
     * by load_STdata() into has_erc_obs/bc_counts_erc_obs); here that's just gated on weights.erc > 0, so
     * it can no longer go out of sync with bc_counts the way a separate obs_erc argument could. Callers
     * set n_forks/report_freq themselves (report_freq isn't shared, and n_forks must be set before this
     * runs since estimate_misread_loss() uses it).
     *
     * Initial draft of this function written by Claude Sonnet 5.
     */
  }

/*
 * *********************************************************************************************************************
 * mQC and helpers (conditional probability model)
 */

// Gaussian-prior + dispersion penalty on flip rates and bit-flip correlations.
double fr_prior_penalty(
    const FlipRates&      fr,
    const FlipRatePriors& priors,
    double                prior_weight,
    double                dispersion_weight,
    bool                  do_grad,
    Vdbl*                 grad = nullptr
  ) {
    int    N_bits    = fr.rate10.size();
    int    corr_free = N_bits * (N_bits - 1) / 2;
    int    n_params  = 2*N_bits + 2*corr_free;
    double total     = 0.0;
   
    // Tiered correlation prior: priors.sdcorr_pairs, if supplied (see build_corr_priors() in R),
    // gives each of the corr_free pairs its own sd instead of sharing the single scalar sdcorr.
    bool has_pair_sd = !priors.sdcorr_pairs.empty();
    if (has_pair_sd && (int)priors.sdcorr_pairs.size() != corr_free) {
      Rcpp::stop("fliprate_priors$sdcorr_pairs must have length N_bits*(N_bits-1)/2 (one sd per bit pair).");
    }
   
    if (prior_weight > 0.0) {
      double penalty = 0.0;
      for (int i = 0; i < N_bits; ++i) {
        double z = (fr.rate10[i] - priors.expected10) / priors.sd10;
        penalty += z * z;
        if (do_grad) (*grad)[i] += prior_weight * 2.0 * z / priors.sd10 / static_cast<double>(n_params);
      }
      for (int i = 0; i < N_bits; ++i) {
        double z = (fr.rate01[i] - priors.expected01) / priors.sd01;
        penalty += z * z;
        if (do_grad) (*grad)[N_bits + i] += prior_weight * 2.0 * z / priors.sd01 / static_cast<double>(n_params);
      }
      for (int i = 0; i < corr_free; ++i) {
        double sdcorr_i = has_pair_sd ? priors.sdcorr_pairs[i] : priors.sdcorr;
        if (sdcorr_i <= 0.0) continue; // fixed at expectedcorr: no penalty (see FlipRatePriors)
        double z1 = (fr.corr1[i] - priors.expectedcorr) / sdcorr_i;
        penalty  += z1 * z1;
        if (do_grad) (*grad)[2*N_bits + i] += prior_weight * 2.0 * z1 / sdcorr_i / static_cast<double>(n_params);
        double z0 = (fr.corr0[i] - priors.expectedcorr) / sdcorr_i;
        penalty  += z0 * z0;
        if (do_grad) (*grad)[2*N_bits + corr_free + i] += prior_weight * 2.0 * z0 / sdcorr_i / static_cast<double>(n_params);
      }
      penalty /= static_cast<double>(n_params);
      total   += prior_weight * penalty;
    }
   
    if (dispersion_weight > 0.0 && corr_free > 1) {
      // When a tiered sdcorr_pairs prior is in use, target the mean of the per-pair variances
      // instead of a single sdcorr^2, so this penalty's "expected heterogeneity" stays consistent
      // with the tiers rather than fighting them (e.g. pulling the near-zero tier back open).
      double target_var;
      if (has_pair_sd) {
        double sumsq = 0.0;
        for (double s : priors.sdcorr_pairs) sumsq += s * s;
        target_var = sumsq / static_cast<double>(priors.sdcorr_pairs.size());
      } else {
        target_var = priors.sdcorr * priors.sdcorr;
      }
     
      auto dispersion_term = [&](const Vdbl& x, int grad_offset) {
        double mean    = std::accumulate(x.begin(), x.end(), 0.0) / static_cast<double>(corr_free);
        double var_emp = 0.0;
        for (double xi : x) var_emp += (xi - mean) * (xi - mean);
        var_emp       /= static_cast<double>(corr_free);
        double diff    = var_emp - target_var;
        if (do_grad) {
          for (int i = 0; i < corr_free; ++i) {
            (*grad)[grad_offset + i] += dispersion_weight * 4.0 * diff * (x[i] - mean) / static_cast<double>(corr_free);
          }
        }
        return diff * diff;
      };
     
      double disp_penalty = dispersion_term(fr.corr1, 2*N_bits) + dispersion_term(fr.corr0, 2*N_bits + corr_free);
      total += dispersion_weight * disp_penalty;
    }
   
    return total;
  }

// nlopt objective callback for L-BFGS minimization of msle.
static double mQC_msle(
    const Vdbl& x,
    Vdbl&       grad,   // nlopt signals "gradient not needed" by passing an empty grad vector
    void*       f_data  // must point to an ST_data struct.
  ) {
    
    // Extract parameters
    // ... x = [rate10 | rate01 | corr1 | corr0], followed, when empty spots are modeled, by x_bg, with
    //     number of empty spots = bg_scale * exp(x_bg)
    ST_data* d          = static_cast<ST_data*>(f_data);
    int      N_bits     = d->cb.N_bits;
    int      N_barcodes = d->cb.barcodes.size();
    int      corr_free  = N_bits * (N_bits - 1) / 2;
    int      n_fr       = 2*N_bits + 2*corr_free;
    bool     bg         = d->empty_sites;
    int      n_params   = n_fr + (bg ? 1 : 0);
    bool     do_grad    = !grad.empty();
    
    // Sanity check 
    if ((int)x.size() != n_params) {Rcpp::stop("x length doesn't match n_params");}
    
    // Pack flip rates from x
    FlipRates fr = bg ? pack_fr(Vdbl(x.begin(), x.begin() + n_fr), N_bits) : pack_fr(x, N_bits);
    
    // Need gradients? 
    // ... Also need erc's gradient when computing the value-only (do_grad=false) call is fine without it,
    //     but nlopt with LD_LBFGS always requests gradients, so do_erc effectively tracks do_grad here.
    bool do_erc        = do_grad && d->has_erc_obs && d->erc_weight > 0.0;
    bool need_erc_term = d->has_erc_obs && d->erc_weight > 0.0;
    Vdbl grad_ecc_flat, grad_erc_flat; // N_barcodes x n_fr: gradients of the counts expected from transcripts, true counts held fixed
    if (do_grad) grad_ecc_flat.assign(static_cast<size_t>(N_barcodes) * n_fr, 0.0);
    if (do_erc)  grad_erc_flat.assign(static_cast<size_t>(N_barcodes) * n_fr, 0.0);
    
    // Background: expected number of empty spots decoded as each barcode, bgc[b] = k0 * A0[b], and of
    // those read exactly, k0 * R0[b] (see empty_site_rates())
    double k0 = 0.0;
    Vdbl   A0, R0, gA0, gR0, bgc;
    if (bg) {
      k0 = d->bg_scale * std::exp(x[n_fr]);
      empty_site_rates(
        fr, d->cb.barcodes, d->correction_table_inverted, d->max_flips, A0, R0,
        do_grad ? &gA0 : nullptr,
        do_erc  ? &gR0 : nullptr
      );
      bgc.assign(N_barcodes, 0.0);
      for (int b = 0; b < N_barcodes; ++b) {bgc[b] = k0 * A0[b];}
    }
    
    // Compute expected counts from flip rates x
    std::tuple<Vdbl, Vdbl, Vdbl> erchc;
    Vdbl At, Rt;   // transition probabilities, At[b*N + j] = A(j,b), Rt[b*N + j] = R(j,b); see transition_matrix()
    Vdbl T_scaled; // scaled true counts with background: scaler * max(observed - expected background, 0)
    if (d->fitted_true_counts) {
      // Solve for the true counts at these flip rates, then compute expected counts from them
      At = transition_matrix(
        fr, d->is_gene_source, d->cb.barcodes, d->correction_table_inverted, d->n_forks, d->max_flips,
        do_erc ? &Rt : nullptr
      );
      solve_true_counts(At, d->bc_counts, d->cb.genes, N_barcodes, d->true_counts_fit, 2000, 1e-12, bg ? &bgc : nullptr);
      erchc = expected_bc_counts(
        fr,
        d->true_counts_fit,
        d->cb.barcodes,
        d->correction_table_inverted,
        d->n_forks,
        d->max_flips,
        do_grad ? &grad_ecc_flat : nullptr,
        do_erc  ? &grad_erc_flat : nullptr
      );
    } else if (bg) {
      // Scaled true counts, less background: the scaler is fixed, the expected background moves with x
      T_scaled.assign(N_barcodes, 0.0);
      for (int g : d->cb.genes) {
        T_scaled[g] = d->misread_loss_scaler * std::max(0.0, static_cast<double>(d->bc_counts[g]) - bgc[g]);
      }
      if (do_grad) {
        // Needed for the movement of the true counts with the expected background (see the gradient below)
        At = transition_matrix(
          fr, d->is_gene_source, d->cb.barcodes, d->correction_table_inverted, d->n_forks, d->max_flips,
          do_erc ? &Rt : nullptr
        );
      }
      erchc = expected_bc_counts(
        fr,
        T_scaled,
        d->cb.barcodes,
        d->correction_table_inverted,
        d->n_forks,
        d->max_flips,
        do_grad ? &grad_ecc_flat : nullptr,
        do_erc  ? &grad_erc_flat : nullptr
      );
    } else {
      erchc = expected_bc_counts(
        fr,
        d->bc_counts_true,
        d->cb.barcodes,
        d->correction_table_inverted,
        d->n_forks,
        d->max_flips,
        do_grad ? &grad_ecc_flat : nullptr,
        do_erc  ? &grad_erc_flat : nullptr
      );
    }
    // Expected read and corrected counts: transcripts, plus empty spots when modeled
    Vdbl erc = std::get<0>(erchc);
    Vdbl ecc = std::get<1>(erchc);
    if (bg) {
      for (int b = 0; b < N_barcodes; ++b) {
        ecc[b] += bgc[b];
        erc[b] += k0 * R0[b];
      }
    }
    
    // Compute mean squared log error and weight sum
    double msle       = compute_msle(d->bc_counts, ecc, d->msle_weights);
    double weight_sum = std::accumulate(d->msle_weights.begin(), d->msle_weights.end(), 0.0);
    
    // Optional joint loss on exact-match (uncorrected) read counts (erc)
    if (need_erc_term) {
      msle += d->erc_weight * compute_msle(d->bc_counts_erc_obs, erc, d->msle_weights);
    }
    
    // Compute gradient of MSLE (plus the optional erc term) wrt x
    if (do_grad) {
      std::fill(grad.begin(), grad.end(), 0.0);
      // Chain rule: ∂MSLE/∂θ_k = sum_b (w_b/ΣW) * 2*(log(ecc_b+1)-log(obs_b+1))/(ecc_b+1) * ∂ecc_b/∂θ_k
      // ... log equivalent: log(A) - log(B) = log(A/B)
      // ... coeffs[b] and coeffs_erc[b] hold everything in front of ∂ecc_b/∂θ_k and ∂erc_b/∂θ_k
      Vdbl coeffs(N_barcodes, 0.0);
      Vdbl coeffs_erc;
      for (int b = 0; b < N_barcodes; ++b) {
        coeffs[b] = d->msle_weights[b] * 2.0 * std::log((ecc[b] + 1.0) / (static_cast<double>(d->bc_counts[b]) + 1.0)) / (ecc[b] + 1.0) / weight_sum;
      }
      if (do_erc) {
        coeffs_erc.assign(N_barcodes, 0.0);
        for (int b = 0; b < N_barcodes; ++b) {
          coeffs_erc[b] = d->erc_weight * d->msle_weights[b] * 2.0 * std::log((erc[b] + 1.0) / (static_cast<double>(d->bc_counts_erc_obs[b]) + 1.0)) / (erc[b] + 1.0) / weight_sum;
        }
      }
      // v_j: change in the loss per unit change in the true count of barcode j
      auto loss_per_true_count = [&](int j) {
        double acc = 0.0;
        for (int b = 0; b < N_barcodes; ++b) {acc += coeffs[b] * At[static_cast<size_t>(b) * N_barcodes + j];}
        if (do_erc) {
          for (int b = 0; b < N_barcodes; ++b) {acc += coeffs_erc[b] * Rt[static_cast<size_t>(b) * N_barcodes + j];}
        }
        return acc;
      };
      // coeffs_bg[b]: everything in front of the gradient of the expected background count of b. With true
      // counts held fixed that is coeffs[b], as the background is one term of ecc_b; the true-count handling
      // below adds to it.
      Vdbl coeffs_bg;
      if (d->fitted_true_counts) {
        /*
         * With fitted true counts, the true counts move with the parameters. For the genes with a positive
         * true count (set P) the constraint sum_j T_j A(j,g) + bg_g = obs_g holds, so B dT = -G_P, with
         * B[g][j] = A(j,g) and G_g the fixed-true-count gradient of ecc_g (a row of grad_ecc_flat, plus the
         * gradient of the background bg_g when empty spots are modeled). The loss changes through T by
         * v' dT, with v_j = sum_b coeffs_b A(j,b) + sum_b coeffs_erc_b R(j,b). With lambda solving
         * A_PP lambda = v (A_PP[j][g] = A(j,g)), the total gradient is the fixed-true-count gradient minus
         * sum_{g in P} lambda_g G_g: the same weighted sum of rows as before, with adjusted coefficients.
         * Genes pinned at zero stay at zero under a small change in the parameters, so they do not enter.
         */
        Vint P;
        for (int g : d->cb.genes) {if (d->true_counts_fit[g] > 0.0) P.push_back(g);}
        int p = P.size();
        if (p > 0) {
          Eigen::VectorXd v(p);
          for (int jr = 0; jr < p; ++jr) {v[jr] = loss_per_true_count(P[jr]);}
          Eigen::MatrixXd App(p, p);
          for (int jr = 0; jr < p; ++jr) {
            for (int gc = 0; gc < p; ++gc) {App(jr, gc) = At[static_cast<size_t>(P[gc]) * N_barcodes + P[jr]];}
          }
          Eigen::VectorXd lambda = App.partialPivLu().solve(v);
          for (int gc = 0; gc < p; ++gc) {coeffs[P[gc]] -= lambda[gc];}
        }
        if (bg) {coeffs_bg = coeffs;}
      } else if (bg) {
        /*
         * With scaled true counts less background, T_j = scaler * (obs_j - bg_j) for the genes whose
         * observed count exceeds their expected background, so dT_j = -scaler * d(bg_j), and the loss
         * changes through T_j by v_j dT_j. That adds -scaler * v_j to the coefficient on the gradient of
         * bg_j. Genes floored at zero do not move.
         */
        coeffs_bg = coeffs;
        for (int g : d->cb.genes) {
          if (T_scaled[g] > 0.0) {coeffs_bg[g] -= d->misread_loss_scaler * loss_per_true_count(g);}
        }
      }
      for (int b = 0; b < N_barcodes; ++b) {
        size_t row = static_cast<size_t>(b) * n_fr;
        if (coeffs[b] != 0.0) {
          for (int k = 0; k < n_fr; ++k) {grad[k] += coeffs[b] * grad_ecc_flat[row + k];}
        }
        if (do_erc && coeffs_erc[b] != 0.0) {
          for (int k = 0; k < n_fr; ++k) {grad[k] += coeffs_erc[b] * grad_erc_flat[row + k];}
        }
        if (bg) {
          // Background terms: d(bg_b) = k0 * dA0[b] for the flip parameters, and bg_b for x_bg (as k0 = bg_scale * exp(x_bg))
          if (coeffs_bg[b] != 0.0) {
            for (int k = 0; k < n_fr; ++k) {grad[k] += coeffs_bg[b] * k0 * gA0[row + k];}
            grad[n_fr] += coeffs_bg[b] * bgc[b];
          }
          if (do_erc && coeffs_erc[b] != 0.0) {
            for (int k = 0; k < n_fr; ++k) {grad[k] += coeffs_erc[b] * k0 * gR0[row + k];}
            grad[n_fr] += coeffs_erc[b] * k0 * R0[b];
          }
        }
      }
    }
    
    // Gaussian-prior + dispersion penalty on flip rates and bit-flip correlations (shared with the
    // DG fit's MCMCSA objective -- see fr_prior_penalty() above). The number of empty spots has no prior.
    if (d->prior_weight > 0.0 || d->dispersion_weight > 0.0) {
      msle += fr_prior_penalty(fr, d->fr_priors, d->prior_weight, d->dispersion_weight, do_grad, &grad);
    }
   
    // Feasibility penalty: how far the correlations between reads which corr1/corr0 imply are from the
    // closest ones correlated Gaussians could deliver -- see dg_feasibility_penalty() in the "DG
    // simulation functions" section. Keeps the fit comparable to what mQC_DG() could actually simulate,
    // instead of letting them wander somewhere DG would have to heavily correct.
    if (d->feasibility_weight > 0.0) {
      Vdbl feas_grad;
      if (do_grad) {feas_grad.assign(n_fr, 0.0);}
      double pen = dg_feasibility_penalty(fr, d->cb, true, d->max_fs_bc, do_grad, do_grad ? &feas_grad : nullptr);
      msle += d->feasibility_weight * pen;
      if (do_grad) {
        for (int k = 0; k < n_fr; ++k) {grad[k] += d->feasibility_weight * feas_grad[k];}
      }
    }
   
    // Advance eval counter
    d->eval_results.n_evals++;
    
    // Update eval_results
    if (msle < d->best_msle) {
      int call_n = d->eval_results.n_evals;
      if (call_n == 1 || call_n % d->report_freq == 0) {
        ff_out() << "  eval " << call_n << ", msle: " << msle << std::endl;
      }
      // Save eval results 
      d->eval_results.msle_hist.push_back(msle);
      d->eval_results.ehc = std::get<2>(erchc);
      d->eval_results.ecc = ecc;
      d->eval_results.erc = erc;
      if (d->fitted_true_counts) {d->eval_results.true_counts = d->true_counts_fit;}
      else if (bg)               {d->eval_results.true_counts = T_scaled;}
      else                       {d->eval_results.true_counts.assign(d->bc_counts_true.begin(), d->bc_counts_true.end());}
      if (bg) {
        d->eval_results.ebc     = bgc;
        d->eval_results.k_empty = k0;
      }
      // Save best_msle
      d->best_msle = msle;
    }
    
    return msle;
  }

// Setup C++ nlopt namespace
// ... must come after mQC_msle
namespace {
  
  /*
   * nlopt's C++ wrapper (nlopt.hpp) normally does two things for us around a std::vector-style
   * objective like mQC_msle(): (1) a trampoline converting the raw nlopt_func(unsigned, const
   * double*, double*, void*) callback to/from std::vector<double>, and (2) catching any exception
   * thrown inside that callback, flagging a graceful nlopt_force_stop() instead of letting the
   * exception unwind through nlopt's own (plain C) iteration loop, then re-throwing only once
   * nlopt_optimize() has actually returned. We're driving the plain C API directly (see the
   * <nloptrAPI.h> include note above), so both of those have to be reimplemented by hand here.
   */
  
  struct NloptObjectiveData {
    nlopt_opt          opt;               // non-owning; for nlopt_force_stop() from inside the callback
    void*              user_data;         // forwarded to mQC_msle() unchanged
    std::exception_ptr pending_exception; // set if mQC_msle() throws; rethrown after nlopt_optimize() returns
    const Vint*        fixed = nullptr;   // indices of parameters held fixed (bounds equal); their gradient is zeroed
  };

  double nlopt_msle_trampoline(unsigned n, const double* x, double* grad, void* data_) {
    NloptObjectiveData* data = static_cast<NloptObjectiveData*>(data_);
    try {
      Vdbl x_vec(x, x + n);
      Vdbl grad_vec;                 // empty signals "gradient not needed" to mQC_msle(), as nlopt.hpp's own trampoline does
      if (grad) grad_vec.resize(n);
      double val = mQC_msle(x_vec, grad_vec, data->user_data);
      if (grad && data->fixed) {for (int k : *(data->fixed)) grad_vec[k] = 0.0;}
      if (grad) std::copy(grad_vec.begin(), grad_vec.end(), grad);
      return val;
    } catch (...) {
      data->pending_exception = std::current_exception();
      nlopt_force_stop(data->opt);
      return HUGE_VAL;
    }
  }

  // RAII guard: guarantees nlopt_destroy() runs on every exit path (including exceptions thrown
  // while setting up or running the optimizer), matching nlopt.hpp's own opt destructor.
  struct NloptOptGuard {
    nlopt_opt opt;
    NloptOptGuard(nlopt_algorithm algorithm, unsigned n) : opt(nlopt_create(algorithm, n)) {
      if (!opt) throw std::runtime_error("nlopt_create() failed");
    }
    ~NloptOptGuard() { nlopt_destroy(opt); }
    NloptOptGuard(const NloptOptGuard&)            = delete;
    NloptOptGuard& operator=(const NloptOptGuard&) = delete;
  };
}

// Main misread quality control function
// [[Rcpp::export]]
List mQC(
    NumericMatrix bc_counts,                   // Optionally include a "counts_uncorrected" column (observed exact-match/uncorrected read counts, same row order as the other columns) to enable the erc loss term; see weights$erc.
    IntegerMatrix codebook,
    int           maxHam,
    int           n_forks,
    int           max_flips,
    int           report_freq     = 1,
    int           maxeval         = 1000,
    List          fliprate_priors = List(),
    List          weights         = List(),   // See Weights/pack_weights(): blank/prior/dispersion/erc/feasibility, all defaulted there
    int           n_restarts      = 1,        // Number of L-BFGS restarts; restart 0 uses the standard init, restarts > 0 randomize the correlation block (1 matches prior behavior)
    int           max_fs_bc       = 40,       // Cap on the number of (deterministically subsampled) barcodes used to estimate the feasibility penalty per evaluation, for speed on large codebooks
    bool          verbose         = true,     // Print progress to the console
    bool          fitted_true_counts = false, // false: scaled true counts (observed count times one misread-loss scaler, set once); true: fitted true counts (solved at every evaluation)
    int           init_seed       = 0,        // Seed for the draw of the starting parameters from the priors; 0 or less uses the fixed default seed
    bool          empty_sites     = false     // Model background: empty spots, read as bit flips of the zero word; adds one parameter, the number of empty spots
  ) {
   
    // Set console output for the duration of this call
    VerboseGuard verbose_guard(verbose);
   
    // Load in data and set up the msle objective (weights, priors, erc term, misread-loss rescaling)
    Weights w      = pack_weights(weights);
    auto    STdata = prepare_STdata_for_mQC(
      bc_counts, codebook, maxHam, n_forks, max_flips,
      verbose, // Make verbose printouts
      fliprate_priors, w,
      max_fs_bc,
      fitted_true_counts,
      empty_sites
    );
    STdata.report_freq = report_freq;
    ff_out() << "True counts: " << (fitted_true_counts ? "fitted (solved at every evaluation)" : "scaled (observed counts times one misread-loss scaler)") << std::endl;
    ff_out() << "Background from empty sites: " << (empty_sites ? "modeled (one more parameter, the number of empty sites)" : "not modeled") << std::endl;
   
    // Initialize parameters stochastically from STdata.fr_priors
    int          N_bits        = STdata.cb.N_bits;
    int          N_barcodes    = STdata.cb.barcodes.size(); 
    int          corr_free     = N_bits * (N_bits - 1) / 2;
    size_t       n_fr          = 2*N_bits + 2*corr_free;            // flip rates and correlations
    size_t       n             = n_fr + (empty_sites ? 1 : 0);      // ... plus x_bg, when empty spots are modeled
    unsigned int mQC_init_seed = init_seed > 0 ? static_cast<unsigned int>(init_seed) : 918273645u; // fixed default, so that a fit is reproducible across calls
    const double x_bg_bound    = 30.0; // number of empty spots = bg_scale * exp(x_bg), so between about 1e-13 and 1e13 times the total observed count
    // Starting value of x_bg, given starting flip rates: the number of empty spots at which the expected
    // background accounts for half of the observed blank counts. There is no prior to draw it from.
    auto init_x_bg = [&](const Vdbl& x_fr) {
      FlipRates fr_start = pack_fr(x_fr, N_bits);
      Vdbl A0, R0;
      empty_site_rates(fr_start, STdata.cb.barcodes, STdata.correction_table_inverted, STdata.max_flips, A0, R0);
      double obs_blank = 0.0, a0_blank = 0.0;
      for (int i : STdata.cb.blanks) {obs_blank += static_cast<double>(STdata.bc_counts[i]); a0_blank += A0[i];}
      double x_bg = 0.0;
      if (obs_blank > 0.0 && a0_blank > 0.0) {x_bg = std::log(0.5 * obs_blank / a0_blank / STdata.bg_scale);}
      return std::max(-x_bg_bound + 1.0, std::min(x_bg_bound - 1.0, x_bg));
    };
    Vdbl         x0            = draw_random_fr(STdata, STdata.fr_priors, mQC_init_seed);
    if (empty_sites) {x0.push_back(init_x_bg(x0));}
    Vdbl         x0_           = x0; 
    
    // Set parameter bounds
    double near_one = 1.0 - std::numeric_limits<double>::epsilon(); 
    Vdbl lb(n, std::numeric_limits<double>::epsilon());
    Vdbl ub(n, std::numeric_limits<double>::epsilon()); 
    for (int i = 0; i < N_bits; ++i) {
      ub[i]          =  near_one;
      ub[N_bits + i] =  near_one;
    }
    for (size_t i = 2*N_bits; i < n_fr; ++i) {
      lb[i]          = -near_one;
      ub[i]          =  near_one;
    }
    if (empty_sites) {
      lb[n_fr]       = -x_bg_bound;
      ub[n_fr]       =  x_bg_bound;
    }
    // Correlations with a prior sd of zero are fixed at expectedcorr (see FlipRatePriors): equal bounds, zero gradient
    Vint fixed_params;
    for (int i = 0; i < corr_free; ++i) {
      if (corr_is_fixed(STdata.fr_priors, i)) {
        fixed_params.push_back(2*N_bits + i);
        fixed_params.push_back(2*N_bits + corr_free + i);
      }
    }
    for (int k : fixed_params) {lb[k] = ub[k] = STdata.fr_priors.expectedcorr;}
    if (!fixed_params.empty()) {
      ff_out() << "Fixed correlations: " << fixed_params.size() << " of " << 2*corr_free << " held at " << STdata.fr_priors.expectedcorr << std::endl;
    }
   
    // Initialize matrices to hold results
    NumericMatrix erchc_plus(N_barcodes, 7);
    colnames(erchc_plus) = CharacterVector({"erc", "ecc", "ehc", "CR", "PPV", "PPV_lower", "PPV_upper"});
    NumericVector fr(n_fr);
    
    // Setup nlopt
    double ftol_rel = 1e-8;
    double xtol_rel = 1e-6;
    if (n_restarts < 1) n_restarts = 1;
    boost::random::mt19937 restart_rng(4507919u + static_cast<unsigned int>(N_barcodes) + static_cast<unsigned int>(n));
    double       best_minf = std::numeric_limits<double>::infinity();
    Vdbl         best_x;
    EvalResults  best_eval_results;
    bool         any_success = false;
    ff_out() << "\nRunning L-BFGS (NLOPT_LD_LBFGS)" << ", maxeval=" << maxeval << ", ftol_rel=" << ftol_rel
                << ", xtol_rel=" << xtol_rel << ", n_restarts=" << n_restarts << std::endl;

    // Run L-BFGS via nlopt, with optional multi-start
    for (int r = 0; r < n_restarts; ++r) {

      // Set initial parameter (flip rate) values
      Vdbl x0_r = x0;
      if (r > 0) {
        unsigned int seed_r = restart_rng();
        x0_r = draw_random_fr(STdata, STdata.fr_priors, seed_r);
        if (empty_sites) {x0_r.push_back(init_x_bg(x0_r));}
      }

      // Reset per-restart tracking so eval_results/best_msle reflect only this restart
      STdata.best_msle    = std::numeric_limits<double>::infinity();
      STdata.eval_results = EvalResults();
      if (n_restarts > 1) ff_out() << "\n-- Restart " << (r+1) << "/" << n_restarts << " --" << std::endl;

      // Initialize and set optimizer
      double minf_r = std::numeric_limits<double>::quiet_NaN();
      NloptOptGuard opt_guard(NLOPT_LD_LBFGS, static_cast<unsigned>(n));
      nlopt_opt     opt_r = opt_guard.opt;
      nlopt_set_lower_bounds(opt_r, lb.data());
      nlopt_set_upper_bounds(opt_r, ub.data());
      NloptObjectiveData obj_data{opt_r, &STdata, nullptr, &fixed_params};
      nlopt_set_min_objective(opt_r, nlopt_msle_trampoline, &obj_data);
      nlopt_set_ftol_rel(opt_r, ftol_rel);
      nlopt_set_xtol_rel(opt_r, xtol_rel);
      nlopt_set_maxeval(opt_r, maxeval);

      // Run optimizer
      try {
        nlopt_result res = nlopt_optimize(opt_r, x0_r.data(), &minf_r);
        if (obj_data.pending_exception) std::rethrow_exception(obj_data.pending_exception);
        if (res < 0) throw std::runtime_error("nlopt failed with result code " + std::to_string(static_cast<int>(res)));
        ff_out() << "  L-BFGS finished (result code " << (int)res << "), final msle: " << minf_r << std::endl;
      } catch (const std::exception& e) {
        ff_out() << "  L-BFGS warning: " << e.what() << "\n  Using best value found so far this restart." << std::endl;
        minf_r = STdata.best_msle;
      }
      
      // Check results from this restart and save if best
      if (!std::isnan(minf_r) && minf_r < best_minf) {
        best_minf         = minf_r;
        best_x            = x0_r;
        best_eval_results = STdata.eval_results;
        any_success       = true;
      }
    }
    
    if (!any_success) {
      Rcpp::stop("All restarts failed to produce a finite objective value.");
    }
    if (n_restarts > 1) {
      ff_out() << "\nBest of " << n_restarts << " restarts: msle = " << best_minf << std::endl;
    }
    
    x0                  = best_x;
    double minf         = best_minf;
    STdata.eval_results = best_eval_results;
    
    /*
     * ---- Delta-method 95% CI for PPV (Gauss-Newton/Laplace approximation) ----
     * 
     * Var(PPV_b) ~= grad(PPV_b)^T * Sigma_theta * grad(PPV_b), where Sigma_theta is an approximate 
     * parameter covariance estimated from the MSLE term's Gauss-Newton information matrix
     * M = sum_b weight_b * d_b^T d_b, with d_b = d(log(ecc_b+1))/d(theta) = grad_ecc[b,:]/(ecc_b+1)
     * (the same per-barcode chain-rule term mQC_msle()'s own gradient uses). grad(PPV_b) follows from
     * PPV_b = ehc_b/ecc_b via the quotient rule, using the hit-count Jacobian added alongside this CI
     * (see TR()'s grad3 / expected_bc_count()'s grad_ehc_b / expected_bc_counts()'s grad_ehc).
     * 
     * M is built from the MSLE/data term only, deliberately excluding the Gaussian-prior/dispersion
     * penalty curvature: the prior exists to stabilize optimization, not to represent genuine
     * information about a parameter, and folding it in would make the CI look tighter specifically
     * where the *data* is uninformative. This package's benchmarking vignette found most of the
     * bit-flip correlation block to be exactly that (SVD condition number in the billions even at the
     * true parameters) -- M is correspondingly near-singular in those same directions, so its
     * pseudo-inverse is truncated (eigenvalues > 1e-3 * largest kept, matching that same vignette's
     * convention), not inverted outright. Truncated directions contribute nothing to the variance: the
     * interval does not widen in directions the data can't see, it ignores them, so it understates the
     * uncertainty coming from those directions (the prior's spread there is not added back). The
     * interval is a heuristic whose coverage is known only from simulation (see the help of misread.qc()
     * and the accompanying paper). It replaces a naive single-proportion Wald interval, which the
     * Wald-vs-MCMCSA comparison in old_vs_new_ppv_comparison/ found to be falsely tight.
     */
    Vdbl ppv_lower(N_barcodes, NA_REAL), ppv_upper(N_barcodes, NA_REAL);
    {
      int n_params = (int)n;
      int n_fr_i   = (int)n_fr;
      bool bg      = STdata.empty_sites;
      FlipRates fr_fit = pack_fr(Vdbl(x0.begin(), x0.begin() + n_fr), N_bits);
      // Background at the fit, with its gradient (see mQC_msle())
      double k0 = 0.0;
      Vdbl   A0, R0, gA0, bgc(N_barcodes, 0.0);
      if (bg) {
        k0 = STdata.bg_scale * std::exp(x0[n_fr]);
        empty_site_rates(fr_fit, STdata.cb.barcodes, STdata.correction_table_inverted, STdata.max_flips, A0, R0, &gA0);
        for (int b = 0; b < N_barcodes; ++b) {bgc[b] = k0 * A0[b];}
      }
      // Jacobians of the counts expected from transcripts, true counts held fixed (N_barcodes x n_fr)
      Vdbl G_fr(static_cast<size_t>(N_barcodes) * n_fr_i, 0.0);
      Vdbl H_fr(static_cast<size_t>(N_barcodes) * n_fr_i, 0.0);
      Vdbl At, T;
      bool true_counts_move = STdata.fitted_true_counts || bg;
      if (!true_counts_move) {
        expected_bc_counts(
          fr_fit, STdata.bc_counts_true, STdata.cb.barcodes, STdata.correction_table_inverted,
          STdata.n_forks, STdata.max_flips, &G_fr, nullptr, &H_fr
        );
      } else {
        At = transition_matrix(fr_fit, STdata.is_gene_source, STdata.cb.barcodes, STdata.correction_table_inverted, STdata.n_forks, STdata.max_flips);
        if (STdata.fitted_true_counts) {
          T = STdata.eval_results.true_counts;
          solve_true_counts(At, STdata.bc_counts, STdata.cb.genes, N_barcodes, T, 2000, 1e-12, bg ? &bgc : nullptr);
        } else {
          T.assign(N_barcodes, 0.0);
          for (int g : STdata.cb.genes) {
            T[g] = STdata.misread_loss_scaler * std::max(0.0, static_cast<double>(STdata.bc_counts[g]) - bgc[g]);
          }
        }
        expected_bc_counts(
          fr_fit, T, STdata.cb.barcodes, STdata.correction_table_inverted,
          STdata.n_forks, STdata.max_flips, &G_fr, nullptr, &H_fr
        );
      }
      // Jacobians wrt the full parameter vector (N_barcodes x n_params), true counts still held fixed:
      // the background adds k0 * dA0[b] to the flip-parameter columns of ecc_b, and bg_b in the x_bg column
      Vdbl grad_ecc_flat(static_cast<size_t>(N_barcodes) * n_params, 0.0);
      Vdbl grad_ehc_flat(static_cast<size_t>(N_barcodes) * n_params, 0.0);
      for (int b = 0; b < N_barcodes; ++b) {
        for (int k = 0; k < n_fr_i; ++k) {
          grad_ecc_flat[b * n_params + k] = G_fr[b * n_fr_i + k] + (bg ? k0 * gA0[b * n_fr_i + k] : 0.0);
          grad_ehc_flat[b * n_params + k] = H_fr[b * n_fr_i + k];
        }
        if (bg) {grad_ecc_flat[b * n_params + n_fr_i] = bgc[b];}
      }
      if (true_counts_move) {
        /*
         * Both Jacobians are made total derivatives, i.e. they include the movement of the true counts
         * with the parameters. With fitted true counts, dT_P = -B^{-1} G_P (see mQC_msle()), P being the
         * genes with a positive true count. With scaled true counts less background, dT_j = -scaler *
         * d(bg_j), P being the genes whose observed count exceeds their expected background. Either way
         * d(ecc_b) = G_b + sum_{j in P} A(j,b) dT_j and d(ehc_g) = H_g + A(g,g) dT_g, where G and H are
         * the fixed-true-count Jacobians. This propagates parameter uncertainty only; sampling noise in
         * the observed counts is not included.
         */
        Vint P;
        for (int g : STdata.cb.genes) {if (T[g] > 0.0) P.push_back(g);}
        int p = P.size();
        if (p > 0) {
          Eigen::MatrixXd dT(p, n_params);
          if (STdata.fitted_true_counts) {
            Eigen::MatrixXd B(p, p), GP(p, n_params);
            for (int gr = 0; gr < p; ++gr) {
              for (int jc = 0; jc < p; ++jc) {B(gr, jc) = At[static_cast<size_t>(P[gr]) * N_barcodes + P[jc]];}
              for (int k = 0; k < n_params; ++k) {GP(gr, k) = grad_ecc_flat[P[gr] * n_params + k];}
            }
            dT = -B.partialPivLu().solve(GP);
          } else {
            for (int gr = 0; gr < p; ++gr) {
              for (int k = 0; k < n_fr_i; ++k) {dT(gr, k) = -STdata.misread_loss_scaler * k0 * gA0[P[gr] * n_fr_i + k];}
              dT(gr, n_fr_i) = -STdata.misread_loss_scaler * bgc[P[gr]];
            }
          }
          Eigen::MatrixXd AtP(N_barcodes, p);
          for (int b = 0; b < N_barcodes; ++b) {
            for (int jc = 0; jc < p; ++jc) {AtP(b, jc) = At[static_cast<size_t>(b) * N_barcodes + P[jc]];}
          }
          Eigen::MatrixXd corr = AtP * dT; // N_barcodes x n_params
          for (int b = 0; b < N_barcodes; ++b) {
            for (int k = 0; k < n_params; ++k) {grad_ecc_flat[b * n_params + k] += corr(b, k);}
          }
          for (int gr = 0; gr < p; ++gr) {
            double diag = At[static_cast<size_t>(P[gr]) * N_barcodes + P[gr]];
            for (int k = 0; k < n_params; ++k) {grad_ehc_flat[P[gr] * n_params + k] += diag * dT(gr, k);}
          }
        }
      }
     
      // Fixed parameters are not estimated, so they carry no uncertainty: drop their columns
      for (int k : fixed_params) {
        for (int b = 0; b < N_barcodes; ++b) {grad_ecc_flat[b * n_params + k] = 0.0; grad_ehc_flat[b * n_params + k] = 0.0;}
      }
      double weight_sum = std::accumulate(STdata.msle_weights.begin(), STdata.msle_weights.end(), 0.0);
      Eigen::MatrixXd M = Eigen::MatrixXd::Zero(n_params, n_params);
      for (int b = 0; b < N_barcodes; ++b) {
        double ecc_b = STdata.eval_results.ecc[b];
        double w_b   = STdata.msle_weights[b] / weight_sum;
        Eigen::VectorXd d_b(n_params);
        for (int k = 0; k < n_params; ++k) {
          d_b[k] = grad_ecc_flat[b*n_params + k] / (ecc_b + 1.0);
        }
        M.noalias() += w_b * (d_b * d_b.transpose());
      }
     
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(M);
      const Eigen::VectorXd& evals = es.eigenvalues(); // ascending order
      const Eigen::MatrixXd& evecs = es.eigenvectors();
      double lambda_max = evals(n_params - 1);
      double tol        = 1e-3 * lambda_max;
      double sigma2_hat = minf; // final weighted MSLE, used as the common noise-scale estimate
     
      for (int b = 0; b < N_barcodes; ++b) {
        double ecc_b = STdata.eval_results.ecc[b];
        double ehc_b = STdata.eval_results.ehc[b];
        if (ecc_b <= 0.0) continue; // PPV undefined, leave CI as NA
        Eigen::VectorXd grad_ppv(n_params);
        for (int k = 0; k < n_params; ++k) {
          double decc = grad_ecc_flat[b*n_params + k];
          double dehc = grad_ehc_flat[b*n_params + k];
          grad_ppv[k] = (dehc * ecc_b - ehc_b * decc) / (ecc_b * ecc_b);
        }
        double var_ppv = 0.0;
        for (int k = 0; k < n_params; ++k) {
          if (evals(k) <= tol) continue; // truncate near-singular directions
          double proj = evecs.col(k).dot(grad_ppv);
          var_ppv += sigma2_hat * (proj * proj) / evals(k);
        }
        double se  = std::sqrt(std::max(0.0, var_ppv));
        double ppv = ehc_b / ecc_b;
        ppv_lower[b] = std::max(0.0, ppv - 1.96 * se);
        ppv_upper[b] = std::min(1.0, ppv + 1.96 * se);
      }
    }
   
    // Pack results
    for (int k = 0; k < (int)n_fr; ++k) {fr(k)  = x0[k];}
    // Background: expected number of empty spots decoded as each barcode, and the number of empty spots
    NumericVector ebc(N_barcodes, empty_sites ? 0.0 : NA_REAL);
    if (empty_sites) {for (int i = 0; i < N_barcodes; ++i) {ebc[i] = STdata.eval_results.ebc[i];}}
    for (int i = 0; i < N_barcodes; ++i) {
      erchc_plus(i, 0) = STdata.eval_results.erc[i];
      erchc_plus(i, 1) = STdata.eval_results.ecc[i];
      erchc_plus(i, 2) = STdata.eval_results.ehc[i];
      erchc_plus(i, 3) = STdata.eval_results.ecc[i] > 0.0 ? STdata.eval_results.erc[i] / STdata.eval_results.ecc[i] : NA_REAL;
      erchc_plus(i, 4) = STdata.eval_results.ecc[i] > 0.0 ? STdata.eval_results.ehc[i] / STdata.eval_results.ecc[i] : NA_REAL;
      erchc_plus(i, 5) = ppv_lower[i];
      erchc_plus(i, 6) = ppv_upper[i];
    }
   
    return List::create(
      _["STdata"]             = DataFrame::create(
        _["barcode"]          = STdata.cb.barcodes,
        _["species"]          = STdata.cb.species,
        _["barcode_rate"]     = STdata.bc_rates,
        _["barcode_variance"] = STdata.bc_variance,
        _["count_observed"]   = STdata.bc_counts,
        _["count_true"]       = STdata.eval_results.true_counts // true counts used by the fit: scaled or fitted
      ),
      _["fliprates"]          = fr,
      _["erctc_plus"]         = erchc_plus, // Values for read count, corrected count, hit count, CR, and PPV analytically implied by fr
      _["msle"]               = minf,
      _["ebc"]                = ebc,                                                      // expected background count per barcode (NA when empty spots are not modeled)
      _["empty_sites"]        = empty_sites ? STdata.eval_results.k_empty : NA_REAL       // estimated number of empty spots (NA when not modeled)
    );
  }

/*
 * *********************************************************************************************************************
 * Diagnostic and benchmarking functions related to mQC
 */

// Evaluate mQC()'s penalized MSLE objective at a single, caller-supplied FR, without optimizing.
// [[Rcpp::export]]
double mQC_msle_at(
    const std::vector<double>& FR,
    NumericMatrix              bc_counts,                // Optionally include a "counts_uncorrected" column; see mQC()'s bc_counts.
    IntegerMatrix              codebook,
    int                        maxHam,
    int                        n_forks,
    int                        max_flips,
    List                       fliprate_priors = List(),
    List                       weights         = List(), // See Weights/pack_weights(): blank/prior/dispersion/erc/feasibility, all defaulted there
    int                        max_fs_bc = 40,
    bool                       fitted_true_counts = false, // See mQC()
    bool                       empty_sites = false         // See mQC(); when true, FR carries one more element at its end, x_bg, with number of empty spots = (total observed corrected count) * exp(x_bg)
  ) {

    // Load in data and set up the msle objective, mirroring mQC()'s setup exactly so the result
    // is comparable to mQC()'s "msle"
    Weights w = pack_weights(weights);
    auto STdata = prepare_STdata_for_mQC(
      bc_counts, codebook, maxHam, n_forks, max_flips,
      false, // Suppress verbose printouts
      fliprate_priors, w,
      max_fs_bc,
      fitted_true_counts,
      empty_sites
    );
    STdata.report_freq = std::numeric_limits<int>::max();
   
    // Evaluate the penalized MSLE objective at FR (empty grad vector => mQC_msle() skips gradients)
    Vdbl grad;
    Vdbl FR_(FR.begin(), FR.end());
    return mQC_msle(FR_, grad, &STdata);
    
    /*
     * Function description: 
     * 
     * Evaluate the penalized MSLE objective used by mQC() at a single, caller-supplied
     * parameter vector, without running any optimizer. Mirrors mQC()'s STdata setup (msle_weights,
     * fr_priors, prior_weight, dispersion_weight, erc term, scaled or fitted true counts)
     * exactly, so the returned value is directly comparable to the "msle" mQC() reports for a fitted
     * solution evaluated against the same bc_counts/codebook/weights. Added to let test_fr_recovery()
     * compare the fitted solution's msle against the msle of the true, simulation-stipulated flip
     * rates -- i.e. to tell apart "the optimizer failed to find a better point" from "the penalized
     * objective's optimum isn't at the truth" (see sim.benchmark()'s msle_est/msle_stip output).
     * 
     * Initial draft of this function written by Claude Sonnet 5. 
     */
   
  }

// Gradient of mQC()'s penalized MSLE objective at a single, caller-supplied FR, without optimizing.
// Test helper: lets the analytic gradient (including the true-count adjoint used with fitted true
// counts) be checked against finite differences of mQC_msle_at(). The objective's value is returned
// as attribute "value".
// [[Rcpp::export]]
NumericVector mQC_msle_grad_at(
    const std::vector<double>& FR,
    NumericMatrix              bc_counts,
    IntegerMatrix              codebook,
    int                        maxHam,
    int                        n_forks,
    int                        max_flips,
    List                       fliprate_priors = List(),
    List                       weights         = List(),
    int                        max_fs_bc = 40,
    bool                       fitted_true_counts = false,
    bool                       empty_sites = false // See mQC_msle_at()
  ) {
    Weights w = pack_weights(weights);
    auto STdata = prepare_STdata_for_mQC(
      bc_counts, codebook, maxHam, n_forks, max_flips,
      false, // Suppress verbose printouts
      fliprate_priors, w,
      max_fs_bc,
      fitted_true_counts,
      empty_sites
    );
    STdata.report_freq = std::numeric_limits<int>::max();
    Vdbl FR_(FR.begin(), FR.end());
    Vdbl grad(FR_.size(), 0.0);
    double val = mQC_msle(FR_, grad, &STdata);
    NumericVector out = wrap(grad);
    out.attr("value") = val;
    return out;
  }

// Shared setup for the single-point diagnostic exports
static std::pair<ST_data, FlipRates> prepare_STdata_at(
    const std::vector<double>& FR,
    NumericMatrix              bc_counts,
    IntegerMatrix              codebook,
    int                        maxHam,
    int                        n_forks,
    int                        max_flips
  ) {
    
    auto STdata = load_STdata(bc_counts, codebook, max_flips, maxHam, false);
    STdata.n_forks = n_forks;
    apply_misread_loss_rescaling(STdata, List());
    FlipRates fr = pack_fr(Vdbl(FR.begin(), FR.end()), STdata.cb.N_bits);
    return {STdata, fr};
   
    /*
     * Function description:
     *
     * Shared setup for the single-point diagnostic exports (mQC_ecc_jacobian_at, mQC_ehc_jacobian_at,
     * mQC_counts_at): load ST_data, estimate and apply the misread-loss rescaling of bc_counts_true exactly
     * as mQC() does (zeroing blanks), then pack FR into a FlipRates struct. These diagnostics skip
     * mQC()'s msle_weights/fr_priors/prior_weight/dispersion_weight/erc setup entirely, since
     * expected_bc_counts() (and hence their gradients/counts) doesn't depend on those -- only
     * mQC_msle()'s penalty terms do.
     * 
     * Initial draft of this function written by Claude Sonnet 5.
     */
  }


// Analytic Jacobian d(ecc_b)/d(theta_k) at a single, caller-supplied FR.
// [[Rcpp::export]]
NumericMatrix mQC_ecc_jacobian_at(
    const std::vector<double>& FR,
    NumericMatrix              bc_counts,
    IntegerMatrix              codebook,
    int                        maxHam,
    int                        n_forks,
    int                        max_flips
  ) {
    
    auto       prepped = prepare_STdata_at(FR, bc_counts, codebook, maxHam, n_forks, max_flips);
    ST_data&   STdata  = prepped.first;
    FlipRates& fr      = prepped.second;
   
    // Compute expected counts with the ecc gradient requested
    int  N_barcodes = STdata.cb.barcodes.size();
    int  n_params   = (int)FR.size();
    Vdbl grad_ecc_flat(N_barcodes * n_params, 0.0);
    
    expected_bc_counts(
      fr,
      STdata.bc_counts_true,
      STdata.cb.barcodes,
      STdata.correction_table_inverted,
      STdata.n_forks,
      max_flips,
      &grad_ecc_flat,
      nullptr
    );
    
    // Unpack the flat row-major (barcode, param) gradient into an N_barcodes x n_params matrix
    NumericMatrix J(N_barcodes, n_params);
    for (int b = 0; b < N_barcodes; ++b) {
      for (int k = 0; k < n_params; ++k) {
        J(b, k) = grad_ecc_flat[b * n_params + k];
      }
    }
    return J;
   
    /*
     * Function description: 
     * 
     * Expose the analytic Jacobian d(ecc_b)/d(theta_k) -- the same gradient expected_bc_counts() already
     * computes internally for L-BFGS, here returned directly instead of being collapsed into a single
     * MSLE gradient. Rows are barcodes, columns are parameters in FR's order (rate10, rate01, corr1, corr0).
     * Added to let identifiability of the bit-flip correlation block be checked directly (SVD of the
     * correlation columns) rather than inferred indirectly from optimizer behavior -- see the cor_recovery
     * diagnostic from sim.benchmark()/analyze_bm(), which found the fitted correlations uncorrelated with
     * the true ones. Mirrors mQC()'s STdata/bc_counts_true setup (misread-loss rescaling) but skips the
     * msle_weights/fr_priors/prior_weight/dispersion_weight setup entirely, since expected_bc_counts() (and
     * hence this Jacobian) doesn't depend on those -- they only enter mQC_msle()'s penalty terms.
     * 
     * Initial draft of this function written by Claude Sonnet 5. 
     */
  }

// Raw (erc, ecc, ehc) count vectors at a single, caller-supplied FR, no gradient.
// [[Rcpp::export]]
NumericMatrix mQC_counts_at(
    const std::vector<double>& FR,
    NumericMatrix              bc_counts,
    IntegerMatrix              codebook,
    int                        maxHam,
    int                        n_forks,
    int                        max_flips
  ) {
   
    auto       prepped = prepare_STdata_at(FR, bc_counts, codebook, maxHam, n_forks, max_flips);
    ST_data&   STdata  = prepped.first;
    FlipRates& fr      = prepped.second;
    int  N_barcodes    = STdata.cb.barcodes.size();
   
    auto erchc = expected_bc_counts(
      fr, STdata.bc_counts_true, STdata.cb.barcodes, STdata.correction_table_inverted,
      STdata.n_forks, max_flips
    );
   
    NumericMatrix out(N_barcodes, 3);
    colnames(out) = CharacterVector({"erc", "ecc", "ehc"});
    for (int b = 0; b < N_barcodes; ++b) {
      out(b, 0) = std::get<0>(erchc)[b];
      out(b, 1) = std::get<1>(erchc)[b];
      out(b, 2) = std::get<2>(erchc)[b];
    }
    return out;
    
    /*
     * Function description: 
     * 
     * Return the raw (erc, ecc, ehc) count vectors at a given FR, no gradient. Added alongside the
     * Jacobian helpers above so their analytic gradients can be checked against finite differences
     * (none of the other exported diagnostics expose count values without also running a fit or a full
     * simulation).
     * 
     * Initial draft of this function written by Claude Sonnet 5. 
     */
  }

// Analytic Jacobian d(ehc_b)/d(theta_k) at a single, caller-supplied FR.
// [[Rcpp::export]]
NumericMatrix mQC_ehc_jacobian_at(
    const std::vector<double>& FR,
    NumericMatrix              bc_counts,
    IntegerMatrix              codebook,
    int                        maxHam,
    int                        n_forks,
    int                        max_flips
  ) {
   
    auto       prepped = prepare_STdata_at(FR, bc_counts, codebook, maxHam, n_forks, max_flips);
    ST_data&   STdata  = prepped.first;
    FlipRates& fr      = prepped.second;
    int  N_barcodes    = STdata.cb.barcodes.size();
    int  n_params      = (int)FR.size();
    Vdbl grad_ecc_flat(N_barcodes * n_params, 0.0); // required alongside grad_ehc (do_grad gates do_grad_ehc)
    Vdbl grad_ehc_flat(N_barcodes * n_params, 0.0);
   
    expected_bc_counts(
      fr,
      STdata.bc_counts_true,
      STdata.cb.barcodes,
      STdata.correction_table_inverted,
      STdata.n_forks,
      max_flips,
      &grad_ecc_flat,
      nullptr,
      &grad_ehc_flat
    );
   
    NumericMatrix J(N_barcodes, n_params);
    for (int b = 0; b < N_barcodes; ++b) {
      for (int k = 0; k < n_params; ++k) {
        J(b, k) = grad_ehc_flat[b * n_params + k];
      }
    }
    return J;
    
    /*
     * Function description: 
     * 
     * Same as mQC_ecc_jacobian_at(), but for the hit-count Jacobian d(ehc_b)/d(theta_k) instead of the
     * corrected-count one. Added for the delta-method PPV confidence interval (PPV_b = ehc_b/ecc_b, so
     * its gradient needs both Jacobians via the quotient rule) -- see mQC()'s CI computation.
     * 
     * Initial draft of this function written by Claude Sonnet 5.
     */
  }

/*
 * *********************************************************************************************************************
 * Bernoulli simulation functions (mQC)
 */

// Simulate spots, occupied or empty, with a given true binary series, by sequential Bernoulli draws from the
// conditional probability model, and decode them. hit_label is the index of the barcode whose spots these
// are, or -1 when the true series is not a barcode (an empty spot, whose true series is the zero word).
Vint simulate_spots_from(
    uint64_t                true_bc,               // True binary series of the spots to simulate
    int                     hit_label,             // Index of the barcode with that series, or -1 if none
    int                     count,                 // Number of spots to simulate
    const FlipRates&        fr,
    const LUT&              correction_table, 
    const V64&              barcodes, 
    boost::random::mt19937& rng
  ) {
    
    // Barcode info
    const int N_barcodes = barcodes.size();
    const int N_bits     = fr.rate10.size(); 
    
    // Vector to hold read, corrected, and hit counts for each barcode
    Vint      rch_counts(3 * N_barcodes, 0); 
    const int read_offset      = 0;
    const int corrected_offset = N_barcodes;
    const int hit_offset       = 2 * N_barcodes;
    
    // Simulate the spots for this barcode, based on TR function
    for (int k = 0; k < count; ++k) {
      
      // Initialize vector to track flips
      Vint flips(N_bits, 0);
      for (int i = 0; i < N_bits; ++i) {
        // Extract bit i of barcode b
        int bit = (true_bc >> i) & 1ULL;
        // Compute correlation adjustment based on previous flips
        double log_inv_corr = 0.0; 
        for (int j = 0; j < i; ++j) {
          if (flips[j]) {
            int ij = lower_tri_index(i, j);
            log_inv_corr += bit ? std::log(1.0 - fr.corr1[ij]) : std::log(1.0 - fr.corr0[ij]);
          }
        }
        // Compute and clamp log of flip rate for this bit
        double FR = (bit ? fr.log_rate10[i] : fr.log_rate01[i]) - log_inv_corr;
        if (FR >= 0.0) {FR = std::log(1.0 - std::numeric_limits<double>::epsilon());}
        // Randomly draw flip or no-flip based on this flip rate
        boost::random::bernoulli_distribution<double> bern(std::exp(FR));
        flips[i] = static_cast<int>(bern(rng));
      }
      // Flip drawn bits in the true barcode
      uint64_t spot_bc_read = true_bc ^ pack(flips);
      
      // Correct decoded label
      auto it              = correction_table.find(spot_bc_read);
      int  label_corrected = it == correction_table.end() ? -1 : it->second;
      int  label_read      = -1;
      
      // ... and correct decoded barcode
      uint64_t spot_bc_corrected = spot_bc_read;
      if (label_corrected >= 0) {
        spot_bc_corrected = barcodes[label_corrected];
        if (spot_bc_corrected == spot_bc_read) {label_read = label_corrected;}
      }
      
      // Add (accumulate) labels
      if (label_read >= 0) {++rch_counts[read_offset + label_read];}
      if (label_corrected >= 0) {
        ++rch_counts[corrected_offset + label_corrected];
        if (label_corrected == hit_label) {++rch_counts[hit_offset + label_corrected];}
      }
      
    }
    
    return rch_counts;
  }

// Simulate and decode the spots of one barcode
Vint simulate_barcode_spots(
    int                     b,                     // ID of barcode to simulate
    int                     count,                 // Number of spots to simulate
    const FlipRates&        fr,
    const LUT&              correction_table, 
    const V64&              barcodes, 
    boost::random::mt19937& rng
  ) {
    return simulate_spots_from(barcodes[b], b, count, fr, correction_table, barcodes, rng);
  }

// Simulate and decode empty spots: their true binary series is the zero word, so those corrected to a
// barcode are its background spots, and none is a hit. Returns read counts followed by corrected counts
// (2 * N_barcodes). The seed offset keeps this stream apart from those of the barcodes (ran_seed + b).
Vint simulate_empty_sites(
    int              count,
    const FlipRates& fr,
    const LUT&       correction_table,
    const V64&       barcodes,
    int              ran_seed
  ) {
    int N_barcodes = barcodes.size();
    boost::random::mt19937 rng(ran_seed + N_barcodes);
    Vint rch = simulate_spots_from(0ULL, -1, count, fr, correction_table, barcodes, rng);
    rch.resize(2 * N_barcodes);
    return rch;
  }

// Per-batch worker shared by make_SpotSim()'s serial (n_forks<=1) and parallel paths.
Vint compute_spotsim_batch(
    const Vint&      bc_counts,
    const Codebook&  cb,
    const FlipRates& fr,
    const LUT&       correction_table,
    int              ran_seed,
    const Vint&      batch_indices
  ) {
    int  cache_size = 3 * static_cast<int>(cb.barcodes.size());
    Vint rch_counts_batch(cache_size, 0);
    for (int b : batch_indices) {
      boost::random::mt19937 rng(ran_seed + b);
      Vint temp_vec = simulate_barcode_spots(b, bc_counts[b], fr, correction_table, cb.barcodes, rng);
      for (int j = 0; j < cache_size; ++j) {rch_counts_batch[j] += temp_vec[j];}
    }
    return rch_counts_batch;
  }

// Shared, read-only, non-owning context for one make_SpotSim() call's worth of batches -- just
// pointers into the caller's own (longer-lived) cb/correction_table.
struct SpotSimCtx {
    const Codebook* cb;
    const LUT*      correction_table;
  };

// Computes one batch, for dispatch via parallel::mcparallel() (mc_parallel_utils.h) from a forked
// child -- see compute_spotsim_batch() above for the actual math, shared with the serial path.
// [[Rcpp::export]]
IntegerVector mc_batch_spotsim(
    SEXP                       ctx_sexp,
    IntegerVector              bc_counts_r,
    const std::vector<double>& FR,
    int                        N_bits,
    int                        ran_seed,
    IntegerVector              indices
  ) {
    XPtr<SpotSimCtx> ctx(ctx_sexp);
    Vint      bc_counts(bc_counts_r.begin(), bc_counts_r.end());
    FlipRates fr = pack_fr(Vdbl(FR.begin(), FR.end()), N_bits);
    Vint      batch_indices(indices.begin(), indices.end());
    Vint      result = compute_spotsim_batch(bc_counts, *(ctx->cb), fr, *(ctx->correction_table), ran_seed, batch_indices);
    return wrap(result);
  }

SpotSim make_SpotSim(
    const Vint&      bc_counts,             // Ground-truth counts, per barcode
    const Codebook&  cb,
    const FlipRates& fr,
    const LUT&       correction_table,
    int              ran_seed,
    int              n_forks
  ) {

    // Initialize spot sim
    SpotSim sim;
    int N_barcodes = cb.barcodes.size();
    int cache_size = 3 * N_barcodes;

    int n_use = n_forks;
#ifdef _WIN32
    n_use = 1; // parallel::mcparallel() has no Windows equivalent (no fork())
#endif

    // Construct batches of barcodes to simulate in parallel (round-robin across n_use batches)
    std::vector<Vint> barcode_batches(n_use);
    for (int i = 0; i < N_barcodes; ++i) {barcode_batches[i % n_use].push_back(i);}

    // For each barcode, simulate and decode spot counts
    ff_out() << "Simulating and decoding spot counts for each barcode." << std::endl;
    Vint rch_counts(cache_size, 0);

    if (n_use <= 1) {
      Vint batch_result = compute_spotsim_batch(bc_counts, cb, fr, correction_table, ran_seed, barcode_batches[0]);
      for (int j = 0; j < cache_size; ++j) {rch_counts[j] += batch_result[j];}
    } else {
      // Dispatch batches via parallel::mcparallel()/mccollect() (mc_parallel_utils.h)
      SpotSimCtx* raw_ctx = new SpotSimCtx{&cb, &correction_table};
      XPtr<SpotSimCtx> ctx_ptr(raw_ctx, true);
      IntegerVector bc_counts_r(bc_counts.begin(), bc_counts.end());
      Vdbl     FR_flat  = unpack_fr(fr);
      Function batch_fn = Environment::namespace_env("flipFISH")["mc_batch_spotsim"];

      run_mc_batches(
        n_use,
        // build_call
        [&](int i) -> Language {
          IntegerVector idx(barcode_batches[i].begin(), barcode_batches[i].end());
          return Language(batch_fn, ctx_ptr, bc_counts_r, FR_flat, cb.N_bits, ran_seed, idx);
        },
        // reduce
        [&](int /*i*/, SEXP result) {
          IntegerVector temp_vec = result;
          for (int j = 0; j < cache_size; ++j) {rch_counts[j] += temp_vec[j];}
        }
      );
    }

    // Resize vectors to count spots per barcode
    sim.read_counts.resize(N_barcodes, 0);
    sim.corrected_counts.resize(N_barcodes, 0);
    sim.hit_counts.resize(N_barcodes, 0);

    // Parse out accumulations to spot sim
    const int read_offset      = 0;
    const int corrected_offset = N_barcodes;
    const int hit_offset       = 2 * N_barcodes;
    for (int b = 0; b < N_barcodes; b++) {
      sim.read_counts[b]       = rch_counts[read_offset + b];
      sim.corrected_counts[b]  = rch_counts[corrected_offset + b];
      sim.hit_counts[b]        = rch_counts[hit_offset + b];
    }

    return sim;
  }

// Simulate from a "true" FR, fit it back out, and report how well the fit recovers the truth.
// [[Rcpp::export]]
List test_fr_recovery(
    NumericMatrix bc_counts,
    IntegerMatrix codebook,
    int           n_sims,
    int           maxHam,
    int           n_forks,
    int           max_flips,
    int           report_freq,
    int           maxeval,
    List          fliprate_priors      = List(),
    List          stip_fliprate_priors = List(),
    List          weights              = List(),
    int           n_restarts           = 1,
    bool          verbose              = true,
    bool          fitted_true_counts   = false, // Passed to mQC() and mQC_msle_at(): scaled (false) or fitted (true) true counts
    double        stip_empty_sites     = 0.0,   // Number of empty spots in the simulated truth (0: every simulated spot comes from a transcript; negative: set from the data, so that the blanks are expected to total what was observed)
    bool          empty_sites          = false  // Passed to mQC() and mQC_msle_at(): whether the fit models background from empty spots
  ) {
    VerboseGuard verbose_guard(verbose); // Set console output for the duration of this call
    Weights w = pack_weights(weights);
    if (std::isnan(stip_empty_sites) || stip_empty_sites > 2.0e9) {Rcpp::stop("stip_empty_sites must be at most 2e9.");}
    bool stip_from_data = stip_empty_sites < 0.0; // set below, once the counts expected from transcripts are known
    int  n_empty_stip   = stip_from_data ? 0 : static_cast<int>(std::round(stip_empty_sites));
   
    // Load in data
    auto STdata = load_STdata(
      bc_counts, 
      codebook, 
      max_flips,
      maxHam,
      false  // Suppress verbose printouts
    );
    STdata.n_forks     = n_forks;
    STdata.report_freq = report_freq;
    
    // Find bc_counts columns
    int             rate_col      = -1;
    int             variance_col  = -1;
    int             count_col     = -1;
    int             erc_col_in    = -1; // pre-existing "counts_uncorrected" column, if bc_counts already has one
    CharacterVector data_colnames = colnames(bc_counts);
    for (int i = 0; i < bc_counts.ncol(); ++i) {
      if (     data_colnames[i] == "rates")              {rate_col     = i;}
      else if (data_colnames[i] == "variance")            {variance_col = i;}
      else if (data_colnames[i] == "counts")              {count_col    = i;}
      else if (data_colnames[i] == "counts_uncorrected")  {erc_col_in   = i;}
    }
    // ... save original count column
    NumericVector bc_counts_original(bc_counts(_, count_col));
    // ... and the rate per observed spot of each barcode (i.e., one over the number of cells), used below to give
    //     the simulated counts matching rates. A barcode with no observed spots has no ratio of its own, so it
    //     takes the median over the barcodes which do.
    NumericVector rate_per_spot(bc_counts.nrow(), 0.0);
    {
      NumericVector bc_rates_original(bc_counts(_, rate_col));
      Vdbl ratios;
      for (int i = 0; i < bc_counts.nrow(); ++i) {
        if (bc_counts_original[i] > 0.0) {
          rate_per_spot[i] = bc_rates_original[i] / bc_counts_original[i];
          ratios.push_back(rate_per_spot[i]);
        }
      }
      double typical = 0.0;
      if (!ratios.empty()) {
        std::nth_element(ratios.begin(), ratios.begin() + ratios.size() / 2, ratios.end());
        typical = ratios[ratios.size() / 2];
      }
      for (int i = 0; i < bc_counts.nrow(); ++i) {
        if (!(bc_counts_original[i] > 0.0)) {rate_per_spot[i] = typical;}
      }
    }
   
    // When the erc term is enabled, work off a copy of bc_counts carrying a "counts_uncorrected"
    // column (filled with each replicate's simulated read counts below) -- reusing one bc_counts
    // already has, or appending one otherwise -- so it can be threaded into mQC()/mQC_msle_at() as a
    // bc_counts column rather than a separate obs_erc argument. Built once here, outside the
    // simulation loop, since rate_col/count_col are progressively rewritten in place across
    // replicates and must stay on the same matrix object. When disabled, bc_counts_fit just aliases
    // bc_counts (no column appended).
    int           erc_col       = -1;
    NumericMatrix bc_counts_fit = bc_counts;
    if (w.erc > 0.0 && erc_col_in != -1) {
      erc_col = erc_col_in; // reuse the existing column; bc_counts_fit already aliases bc_counts
    } else if (w.erc > 0.0) {
      int ncol_orig = bc_counts.ncol();
      erc_col       = ncol_orig;
      bc_counts_fit = NumericMatrix(bc_counts.nrow(), ncol_orig + 1);
      for (int i = 0; i < bc_counts.nrow(); ++i) {
        for (int j = 0; j < ncol_orig; ++j) {bc_counts_fit(i, j) = bc_counts(i, j);}
      }
      CharacterVector colnames_fit(ncol_orig + 1);
      for (int j = 0; j < ncol_orig; ++j) {colnames_fit[j] = data_colnames[j];}
      colnames_fit[ncol_orig] = "counts_uncorrected";
      colnames(bc_counts_fit) = colnames_fit;
    }
   
    // Use observed corrected counts as ground-truth counts for simulation
    Vint BCcounts = STdata.bc_counts;
    // ... with blanks set to zero. 
    for (int i : STdata.cb.blanks) {BCcounts[i] = 0;}
    
    // Draw and pack random flip rates 
    int       N_bits     = STdata.cb.N_bits;
    int       N_barcodes = STdata.cb.barcodes.size(); 
    int       corr_free  = N_bits * (N_bits - 1) / 2;
    size_t    n          = 2*N_bits + 2*corr_free;
    // Truth is drawn from stip_fliprate_priors when supplied, else from fliprate_priors itself
    // (old behavior -- see stip_fliprate_priors' declaration above)
    List      truth_priors = stip_fliprate_priors.size() > 0 ? stip_fliprate_priors : fliprate_priors;
    // ... drawn with its own seed. draw_random_fr()'s default seed is the one estimate_misread_loss() uses for
    //     the draw behind the scaled true counts' scaling factor; sharing it would hand the fit a scaling factor
    //     computed from the stipulated truth itself whenever the truth and the fit share a prior.
    const unsigned int truth_seed = 24680u;
    auto      FR         = draw_random_fr(STdata, pack_fr_priors(truth_priors), truth_seed);
    FlipRates fr         = pack_fr(FR, N_bits);
   
    // Compute expected counts (read, corrected, hit) from simulation ground-truth
    auto expected_in_sim = expected_bc_counts(
      fr, 
      BCcounts, 
      STdata.cb.barcodes, 
      STdata.correction_table_inverted,
      n_forks,
      STdata.max_flips
    );
    Vdbl erc_exp = std::get<0>(expected_in_sim);
    Vdbl ecc_exp = std::get<1>(expected_in_sim);
    Vdbl ehc_exp = std::get<2>(expected_in_sim);
    // ... plus the background expected from the stipulated number of empty spots
    Vdbl ebc_exp(N_barcodes, 0.0);
    Vdbl A0, R0;
    if (stip_from_data || n_empty_stip > 0) {
      empty_site_rates(fr, STdata.cb.barcodes, STdata.correction_table_inverted, STdata.max_flips, A0, R0);
    }
    if (stip_from_data) {
      // The number of empty spots at which the blanks are expected to total what was observed: observed
      // blank total, less the misreads expected on blanks, over the probability that an empty spot is
      // decoded as a blank. Zero if misreads alone already reach the observed total.
      double obs_blank = 0.0, misread_blank = 0.0, a0_blank = 0.0;
      for (int i : STdata.cb.blanks) {
        obs_blank     += static_cast<double>(STdata.bc_counts[i]);
        misread_blank += ecc_exp[i];
        a0_blank      += A0[i];
      }
      double k0 = a0_blank > 0.0 ? std::max(0.0, obs_blank - misread_blank) / a0_blank : 0.0;
      n_empty_stip = static_cast<int>(std::round(std::min(k0, 2.0e9)));
    }
    bool bg_stip = n_empty_stip > 0;
    if (bg_stip) {
      for (int i = 0; i < N_barcodes; ++i) {
        ebc_exp[i]  = static_cast<double>(n_empty_stip) * A0[i];
        ecc_exp[i] += ebc_exp[i];
        erc_exp[i] += static_cast<double>(n_empty_stip) * R0[i];
      }
    }
    Vdbl CR__exp(N_barcodes, 0.0);
    Vdbl PPV_exp(N_barcodes, 0.0);
    for (int i = 0; i < N_barcodes; ++i) {
      CR__exp[i] = ecc_exp[i] > 0.0 ? erc_exp[i] / ecc_exp[i] : NA_REAL;
      PPV_exp[i] = ecc_exp[i] > 0.0 ? ehc_exp[i] / ecc_exp[i] : NA_REAL;
    }
    
    // Initialize matrices to hold results 
    // ... flip-rate estimates
    NumericMatrix fr__est(n_sims, n);
    // ... simulated counts
    IntegerMatrix orc_sim(n_sims, N_barcodes);
    IntegerMatrix occ_sim(n_sims, N_barcodes);
    IntegerMatrix ohc_sim(n_sims, N_barcodes);
    IntegerMatrix obc_sim(n_sims, N_barcodes); // background: simulated empty spots decoded as each barcode
    NumericMatrix CR__sim(n_sims, N_barcodes); 
    NumericMatrix PPV_sim(n_sims, N_barcodes); 
    // ... analytic estimates based of fits of simulation data
    NumericMatrix erc_est(n_sims, N_barcodes); 
    NumericMatrix ecc_est(n_sims, N_barcodes); 
    NumericMatrix ehc_est(n_sims, N_barcodes); 
    NumericMatrix CR__est(n_sims, N_barcodes);
    NumericMatrix PPV_est(n_sims, N_barcodes);
    NumericMatrix ebc_est(n_sims, N_barcodes);       // expected background count (NA when the fit does not model empty spots)
    NumericVector empty_sites_est(n_sims, NA_REAL);  // estimated number of empty spots (NA likewise)
    // ... penalized-MSLE diagnostic: fitted solution's msle vs. the true/stipulated FR's msle,
    //     both evaluated on the same simulated bc_counts under the same weights/priors, to tell
    //     apart an optimizer failure (msle_stip < msle_est) from a biased objective optimum
    //     (msle_stip >= msle_est)
    NumericVector msle_est(n_sims);
    NumericVector msle_stip(n_sims);
   
    for (int s = 0; s < n_sims; ++s) {
      
      // Simulate corrected reads from this data and stipulated set of flip rates 
      int s_plus = s + 1; 
      ff_out() << "\n------ Running Pass Number " << s_plus << "/" << n_sims << " ------" << std::endl;
      ff_out() << "\nMaking Bernoulli simulation with given data ..." << std::endl; 
      int ran_seed = 123;
      SpotSim sim = make_SpotSim(
        BCcounts, 
        STdata.cb, 
        fr, 
        STdata.correction_table, 
        ran_seed + s, 
        n_forks
      );
      // ... and the stipulated number of empty spots, whose background spots are added to the read and corrected counts
      if (bg_stip) {
        Vint bg_counts = simulate_empty_sites(n_empty_stip, fr, STdata.correction_table, STdata.cb.barcodes, ran_seed + s);
        for (int i = 0; i < N_barcodes; ++i) {
          sim.read_counts[i]      += bg_counts[i];
          sim.corrected_counts[i] += bg_counts[N_barcodes + i];
          obc_sim(s, i)            = bg_counts[N_barcodes + i];
        }
      }
      
      // Use simulation results to rewrite bc_counts_fit (which aliases bc_counts when the erc term
      // is disabled, since no extra column was appended above)
      for (int i = 0; i < N_barcodes; ++i) {
        orc_sim(s, i)                = sim.read_counts[i];
        occ_sim(s, i)                = sim.corrected_counts[i];
        ohc_sim(s, i)                = sim.hit_counts[i];
        CR__sim(s, i)                = static_cast<double>(sim.read_counts[i]) / static_cast<double>(sim.corrected_counts[i]);
        PPV_sim(s, i)                = static_cast<double>(sim.hit_counts[i]) / static_cast<double>(sim.corrected_counts[i]);
        bc_counts_fit(i, rate_col)  = rate_per_spot[i] * static_cast<double>(sim.corrected_counts[i]);
        bc_counts_fit(i, count_col) = static_cast<double>(sim.corrected_counts[i]);
        if (erc_col != -1) {bc_counts_fit(i, erc_col) = static_cast<double>(sim.read_counts[i]);}
      }
     
      // Run mQC to recover flip rates
      ff_out() << "\nRunning misread QC with L-BFGS (NLopt) to recover flip rates...\n" << std::endl;
      // Forward the raw weights list as-is: mQC()'s own pack_weights() unpacks blank/prior/
      // dispersion/erc/feasibility from it directly, and falls back to its own default for any
      // element the list does not carry. A feasibility weight passed to sim.benchmark() therefore
      // acts in these fits exactly as it does in misread.qc().
      List res = mQC(
        bc_counts_fit, codebook,
        maxHam,
        n_forks, max_flips,
        report_freq, maxeval,
        fliprate_priors,
        weights,
        n_restarts,
        40,     // max_fs_bc (mQC()'s own default; sim.benchmark() has no argument for it, so the feasibility penalty, if weighted, is estimated on up to 40 barcodes)
        verbose,
        fitted_true_counts,
        0,      // init_seed: the fixed default
        empty_sites
      );
      NumericMatrix erchc_plus = res["erctc_plus"];
      ebc_est(s,_)       = Rcpp::as<NumericVector>(res["ebc"]);
      empty_sites_est[s] = Rcpp::as<double>(res["empty_sites"]);
      // ... extract flip-rate vector (size n)
      fr__est(s,_) = Rcpp::as<NumericVector>(res["fliprates"]);
      // ... and count vectors (size N_barcodes)
      erc_est(s,_) = NumericVector(erchc_plus(_, 0));
      ecc_est(s,_) = NumericVector(erchc_plus(_, 1));
      ehc_est(s,_) = NumericVector(erchc_plus(_, 2));
      CR__est(s,_) = NumericVector(erchc_plus(_, 3));
      PPV_est(s,_) = NumericVector(erchc_plus(_, 4));
      msle_est[s]  = Rcpp::as<double>(res["msle"]);
     
      // Evaluate the same penalized objective at the true/stipulated FR, against this replicate's
      // own simulated bc_counts (the exact matrix just handed to mQC() above)
      // ... when the fit models empty spots, the stipulated parameters include their number, on the
      //     optimizer's scale: x_bg = log(number of empty spots / total simulated corrected count), or the
      //     lower bound of x_bg when no empty spots were stipulated
      Vdbl FR_at = FR;
      if (empty_sites) {
        double total_sim = 0.0;
        for (int i = 0; i < N_barcodes; ++i) {total_sim += static_cast<double>(sim.corrected_counts[i]);}
        FR_at.push_back(bg_stip ? std::log(static_cast<double>(n_empty_stip) / std::max(1.0, total_sim)) : -30.0);
      }
      msle_stip[s] = mQC_msle_at(
        FR_at, bc_counts_fit, codebook,
        maxHam, n_forks, max_flips,
        fliprate_priors,
        weights,
        40,     // max_fs_bc, as passed to mQC() above
        fitted_true_counts,
        empty_sites
      );
     
    }
    
    return List::create(
      // stipulated flip rates and expected counts, given the stipulated flip rates
      _["fr_stip"] = FR,
      _["erc_exp"] = erc_exp,
      _["ecc_exp"] = ecc_exp,
      _["ehc_exp"] = ehc_exp, 
      _["CR__exp"] = CR__exp,
      _["PPV_exp"] = PPV_exp,
      // simulated counts
      _["orc_sim"] = orc_sim,
      _["occ_sim"] = occ_sim, 
      _["ohc_sim"] = ohc_sim, 
      _["CR__sim"] = CR__sim,
      _["PPV_sim"] = PPV_sim, 
      // ... analytic estimates based of fits of simulation data
      _["fr__est"] = fr__est,
      _["erc_est"] = erc_est,
      _["ecc_est"] = ecc_est,
      _["ehc_est"] = ehc_est,
      _["CR__est"] = CR__est,
      _["PPV_est"] = PPV_est,
      // penalized-objective diagnostic (see msle_est/msle_stip declaration above)
      _["msle_est"]  = msle_est,
      _["msle_stip"] = msle_stip,
      // background from empty spots: stipulated number and expected count, simulated count, and the fit's estimates
      _["empty_sites_stip"] = static_cast<double>(n_empty_stip),
      _["ebc_exp"]          = ebc_exp,
      _["obc_sim"]          = obc_sim,
      _["ebc_est"]          = ebc_est,
      _["empty_sites_est"]  = empty_sites_est
    );
    
    /*
     * Test 1: By comparing _sim to _exp, can estimate the variation in observations (_sim) and how those
     *  observations compare to the expected counts (_exp). Expect observed observations (_sim) to cluster
     *  around the expected value (_exp).
     *
     * Test 2: By comparing _est to _exp, can estimate how well the analytic model recovers the "true" (expected)
     *  values from (simulated) observations.
     *
     * Test 3: By comparing _sim to _est, can estimate how much the analytic model deviates from a naive count
     *  of observations.
     *
     * stip_fliprate_priors: priors used ONLY for drawing the simulated "true" flip rates/correlations
     * (the FR returned as fr_stip). Defaults to an empty list, which falls back to fliprate_priors
     * itself (old behavior: truth and fit share one prior). Pass a different list -- e.g. from
     * build_corr_priors() with a near-zero sd_other -- to simulate a structured truth while fitting
     * with a different (e.g. unstructured, or differently tiered) prior via fliprate_priors. Lets
     * sim.benchmark() test whether a tiered fitting prior actually helps when the truth really has
     * that structure, versus when it doesn't (see the package's benchmarking notes).
     */
   
  }

/*
 * *********************************************************************************************************************
 * DG simulation functions (mQC_DG)
 */

// Draw n i.i.d. samples from N(0, Sigma) given Sigma's lower-triangular Cholesky factor L.
Eigen::MatrixXd dg_mvn_draw_cholesky(
    const Eigen::MatrixXd&  L,
    int                     n,
    boost::random::mt19937& rng
  ) {
    int dim = L.rows();
    boost::random::normal_distribution<double> std_norm(0.0, 1.0);
    Eigen::MatrixXd Z(n, dim);
    for (int r = 0; r < n; ++r) {
      for (int c = 0; c < dim; ++c) {Z(r, c) = std_norm(rng);}
    }
    return Z * L.transpose(); // row s = L * z_s; mean is always 0 here (thresholds carry bit-value info)
   
    /*
     * Sigma = L*L^T. Native, via a caller-supplied boost::random::mt19937 (NOT R's own RNG -- this
     * is called from inside forked child processes in make_SpotSim_DG() below, and R's
     * embedded-interpreter RNG state is not fork-safe to touch there; see make_SpotSim()'s own
     * boost::random::mt19937 use for precedent). Mathematically identical to MASS::mvrnorm (any
     * valid matrix square root produces the same multivariate normal law) -- this just avoids the
     * R callback dg_legacy.cpp's generate_spots_ci() pays per barcode per cell.
     */
  }

// Compute lower-tail Poisson CDF
double dg_ppois_lower(double x, double lambda) {
    if (x < 0.0) {return 0.0;}
    if (lambda <= 0.0) {return 1.0;}
    double x_floor = std::floor(x + 1e-7);
    return boost::math::cdf(boost::math::poisson_distribution<double>(lambda), x_floor);
    /*
     * R::ppois(x, lambda, lower_tail = 1, log_p = 0) semantics, natively: the lower-tail Poisson CDF is 
     * the regularized upper incomplete gamma function gamma_q(floor(x)+1, lambda) (boost::math::cdf()
     * evaluates gamma_q(k+1, lambda) directly without flooring non-integer k -- see
     * boost/math/distributions/poisson.hpp -- so the floor(x + 1e-7) step below, matching R's own
     * nmath/ppois.c, is reproduced explicitly here). Also reproduces R's edge cases: x < 0 -> 0,
     * lambda == 0 -> 1 (boost's cdf() returns 0 for mean == 0, since it has no such Poisson(0)-is-a-
     * point-mass-at-0 special case).
     */
  }

// This step's total "true" transcript counts per barcode, for a freshly-simulated population of N_cells.
Vint dg_draw_true_counts(
    const ST_data&          STdata,
    const FlipRates&        fr,
    int                     N_cells,
    boost::random::mt19937& rng,
    const Vint*             background = nullptr, // simulated background count per barcode, over the N_cells simulated cells; its rate per cell is subtracted from the observed rate
    const Vdbl*             kernel_override = nullptr, // if given: the true rate per cell of each barcode, used in place of the scaled observed rate (fitted true counts)
    Vdbl*                   kernel_used     = nullptr  // if given (length N_barcodes): filled with the rate used for each gene
  ) {
    int N_bits     = STdata.cb.N_bits;
    int N_barcodes = STdata.cb.barcodes.size();

    double mean_Hamming_weight = 0.0;
    for (uint64_t bc : STdata.cb.barcodes) {mean_Hamming_weight += __builtin_popcountll(bc);}
    mean_Hamming_weight /= static_cast<double>(N_barcodes);

    double mean_rate10 = std::accumulate(fr.rate10.begin(), fr.rate10.end(), 0.0) / static_cast<double>(N_bits);
    double mean_rate01 = std::accumulate(fr.rate01.begin(), fr.rate01.end(), 0.0) / static_cast<double>(N_bits);
    double expected_flip_rate =
      (mean_rate10 * mean_Hamming_weight + mean_rate01 * (N_bits - mean_Hamming_weight)) / static_cast<double>(N_bits);
    double expected_decoding_rate = dg_ppois_lower(static_cast<double>(STdata.n_correctable), expected_flip_rate * N_bits);
    // ^ ... P(no more flips than the decoder is guaranteed to correct), with the number of flips per spot
    //       approximated as Poisson. n_correctable = min(maxHam, floor((d_min - 1)/2)), for d_min the
    //       codebook's minimum Hamming distance; at the default maxHam = floor((d_min - 1)/2) this is maxHam.
    if (expected_decoding_rate <= 0.0) {expected_decoding_rate = 1e-6;} // guard against pathological flip rates

    Vint true_counts(N_barcodes, 0); // blanks stay 0
    for (int idx : STdata.cb.genes) {
      double raw_rate         = STdata.bc_rates[idx];
      double observed_rate    = raw_rate;
      if (background) {observed_rate = std::max(0.0, observed_rate - static_cast<double>((*background)[idx]) / static_cast<double>(N_cells));}
      double gene_kernel_rate = observed_rate / expected_decoding_rate;
      if (kernel_override) {gene_kernel_rate = (*kernel_override)[idx];}
      if (kernel_used)     {(*kernel_used)[idx] = gene_kernel_rate;}
      // Variance of the cell's true rate: the observed count's variance across cells less its Poisson part (the
      // observed mean), carried to the scale of the true rate by the square of the factor which carries the observed
      // rate to the kernel rate. For an observed count which is a thinned gamma-Poisson count, X ~ Poisson(Lambda / s)
      // with Lambda gamma-distributed, Var(X) = E[X] + Var(Lambda) / s^2, so Var(Lambda) = s^2 (Var(X) - E[X]).
      // (Audit L10, fixed 12 December 2026: the observed variance was used as it stood, which overstated the
      // over-dispersion by the Poisson part and left it on the scale of observed rather than true counts.)
      double s_scale          = observed_rate > 0.0 ? gene_kernel_rate / observed_rate : 0.0;
      double gamma_variance   = std::max(0.0, STdata.bc_variance[idx] - raw_rate) * s_scale * s_scale;
      // A gene with no observed spots has a rate of zero: no true spots are drawn for it (and the gamma
      // distribution below would be undefined)
      if (!(gene_kernel_rate > 0.0)) {continue;}
      // A gene whose variance across cells does not exceed its mean has no over-dispersion to model: plain Poisson counts
      bool   overdispersed = gamma_variance > 0.0;
      double shape = overdispersed ? gene_kernel_rate * gene_kernel_rate / gamma_variance : 0.0;
      double scale = overdispersed ? gamma_variance / gene_kernel_rate : 0.0;
      int    total = 0;
      for (int c = 0; c < N_cells; ++c) {
        double lambda = overdispersed ? boost::random::gamma_distribution<double>(shape, scale)(rng) : gene_kernel_rate;
        // A rate of exactly zero (a gamma draw can underflow to it when a gene's rate, less background, is
        // minute) yields no spots; the Poisson distribution is not defined there
        if (lambda > 0.0) {total += boost::random::poisson_distribution<int>(lambda)(rng);}
      }
      true_counts[idx] = total;
    }
    return true_counts;
   
    /*
     * Via the same over-dispersed-Poisson (Gamma-Poisson) model .DG_set_true_spot_info() in
     * R/dg_legacy.R uses: per cell, draw a Gamma-distributed transcription rate per gene
     * (capturing cell-level over-dispersion), then a Poisson count from that rate. Blanks are
     * always 0 (no true transcripts; their observed counts arise entirely from misreads).
     */
  }

// Simulate `count` spots truly of barcode b and decode/correct them.
Vint simulate_barcode_spots_DG(
    int                     b,
    int                     count,
    const Vdbl&             thresholds,
    const Eigen::MatrixXd&  L,
    const LUT&              correction_table,
    const V64&              barcodes,
    int                     N_bits,
    boost::random::mt19937& rng
  ) {
    int  N_barcodes = barcodes.size();
    Vint rch_counts(3 * N_barcodes, 0);
    if (count <= 0) {return rch_counts;}
    const int read_offset      = 0;
    const int corrected_offset = N_barcodes;
    const int hit_offset       = 2 * N_barcodes;
   
    Eigen::MatrixXd draws = dg_mvn_draw_cholesky(L, count, rng);
   
    for (int s = 0; s < count; ++s) {
      Vint read_bits(N_bits);
      for (int i = 0; i < N_bits; ++i) {read_bits[i] = draws(s, i) > thresholds[i] ? 1 : 0;}
      uint64_t spot_bc_read = pack(read_bits);
     
      auto it              = correction_table.find(spot_bc_read);
      int  label_corrected = it == correction_table.end() ? -1 : it->second;
      int  label_read      = -1;
      if (label_corrected >= 0) {
        uint64_t spot_bc_corrected = barcodes[label_corrected];
        if (spot_bc_corrected == spot_bc_read) {label_read = label_corrected;}
      }
      if (label_read >= 0) {++rch_counts[read_offset + label_read];}
      if (label_corrected >= 0) {
        ++rch_counts[corrected_offset + label_corrected];
        if (label_corrected == b) {++rch_counts[hit_offset + label_corrected];}
      }
    }
    return rch_counts;
   
    /*
     * Given this barcode's precomputed per-bit thresholds and Gaussian-correlation Cholesky
     * factor (both built once, by dg_precompute_barcode_noise() below). Returns the same
     * [read|corrected|hit] counts-per-barcode layout make_SpotSim()/simulate_barcode_spots() use.
     */
  }

// Build barcode b's per-bit thresholds and Gaussian-correlation Cholesky factor.
std::pair<Vdbl, Eigen::MatrixXd> dg_precompute_barcode_noise(
    int              b,
    const FlipRates& fr,
    const V64&       barcodes,
    int              N_bits,
    const Vdbl&      rho_table  // dg_build_rho_table(fr), built once per simulation by make_SpotSim_DG()
  ) {
    Vint barcode_bits(N_bits);
    Vdbl thresholds(N_bits);
    for (int i = 0; i < N_bits; ++i) {
      barcode_bits[i] = (barcodes[b] >> i) & 1ULL;
      thresholds[i]   = dg_bit_threshold(barcode_bits[i], fr.rate10[i], fr.rate01[i]);
    }
    Eigen::MatrixXd raw       = dg_raw_gaussian_corr_from_table(barcode_bits, rho_table); // == dg_raw_gaussian_corr(barcode_bits, fr, thresholds)
    Eigen::MatrixXd projected = dg_nearest_corr_matrix(raw);
    Eigen::LLT<Eigen::MatrixXd> llt(projected);
    Eigen::MatrixXd L = (llt.info() == Eigen::Success)
      ? Eigen::MatrixXd(llt.matrixL())
      : Eigen::MatrixXd::Identity(N_bits, N_bits); // pathological fallback: treat as uncorrelated
    return {thresholds, L};
   
    /*
     * Raw matrix -> nearPD projection -> Cholesky. Pure C++ (dg_nearest_corr_matrix() is now a
     * native nearPD port, no R callback -- see dg_nearPD_native()); split out from
     * simulate_barcode_spots_DG() per barcode so the per-call noise model is built once per active
     * barcode rather than once per simulated spot.
     */
  }

// Simulate and decode spot counts for every barcode with a nonzero true count this step, via DG spot generation.
// Per-batch worker shared by make_SpotSim_DG()'s serial (n_forks<=1) and parallel paths. Each
// active barcode's noise model (nearPD projection + Cholesky factor, via
// dg_precompute_barcode_noise()) is computed inside whichever process -- a forked child, or this
// process itself in the serial case -- ends up simulating that barcode's spots, rather than
// upfront for all active barcodes; dg_precompute_barcode_noise() is a native nearPD port
// (dg_nearPD_native()), so it's fork-safe, and distributing it across batches this way needs no
// extra payload -- each batch only ever needs the precompute results for barcodes it alone
// simulates, and (as before) sends back just its simulated counts.
Vint compute_spotsim_dg_batch(
    const Vint&      true_counts,
    const Codebook&  cb,
    const FlipRates& fr,
    const LUT&       correction_table,
    int              ran_seed,
    const Vint&      batch_indices,
    const Vdbl&      rho_table
  ) {
    int  N_bits     = cb.N_bits;
    int  cache_size = 3 * static_cast<int>(cb.barcodes.size());
    Vint rch_counts_batch(cache_size, 0);
    for (int b : batch_indices) {
      auto                   pre = dg_precompute_barcode_noise(b, fr, cb.barcodes, N_bits, rho_table);
      boost::random::mt19937 rng(ran_seed + b);
      Vint temp_vec = simulate_barcode_spots_DG(
        b, true_counts[b], pre.first, pre.second, correction_table, cb.barcodes, N_bits, rng
      );
      for (int j = 0; j < cache_size; ++j) {rch_counts_batch[j] += temp_vec[j];}
    }
    return rch_counts_batch;
  }

// Shared, read-only, non-owning context for one make_SpotSim_DG() call's worth of batches -- just
// pointers into the caller's own (longer-lived) cb/correction_table.
struct SpotSimDGCtx {
    const Codebook* cb;
    const LUT*      correction_table;
    const Vdbl*     rho_table;
  };

// Computes one batch, for dispatch via parallel::mcparallel() (mc_parallel_utils.h) from a forked
// child -- see compute_spotsim_dg_batch() above for the actual math, shared with the serial path.
// [[Rcpp::export]]
IntegerVector mc_batch_spotsim_dg(
    SEXP                       ctx_sexp,
    IntegerVector              true_counts_r,
    const std::vector<double>& FR,
    int                        N_bits,
    int                        ran_seed,
    IntegerVector              indices
  ) {
    XPtr<SpotSimDGCtx> ctx(ctx_sexp);
    Vint      true_counts(true_counts_r.begin(), true_counts_r.end());
    FlipRates fr = pack_fr(Vdbl(FR.begin(), FR.end()), N_bits);
    Vint      batch_indices(indices.begin(), indices.end());
    Vint      result = compute_spotsim_dg_batch(true_counts, *(ctx->cb), fr, *(ctx->correction_table), ran_seed, batch_indices, *(ctx->rho_table));
    return wrap(result);
  }

SpotSim make_SpotSim_DG(
    const Vint&      true_counts,
    const Codebook&  cb,
    const FlipRates& fr,
    const LUT&       correction_table,
    int              ran_seed,
    int              n_forks
  ) {
    SpotSim sim;
    int N_barcodes = cb.barcodes.size();

    // Active barcodes (nonzero true count this step)
    Vint active;
    for (int b = 0; b < N_barcodes; ++b) {if (true_counts[b] > 0) {active.push_back(b);}}

    // Batch active barcodes across forks (same pattern as make_SpotSim())
    int n_active = active.size();
    int n_use    = std::max(1, std::min(n_forks, std::max(1, n_active)));
#ifdef _WIN32
    n_use = 1; // parallel::mcparallel() has no Windows equivalent (no fork())
#endif
    std::vector<Vint> barcode_batches(n_use);
    for (int i = 0; i < n_active; ++i) {barcode_batches[i % n_use].push_back(active[i]);}

    int  cache_size = 3 * N_barcodes;
    Vint rch_counts(cache_size, 0);

    // Per-pair Gaussian correlations, shared by every barcode this simulation (see dg_build_rho_table()).
    // Built here, in the parent, so forked children read it through the context pointer below.
    Vdbl rho_table = dg_build_rho_table(fr);

    if (n_use <= 1) {
      Vint batch_result = compute_spotsim_dg_batch(true_counts, cb, fr, correction_table, ran_seed, barcode_batches[0], rho_table);
      for (int j = 0; j < cache_size; ++j) {rch_counts[j] += batch_result[j];}
    } else {
      // Dispatch batches via parallel::mcparallel()/mccollect() (mc_parallel_utils.h)
      SpotSimDGCtx* raw_ctx = new SpotSimDGCtx{&cb, &correction_table, &rho_table};
      XPtr<SpotSimDGCtx> ctx_ptr(raw_ctx, true);
      IntegerVector true_counts_r(true_counts.begin(), true_counts.end());
      Vdbl     FR_flat  = unpack_fr(fr);
      Function batch_fn = Environment::namespace_env("flipFISH")["mc_batch_spotsim_dg"];

      run_mc_batches(
        n_use,
        // build_call
        [&](int i) -> Language {
          IntegerVector idx(barcode_batches[i].begin(), barcode_batches[i].end());
          return Language(batch_fn, ctx_ptr, true_counts_r, FR_flat, cb.N_bits, ran_seed, idx);
        },
        // reduce
        [&](int /*i*/, SEXP result) {
          IntegerVector temp_vec = result;
          for (int j = 0; j < cache_size; ++j) {rch_counts[j] += temp_vec[j];}
        }
      );
    }

    sim.read_counts.resize(N_barcodes, 0);
    sim.corrected_counts.resize(N_barcodes, 0);
    sim.hit_counts.resize(N_barcodes, 0);
    const int read_offset      = 0;
    const int corrected_offset = N_barcodes;
    const int hit_offset       = 2 * N_barcodes;
    for (int b = 0; b < N_barcodes; b++) {
      sim.read_counts[b]      = rch_counts[read_offset + b];
      sim.corrected_counts[b] = rch_counts[corrected_offset + b];
      sim.hit_counts[b]       = rch_counts[hit_offset + b];
    }
    return sim;
  }

// Mean of x 
double dg_mean(const Vdbl& x) {
    return std::accumulate(x.begin(), x.end(), 0.0) / static_cast<double>(x.size());
    // no NaN handling -- see dg_median_skipna()/dg_quantile_skipna() when that's needed
  }

// Median of x, skipping NaN entries (NA_REAL if nothing finite is left), matching R's median()
double dg_median_skipna(Vdbl x) {
    Vdbl finite;
    finite.reserve(x.size());
    for (double xi : x) {if (!std::isnan(xi)) {finite.push_back(xi);}}
    if (finite.empty()) {return NA_REAL;}
    std::sort(finite.begin(), finite.end());
    size_t n = finite.size();
    return n % 2 == 1 ? finite[n / 2] : (finite[n / 2 - 1] + finite[n / 2]) / 2.0;
    // Matches R's median() with NAs removed: for an even count of finite values, the mean of the two middle ones.
  }

// Quantile of x at probability q, skipping NaN entries, matching R's default quantile (type = 7).
double dg_quantile_skipna(
    Vdbl   x, 
    double q
  ) {
    Vdbl finite;
    finite.reserve(x.size());
    for (double xi : x) {if (!std::isnan(xi)) {finite.push_back(xi);}}
    if (finite.empty()) {return NA_REAL;}
    std::sort(finite.begin(), finite.end());
    size_t n  = finite.size();
    if (n == 1) {return finite[0];}
    double h  = (static_cast<double>(n) - 1.0) * q;
    size_t lo = static_cast<size_t>(std::floor(h));
    size_t hi = static_cast<size_t>(std::ceil(h));
    return finite[lo] + (h - static_cast<double>(lo)) * (finite[hi] - finite[lo]);
  }

// Run DG simulation and compute msle
// Simulate and decode empty spots as dichotomized Gaussians. Their true binary series is the zero word, so
// their thresholds come from the 0->1 rates and their Gaussian correlations from corr0, exactly as for a
// barcode with every bit 0. Returns read counts followed by corrected counts (2 * N_barcodes); those
// corrected to a barcode are its background spots, and none is a hit. Drawn in chunks, as the number of
// empty spots can run to millions. The seed offset keeps this stream apart from the barcodes' (ran_seed + b).
Vint simulate_empty_sites_DG(
    int              count,
    const FlipRates& fr,
    const LUT&       correction_table,
    const Codebook&  cb,
    int              ran_seed
  ) {
    int  N_bits     = cb.N_bits;
    int  N_barcodes = cb.barcodes.size();
    Vint out(2 * N_barcodes, 0);
    if (count <= 0) {return out;}
    Vint zero_bits(N_bits, 0);
    Vdbl thresholds(N_bits);
    for (int i = 0; i < N_bits; ++i) {thresholds[i] = dg_bit_threshold(0, fr.rate10[i], fr.rate01[i]);}
    Vdbl rho_table            = dg_build_rho_table(fr);
    Eigen::MatrixXd raw       = dg_raw_gaussian_corr_from_table(zero_bits, rho_table);
    Eigen::MatrixXd projected = dg_nearest_corr_matrix(raw);
    Eigen::LLT<Eigen::MatrixXd> llt(projected);
    Eigen::MatrixXd L = (llt.info() == Eigen::Success)
      ? Eigen::MatrixXd(llt.matrixL())
      : Eigen::MatrixXd::Identity(N_bits, N_bits); // pathological fallback: treat as uncorrelated
    boost::random::mt19937 rng(ran_seed + N_barcodes);
    const int chunk = 50000;
    for (int done = 0; done < count; done += chunk) {
      int  n   = std::min(chunk, count - done);
      Vint rch = simulate_barcode_spots_DG(-1, n, thresholds, L, correction_table, cb.barcodes, N_bits, rng);
      for (int j = 0; j < 2 * N_barcodes; ++j) {out[j] += rch[j];}
    }
    return out;
  }

DGStepResult dg_simulation_step(
    const ST_data&          STdata,
    const FlipRates&        fr,
    int                     N_cells,
    double                  blank_weight,
    bool                    maintain_gene_identity,
    int                     ran_seed,
    int                     n_forks,
    boost::random::mt19937& rng,
    double                  k_empty = 0.0, // number of empty spots in the run; 0 simulates none
    bool                    fitted_tc = false,   // fitted true counts: iterate each gene's true rate until its simulated count matches its observed count
    int                     n_tc_iter = 3,       // ... number of updates (each costs one more simulation)
    bool                    cp_objective = false // msle weighted and normalised as in mQC(): gene weight 1, blank weight as given, divided by the sum of weights
  ) {
    // FLAGGED FOR REVIEW
    const Codebook& cb       = STdata.cb;
    int             N_genes  = cb.genes.size();
    int             N_blanks = cb.blanks.size();
    int             N_bc     = cb.barcodes.size();
   
    // 0. Empty spots first: the number in the run, scaled to the number of simulated cells. Those corrected
    //    to a barcode are its background spots.
    Vint bg_counts; // read counts, then corrected counts
    if (k_empty > 0.0) {
      double total_count = 0.0, total_rate = 0.0;
      for (int i = 0; i < N_bc; ++i) {total_count += static_cast<double>(STdata.bc_counts[i]); total_rate += STdata.bc_rates[i];}
      double N_run   = total_rate > 0.0 ? total_count / total_rate : static_cast<double>(N_cells); // cells in the run
      double n_sites = k_empty * static_cast<double>(N_cells) / std::max(1.0, N_run);
      int    n_empty = static_cast<int>(std::round(std::min(n_sites, 1.0e8)));                     // capped, to bound the cost of a step
      bg_counts = simulate_empty_sites_DG(n_empty, fr, STdata.correction_table, cb, ran_seed);
    }
    bool bg = !bg_counts.empty();
    Vint bg_corrected;
    if (bg) {bg_corrected.assign(bg_counts.begin() + N_bc, bg_counts.end());}
   
    // 1. Draw this step's true counts (from observed rates less the background just simulated) and simulate/decode spots
    Vint    true_counts;
    SpotSim sim;
    if (!fitted_tc) {
      true_counts = dg_draw_true_counts(STdata, fr, N_cells, rng, bg ? &bg_corrected : nullptr);
      sim         = make_SpotSim_DG(true_counts, cb, fr, STdata.correction_table, ran_seed, n_forks);
    } else {
      /*
       * Fitted true counts, by iteration (the DG counterpart of mQC()'s fitted true counts; there the true counts
       * are solved for from the analytic matrix of decoding probabilities, which this method does not have).
       * Start from the scaled true rates. Simulate; for each gene, the hits it needs are its observed count less
       * the background and the misreads of other genes simulated on its barcode; rescale its true rate by hits
       * needed over hits simulated, or set it to zero if misreads and background already cover its observed count.
       * Repeat. Every pass draws true counts and spots from the same random streams (a copy of the generator's
       * state, and the same spot seed), so that successive passes differ through the rates alone and the
       * iteration is not chasing its own sampling noise. The last pass is the one scored.
       */
      Vdbl kernel(N_bc, 0.0), kernel_used(N_bc, 0.0);
      boost::random::mt19937 rng_start = rng;
      for (int it = 0; it <= n_tc_iter; ++it) {
        boost::random::mt19937 rng_it = rng_start;
        true_counts = dg_draw_true_counts(STdata, fr, N_cells, rng_it, bg ? &bg_corrected : nullptr, it == 0 ? nullptr : &kernel, &kernel_used);
        sim         = make_SpotSim_DG(true_counts, cb, fr, STdata.correction_table, ran_seed, n_forks);
        if (it == n_tc_iter) {rng = rng_it; break;}
        for (int idx : cb.genes) {
          double obs    = STdata.bc_rates[idx] * N_cells;
          double hits   = static_cast<double>(sim.hit_counts[idx]);
          double false_ = static_cast<double>(sim.corrected_counts[idx]) - hits + (bg ? static_cast<double>(bg_corrected[idx]) : 0.0);
          double need   = obs - false_;
          if (need <= 0.0)     {kernel[idx] = 0.0;}
          else if (hits > 0.0) {kernel[idx] = kernel_used[idx] * need / hits;}
          else                 {kernel[idx] = need / static_cast<double>(N_cells);} // no hits simulated: restart from the rate which would give the hits needed with no loss
        }
      }
    }
    if (bg) {
      for (int i = 0; i < N_bc; ++i) {
        sim.read_counts[i]      += bg_counts[i];
        sim.corrected_counts[i] += bg_corrected[i];
      }
    }
   
    // 2. PPV per gene (hit / corrected; NaN when corrected == 0)
    Vdbl PPV_genes(N_genes, std::numeric_limits<double>::quiet_NaN());
    for (int g = 0; g < N_genes; ++g) {
      int idx = cb.genes[g];
      if (sim.corrected_counts[idx] > 0) {
        PPV_genes[g] = static_cast<double>(sim.hit_counts[idx]) / static_cast<double>(sim.corrected_counts[idx]);
      }
    }
    
    // 3. Sorted-count comparison (observed vs. simulated corrected counts), weighted msle --
    // drives the MCMCSA acceptance criterion (sim_msle); the sorted arrays themselves aren't kept.
    Vdbl obs_counts_genes(N_genes), obs_counts_blanks(N_blanks);
    for (int g = 0; g < N_genes;  ++g) {obs_counts_genes[g]  = STdata.bc_rates[cb.genes[g]]  * N_cells;}
    for (int b = 0; b < N_blanks; ++b) {obs_counts_blanks[b] = STdata.bc_rates[cb.blanks[b]] * N_cells;}
    Vint obs_gene_order(N_genes), obs_blank_order(N_blanks);
    for (int g = 0; g < N_genes;  ++g) {obs_gene_order[g]  = g;}
    for (int b = 0; b < N_blanks; ++b) {obs_blank_order[b] = b;}
    std::sort(obs_gene_order.begin(),  obs_gene_order.end(),  [&](int a, int b){return obs_counts_genes[a]  > obs_counts_genes[b];});
    std::sort(obs_blank_order.begin(), obs_blank_order.end(), [&](int a, int b){return obs_counts_blanks[a] > obs_counts_blanks[b];});
   
    Vdbl sim_counts_genes(N_genes), sim_counts_blanks(N_blanks);
    for (int g = 0; g < N_genes;  ++g) {sim_counts_genes[g]  = static_cast<double>(sim.corrected_counts[cb.genes[g]]);}
    for (int b = 0; b < N_blanks; ++b) {sim_counts_blanks[b] = static_cast<double>(sim.corrected_counts[cb.blanks[b]]);}
    
    Vdbl counts_sorted(N_genes + N_blanks), obs_counts_sorted(N_genes + N_blanks);
    for (int g = 0; g < N_genes;  ++g) {obs_counts_sorted[g]           = obs_counts_genes[obs_gene_order[g]];}
    for (int b = 0; b < N_blanks; ++b) {obs_counts_sorted[N_genes + b] = obs_counts_blanks[obs_blank_order[b]];}
   
    if (maintain_gene_identity) {
      for (int g = 0; g < N_genes;  ++g) {counts_sorted[g]           = sim_counts_genes[obs_gene_order[g]];}
      for (int b = 0; b < N_blanks; ++b) {counts_sorted[N_genes + b] = sim_counts_blanks[obs_blank_order[b]];}
    } else {
      Vint sim_gene_order(N_genes), sim_blank_order(N_blanks);
      for (int g = 0; g < N_genes;  ++g) {sim_gene_order[g]  = g;}
      for (int b = 0; b < N_blanks; ++b) {sim_blank_order[b] = b;}
      std::sort(sim_gene_order.begin(),  sim_gene_order.end(),  [&](int a, int b){return sim_counts_genes[a]  > sim_counts_genes[b];});
      std::sort(sim_blank_order.begin(), sim_blank_order.end(), [&](int a, int b){return sim_counts_blanks[a] > sim_counts_blanks[b];});
      for (int g = 0; g < N_genes;  ++g) {counts_sorted[g]           = sim_counts_genes[sim_gene_order[g]];}
      for (int b = 0; b < N_blanks; ++b) {counts_sorted[N_genes + b] = sim_counts_blanks[sim_blank_order[b]];}
    }
   
    double gene_weight = cp_objective ? 1.0 : 1.0 + (static_cast<double>(N_blanks) / static_cast<double>(N_genes)) * (1.0 - blank_weight);
    double sim_msle = 0.0;
    for (int i = 0; i < N_genes + N_blanks; ++i) {
      double w   = i < N_genes ? gene_weight : blank_weight;
      double le  = std::log((counts_sorted[i] + 1.0) / (obs_counts_sorted[i] + 1.0)); // log(A) - log(B) = log(A/B)
      double sle = std::pow(le, 2.0);
      
      sim_msle  += sle * w;
    }
    sim_msle /= cp_objective ? (static_cast<double>(N_genes) + blank_weight * static_cast<double>(N_blanks)) : static_cast<double>(N_genes + N_blanks);
   
    DGStepResult out;
    out.sim_msle          = sim_msle;
    out.PPV_genes        = PPV_genes;
    out.read_counts      = Vdbl(sim.read_counts.begin(), sim.read_counts.end());
    out.corrected_counts = Vdbl(sim.corrected_counts.begin(), sim.corrected_counts.end());
    out.hit_counts       = Vdbl(sim.hit_counts.begin(), sim.hit_counts.end());
    out.background_counts.assign(N_bc, 0.0);
    if (bg) {for (int i = 0; i < N_bc; ++i) {out.background_counts[i] = static_cast<double>(bg_corrected[i]);}}
    out.true_counts = Vdbl(true_counts.begin(), true_counts.end());
    return out;
  }

// Draw k distinct indices from {0,...,n-1} without replacement.
Vint dg_sample_without_replacement(
    int                     n,
    int                     k,
    boost::random::mt19937& rng
  ) {
    Vint idx(n);
    for (int i = 0; i < n; ++i) {idx[i] = i;}
    int k_use = std::max(0, std::min(k, n));
    for (int i = 0; i < k_use; ++i) {
      int j = boost::random::uniform_int_distribution<int>(i, n - 1)(rng);
      std::swap(idx[i], idx[j]);
    }
    idx.resize(k_use);
    return idx;
   
    /*
     * Partial Fisher-Yates via the caller's boost::random::mt19937, so the whole MCMCSA walk's
     * reproducibility is controlled by mQC_DG()'s own `seed` argument, not R's set.seed() -- matching
     * dg_draw_true_counts()'s rng threading and this file's general boost::random convention. Only
     * ever called from the parent process (the outer MCMCSA loop in mQC_DG(), never from inside
     * make_SpotSim_DG()'s forked children).
     */
  }

// Full MCMCSA objective.
double dg_penalized_msle(
    double                base_msle,
    const FlipRates&      fr,
    const FlipRatePriors& fr_priors,
    const Weights&        w,
    const Codebook&       cb,
    int                   max_fs_bc
  ) {
    double msle = base_msle;
    if (w.prior > 0.0 || w.dispersion > 0.0) {
      msle += fr_prior_penalty(fr, fr_priors, w.prior, w.dispersion, false, nullptr);
      // ^ ... shared with the objective function in mQC
    }
    if (w.feasibility > 0.0) {
      msle += w.feasibility * dg_feasibility_penalty(fr, cb, false, max_fs_bc);
      // ^ ... also shared with the objective function in mQC
    }
    return msle;
    // ^ ... dg_simulation_step()'s sim_msle, plus mQC_DG()'s optional prior/dispersion and feasibility penalty
    // terms (each only added when its weight is > 0)
   
    /*
     * Why a feasibility penalty here, when what the DG method simulates is always feasible:
     *
     * Every simulation is run from a valid correlation structure, because each barcode's raw
     * Gaussian correlation matrix is projected to the nearest valid (PSD) one before spots are
     * drawn (dg_nearest_corr_matrix()). But the parameters the MCMCSA walk moves over, and the
     * ones mQC_DG() reports, are the unprojected corr1/corr0. Without this penalty the walk can
     * drift to correlations which are silently altered by the projection before every simulation,
     * so that the reported correlations are not the ones that produced the fit. The penalty
     * (dg_feasibility_penalty(): the mean squared gap between the correlations asked for and the
     * closest ones any valid matrices could deliver) keeps the reported values close to ones which
     * can be simulated. It is zero exactly when the projection has nothing to do.
     *
     * In mQC()'s analytic objective the same term plays a different role. The conditional
     * probability model is a valid distribution for any corr1/corr0 in (-1, 1) (a product of
     * conditional flip probabilities, see TR()), so nothing there needs to be made feasible; the
     * penalty only keeps that fit where the DG method could realize the correlations between reads
     * which its corr1/corr0 imply.
     */
  }

// C++ engine behind misread.qc.DG(): fits FlipRates via Markov Chain Monte Carlo Simulated Annealing over dichotomized Gaussians.
// One evaluation of the DG method's data term (and the simulated counts behind it) at given parameters: the
// quantity the MCMCSA walk of mQC_DG() compares between its current and proposed points, without the walk.
// For measuring simulation noise, the effect of a proposal of a given size, and profiles over single parameters.
// [[Rcpp::export]]
List mQC_DG_objective_at(
    const std::vector<double>& FR,          // rate10, rate01, corr1, corr0, as in mQC_DG()'s fliprates
    NumericMatrix bc_counts,
    IntegerMatrix codebook,
    int           maxHam,
    int           n_forks,
    int           N_cells,
    double        k_empty,                  // number of empty spots in the run (0 for none)
    double        blank_weight,
    bool          fitted_true_counts,
    int           n_true_count_iter,
    bool          cp_objective,
    int           sim_seed,                 // seed of the spot simulation
    unsigned int  rng_seed                  // seed of the generator behind the draw of true counts
  ) {
    VerboseGuard verbose_guard(false);
    ST_data STdata = load_STdata(bc_counts, codebook, 0, maxHam, false);
    STdata.n_forks = n_forks;
    FlipRates fr = pack_fr(FR, STdata.cb.N_bits);
    boost::random::mt19937 rng(rng_seed);
    DGStepResult r = dg_simulation_step(STdata, fr, N_cells, blank_weight, true, sim_seed, n_forks, rng, k_empty, fitted_true_counts, n_true_count_iter, cp_objective);
    return List::create(
      _["msle_data"]  = r.sim_msle,
      _["corrected"]  = NumericVector(r.corrected_counts.begin(), r.corrected_counts.end()),
      _["hits"]       = NumericVector(r.hit_counts.begin(), r.hit_counts.end()),
      _["background"] = NumericVector(r.background_counts.begin(), r.background_counts.end()),
      _["true"]       = NumericVector(r.true_counts.begin(), r.true_counts.end()),
      _["observed"]   = NumericVector(STdata.bc_rates.begin(), STdata.bc_rates.end()) * static_cast<double>(N_cells)
    );
  }

// [[Rcpp::export]]
List mQC_DG(
    NumericMatrix bc_counts,
    IntegerMatrix codebook,
    int           maxHam,
    int           resamples,
    int           burnin,
    int           FR_search,
    double        max_step_size,
    int           min_step_size_divider,
    double        max_temperature,
    double        min_temperature_scale,
    int           n_tracker_updates,
    int           n_forks,
    int           N_cells,
    List          fliprate_priors        = List(),
    List          weights                = List(),
    int           max_fs_bc              = 40,
    int           max_calls_per_step     = 0,
    unsigned int  seed                   = 726354819,
    bool          verbose                = true,
    bool          empty_sites            = false, // Model background: empty spots, simulated as dichotomized Gaussians from the zero word; adds one parameter to the walk, the number of empty spots
    List          control                = List() // optional switches (see misread.qc.DG()'s @param control): fitted_true_counts, n_true_count_iter, cp_objective
  ) {
   
    // Set console output for the duration of this call
    VerboseGuard verbose_guard(verbose);
   
    // Load data. 
    // ... max_flips (3rd arg) is never read anywhere on the DG/MCMCSA path below
    ST_data STdata = load_STdata(bc_counts, codebook, 0, maxHam, verbose);
    STdata.n_forks = n_forks;
    FlipRatePriors fr_priors = pack_fr_priors(fliprate_priors);
    Weights        w         = pack_weights(weights);
    bool ctl_fitted_tc = control.containsElementNamed("fitted_true_counts") ? as<bool>(control["fitted_true_counts"]) : false;
    int  ctl_n_tc_iter = control.containsElementNamed("n_true_count_iter")  ? as<int>(control["n_true_count_iter"])   : 3;
    bool ctl_cp_obj    = control.containsElementNamed("cp_objective")       ? as<bool>(control["cp_objective"])       : false;
    bool   ctl_shared_seed   = control.containsElementNamed("shared_seed")        ? as<bool>(control["shared_seed"])          : false; // re-simulate the current point on each proposal's seeds
    bool   ctl_noise_temp    = control.containsElementNamed("noise_temperature")  ? as<bool>(control["noise_temperature"])    : false; // temperatures as multiples of the measured simulation noise
    double ctl_temp_start    = control.containsElementNamed("temp_start_mult")    ? as<double>(control["temp_start_mult"])    : 5.0;
    double ctl_temp_end      = control.containsElementNamed("temp_end_mult")      ? as<double>(control["temp_end_mult"])      : 0.5;
    double ctl_burnin_T_end  = control.containsElementNamed("burnin_temp_end")    ? as<double>(control["burnin_temp_end"])    : NA_REAL; // absolute temperature at the end of burn-in (in place of temp_end_mult times the noise)
    bool   ctl_resample_prior= control.containsElementNamed("resample_temp_prior")? as<bool>(control["resample_temp_prior"])  : false;   // resampling held at 2 * prior weight / number of parameters
    bool   ctl_log_ramp      = control.containsElementNamed("temp_log_ramp")      ? as<bool>(control["temp_log_ramp"])        : false;   // temperatures fall geometrically within a phase, not linearly
    double ctl_move_frac     = control.containsElementNamed("move_fraction")      ? as<double>(control["move_fraction"])      : NA_REAL; // fraction of bits and of bit pairs proposed at every step (in place of the rising schedule)
    bool   ctl_hold_means    = control.containsElementNamed("hold_burnin_means")  ? as<bool>(control["hold_burnin_means"])    : true;    // false: burn-in may move the mean flip rates the search found
    int    ctl_adapt_every   = control.containsElementNamed("adapt_every")        ? as<int>(control["adapt_every"])           : 0;       // steps between acceptance-rate checks; 0: checked at the progress reports
    int    ctl_n_noise       = control.containsElementNamed("n_noise_sims")       ? as<int>(control["n_noise_sims"])          : 10;
    bool   ctl_adapt_temp    = control.containsElementNamed("adapt_temperature")  ? as<bool>(control["adapt_temperature"])    : true;  // false: the acceptance-rate check changes step sizes only
    bool   ctl_burnin_search = control.containsElementNamed("burnin_from_search") ? as<bool>(control["burnin_from_search"])   : false; // burn-in starts from the search's end point (correlations zeroed), not a fresh prior draw
    bool   ctl_count_rej     = control.containsElementNamed("count_rejections")   ? as<bool>(control["count_rejections"])     : false; // resampling records the current point again whenever a proposal is rejected
    double ctl_bg_step       = control.containsElementNamed("bg_step_factor")     ? as<double>(control["bg_step_factor"])     : 10.0;  // step of the log number of empty spots, as a multiple of the flip-rate step
   
    // Extract key consants
    int N_bits     = STdata.cb.N_bits;
    int N_genes    = STdata.cb.genes.size();
    int N_blanks   = STdata.cb.blanks.size();
    int corr_free  = N_bits * (N_bits - 1) / 2;
    int n_params   = 2*N_bits + 2*corr_free;
    int N_barcodes = STdata.cb.barcodes.size();
    int n_steps    = FR_search + burnin + resamples;
    int resample_window_start = FR_search + burnin; // 1-indexed step count at which the window begins
    
    // Check codebook
    if (N_genes == 0 || N_blanks == 0) {Rcpp::stop("Codebook must contain at least one gene and one blank barcode.");}
   
    // Set up annealing schedule
    double min_step_size         = max_step_size / min_step_size_divider;
    double min_temperature       = max_temperature / (min_step_size_divider / min_temperature_scale);
    Vdbl   step_size_schedule    = build_annealing_schedule(    max_step_size,   min_step_size,   FR_search, burnin, resamples);
    Vdbl   temperature_schedule  = build_annealing_schedule(    max_temperature, min_temperature, FR_search, burnin, resamples);
    Vdbl   blank_weight_schedule = build_annealing_schedule(    w.max_blank,     w.min_blank,     FR_search, burnin, resamples);
    Vint   n_retained_bits       = build_annealing_schedule_int(N_bits - 1,      0,               FR_search, burnin, resamples);
    Vint   n_retained_corrs      = build_annealing_schedule_int(corr_free - 1,   0,               FR_search, burnin, resamples);
    if (!std::isnan(ctl_move_frac) && ctl_move_frac > 0.0 && ctl_move_frac <= 1.0) {
      // A fixed share of the parameters is proposed at every step. Under the default schedule the number proposed
      // rises to all of them as the walk cools, so that its largest moves are asked of it when they are hardest
      // to accept; a walk proposing all of d parameters at once needs steps of the order of 1/sqrt(d).
      int keep_bits  = N_bits    - std::max(1, static_cast<int>(std::lround(ctl_move_frac * N_bits)));
      int keep_corrs = corr_free - std::max(1, static_cast<int>(std::lround(ctl_move_frac * corr_free)));
      std::fill(n_retained_bits.begin(),  n_retained_bits.end(),  keep_bits);
      std::fill(n_retained_corrs.begin(), n_retained_corrs.end(), keep_corrs);
    }
   
    // Setup containers to track across entire walk
    NumericVector msle(n_steps);
    NumericVector msle_data(n_steps); // the data term alone (the simulated msle, without the prior, dispersion and feasibility penalties)
    NumericMatrix PPV_genes_mat(n_steps, N_genes);
    Vdbl stip_rate10_hist(n_steps, NA_REAL), stip_rate01_hist(n_steps, NA_REAL);
    Vint records(n_steps, 1);
   
    // Setup containers to track across resamples: 
    // ... Per-barcode read/corrected/hit counts, kept only for accepted steps in the post-burn-in
    //     resamples window and never themselves sent to R -- collapsed into the small erctc_plus matrix
    //     (N_barcodes x 7) once the walk finishes, so the only large structure ever built here stays
    //     internal to C++.
    std::vector<Vdbl> resample_read, resample_corrected, resample_hit;
    resample_read.reserve(resamples + 1);
    resample_corrected.reserve(resamples + 1);
    resample_hit.reserve(resamples + 1);
    // ... Per-bit/per-pair flip-rate and correlation state, same resamples window, collapsed to a single
    //     "fliprates" vector (median per parameter) once the walk finishes -- misread.qc.DG()'s analogue
    //     of misread.qc()'s own point-estimate fliprates vector, same length/layout (2*N_bits rates then
    //     2*corr_free correlations), just a posterior median across the chain instead of an L-BFGS optimum.
    std::vector<Vdbl> resample_background; // per-barcode background counts, same window
    Vdbl              resample_k_empty;    // number of empty spots, same window
    Vdbl              k_empty_hist(n_steps, NA_REAL);
    std::vector<Vdbl> resample_rate10, resample_rate01, resample_corr1, resample_corr0;
    resample_rate10.reserve(resamples + 1);
    resample_rate01.reserve(resamples + 1);
    resample_corr1.reserve(resamples + 1);
    resample_corr0.reserve(resamples + 1);
   
    // Set up RNG
    boost::random::mt19937 rng(seed);
    boost::random::normal_distribution<double>            std_normal(0.0, 1.0);
    boost::random::uniform_01<double>                     unif01;
    boost::random::uniform_int_distribution<unsigned int> seed_draw;
    auto fresh_seed = [&rng, &seed_draw]() {return seed_draw(rng);};
    auto round3     = [](double x) {return std::round(x * 1000.0) / 1000.0;}; // 3 decimals, for Rcout only
    
    // Per-pair proposal-step-size tiering: 
    // ... tightly-pinned prior tiers (small sdcorr_pairs) get smaller per-step Gaussian proposals
    Vdbl corr_step_scale(corr_free, 1.0);
    if (!fr_priors.sdcorr_pairs.empty() && fr_priors.sdcorr > 0.0) {
      for (int k = 0; k < corr_free; ++k) {corr_step_scale[k] = fr_priors.sdcorr_pairs[k] / fr_priors.sdcorr;}
    }
    // ... pairs whose prior sd is zero or less are held fixed at expectedcorr, as in mQC(): drawn there by
    //     draw_random_fr(), never proposed a move, and left out of the prior penalty by fr_prior_penalty().
    std::vector<bool> corr_fixed(corr_free, false);
    int n_corr_fixed = 0;
    for (int k = 0; k < corr_free; ++k) {
      if (corr_is_fixed(fr_priors, k)) {corr_fixed[k] = true; corr_step_scale[k] = 0.0; ++n_corr_fixed;}
    }
    if (n_corr_fixed > 0) {
      ff_out() << "Fixed correlations: " << n_corr_fixed << " of " << corr_free << " bit pairs held at " << fr_priors.expectedcorr << " (prior sd zero)" << std::endl;
    }
    
    // Draw initial flip rates and bit-flip correlations from priors
    Vdbl      FR_current = draw_random_fr(STdata, fr_priors, fresh_seed());
    FlipRates fr_current = pack_fr(FR_current, N_bits);
   
    // Number of empty spots, when modeled: walked on the log scale, k_empty = bg_scale * exp(x_bg), with
    // bg_scale the total observed corrected count (as in mQC()). It has no prior. It starts where, under the
    // conditional probability model at the starting flip rates, background accounts for half of the observed
    // blank counts (see mQC()), and its proposal step is bg_step_factor times the flip-rate step.
    const double x_bg_bound     = 30.0;
    const double bg_step_factor = ctl_bg_step;
    double       bg_scale       = std::max(1.0, static_cast<double>(std::accumulate(STdata.bc_counts.begin(), STdata.bc_counts.end(), 0LL)));
    double       x_bg_current   = 0.0;
    if (empty_sites) {
      Vdbl A0, R0;
      empty_site_rates(fr_current, STdata.cb.barcodes, STdata.correction_table_inverted, N_bits, A0, R0);
      double obs_blank = 0.0, a0_blank = 0.0;
      for (int i : STdata.cb.blanks) {obs_blank += static_cast<double>(STdata.bc_counts[i]); a0_blank += A0[i];}
      if (obs_blank > 0.0 && a0_blank > 0.0) {x_bg_current = std::log(0.5 * obs_blank / a0_blank / bg_scale);}
      x_bg_current = std::max(-x_bg_bound + 1.0, std::min(x_bg_bound - 1.0, x_bg_current));
    }
    auto k_empty_of = [&](double x_bg) {return empty_sites ? bg_scale * std::exp(x_bg) : 0.0;};
    ff_out() << "Background from empty sites: " << (empty_sites ? "modeled (one more parameter, the number of empty sites)" : "not modeled") << std::endl;
   
    // Run initial simulation (first step of MCMC walk)
    ff_out() << "\n\nRunning initial simulation with structured-prior-drawn flip rates and correlations" << std::endl;
    DGStepResult init_result      = dg_simulation_step(STdata, fr_current, N_cells, w.max_blank, false, (int)fresh_seed(), n_forks, rng, k_empty_of(x_bg_current), ctl_fitted_tc, ctl_n_tc_iter, ctl_cp_obj);
    double       sim_msle_current = dg_penalized_msle(init_result.sim_msle, fr_current, fr_priors, w, STdata.cb, max_fs_bc);
    ff_out() << "\nInitial msle: " << round3(sim_msle_current) << std::endl;
   
    // Temperatures in units of simulation noise (control$noise_temperature): the standard deviation of the data
    // term over repeated simulations at one point is measured, once for the flip-rate search (rank-matched
    // counts) and once at the start of burn-in (gene-matched counts), and each phase's temperatures run from
    // temp_start_mult to temp_end_mult times it. Absolute temperatures mean nothing without reference to the
    // size of the objective and of its noise.
    NumericVector noise_sd_out = NumericVector::create(NA_REAL, NA_REAL);
    auto measure_noise = [&](const FlipRates& fr_at, double x_bg_at, bool identity, double blank_w) {
      Vdbl v; v.reserve(ctl_n_noise);
      for (int i = 0; i < ctl_n_noise; ++i) {
        boost::random::mt19937 r_i(fresh_seed());
        v.push_back(dg_simulation_step(STdata, fr_at, N_cells, blank_w, identity, (int)fresh_seed(), n_forks, r_i, k_empty_of(x_bg_at), ctl_fitted_tc, ctl_n_tc_iter, ctl_cp_obj).sim_msle);
      }
      double m = 0.0; for (double x : v) {m += x;} m /= static_cast<double>(v.size());
      double ss = 0.0; for (double x : v) {ss += (x - m) * (x - m);}
      return std::sqrt(ss / std::max(1.0, static_cast<double>(v.size()) - 1.0));
    };
    // Why two temperatures after the search (control$burnin_temp_end, control$resample_temp_prior): a walk held
    // at temperature T over n parameters does not sit at the minimum of the penalized objective but above it, by
    // about T/2 for every direction the objective curves in. The prior penalty is prior_weight * mean(z^2) over
    // the n parameters (z the distance from the prior mean in prior sds), so a parameter the data say nothing
    // about is spread by the walk to a variance of n*T / (2*prior_weight) in z. Burn-in therefore cools to a
    // temperature small enough for the walk to end near the minimum (a point estimate, as in misread.qc()), and
    // resampling is held at T = 2*prior_weight/n, the one temperature at which that spread equals the prior's own
    // (variance 1 in z), so that the spread of the resamples is the prior where the data are silent and narrower
    // where they are not.
    auto set_phase_temperatures = [&](int from, int ramp_len, int hold_len, double sd, bool after_search) {
      double T0 = ctl_temp_start * sd, T1 = ctl_temp_end * sd;
      if (after_search && !std::isnan(ctl_burnin_T_end) && ctl_burnin_T_end > 0.0) {T1 = ctl_burnin_T_end;}
      double T_hold = T1;
      if (after_search && ctl_resample_prior && w.prior > 0.0) {T_hold = 2.0 * w.prior / static_cast<double>(2*N_bits + 2*corr_free);}
      for (int i = 0; i < ramp_len; ++i) {
        double f = ramp_len > 1 ? static_cast<double>(i) / static_cast<double>(ramp_len - 1) : 1.0;
        temperature_schedule[from + i] = ctl_log_ramp ? T0 * std::pow(T1 / T0, f) : T0 + (T1 - T0) * f;
      }
      for (int i = 0; i < hold_len; ++i) {temperature_schedule[from + ramp_len + i] = T_hold;}
    };
    if (ctl_noise_temp && ctl_n_noise > 1) {
      double sd = measure_noise(fr_current, x_bg_current, false, w.max_blank);
      noise_sd_out[0] = sd;
      if (FR_search > 0) {set_phase_temperatures(0, FR_search, 0, sd, false);}
      ff_out() << "Simulation noise of the data term (search phase): sd " << sd << "; temperature from " << ctl_temp_start * sd << " to " << ctl_temp_end * sd << std::endl;
    }
   
    // Set up for walk
    ff_out() << "\n\nRunning Markov chain steps: \n\nRunning initial steps ..." << std::endl;
    int          step = 0, ctr = 0, last_step = 0, last_ctr = 0; // Initialize counters
    double       last_acceptance        = NA_REAL;                // acceptance rate at the most recent check
    int          attempts_this_step     = 0;                     // resets whenever step advances; see max_calls_per_step above
    bool         maintain_gene_identity = false;                 // see below
    double       rate10_mean            = NA_REAL; 
    double       rate01_mean            = NA_REAL;
    const double FR_sample_fraction     = 0.8;                   // last 20% of the flip-rate search window feeds the burn-in reset means
    int          FR_sample_start        = static_cast<int>(FR_search * FR_sample_fraction);
    Vint         progress_tracker       = Vint();
    { // ... set up progress tracker
      Vdbl pt = lin_seq(1.0, static_cast<double>(n_steps), n_tracker_updates + 1);
      for (double p : pt) {progress_tracker.push_back(static_cast<int>(std::round(p)));}
      progress_tracker.back() = n_steps;
    }
    
    /*
     * maintain_gene_identity (dg_simulation_step()'s flag) controls how simulated and observed
     * per-barcode counts get paired off before the weighted msle is computed:
     *   false -> both sides are sorted descending independently, and the i-th largest simulated
     *            count is compared to the i-th largest observed count regardless of gene identity
     *            (a loose, distribution-shape-only comparison).
     *   true  -> the observed descending rank order is applied to both sides, so a gene's
     *            simulated count is compared only against that same gene's observed count
     *            (a strict, gene-matched comparison).
     * It starts false for the initial simulation and throughout the flip-rate search below, then
     * flips to true (just below, once) when the walk exits FR_search and enters burn-in, so the
     * loose shape-only objective is used to find reasonable flip rates quickly, while the stricter
     * gene-matched objective is used once burn-in/resampling need faithful per-gene fits.
     */
   
    // Steps at which the acceptance rate is checked and the proposal size adjusted, when control$adapt_every is
    // set: n_steps / adapt_every + 1 points evenly spaced from the first step to the last (so about every adapt_every
    // steps), as the progress reports are spaced, and independent of how many progress reports are asked for.
    Vint adapt_tracker = Vint();
    if (ctl_adapt_every > 0) {
      int n_adapt = n_steps / ctl_adapt_every + 1;
      Vdbl pt = lin_seq(1.0, static_cast<double>(n_steps), n_adapt);
      for (double p : pt) {adapt_tracker.push_back(static_cast<int>(std::round(p)));}
      adapt_tracker.back() = n_steps;
    }
   
    // MCMC walk
    while (step < n_steps) {
     
      // Advance counters
      ctr++;
      attempts_this_step++;
     
      // Draw new flip rates and bit-flip correlations for this step
      Vdbl rate10_next(N_bits), rate01_next(N_bits);
      for (int i = 0; i < N_bits; ++i) {
        rate10_next[i] = fr_current.rate10[i] + std_normal(rng) * step_size_schedule[step];
        rate01_next[i] = fr_current.rate01[i] + std_normal(rng) * step_size_schedule[step];
      }
      Vdbl corr1_next(corr_free), corr0_next(corr_free);
      for (int k = 0; k < corr_free; ++k) {
        double sd = step_size_schedule[step] * corr_step_scale[k];
        corr1_next[k] = fr_current.corr1[k] + std_normal(rng) * sd;
        corr0_next[k] = fr_current.corr0[k] + std_normal(rng) * sd;
      }
     
      // Stochastic pruning: retain current values at a randomly chosen subset of bits/pairs
      Vint retained_bits  = dg_sample_without_replacement(N_bits, n_retained_bits[step], rng);
      Vint retained_corrs = dg_sample_without_replacement(corr_free, n_retained_corrs[step], rng);
      for (int i : retained_bits) {rate10_next[i] = fr_current.rate10[i]; rate01_next[i] = fr_current.rate01[i];}
      for (int k : retained_corrs) {corr1_next[k] = fr_current.corr1[k]; corr0_next[k] = fr_current.corr0[k];}
      for (int k = 0; k < corr_free; ++k) {
        if (corr_fixed[k]) {corr1_next[k] = fr_priors.expectedcorr; corr0_next[k] = fr_priors.expectedcorr;}
      }
     
      // Check walk stage
      bool in_burnin = step > FR_search && step <= resample_window_start;
      bool have_means = !std::isnan(rate10_mean) && !std::isnan(rate01_mean);
     
      // Hold fr means constant, if burn-in stage
      if (in_burnin && have_means && ctl_hold_means) {
        double m10 = dg_mean(rate10_next);
        double m01 = dg_mean(rate01_next);
        for (int i = 0; i < N_bits; ++i) {
          rate10_next[i] += rate10_mean - m10;
          rate01_next[i] += rate01_mean - m01;
        }
      }
      
      // Enforce bounds
      for (int i = 0; i < N_bits; ++i) {
        if (rate10_next[i] < 0.0 || rate10_next[i] > 1.0) {rate10_next[i] = fr_current.rate10[i];}
        if (rate01_next[i] < 0.0 || rate01_next[i] > 1.0) {rate01_next[i] = fr_current.rate01[i];}
      }
      for (int k = 0; k < corr_free; ++k) {
        if (corr1_next[k] < -1.0 || corr1_next[k] > 1.0) {corr1_next[k] = fr_current.corr1[k];}
        if (corr0_next[k] < -1.0 || corr0_next[k] > 1.0) {corr0_next[k] = fr_current.corr0[k];}
      }
     
      // Propose a new number of empty spots, on the log scale (drawn only when empty spots are modeled, so
      // that the walk without them is unchanged)
      double x_bg_next = x_bg_current;
      if (empty_sites) {
        x_bg_next = x_bg_current + std_normal(rng) * step_size_schedule[step] * bg_step_factor;
        if (x_bg_next < -x_bg_bound || x_bg_next > x_bg_bound) {x_bg_next = x_bg_current;}
      }
     
      // Build fr_next directly from the proposal vectors above
      FlipRates fr_next;
      fr_next.rate10 = std::move(rate10_next);
      fr_next.rate01 = std::move(rate01_next);
      fr_next.corr1  = std::move(corr1_next);
      fr_next.corr0  = std::move(corr0_next);
     
      // Run simulation with these flip rates
      // With control$shared_seed, the current point is simulated again on the very seeds the proposal is simulated
      // on, so that the two differ through their parameters and not through their random draws; the comparison
      // is then between two fresh values, never against a value the current point was lucky to get some steps ago.
      DGStepResult result;
      double       sim_msle_ref = sim_msle_current;
      if (ctl_shared_seed) {
        int          s_spots = (int)fresh_seed();
        unsigned int s_draw  = fresh_seed();
        boost::random::mt19937 r_cur(s_draw), r_next(s_draw);
        DGStepResult cur = dg_simulation_step(
          STdata, fr_current, N_cells, blank_weight_schedule[step], maintain_gene_identity, s_spots, n_forks, r_cur,
          k_empty_of(x_bg_current), ctl_fitted_tc, ctl_n_tc_iter, ctl_cp_obj
        );
        sim_msle_ref = dg_penalized_msle(cur.sim_msle, fr_current, fr_priors, w, STdata.cb, max_fs_bc);
        result = dg_simulation_step(
          STdata, fr_next, N_cells, blank_weight_schedule[step], maintain_gene_identity, s_spots, n_forks, r_next,
          k_empty_of(x_bg_next), ctl_fitted_tc, ctl_n_tc_iter, ctl_cp_obj
        );
      } else {
        result = dg_simulation_step(
          STdata, fr_next, N_cells, blank_weight_schedule[step], maintain_gene_identity, (int)fresh_seed(), n_forks, rng,
          k_empty_of(x_bg_next), ctl_fitted_tc, ctl_n_tc_iter, ctl_cp_obj
        );
      }
      
      // Compute penalized msle
      double sim_msle_next = dg_penalized_msle(result.sim_msle, fr_next, fr_priors, w, STdata.cb, max_fs_bc);
     
      // Compute step-acceptance probability
      double acceptance_prob = std::min(1.0, std::exp(-(sim_msle_next - sim_msle_ref) / temperature_schedule[step]));
      
      // Make random draw (decide if accepting step)
      double draw          = unif01(rng);
      bool   forced_accept = max_calls_per_step > 0 && attempts_this_step >= max_calls_per_step;
      if (draw < acceptance_prob || (step == FR_search && !(ctl_count_rej && ctl_shared_seed)) || forced_accept) {
       
        // Update flip rates, msle, steps, and attempts
        fr_current       = fr_next;
        x_bg_current     = x_bg_next;
        sim_msle_current = sim_msle_next;
        step++;
        attempts_this_step = 0;
       
        // Save run data
        msle[step - 1]             = sim_msle_current;
        msle_data[step - 1]        = result.sim_msle;
        stip_rate10_hist[step - 1] = dg_mean(fr_next.rate10);
        stip_rate01_hist[step - 1] = dg_mean(fr_next.rate01);
        for (int g = 0; g < N_genes; ++g) {PPV_genes_mat(step - 1, g) = result.PPV_genes[g];}
        if (empty_sites) {k_empty_hist[step - 1] = k_empty_of(x_bg_current);}
        if (step > resample_window_start || (step == resample_window_start && !ctl_count_rej)) {
          resample_background.push_back(std::move(result.background_counts));
          resample_k_empty.push_back(k_empty_of(x_bg_current));
          // result/fr_next are loop-local and unread again after this point this iteration, so hand
          // their buffers to the resamples-window history instead of copying them.
          resample_read.push_back(std::move(result.read_counts));
          resample_corrected.push_back(std::move(result.corrected_counts));
          resample_hit.push_back(std::move(result.hit_counts));
          resample_rate10.push_back(std::move(fr_next.rate10));
          resample_rate01.push_back(std::move(fr_next.rate01));
          resample_corr1.push_back(std::move(fr_next.corr1));
          resample_corr0.push_back(std::move(fr_next.corr0));
        }
       
        // If FR_search complete and entering burn-in stage, compute mean FR and reset
        if (step == FR_search) {
          maintain_gene_identity = true;
          int lo = std::max(1, FR_sample_start), hi = FR_search;
          double sum10 = 0.0, sum01 = 0.0; int n_samp = 0;
          for (int s = lo; s <= hi; ++s) {
            double v10 = stip_rate10_hist[s - 1], v01 = stip_rate01_hist[s - 1];
            if (!std::isnan(v10) && !std::isnan(v01)) {sum10 += v10; sum01 += v01; n_samp++;}
          }
          if (n_samp > 0) {rate10_mean = sum10 / n_samp; rate01_mean = sum01 / n_samp;}
          ff_out() << "\n\nFlip-rate search complete, mean flip rates:"
                      << "\n\t1->0: " << round3(rate10_mean)
                      << "\n\t0->1: " << round3(rate01_mean) << std::endl;
          if (ctl_burnin_search) {
            // Burn-in starts where the search ended, with every correlation back at zero
            std::fill(fr_current.corr1.begin(), fr_current.corr1.end(), 0.0);
            std::fill(fr_current.corr0.begin(), fr_current.corr0.end(), 0.0);
            for (int k = 0; k < corr_free; ++k) {   // fixed pairs stay at expectedcorr
              if (corr_fixed[k]) {fr_current.corr1[k] = fr_priors.expectedcorr; fr_current.corr0[k] = fr_priors.expectedcorr;}
            }
          } else {
            Vdbl FR_reset = draw_random_fr(STdata, fr_priors, fresh_seed());
            fr_current = pack_fr(FR_reset, N_bits);
          }
          if (ctl_noise_temp && ctl_n_noise > 1) {
            double sd = measure_noise(fr_current, x_bg_current, true, w.max_blank);
            noise_sd_out[1] = sd;
            set_phase_temperatures(FR_search, burnin, resamples, sd, true);
            ff_out() << "Simulation noise of the data term (burn-in): sd " << sd << "; temperature from " << temperature_schedule[FR_search] << " to " << temperature_schedule[FR_search + burnin - 1] << ", then " << temperature_schedule[n_steps - 1] << " for resampling" << std::endl;
          }
        }
       
        // Progress/acceptance-rate check
        bool at_tracker = std::binary_search(progress_tracker.begin(), progress_tracker.end(), step);
        bool at_report  = at_tracker || step == 10 || step == FR_search;
        bool at_adapt   = ctl_adapt_every > 0 ? (std::binary_search(adapt_tracker.begin(), adapt_tracker.end(), step) || step == 10 || step == FR_search) : at_report;
        if (at_adapt) {
          double acceptance_rate = static_cast<double>(step - last_step) / static_cast<double>(ctr - last_ctr);
          last_step = step; last_ctr = ctr; last_acceptance = acceptance_rate;
          if (acceptance_rate < 0.2) {
            for (int s = step; s < n_steps; ++s) {if (ctl_adapt_temp) {temperature_schedule[s] *= 1.1;} step_size_schedule[s] *= 0.9;}
          } else if (acceptance_rate > 0.3) {
            for (int s = step; s < n_steps; ++s) {if (ctl_adapt_temp) {temperature_schedule[s] *= 0.9;} step_size_schedule[s] *= 1.1;}
          }
        }
        if (at_report) {
          ff_out() << "\n\nStep " << step << " / " << n_steps << " complete"
                      << "\n\tCurrent msle: " << round3(sim_msle_current)
                      << "\n\tCurrent data term: " << msle_data[step - 1] << " | temperature: " << temperature_schedule[std::min(step, n_steps - 1)] << " | step size: " << step_size_schedule[std::min(step, n_steps - 1)]
                      << "\n\tAcceptance rate (last check): " << round3(last_acceptance)
                      << "\n\tAcceptance rate (overall): " << round3(static_cast<double>(step) / ctr)
                      << "\n\tCalls: " << ctr << std::endl;
        }
        
      } else if (ctl_count_rej && step > resample_window_start) {
        ++records[step - 1];
      }
     
    }
   
    // Collapse the resamples-window history into misread.qc()'s own erctc_plus shape: one row per
    // barcode (genes and blanks), erc/ecc/ehc as the median simulated read/corrected/hit count over
    // the window, CR/PPV from those medians, and PPV_lower/PPV_upper as the window's own 2.5%/97.5%
    // empirical quantiles of the per-step PPV ratio -- the direct analogue of misread.qc()'s delta-
    // method CI, but read straight off the chain's actual sampling distribution instead of a local
    // Gaussian approximation. 
    NumericMatrix erctc_plus(N_barcodes, 7);
    colnames(erctc_plus) = CharacterVector({"erc", "ecc", "ehc", "CR", "PPV", "PPV_lower", "PPV_upper"});
    Vint rec; // the resamples, each as many times as it was recorded
    for (int i = 0; i < static_cast<int>(resample_corrected.size()); ++i) {
      rec.insert(rec.end(), ctl_count_rej ? records[resample_window_start + i] : 1, i);
    }
    int n_resample_steps = rec.size();
    for (int b = 0; b < N_barcodes; ++b) {
      Vdbl erc_vals(n_resample_steps), ecc_vals(n_resample_steps), ehc_vals(n_resample_steps), ppv_ratio(n_resample_steps);
      for (int s = 0; s < n_resample_steps; ++s) {
        erc_vals[s]  = resample_read[rec[s]][b];
        ecc_vals[s]  = resample_corrected[rec[s]][b];
        ehc_vals[s]  = resample_hit[rec[s]][b];
        ppv_ratio[s] = resample_corrected[rec[s]][b] > 0.0
          ? resample_hit[rec[s]][b] / resample_corrected[rec[s]][b]
          : std::numeric_limits<double>::quiet_NaN();
      }
      double erc_med = dg_median_skipna(erc_vals);
      double ecc_med = dg_median_skipna(ecc_vals);
      double ehc_med = dg_median_skipna(ehc_vals);
      erctc_plus(b, 0) = erc_med;
      erctc_plus(b, 1) = ecc_med;
      erctc_plus(b, 2) = ehc_med;
      erctc_plus(b, 3) = ecc_med > 0.0 ? erc_med / ecc_med : NA_REAL;
      erctc_plus(b, 4) = ecc_med > 0.0 ? ehc_med / ecc_med : NA_REAL;
      erctc_plus(b, 5) = dg_quantile_skipna(ppv_ratio, 0.025);
      erctc_plus(b, 6) = dg_quantile_skipna(ppv_ratio, 0.975);
    }
   
    // Collapse the same resamples window into a single "fliprates" vector -- misread.qc()'s own
    // point-estimate layout (rate10 x N_bits, rate01 x N_bits, corr1 then corr0 x corr_free), but each
    // entry the posterior median over the window rather than an L-BFGS optimum. R applies
    // misread.qc()'s own naming convention to this vector, same as it does for misread.qc()'s.
    NumericVector fliprates(n_params);
    for (int i = 0; i < N_bits; ++i) {
      Vdbl r10(n_resample_steps), r01(n_resample_steps);
      for (int s = 0; s < n_resample_steps; ++s) {r10[s] = resample_rate10[rec[s]][i]; r01[s] = resample_rate01[rec[s]][i];}
      fliprates[i]          = dg_median_skipna(r10);
      fliprates[N_bits + i] = dg_median_skipna(r01);
    }
    for (int k = 0; k < corr_free; ++k) {
      Vdbl c1(n_resample_steps), c0(n_resample_steps);
      for (int s = 0; s < n_resample_steps; ++s) {c1[s] = resample_corr1[rec[s]][k]; c0[s] = resample_corr0[rec[s]][k];}
      fliprates[2*N_bits + k]            = dg_median_skipna(c1);
      fliprates[2*N_bits + corr_free + k] = dg_median_skipna(c0);
    }
   
    // Background: median over the resamples window of the number of empty spots and of each barcode's
    // background count (NA when empty spots are not modeled)
    NumericVector ebc(N_barcodes, NA_REAL);
    double        k_empty_med = NA_REAL;
    if (empty_sites) {
      for (int b = 0; b < N_barcodes; ++b) {
        Vdbl vals(n_resample_steps);
        for (int s = 0; s < n_resample_steps; ++s) {vals[s] = resample_background[rec[s]][b];}
        ebc[b] = dg_median_skipna(vals);
      }
      Vdbl ks(n_resample_steps);
      for (int s = 0; s < n_resample_steps; ++s) {ks[s] = resample_k_empty[rec[s]];}
      k_empty_med = dg_median_skipna(ks);
    }
   
    return List::create(
      _["records_by_step"] = IntegerVector(records.begin(), records.end()),
      _["msle"]        = msle,
      _["msle_data"]   = msle_data,
      _["noise_sd"]    = noise_sd_out,
      _["temperature_by_step"] = NumericVector(temperature_schedule.begin(), temperature_schedule.end()),
      _["step_size_by_step"]   = NumericVector(step_size_schedule.begin(), step_size_schedule.end()),
      _["PPV_by_step"] = PPV_genes_mat,
      _["erctc_plus"]  = erctc_plus,
      _["fliprates"]   = fliprates,
      _["ebc"]                  = ebc,
      _["empty_sites"]          = k_empty_med,
      _["empty_sites_by_step"]  = NumericVector(k_empty_hist.begin(), k_empty_hist.end()),
      _["rate10_mean_by_step"] = NumericVector(stip_rate10_hist.begin(), stip_rate10_hist.end()),
      _["rate01_mean_by_step"] = NumericVector(stip_rate01_hist.begin(), stip_rate01_hist.end()),
      _["gene_idx"]    = IntegerVector(STdata.cb.genes.begin(), STdata.cb.genes.end()),
      _["blank_idx"]   = IntegerVector(STdata.cb.blanks.begin(), STdata.cb.blanks.end())
    );
   
    /*
     * Literal correlated-Gaussian-noise spot simulation (see the DG correlation-matrix helpers
     * above, and make_SpotSim_DG()) -- schedules, two-phase FR_search-then-burnin design,
     * stochastic bit/pair pruning, and burn-in mean-rate enforcement, operating on FlipRates
     * (rate10/rate01/corr1/corr0) and FlipRatePriors. See misread.qc.DG()'s own documentation
     * (R/main.R) for the full argument/return contract; this function expects burnin/FR_search/
     * weights$max_blank/weights$min_blank already resolved (no NULL defaults at this level -- see
     * pack_weights()), and is not itself documented via roxygen (no man page), matching mQC()'s
     * own convention of leaving the internal C++-exported engine undocumented at the Rd level.
     *
     * max_calls_per_step (see misread.qc.DG()'s own @param doc for the user-facing explanation):
     * 0 means unlimited, matching all prior behavior exactly. When > 0, a step that fails to
     * accept a proposal within this many attempts force-accepts its last proposal and moves on
     * regardless of acceptance_prob -- bounding worst-case runtime per step, since the annealing's
     * acceptance rate can otherwise collapse for some (seed, data, schedule) combinations and
     * need many proposals to advance (each one potentially expensive -- see make_SpotSim_DG()'s
     * own neighbors). An opt-in safety valve for development/test use (this package's own fast
     * smoke tests use it), not routine production fits.
     *
     * seed: seeds the single boost::random::mt19937 (`rng`, declared just above) that drives this
     * whole walk -- the Gaussian proposal draws, the stochastic bit/pair pruning
     * (dg_sample_without_replacement()), the acceptance draw, and (via dg_draw_true_counts())
     * per-cell Gamma/Poisson transcript-count draws, plus every per-step `fresh_seed()` handed to
     * make_SpotSim_DG()'s forked children. R's own RNG/set.seed() is not touched anywhere in this
     * function, matching draw_random_fr()'s and misread.qc()'s own explicit-seed convention; a
     * caller's set.seed() in R has no effect on mQC_DG()'s/misread.qc.DG()'s reproducibility.
     */
  }

/*
 * *********************************************************************************************************************
 * Forward-model diagnostics (both methods, at caller-supplied flip rates and true counts)
 */

// Shared input checks and setup for mQC_expected_at() and mQC_simulate_at()
static std::tuple<Codebook, LUT, FlipRates, Vint> prepare_forward_at(
    const std::vector<double>& FR,
    IntegerVector              true_counts,
    IntegerMatrix              codebook,
    int                        maxHam
  ) {
    Codebook cb         = pack_codebook(codebook, false);
    int      N_bits     = cb.N_bits;
    int      N_barcodes = cb.barcodes.size();
    int      n_params   = 2*N_bits + N_bits * (N_bits - 1);
    if ((int)FR.size() != n_params)        {Rcpp::stop("FR must have length 2*N_bits + N_bits*(N_bits-1): rate10, rate01, corr1, corr0.");}
    if (true_counts.size() != N_barcodes)  {Rcpp::stop("true_counts must have one entry per codebook row.");}
    LUT       correction_table = build_correction_table(cb, maxHam);
    FlipRates fr               = pack_fr(Vdbl(FR.begin(), FR.end()), N_bits);
    Vint      tc(true_counts.begin(), true_counts.end());
    return std::make_tuple(cb, correction_table, fr, tc);
  }

// Analytically expected (erc, ecc, ehc) at a caller-supplied FR and caller-supplied true counts.
// [[Rcpp::export]]
NumericMatrix mQC_expected_at(
    const std::vector<double>& FR,
    IntegerVector              true_counts,
    IntegerMatrix              codebook,
    int                        maxHam,
    int                        n_forks,
    int                        max_flips,
    double                     empty_sites = 0.0 // Number of empty spots; when positive, their expected background is added to erc and ecc and returned in a fourth column, "ebc"
  ) {
    VerboseGuard verbose_guard(false);
    auto prepped = prepare_forward_at(FR, true_counts, codebook, maxHam);
    const Codebook&  cb = std::get<0>(prepped);
    const FlipRates& fr = std::get<2>(prepped);
    const Vint&      tc = std::get<3>(prepped);
    LUTr cti            = invert_lookup_table(std::get<1>(prepped));
    if (max_flips < 1) {max_flips = cb.N_bits;}
    int  N_barcodes     = cb.barcodes.size();
    if (empty_sites < 0.0) {Rcpp::stop("empty_sites must be non-negative.");}
    bool bg             = empty_sites > 0.0;
   
    auto erchc = expected_bc_counts(fr, tc, cb.barcodes, cti, n_forks, max_flips);
    Vdbl A0, R0;
    if (bg) {empty_site_rates(fr, cb.barcodes, cti, max_flips, A0, R0);}
   
    NumericMatrix out(N_barcodes, bg ? 4 : 3);
    if (bg) {colnames(out) = CharacterVector({"erc", "ecc", "ehc", "ebc"});}
    else    {colnames(out) = CharacterVector({"erc", "ecc", "ehc"});}
    rownames(out) = rownames(codebook);
    for (int b = 0; b < N_barcodes; ++b) {
      out(b, 0) = std::get<0>(erchc)[b] + (bg ? empty_sites * R0[b] : 0.0);
      out(b, 1) = std::get<1>(erchc)[b] + (bg ? empty_sites * A0[b] : 0.0);
      out(b, 2) = std::get<2>(erchc)[b];
      if (bg) {out(b, 3) = empty_sites * A0[b];}
    }
    return out;
   
    /*
     * Same computation as mQC_counts_at(), except the true counts are taken exactly as given rather
     * than derived from observed counts by misread-loss rescaling. Paired with mQC_simulate_at()
     * below so the conditional probability model's expected counts can be compared directly against
     * counts simulated under either noise model from the same flip rates and the same true counts.
     */
  }

// One simulated set of (read, corrected, hit) counts at a caller-supplied FR and caller-supplied true counts.
// [[Rcpp::export]]
IntegerMatrix mQC_simulate_at(
    const std::vector<double>& FR,
    IntegerVector              true_counts,
    IntegerMatrix              codebook,
    int                        maxHam,
    int                        n_forks,
    int                        seed,
    bool                       dichotomized_gaussian,
    int                        empty_sites = 0 // Number of empty spots to simulate; when positive, the background spots they yield are added to orc and occ and returned in a fourth column, "obc"
  ) {
    VerboseGuard verbose_guard(false);
    auto prepped = prepare_forward_at(FR, true_counts, codebook, maxHam);
    const Codebook&  cb = std::get<0>(prepped);
    const LUT&       ct = std::get<1>(prepped);
    const FlipRates& fr = std::get<2>(prepped);
    const Vint&      tc = std::get<3>(prepped);
    int  N_barcodes     = cb.barcodes.size();
    if (empty_sites < 0) {Rcpp::stop("empty_sites must be non-negative.");}
    bool bg             = empty_sites > 0;
   
    SpotSim sim = dichotomized_gaussian
      ? make_SpotSim_DG(tc, cb, fr, ct, seed, n_forks)
      : make_SpotSim(   tc, cb, fr, ct, seed, n_forks);
    Vint bg_counts;
    if (bg) {
      bg_counts = dichotomized_gaussian
        ? simulate_empty_sites_DG(empty_sites, fr, ct, cb, seed)
        : simulate_empty_sites(   empty_sites, fr, ct, cb.barcodes, seed);
    }
   
    IntegerMatrix out(N_barcodes, bg ? 4 : 3);
    if (bg) {colnames(out) = CharacterVector({"orc", "occ", "ohc", "obc"});}
    else    {colnames(out) = CharacterVector({"orc", "occ", "ohc"});}
    rownames(out) = rownames(codebook);
    for (int b = 0; b < N_barcodes; ++b) {
      out(b, 0) = sim.read_counts[b]      + (bg ? bg_counts[b] : 0);
      out(b, 1) = sim.corrected_counts[b] + (bg ? bg_counts[N_barcodes + b] : 0);
      out(b, 2) = sim.hit_counts[b];
      if (bg) {out(b, 3) = bg_counts[N_barcodes + b];}
    }
    return out;
   
    /*
     * dichotomized_gaussian = true simulates spots as misread.qc.DG() does at each MCMCSA step
     * (thresholded correlated Gaussian draws, make_SpotSim_DG()); false simulates them as
     * sim.benchmark() does (sequential Bernoulli draws from the conditional probability model,
     * make_SpotSim()). Either way the true counts are used exactly as given, skipping the
     * Gamma-Poisson draw of true counts that precedes spot simulation inside misread.qc.DG().
     */
  }

// One random draw of flip rates and bit-flip correlations from a prior, exactly as drawn for an optimizer
// start or for benchmark truth (draw_random_fr()). Returns [rate10 | rate01 | corr1 | corr0]. Lets ground
// truth for a simulation be drawn from the fitting prior with a seed of the caller's choosing.
// [[Rcpp::export]]
NumericVector mQC_draw_fr_at(
    IntegerMatrix codebook,
    List          fliprate_priors,
    int           seed
  ) {
    if (seed < 1) {Rcpp::stop("seed must be a positive whole number.");}
    ST_data STdata;
    STdata.cb = pack_codebook(codebook, false);
    Vdbl FR   = draw_random_fr(STdata, pack_fr_priors(fliprate_priors), static_cast<unsigned int>(seed));
    return wrap(FR);
  }

// Pearson correlation between two flips implied by a correlation of the conditional probability model, with its
// derivatives by the correlation and by each flip rate: cp_flip_corr(), exposed for the tests.
// [[Rcpp::export]]
NumericVector cp_flip_corr_test(
    double rate_i,
    double rate_j,
    double c
  ) {
    double d_c, d_ri, d_rj;
    double phi = cp_flip_corr(rate_i, rate_j, c, &d_c, &d_ri, &d_rj);
    return NumericVector::create(_["phi"] = phi, _["d_c"] = d_c, _["d_rate_i"] = d_ri, _["d_rate_j"] = d_rj);
  }

// Feasibility penalty at a parameter point: dg_feasibility_penalty(), the term mQC()'s and mQC_DG()'s objectives
// add when weights$feasibility > 0, exposed so that it can be read off a finished fit as a diagnostic (how far
// the fitted corr1/corr0 are from a set the dichotomized Gaussian construction could deliver). FR is
// [rate10 | rate01 | corr1 | corr0], and cp_corr says whose correlations they are: those of the conditional
// probability method (true), which are converted to correlations between reads, or of the DG method. With max_fs_bc at or above the number of barcodes every barcode is used,
// so the value does not depend on the order of the codebook's rows.
// [[Rcpp::export]]
double mQC_feasibility_at(
    const std::vector<double>& FR,
    IntegerMatrix              codebook,
    int                        max_fs_bc,
    bool                       cp_corr
  ) {
    ST_data STdata;
    STdata.cb    = pack_codebook(codebook, false);
    int N_bits   = STdata.cb.N_bits;
    if (static_cast<int>(FR.size()) != 2 * N_bits + N_bits * (N_bits - 1)) {
      Rcpp::stop("FR must hold a 1-to-0 and a 0-to-1 rate per bit and two correlations per pair of bits.");
    }
    if (max_fs_bc < 1) {Rcpp::stop("max_fs_bc must be a positive whole number.");}
    FlipRates fr = pack_fr(Vdbl(FR.begin(), FR.end()), N_bits);
    return dg_feasibility_penalty(fr, STdata.cb, cp_corr, max_fs_bc);
  }

// The same penalty's gradient, by [rate10 | rate01 | corr1 | corr0], exposed for the tests
// [[Rcpp::export]]
NumericVector mQC_feasibility_grad_at(
    const std::vector<double>& FR,
    IntegerMatrix              codebook,
    int                        max_fs_bc,
    bool                       cp_corr
  ) {
    Codebook  cb = pack_codebook(codebook, false);
    FlipRates fr = pack_fr(Vdbl(FR.begin(), FR.end()), cb.N_bits);
    Vdbl      grad(FR.size(), 0.0);
    dg_feasibility_penalty(fr, cb, cp_corr, max_fs_bc, true, &grad);
    return wrap(grad);
  }

/*
 * *********************************************************************************************************************
 * testthat helpers
 */

// Sum TR(bc, flips, fr) over all 2^N_bits flip patterns; must equal 1.0 for every valid parameter set.
// [[Rcpp::export]]
double tr_sum_check(
    int                        bc,
    const std::vector<double>& rate10,
    const std::vector<double>& rate01,
    const std::vector<double>& corr1,
    const std::vector<double>& corr0
  ) {
    int N_bits = rate10.size();
    Vdbl params;
    params.insert(params.end(), rate10.begin(), rate10.end());
    params.insert(params.end(), rate01.begin(), rate01.end());
    params.insert(params.end(), corr1.begin(),  corr1.end());
    params.insert(params.end(), corr0.begin(),  corr0.end());
    FlipRates fr = pack_fr(params, N_bits);
   
    double total = 0.0;
    uint64_t n_patterns = 1ULL << N_bits;
    for (uint64_t flips = 0; flips < n_patterns; ++flips) {
      total += TR(static_cast<uint64_t>(bc), flips, fr);
    }
    return total;
   
    /*
     * Arguments mirror pack_fr: rate10 and rate01 are per-bit flip rates; corr1 and corr0 are the
     * strict lower-triangle correlation vectors (length N_bits*(N_bits-1)/2 each). Signature
     * spelled out as std::vector<double> rather than the Vdbl typedef because
     * Rcpp::compileAttributes()/RcppExports.cpp can't resolve local typedefs from main.cpp.
     *
     * Initial draft of this function written by Claude Sonnet 4.6.
     */
  }

// Test export wrapping bvn_cdf_uppertail() for verifying against R's mvtnorm::pmvnorm
// [[Rcpp::export]]
double bvn_cdf_uppertail_test(double h, double k, double rho) {return bvn_cdf_uppertail(h, k, rho);}

// Test export wrapping dg_find_sigma_RootBisection(); see bvn_cdf_uppertail_test()'s own note.
// [[Rcpp::export]]
double dg_find_sigma_RootBisection_test(double threshold_i, double threshold_j, double desired_cov) {return dg_find_sigma_RootBisection(threshold_i, threshold_j, desired_cov);}

// Test export for the correction rule: for each row of reads (one bit per column, as in the codebook), 
// the 1-based row of the codebook to which that read is corrected, or NA if the read is undecodable.
// [[Rcpp::export]]
IntegerVector correction_lookup_test(
    const IntegerMatrix& codebook,
    int                  maxHam,
    const IntegerMatrix& reads
  ) {
    Codebook cb    = pack_codebook(codebook, false);
    LUT      table = build_correction_table(cb, maxHam);
    IntegerVector out(reads.nrow(), NA_INTEGER);
    for (int i = 0; i < reads.nrow(); ++i) {
      Vint bits(reads.ncol());
      for (int j = 0; j < reads.ncol(); ++j) {bits[j] = reads(i, j);}
      auto it = table.find(pack(bits));
      if (it != table.end()) {out[i] = it->second + 1;}
    }
    return out;
  }

// Test export wrapping dg_nearPD_native(), checked against R's Matrix::nearPD() over random matrices.
// [[Rcpp::export]]
Eigen::MatrixXd dg_nearPD_native_test(Eigen::MatrixXd x) {return dg_nearPD_native(x, true, true, true);}

// Test export pinning boost::random::mt19937's exact draw sequence for a fixed seed.
// [[Rcpp::export]]
std::vector<unsigned int> rng_engine_draw_test(
    unsigned int seed, 
    int n
  ) {
    boost::random::mt19937     rng(seed);
    std::vector<unsigned int>  out(n);
    for (int i = 0; i < n; ++i) {out[i] = rng();}
    return out;
   
    /*
     * This and the other rng_*_draw_test() exports below pin the exact draw sequence
     * boost::random::mt19937 (and its normal_distribution/bernoulli_distribution) produce for a
     * fixed seed. The statistical properties of these draws are not in question; the point is to
     * catch anything that silently changes the *specific numbers* a fixed seed produces -- a
     * reversion to std::, a Boost upgrade that changes a distribution's internal sampling
     * algorithm, or a change to call order/seeding -- since any of those would make simulation
     * results produced before vs. after the change diverge for users who rely on a fixed seed for
     * reproducibility (see draw_random_fr() above).
     */
  }

// Test export: flip rates drawn the way draw_random_fr() draws them (squares of Gaussians parameterized by
// sqrt_gaussian_for_rate()), so tests can check that drawn rates have the stated mean and standard deviation.
// [[Rcpp::export]]
std::vector<double> rate_prior_draw_test(
    unsigned int seed,
    int n,
    double mean,
    double sd
  ) {
    auto sq = sqrt_gaussian_for_rate(mean, sd);
    boost::random::mt19937                     rng(seed);
    boost::random::normal_distribution<double> dist(sq.first, sq.second);
    std::vector<double>                        out(n);
    double near_one = 1.0 - std::numeric_limits<double>::epsilon();
    for (int i = 0; i < n; ++i) {double x = dist(rng); out[i] = std::min(x * x, near_one);}
    return out;
  }

// Test export pinning boost::random::normal_distribution's exact draw sequence for a fixed seed.
// [[Rcpp::export]]
std::vector<double> rng_normal_draw_test(
    unsigned int seed, 
    int n, 
    double mean, 
    double sd
  ) {
    boost::random::mt19937                     rng(seed);
    boost::random::normal_distribution<double> dist(mean, sd);
    std::vector<double>                        out(n);
    for (int i = 0; i < n; ++i) {out[i] = dist(rng);}
    return out;
  }

// Test export pinning boost::random::bernoulli_distribution's exact draw sequence for a fixed seed.
// [[Rcpp::export]]
std::vector<int> rng_bernoulli_draw_test(
    unsigned int seed, 
    int n, 
    double p
  ) {
    boost::random::mt19937                        rng(seed);
    boost::random::bernoulli_distribution<double> dist(p);
    std::vector<int>                              out(n);
    for (int i = 0; i < n; ++i) {out[i] = dist(rng) ? 1 : 0;}
    return out;
  }

// Test export pinning boost::random::gamma_distribution's exact draw sequence for a fixed seed.
// [[Rcpp::export]]
std::vector<double> rng_gamma_draw_test(
    unsigned int seed,
    int          n,
    double       shape,
    double       scale
  ) {
    boost::random::mt19937                    rng(seed);
    boost::random::gamma_distribution<double> dist(shape, scale);
    std::vector<double>                       out(n);
    for (int i = 0; i < n; ++i) {out[i] = dist(rng);}
    return out;
  }

// Test export pinning boost::random::poisson_distribution's exact draw sequence for a fixed seed.
// [[Rcpp::export]]
std::vector<int> rng_poisson_draw_test(
    unsigned int seed,
    int          n,
    double       mean
  ) {
    boost::random::mt19937                 rng(seed);
    boost::random::poisson_distribution<int> dist(mean);
    std::vector<int>                       out(n);
    for (int i = 0; i < n; ++i) {out[i] = dist(rng);}
    return out;
  }

// Test export pinning the param_type-reset reuse pattern in draw_random_fr()'s normal_distribution.
// [[Rcpp::export]]
std::vector<double> rng_normal_paramtype_draw_test(
    unsigned int                seed,
    double                      mean1, double sd1,
    double                      mean2, double sd2
  ) {
    boost::random::mt19937                     rng(seed);
    boost::random::normal_distribution<double> dist(0.0, 1.0);
    boost::random::normal_distribution<double>::param_type p1(mean1, sd1);
    boost::random::normal_distribution<double>::param_type p2(mean2, sd2);
    std::vector<double> out(2);
    out[0] = dist(rng, p1);
    out[1] = dist(rng, p2);
    return out;
   
    /*
     * One normal_distribution object, re-parameterized per draw via param_type rather than
     * reconstructed -- a distinct boost::random code path from a freshly constructed distribution,
     * worth pinning separately.
     */
  }

// Test export wrapping dg_ppois_lower() (this file's native replacement for R::ppois(x, lambda, 1,
// 0)), for direct comparison against R's own ppois() over a range of x/lambda.
// [[Rcpp::export]]
double dg_ppois_lower_test(double x, double lambda) {return dg_ppois_lower(x, lambda);}

