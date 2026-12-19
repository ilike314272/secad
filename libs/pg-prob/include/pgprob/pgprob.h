/* pg-prob: distributions, time-series and degradation models on top of pg-math. Plain C interface; no I/O, no threads,
 * no global state. Functions return 0 on success and a negative PGP_ error otherwise. */
#ifndef PGPROB_H
#define PGPROB_H
#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32) && defined(PGP_BUILD_SHARED)
#define PGP_API __declspec(dllexport)
#elif defined(PGP_BUILD_SHARED)
#define PGP_API __attribute__((visibility("default")))
#else
#define PGP_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

enum { PGP_ERR_ARG = -1, PGP_ERR_MEMORY = -2, PGP_ERR_FIT = -3 };

/* --- distributions ----------------------------------------------------------------------------------
 *                location            scale             shape
 * NORMAL         mean                sd                -
 * LOGNORMAL      lower end           median above it   sd of the logarithm
 * WEIBULL        lower end           scale             shape
 * GAMMA          lower end           scale             shape
 * GUMBEL         mode                scale             -                    largest values, light tail
 * GEV            location            scale             xi, positive = heavy upper tail
 * GPD            threshold           scale             xi                   excesses over a threshold
 * STUDENT        centre              scale             degrees of freedom */
typedef enum { PGP_NORMAL, PGP_LOGNORMAL, PGP_WEIBULL, PGP_GAMMA, PGP_GUMBEL, PGP_GEV, PGP_GPD, PGP_STUDENT, PGP_FAMILIES } pgp_family;
typedef struct { int family; double location, scale, shape; } pgp_dist;

PGP_API int pgp_valid(const pgp_dist *d);  /* 1 if the parameters make a distribution */
/* below = P(X <= x), above = P(X > x), both accurate in their tail. Either may be NULL. */
PGP_API void pgp_cdf(const pgp_dist *d, size_t n, const double *x, double *below, double *above);
/* The value whose normal score is z, that is P(X <= x) = Phi(z): turns a Gaussian series into one with this distribution. */
PGP_API void pgp_from_normal(const pgp_dist *d, size_t n, const double *z, double *x);
PGP_API void pgp_quantile(const pgp_dist *d, size_t n, const double *p, double *x);
PGP_API void pgp_logpdf(const pgp_dist *d, size_t n, const double *x, double *out);
/* Maximum likelihood. In: the family, and the lower end in `location` for LOGNORMAL, WEIBULL, GAMMA and GPD, which stays fixed;
 * values at or below it count as half the smallest one above it. Out: the parameters, their standard errors (0 if fixed),
 * and the log likelihood. Assumes independent values; with correlated ones the errors are too small. */
PGP_API int pgp_fit(pgp_dist *d, size_t n, const double *x, double error[3], double *loglik);
/* Distance of sorted data from the distribution: Kolmogorov-Smirnov D and Anderson-Darling A2 (which stresses the tails). */
PGP_API void pgp_distance(const pgp_dist *d, size_t n, const double *sorted, double *ks, double *ad);

/* Lower and upper regularized incomplete gamma functions, and the regularized incomplete beta function. */
PGP_API void pgp_gamma_pq(double a, double x, double *p, double *q);
PGP_API double pgp_beta_inc(double a, double b, double x);
/* Exact (Clopper-Pearson) interval for a probability after k events in n trials, at the given confidence. */
PGP_API int pgp_binomial_interval(double k, double n, double confidence, double *low, double *high);
/* Number of failures among n independent components: p[k] = P(exactly k), k = 0..n. */
PGP_API void pgp_count(size_t n, const double *fail, double *p);

/* --- time series ------------------------------------------------------------------------------------------ */
/* x(t) = mean + swing cos(2 pi (t - peak) / 24) + deviation, where the deviation is a stationary Gaussian process with standard
 * deviation sigma that forgets its past as exp(-t / reversion). Exact likelihood; t in hours, ascending, gaps allowed; values
 * that are NaN are skipped. cycle = 0 leaves the swing out. error: standard errors in the order of the fields. */
typedef struct { double mean, swing, peak, sigma, reversion; } pgp_series;
PGP_API int pgp_fit_series(size_t n, const double *hours, const double *x, int cycle, pgp_series *s, double error[5], double *loglik);

/* --- degradation -------------------------------------------------------------------------------------------- */
/* Wear readings y at times t (days), in segments (runs of equal numbers) that start at an unknown level, for example one per
 * unit and maintenance interval:
 *   y = wear + effects' covariates + noise,   wear(t + s) - wear(t) ~ N(drift s, sigma^2 s)
 * covariates: k rows of n values. Exact likelihood of the differences within segments. `ratio` is noise^2 / sigma^2 in days:
 * pass a negative value to estimate it, or the value to keep. error: standard errors of the drift, then of the effects. */
typedef struct { double drift, sigma, noise, ratio, loglik; size_t differences; } pgp_wear;
PGP_API int pgp_fit_wear(size_t n, const double *t, const double *y, const int32_t *segment, size_t k, const double *covariates,
                         double ratio, pgp_wear *w, double *effects, double *error);
/* Wear that never decreases: increments over s days are gamma distributed with mean drift s and variance sigma^2 s. From n
 * increments > 0 and their durations. */
PGP_API int pgp_fit_gamma_process(size_t n, const double *days, const double *increment, double *drift, double *sigma, double *loglik);
/* P(wear rises by `level` within t days), the drift itself being uncertain by drift_error (normal). gamma = 0: Wiener process,
 * first passage, exact in continuous time; gamma = 1: gamma process, whose drift scales all increments. */
PGP_API int pgp_first_passage(int gamma, double level, double drift, double sigma, double drift_error, size_t n, const double *t, double *p);

/* --- Markov chain Monte Carlo ---------------------------------------------------------------------------------- */
/* Log density, up to a constant, and its gradient. Return a value that is not finite where the density is 0. */
typedef double (*pgp_logp)(void *ctx, const double *q, double *grad);
typedef struct { double step, accept; int divergent, truncated; double leaps; } pgp_chain;  /* truncated: draws that reached max_depth */
/* The no-U-turn sampler. start: where the density is not 0. chol: lower factor, n x n, of a guess of the covariance, or NULL.
 * The step size and a full metric are learned in `warmup` draws, which are not returned. out: draws x n. Call it once per chain,
 * from different threads if you like, with chain below 2^31. */
PGP_API int pgp_nuts(size_t n, pgp_logp f, void *ctx, const double *start, const double *chol, int warmup, int draws, double target, int max_depth,
                     uint64_t seed, uint32_t chain, double *out, pgp_chain *stats);

/* Failure counts y in rows of equal numbers sorted by group (rows first[g] to first[g+1] - 1 belong to group g):
 *   log mean = offset + beta' x + theta_g' z,   theta_gj ~ N(mu_j, tau_j^2),   variance = mean + mean^2 / kappa
 * beta and mu have normal priors, tau_j a half-normal one of scale `spread`, log kappa ~ N(0, 3^2). x and z: one column after
 * the other. Parameters: beta, mu, log tau, theta by group, log kappa. */
typedef struct {
  size_t rows, shared, varying, groups;
  const double *x, *z, *offset, *y;
  const int64_t *first;
  const double *prior_mean, *prior_sd;  /* shared + varying */
  double spread;
} pgp_counts;
PGP_API size_t pgp_counts_size(const pgp_counts *m);
PGP_API int pgp_counts_logp(const pgp_counts *m, const double *q, double *logp, double *grad);
PGP_API int pgp_sample_counts(const pgp_counts *m, const double *start, const double *chol, int warmup, int draws, double target, int max_depth,
                              uint64_t seed, uint32_t chain, double *out, pgp_chain *stats);

/* Kernels of pg-math for callers that only have this library: pgm_dlgamma, pgm_dhmm_smooth and pgm_dgarch_nll. */
PGP_API void pgp_log_gamma(size_t n, const double *x, double *y);
PGP_API int pgp_hmm(size_t steps, size_t k, size_t lanes, const double *start, const double *move, const double *logdens, double *alpha, double *gamma,
                    double *pairs, double *loglik);
PGP_API int pgp_garch_nll(size_t steps, size_t lanes, const double *x, const double *par, double h0, double *nll, double *grad);

/* --- neural networks ---------------------------------------------------------------------------------------------- */
/* width: inputs, hidden units of each tanh layer, 1. The output is eta, to which `offset` is added. Loss: SQUARE (eta - y)^2 / 2,
 * EVENT the logistic one for y in 0..1, COUNT the Poisson one for a rate exp(eta). x: [row][input]. */
enum { PGP_LOSS_SQUARE, PGP_LOSS_EVENT, PGP_LOSS_COUNT };
typedef struct { int loss; size_t batch; int epochs, patience; double rate, decay; uint64_t seed; } pgp_training;
PGP_API size_t pgp_net_size(size_t layers, const size_t *width);
PGP_API int pgp_net_eval(size_t layers, const size_t *width, const double *p, size_t n, const double *x, double *y);
PGP_API int pgp_net_loss(size_t layers, const size_t *width, const double *p, int kind, size_t n, const double *x, const double *offset, const double *y,
                         double *loss, double *grad);
/* Adam with a cosine schedule. Starts from random weights and returns the best ones on the held-out rows, or on the training
 * rows without any. Stops after `patience` epochs without progress. history: [epoch][training loss, held-out loss]. */
PGP_API int pgp_net_train(size_t layers, const size_t *width, double *p, const pgp_training *t, size_t n, const double *x, const double *offset,
                          const double *y, size_t held, const double *hx, const double *hoffset, const double *hy, double *history, int *epochs);

/* --- stochastic differential equations ------------------------------------------------------------------------------- */
/* dy = drift dt + diffusion dW + jumps, for n scenarios at once. `slope` is the derivative of the diffusion by y, 0 on entry.
 * Return nonzero to stop. */
typedef int (*pgp_sde_fn)(void *ctx, double t, size_t n, const double *y, double *drift, double *diffusion, double *slope);
/* Milstein's method with `inner` steps per dt. Jumps of size N(jump_mean, jump_sd^2) come at the rate `jumps`. path: (steps + 1) x n,
 * the first row given. The draws depend on seed, entity (below 2^28) and scenario number, which starts at `first`. */
PGP_API int pgp_sde(pgp_sde_fn f, void *ctx, size_t n, size_t steps, size_t inner, double t0, double dt, double jumps, double jump_mean, double jump_sd,
                    uint64_t seed, uint32_t entity, uint64_t first, double *path);

#ifdef __cplusplus
}
#endif
#endif
