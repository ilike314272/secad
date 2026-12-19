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

#ifdef __cplusplus
}
#endif
#endif
