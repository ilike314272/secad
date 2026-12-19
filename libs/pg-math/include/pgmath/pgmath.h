/* pg-math: numerical kernels for x86-64 with scalar, AVX2 and AVX-512 versions chosen at run time.
 *
 * Names: pgm_d... works on double, pgm_s... on float. Matrices are row-major.
 * "Lanes" are independent problems solved side by side, usually Monte Carlo scenarios; a variable v of
 * lane l is at x[v * lanes + l].
 * Arrays need no special alignment, though 64-byte alignment (pgm_alloc) is faster.
 * Input and output may be the same array where the operation is elementwise, unless noted.
 * The library starts no threads, does no I/O, and keeps no state except the selected instruction set.
 * Every function here returns the same bits for every instruction set. */
#ifndef PGMATH_H
#define PGMATH_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

enum { PGM_OK = 0, PGM_ERR_ARG = -1, PGM_ERR_MEMORY = -2, PGM_ERR_STEPS = -3, PGM_ERR_CALLBACK = -4, PGM_ERR_CONVERGENCE = -5 };

/* --- instruction set ------------------------------------------------------ */
typedef enum { PGM_SCALAR = 0, PGM_AVX2 = 1, PGM_AVX512 = 2 } pgm_isa;
pgm_isa pgm_best_isa(void);      /* best this CPU and operating system support */
pgm_isa pgm_get_isa(void);       /* in use; the best one unless changed */
int pgm_set_isa(pgm_isa isa);    /* for tests and benchmarks; set before starting threads */
const char *pgm_isa_name(pgm_isa isa);

void *pgm_alloc(size_t bytes);   /* 64-byte aligned; NULL on failure */
void pgm_free(void *p);

/* --- elementwise functions: y[i] = f(x[i]) --------------------------------- */
void pgm_dexp(size_t n, const double *x, double *y);
void pgm_dlog(size_t n, const double *x, double *y);
void pgm_dexpm1(size_t n, const double *x, double *y);
void pgm_dlog1p(size_t n, const double *x, double *y);
void pgm_dtanh(size_t n, const double *x, double *y);
void pgm_dsigmoid(size_t n, const double *x, double *y);
void pgm_dsoftplus(size_t n, const double *x, double *y);
void pgm_dlgamma(size_t n, const double *x, double *y);     /* x > 0; absolute error up to 6e-15 near 1 and 2 */
void pgm_dphi1(size_t n, const double *x, double *y);       /* (e^x - 1)/x, for exponential integrators */
void pgm_dnorm_pdf(size_t n, const double *x, double *y);
void pgm_dnorm_cdf(size_t n, const double *x, double *y);   /* relative accuracy kept in the lower tail */
void pgm_dnorm_ppf(size_t n, const double *p, double *x);   /* inverse of dnorm_cdf */
void pgm_dsincos(size_t n, const double *x, double *s, double *c); /* |x| <= 1e5 */
void pgm_dpow(size_t n, const double *x, const double *p, double *y);  /* x >= 0; error grows with |p log x| */
void pgm_dpow1(size_t n, const double *x, double p, double *y);
void pgm_sexp(size_t n, const float *x, float *y);
void pgm_slog(size_t n, const float *x, float *y);
void pgm_sexpm1(size_t n, const float *x, float *y);
void pgm_stanh(size_t n, const float *x, float *y);
void pgm_ssigmoid(size_t n, const float *x, float *y);
void pgm_ssincos(size_t n, const float *x, float *s, float *c);        /* |x| <= 1e4 */
void pgm_spow1(size_t n, const float *x, float p, float *y);
/* Quantiles of the generalized extreme value and generalized Pareto distributions; xi = 0 allowed. */
void pgm_dgev_ppf(size_t n, const double *u, double mu, double sigma, double xi, double *x);
void pgm_dgpd_ppf(size_t n, const double *u, double mu, double sigma, double xi, double *x);

/* --- random numbers (Philox4x32-10) -----------------------------------------
 * out[i] depends only on (seed, first + i, step, entity). Splitting a range across calls, threads or
 * machines does not change it, and any scenario can be replayed alone. Uniforms lie strictly in (0, 1).
 * A uniform and a normal drawn with the same arguments are dependent: give each use its own entity.
 * Float normals cannot exceed about 5.8 in size; use double when the far tail matters. */
void pgm_philox4x32(const uint32_t counter[4], const uint32_t key[2], uint32_t out[4]);
void pgm_duniform(uint64_t seed, uint64_t first, size_t n, uint32_t step, uint32_t entity, double *u);
void pgm_dnormal(uint64_t seed, uint64_t first, size_t n, uint32_t step, uint32_t entity, double *z);
void pgm_suniform(uint64_t seed, uint64_t first, size_t n, uint32_t step, uint32_t entity, float *u);
void pgm_snormal(uint64_t seed, uint64_t first, size_t n, uint32_t step, uint32_t entity, float *z);

/* --- reductions (fixed summation order) -------------------------------------- */
double pgm_dsum(size_t n, const double *x);
double pgm_ddot(size_t n, const double *x, const double *y);
double pgm_sdot(size_t n, const float *x, const float *y);              /* accumulates in double */
void pgm_dminmax(size_t n, const double *x, double *lo, double *hi);    /* skips NaN */
double pgm_dlogsumexp(size_t n, const double *x, double scale);         /* log sum exp(scale * x[i]) */
double pgm_ess(size_t n, const double *logw);                           /* (sum w)^2 / sum w^2 */

/* Moments that can be built in blocks and merged. Merge in block order for identical bits. */
typedef struct { uint64_t n; double center, s[4]; } pgm_moments;        /* s[k] = sum (x - center)^(k+1) */
typedef struct { double mean, variance, skewness, excess_kurtosis; } pgm_summary; /* variance uses n - 1 */
void pgm_dmoment_sums(size_t n, const double *x, double center, double sums[4]);
void pgm_moments_init(pgm_moments *m, double center);                   /* center: a rough guess of the mean */
void pgm_moments_add(pgm_moments *m, size_t n, const double *x);
int pgm_moments_merge(pgm_moments *into, const pgm_moments *from);      /* centers must be equal */
pgm_summary pgm_moments_summary(const pgm_moments *m);

/* --- dense linear algebra ----------------------------------------------------
 * Factorizations return 0, a negative error, or k > 0 when pivot k (counting from 1) fails. */
void pgm_daxpy(size_t n, double a, const double *x, double *y);
void pgm_saxpy(size_t n, float a, const float *x, float *y);
void pgm_dscal(size_t n, double a, double *x);
/* C = alpha op(A) op(B) + beta C, with op(A) m x k and op(B) k x n. C must not overlap A or B. */
int pgm_dgemm(int transa, int transb, size_t m, size_t n, size_t k, double alpha, const double *a, size_t lda,
              const double *b, size_t ldb, double beta, double *c, size_t ldc);
int pgm_sgemm(int transa, int transb, size_t m, size_t n, size_t k, float alpha, const float *a, size_t lda,
              const float *b, size_t ldb, float beta, float *c, size_t ldc);
/* y = alpha op(A) x + beta y, with A m x n. */
void pgm_dgemv(int trans, size_t m, size_t n, double alpha, const double *a, size_t lda, const double *x, double beta, double *y);
int pgm_dpotrf(size_t n, double *a, size_t lda);                        /* A = L L'; uses and writes the lower triangle */
int pgm_dpotrs(size_t n, size_t nrhs, const double *l, size_t ldl, double *b, size_t ldb);
int pgm_dgetrf(size_t n, double *a, size_t lda, size_t *pivot);         /* P A = L U, partial pivoting */
int pgm_dgetrs(size_t n, size_t nrhs, const double *lu, size_t ldlu, const size_t *pivot, double *b, size_t ldb);
/* Least squares by Householder QR, m >= n, full rank. Overwrites a and b; the solution is b[0..n). */
int pgm_dgels(size_t m, size_t n, double *a, size_t lda, double *b);
/* Symmetric eigenproblem by Jacobi rotations, meant for n up to a few hundred. w ascending; row i of v is
 * the eigenvector of w[i]. Destroys a. */
int pgm_dsyev(size_t n, double *a, size_t lda, double *w, double *v, size_t ldv);

/* --- sparse and batched linear algebra ----------------------------------------- */
void pgm_dcsrmv(size_t rows, const int64_t *ptr, const int32_t *col, const double *val, const double *x, double *y);
/* Y = A X with nrhs right-hand sides (lanes) stored row-major. */
void pgm_dcsrmm(size_t rows, const int64_t *ptr, const int32_t *col, const double *val, const double *x, size_t ldx,
                size_t nrhs, double *y, size_t ldy);
/* Conjugate gradients with a diagonal preconditioner, A symmetric positive definite. x holds the first guess.
 * Stops at ||r|| <= rtol ||b||. iterations may be NULL. */
int pgm_dcg(size_t n, const int64_t *ptr, const int32_t *col, const double *val, const double *b, double *x,
            double rtol, size_t max_iterations, size_t *iterations);
/* LU of one small n x n matrix per lane, WITHOUT pivoting. quality[l] = min |pivot| / max |a|: solve lanes
 * with a small value again with pgm_dgetrf. */
void pgm_dlu_batch(size_t n, size_t lanes, double *a, double *quality);
void pgm_dlu_solve_batch(size_t n, size_t lanes, const double *lu, double *b);
/* Tridiagonal solve per lane without pivoting. sub[0] and sup[n-1] rows are ignored. work: n * lanes. */
void pgm_dtridiag_batch(size_t n, size_t lanes, const double *sub, const double *diag, const double *sup, double *rhs, double *work);

/* --- time stepping ------------------------------------------------------------- */
/* Exact Ornstein-Uhlenbeck step with a mean shift: y = b y + sd (z + delta). If logw is not NULL it gains
 * -delta z - delta^2 / 2, the log importance weight of the shift. */
void pgm_dou_step(size_t n, double b, double sd, double delta, const double *z, double *y, double *logw);
void pgm_sou_step(size_t n, float b, float sd, float delta, const float *z, float *y, double *logw);
/* First-order lag, exact for a constant target: y = target + (y - target) decay, decay = exp(-dt/tau). */
void pgm_drelax_step(size_t n, double decay, const double *target, double *y);
void pgm_srelax_step(size_t n, float decay, const float *target, float *y);
/* Building blocks of explicit Runge-Kutta methods; h has one step size per lane. */
void pgm_drk_combine(size_t nvar, size_t lanes, size_t m, const double *coef, const double *const *k, const double *h,
                     const double *y0, double *y);
void pgm_drk_error(size_t nvar, size_t lanes, size_t m, const double *coef, const double *const *k, const double *h,
                   const double *y0, const double *y1, double rtol, double atol, double *err);

/* dy/dt = f(t, y) for all lanes at once; t has one entry per lane. Return nonzero to stop. */
typedef int (*pgm_ode_batch)(void *ctx, size_t lanes, const double *t, const double *y, double *dydt);
/* Dormand-Prince 5(4) from t0 to t1 > t0 with separate step control and error test in every lane.
 * reached may be NULL; otherwise it receives the time each lane got to. */
int pgm_dopri5(pgm_ode_batch f, void *ctx, size_t nvar, size_t lanes, double t0, double t1, double h0, double rtol,
               double atol, size_t max_steps, double *y, double *reached);

/* M dy/dt = f(t, y) for one stiff system or index-1 DAE. */
typedef int (*pgm_ode)(void *ctx, double t, const double *y, double *f);
typedef int (*pgm_jac)(void *ctx, double t, const double *y, double *dfdy); /* row-major n x n */
/* RODAS3, a stiffly accurate Rosenbrock method of order 3. mass is the diagonal of M, with 0 for algebraic
 * equations, or NULL for the identity. jac may be NULL for finite differences. y must satisfy the algebraic
 * equations at t0. steps may be NULL. */
int pgm_rodas3(pgm_ode f, pgm_jac jac, void *ctx, size_t n, const double *mass, double t0, double t1, double h0,
               double rtol, double atol, size_t max_steps, double *y, size_t *steps);

/* --- bit sets: bit i is in word i / 64 ------------------------------------------- */
void pgm_dlt_bits(size_t n, const double *x, const double *y, uint64_t *bits);  /* x[i] < y[i]; clears spare bits */
void pgm_slt_bits(size_t n, const float *x, const float *y, uint64_t *bits);
uint64_t pgm_popcount(size_t words, const uint64_t *bits);
size_t pgm_bit_indices(size_t words, const uint64_t *bits, uint32_t *index);    /* returns how many */
/* Copy the selected elements together; returns how many. out needs room for n and must not be x. */
size_t pgm_dpack(size_t n, const double *x, const uint64_t *bits, double *out);
size_t pgm_spack(size_t n, const float *x, const uint64_t *bits, float *out);
/* Count failures per scenario: count holds `planes` bit planes of `words` words, zeroed first. Adding one
 * component's bits returns nonzero if a counter overflowed. Then test count >= k for every scenario. */
uint64_t pgm_bits_count_add(size_t words, size_t planes, uint64_t *count, const uint64_t *bits);
void pgm_bits_count_ge(size_t words, size_t planes, const uint64_t *count, uint64_t k, uint64_t *out);

/* Linear interpolation in table[0..m), m >= 2, at (x - x0) * inv_dx; clamps at the ends. */
void pgm_dlut(size_t n, const double *x, double x0, double inv_dx, size_t m, const double *table, double *y);
void pgm_slut(size_t n, const float *x, float x0, float inv_dx, size_t m, const float *table, float *y);

/* --- losses and training ------------------------------------------------------------
 * Losses return a weighted sum; w and grad may be NULL; grad is with respect to eta or q. */
double pgm_dlogistic_nll(size_t n, const double *eta, const double *y, const double *w, double *grad);
/* Poisson and point-process likelihood, log y! omitted. Put log(exposure) into eta. */
double pgm_dpoisson_nll(size_t n, const double *eta, const double *y, const double *w, double *grad);
double pgm_dpinball(size_t n, double tau, const double *q, const double *y, double *grad);
void pgm_dcrps_normal(size_t n, const double *mu, const double *sigma, const double *y, double *crps);
void pgm_dsoftmax(size_t rows, size_t cols, const double *x, size_t ldx, double *y, size_t ldy);
void pgm_dadam(size_t n, const double *g, double *m, double *v, double *p, double lr, double b1, double b2, double eps, uint64_t t);
void pgm_sadam(size_t n, const float *g, float *m, float *v, float *p, float lr, float b1, float b2, float eps, uint64_t t); /* t from 1 */
/* Independent scalar random-walk Kalman filters: state variance grows by q, observation variance r.
 * z[i] = NaN means no observation. loglik may be NULL. */
void pgm_dkalman_step(size_t n, const double *z, const double *q, const double *r, double *mean, double *var, double *loglik);

#ifdef __cplusplus
}
#endif
#endif
