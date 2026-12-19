/* Dense and sparse linear algebra in plain C on top of the dispatched kernels. Row-major throughout. */
#include "kernels.h"
#include "pgmath/pgmath.h"

#include <math.h>
#include <string.h>

#define MR 6
#define KC 256  /* 256 x 16 doubles of packed B fit the L1 cache of both target CPUs */
#define MC 96
#define NC 3072
#define NB 64   /* panel width of the factorizations */

#define T double
#define GEMM pgm_dgemm
#define PACK dpack_panels
#define NR dnr
#define TILE dtile
#include "gemm.inc"
#define T float
#define GEMM pgm_sgemm
#define PACK spack_panels
#define NR snr
#define TILE stile
#include "gemm.inc"

void pgm_dgemv(int trans, size_t m, size_t n, double alpha, const double *a, size_t lda, const double *x, double beta, double *y) {
    const pgm_table *k = pgm_kernels();
    if (!trans) {
        for (size_t i = 0; i < m; ++i) y[i] = (beta == 0 ? 0 : beta * y[i]) + alpha * k->ddot(n, a + i * lda, x);
        return;
    }
    for (size_t j = 0; j < n; ++j) y[j] = beta == 0 ? 0 : beta * y[j];
    for (size_t i = 0; i < m; ++i) k->daxpy(n, alpha * x[i], a + i * lda, y);
}

int pgm_dpotrf(size_t n, double *a, size_t lda) {
    const pgm_table *kt = pgm_kernels();
    for (size_t j = 0; j < n; j += NB) {
        const size_t jb = n - j < NB ? n - j : NB;
        /* Subtract the finished columns from this block column, then factor it with short dot products. */
        double top[NB * NB];
        for (size_t i = 0; i < jb; ++i) memcpy(top + i * NB, a + (j + i) * lda + j, jb * sizeof(double));
        if (j) {
            const int e1 = pgm_dgemm(0, 1, jb, jb, j, -1, a + j * lda, lda, a + j * lda, lda, 1, top, NB);
            const int e2 = pgm_dgemm(0, 1, n - j - jb, jb, j, -1, a + (j + jb) * lda, lda, a + j * lda, lda, 1, a + (j + jb) * lda + j, lda);
            if (e1 || e2) return PGM_ERR_MEMORY;
        }
        for (size_t i = 0; i < jb; ++i) memcpy(a + (j + i) * lda + j, top + i * NB, (i + 1) * sizeof(double));
        for (size_t i = j; i < n; ++i) {
            double *ri = a + i * lda + j;
            const size_t w = i - j < jb ? i - j : jb;
            for (size_t c = 0; c < w; ++c) {
                const double *rc = a + (j + c) * lda + j;
                ri[c] = (ri[c] - kt->ddot(c, ri, rc)) / rc[c];
            }
            if (w < jb) {
                const double d = ri[w] - kt->ddot(w, ri, ri);
                if (!(d > 0)) return (int)(i + 1);
                ri[w] = sqrt(d);
            }
        }
    }
    return PGM_OK;
}

/* Solve with a triangle of t, overwriting b. lower: forward substitution; trans: use the transpose of t. */
static void trsm(int lower, int trans, int unit, size_t n, size_t nrhs, const double *t, size_t ldt, double *b, size_t ldb) {
    const pgm_table *k = pgm_kernels();
    const int forward = lower != trans;
    for (size_t s = 0; s < n; ++s) {
        const size_t i = forward ? s : n - 1 - s;
        const size_t lo = forward ? 0 : i + 1, cnt = forward ? i : n - 1 - i;
        double *bi = b + i * ldb;
        if (nrhs == 1 && ldb == 1 && !trans) {
            *bi -= k->ddot(cnt, t + i * ldt + lo, b + lo);
        } else {
            for (size_t c = lo; c < lo + cnt; ++c) k->daxpy(nrhs, -(trans ? t[c * ldt + i] : t[i * ldt + c]), b + c * ldb, bi);
        }
        if (!unit)
            for (size_t r = 0; r < nrhs; ++r) bi[r] /= t[i * ldt + i];
    }
}

int pgm_dpotrs(size_t n, size_t nrhs, const double *l, size_t ldl, double *b, size_t ldb) {
    trsm(1, 0, 0, n, nrhs, l, ldl, b, ldb);
    trsm(1, 1, 0, n, nrhs, l, ldl, b, ldb);
    return PGM_OK;
}

static void swap_rows(size_t n, double *x, double *y) {
    for (size_t i = 0; i < n; ++i) { const double v = x[i]; x[i] = y[i]; y[i] = v; }
}

int pgm_dgetrf(size_t n, double *a, size_t lda, size_t *pivot) {
    const pgm_table *kt = pgm_kernels();
    for (size_t j = 0; j < n; j += NB) {
        const size_t jb = n - j < NB ? n - j : NB, end = j + jb;
        for (size_t c = j; c < end; ++c) {
            size_t p = c;
            for (size_t i = c + 1; i < n; ++i) if (fabs(a[i * lda + c]) > fabs(a[p * lda + c])) p = i;
            pivot[c] = p;
            if (!(fabs(a[p * lda + c]) > 0)) return (int)(c + 1);
            if (p != c) swap_rows(n, a + c * lda, a + p * lda);
            for (size_t i = c + 1; i < n; ++i) {
                const double l = a[i * lda + c] /= a[c * lda + c];
                kt->daxpy(end - c - 1, -l, a + c * lda + c + 1, a + i * lda + c + 1);
            }
        }
        if (end < n) {
            trsm(1, 0, 1, jb, n - end, a + j * lda + j, lda, a + j * lda + end, lda);
            if (pgm_dgemm(0, 0, n - end, n - end, jb, -1, a + end * lda + j, lda, a + j * lda + end, lda, 1, a + end * lda + end, lda))
                return PGM_ERR_MEMORY;
        }
    }
    return PGM_OK;
}

int pgm_dgetrs(size_t n, size_t nrhs, const double *lu, size_t ldlu, const size_t *pivot, double *b, size_t ldb) {
    for (size_t i = 0; i < n; ++i) if (pivot[i] != i) swap_rows(nrhs, b + i * ldb, b + pivot[i] * ldb);
    trsm(1, 0, 1, n, nrhs, lu, ldlu, b, ldb);
    trsm(0, 0, 0, n, nrhs, lu, ldlu, b, ldb);
    return PGM_OK;
}

int pgm_dgels(size_t m, size_t n, double *a, size_t lda, double *b) {
    const pgm_table *kt = pgm_kernels();
    if (m < n) return PGM_ERR_ARG;
    double *v = pgm_alloc((m + n + 1) * sizeof(double)), *w = v + m, biggest = 0;
    if (!v) return PGM_ERR_MEMORY;
    for (size_t c = 0; c < n; ++c) {
        for (size_t i = c; i < m; ++i) v[i] = a[i * lda + c];
        const double norm = sqrt(kt->ddot(m - c, v + c, v + c));
        if (norm > biggest) biggest = norm;
        if (!(norm > biggest * 1e-14)) { pgm_free(v); return (int)(c + 1); }  /* column depends on the others */
        const double alpha = v[c] > 0 ? -norm : norm;
        v[c] -= alpha;
        const double tau = 2 / kt->ddot(m - c, v + c, v + c), vb = kt->ddot(m - c, v + c, b + c);
        kt->daxpy(m - c, -tau * vb, v + c, b + c);
        const size_t rest = n - c - 1;
        memset(w, 0, rest * sizeof(double));
        for (size_t i = c; i < m; ++i) kt->daxpy(rest, v[i], a + i * lda + c + 1, w);
        for (size_t i = c; i < m; ++i) kt->daxpy(rest, -tau * v[i], w, a + i * lda + c + 1);
        a[c * lda + c] = alpha;
    }
    trsm(0, 0, 0, n, 1, a, lda, b, 1);
    pgm_free(v);
    return PGM_OK;
}

static void rotate(size_t n, double c, double s, double *x, double *y) {
    for (size_t i = 0; i < n; ++i) {
        const double p = x[i], q = y[i];
        x[i] = c * p - s * q;
        y[i] = s * p + c * q;
    }
}

int pgm_dsyev(size_t n, double *a, size_t lda, double *w, double *v, size_t ldv) {
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) v[i * ldv + j] = i == j;
    int sweep = 0;
    for (; sweep < 60; ++sweep) {
        double off = 0, diag = 0;
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j) *(i == j ? &diag : &off) += a[i * lda + j] * a[i * lda + j];
        if (!(off > 1e-32 * diag)) break;
        for (size_t p = 0; p + 1 < n; ++p)
            for (size_t q = p + 1; q < n; ++q) {
                const double apq = a[p * lda + q];
                if (apq == 0) continue;
                const double th = (a[q * lda + q] - a[p * lda + p]) / (2 * apq);
                const double t = (th >= 0 ? 1 : -1) / (fabs(th) + sqrt(th * th + 1)), c = 1 / sqrt(t * t + 1), s = t * c;
                for (size_t i = 0; i < n; ++i) {
                    const double x = a[i * lda + p], y = a[i * lda + q];
                    a[i * lda + p] = c * x - s * y;
                    a[i * lda + q] = s * x + c * y;
                }
                rotate(n, c, s, a + p * lda, a + q * lda);
                a[p * lda + q] = a[q * lda + p] = 0;
                rotate(n, c, s, v + p * ldv, v + q * ldv);
            }
    }
    for (size_t i = 0; i < n; ++i) w[i] = a[i * lda + i];
    for (size_t i = 0; i < n; ++i) {  /* selection sort: few swaps of whole vectors */
        size_t k = i;
        for (size_t j = i + 1; j < n; ++j) if (w[j] < w[k]) k = j;
        if (k != i) {
            const double x = w[i]; w[i] = w[k]; w[k] = x;
            swap_rows(n, v + i * ldv, v + k * ldv);
        }
    }
    return sweep < 60 ? PGM_OK : PGM_ERR_CONVERGENCE;
}

void pgm_dcsrmv(size_t rows, const int64_t *ptr, const int32_t *col, const double *val, const double *x, double *y) {
    for (size_t r = 0; r < rows; ++r) {  /* grid matrices have a handful of entries per row: scalar is best */
        double s = 0;
        for (int64_t k = ptr[r]; k < ptr[r + 1]; ++k) s += val[k] * x[col[k]];
        y[r] = s;
    }
}

int pgm_dcg(size_t n, const int64_t *ptr, const int32_t *col, const double *val, const double *b, double *x, double rtol,
            size_t max_iterations, size_t *iterations) {
    const pgm_table *k = pgm_kernels();
    double *r = pgm_alloc((4 * n + 1) * sizeof(double)), *p = r + n, *q = p + n, *inv = q + n;
    if (!r) return PGM_ERR_MEMORY;
    int status = PGM_ERR_CONVERGENCE;
    for (size_t i = 0; i < n; ++i) {
        inv[i] = 1;
        for (int64_t e = ptr[i]; e < ptr[i + 1]; ++e) if ((size_t)col[e] == i && val[e] != 0) inv[i] = 1 / val[e];
    }
    pgm_dcsrmv(n, ptr, col, val, x, r);
    for (size_t i = 0; i < n; ++i) r[i] = b[i] - r[i];
    const double stop = rtol * rtol * k->ddot(n, b, b);
    double rz = 0;
    size_t it = 0;
    for (;; ++it) {
        if (k->ddot(n, r, r) <= stop) { status = PGM_OK; break; }
        if (it == max_iterations) break;
        for (size_t i = 0; i < n; ++i) q[i] = inv[i] * r[i];
        const double next = k->ddot(n, r, q), beta = it ? next / rz : 0;
        rz = next;
        for (size_t i = 0; i < n; ++i) p[i] = it ? q[i] + beta * p[i] : q[i];
        pgm_dcsrmv(n, ptr, col, val, p, q);
        const double pq = k->ddot(n, p, q);
        if (!(pq > 0)) break;  /* not positive definite */
        k->daxpy(n, rz / pq, p, x);
        k->daxpy(n, -rz / pq, q, r);
    }
    if (iterations) *iterations = it;
    pgm_free(r);
    return status;
}
