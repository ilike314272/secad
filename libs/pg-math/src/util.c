/* Memory, moments, weights and other small pieces in plain C. */
#include "kernels.h"
#include "pgmath/pgmath.h"

#include <math.h>
#include <stdlib.h>
#ifdef _WIN32
#include <malloc.h>
#endif

void *pgm_alloc(size_t bytes) {
    if (bytes > SIZE_MAX - 63) return NULL;
    bytes = (bytes + 63) / 64 * 64;
#ifdef _WIN32
    return _aligned_malloc(bytes ? bytes : 64, 64);
#else
    return aligned_alloc(64, bytes ? bytes : 64);
#endif
}

void pgm_free(void *p) {
#ifdef _WIN32
    _aligned_free(p);
#else
    free(p);
#endif
}

void pgm_philox4x32(const uint32_t counter[4], const uint32_t key[2], uint32_t out[4]) {
    uint32_t c0 = counter[0], c1 = counter[1], c2 = counter[2], c3 = counter[3], k0 = key[0], k1 = key[1];
    for (int r = 0; r < 10; ++r, k0 += 0x9E3779B9u, k1 += 0xBB67AE85u) {
        const uint64_t p0 = (uint64_t)0xD2511F53u * c0, p1 = (uint64_t)0xCD9E8D57u * c2;
        c0 = (uint32_t)(p1 >> 32) ^ c1 ^ k0;
        c1 = (uint32_t)p1;
        c2 = (uint32_t)(p0 >> 32) ^ c3 ^ k1;
        c3 = (uint32_t)p0;
    }
    out[0] = c0; out[1] = c1; out[2] = c2; out[3] = c3;
}

double pgm_ess(size_t n, const double *logw) {
    if (n == 0) return 0;
    const pgm_table *k = pgm_kernels();
    const double d = 2 * k->dlogsumexp(n, logw, 1) - k->dlogsumexp(n, logw, 2);
    double r;
    k->dexp(1, &d, &r);
    return r;
}

void pgm_moments_init(pgm_moments *m, double center) {
    *m = (pgm_moments){0, center, {0, 0, 0, 0}};
}
void pgm_moments_add(pgm_moments *m, size_t n, const double *x) {
    double s[4];
    pgm_kernels()->dmoment_sums(n, x, m->center, s);
    m->n += n;
    for (int i = 0; i < 4; ++i) m->s[i] += s[i];
}
int pgm_moments_merge(pgm_moments *into, const pgm_moments *from) {
    if (into->center != from->center) return PGM_ERR_ARG;
    into->n += from->n;
    for (int i = 0; i < 4; ++i) into->s[i] += from->s[i];
    return PGM_OK;
}
pgm_summary pgm_moments_summary(const pgm_moments *m) {
    const double n = (double)m->n, a = m->s[0] / n, r2 = m->s[1] / n, r3 = m->s[2] / n, r4 = m->s[3] / n;
    const double m2 = r2 - a * a, m3 = r3 - 3 * a * r2 + 2 * a * a * a, m4 = r4 - 4 * a * r3 + 6 * a * a * r2 - 3 * a * a * a * a;
    pgm_summary s = {m->center + a, m2 * n / (n - 1), m3 / (m2 * sqrt(m2)), m4 / (m2 * m2) - 3};
    return s;
}

size_t pgm_bit_indices(size_t words, const uint64_t *bits, uint32_t *index) {
    size_t k = 0;
    for (size_t w = 0; w < words; ++w)
        for (uint64_t b = bits[w]; b; b &= b - 1) index[k++] = (uint32_t)(w * 64 + (size_t)__builtin_ctzll(b));
    return k;
}

void pgm_dsoftmax(size_t rows, size_t cols, const double *x, size_t ldx, double *y, size_t ldy) {
    const pgm_table *k = pgm_kernels();
    for (size_t r = 0; r < rows; ++r) {
        const double total = k->dlogsumexp(cols, x + r * ldx, 1);
        for (size_t c = 0; c < cols; ++c) y[r * ldy + c] = x[r * ldx + c] - total;
        k->dexp(cols, y + r * ldy, y + r * ldy);
    }
}
