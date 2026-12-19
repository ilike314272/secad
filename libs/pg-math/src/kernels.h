/* Internal: the table of kernels that each instruction set fills in. */
#ifndef PGM_KERNELS_H
#define PGM_KERNELS_H
#include <stddef.h>
#include <stdint.h>

#include "pgmath/pgmath.h"

/* The assembly uses one calling convention on Windows and Linux. */
#define PGM_SYSV __attribute__((sysv_abi))
typedef PGM_SYSV void (*pgm_dtile)(int64_t k, const double *a, const double *b, double *c, int64_t ldc, const double *alpha);
typedef PGM_SYSV void (*pgm_stile)(int64_t k, const float *a, const float *b, float *c, int64_t ldc, const float *alpha);

/* Inner loops over scenario lanes that also exist in assembly (lanes.inc): L(name, (parameters)). */
typedef struct { const int64_t *lp; const int32_t *li; double *lx; } pgm_l8;  /* li: byte offsets of rows of 8 lanes */
typedef struct { const double *h, *y0; double *y; } pgm_rk8;
#define PGM_LANES(L) \
    L(lu8_eliminate, (const int32_t *ui, int64_t count, double *x, const double *w, double *rhs, const pgm_l8 *l)) \
    L(lu8_back, (int64_t rows, const pgm_l8 *l, double *w)) \
    L(sparse32, (int64_t count, const int32_t *idx, const double *val, const double *w, int64_t stride, double *y, double scale)) \
    L(swing8, (int64_t n, const double *g, const double *b, const double *s, const double *c, int64_t stride, double *out)) \
    L(rk8, (int64_t blocks, int64_t m, const double *coef, const double *const *k, int64_t at, const pgm_rk8 *a)) \
    L(philox, (int64_t chunks, uint64_t block, const uint64_t key[20], uint64_t *out, uint64_t step, uint64_t entity))

typedef struct pgm_table {
#define K(ret, name, params, args) ret(*name) params;
#include "kernels.def"
#undef K
    int dnr, snr; /* GEMM tile widths; every tile has 6 rows */
    pgm_dtile dtile;
    pgm_stile stile;
    pgm_dtile dtile_c; /* compiled versions, for comparison with the assembly */
    pgm_stile stile_c;
#define L(name, params) PGM_SYSV void(*name) params; PGM_SYSV void(*name##_c) params;
    PGM_LANES(L)
#undef L
} pgm_table;

#ifdef __cplusplus
extern "C" {
#endif
extern const pgm_table pgm_table_scalar, pgm_table_avx2, pgm_table_avx512;
const pgm_table *pgm_kernels(void);
PGM_SYSV void pgm_dtile_avx2(int64_t, const double *, const double *, double *, int64_t, const double *);
PGM_SYSV void pgm_stile_avx2(int64_t, const float *, const float *, float *, int64_t, const float *);
PGM_SYSV void pgm_dtile_avx512(int64_t, const double *, const double *, double *, int64_t, const double *);
PGM_SYSV void pgm_stile_avx512(int64_t, const float *, const float *, float *, int64_t, const float *);
#define L(name, params) PGM_SYSV void pgm_##name##_avx2 params; PGM_SYSV void pgm_##name##_avx512 params;
PGM_LANES(L)
#undef L
#ifdef __cplusplus
}
#endif
#endif
