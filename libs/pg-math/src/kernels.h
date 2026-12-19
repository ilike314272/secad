/* Internal: the table of kernels that each instruction set fills in. */
#ifndef PGM_KERNELS_H
#define PGM_KERNELS_H
#include <stddef.h>
#include <stdint.h>

/* The assembly uses one calling convention on Windows and Linux. */
#define PGM_SYSV __attribute__((sysv_abi))
typedef PGM_SYSV void (*pgm_dtile)(int64_t k, const double *a, const double *b, double *c, int64_t ldc, const double *alpha);
typedef PGM_SYSV void (*pgm_stile)(int64_t k, const float *a, const float *b, float *c, int64_t ldc, const float *alpha);

typedef struct pgm_table {
#define K(ret, name, params, args) ret(*name) params;
#include "kernels.def"
#undef K
    int dnr, snr; /* GEMM tile widths; every tile has 6 rows */
    pgm_dtile dtile;
    pgm_stile stile;
    pgm_dtile dtile_c; /* compiled versions, for comparison with the assembly */
    pgm_stile stile_c;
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
#ifdef __cplusplus
}
#endif
#endif
