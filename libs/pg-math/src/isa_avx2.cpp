#define PGM_ISA pgm_avx2
#define PGM_BACKEND "vec_avx2.hpp"
#define PGM_NR 1
#define PGM_TABLE pgm_table_avx2
#ifdef PGM_USE_ASM
#define PGM_DTILE pgm_dtile_avx2
#define PGM_STILE pgm_stile_avx2
#define PGM_LANE(name) pgm_##name##_avx2
#endif
#include <immintrin.h>  // before kernels.inl opens its namespace
#include "kernels.inl"
