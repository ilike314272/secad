#define PGM_ISA pgm_avx512
#define PGM_BACKEND "vec_avx512.hpp"
#define PGM_NR 2
#define PGM_TABLE pgm_table_avx512
#if defined(PGM_USE_ASM) && !defined(PGM_EMULATE_AVX512)
#define PGM_DTILE pgm_dtile_avx512
#define PGM_STILE pgm_stile_avx512
#define PGM_LANE(name) pgm_##name##_avx512
#endif
#ifndef PGM_EMULATE_AVX512  // the tests supply plain-C versions instead
#include <immintrin.h>      // before kernels.inl opens its namespace
#endif
#include "kernels.inl"
