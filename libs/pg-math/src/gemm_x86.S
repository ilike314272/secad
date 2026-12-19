/* Matrix-multiply inner kernels for AVX2 (Alder Lake) and AVX-512 (EPYC), in Intel syntax.
 * Twelve accumulators keep two FMA units busy at a latency of four cycles. */
    .intel_syntax noprefix
    .text

#define PASTE(a, b) a##b

#define NAME pgm_dtile_avx2
#define V(n) PASTE(ymm, n)
#define VB 32
#define SZ 8
#define SHIFT 3
#define LOAD vmovupd
#define BCAST vbroadcastsd
#define FMA vfmadd231pd
#define MUL vmulpd
#define ADD vaddpd
#include "gemm_tile.inc"

#define NAME pgm_stile_avx2
#define V(n) PASTE(ymm, n)
#define VB 32
#define SZ 4
#define SHIFT 2
#define LOAD vmovups
#define BCAST vbroadcastss
#define FMA vfmadd231ps
#define MUL vmulps
#define ADD vaddps
#include "gemm_tile.inc"

#define NAME pgm_dtile_avx512
#define V(n) PASTE(zmm, n)
#define VB 64
#define SZ 8
#define SHIFT 3
#define LOAD vmovupd
#define BCAST vbroadcastsd
#define FMA vfmadd231pd
#define MUL vmulpd
#define ADD vaddpd
#include "gemm_tile.inc"

#define NAME pgm_stile_avx512
#define V(n) PASTE(zmm, n)
#define VB 64
#define SZ 4
#define SHIFT 2
#define LOAD vmovups
#define BCAST vbroadcastss
#define FMA vfmadd231ps
#define MUL vmulps
#define ADD vaddps
#include "gemm_tile.inc"

#ifdef __ELF__
    .section .note.GNU-stack, "", @progbits
#endif
