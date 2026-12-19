/* Inner loops over scenario lanes for AVX2 (Alder Lake) and AVX-512 (EPYC), in Intel syntax. The compiled
 * versions in kernels.inl do the same arithmetic in the same order; the tests compare the bits. */
    .intel_syntax noprefix
    .text

#define PASTE2(a, b) a##b
#define PASTE(a, b) PASTE2(a, b)

    .p2align 6
pgm_count8:
    .quad 0, 1, 2, 3, 4, 5, 6, 7

#define ISA(name) PASTE(name, _avx2)
#define V(n) PASTE(ymm, n)
#define VB 32
#include "lanes.inc"
#undef ISA
#undef V
#undef VB

#define ISA(name) PASTE(name, _avx512)
#define V(n) PASTE(zmm, n)
#define VB 64
#include "lanes.inc"

#ifdef __ELF__
    .section .note.GNU-stack, "", @progbits
#endif
