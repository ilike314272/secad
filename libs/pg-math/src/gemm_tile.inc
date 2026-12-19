/* Body of one 6-row GEMM tile. Included by gemm_x86.S once per precision and register width, so the
 * AVX-512 tiles are the same code as the AVX2 tiles with wider registers.
 *
 * void NAME(int64 k, const T *a, const T *b, T *c, int64 ldc, const T *alpha)     System V convention
 *           rdi      rsi         rdx         rcx   r8         r9
 * C[6][2V] += alpha * A B, with A packed 6 per step and B packed 2V per step.
 * Uses only registers the caller does not expect to survive, and no stack. */
    .globl NAME
    .p2align 6
NAME:
    shl r8, SHIFT
    vxorps xmm4, xmm4, xmm4
    vxorps xmm5, xmm5, xmm5
    vxorps xmm6, xmm6, xmm6
    vxorps xmm7, xmm7, xmm7
    vxorps xmm8, xmm8, xmm8
    vxorps xmm9, xmm9, xmm9
    vxorps xmm10, xmm10, xmm10
    vxorps xmm11, xmm11, xmm11
    vxorps xmm12, xmm12, xmm12
    vxorps xmm13, xmm13, xmm13
    vxorps xmm14, xmm14, xmm14
    vxorps xmm15, xmm15, xmm15
    lea rax, [rcx + r8*2]
    prefetcht0 [rcx]
    prefetcht0 [rcx + r8]
    prefetcht0 [rax]
    prefetcht0 [rax + r8]
    prefetcht0 [rax + r8*2]
    test rdi, rdi
    jle 2f
    .p2align 5
1:
    LOAD V(0), [rdx]
    LOAD V(1), [rdx + VB]
    BCAST V(2), [rsi]
    BCAST V(3), [rsi + SZ]
    FMA V(4), V(0), V(2)
    FMA V(5), V(1), V(2)
    FMA V(6), V(0), V(3)
    FMA V(7), V(1), V(3)
    BCAST V(2), [rsi + 2*SZ]
    BCAST V(3), [rsi + 3*SZ]
    FMA V(8), V(0), V(2)
    FMA V(9), V(1), V(2)
    FMA V(10), V(0), V(3)
    FMA V(11), V(1), V(3)
    BCAST V(2), [rsi + 4*SZ]
    BCAST V(3), [rsi + 5*SZ]
    FMA V(12), V(0), V(2)
    FMA V(13), V(1), V(2)
    FMA V(14), V(0), V(3)
    FMA V(15), V(1), V(3)
    add rsi, 6*SZ
    add rdx, 2*VB
    dec rdi
    jnz 1b
2:
    BCAST V(3), [r9]
#define ROW(p, q) \
    MUL V(p), V(p), V(3); \
    MUL V(q), V(q), V(3); \
    ADD V(p), V(p), [rcx]; \
    ADD V(q), V(q), [rcx + VB]; \
    LOAD [rcx], V(p); \
    LOAD [rcx + VB], V(q); \
    add rcx, r8
    ROW(4, 5)
    ROW(6, 7)
    ROW(8, 9)
    ROW(10, 11)
    ROW(12, 13)
    ROW(14, 15)
#undef ROW
    vzeroupper
    ret
#undef NAME
#undef V
#undef VB
#undef SZ
#undef SHIFT
#undef LOAD
#undef BCAST
#undef FMA
#undef MUL
#undef ADD
