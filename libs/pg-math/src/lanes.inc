/* Included by lanes_x86.S once per register width. Eight lanes are two ymm registers or one zmm register;
 * HI(...) is the second ymm half and vanishes for AVX-512. System V convention on every system, so xmm6-15
 * are free to use; rbx, rbp and r12-r15 are restored. */
#if VB == 32
#define HI(...) __VA_ARGS__
#else
#define HI(...)
#endif

/* Eliminate one row from eight matrices that share a pattern:
 *   for each q < count: i = ui[q], u = x[i], x[i] = 0, rhs -= u w[i], and x[r] -= u lx[r] over column i of L.
 * void lu8_eliminate(const int32 *ui, int64 count, double *x, const double *w, double *rhs, const pgm_l8 *l)
 *                    rdi              rsi          rdx        rcx              r8           r9
 * l = { const int64 *lp; const int32 *li; double *lx }; li holds byte offsets into x. */
    .globl ISA(pgm_lu8_eliminate)
    .p2align 6
ISA(pgm_lu8_eliminate):
    push rbx
    push rbp
    push r12
    push r13
    mov r10, [r9 + 8]
    mov r11, [r9 + 16]
    mov r9, [r9]
    vxorps xmm15, xmm15, xmm15
    vmovupd V(0), [r8]
    HI(vmovupd V(1), [r8 + 32])
    test rsi, rsi
    jle 9f
    .p2align 5
1:  movsxd rbx, dword ptr [rdi]
    add rdi, 4
    mov r12, [r9 + rbx*8]
    mov r13, [r9 + rbx*8 + 8]
    shl rbx, 6
    vmovupd V(2), [rdx + rbx]
    HI(vmovupd V(3), [rdx + rbx + 32])
    vmovupd [rdx + rbx], V(15)
    HI(vmovupd [rdx + rbx + 32], V(15))
    vfnmadd231pd V(0), V(2), [rcx + rbx]
    HI(vfnmadd231pd V(1), V(3), [rcx + rbx + 32])
    mov rbp, r12
    shl rbp, 6
    add rbp, r11
    sub r13, r12
    lea r12, [r10 + r12*4]
    sub r13, 2
    jl 3f
    .p2align 5
2:  mov eax, [r12]
    mov ebx, [r12 + 4]
    vmovupd V(4), [rdx + rax]
    HI(vmovupd V(5), [rdx + rax + 32])
    vmovupd V(6), [rdx + rbx]
    HI(vmovupd V(7), [rdx + rbx + 32])
    vfnmadd231pd V(4), V(2), [rbp]
    HI(vfnmadd231pd V(5), V(3), [rbp + 32])
    vfnmadd231pd V(6), V(2), [rbp + 64]
    HI(vfnmadd231pd V(7), V(3), [rbp + 96])
    vmovupd [rdx + rax], V(4)
    HI(vmovupd [rdx + rax + 32], V(5))
    vmovupd [rdx + rbx], V(6)
    HI(vmovupd [rdx + rbx + 32], V(7))
    add r12, 8
    sub rbp, -128
    sub r13, 2
    jge 2b
3:  cmp r13, -1
    jne 4f
    mov eax, [r12]
    vmovupd V(4), [rdx + rax]
    HI(vmovupd V(5), [rdx + rax + 32])
    vfnmadd231pd V(4), V(2), [rbp]
    HI(vfnmadd231pd V(5), V(3), [rbp + 32])
    vmovupd [rdx + rax], V(4)
    HI(vmovupd [rdx + rax + 32], V(5))
4:  dec rsi
    jnz 1b
9:  vmovupd [r8], V(0)
    HI(vmovupd [r8 + 32], V(1))
    vzeroupper
    pop r13
    pop r12
    pop rbp
    pop rbx
    ret

/* Back substitution for eight matrices: for k = rows-1 .. 0: w[k] -= sum over column k of L of lx[r] w[li[r]].
 * Odd and even entries are summed apart, then joined, which halves the wait on each addition.
 * void lu8_back(int64 rows, const pgm_l8 *l, double *w)
 *               rdi         rsi              rdx */
    .globl ISA(pgm_lu8_back)
    .p2align 6
ISA(pgm_lu8_back):
    push rbx
    mov r8, [rsi]
    mov r9, [rsi + 8]
    mov r10, [rsi + 16]
    mov rsi, rdi
    shl rsi, 6
    add rsi, rdx
    .p2align 5
1:  dec rdi
    jl 9f
    sub rsi, 64
    mov r11, [r8 + rdi*8]
    mov rcx, [r8 + rdi*8 + 8]
    sub rcx, r11
    jle 1b
    lea rbx, [r9 + r11*4]
    shl r11, 6
    add r11, r10
    vmovupd V(0), [rsi]
    HI(vmovupd V(1), [rsi + 32])
    vxorps xmm2, xmm2, xmm2
    HI(vxorps xmm3, xmm3, xmm3)
    sub rcx, 2
    jl 3f
    .p2align 5
2:  mov eax, [rbx]
    vmovupd V(4), [r11]
    HI(vmovupd V(5), [r11 + 32])
    vfnmadd231pd V(0), V(4), [rdx + rax]
    HI(vfnmadd231pd V(1), V(5), [rdx + rax + 32])
    mov eax, [rbx + 4]
    vmovupd V(6), [r11 + 64]
    HI(vmovupd V(7), [r11 + 96])
    vfnmadd231pd V(2), V(6), [rdx + rax]
    HI(vfnmadd231pd V(3), V(7), [rdx + rax + 32])
    add rbx, 8
    sub r11, -128
    sub rcx, 2
    jge 2b
3:  cmp rcx, -1
    jne 4f
    mov eax, [rbx]
    vmovupd V(4), [r11]
    HI(vmovupd V(5), [r11 + 32])
    vfnmadd231pd V(0), V(4), [rdx + rax]
    HI(vfnmadd231pd V(1), V(5), [rdx + rax + 32])
4:  vaddpd V(0), V(0), V(2)
    HI(vaddpd V(1), V(1), V(3))
    vmovupd [rsi], V(0)
    HI(vmovupd [rsi + 32], V(1))
    jmp 1b
9:  vzeroupper
    pop rbx
    ret

/* 32 lanes of y = (y - sum over q of val[q] * w[idx[q] * stride + lane]) * scale, one matrix for all lanes.
 * void sparse32(int64 count, const int32 *idx, const double *val, const double *w, int64 stride, double *y, double scale)
 *               rdi          rsi              rdx                rcx              r8             r9         xmm0 */
    .globl ISA(pgm_sparse32)
    .p2align 6
ISA(pgm_sparse32):
    vbroadcastsd V(15), xmm0
    vmovupd V(0), [r9]
    vmovupd V(1), [r9 + VB]
    vmovupd V(2), [r9 + 2*VB]
    vmovupd V(3), [r9 + 3*VB]
    HI(vmovupd V(4), [r9 + 4*VB])
    HI(vmovupd V(5), [r9 + 5*VB])
    HI(vmovupd V(6), [r9 + 6*VB])
    HI(vmovupd V(7), [r9 + 7*VB])
    shl r8, 3
    test rdi, rdi
    jle 2f
    .p2align 5
1:  movsxd rax, dword ptr [rsi]
    vbroadcastsd V(8), qword ptr [rdx]
    imul rax, r8
    vfnmadd231pd V(0), V(8), [rcx + rax]
    vfnmadd231pd V(1), V(8), [rcx + rax + VB]
    vfnmadd231pd V(2), V(8), [rcx + rax + 2*VB]
    vfnmadd231pd V(3), V(8), [rcx + rax + 3*VB]
    HI(vfnmadd231pd V(4), V(8), [rcx + rax + 4*VB])
    HI(vfnmadd231pd V(5), V(8), [rcx + rax + 5*VB])
    HI(vfnmadd231pd V(6), V(8), [rcx + rax + 6*VB])
    HI(vfnmadd231pd V(7), V(8), [rcx + rax + 7*VB])
    add rsi, 4
    add rdx, 8
    dec rdi
    jnz 1b
2:  vmulpd V(0), V(0), V(15)
    vmulpd V(1), V(1), V(15)
    vmulpd V(2), V(2), V(15)
    vmulpd V(3), V(3), V(15)
    HI(vmulpd V(4), V(4), V(15))
    HI(vmulpd V(5), V(5), V(15))
    HI(vmulpd V(6), V(6), V(15))
    HI(vmulpd V(7), V(7), V(15))
    vmovupd [r9], V(0)
    vmovupd [r9 + VB], V(1)
    vmovupd [r9 + 2*VB], V(2)
    vmovupd [r9 + 3*VB], V(3)
    HI(vmovupd [r9 + 4*VB], V(4))
    HI(vmovupd [r9 + 5*VB], V(5))
    HI(vmovupd [r9 + 6*VB], V(6))
    HI(vmovupd [r9 + 7*VB], V(7))
    vzeroupper
    ret

/* Power sums of one machine against n others in eight lanes; s and c are rows of `stride` bytes.
 *   out[0..8) = sum g c - sum b s,  out[8..16) = sum g s + sum b c
 * void swing8(int64 n, const double *g, const double *b, const double *s, const double *c, int64 stride, double *out)
 *             rdi      rsi              rdx              rcx              r8               r9            [rsp + 8] */
    .globl ISA(pgm_swing8)
    .p2align 6
ISA(pgm_swing8):
    mov rax, [rsp + 8]
    vxorps xmm0, xmm0, xmm0
    vxorps xmm1, xmm1, xmm1
    vxorps xmm2, xmm2, xmm2
    vxorps xmm3, xmm3, xmm3
    HI(vxorps xmm4, xmm4, xmm4)
    HI(vxorps xmm5, xmm5, xmm5)
    HI(vxorps xmm6, xmm6, xmm6)
    HI(vxorps xmm7, xmm7, xmm7)
    test rdi, rdi
    jle 2f
    .p2align 5
1:  vbroadcastsd V(8), qword ptr [rsi]
    vbroadcastsd V(9), qword ptr [rdx]
    vmovupd V(10), [rcx]
    HI(vmovupd V(11), [rcx + 32])
    vmovupd V(12), [r8]
    HI(vmovupd V(13), [r8 + 32])
    vfmadd231pd V(0), V(8), V(12)
    vfmadd231pd V(1), V(9), V(10)
    vfmadd231pd V(2), V(8), V(10)
    vfmadd231pd V(3), V(9), V(12)
    HI(vfmadd231pd V(4), V(8), V(13))
    HI(vfmadd231pd V(5), V(9), V(11))
    HI(vfmadd231pd V(6), V(8), V(11))
    HI(vfmadd231pd V(7), V(9), V(13))
    add rsi, 8
    add rdx, 8
    add rcx, r9
    add r8, r9
    dec rdi
    jnz 1b
2:  vsubpd V(0), V(0), V(1)
    vaddpd V(2), V(2), V(3)
    HI(vsubpd V(4), V(4), V(5))
    HI(vaddpd V(6), V(6), V(7))
    vmovupd [rax], V(0)
    HI(vmovupd [rax + 32], V(4))
    vmovupd [rax + 64], V(2)
    HI(vmovupd [rax + 96], V(6))
    vzeroupper
    ret

/* Runge-Kutta stage for 8 * blocks lanes: y = y0 + h * (sum over j < m of coef[j] k[j]), m >= 1. `at` is the byte
 * offset of the first lane in every k.
 * void rk8(int64 blocks, int64 m, const double *coef, const double *const *k, int64 at, const pgm_rk8 *a)
 *          rdi           rsi      rdx                 rcx                     r8        r9
 * a = { const double *h, *y0; double *y } */
    .globl ISA(pgm_rk8)
    .p2align 6
ISA(pgm_rk8):
    push rbx
    mov r10, [r9]
    mov r11, [r9 + 8]
    mov r9, [r9 + 16]
    test rdi, rdi
    jle 9f
    .p2align 5
1:  mov rax, [rcx]
    vbroadcastsd V(4), qword ptr [rdx]
    vmulpd V(0), V(4), [rax + r8]
    HI(vmulpd V(1), V(4), [rax + r8 + 32])
    mov rbx, 1
    jmp 3f
    .p2align 4
2:  mov rax, [rcx + rbx*8]
    vbroadcastsd V(4), qword ptr [rdx + rbx*8]
    vfmadd231pd V(0), V(4), [rax + r8]
    HI(vfmadd231pd V(1), V(4), [rax + r8 + 32])
    inc rbx
3:  cmp rbx, rsi
    jl 2b
    vmovupd V(2), [r10]
    HI(vmovupd V(3), [r10 + 32])
    vfmadd213pd V(0), V(2), [r11]
    HI(vfmadd213pd V(1), V(3), [r11 + 32])
    vmovupd [r9], V(0)
    HI(vmovupd [r9 + 32], V(1))
    add r8, 64
    add r10, 64
    add r11, 64
    add r9, 64
    dec rdi
    jnz 1b
9:  vzeroupper
    pop rbx
    ret

/* Philox4x32-10 for `chunks` groups of eight counters: out receives 8 words (c1:c0) and 8 words (c3:c2) per group.
 * Multiplication reads only the low half of each 64-bit lane, so the upper halves may hold leftovers until the end.
 * void philox(int64 chunks, uint64 block, const uint64 key[20], uint64 *out, uint64 step, uint64 entity)
 *             rdi           rsi           rdx                   rcx          r8           r9 */
#if VB == 32
/* Only the low half of each counter matters between rounds, so a shuffle, which leaves the multiplier's ports free, can
 * stand in for the shift. The key goes in first because the old product is ready earlier than the new one. */
#define HALF_ROUND(c0, c1, c2, c3, t0, t1) \
    vpmuludq t0, c0, ymm12; \
    vpmuludq t1, c2, ymm13; \
    vpxor c1, c1, ymm14; \
    vpxor c3, c3, ymm15; \
    vpshufd c0, t1, 0xF5; \
    vpshufd c2, t0, 0xF5; \
    vpxor c0, c0, c1; \
    vpxor c2, c2, c3
/* The products become c1 and c3, so the registers swap roles every round. */
#define TWO_ROUNDS(r) \
    vpbroadcastq ymm14, qword ptr [rdx + 32*r]; \
    vpbroadcastq ymm15, qword ptr [rdx + 32*r + 8]; \
    HALF_ROUND(ymm0, ymm1, ymm2, ymm3, ymm9, ymm8); \
    HALF_ROUND(ymm4, ymm5, ymm6, ymm7, ymm11, ymm10); \
    vpbroadcastq ymm14, qword ptr [rdx + 32*r + 16]; \
    vpbroadcastq ymm15, qword ptr [rdx + 32*r + 24]; \
    HALF_ROUND(ymm0, ymm8, ymm2, ymm9, ymm3, ymm1); \
    HALF_ROUND(ymm4, ymm10, ymm6, ymm11, ymm7, ymm5)
/* The same for sixteen lanes at once. One round of eight leaves the execution ports half idle while it waits for the
 * multiplier, and the next pass of the loop is too far away to fill them. On the stack: keys, then multipliers, then c3 of the
 * last four lanes, for which no register is left; it is needed a round late, so the detour costs no time. After a round, the
 * roles c0 c1 c2 c3 are played by the registers of c1 c2 c3 c0. */
#define FOUR(k, c0, c1, c2, c3) \
    vpmuludq ymm##c0, ymm##c0, [rsp + 640]; \
    vpmuludq ymm##c2, ymm##c2, [rsp + 672]; \
    vpxor ymm##c1, ymm##c1, [rsp + 64*k]; \
    vpxor ymm##c3, ymm##c3, [rsp + 64*k + 32]; \
    vpshufd ymm15, ymm##c2, 0xF5; \
    vpxor ymm##c1, ymm##c1, ymm15; \
    vpshufd ymm15, ymm##c0, 0xF5; \
    vpxor ymm##c3, ymm##c3, ymm15
#define LAST_FOUR(k, c0, c1, c2) \
    vpmuludq ymm##c0, ymm##c0, [rsp + 640]; \
    vpmuludq ymm##c2, ymm##c2, [rsp + 672]; \
    vpxor ymm##c1, ymm##c1, [rsp + 64*k]; \
    vpshufd ymm15, ymm##c2, 0xF5; \
    vpxor ymm##c1, ymm##c1, ymm15; \
    vpshufd ymm15, ymm##c0, 0xF5; \
    vpxor ymm15, ymm15, [rsp + 64*k + 32]; \
    vpxor ymm15, ymm15, [rsp + 704]; \
    vmovdqa [rsp + 704], ymm##c0; \
    vmovdqa ymm##c0, ymm15
#define SIXTEEN_0(k) FOUR(k, 0, 1, 2, 3); FOUR(k, 4, 5, 6, 7); FOUR(k, 8, 9, 10, 11)
#define SIXTEEN_1(k) FOUR(k, 1, 2, 3, 0); FOUR(k, 5, 6, 7, 4); FOUR(k, 9, 10, 11, 8)
#define SIXTEEN_2(k) FOUR(k, 2, 3, 0, 1); FOUR(k, 6, 7, 4, 5); FOUR(k, 10, 11, 8, 9)
#define SIXTEEN_3(k) FOUR(k, 3, 0, 1, 2); FOUR(k, 7, 4, 5, 6); FOUR(k, 11, 8, 9, 10)
#define FINISH(c0, c1, c2, c3, at) \
    vpsllq ymm##c1, ymm##c1, 32; \
    vpsllq ymm##c3, ymm##c3, 32; \
    vpblendd ymm##c0, ymm##c0, ymm##c1, 0xAA; \
    vpblendd ymm##c2, ymm##c2, ymm##c3, 0xAA; \
    vmovdqu [rcx + at], ymm##c0; \
    vmovdqu [rcx + at + 64], ymm##c2
#else
#define ROUND(c0, c1, c2, c3, t0, t1, at) \
    vpmuludq t0, c0, zmm12; \
    vpmuludq t1, c2, zmm13; \
    vpsrlq c0, t1, 32; \
    vpsrlq c2, t0, 32; \
    vpternlogq c0, c1, qword ptr [rdx + at]{1to8}, 0x96; \
    vpternlogq c2, c3, qword ptr [rdx + at + 8]{1to8}, 0x96
#define TWO_ROUNDS(r) \
    ROUND(zmm0, zmm1, zmm2, zmm3, zmm9, zmm8, 32*r); \
    ROUND(zmm0, zmm8, zmm2, zmm9, zmm3, zmm1, 32*r + 16)
#endif
    .globl ISA(pgm_philox)
    .p2align 6
ISA(pgm_philox):
    test rdi, rdi
    jle 9f
#if VB == 32
    cmp rdi, 2
    jl 5f
    push rbp
    mov rbp, rsp
    and rsp, -64
    sub rsp, 832
    mov eax, 20
2:  vpbroadcastq ymm0, qword ptr [rdx + 8*rax - 8]
    mov r10, rax
    shl r10, 5
    vmovdqa [rsp + r10 - 32], ymm0
    dec rax
    jne 2b
    mov eax, 0xD2511F53
    vmovq xmm0, rax
    vpbroadcastq ymm0, xmm0
    vmovdqa [rsp + 640], ymm0
    mov eax, 0xCD9E8D57
    vmovq xmm0, rax
    vpbroadcastq ymm0, xmm0
    vmovdqa [rsp + 672], ymm0
    vmovq xmm0, r8
    vpbroadcastq ymm0, xmm0
    vmovdqa [rsp + 736], ymm0
    vmovq xmm0, r9
    vpbroadcastq ymm0, xmm0
    vmovdqa [rsp + 768], ymm0
    .p2align 5
3:  vmovq xmm4, rsi
    vpbroadcastq ymm4, xmm4
    lea rax, [rsi + 8]
    vmovq xmm12, rax
    vpbroadcastq ymm12, xmm12
    vpaddq ymm0, ymm4, [rip + pgm_count8]
    vpaddq ymm4, ymm4, [rip + pgm_count8 + 32]
    vpaddq ymm8, ymm12, [rip + pgm_count8]
    vpaddq ymm12, ymm12, [rip + pgm_count8 + 32]
    vpsrlq ymm1, ymm0, 32
    vpsrlq ymm5, ymm4, 32
    vpsrlq ymm9, ymm8, 32
    vpsrlq ymm13, ymm12, 32
    vmovdqa ymm2, [rsp + 736]
    vmovdqa ymm6, ymm2
    vmovdqa ymm10, ymm2
    vmovdqa ymm14, ymm2
    vmovdqa ymm3, [rsp + 768]
    vmovdqa ymm7, ymm3
    vmovdqa ymm11, ymm3
    vmovdqa [rsp + 704], ymm3
    SIXTEEN_0(0)
    LAST_FOUR(0, 12, 13, 14)
    SIXTEEN_1(1)
    LAST_FOUR(1, 13, 14, 12)
    SIXTEEN_2(2)
    LAST_FOUR(2, 14, 12, 13)
    SIXTEEN_3(3)
    LAST_FOUR(3, 12, 13, 14)
    SIXTEEN_0(4)
    LAST_FOUR(4, 13, 14, 12)
    SIXTEEN_1(5)
    LAST_FOUR(5, 14, 12, 13)
    SIXTEEN_2(6)
    LAST_FOUR(6, 12, 13, 14)
    SIXTEEN_3(7)
    LAST_FOUR(7, 13, 14, 12)
    SIXTEEN_0(8)
    LAST_FOUR(8, 14, 12, 13)
    SIXTEEN_1(9)
    LAST_FOUR(9, 12, 13, 14)
    FINISH(2, 3, 0, 1, 0)
    FINISH(6, 7, 4, 5, 32)
    FINISH(10, 11, 8, 9, 128)
    vmovdqa ymm15, [rsp + 704]
    FINISH(13, 14, 12, 15, 160)
    add rcx, 256
    add rsi, 16
    sub rdi, 2
    cmp rdi, 2
    jge 3b
    mov rsp, rbp
    pop rbp
    test rdi, rdi
    jle 8f
5:
#endif
    mov eax, 0xD2511F53
    vmovq xmm12, rax
    vpbroadcastq V(12), xmm12
    mov eax, 0xCD9E8D57
    vmovq xmm13, rax
    vpbroadcastq V(13), xmm13
    .p2align 5
1:  vmovq xmm0, rsi
    vpbroadcastq V(0), xmm0
    vmovq xmm2, r8
    vpbroadcastq V(2), xmm2
    vmovq xmm3, r9
    vpbroadcastq V(3), xmm3
#if VB == 32
    vmovdqa ymm6, ymm2
    vmovdqa ymm7, ymm3
    vpaddq ymm4, ymm0, [rip + pgm_count8 + 32]
    vpaddq ymm0, ymm0, [rip + pgm_count8]
    vpsrlq ymm5, ymm4, 32
#else
    vpaddq zmm0, zmm0, [rip + pgm_count8]
#endif
    vpsrlq V(1), V(0), 32
    TWO_ROUNDS(0)
    TWO_ROUNDS(1)
    TWO_ROUNDS(2)
    TWO_ROUNDS(3)
    TWO_ROUNDS(4)
    vpsllq V(1), V(1), 32
    vpsllq V(3), V(3), 32
#if VB == 32
    vpsllq ymm5, ymm5, 32
    vpsllq ymm7, ymm7, 32
    vpblendd ymm0, ymm0, ymm1, 0xAA
    vpblendd ymm2, ymm2, ymm3, 0xAA
    vpblendd ymm4, ymm4, ymm5, 0xAA
    vpblendd ymm6, ymm6, ymm7, 0xAA
    vmovdqu [rcx], ymm0
    vmovdqu [rcx + 32], ymm4
    vmovdqu [rcx + 64], ymm2
    vmovdqu [rcx + 96], ymm6
#else
    vpternlogd zmm4, zmm4, zmm4, 0xFF
    vpsrlq zmm4, zmm4, 32
    vpternlogq zmm1, zmm0, zmm4, 0xF8      /* zmm1 | (zmm0 & low) */
    vpternlogq zmm3, zmm2, zmm4, 0xF8
    vmovdqu64 [rcx], zmm1
    vmovdqu64 [rcx + 64], zmm3
#endif
    sub rcx, -128
    add rsi, 8
    dec rdi
    jnz 1b
8:  vzeroupper
9:  ret
#undef FOUR
#undef LAST_FOUR
#undef SIXTEEN_0
#undef SIXTEEN_1
#undef SIXTEEN_2
#undef SIXTEEN_3
#undef FINISH
#undef HALF_ROUND
#undef ROUND
#undef TWO_ROUNDS
#undef HI
