// Plain-C versions of the AVX-512 intrinsics used by vec_avx512.hpp, written from their documented
// behaviour. They let the AVX-512 source be exercised on a CPU without AVX-512. This checks the logic,
// not the instructions: a run on real hardware is still needed.
#pragma once
#include <stdint.h>
#include <string.h>
typedef uint8_t __mmask8;
typedef uint16_t __mmask16;
union __m512i { uint64_t q[8]; uint32_t d[16]; };
struct __m512d { double f[8]; };
struct __m512 { float f[16]; };
struct __m256 { float f[8]; };
#define F static inline
#define FOR(n) for (int i = 0; i < (n); ++i)
#define EM_FLOAT(V, E, N, MT, X, FMA, SQRT, RINT, FLOOR) \
F V _mm512_loadu_##X(const E *p) { V r; memcpy(r.f, p, 64); return r; } \
F V _mm512_maskz_loadu_##X(MT m, const E *p) { V r; FOR(N) r.f[i] = (m >> i & 1) ? p[i] : 0; return r; } \
F void _mm512_storeu_##X(E *p, V a) { memcpy(p, a.f, 64); } \
F void _mm512_mask_storeu_##X(E *p, MT m, V a) { FOR(N) if (m >> i & 1) p[i] = a.f[i]; } \
F V _mm512_set1_##X(E x) { V r; FOR(N) r.f[i] = x; return r; } \
F V _mm512_add_##X(V a, V b) { FOR(N) a.f[i] += b.f[i]; return a; } \
F V _mm512_sub_##X(V a, V b) { FOR(N) a.f[i] -= b.f[i]; return a; } \
F V _mm512_mul_##X(V a, V b) { FOR(N) a.f[i] *= b.f[i]; return a; } \
F V _mm512_div_##X(V a, V b) { FOR(N) a.f[i] /= b.f[i]; return a; } \
F V _mm512_fmadd_##X(V a, V b, V c) { FOR(N) a.f[i] = FMA(a.f[i], b.f[i], c.f[i]); return a; } \
F V _mm512_fnmadd_##X(V a, V b, V c) { FOR(N) a.f[i] = FMA(-a.f[i], b.f[i], c.f[i]); return a; } \
F V _mm512_min_##X(V a, V b) { FOR(N) a.f[i] = a.f[i] < b.f[i] ? a.f[i] : b.f[i]; return a; } \
F V _mm512_max_##X(V a, V b) { FOR(N) a.f[i] = a.f[i] > b.f[i] ? a.f[i] : b.f[i]; return a; } \
F V _mm512_sqrt_##X(V a) { FOR(N) a.f[i] = SQRT(a.f[i]); return a; } \
F V _mm512_roundscale_##X(V a, int imm) { FOR(N) a.f[i] = (imm & 3) == 1 ? FLOOR(a.f[i]) : RINT(a.f[i]); return a; } \
F MT _mm512_cmp_##X##_mask(V a, V b, int op) { unsigned m = 0; FOR(N) { const E x = a.f[i], y = b.f[i]; \
  const bool t = op == 17 ? x < y : op == 18 ? x <= y : op == 0 ? x == y : (x != x || y != y); m |= (unsigned)t << i; } return (MT)m; } \
F V _mm512_mask_blend_##X(MT m, V a, V b) { FOR(N) if (m >> i & 1) a.f[i] = b.f[i]; return a; } \
F __m512i _mm512_cast##X##_si512(V a) { __m512i r; memcpy(&r, &a, 64); return r; } \
F V _mm512_castsi512_##X(__m512i a) { V r; memcpy(&r, &a, 64); return r; } \
F V _mm512_maskz_compress_##X(MT m, V a) { V r; memset(&r, 0, 64); int k = 0; FOR(N) if (m >> i & 1) r.f[k++] = a.f[i]; return r; }
EM_FLOAT(__m512d, double, 8, __mmask8, pd, __builtin_fma, __builtin_sqrt, __builtin_rint, __builtin_floor)
EM_FLOAT(__m512, float, 16, __mmask16, ps, __builtin_fmaf, __builtin_sqrtf, __builtin_rintf, __builtin_floorf)
#define EM_INT(W, A, N, MT) \
F __m512i _mm512_add_epi##W(__m512i a, __m512i b) { FOR(N) a.A[i] += b.A[i]; return a; } \
F __m512i _mm512_sub_epi##W(__m512i a, __m512i b) { FOR(N) a.A[i] -= b.A[i]; return a; } \
F __m512i _mm512_slli_epi##W(__m512i a, unsigned k) { FOR(N) a.A[i] = k < W ? a.A[i] << k : 0; return a; } \
F __m512i _mm512_srli_epi##W(__m512i a, unsigned k) { FOR(N) a.A[i] = k < W ? a.A[i] >> k : 0; return a; } \
F MT _mm512_testn_epi##W##_mask(__m512i a, __m512i b) { unsigned m = 0; FOR(N) m |= (unsigned)((a.A[i] & b.A[i]) == 0) << i; return (MT)m; }
EM_INT(64, q, 8, __mmask8)
EM_INT(32, d, 16, __mmask16)
F __m512i _mm512_loadu_si512(const void *p) { __m512i r; memcpy(&r, p, 64); return r; }
F void _mm512_storeu_si512(void *p, __m512i a) { memcpy(p, &a, 64); }
F __m512i _mm512_setzero_si512() { __m512i r; memset(&r, 0, 64); return r; }
F __m512i _mm512_set1_epi64(long long x) { __m512i r; FOR(8) r.q[i] = (uint64_t)x; return r; }
F __m512i _mm512_set1_epi32(int x) { __m512i r; FOR(16) r.d[i] = (uint32_t)x; return r; }
F __m512i _mm512_and_si512(__m512i a, __m512i b) { FOR(8) a.q[i] &= b.q[i]; return a; }
F __m512i _mm512_or_si512(__m512i a, __m512i b) { FOR(8) a.q[i] |= b.q[i]; return a; }
F __m512i _mm512_xor_si512(__m512i a, __m512i b) { FOR(8) a.q[i] ^= b.q[i]; return a; }
F __m512i _mm512_mul_epu32(__m512i a, __m512i b) { FOR(8) a.q[i] = (a.q[i] & 0xffffffffu) * (b.q[i] & 0xffffffffu); return a; }
F __m512i _mm512_mask_blend_epi32(__mmask16 m, __m512i a, __m512i b) { FOR(16) if (m >> i & 1) a.d[i] = b.d[i]; return a; }
F __m512i _mm512_popcnt_epi64(__m512i a) { FOR(8) a.q[i] = (uint64_t)__builtin_popcountll(a.q[i]); return a; }
F __m512d _mm512_i64gather_pd(__m512i ix, const void *p, int scale) {
    __m512d r; FOR(8) memcpy(&r.f[i], (const char *)p + (int64_t)ix.q[i] * scale, 8); return r; }
F __m512 _mm512_i32gather_ps(__m512i ix, const void *p, int scale) {
    __m512 r; FOR(16) memcpy(&r.f[i], (const char *)p + (int64_t)(int32_t)ix.d[i] * scale, 4); return r; }
F __m256 _mm256_loadu_ps(const float *p) { __m256 r; memcpy(&r, p, 32); return r; }
F __m512d _mm512_cvtps_pd(__m256 a) { __m512d r; FOR(8) r.f[i] = a.f[i]; return r; }
#undef F
#undef FOR
