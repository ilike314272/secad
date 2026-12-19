// AVX-512 backend (AMD Zen 4/5 EPYC, Intel Xeon): each logical vector is one register.
// Needs F, DQ, BW, VL and VPOPCNTDQ. Packing compresses into a register and then stores, so it
// never uses the memory form of vcompress, which is microcoded and slow on AMD Zen 4.
#pragma once

#define OP static inline __attribute__((always_inline))
struct D { __m512d v; };
struct I { __m512i v; };
struct S { __m512 v; };
struct U { __m512i v; };
struct M8 { __mmask8 m; };
struct M16 { __mmask16 m; };

#define FLOAT_OPS(V, E, M, MT, B, X, SUF) \
    OP V load(const E *p) { return {_mm512_loadu_##X(p)}; } \
    OP V loadn(const E *p, size_t n) { return {_mm512_maskz_loadu_##X((MT)((1u << n) - 1), p)}; } \
    OP void store(E *p, V x) { _mm512_storeu_##X(p, x.v); } \
    OP void storen(E *p, size_t n, V x) { _mm512_mask_storeu_##X(p, (MT)((1u << n) - 1), x.v); } \
    OP V set##SUF(E x) { return {_mm512_set1_##X(x)}; } \
    OP V operator+(V x, V y) { return {_mm512_add_##X(x.v, y.v)}; } \
    OP V operator-(V x, V y) { return {_mm512_sub_##X(x.v, y.v)}; } \
    OP V operator*(V x, V y) { return {_mm512_mul_##X(x.v, y.v)}; } \
    OP V operator/(V x, V y) { return {_mm512_div_##X(x.v, y.v)}; } \
    OP V fma(V x, V y, V z) { return {_mm512_fmadd_##X(x.v, y.v, z.v)}; } \
    OP V fnma(V x, V y, V z) { return {_mm512_fnmadd_##X(x.v, y.v, z.v)}; } \
    OP V vmin(V x, V y) { return {_mm512_min_##X(x.v, y.v)}; } \
    OP V vmax(V x, V y) { return {_mm512_max_##X(x.v, y.v)}; } \
    OP V vsqrt(V x) { return {_mm512_sqrt_##X(x.v)}; } \
    OP V vround(V x) { return {_mm512_roundscale_##X(x.v, 8)}; } \
    OP V vfloor(V x) { return {_mm512_roundscale_##X(x.v, 9)}; } \
    OP M lt(V x, V y) { return {_mm512_cmp_##X##_mask(x.v, y.v, 17)}; } /* LT_OQ */ \
    OP M le(V x, V y) { return {_mm512_cmp_##X##_mask(x.v, y.v, 18)}; } /* LE_OQ */ \
    OP M eq(V x, V y) { return {_mm512_cmp_##X##_mask(x.v, y.v, 0)}; }  /* EQ_OQ */ \
    OP M isnan_(V x) { return {_mm512_cmp_##X##_mask(x.v, x.v, 3)}; }   /* UNORD_Q */ \
    OP V sel(M m, V x, V y) { return {_mm512_mask_blend_##X(m.m, y.v, x.v)}; } \
    OP unsigned to_bits(M m) { return (unsigned)m.m; } \
    OP B bits(V x) { return {_mm512_cast##X##_si512(x.v)}; } \
    OP V from_bits(B x) { return {_mm512_castsi512_##X(x.v)}; } \
    OP size_t pack(E *p, M m, V x) { _mm512_storeu_##X(p, _mm512_maskz_compress_##X(m.m, x.v)); \
        return (size_t)__builtin_popcount((unsigned)m.m); }

#define INT_OPS(B, EB, W, M) \
    OP B load_##B(const EB *p) { return {_mm512_loadu_si512(p)}; } \
    OP void store(EB *p, B x) { _mm512_storeu_si512(p, x.v); } \
    OP B operator+(B x, B y) { return {_mm512_add_epi##W(x.v, y.v)}; } \
    OP B operator-(B x, B y) { return {_mm512_sub_epi##W(x.v, y.v)}; } \
    OP B operator&(B x, B y) { return {_mm512_and_si512(x.v, y.v)}; } \
    OP B operator|(B x, B y) { return {_mm512_or_si512(x.v, y.v)}; } \
    OP B operator^(B x, B y) { return {_mm512_xor_si512(x.v, y.v)}; } \
    template <int K> OP B shl(B x) { return {_mm512_slli_epi##W(x.v, K)}; } \
    template <int K> OP B shr(B x) { return {_mm512_srli_epi##W(x.v, K)}; } \
    OP M iszero(B x) { return {_mm512_testn_epi##W##_mask(x.v, x.v)}; }

FLOAT_OPS(D, double, M8, __mmask8, I, pd, d)
FLOAT_OPS(S, float, M16, __mmask16, U, ps, s)
INT_OPS(I, uint64_t, 64, M8)
INT_OPS(U, uint32_t, 32, M16)

OP I set_I(uint64_t x) { return {_mm512_set1_epi64((long long)x)}; }
OP U set_U(uint32_t x) { return {_mm512_set1_epi32((int)x)}; }
OP D gather(const double *p, I ix) { return {_mm512_i64gather_pd(ix.v, p, 8)}; }
OP S gather(const float *p, U ix) { return {_mm512_i32gather_ps(ix.v, p, 4)}; }
OP M8 m8_from(unsigned b) { return {(__mmask8)b}; }
OP M16 m16_from(unsigned b) { return {(__mmask16)b}; }
OP I mul32(I x, I y) { return {_mm512_mul_epu32(x.v, y.v)}; }
OP void mulhilo(U x, uint32_t y, U &hi, U &lo) {
    const __m512i m = _mm512_set1_epi32((int)y);
    const __m512i even = _mm512_mul_epu32(x.v, m), odd = _mm512_mul_epu32(_mm512_srli_epi64(x.v, 32), m);
    lo.v = _mm512_mask_blend_epi32((__mmask16)0xAAAA, even, _mm512_slli_epi64(odd, 32));
    hi.v = _mm512_mask_blend_epi32((__mmask16)0xAAAA, _mm512_srli_epi64(even, 32), odd);
}
OP D load_cvt(const float *p) { return {_mm512_cvtps_pd(_mm256_loadu_ps(p))}; }
OP uint64_t popcount_words(const uint64_t *p, size_t n) {
    __m512i c = _mm512_setzero_si512();
    size_t i = 0;
    for (; i + 8 <= n; i += 8) c = _mm512_add_epi64(c, _mm512_popcnt_epi64(_mm512_loadu_si512(p + i)));
    uint64_t lanes[8], s = 0;
    _mm512_storeu_si512(lanes, c);
    for (int k = 0; k < 8; ++k) s += lanes[k];
    for (; i < n; ++i) s += (uint64_t)__builtin_popcountll(p[i]);
    return s;
}
#undef FLOAT_OPS
#undef INT_OPS
