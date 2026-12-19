// AVX2 + FMA backend (Intel Alder Lake and other x86-64-v3 CPUs): each logical vector is two registers.
#pragma once

#define OP static inline __attribute__((always_inline))
struct D { __m256d a, b; };
struct I { __m256i a, b; };
struct S { __m256 a, b; };
struct U { __m256i a, b; };
struct M8 { __m256d a, b; };
struct M16 { __m256 a, b; };

// Sliding window over ones then zeros: element i of the load is all ones when i < n.
alignas(64) static const int64_t tail64[16] = {-1, -1, -1, -1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0};
alignas(64) static const int32_t tail32[32] = {-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
                                               0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
OP __m256i loadi(const void *p) { return _mm256_loadu_si256((const __m256i *)p); }

#define FLOAT_OPS(V, E, H, M, X, SUF, TAIL, N) \
    OP V load(const E *p) { return {_mm256_loadu_##X(p), _mm256_loadu_##X(p + H)}; } \
    OP V loadn(const E *p, size_t n) { \
        return {_mm256_maskload_##X(p, loadi(TAIL + N - n)), _mm256_maskload_##X(p + H, loadi(TAIL + N - n + H))}; } \
    OP void store(E *p, V v) { _mm256_storeu_##X(p, v.a); _mm256_storeu_##X(p + H, v.b); } \
    OP void storen(E *p, size_t n, V v) { _mm256_maskstore_##X(p, loadi(TAIL + N - n), v.a); \
        _mm256_maskstore_##X(p + H, loadi(TAIL + N - n + H), v.b); } \
    OP V set##SUF(E x) { const auto v = _mm256_set1_##X(x); return {v, v}; } \
    OP V operator+(V x, V y) { return {_mm256_add_##X(x.a, y.a), _mm256_add_##X(x.b, y.b)}; } \
    OP V operator-(V x, V y) { return {_mm256_sub_##X(x.a, y.a), _mm256_sub_##X(x.b, y.b)}; } \
    OP V operator*(V x, V y) { return {_mm256_mul_##X(x.a, y.a), _mm256_mul_##X(x.b, y.b)}; } \
    OP V operator/(V x, V y) { return {_mm256_div_##X(x.a, y.a), _mm256_div_##X(x.b, y.b)}; } \
    OP V fma(V x, V y, V z) { return {_mm256_fmadd_##X(x.a, y.a, z.a), _mm256_fmadd_##X(x.b, y.b, z.b)}; } \
    OP V fnma(V x, V y, V z) { return {_mm256_fnmadd_##X(x.a, y.a, z.a), _mm256_fnmadd_##X(x.b, y.b, z.b)}; } \
    OP V vmin(V x, V y) { return {_mm256_min_##X(x.a, y.a), _mm256_min_##X(x.b, y.b)}; } \
    OP V vmax(V x, V y) { return {_mm256_max_##X(x.a, y.a), _mm256_max_##X(x.b, y.b)}; } \
    OP V vsqrt(V x) { return {_mm256_sqrt_##X(x.a), _mm256_sqrt_##X(x.b)}; } \
    OP V vround(V x) { return {_mm256_round_##X(x.a, 8), _mm256_round_##X(x.b, 8)}; } \
    OP V vfloor(V x) { return {_mm256_floor_##X(x.a), _mm256_floor_##X(x.b)}; } \
    OP M lt(V x, V y) { return {_mm256_cmp_##X(x.a, y.a, _CMP_LT_OQ), _mm256_cmp_##X(x.b, y.b, _CMP_LT_OQ)}; } \
    OP M le(V x, V y) { return {_mm256_cmp_##X(x.a, y.a, _CMP_LE_OQ), _mm256_cmp_##X(x.b, y.b, _CMP_LE_OQ)}; } \
    OP M eq(V x, V y) { return {_mm256_cmp_##X(x.a, y.a, _CMP_EQ_OQ), _mm256_cmp_##X(x.b, y.b, _CMP_EQ_OQ)}; } \
    OP M isnan_(V x) { return {_mm256_cmp_##X(x.a, x.a, _CMP_UNORD_Q), _mm256_cmp_##X(x.b, x.b, _CMP_UNORD_Q)}; } \
    OP V sel(M m, V x, V y) { return {_mm256_blendv_##X(y.a, x.a, m.a), _mm256_blendv_##X(y.b, x.b, m.b)}; } \
    OP unsigned to_bits(M m) { return (unsigned)_mm256_movemask_##X(m.a) | (unsigned)_mm256_movemask_##X(m.b) << H; }

#define INT_OPS(B, EB, H, W, M, X) \
    OP B load_##B(const EB *p) { return {loadi(p), loadi(p + H)}; } \
    OP void store(EB *p, B x) { _mm256_storeu_si256((__m256i *)p, x.a); _mm256_storeu_si256((__m256i *)(p + H), x.b); } \
    OP B operator+(B x, B y) { return {_mm256_add_epi##W(x.a, y.a), _mm256_add_epi##W(x.b, y.b)}; } \
    OP B operator-(B x, B y) { return {_mm256_sub_epi##W(x.a, y.a), _mm256_sub_epi##W(x.b, y.b)}; } \
    OP B operator&(B x, B y) { return {_mm256_and_si256(x.a, y.a), _mm256_and_si256(x.b, y.b)}; } \
    OP B operator|(B x, B y) { return {_mm256_or_si256(x.a, y.a), _mm256_or_si256(x.b, y.b)}; } \
    OP B operator^(B x, B y) { return {_mm256_xor_si256(x.a, y.a), _mm256_xor_si256(x.b, y.b)}; } \
    template <int K> OP B shl(B x) { return {_mm256_slli_epi##W(x.a, K), _mm256_slli_epi##W(x.b, K)}; } \
    template <int K> OP B shr(B x) { return {_mm256_srli_epi##W(x.a, K), _mm256_srli_epi##W(x.b, K)}; } \
    OP M iszero(B x) { const __m256i z = _mm256_setzero_si256(); \
        return {_mm256_castsi256_##X(_mm256_cmpeq_epi##W(x.a, z)), _mm256_castsi256_##X(_mm256_cmpeq_epi##W(x.b, z))}; }

FLOAT_OPS(D, double, 4, M8, pd, d, tail64, 8)
FLOAT_OPS(S, float, 8, M16, ps, s, tail32, 16)
INT_OPS(I, uint64_t, 4, 64, M8, pd)
INT_OPS(U, uint32_t, 8, 32, M16, ps)

OP I set_I(uint64_t x) { const __m256i v = _mm256_set1_epi64x((long long)x); return {v, v}; }
OP U set_U(uint32_t x) { const __m256i v = _mm256_set1_epi32((int)x); return {v, v}; }
OP I bits(D x) { return {_mm256_castpd_si256(x.a), _mm256_castpd_si256(x.b)}; }
OP U bits(S x) { return {_mm256_castps_si256(x.a), _mm256_castps_si256(x.b)}; }
OP D from_bits(I x) { return {_mm256_castsi256_pd(x.a), _mm256_castsi256_pd(x.b)}; }
OP S from_bits(U x) { return {_mm256_castsi256_ps(x.a), _mm256_castsi256_ps(x.b)}; }
OP D gather(const double *p, I ix) { return {_mm256_i64gather_pd(p, ix.a, 8), _mm256_i64gather_pd(p, ix.b, 8)}; }
OP S gather(const float *p, U ix) { return {_mm256_i32gather_ps(p, ix.a, 4), _mm256_i32gather_ps(p, ix.b, 4)}; }

OP __m256d lanes64(unsigned b, __m256i s) {
    return _mm256_castsi256_pd(_mm256_cmpeq_epi64(_mm256_and_si256(_mm256_set1_epi64x(b), s), s));
}
OP __m256 lanes32(unsigned b) {
    const __m256i s = _mm256_setr_epi32(1, 2, 4, 8, 16, 32, 64, 128);
    return _mm256_castsi256_ps(_mm256_cmpeq_epi32(_mm256_and_si256(_mm256_set1_epi32((int)b), s), s));
}
OP M8 m8_from(unsigned b) {
    return {lanes64(b, _mm256_setr_epi64x(1, 2, 4, 8)), lanes64(b, _mm256_setr_epi64x(16, 32, 64, 128))};
}
OP M16 m16_from(unsigned b) { return {lanes32(b), lanes32(b >> 8)}; }

// Index of each set bit, one per byte: the permutation that moves selected lanes to the front.
struct PackTable { uint64_t v[256]; };
static constexpr PackTable make_pack() {
    PackTable t{};
    for (unsigned m = 0; m < 256; ++m) {
        unsigned k = 0;
        for (unsigned i = 0; i < 8; ++i)
            if (m >> i & 1) t.v[m] |= (uint64_t)i << (8 * k++);
    }
    return t;
}
static constexpr PackTable pack_table = make_pack();
OP __m256i pack_index(unsigned m) { return _mm256_cvtepu8_epi32(_mm_cvtsi64_si128((long long)pack_table.v[m])); }
OP size_t pack(float *p, M16 m, S x) {  // writes whole registers: p needs room for 16
    const unsigned a = (unsigned)_mm256_movemask_ps(m.a), b = (unsigned)_mm256_movemask_ps(m.b);
    const unsigned na = (unsigned)_mm_popcnt_u32(a);
    _mm256_storeu_ps(p, _mm256_permutevar8x32_ps(x.a, pack_index(a)));
    _mm256_storeu_ps(p + na, _mm256_permutevar8x32_ps(x.b, pack_index(b)));
    return na + (unsigned)_mm_popcnt_u32(b);
}
OP size_t pack(double *p, M8 m, D x) {  // writes whole registers: p needs room for 8
    const unsigned a = (unsigned)_mm256_movemask_ps(_mm256_castpd_ps(m.a));
    const unsigned b = (unsigned)_mm256_movemask_ps(_mm256_castpd_ps(m.b));
    const unsigned na = (unsigned)_mm_popcnt_u32(a) / 2;
    _mm256_storeu_ps((float *)p, _mm256_permutevar8x32_ps(_mm256_castpd_ps(x.a), pack_index(a)));
    _mm256_storeu_ps((float *)(p + na), _mm256_permutevar8x32_ps(_mm256_castpd_ps(x.b), pack_index(b)));
    return na + (unsigned)_mm_popcnt_u32(b) / 2;
}

OP I mul32(I x, I y) { return {_mm256_mul_epu32(x.a, y.a), _mm256_mul_epu32(x.b, y.b)}; }
OP void mulhilo1(__m256i x, __m256i m, __m256i &hi, __m256i &lo) {
    const __m256i even = _mm256_mul_epu32(x, m), odd = _mm256_mul_epu32(_mm256_srli_epi64(x, 32), m);
    lo = _mm256_blend_epi32(even, _mm256_slli_epi64(odd, 32), 0xAA);
    hi = _mm256_blend_epi32(_mm256_srli_epi64(even, 32), odd, 0xAA);
}
OP void mulhilo(U x, uint32_t y, U &hi, U &lo) {
    const __m256i m = _mm256_set1_epi32((int)y);
    U h, l;
    mulhilo1(x.a, m, h.a, l.a);
    mulhilo1(x.b, m, h.b, l.b);
    hi = h;
    lo = l;
}
OP D load_cvt(const float *p) { return {_mm256_cvtps_pd(_mm_loadu_ps(p)), _mm256_cvtps_pd(_mm_loadu_ps(p + 4))}; }
OP uint64_t popcount_words(const uint64_t *p, size_t n) {
    uint64_t c = 0;
    for (size_t i = 0; i < n; ++i) c += (uint64_t)_mm_popcnt_u64(p[i]);
    return c;
}
#undef FLOAT_OPS
#undef INT_OPS
