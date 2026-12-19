// Portable backend: the reference the SIMD paths are tested against.
// D = 8 doubles, I = 8 uint64, S = 16 floats, U = 16 uint32 on every backend.
#pragma once

#define OP static inline
struct D { double v[8]; };
struct I { uint64_t v[8]; };
struct S { float v[16]; };
struct U { uint32_t v[16]; };
struct M8 { uint8_t m; };
struct M16 { uint16_t m; };

#define EACH(T, N, expr) T r; for (int i = 0; i < N; ++i) r.v[i] = expr; return r
#define EACHM(T, N, expr) unsigned r = 0; for (int i = 0; i < N; ++i) r |= (expr) ? 1u << i : 0u; return {(decltype(T::m))r}

// min and max behave like the x86 instructions: the second operand wins when either is NaN.
#define FLOAT_OPS(V, E, N, M, B, EB, SUF, FMA, SQRT, RINT, FLOOR) \
    OP V load(const E *p) { V r; memcpy(r.v, p, sizeof r.v); return r; } \
    OP V loadn(const E *p, size_t n) { EACH(V, N, (size_t)i < n ? p[i] : 0); } \
    OP void store(E *p, V a) { memcpy(p, a.v, sizeof a.v); } \
    OP void storen(E *p, size_t n, V a) { for (size_t i = 0; i < n; ++i) p[i] = a.v[i]; } \
    OP V set##SUF(E x) { EACH(V, N, x); } \
    OP V operator+(V a, V b) { EACH(V, N, a.v[i] + b.v[i]); } \
    OP V operator-(V a, V b) { EACH(V, N, a.v[i] - b.v[i]); } \
    OP V operator*(V a, V b) { EACH(V, N, a.v[i] * b.v[i]); } \
    OP V operator/(V a, V b) { EACH(V, N, a.v[i] / b.v[i]); } \
    OP V fma(V a, V b, V c) { EACH(V, N, FMA(a.v[i], b.v[i], c.v[i])); } \
    OP V fnma(V a, V b, V c) { EACH(V, N, FMA(-a.v[i], b.v[i], c.v[i])); } \
    OP V vmin(V a, V b) { EACH(V, N, a.v[i] < b.v[i] ? a.v[i] : b.v[i]); } \
    OP V vmax(V a, V b) { EACH(V, N, a.v[i] > b.v[i] ? a.v[i] : b.v[i]); } \
    OP V vsqrt(V a) { EACH(V, N, SQRT(a.v[i])); } \
    OP V vround(V a) { EACH(V, N, RINT(a.v[i])); } \
    OP V vfloor(V a) { EACH(V, N, FLOOR(a.v[i])); } \
    OP M lt(V a, V b) { EACHM(M, N, a.v[i] < b.v[i]); } \
    OP M le(V a, V b) { EACHM(M, N, a.v[i] <= b.v[i]); } \
    OP M eq(V a, V b) { EACHM(M, N, a.v[i] == b.v[i]); } \
    OP M isnan_(V a) { EACHM(M, N, a.v[i] != a.v[i]); } \
    OP V sel(M m, V a, V b) { EACH(V, N, (m.m >> i & 1) ? a.v[i] : b.v[i]); } \
    OP B bits(V a) { B r; memcpy(r.v, a.v, sizeof r.v); return r; } \
    OP V from_bits(B a) { V r; memcpy(r.v, a.v, sizeof r.v); return r; } \
    OP V gather(const E *p, B ix) { EACH(V, N, p[ix.v[i]]); } \
    OP B set_##B(EB x) { EACH(B, N, x); } \
    OP B load_##B(const EB *p) { B r; memcpy(r.v, p, sizeof r.v); return r; } \
    OP void store(EB *p, B a) { memcpy(p, a.v, sizeof a.v); } \
    OP B operator+(B a, B b) { EACH(B, N, a.v[i] + b.v[i]); } \
    OP B operator-(B a, B b) { EACH(B, N, a.v[i] - b.v[i]); } \
    OP B operator&(B a, B b) { EACH(B, N, a.v[i] & b.v[i]); } \
    OP B operator|(B a, B b) { EACH(B, N, a.v[i] | b.v[i]); } \
    OP B operator^(B a, B b) { EACH(B, N, a.v[i] ^ b.v[i]); } \
    template <int K> OP B shl(B a) { EACH(B, N, a.v[i] << K); } \
    template <int K> OP B shr(B a) { EACH(B, N, a.v[i] >> K); } \
    OP M iszero(B a) { EACHM(M, N, a.v[i] == 0); } \
    OP size_t pack(E *p, M m, V a) { size_t k = 0; for (int i = 0; i < N; ++i) if (m.m >> i & 1) p[k++] = a.v[i]; return k; }

FLOAT_OPS(D, double, 8, M8, I, uint64_t, d, __builtin_fma, __builtin_sqrt, __builtin_rint, __builtin_floor)
FLOAT_OPS(S, float, 16, M16, U, uint32_t, s, __builtin_fmaf, __builtin_sqrtf, __builtin_rintf, __builtin_floorf)

OP unsigned to_bits(M8 m) { return m.m; }
OP unsigned to_bits(M16 m) { return m.m; }
OP M8 m8_from(unsigned b) { return {(uint8_t)b}; }
OP M16 m16_from(unsigned b) { return {(uint16_t)b}; }
OP I mul32(I a, I b) { EACH(I, 8, (a.v[i] & 0xffffffffu) * (b.v[i] & 0xffffffffu)); }
OP void mulhilo(U a, uint32_t b, U &hi, U &lo) {
    for (int i = 0; i < 16; ++i) {
        const uint64_t p = (uint64_t)a.v[i] * b;
        hi.v[i] = (uint32_t)(p >> 32);
        lo.v[i] = (uint32_t)p;
    }
}
OP D load_cvt(const float *p) { EACH(D, 8, p[i]); }
OP uint64_t popcount_words(const uint64_t *p, size_t n) {
    uint64_t c = 0;
    for (size_t i = 0; i < n; ++i) c += (uint64_t)__builtin_popcountll(p[i]);
    return c;
}
#undef FLOAT_OPS
