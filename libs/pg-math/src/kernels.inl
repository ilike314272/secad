// Kernel bodies, compiled once per instruction set. The including file defines PGM_ISA (a namespace
// name), PGM_BACKEND (the vector header) and PGM_NR (logical vectors per GEMM tile).
// Do not include standard library templates here: the linker could keep a copy built with AVX-512
// and call it on a CPU that lacks it.
#include "kernels.h"
#include <string.h>

namespace PGM_ISA {
#include PGM_BACKEND
#include "vmath.hpp"

// --- loops with a masked tail ----------------------------------------------

struct Full {};
struct Part { size_t n; };
OP D ld(const double *p, Full) { return load(p); }
OP D ld(const double *p, Part t) { return loadn(p, t.n); }
OP S ld(const float *p, Full) { return load(p); }
OP S ld(const float *p, Part t) { return loadn(p, t.n); }
OP void st(double *p, D v, Full) { store(p, v); }
OP void st(double *p, D v, Part t) { storen(p, t.n, v); }
OP void st(float *p, S v, Full) { store(p, v); }
OP void st(float *p, S v, Part t) { storen(p, t.n, v); }
OP D live(D v, Full) { return v; }  // zero the lanes past the end
OP D live(D v, Part t) { return sel(m8_from((1u << t.n) - 1), v, setd(0)); }
OP unsigned live_bits(unsigned b, Full) { return b; }
OP unsigned live_bits(unsigned b, Part t) { return b & ((1u << t.n) - 1); }

#define BODY [&](size_t i, auto t) __attribute__((always_inline))
template <int W, class F> OP void loop(size_t n, F f) {
    size_t i = 0;
    for (; i + W <= n; i += W) f(i, Full{});
    if (i < n) f(i, Part{n - i});
}

// 32 logical lanes combined in a fixed order, so sums do not depend on the vector width.
struct Acc {
    D a[4] = {setd(0), setd(0), setd(0), setd(0)};
    OP double tree(D d) {
        double v[8];
        store(v, d);
        return ((v[0] + v[4]) + (v[2] + v[6])) + ((v[1] + v[5]) + (v[3] + v[7]));
    }
    double total() const { return tree((a[0] + a[1]) + (a[2] + a[3])); }
};

// --- elementwise functions --------------------------------------------------

#define UNARY(name, T, W, f) \
    static void name(size_t n, const T *x, T *y) { loop<W>(n, BODY { st(y + i, f(ld(x + i, t)), t); }); }
UNARY(dexp, double, 8, vexp)
UNARY(dlog, double, 8, vlog)
UNARY(dexpm1, double, 8, vexpm1)
UNARY(dlog1p, double, 8, vlog1p)
UNARY(dtanh, double, 8, vtanh)
UNARY(dsigmoid, double, 8, vsigmoid)
UNARY(dsoftplus, double, 8, vsoftplus)
UNARY(dlgamma, double, 8, vlgamma)
UNARY(dphi1, double, 8, vphi1)
UNARY(dnorm_pdf, double, 8, vnorm_pdf)
UNARY(dnorm_cdf, double, 8, vnorm_cdf)
UNARY(dnorm_ppf, double, 8, vnorm_ppf)
UNARY(sexp, float, 16, vexp)
UNARY(slog, float, 16, vlog)
UNARY(sexpm1, float, 16, vexpm1)
UNARY(stanh, float, 16, vtanh)
UNARY(ssigmoid, float, 16, vsigmoid)
#undef UNARY

static void dsincos(size_t n, const double *x, double *s, double *c) {
    loop<8>(n, BODY { D vs, vc; vsincos(ld(x + i, t), vs, vc); st(s + i, vs, t); st(c + i, vc, t); });
}
static void ssincos(size_t n, const float *x, float *s, float *c) {
    loop<16>(n, BODY { S vs, vc; vsincos(ld(x + i, t), vs, vc); st(s + i, vs, t); st(c + i, vc, t); });
}
static void dpow(size_t n, const double *x, const double *p, double *y) {
    loop<8>(n, BODY { st(y + i, vpow(ld(x + i, t), ld(p + i, t)), t); });
}
static void dpow1(size_t n, const double *x, double p, double *y) {
    loop<8>(n, BODY { st(y + i, vpow(ld(x + i, t), setd(p)), t); });
}
static void spow1(size_t n, const float *x, float p, float *y) {
    loop<16>(n, BODY { st(y + i, vpow(ld(x + i, t), sets(p)), t); });
}
OP D box_cox_tail(D l, double xi) {  // (exp(-xi l) - 1) / xi, and its limit -l
    return xi == 0 ? neg(l) : vexpm1(l * setd(-xi)) / setd(xi);
}
static void dgev_ppf(size_t n, const double *u, double mu, double sigma, double xi, double *x) {
    loop<8>(n, BODY { st(x + i, fma(setd(sigma), box_cox_tail(vlog(neg(vlog(ld(u + i, t)))), xi), setd(mu)), t); });
}
static void dgpd_ppf(size_t n, const double *u, double mu, double sigma, double xi, double *x) {
    loop<8>(n, BODY { st(x + i, fma(setd(sigma), box_cox_tail(vlog1p(neg(ld(u + i, t))), xi), setd(mu)), t); });
}

#ifndef PGM_LANE
#define PGM_LANE(name) name##_c
#endif

// --- random numbers: Philox4x32-10 (Salmon et al., 2011) --------------------
// Scenario ids map to (counter block, word) so that no lane shuffling is needed. The value for a
// scenario depends only on (seed, scenario, step, entity), never on n, the thread or the CPU.

#define PHILOX_M0 0xD2511F53u
#define PHILOX_M1 0xCD9E8D57u
#define PHILOX_W0 0x9E3779B9u
#define PHILOX_W1 0xBB67AE85u

OP void philox16(uint64_t seed, uint64_t block, uint32_t step, uint32_t entity, U c[4]) {
    static const uint32_t lane[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    c[0] = set_U((uint32_t)block) + load_U(lane);  // block is a multiple of 16: no carry
    c[1] = set_U((uint32_t)(block >> 32));
    c[2] = set_U(step);
    c[3] = set_U(entity);
    uint32_t k0 = (uint32_t)seed, k1 = (uint32_t)(seed >> 32);
    for (int r = 0; r < 10; ++r, k0 += PHILOX_W0, k1 += PHILOX_W1) {
        U h0, l0, h1, l1;
        mulhilo(c[0], PHILOX_M0, h0, l0);
        mulhilo(c[2], PHILOX_M1, h1, l1);
        c[0] = h1 ^ c[1] ^ set_U(k0);
        c[1] = l1;
        c[2] = h0 ^ c[3] ^ set_U(k1);
        c[3] = l0;
    }
}
// Midpoints of 2^52 (or 2^23) equal cells: never 0 or 1.
OP D to_unit(I w) { return from_bits(shr<12>(w) | set_I(0x3ff0000000000000ull)) - setd(1) + setd(0x1p-53); }
OP S to_unit(U w) { return from_bits(shr<9>(w) | set_U(0x3f800000u)) - sets(1) + sets(0x1p-24f); }
OP void box_muller(D &u, D &v) {
    const D r = vsqrt(setd(-2) * vlog(u));
    D s, c;
    vsincos_turns(v, s, c);
    u = r * c;
    v = r * s;
}
OP void box_muller(S &u, S &v) {
    const S r = vsqrt(sets(-2) * vlog(u));
    S s, c;
    vsincos_turns(v, s, c);
    u = r * c;
    v = r * s;
}
template <bool NORMAL> OP void draw_chunk(uint64_t seed, uint64_t chunk, uint32_t step, uint32_t entity, float *out) {
    U w[4];
    philox16(seed, chunk * 16, step, entity, w);
    for (int j = 0; j < 4; j += 2) {
        S u = to_unit(w[j]), v = to_unit(w[j + 1]);
        if (NORMAL) box_muller(u, v);
        store(out + 16 * j, u);
        store(out + 16 * (j + 1), v);
    }
}
template <bool NORMAL, int C, class T>
OP void draw(uint64_t seed, uint64_t first, size_t n, uint32_t step, uint32_t entity, T *out) {
    uint64_t chunk = first / C;
    size_t skip = (size_t)(first % C);
    while (n) {
        if (skip == 0 && n >= C) {
            draw_chunk<NORMAL>(seed, chunk, step, entity, out);
            out += C;
            n -= C;
        } else {  // ragged start or end
            T tmp[C];
            draw_chunk<NORMAL>(seed, chunk, step, entity, tmp);
            const size_t m = C - skip < n ? C - skip : n;
            for (size_t j = 0; j < m; ++j) out[j] = tmp[skip + j];
            out += m;
            n -= m;
            skip = 0;
        }
        ++chunk;
    }
}
static PGM_SYSV void philox_c(int64_t chunks, uint64_t block, const uint64_t key[20], uint64_t *out, uint64_t step, uint64_t entity) {
    static const uint64_t lane[8] = {0, 1, 2, 3, 4, 5, 6, 7};
    const I low = set_I(0xffffffffu);
    for (int64_t k = 0; k < chunks; ++k, out += 16, block += 8) {
        const I idx = set_I(block) + load_I(lane);
        I c0 = idx, c1 = shr<32>(idx), c2 = set_I(step), c3 = set_I(entity);
        for (int r = 0; r < 10; ++r) {  // mul32 reads only the low halves, so the high ones may hold leftovers
            const I p0 = mul32(c0, set_I(PHILOX_M0)), p1 = mul32(c2, set_I(PHILOX_M1));
            c0 = shr<32>(p1) ^ c1 ^ set_I(key[2 * r]);
            c1 = p1;
            c2 = shr<32>(p0) ^ c3 ^ set_I(key[2 * r + 1]);
            c3 = p0;
        }
        store(out, (c0 & low) | shl<32>(c1));
        store(out + 8, (c2 & low) | shl<32>(c3));
    }
}
template <bool NORMAL> static void draw_double(uint64_t seed, uint64_t first, size_t n, uint32_t step, uint32_t entity, double *out) {
    uint64_t key[20], word[128];
    uint32_t k0 = (uint32_t)seed, k1 = (uint32_t)(seed >> 32);
    for (int r = 0; r < 10; ++r, k0 += PHILOX_W0, k1 += PHILOX_W1) { key[2 * r] = k0; key[2 * r + 1] = k1; }
    uint64_t chunk = first / 16;
    size_t skip = (size_t)(first % 16);
    while (n) {
        const size_t need = (skip + n + 15) / 16, chunks = need < 8 ? need : 8;
        PGM_LANE(philox)((int64_t)chunks, chunk * 8, key, word, step, entity);
        for (size_t c = 0; c < chunks; ++c) {
            D u = to_unit(load_I(word + 16 * c)), v = to_unit(load_I(word + 16 * c + 8));
            if (NORMAL) box_muller(u, v);
            if (skip == 0 && n >= 16) {
                store(out, u);
                store(out + 8, v);
                out += 16;
                n -= 16;
            } else {  // ragged start or end
                double tmp[16];
                store(tmp, u);
                store(tmp + 8, v);
                const size_t m = 16 - skip < n ? 16 - skip : n;
                for (size_t j = 0; j < m; ++j) out[j] = tmp[skip + j];
                out += m;
                n -= m;
                skip = 0;
            }
        }
        chunk += chunks;
    }
}
static void duniform(uint64_t seed, uint64_t first, size_t n, uint32_t step, uint32_t entity, double *u) { draw_double<false>(seed, first, n, step, entity, u); }
static void dnormal(uint64_t seed, uint64_t first, size_t n, uint32_t step, uint32_t entity, double *z) { draw_double<true>(seed, first, n, step, entity, z); }
static void suniform(uint64_t seed, uint64_t first, size_t n, uint32_t step, uint32_t entity, float *u) { draw<false, 64>(seed, first, n, step, entity, u); }
static void snormal(uint64_t seed, uint64_t first, size_t n, uint32_t step, uint32_t entity, float *z) { draw<true, 64>(seed, first, n, step, entity, z); }

// --- reductions -------------------------------------------------------------

template <class F> OP double reduce(size_t n, F add) {  // add(accumulator, index, tail)
    D a0 = setd(0), a1 = a0, a2 = a0, a3 = a0;
    size_t i = 0;
    for (; i + 32 <= n; i += 32) {
        a0 = add(a0, i, Full{});
        a1 = add(a1, i + 8, Full{});
        a2 = add(a2, i + 16, Full{});
        a3 = add(a3, i + 24, Full{});
    }
    D *rest[4] = {&a0, &a1, &a2, &a3};
    int j = 0;
    for (; i + 8 <= n; i += 8, ++j) *rest[j] = add(*rest[j], i, Full{});
    if (i < n) *rest[j] = add(*rest[j], i, Part{n - i});
    return Acc::tree((a0 + a1) + (a2 + a3));
}
#define ADD [&](D a, size_t i, auto t) __attribute__((always_inline))
static double dsum(size_t n, const double *x) { return reduce(n, ADD { return a + ld(x + i, t); }); }
static double ddot(size_t n, const double *x, const double *y) {
    return reduce(n, ADD { return fma(ld(x + i, t), ld(y + i, t), a); });
}
OP D widen(const float *p, Full) { return load_cvt(p); }
OP D widen(const float *p, Part t) {
    float v[8] = {0};
    for (size_t j = 0; j < t.n; ++j) v[j] = p[j];
    return load_cvt(v);
}
static double sdot(size_t n, const float *x, const float *y) {
    return reduce(n, ADD { return fma(widen(x + i, t), widen(y + i, t), a); });
}
static void dminmax(size_t n, const double *x, double *lo, double *hi) {
    D a = setd(INF_D), b = setd(-INF_D);
    loop<8>(n, BODY {
        const D v = ld(x + i, t);
        const M8 m = m8_from(live_bits(255, t));
        a = vmin(sel(m, v, setd(INF_D)), a);  // a NaN in x is skipped
        b = vmax(sel(m, v, setd(-INF_D)), b);
    });
    double va[8], vb[8];
    store(va, a);
    store(vb, b);
    *lo = INF_D;
    *hi = -INF_D;
    for (int j = 0; j < 8; ++j) {
        if (va[j] < *lo) *lo = va[j];
        if (vb[j] > *hi) *hi = vb[j];
    }
}
static double dlogsumexp(size_t n, const double *x, double scale) {
    double lo, hi;
    dminmax(n, x, &lo, &hi);
    const double top = scale < 0 ? lo * scale : hi * scale;
    if (n == 0) return -INF_D;
    if (top - top != 0) return top;  // infinite
    double s = reduce(n, ADD { return a + live(vexp(fma(ld(x + i, t), setd(scale), setd(-top))), t); });
    double r;
    dlog(1, &s, &r);
    return top + r;
}
static void dmoment_sums(size_t n, const double *x, double center, double sums[4]) {
    Acc s[4];
    loop<8>(n, BODY {
        const int j = (int)(i / 8 & 3);
        const D d = live(ld(x + i, t) - setd(center), t), d2 = d * d;
        s[0].a[j] = s[0].a[j] + d;
        s[1].a[j] = s[1].a[j] + d2;
        s[2].a[j] = fma(d2, d, s[2].a[j]);
        s[3].a[j] = fma(d2, d2, s[3].a[j]);
    });
    for (int k = 0; k < 4; ++k) sums[k] = s[k].total();
}

// --- linear algebra ----------------------------------------------------------

static void daxpy(size_t n, double a, const double *x, double *y) {
    loop<8>(n, BODY { st(y + i, fma(setd(a), ld(x + i, t), ld(y + i, t)), t); });
}
static void saxpy(size_t n, float a, const float *x, float *y) {
    loop<16>(n, BODY { st(y + i, fma(sets(a), ld(x + i, t), ld(y + i, t)), t); });
}
static void dscal(size_t n, double a, double *x) {
    loop<8>(n, BODY { st(x + i, setd(a) * ld(x + i, t), t); });
}
static void dcsrmm(size_t rows, const int64_t *ptr, const int32_t *col, const double *val, const double *x,
                   size_t ldx, size_t nrhs, double *y, size_t ldy) {
    for (size_t r = 0; r < rows; ++r)
        loop<8>(nrhs, BODY {
            D s = setd(0);
            for (int64_t k = ptr[r]; k < ptr[r + 1]; ++k) s = fma(setd(val[k]), ld(x + (size_t)col[k] * ldx + i, t), s);
            st(y + r * ldy + i, s, t);
        });
}
// Many small systems at once: entry (i, j) of system l is a[(i*n + j)*lanes + l]. No pivoting.
static void dlu_batch(size_t n, size_t lanes, double *a, double *quality) {
#define A_(r, c) (a + ((r) * n + (c)) * lanes + i)
    loop<8>(lanes, BODY {
        D big = setd(0), small = setd(INF_D);
        for (size_t e = 0; e < n * n; ++e) big = vmax(vabs(ld(a + e * lanes + i, t)), big);
        for (size_t k = 0; k < n; ++k) {
            const D piv = ld(A_(k, k), t), inv = setd(1) / piv;
            small = vmin(small, vabs(piv));
            for (size_t r = k + 1; r < n; ++r) {
                const D l = ld(A_(r, k), t) * inv;
                st(A_(r, k), l, t);
                for (size_t c = k + 1; c < n; ++c) st(A_(r, c), fnma(l, ld(A_(k, c), t), ld(A_(r, c), t)), t);
            }
        }
        const D q = small / big;
        st(quality + i, sel(isnan_(q), setd(0), q), t);
    });
#undef A_
}
static void dlu_solve_batch(size_t n, size_t lanes, const double *lu, double *b) {
#define A_(r, c) ld(lu + ((r) * n + (c)) * lanes + i, t)
    loop<8>(lanes, BODY {
        for (size_t r = 1; r < n; ++r) {
            D s = ld(b + r * lanes + i, t);
            for (size_t c = 0; c < r; ++c) s = fnma(A_(r, c), ld(b + c * lanes + i, t), s);
            st(b + r * lanes + i, s, t);
        }
        for (size_t r = n; r-- > 0;) {
            D s = ld(b + r * lanes + i, t);
            for (size_t c = r + 1; c < n; ++c) s = fnma(A_(r, c), ld(b + c * lanes + i, t), s);
            st(b + r * lanes + i, s / A_(r, r), t);
        }
    });
#undef A_
}
static void dtridiag_batch(size_t n, size_t lanes, const double *sub, const double *diag, const double *sup,
                           double *rhs, double *work) {
    if (n == 0) return;
    loop<8>(lanes, BODY {
        D inv = setd(1) / ld(diag + i, t), c = ld(sup + i, t) * inv, d = ld(rhs + i, t) * inv;
        st(work + i, c, t);
        st(rhs + i, d, t);
        for (size_t r = 1; r < n; ++r) {
            const size_t o = r * lanes + i;
            const D s = ld(sub + o, t);
            inv = setd(1) / fnma(s, c, ld(diag + o, t));
            c = ld(sup + o, t) * inv;
            d = fnma(s, d, ld(rhs + o, t)) * inv;
            st(work + o, c, t);
            st(rhs + o, d, t);
        }
        for (size_t r = n - 1; r-- > 0;) {
            const size_t o = r * lanes + i;
            d = fnma(ld(work + o, t), d, ld(rhs + o, t));
            st(rhs + o, d, t);
        }
    });
}

// GEMM tile, 6 x NR: C += alpha * A B with A and B packed. The assembly versions do the same arithmetic.
template <class V, class T, int W> OP void gemm_tile(int64_t k, const T *a, const T *b, T *c, int64_t ldc, V alpha, V zero) {
    V acc[6][PGM_NR];
    for (auto &row : acc) for (auto &v : row) v = zero;
    for (int64_t p = 0; p < k; ++p, a += 6, b += PGM_NR * W)
        for (int r = 0; r < 6; ++r) {
            const V ar = splat(a[r]);
            for (int j = 0; j < PGM_NR; ++j) acc[r][j] = fma(load(b + j * W), ar, acc[r][j]);
        }
    for (int r = 0; r < 6; ++r)
        for (int j = 0; j < PGM_NR; ++j) store(c + r * ldc + j * W, load(c + r * ldc + j * W) + alpha * acc[r][j]);
}
static PGM_SYSV void dgemm_tile_c(int64_t k, const double *a, const double *b, double *c, int64_t ldc, const double *alpha) {
    gemm_tile<D, double, 8>(k, a, b, c, ldc, setd(*alpha), setd(0));
}
static PGM_SYSV void sgemm_tile_c(int64_t k, const float *a, const float *b, float *c, int64_t ldc, const float *alpha) {
    gemm_tile<S, float, 16>(k, a, b, c, ldc, sets(*alpha), sets(0));
}

// --- stochastic and deterministic time steps ----------------------------------

static void dou_step(size_t n, double b, double sd, double delta, const double *z, double *y, double *logw) {
    loop<8>(n, BODY {
        const D v = ld(z + i, t);
        st(y + i, fma(setd(b), ld(y + i, t), setd(sd) * (v + setd(delta))), t);
        if (logw) st(logw + i, ld(logw + i, t) - fma(setd(delta), v, setd(0.5 * delta * delta)), t);
    });
}
static void sou_step(size_t n, float b, float sd, float delta, const float *z, float *y, double *logw) {
    loop<16>(n, BODY { st(y + i, fma(sets(b), ld(y + i, t), sets(sd) * (ld(z + i, t) + sets(delta))), t); });
    if (logw) {
        const double d = delta;
        loop<8>(n, BODY { st(logw + i, ld(logw + i, t) - fma(setd(d), widen(z + i, t), setd(0.5 * d * d)), t); });
    }
}
static void drelax_step(size_t n, double decay, const double *target, double *y) {
    loop<8>(n, BODY { const D g = ld(target + i, t); st(y + i, fma(ld(y + i, t) - g, setd(decay), g), t); });
}
static void srelax_step(size_t n, float decay, const float *target, float *y) {
    loop<16>(n, BODY { const S g = ld(target + i, t); st(y + i, fma(ld(y + i, t) - g, sets(decay), g), t); });
}
static void drk_error(size_t nvar, size_t lanes, size_t m, const double *coef, const double *const *k, const double *h,
                      const double *y0, const double *y1, double rtol, double atol, double *err) {
    loop<8>(lanes, BODY {
        D worst = setd(0);
        for (size_t v = 0; v < nvar; ++v) {
            const size_t o = v * lanes + i;
            D s = setd(0);
            for (size_t j = 0; j < m; ++j) s = fma(setd(coef[j]), ld(k[j] + o, t), s);
            const D tol = fma(setd(rtol), vmax(vabs(ld(y0 + o, t)), vabs(ld(y1 + o, t))), setd(atol));
            const D e = vabs(ld(h + i, t) * s) / tol;
            worst = vmax(worst, sel(isnan_(e), setd(INF_D), e));
        }
        st(err + i, worst, t);
    });
}

// --- bit sets and tables --------------------------------------------------------

template <int W, class T> OP void lt_bits(size_t n, const T *x, const T *y, uint64_t *bits) {
    uint64_t word = 0;
    loop<W>(n, BODY {
        word |= (uint64_t)live_bits(to_bits(lt(ld(x + i, t), ld(y + i, t))), t) << (i % 64);
        if (i % 64 == 64 - W || i + W >= n) {
            bits[i / 64] = word;
            word = 0;
        }
    });
}
static void dlt_bits(size_t n, const double *x, const double *y, uint64_t *bits) { lt_bits<8>(n, x, y, bits); }
static void slt_bits(size_t n, const float *x, const float *y, uint64_t *bits) { lt_bits<16>(n, x, y, bits); }
static uint64_t popcount(size_t words, const uint64_t *bits) { return popcount_words(bits, words); }
static size_t dpack(size_t n, const double *x, const uint64_t *bits, double *out) {
    size_t k = 0, i = 0;
    for (; i + 8 <= n; i += 8) k += pack(out + k, m8_from((unsigned)(bits[i / 64] >> (i % 64)) & 255u), load(x + i));
    for (; i < n; ++i) if (bits[i / 64] >> (i % 64) & 1) out[k++] = x[i];
    return k;
}
static size_t spack(size_t n, const float *x, const uint64_t *bits, float *out) {
    size_t k = 0, i = 0;
    for (; i + 16 <= n; i += 16) k += pack(out + k, m16_from((unsigned)(bits[i / 64] >> (i % 64)) & 65535u), load(x + i));
    for (; i < n; ++i) if (bits[i / 64] >> (i % 64) & 1) out[k++] = x[i];
    return k;
}
// Bit-sliced counters: plane p holds bit p of 64 counts per word. Plain loops vectorize well here.
static uint64_t bits_count_add(size_t words, size_t planes, uint64_t *count, const uint64_t *bits) {
    uint64_t lost = 0;
    for (size_t w = 0; w < words; ++w) {
        uint64_t carry = bits[w];
        for (size_t p = 0; p < planes; ++p) {
            const uint64_t old = count[p * words + w];
            count[p * words + w] = old ^ carry;
            carry &= old;
        }
        lost |= carry;
    }
    return lost;
}
static void bits_count_ge(size_t words, size_t planes, const uint64_t *count, uint64_t k, uint64_t *out) {
    const bool too_big = planes < 64 && k >> planes != 0;
    for (size_t w = 0; w < words; ++w) {
        uint64_t gt = 0, same = too_big ? 0 : ~0ull;
        for (size_t p = planes; p-- > 0;) {
            const uint64_t c = count[p * words + w];
            if (p < 64 && (k >> p & 1)) same &= c;
            else { gt |= same & c; same &= ~c; }
        }
        out[w] = gt | same;
    }
}
static void dlut(size_t n, const double *x, double x0, double inv_dx, size_t m, const double *table, double *y) {
    loop<8>(n, BODY {
        const D v = ld(x + i, t);
        const D p = vmin(vmax((v - setd(x0)) * setd(inv_dx), setd(0)), setd((double)(m - 1)));  // NaN becomes 0
        const D f = vmin(vfloor(p), setd((double)(m - 2)));
        const I ix = kbits(f) & set_I(0xffffffffu);
        const D a = gather(table, ix), b = gather(table + 1, ix);
        st(y + i, sel(isnan_(v), v, fma(p - f, b - a, a)), t);
    });
}
static void slut(size_t n, const float *x, float x0, float inv_dx, size_t m, const float *table, float *y) {
    loop<16>(n, BODY {
        const S v = ld(x + i, t);
        const S p = vmin(vmax((v - sets(x0)) * sets(inv_dx), sets(0)), sets((float)(m - 1)));
        const S f = vmin(vfloor(p), sets((float)(m - 2)));
        const U ix = kbits(f) & set_U(0x3fffffu);
        const S a = gather(table, ix), b = gather(table + 1, ix);
        st(y + i, sel(isnan_(v), v, fma(p - f, b - a, a)), t);
    });
}

// --- losses, optimizers, filters ---------------------------------------------------

static double dlogistic_nll(size_t n, const double *eta, const double *y, const double *w, double *grad) {
    return reduce(n, ADD {
        const D e = ld(eta + i, t), v = ld(y + i, t), wt = w ? ld(w + i, t) : setd(1);
        if (grad) st(grad + i, wt * (vsigmoid(e) - v), t);
        return a + live(wt * fnma(v, e, vsoftplus(e)), t);
    });
}
static double dpoisson_nll(size_t n, const double *eta, const double *y, const double *w, double *grad) {
    return reduce(n, ADD {
        const D e = ld(eta + i, t), v = ld(y + i, t), wt = w ? ld(w + i, t) : setd(1), rate = vexp(e);
        if (grad) st(grad + i, wt * (rate - v), t);
        return a + live(wt * fnma(v, e, rate), t);
    });
}
static double dpinball(size_t n, double tau, const double *q, const double *y, double *grad) {
    return reduce(n, ADD {
        const D e = ld(y + i, t) - ld(q + i, t);
        const M8 under = lt(setd(0), e);  // the quantile is below the observation
        if (grad) st(grad + i, sel(under, setd(-tau), setd(1 - tau)), t);
        return a + e * sel(under, setd(tau), setd(tau - 1));
    });
}
static void dcrps_normal(size_t n, const double *mu, const double *sigma, const double *y, double *crps) {
    loop<8>(n, BODY {
        const D s = ld(sigma + i, t), z = (ld(y + i, t) - ld(mu + i, t)) / s;
        const D c = fma(z, fma(setd(2), vnorm_cdf(z), setd(-1)), fma(setd(2), vnorm_pdf(z), setd(-0.56418958354775628695)));
        st(crps + i, s * c, t);
    });
}
static double int_pow(double b, uint64_t e) {
    double r = 1;
    for (; e; e >>= 1, b *= b) if (e & 1) r *= b;
    return r;
}
static void dadam(size_t n, const double *g, double *m, double *v, double *p, double lr, double b1, double b2, double eps, uint64_t step) {
    const double cm = 1 / (1 - int_pow(b1, step)), cv = 1 / (1 - int_pow(b2, step));
    loop<8>(n, BODY {
        const D d = ld(g + i, t);
        const D mm = fma(setd(b1), ld(m + i, t), setd(1 - b1) * d), vv = fma(setd(b2), ld(v + i, t), setd(1 - b2) * d * d);
        st(m + i, mm, t);
        st(v + i, vv, t);
        st(p + i, ld(p + i, t) - setd(lr) * (mm * setd(cm)) / (vsqrt(vv * setd(cv)) + setd(eps)), t);
    });
}
static void sadam(size_t n, const float *g, float *m, float *v, float *p, float lr, float b1, float b2, float eps, uint64_t step) {
    const float cm = (float)(1 / (1 - int_pow(b1, step))), cv = (float)(1 / (1 - int_pow(b2, step)));
    loop<16>(n, BODY {
        const S d = ld(g + i, t);
        const S mm = fma(sets(b1), ld(m + i, t), sets(1 - b1) * d), vv = fma(sets(b2), ld(v + i, t), sets(1 - b2) * d * d);
        st(m + i, mm, t);
        st(v + i, vv, t);
        st(p + i, ld(p + i, t) - sets(lr) * (mm * sets(cm)) / (vsqrt(vv * sets(cv)) + sets(eps)), t);
    });
}
static void dkalman_step(size_t n, const double *z, const double *q, const double *r, double *mean, double *var, double *loglik) {
    loop<8>(n, BODY {
        const D obs = ld(z + i, t), m = ld(mean + i, t), p = ld(var + i, t) + ld(q + i, t);
        const D s = p + ld(r + i, t), gain = p / s, e = obs - m;
        const M8 gap = isnan_(obs);  // no observation: predict only
        st(mean + i, sel(gap, m, fma(gain, e, m)), t);
        st(var + i, sel(gap, p, p * (ld(r + i, t) / s)), t);
        if (loglik) {
            const D l = setd(-0.5) * (vlog(setd(6.283185307179586477) * s) + e * e / s);
            st(loglik + i, sel(gap, ld(loglik + i, t), ld(loglik + i, t) + l), t);
        }
    });
}
#include "lanes.inl"
#include "process.inl"
#undef BODY
#undef ADD
}  // namespace PGM_ISA

extern "C" const pgm_table PGM_TABLE = {
#define K(ret, name, params, args) PGM_ISA::name,
#include "kernels.def"
#undef K
    PGM_NR * 8, PGM_NR * 16,
#ifdef PGM_DTILE
    PGM_DTILE, PGM_STILE,
#else
    PGM_ISA::dgemm_tile_c, PGM_ISA::sgemm_tile_c,
#endif
    PGM_ISA::dgemm_tile_c, PGM_ISA::sgemm_tile_c,
#ifdef PGM_DTILE
#define L(name, params) PGM_LANE(name), PGM_ISA::name##_c,
#else
#define L(name, params) PGM_ISA::name##_c, PGM_ISA::name##_c,
#endif
    PGM_LANES(L)
#undef L
};
