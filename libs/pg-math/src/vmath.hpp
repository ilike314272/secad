// Elementary functions on logical vectors. One sequence of operations for every backend,
// with every FMA written out, so all backends return the same bits.
#pragma once
#include "normal_coeffs.h"

// 1.5 * 2^52 and 1.5 * 2^23: adding one places a small integer in the low mantissa bits.
#define MAGIC_D 6755399441055744.0
#define MAGIC_S 12582912.0f
#define INF_D __builtin_inf()
#define INF_S __builtin_inff()

OP D splat(double x) { return setd(x); }
OP S splat(float x) { return sets(x); }
template <int N> OP D poly(D x, const double (&c)[N]) {  // c[0] is the highest power
    D r = setd(c[0]);
    for (int i = 1; i < N; ++i) r = fma(r, x, setd(c[i]));
    return r;
}
template <int N> OP S poly(S x, const float (&c)[N]) {
    S r = sets(c[0]);
    for (int i = 1; i < N; ++i) r = fma(r, x, sets(c[i]));
    return r;
}
OP I kbits(D k) { return bits(k + setd(MAGIC_D)); }
OP U kbits(S k) { return bits(k + sets(MAGIC_S)); }
OP D pow2i(D k) { return from_bits(shl<52>(kbits(k) + set_I(1023))); }  // integer k in [-1022, 1023]
OP S pow2i(S k) { return from_bits(shl<23>(kbits(k) + set_U(127))); }
OP D vand(D x, D mask) { return from_bits(bits(x) & bits(mask)); }
OP D vabs(D x) { return from_bits(bits(x) & set_I(0x7fffffffffffffffull)); }
OP S vabs(S x) { return from_bits(bits(x) & set_U(0x7fffffffu)); }
OP D neg(D x) { return from_bits(bits(x) ^ set_I(0x8000000000000000ull)); }
OP S neg(S x) { return from_bits(bits(x) ^ set_U(0x80000000u)); }
OP D copysign_(D m, D s) { return from_bits(bits(m) | (bits(s) & set_I(0x8000000000000000ull))); }  // m >= 0
OP S copysign_(S m, S s) { return from_bits(bits(m) | (bits(s) & set_U(0x80000000u))); }

// --- double ---------------------------------------------------------------

static const double c_expm1[12] = {1.0 / 6227020800, 1.0 / 479001600, 1.0 / 39916800, 1.0 / 3628800, 1.0 / 362880,
                                   1.0 / 40320, 1.0 / 5040, 1.0 / 720, 1.0 / 120, 1.0 / 24, 1.0 / 6, 0.5};
OP D expm1_reduced(D r) { return fma(poly(r, c_expm1) * r, r, r); }  // |r| <= ln2/2
OP D reduce_ln2(D x, D &k) {
    k = vround(x * setd(1.4426950408889634));
    const D r = fnma(k, setd(6.93147180369123816490e-01), x);
    return fnma(k, setd(1.90821492927058770002e-10), r);
}
OP D vexp(D x) {
    x = vmax(setd(-746), vmin(setd(710), x));  // NaN is the second operand, so it survives
    D k;
    const D r = reduce_ln2(x, k);
    const D p = setd(1) + expm1_reduced(r);
    const D k1 = vfloor(k * setd(0.5));  // two factors reach subnormal results and overflow correctly
    return p * pow2i(k1) * pow2i(k - k1);
}
OP D vexpm1(D x) {
    const D y = vmax(setd(-50), vmin(setd(710), x));
    D k;
    const D r = reduce_ln2(y, k);
    const D p = expm1_reduced(r), t = pow2i(k - setd(1));
    return sel(eq(k, setd(0)), p, setd(2) * fma(t, p, t - setd(0.5)));
}
OP D vlog(D x) {
    const M8 sub = lt(x, setd(2.2250738585072014e-308));
    const D xs = sel(sub, x * setd(18014398509481984.0), x);
    // Split x = 2^e m with m in [sqrt(1/2), sqrt(2)).
    const I biased = shr<52>(bits(xs) - set_I(0x3fe6a09e667f3bcdull) + set_I(1023ull << 52));
    const D m = from_bits(bits(xs) - shl<52>(biased - set_I(1023)));
    D e = from_bits(biased + set_I(0x4338000000000000ull)) - setd(MAGIC_D + 1023);
    e = sel(sub, e - setd(54), e);
    const D f = m - setd(1), s = f / (setd(2) + f), z = s * s, h = setd(0.5) * f * f;
    static const double c[] = {1.479819860511658591e-01, 1.531383769920937332e-01, 1.818357216161805012e-01,
                               2.222219843214978396e-01, 2.857142874366239149e-01, 3.999999999940941908e-01,
                               6.666666666666735130e-01};
    const D lo = fma(s, h + poly(z, c) * z, e * setd(1.90821492927058770002e-10));
    D r = fma(e, setd(6.93147180369123816490e-01), f - (h - lo));
    r = sel(eq(x, setd(INF_D)), x, r);
    r = sel(eq(x, setd(0)), setd(-INF_D), r);
    return sel(lt(x, setd(0)), setd(__builtin_nan("")), sel(isnan_(x), x, r));
}
OP D vlog1p(D x) {
    const D u = setd(1) + x;
    const D c = sel(lt(x, setd(1)), x - (u - setd(1)), setd(1) - (u - x));  // rounding lost in u
    const D r = vlog(u) + c / u;
    return sel(eq(u, setd(INF_D)), u, sel(eq(x, setd(-1)), setd(-INF_D), r));
}
OP void sincos_quadrant(D r, I q, D &s, D &c) {  // |r| <= pi/4, q counts quarter turns
    static const double cs[] = {1.58969099521155010221e-10, -2.50507602534068634195e-08, 2.75573137070700676789e-06,
                                -1.98412698298579493134e-04, 8.33333333332248946124e-03, -1.66666666666666324348e-01};
    static const double cc[] = {-1.13596475577881948265e-11, 2.08757232129817482790e-09, -2.75573143513906633035e-07,
                                2.48015872894767294178e-05, -1.38888888888741095749e-03, 4.16666666666666019037e-02};
    const D z = r * r, sn = fma(poly(z, cs) * z, r, r);
    const D hz = setd(0.5) * z, w = setd(1) - hz;
    const D cn = w + fma(z * z, poly(z, cc), (setd(1) - w) - hz);
    const M8 even = iszero(q & set_I(1));
    s = from_bits(bits(sel(even, sn, cn)) ^ shl<62>(q & set_I(2)));
    c = from_bits(bits(sel(even, cn, sn)) ^ shl<62>((q + set_I(1)) & set_I(2)));
}
OP void vsincos(D x, D &s, D &c) {  // accurate for |x| <= 1e5
    const D k = vround(x * setd(0.63661977236758134308));
    D r = fnma(k, setd(0x1.921fb54442d18p+0), x);
    r = fnma(k, setd(0x1.1a62633145c07p-54), r);
    r = fnma(k, setd(-0x1.f1976b7ed8fbcp-110), r);
    sincos_quadrant(r, kbits(k), s, c);
}
OP void vsincos_turns(D t, D &s, D &c) {  // sin and cos of 2 pi t for t in [0, 1]
    const D x = t * setd(4), k = vround(x);
    sincos_quadrant((x - k) * setd(0x1.921fb54442d18p+0), kbits(k), s, c);
}
OP D vtanh(D x) {
    const D e = vexpm1(setd(2) * vmin(setd(22), vabs(x)));
    return sel(isnan_(x), x, copysign_(e / (e + setd(2)), x));
}
OP D vsigmoid(D x) {
    const D e = vexp(neg(vabs(x)));
    return sel(lt(x, setd(0)), e, setd(1)) / (setd(1) + e);
}
OP D vsoftplus(D x) { return vmax(setd(0), x) + vlog1p(vexp(neg(vabs(x)))); }
OP D vpow(D x, D y) { return sel(eq(y, setd(0)), setd(1), vexp(y * vlog(x))); }  // x >= 0
OP D vphi1(D x) { return sel(eq(x, setd(0)), setd(1), vexpm1(x) / x); }          // (e^x - 1)/x
OP D vlgamma(D x) {  // x > 0: shift to x >= 8, then Stirling's series
    D p = setd(1), y = x;
    for (int i = 0; i < 8; ++i) {
        const M8 m = lt(y, setd(8));
        p = sel(m, p * y, p);
        y = sel(m, y + setd(1), y);
    }
    static const double c[] = {1.0 / 156, -691.0 / 360360, 1.0 / 1188, -1.0 / 1680, 1.0 / 1260, -1.0 / 360, 1.0 / 12};
    const D w = setd(1) / y;
    const D tail = fma(poly(w * w, c), w, setd(0.91893853320467274178));
    const D r = fma(y - setd(0.5), vlog(y), tail - y) - vlog(p);
    return sel(eq(x, setd(INF_D)), x, r);
}
OP D exp_half_square(D z) {  // exp(-z^2/2), with the rounding error of z^2 put back
    const D h = z * z, lo = fma(z, z, neg(h));
    return vexp(h * setd(-0.5)) * fnma(lo, setd(0.5), setd(1));
}
OP D vnorm_pdf(D x) {
    return sel(isnan_(x), x, exp_half_square(vmin(setd(40), vabs(x))) * setd(0.39894228040143267794));
}
OP D vnorm_cdf(D x) {  // relative accuracy is kept in the lower tail
    const D z = vmin(setd(40), vabs(x));
    const D t = (z - setd(PGM_NQ_C)) / (z + setd(PGM_NQ_C));
    D g = setd(pgm_nq[PGM_NQ_N - 1]);
    for (int i = PGM_NQ_N - 2; i >= 0; --i) g = fma(g, t, setd(pgm_nq[i]));
    const D q = exp_half_square(z) * (g / (setd(1) + z));
    return sel(isnan_(x), x, sel(lt(x, setd(0)), q, setd(1) - q));
}
OP D vnorm_ppf(D p) {  // Wichura, algorithm AS 241 (1988); NaN outside [0, 1]
    static const double a[] = {2.5090809287301226727e3, 3.3430575583588128105e4, 6.7265770927008700853e4, 4.5921953931549871457e4,
                               1.3731693765509461125e4, 1.9715909503065514427e3, 1.3314166789178437745e2, 3.3871328727963666080e0};
    static const double b[] = {5.2264952788528545610e3, 2.8729085735721942674e4, 3.9307895800092710610e4, 2.1213794301586595867e4,
                               5.3941960214247511077e3, 6.8718700749205790830e2, 4.2313330701600911252e1, 1.0};
    static const double c[] = {7.74545014278341407640e-4, 2.27238449892691845833e-2, 2.41780725177450611770e-1, 1.27045825245236838258e0,
                               3.64784832476320460504e0, 5.76949722146069140550e0, 4.63033784615654529590e0, 1.42343711074968357734e0};
    static const double d[] = {1.05075007164441684324e-9, 5.47593808499534494600e-4, 1.51986665636164571966e-2, 1.48103976427480074590e-1,
                               6.89767334985100004550e-1, 1.67638483018380384940e0, 2.05319162663775882187e0, 1.0};
    static const double e[] = {2.01033439929228813265e-7, 2.71155556874348757815e-5, 1.24266094738807843860e-3, 2.65321895265761230930e-2,
                               2.96560571828504891230e-1, 1.78482653991729133580e0, 5.46378491116411436990e0, 6.65790464350110377720e0};
    static const double f[] = {2.04426310338993978564e-15, 1.42151175831644588870e-7, 1.84631831751005468180e-5, 7.86869131145613259100e-4,
                               1.48753612908506148525e-2, 1.36929880922735805310e-1, 5.99832206555887937690e-1, 1.0};
    const D q = p - setd(0.5), r0 = fnma(q, q, setd(0.180625));
    const D mid = q * poly(r0, a) / poly(r0, b);
    const D t = vsqrt(neg(vlog(vmin(p, setd(1) - p))));
    const D r1 = t - setd(1.6), r2 = t - setd(5);
    const D tail = sel(le(t, setd(5)), poly(r1, c) / poly(r1, d), poly(r2, e) / poly(r2, f));
    const D r = sel(le(vabs(q), setd(0.425)), mid, sel(lt(q, setd(0)), neg(tail), tail));
    return sel(eq(p, setd(0)), setd(-INF_D), sel(eq(p, setd(1)), setd(INF_D), r));
}

// --- float ----------------------------------------------------------------

OP S reduce_ln2(S x, S &k) {
    k = vround(x * sets(1.44269504f));
    return fnma(k, sets(-0x1.05c61p-29f), fnma(k, sets(0x1.62e43p-1f), x));
}
static const float c_expm1s[6] = {1.0f / 5040, 1.0f / 720, 1.0f / 120, 1.0f / 24, 1.0f / 6, 0.5f};
OP S expm1_reduced(S r) { return fma(poly(r, c_expm1s) * r, r, r); }
OP S vexp(S x) {
    x = vmax(sets(-104), vmin(sets(89), x));
    S k;
    const S r = reduce_ln2(x, k);
    const S p = sets(1) + expm1_reduced(r), k1 = vfloor(k * sets(0.5f));
    return p * pow2i(k1) * pow2i(k - k1);
}
OP S vexpm1(S x) {
    const S y = vmax(sets(-20), vmin(sets(89), x));
    S k;
    const S r = reduce_ln2(y, k);
    const S p = expm1_reduced(r), t = pow2i(k - sets(1));
    return sel(eq(k, sets(0)), p, sets(2) * fma(t, p, t - sets(0.5f)));
}
OP S vlog(S x) {
    const M16 sub = lt(x, sets(1.17549435e-38f));
    const S xs = sel(sub, x * sets(33554432.0f), x);
    const U biased = shr<23>(bits(xs) - set_U(0x3f3504f3u) + set_U(127u << 23));
    const S m = from_bits(bits(xs) - shl<23>(biased - set_U(127)));
    S e = from_bits(biased + set_U(0x4b400000u)) - sets(MAGIC_S + 127);
    e = sel(sub, e - sets(25), e);
    const S f = m - sets(1), s = f / (sets(2) + f), z = s * s, h = sets(0.5f) * f * f;
    static const float c[] = {2.0f / 9, 2.0f / 7, 2.0f / 5, 2.0f / 3};
    const S lo = fma(s, h + poly(z, c) * z, e * sets(-0x1.05c61p-29f));
    S r = fma(e, sets(0x1.62e43p-1f), f - (h - lo));
    r = sel(eq(x, sets(INF_S)), x, r);
    r = sel(eq(x, sets(0)), sets(-INF_S), r);
    return sel(lt(x, sets(0)), sets(__builtin_nanf("")), sel(isnan_(x), x, r));
}
OP void sincos_quadrant(S r, U q, S &s, S &c) {
    static const float cs[] = {1.0f / 362880, -1.0f / 5040, 1.0f / 120, -1.0f / 6};
    static const float cc[] = {-1.0f / 3628800, 1.0f / 40320, -1.0f / 720, 1.0f / 24};
    const S z = r * r, sn = fma(poly(z, cs) * z, r, r);
    const S cn = fma(z * z, poly(z, cc), fnma(z, sets(0.5f), sets(1)));
    const M16 even = iszero(q & set_U(1));
    s = from_bits(bits(sel(even, sn, cn)) ^ shl<30>(q & set_U(2)));
    c = from_bits(bits(sel(even, cn, sn)) ^ shl<30>((q + set_U(1)) & set_U(2)));
}
OP void vsincos(S x, S &s, S &c) {  // accurate for |x| <= 1e4
    const S k = vround(x * sets(0.636619772f));
    S r = fnma(k, sets(0x1.921fb6p+0f), x);
    r = fnma(k, sets(-0x1.777a5cp-25f), r);
    r = fnma(k, sets(-0x1.ee59dap-50f), r);
    sincos_quadrant(r, kbits(k), s, c);
}
OP void vsincos_turns(S t, S &s, S &c) {
    const S x = t * sets(4), k = vround(x);
    sincos_quadrant((x - k) * sets(0x1.921fb6p+0f), kbits(k), s, c);
}
OP S vtanh(S x) {
    const S e = vexpm1(sets(2) * vmin(sets(10), vabs(x)));
    return sel(isnan_(x), x, copysign_(e / (e + sets(2)), x));
}
OP S vsigmoid(S x) {
    const S e = vexp(neg(vabs(x)));
    return sel(lt(x, sets(0)), e, sets(1)) / (sets(1) + e);
}
OP S vpow(S x, S y) { return sel(eq(y, sets(0)), sets(1), vexp(y * vlog(x))); }
