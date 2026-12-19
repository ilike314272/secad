// Tests for pg-math. Every check runs on each instruction set this CPU supports, and every kernel's
// output is compared bit for bit with the scalar version.
#include "kernels.h"
#include "pgmath/pgmath.h"
#include "reference.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

using Vec = std::vector<double>;
using VecF = std::vector<float>;
using Bits = std::vector<uint64_t>;
static int failures = 0, checks = 0;
static const double INF = std::numeric_limits<double>::infinity(), NaN = std::numeric_limits<double>::quiet_NaN();

static void check(bool ok, const char *what, double got = 0, double limit = 0) {
    ++checks;
    if (!ok) {
        ++failures;
        std::printf("FAIL [%s] %s (got %.6g, limit %.6g)\n", pgm_isa_name(pgm_get_isa()), what, got, limit);
    }
}
static void below(double got, double limit, const char *what) { check(got <= limit, what, got, limit); }

static double ulp(double x) {
    x = std::fabs(x);
    return x < 2.3e-308 ? 4.94e-324 : std::nextafter(x, INF) - x;
}
static Vec uniform(size_t n, uint32_t entity, double lo = 0, double hi = 1) {
    Vec u(n);
    pgm_duniform(99, 0, n, 0, entity, u.data());
    for (double &v : u) v = lo + (hi - lo) * v;
    return u;
}

// --- accuracy ---------------------------------------------------------------------

static bool report = false;
typedef void (*Fn)(size_t, const double *, double *);
template <size_t N> static void accuracy(const char *name, const Ref (&ref)[N], Fn f, double max_ulp, double absolute = 0) {
    Vec x(N), y(N);
    for (size_t i = 0; i < N; ++i) x[i] = ref[i].x;
    f(N, x.data(), y.data());
    double worst = 0, at = 0;
    for (size_t i = 0; i < N; ++i) {
        const double e = y[i] == ref[i].hi && std::isinf(y[i]) ? 0 : std::fabs((y[i] - ref[i].hi) - ref[i].lo) / (ulp(ref[i].hi) + absolute);
        if (!(e <= worst)) worst = e, at = x[i];
    }
    if (report) std::printf("  %-10s max error %6.2f ulp at x = %.6g\n", name, worst, at);
    below(worst, max_ulp, name);
}
static void sin_only(size_t n, const double *x, double *y) { Vec c(n); pgm_dsincos(n, x, y, c.data()); }
static void cos_only(size_t n, const double *x, double *y) { Vec s(n); pgm_dsincos(n, x, s.data(), y); }

static void float_accuracy(const char *name, void (*f)(size_t, const float *, float *), double (*g)(double), double lo, double hi, double max_ulp) {
    const size_t n = 200001;
    VecF x(n), y(n);
    for (size_t i = 0; i < n; ++i) x[i] = (float)(lo + (hi - lo) * (double)i / (n - 1));
    f(n, x.data(), y.data());
    double worst = 0, at = 0;
    for (size_t i = 0; i < n; ++i) {
        const double t = g(x[i]);
        const float r = (float)std::fabs(t);
        const double u = std::max((double)(std::nextafter(r, INFINITY) - r), 1.4e-45), e = std::fabs(y[i] - t) / u;
        if (!(e <= worst)) worst = e, at = x[i];
    }
    if (report) std::printf("  %-10s max error %6.2f float ulp at x = %.6g\n", name, worst, at);
    below(worst, max_ulp, name);
}
static void ssin_only(size_t n, const float *x, float *y) { VecF c(n); pgm_ssincos(n, x, y, c.data()); }
static void scos_only(size_t n, const float *x, float *y) { VecF s(n); pgm_ssincos(n, x, s.data(), y); }

static void test_functions() {
    accuracy("exp", ref_exp, pgm_dexp, 1.5);
    accuracy("log", ref_log, pgm_dlog, 1.5);
    accuracy("expm1", ref_expm1, pgm_dexpm1, 3);
    accuracy("log1p", ref_log1p, pgm_dlog1p, 3);
    accuracy("sin", ref_sin, sin_only, 1.5);
    accuracy("cos", ref_cos, cos_only, 1.5);
    accuracy("tanh", ref_tanh, pgm_dtanh, 4);
    accuracy("sigmoid", ref_sigmoid, pgm_dsigmoid, 3);
    accuracy("softplus", ref_softplus, pgm_dsoftplus, 4);
    accuracy("norm_cdf", ref_norm_cdf, pgm_dnorm_cdf, 8);
    accuracy("norm_ppf", ref_norm_ppf, pgm_dnorm_ppf, 8);
    accuracy("lgamma", ref_lgamma, pgm_dlgamma, 4, 1.5e-15);  // absolute error, 6e-15, near the zeros at 1 and 2
    float_accuracy("sexp", pgm_sexp, [](double x) { return std::exp(x); }, -100, 88, 1.5);
    float_accuracy("slog", pgm_slog, [](double x) { return std::log(x); }, 1e-3, 50, 1.5);
    float_accuracy("sexpm1", pgm_sexpm1, [](double x) { return std::expm1(x); }, -15, 80, 3);
    float_accuracy("stanh", pgm_stanh, [](double x) { return std::tanh(x); }, -12, 12, 4);
    float_accuracy("ssigmoid", pgm_ssigmoid, [](double x) { return 1 / (1 + std::exp(-x)); }, -80, 30, 3);
    float_accuracy("ssin", ssin_only, [](double x) { return std::sin(x); }, -1e4, 1e4, 1.5);
    float_accuracy("scos", scos_only, [](double x) { return std::cos(x); }, -1e4, 1e4, 1.5);

    struct { Fn f; double x, y; const char *name; } special[] = {
        {pgm_dexp, -INF, 0, "exp(-inf)"}, {pgm_dexp, INF, INF, "exp(inf)"}, {pgm_dexp, 1000, INF, "exp(1000)"}, {pgm_dexp, 0, 1, "exp(0)"},
        {pgm_dlog, 0, -INF, "log(0)"}, {pgm_dlog, INF, INF, "log(inf)"}, {pgm_dlog, 1, 0, "log(1)"},
        {pgm_dexpm1, -INF, -1, "expm1(-inf)"}, {pgm_dexpm1, INF, INF, "expm1(inf)"},
        {pgm_dlog1p, -1, -INF, "log1p(-1)"}, {pgm_dlog1p, INF, INF, "log1p(inf)"},
        {pgm_dtanh, INF, 1, "tanh(inf)"}, {pgm_dtanh, -INF, -1, "tanh(-inf)"}, {pgm_dsigmoid, -INF, 0, "sigmoid(-inf)"},
        {pgm_dnorm_cdf, -INF, 0, "cdf(-inf)"}, {pgm_dnorm_cdf, INF, 1, "cdf(inf)"}, {pgm_dnorm_cdf, 0, 0.5, "cdf(0)"},
        {pgm_dnorm_ppf, 0, -INF, "ppf(0)"}, {pgm_dnorm_ppf, 1, INF, "ppf(1)"}, {pgm_dnorm_ppf, 0.5, 0, "ppf(0.5)"},
        {pgm_dphi1, 0, 1, "phi1(0)"}};
    for (auto &s : special) { double y; s.f(1, &s.x, &y); check(y == s.y, s.name, y, s.y); }
    for (Fn f : {pgm_dexp, pgm_dlog, pgm_dexpm1, pgm_dlog1p, pgm_dtanh, pgm_dsigmoid, pgm_dnorm_cdf, pgm_dnorm_ppf, pgm_dnorm_pdf}) {
        double y; f(1, &NaN, &y); check(std::isnan(y), "NaN in, NaN out", y);
    }
    const double bad = -1; double y;
    pgm_dlog(1, &bad, &y); check(std::isnan(y), "log(-1)");
    pgm_dnorm_ppf(1, &bad, &y); check(std::isnan(y), "ppf(-1)");

    // Extreme-value quantiles against their definitions, across the xi = 0 limit.
    const Vec u = uniform(500, 3);
    Vec q(500);
    for (double xi : {-0.3, 0.0, 1e-9, 0.2}) {
        double e1 = 0, e2 = 0;
        pgm_dgev_ppf(500, u.data(), 2, 3, xi, q.data());
        for (int i = 0; i < 500; ++i) {
            const double z = (q[i] - 2) / 3, t = xi == 0 ? std::exp(-z) : std::exp(-std::log1p(xi * z) / xi);
            e1 = std::max(e1, std::fabs(std::exp(-t) - u[i]));
        }
        pgm_dgpd_ppf(500, u.data(), 2, 3, xi, q.data());
        for (int i = 0; i < 500; ++i) {
            const double z = (q[i] - 2) / 3, sf = xi == 0 ? std::exp(-z) : std::exp(-std::log1p(xi * z) / xi);
            e2 = std::max(e2, std::fabs(1 - sf - u[i]));
        }
        below(e1, 1e-13, "GEV quantile round trip");
        below(e2, 1e-13, "GPD quantile round trip");
    }
    Vec base = uniform(300, 4, 0, 4), p(300);
    pgm_dpow1(300, base.data(), 0.8, p.data());
    double e = 0;
    for (int i = 0; i < 300; ++i) e = std::max(e, std::fabs(p[i] / std::pow(base[i], 0.8) - 1));
    below(e, 1e-15, "pow 0.8");
}

// --- random numbers -------------------------------------------------------------------

static void test_random() {
    // Known answers published with the Random123 library.
    const uint32_t ctr[3][4] = {{0, 0, 0, 0}, {~0u, ~0u, ~0u, ~0u}, {0x243f6a88, 0x85a308d3, 0x13198a2e, 0x03707344}};
    const uint32_t key[3][2] = {{0, 0}, {~0u, ~0u}, {0xa4093822, 0x299f31d0}};
    const uint32_t want[3][4] = {{0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8}, {0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd},
                                 {0xd16cfe09, 0x94fdcceb, 0x5001e420, 0x24126ea1}};
    for (int i = 0; i < 3; ++i) {
        uint32_t out[4];
        pgm_philox4x32(ctr[i], key[i], out);
        check(!std::memcmp(out, want[i], 16), "Philox known answer");
    }
    // The vector versions are the same generator, including across the 32-bit boundary of the block number.
    const uint64_t seed = 0x123456789abcdef0ull;
    const uint32_t k[2] = {(uint32_t)seed, (uint32_t)(seed >> 32)};
    for (uint64_t first : {uint64_t(0), uint64_t(16 * ((1ull << 32) / 8 - 1))}) {
        double u[32];
        pgm_duniform(seed, first, 32, 7, 11, u);
        bool ok = true;
        for (uint64_t i = 0; i < 32; ++i) {
            const uint64_t s = first + i, block = s / 16 * 8 + s % 8;
            const uint32_t c[4] = {(uint32_t)block, (uint32_t)(block >> 32), 7, 11};
            uint32_t w[4];
            pgm_philox4x32(c, k, w);
            const int o = s % 16 < 8 ? 0 : 2;
            ok &= u[i] == std::ldexp((double)(((uint64_t)w[o + 1] << 32 | w[o]) >> 12) + 0.5, -52);
        }
        check(ok, "double stream matches scalar Philox");
        float f[64];
        const uint64_t ff = first * 8;
        pgm_suniform(seed, ff, 64, 7, 11, f);
        ok = true;
        for (uint64_t i = 0; i < 64; ++i) {
            const uint64_t s = ff + i, block = s / 64 * 16 + s % 16;
            const uint32_t c[4] = {(uint32_t)block, (uint32_t)(block >> 32), 7, 11};
            uint32_t w[4];
            pgm_philox4x32(c, k, w);
            ok &= f[i] == std::ldexp((float)(w[s % 64 / 16] >> 9) + 0.5f, -23);
        }
        check(ok, "float stream matches scalar Philox");
    }
    // A range split anywhere gives the same values.
    Vec whole(300), part(300);
    VecF wf(300), pf(300);
    pgm_dnormal(5, 13, 300, 1, 2, whole.data());
    pgm_snormal(5, 13, 300, 1, 2, wf.data());
    for (size_t cut : {1, 5, 64, 131, 299}) {
        pgm_dnormal(5, 13, cut, 1, 2, part.data());
        pgm_dnormal(5, 13 + cut, 300 - cut, 1, 2, part.data() + cut);
        pgm_snormal(5, 13, cut, 1, 2, pf.data());
        pgm_snormal(5, 13 + cut, 300 - cut, 1, 2, pf.data() + cut);
        check(whole == part && wf == pf, "split range gives the same normals");
    }
    // Distribution: moments, and the Kolmogorov-Smirnov distance (1% critical value 1.63 / sqrt(n)).
    const size_t n = 1 << 20;
    Vec z(n), c(n);
    VecF zf(n);
    pgm_dnormal(1, 0, n, 0, 0, z.data());
    pgm_snormal(1, 0, n, 0, 1, zf.data());
    for (int which = 0; which < 2; ++which) {
        if (which) for (size_t i = 0; i < n; ++i) z[i] = zf[i];
        pgm_moments m;
        pgm_moments_init(&m, 0);
        pgm_moments_add(&m, n, z.data());
        const pgm_summary s = pgm_moments_summary(&m);
        below(std::fabs(s.mean), 5 / std::sqrt((double)n), "normal mean");
        below(std::fabs(s.variance - 1), 5 * std::sqrt(2.0 / n), "normal variance");
        below(std::fabs(s.skewness), 5 * std::sqrt(6.0 / n), "normal skewness");
        below(std::fabs(s.excess_kurtosis), 5 * std::sqrt(24.0 / n), "normal kurtosis");
        std::sort(z.begin(), z.end());
        pgm_dnorm_cdf(n, z.data(), c.data());
        double ks = 0;
        for (size_t i = 0; i < n; ++i) ks = std::max(ks, std::max((i + 1.0) / n - c[i], c[i] - (double)i / n));
        below(ks * std::sqrt((double)n), 1.63, "normal KS distance");
    }
    // Neighbouring scenarios, steps and entities are uncorrelated.
    pgm_dnormal(1, 0, n, 0, 0, z.data());
    for (int which = 0; which < 3; ++which) {
        pgm_dnormal(1, which == 0, n, which == 1, which == 2, c.data());
        below(std::fabs(pgm_ddot(n, z.data(), c.data())) / n, 5 / std::sqrt((double)n), "stream correlation");
    }
}

// --- bitwise agreement --------------------------------------------------------------------

// Run every dispatched kernel on one input size and append all output bytes, including guard values
// past the end, to a log that must be identical for every instruction set.
struct Log {
    std::vector<unsigned char> bytes;
    std::vector<std::pair<size_t, std::string>> marks;
    template <class T> void add(const char *name, const std::vector<T> &v) {
        marks.push_back({bytes.size(), name});
        for (T x : v) {
            if (x != x) x = std::numeric_limits<T>::quiet_NaN();  // NaN payloads may differ
            const unsigned char *p = reinterpret_cast<const unsigned char *>(&x);
            bytes.insert(bytes.end(), p, p + sizeof(T));
        }
    }
};
static Log run_all(size_t n) {
    Log log;
    const size_t g = n + 3;  // three guard elements
    Vec x = uniform(g, 1, -5, 5), y = uniform(g, 2, 0, 3), w = uniform(g, 3);
    VecF xf(x.begin(), x.end()), yf(y.begin(), y.end());
    const double odd[] = {0, -0.0, INF, -INF, NaN, 1e-320, 1e308, -1e308, 710, -745.1, 1};
    for (size_t i = 0; i < 11 && i * 5 + 2 < n; ++i) { x[i * 5 + 2] = odd[i]; xf[i * 5 + 2] = (float)odd[i]; }
    const Vec fill(g, -7);
    const VecF fillf(g, -7);
    const pgm_table *k = pgm_kernels();
#define D1(f) { Vec o = fill; k->f(n, x.data(), o.data()); log.add(#f, o); }
#define S1(f) { VecF o = fillf; k->f(n, xf.data(), o.data()); log.add(#f, o); }
    D1(dexp) D1(dlog) D1(dexpm1) D1(dlog1p) D1(dtanh) D1(dsigmoid) D1(dsoftplus) D1(dlgamma) D1(dphi1) D1(dnorm_pdf) D1(dnorm_cdf) D1(dnorm_ppf)
    S1(sexp) S1(slog) S1(sexpm1) S1(stanh) S1(ssigmoid)
    { Vec s = fill, c = fill; k->dsincos(n, x.data(), s.data(), c.data()); log.add("dsin", s); log.add("dcos", c); }
    { VecF s = fillf, c = fillf; k->ssincos(n, xf.data(), s.data(), c.data()); log.add("ssin", s); log.add("scos", c); }
    { Vec o = fill; k->dpow(n, y.data(), x.data(), o.data()); log.add("dpow", o); }
    { Vec o = fill; k->dpow1(n, y.data(), 0.83, o.data()); log.add("dpow1", o); }
    { VecF o = fillf; k->spow1(n, yf.data(), 0.83f, o.data()); log.add("spow1", o); }
    for (double xi : {0.0, 0.1}) {
        Vec o = fill; k->dgev_ppf(n, w.data(), 1, 2, xi, o.data()); log.add("dgev_ppf", o);
        o = fill; k->dgpd_ppf(n, w.data(), 1, 2, xi, o.data()); log.add("dgpd_ppf", o);
    }
    { Vec o = fill; k->duniform(3, 5, n, 1, 2, o.data()); log.add("duniform", o); }
    { Vec o = fill; k->dnormal(3, 5, n, 1, 2, o.data()); log.add("dnormal", o); }
    { VecF o = fillf; k->suniform(3, 5, n, 1, 2, o.data()); log.add("suniform", o); }
    { VecF o = fillf; k->snormal(3, 5, n, 1, 2, o.data()); log.add("snormal", o); }
    Vec r;
    double lo, hi, s4[4];
    k->dminmax(n, x.data(), &lo, &hi);
    k->dmoment_sums(n, w.data(), 0.4, s4);
    r = {k->dsum(n, w.data()), k->ddot(n, w.data(), y.data()), k->sdot(n, yf.data(), yf.data()), lo, hi,
         k->dlogsumexp(n, y.data(), 1), k->dlogsumexp(n, y.data(), -2), s4[0], s4[1], s4[2], s4[3]};
    log.add("reductions", r);
    { Vec o = y; k->daxpy(n, 1.7, x.data(), o.data()); k->dscal(n, 0.3, o.data()); log.add("daxpy,dscal", o); }
    { VecF o = yf; k->saxpy(n, 1.7f, xf.data(), o.data()); log.add("saxpy", o); }
    { Vec o = y, l = w; k->dou_step(n, 0.9, 0.2, -1.5, x.data(), o.data(), l.data()); log.add("dou_step", o); log.add("dou_step w", l); }
    { VecF o = yf; Vec l = w; k->sou_step(n, 0.9f, 0.2f, -1.5f, xf.data(), o.data(), l.data()); log.add("sou_step", o); log.add("sou_step w", l); }
    { Vec o = y; k->drelax_step(n, 0.7, x.data(), o.data()); log.add("drelax_step", o); }
    { VecF o = yf; k->srelax_step(n, 0.7f, xf.data(), o.data()); log.add("srelax_step", o); }
    const size_t words = (n + 63) / 64;
    Bits b(words + 1, 42), bf(words + 1, 42);
    k->dlt_bits(n, x.data(), w.data(), b.data());
    k->slt_bits(n, xf.data(), yf.data(), bf.data());
    log.add("dlt_bits", b);
    log.add("slt_bits", bf);
    { Vec o = fill; const size_t c = k->dpack(n, x.data(), b.data(), o.data()); log.add("dpack n", Bits{c, k->popcount(words, b.data())});
      for (size_t i = c; i < n; ++i) o[i] = 0;  /* scratch space, may differ */ log.add("dpack", o); }
    { VecF o = fillf; const size_t c = k->spack(n, xf.data(), bf.data(), o.data()); log.add("spack n", Bits{c});
      for (size_t i = c; i < n; ++i) o[i] = 0; log.add("spack", o); }
    const Vec table = uniform(50, 8);
    const VecF tablef(table.begin(), table.end());
    { Vec o = fill; k->dlut(n, x.data(), -4, 6, 50, table.data(), o.data()); log.add("dlut", o); }
    { VecF o = fillf; k->slut(n, xf.data(), -4, 6, 50, tablef.data(), o.data()); log.add("slut", o); }
    const Vec eta = uniform(g, 9, -3, 3);
    for (int weighted = 0; weighted < 2; ++weighted) {
        const double *wp = weighted ? w.data() : nullptr;
        Vec o = fill; r = {k->dlogistic_nll(n, eta.data(), w.data(), wp, o.data())}; log.add("dlogistic", r); log.add("dlogistic grad", o);
        o = fill; r = {k->dpoisson_nll(n, eta.data(), y.data(), wp, o.data())}; log.add("dpoisson", r); log.add("dpoisson grad", o);
    }
    { Vec o = fill; r = {k->dpinball(n, 0.9, eta.data(), y.data(), o.data())}; log.add("dpinball", r); log.add("dpinball grad", o); }
    { Vec o = fill; k->dcrps_normal(n, eta.data(), y.data(), w.data(), o.data()); log.add("dcrps", o); }
    { Vec m = w, v = y, p = eta; k->dadam(n, eta.data(), m.data(), v.data(), p.data(), 1e-2, 0.9, 0.999, 1e-8, 3); log.add("dadam", p); log.add("dadam m", m); log.add("dadam v", v); }
    { VecF e(eta.begin(), eta.end()), m(w.begin(), w.end()), v = yf, p = e; k->sadam(n, e.data(), m.data(), v.data(), p.data(), 1e-2f, 0.9f, 0.999f, 1e-8f, 3); log.add("sadam", p); }
    { Vec m = eta, p = y, l = w; k->dkalman_step(n, x.data(), w.data(), y.data(), m.data(), p.data(), l.data()); log.add("dkalman m", m); log.add("dkalman p", p); log.add("dkalman l", l); }
    // Batched kernels: n lanes of 3 x 3 systems.
    if (n) {
        Vec a = uniform(9 * n, 20, -1, 1), rhs = uniform(3 * n, 21), q(n), work(3 * n);
        for (size_t l = 0; l < n; ++l) for (int i = 0; i < 3; ++i) a[(i * 3 + i) * n + l] += 4;
        Vec td = a;
        k->dlu_batch(3, n, a.data(), q.data());
        k->dlu_solve_batch(3, n, a.data(), rhs.data());
        log.add("dlu_batch", a); log.add("dlu quality", q); log.add("dlu_solve_batch", rhs);
        rhs = uniform(3 * n, 22);
        k->dtridiag_batch(3, n, td.data(), td.data() + 0 * n, td.data() + 3 * n, rhs.data(), work.data());
        log.add("dtridiag_batch", rhs);
        const Vec k1 = uniform(2 * n, 23), k2 = uniform(2 * n, 24), y0 = uniform(2 * n, 25);
        const double coef[2] = {0.3, -0.6}, *ks[2] = {k1.data(), k2.data()};
        Vec y1(2 * n), err(n);
        k->drk_combine(2, n, 2, coef, ks, w.data(), y0.data(), y1.data());
        k->drk_error(2, n, 2, coef, ks, w.data(), y0.data(), y1.data(), 1e-3, 1e-6, err.data());
        log.add("drk_combine", y1); log.add("drk_error", err);
        const int64_t ptr[] = {0, 2, 2, 5};
        const int32_t col[] = {0, 2, 0, 1, 2};
        const double val[] = {1.5, -2, 0.3, 4, 0.1};
        Vec xx = uniform(3 * n, 26), yy(3 * n, -7);
        k->dcsrmm(3, ptr, col, val, xx.data(), n, n, yy.data(), n);
        log.add("dcsrmm", yy);
        const size_t m = n % 41 + 1;
        Vec aa = uniform(m * n, 27), bb = uniform(n * m, 28), cc = uniform(m * m, 29);
        pgm_dgemm(0, 0, m, m, n, 0.7, aa.data(), n, bb.data(), m, 0.5, cc.data(), m);
        log.add("dgemm", cc);
        VecF af(aa.begin(), aa.end()), bff(bb.begin(), bb.end()), cf(m * m, 1.0f);
        pgm_sgemm(0, 0, m, m, n, 0.7f, af.data(), n, bff.data(), m, 0.5f, cf.data(), m);
        log.add("sgemm", cf);
    }
    // Random processes, with three regimes.
    { Vec s(g), o = y, h = y, e = fill;
      for (size_t i = 0; i < g; ++i) s[i] = (double)(i * 7 % 3);
      const double cum[9] = {0.6, 0.9, 1, 0.1, 0.8, 1, 0.3, 0.5, 1}, b3[3] = {0.9, 0.5, -0.1}, l3[3] = {0, 2, -5}, d3[3] = {1, 0.2, 3}, c[4] = {0.1, 0.2, 0.6, 0.3};
      k->dmilstein_step(n, 0.1, x.data(), y.data(), w.data(), eta.data(), o.data()); log.add("dmilstein_step", o);
      k->dmilstein_step(n, 0.1, eta.data(), y.data(), nullptr, w.data(), o.data()); log.add("dmilstein_step, no slope", o);
      o = y; k->djump_add(n, 0.3, -2, 0.5, w.data(), eta.data(), o.data()); log.add("djump_add", o);
      o = y; k->dswitch_step(n, 3, s.data(), b3, l3, d3, eta.data(), o.data()); log.add("dswitch_step", o);
      k->dregime_next(n, 3, cum, w.data(), s.data()); log.add("dregime_next", s);
      k->dgarch_step(n, c, eta.data(), h.data(), e.data()); log.add("dgarch_step", h); log.add("dgarch_step e", e);
      o = fill; r = {k->dnegbin_nll(n, eta.data(), y.data(), 1.7, o.data(), e.data())}; log.add("dnegbin", r); log.add("dnegbin grad", o); log.add("dnegbin kappa", e); }
    if (n) {
        const Vec series = uniform(40, 70, -2, 2), dens = uniform(12 * 3 * n, 71, -900, 0);
        Vec par(6 * n), start(3 * n, 1.0 / 3), move(9 * n), al(12 * 3 * n), ga = al, xi(9 * n), ll(n), nll(n), gr(6 * n);
        const double lo6[6] = {-0.5, 0.2, 0.05, 0.02, 0.5, 0.01};
        for (size_t l = 0; l < n; ++l) {
            for (size_t j = 0; j < 6; ++j) par[j * n + l] = lo6[j] + 0.1 * w[l];
            for (size_t j = 0; j < 9; ++j) move[j * n + l] = j % 4 ? 0.1 : 0.8;
        }
        k->dgarch_nll(40, n, series.data(), par.data(), 1.5, nll.data(), gr.data()); log.add("dgarch_nll", nll); log.add("dgarch grad", gr);
        k->dhmm_smooth(12, 3, n, start.data(), move.data(), dens.data(), al.data(), ga.data(), xi.data(), ll.data());
        log.add("dhmm alpha", al); log.add("dhmm gamma", ga); log.add("dhmm pairs", xi); log.add("dhmm loglik", ll);
    }
    // Scenario kernels. A network of 3 buses with a full matrix, so that L and U are full too.
    { Vec o = fill, m = y; k->dloading(n, 3, 0.2, x.data(), y.data(), w.data(), o.data()); log.add("dloading", o);
      k->dshare(n, w.data(), x.data(), o.data()); log.add("dshare", o);
      k->dmuladd(n, w.data(), y.data(), o.data(), m.data()); log.add("dmuladd", o); log.add("dmuladd total", m);
      k->dmuladd(n, w.data(), y.data(), nullptr, m.data()); log.add("dmuladd sum only", m);
      o = y; k->dmax_into(n, eta.data(), o.data()); log.add("dmax_into", o);
      k->dmin_into(n, w.data(), o.data()); log.add("dmin_into", o);
      for (int side = -1; side < 2; ++side) k->dhinge(n, 0.7, 0.4, side, eta.data(), o.data());
      log.add("dhinge", o); }
    { std::vector<uint8_t> out(g, 9); k->dbetween(n, x.data(), -1, 2, out.data()); log.add("dbetween", out);
      Vec fail = x, fix = fill, u = w;
      k->dmarkov_rates(n, 0.02, 1, fail.data(), fix.data()); log.add("dmarkov_rates", fail); log.add("dmarkov_rates fix", fix);
      out.assign(g, 0);
      for (size_t i = 0; i < n; i += 3) out[i] = 1;
      k->dmarkov_flip(n, u.data(), w.data(), y.data(), 0, out.data()); log.add("dmarkov_flip", out);
      const double a = 0.3, b = 0.6;
      k->dmarkov_flip(n, u.data(), &a, &b, 1, out.data()); log.add("dmarkov_flip shared", out); }
    if (n) {
        const int32_t idx[] = {2, 0, 1};
        const double val[] = {0.3, -1.1, 2.5}, yb[] = {1, -0.05, -0.9, 9.5, -1.1, 9.4, 1, -0.06};
        const Vec rows = uniform(4 * n, 30, -1, 1);
        Vec o = fill, e = fill;
        std::copy_n(y.begin(), n, o.begin());
        k->dsparse_row(n, 3, idx, val, rows.data(), n, o.data(), 0.4); log.add("dsparse_row", o);
        k->dac_loading(n, yb, rows.data(), rows.data() + n, rows.data() + 2 * n, rows.data() + 3 * n, 100, w.data(), e.data()); log.add("dac_loading", e);
        const Vec gg = uniform(9, 31), bb = uniform(9, 32, 1, 5), pw = uniform(3, 33), st = uniform(6 * n, 34, -3, 3);
        const pgm_swing m = {3, gg.data(), bb.data(), pw.data(), pw.data(), pw.data(), n % 2 ? w.data() : nullptr};
        Vec d(6 * n), work(6 * n);
        k->dswing_rate(&m, n, st.data(), d.data(), work.data()); log.add("dswing_rate", d);
        k->drk_accept(6, n, y.data(), st.data(), d.data()); log.add("drk_accept", d);
    }
    if (n < 4) {
        const int64_t ptr[] = {0, 3, 6, 9}, special[] = {-1, 0, -1};
        const int32_t col[] = {0, 1, 2, 0, 1, 2, 0, 1, 2}, order[] = {0, 1, 2, 3, 4, 5};
        int64_t lp[7] = {0}, up[7] = {0};
        std::vector<int32_t> li, ui, place;
        for (int i = 0; i < 6; ++i) {
            for (int j = i + 1; j < 6; ++j) li.push_back(64 * j);
            for (int j = 0; j < i; ++j) ui.push_back(j);
            lp[i + 1] = (int64_t)li.size();
            up[i + 1] = (int64_t)ui.size();
        }
        for (int c : col) place.push_back(2 * c), place.push_back(2 * c + 1);
        const double bv[] = {-9, 5, 4, 5, -12, 7, 4, 7, -11}, gv[] = {1, -.5, -.5, -.5, 1.2, -.7, -.5, -.7, 1.2};
        Vec gl, bl, p = uniform(24, 50, -1, 1), q = uniform(24, 51, -1, 1), vm = uniform(24, 52, 0.9, 1.1), va = uniform(24, 53, -.2, .2);
        for (int j = 3; j < 6; ++j) for (int l = 0; l < 8; ++l) gl.push_back(gv[j]), bl.push_back(bv[j] + 0.1 * l);
        std::vector<uint64_t> angle(24, ~0ull), volt(24, ~0ull);
        for (int l = 0; l < 8; ++l) angle[l] = volt[l] = 0;  // reference
        for (int l = 0; l < 4; ++l) volt[8 + l] = 0;         // voltage held in half of the lanes
        Vec am(24), vv(24), e(24), f(24), pc(24), qc(24), lx(8 * li.size()), xx(48, 0.0), wk(48), d(48, 0.0), worst(8);
        std::memcpy(am.data(), angle.data(), 192);
        std::memcpy(vv.data(), volt.data(), 192);
        const pgm_ac8 s = {3, ptr, col, gv, bv, special, gl.data(), bl.data(), order, place.data(), order, lp, up, li.data(), ui.data(), 1e-5,
                           am.data(), vv.data(), p.data(), q.data(), e.data(), f.data(), pc.data(), qc.data(), lx.data(), xx.data(), wk.data()};
        uint32_t weak = 0;
        k->dac_update8(3, d.data(), vm.data(), va.data(), e.data(), f.data(), 255);
        for (size_t i = 0; i < n + 1; ++i) {
            k->dac_mismatch8(&s, worst.data());
            log.add("dac_mismatch8", worst);
            k->dac_step8(&s, d.data(), &weak);
            log.add("dac_step8", d);
            k->dac_update8(3, d.data(), vm.data(), va.data(), e.data(), f.data(), 0xF7);
            log.add("dac_update8", vm); log.add("dac_update8 angle", va);
        }
        log.add("dac_step8 state", std::vector<uint32_t>{weak}); log.add("dac_step8 x", xx); log.add("dac_step8 pc", pc);
    }
    Bits count(3 * 5, 0), ge(5);
    for (uint32_t e = 0; e < 9; ++e) {
        Bits one(5);
        for (int i = 0; i < 5; ++i) one[i] = (uint64_t)(uniform(5, 40 + e)[i] * 1.8e19);
        count.push_back(k->bits_count_add(5, 3, count.data(), one.data()));
    }
    k->bits_count_ge(5, 3, count.data(), 4, ge.data());
    log.add("bits_count", count); log.add("bits_ge", ge);
    return log;
}
static void test_bitwise(const std::vector<Log> &want, const std::vector<size_t> &sizes) {
    for (size_t s = 0; s < sizes.size(); ++s) {
        const Log got = run_all(sizes[s]);
        check(got.bytes.size() == want[s].bytes.size(), "log size");
        std::string last;
        for (size_t i = 0; i < std::min(got.bytes.size(), want[s].bytes.size()); ++i) {
            if (got.bytes[i] == want[s].bytes[i]) continue;
            size_t m = 0;
            while (m + 1 < got.marks.size() && got.marks[m + 1].first <= i) ++m;
            if (got.marks[m].second != last) {
                last = got.marks[m].second;
                check(false, ("differs from scalar: " + last + " n=" + std::to_string(sizes[s])).c_str());
            }
        }
        ++checks;
    }
}

// --- linear algebra ---------------------------------------------------------------------------

static void test_linalg() {
    for (size_t m : {1, 5, 7, 63, 130}) for (size_t n : {1, 17, 100}) for (size_t k : {1, 6, 300}) for (int tr = 0; tr < 4; ++tr) {
        const int ta = tr & 1, tb = tr >> 1;
        const Vec a = uniform(m * k, 1, -1, 1), b = uniform(k * n, 2, -1, 1);
        Vec c = uniform(m * (n + 2), 3), want = c;
        for (size_t i = 0; i < m; ++i) for (size_t j = 0; j < n; ++j) {
            double s = 0;
            for (size_t p = 0; p < k; ++p) s += (ta ? a[p * m + i] : a[i * k + p]) * (tb ? b[j * k + p] : b[p * n + j]);
            want[i * (n + 2) + j] = 0.5 * want[i * (n + 2) + j] - 1.25 * s;
        }
        pgm_dgemm(ta, tb, m, n, k, -1.25, a.data(), ta ? m : k, b.data(), tb ? k : n, 0.5, c.data(), n + 2);
        double e = 0;
        for (size_t i = 0; i < c.size(); ++i) e = std::max(e, std::fabs(c[i] - want[i]));
        below(e, 1e-12, "dgemm against a triple loop");
    }
    const pgm_table *kt = pgm_kernels();  // assembly against the compiled tile
    for (int64_t k : {0, 1, 7, 256}) {
        const int nr = kt->dnr, ns = kt->snr;
        const Vec a = uniform(6 * k + 1, 4), b = uniform(nr * k + 1, 5);
        const VecF af(a.begin(), a.end());
        const Vec bs = uniform(ns * k + 1, 6);
        const VecF bf(bs.begin(), bs.end());
        Vec c1(6 * (nr + 3), 0.5), c2 = c1;
        VecF f1(6 * (ns + 3), 0.5f), f2 = f1;
        const double alpha = 0.37;
        const float af32 = 0.37f;
        kt->dtile(k, a.data(), b.data(), c1.data(), nr + 3, &alpha);
        kt->dtile_c(k, a.data(), b.data(), c2.data(), nr + 3, &alpha);
        kt->stile(k, af.data(), bf.data(), f1.data(), ns + 3, &af32);
        kt->stile_c(k, af.data(), bf.data(), f2.data(), ns + 3, &af32);
        check(c1 == c2 && f1 == f2, "assembly tile equals compiled tile");
        const int64_t count = k;  // the loops over lanes
        Vec m = uniform(64 * (k + 4), 60, -1, 1), v = uniform(8 * k * k + 8, 61, -1, 1);
        std::vector<int64_t> lp{0};
        std::vector<int32_t> li, at;
        for (int i = 0; i < k; ++i) {  // every column of L has a different length
            at.push_back((i * 7) % (k + 4));
            for (int j = i + 1; j < k; j += 1 + i % 3) li.push_back(64 * j);
            lp.push_back((int64_t)li.size());
        }
        const pgm_l8 l = {lp.data(), li.data(), v.data()};
        std::vector<int32_t> ui;
        for (int i = 0; i + 1 < k; i += 2) ui.push_back(i);
        Vec r1 = uniform(16, 62), r2 = r1, x1 = m, x2 = m;
        kt->lu8_eliminate(ui.data(), (int64_t)ui.size(), x1.data(), v.data(), r1.data(), &l);
        kt->lu8_eliminate_c(ui.data(), (int64_t)ui.size(), x2.data(), v.data(), r2.data(), &l);
        check(x1 == x2 && r1 == r2, "assembly elimination equals compiled");
        kt->lu8_back(count, &l, x1.data());
        kt->lu8_back_c(count, &l, x2.data());
        check(x1 == x2, "assembly back substitution equals compiled");
        Vec y1 = uniform(40, 63), y2 = y1;
        kt->sparse32(count, at.data(), v.data(), m.data(), 37, y1.data(), 0.7);
        kt->sparse32_c(count, at.data(), v.data(), m.data(), 37, y2.data(), 0.7);
        check(y1 == y2, "assembly sparse row equals compiled");
        kt->swing8(count, v.data(), v.data() + 3, m.data(), m.data() + 9, 11 * 8, y1.data());
        kt->swing8_c(count, v.data(), v.data() + 3, m.data(), m.data() + 9, 11 * 8, y2.data());
        check(y1 == y2, "assembly swing sums equal compiled");
        const double *ks[7];
        for (int j = 0; j < 7; ++j) ks[j] = m.data() + 5 * j;
        const pgm_rk8 a1 = {m.data(), m.data() + 8, y1.data()}, a2 = {m.data(), m.data() + 8, y2.data()};
        for (int64_t stages = 1; stages <= 7; ++stages) {
            kt->rk8(k ? 5 : 0, stages, b.data(), ks, 24, &a1);
            kt->rk8_c(k ? 5 : 0, stages, b.data(), ks, 24, &a2);
        }
        check(y1 == y2, "assembly Runge-Kutta stage equals compiled");
        uint64_t key[20];
        for (int j = 0; j < 20; ++j) key[j] = (uint32_t)(j * 2654435761u + (uint32_t)k);
        Bits b1(16 * (size_t)k + 1, 5), b2 = b1;
        kt->philox(count, (1ull << 35) - 12, key, b1.data(), 7, 4000000000u);
        kt->philox_c(count, (1ull << 35) - 12, key, b2.data(), 7, 4000000000u);
        check(b1 == b2, "assembly random words equal compiled");
    }
    for (size_t n : {1, 2, 10, 64, 65, 200}) {
        const Vec a = uniform(n * n, 7, -1, 1), x = uniform(n * 3, 8, -1, 1);
        Vec b(n * 3), lu = a;
        std::vector<size_t> piv(n);
        pgm_dgemm(0, 0, n, 3, n, 1, a.data(), n, x.data(), 3, 0, b.data(), 3);
        const Vec rhs = b;
        check(pgm_dgetrf(n, lu.data(), n, piv.data()) == 0, "LU succeeds");
        pgm_dgetrs(n, 3, lu.data(), n, piv.data(), b.data(), 3);
        Vec r = rhs;
        pgm_dgemm(0, 0, n, 3, n, -1, a.data(), n, b.data(), 3, 1, r.data(), 3);
        below(std::sqrt(pgm_ddot(r.size(), r.data(), r.data())), 1e-13 * n * 10, "LU residual");
        Vec spd(n * n, 0);
        pgm_dgemm(0, 1, n, n, n, 1, a.data(), n, a.data(), n, 0, spd.data(), n);
        for (size_t i = 0; i < n; ++i) spd[i * n + i] += 1;
        Vec l = spd;
        check(pgm_dpotrf(n, l.data(), n) == 0, "Cholesky succeeds");
        for (size_t i = 0; i < n; ++i) for (size_t j = i + 1; j < n; ++j) l[i * n + j] = 0;
        Vec back = spd;
        pgm_dgemm(0, 1, n, n, n, -1, l.data(), n, l.data(), n, 1, back.data(), n);
        below(std::sqrt(pgm_ddot(back.size(), back.data(), back.data())), 1e-13 * n * 10, "L L' reproduces A");
        for (size_t nrhs : {1, 3}) {
            Vec v(x.begin(), x.begin() + (long)(n * nrhs)), bb(n * nrhs);
            pgm_dgemm(0, 0, n, nrhs, n, 1, spd.data(), n, v.data(), nrhs, 0, bb.data(), nrhs);
            pgm_dpotrs(n, nrhs, l.data(), n, bb.data(), nrhs);
            double e = 0;
            for (size_t i = 0; i < v.size(); ++i) e = std::max(e, std::fabs(bb[i] - v[i]));
            below(e, 1e-10, "Cholesky solve");
        }
        if (n <= 65) {
            Vec s = spd, w(n), v(n * n);
            check(pgm_dsyev(n, s.data(), n, w.data(), v.data(), n) == 0, "eigenvalues converge");
            double e = 0;
            for (size_t i = 0; i < n; ++i) {
                Vec av(n);
                pgm_dgemv(0, n, n, 1, spd.data(), n, &v[i * n], 0, av.data());
                for (size_t j = 0; j < n; ++j) e = std::max(e, std::fabs(av[j] - w[i] * v[i * n + j]));
                if (i) check(w[i] >= w[i - 1], "eigenvalues ascend");
            }
            below(e, 1e-11, "A v = w v");
        }
    }
    const double singular[4] = {1, 2, 2, 4}, indefinite[4] = {1, 2, 2, 1};
    Vec s(singular, singular + 4), d(indefinite, indefinite + 4);
    size_t piv[2];
    check(pgm_dgetrf(2, s.data(), 2, piv) == 2, "LU reports a singular matrix");
    check(pgm_dpotrf(2, d.data(), 2) == 2, "Cholesky reports an indefinite matrix");

    // Least squares: the residual is orthogonal to the columns.
    const size_t m = 60, n = 7;
    const Vec a = uniform(m * n, 9, -1, 1), b = uniform(m, 10);
    Vec qa = a, x = b, r = b, g(n);
    check(pgm_dgels(m, n, qa.data(), n, x.data()) == 0, "least squares succeeds");
    pgm_dgemv(0, m, n, -1, a.data(), n, x.data(), 1, r.data());
    pgm_dgemv(1, m, n, 1, a.data(), n, r.data(), 0, g.data());
    below(std::sqrt(pgm_ddot(n, g.data(), g.data())), 1e-13, "least squares normal equations");
    Vec dep(6, 1.0), db(3, 1.0);
    check(pgm_dgels(3, 2, dep.data(), 2, db.data()) == 2, "least squares reports dependent columns");

    // Sparse: a 2-D grid Laplacian plus a shift, like a DC power-flow matrix.
    const int side = 20, N = side * side;
    std::vector<int64_t> ptr{0};
    std::vector<int32_t> col;
    Vec val;
    for (int i = 0; i < N; ++i) {
        for (int j : {i - side, i - 1, i, i + 1, i + side}) {
            if (j < 0 || j >= N || (j == i - 1 && i % side == 0) || (j == i + 1 && j % side == 0)) continue;
            col.push_back(j);
            val.push_back(j == i ? 4.01 : -1);
        }
        ptr.push_back((int64_t)col.size());
    }
    const Vec truth = uniform(N, 11);
    Vec sb(N), sx(N, 0), many(N * 3), ym(N * 3);
    pgm_dcsrmv(N, ptr.data(), col.data(), val.data(), truth.data(), sb.data());
    size_t it;
    check(pgm_dcg(N, ptr.data(), col.data(), val.data(), sb.data(), sx.data(), 1e-12, 500, &it) == 0, "CG converges", (double)it);
    double e = 0;
    for (int i = 0; i < N; ++i) e = std::max(e, std::fabs(sx[i] - truth[i]));
    below(e, 1e-9, "CG solution");
    for (int i = 0; i < N; ++i) for (int j = 0; j < 3; ++j) many[i * 3 + j] = truth[i] * (j + 1);
    pgm_dcsrmm(N, ptr.data(), col.data(), val.data(), many.data(), 3, 3, ym.data(), 3);
    e = 0;
    for (int i = 0; i < N; ++i) for (int j = 0; j < 3; ++j) e = std::max(e, std::fabs(ym[i * 3 + j] - (j + 1) * sb[i]));
    below(e, 1e-13, "CSR times several vectors");

    // Batched solvers.
    const size_t L = 21, B = 5;
    Vec ba = uniform(B * B * L, 12, -1, 1), bx = uniform(B * L, 13), bb(B * L, 0), q(L);
    for (size_t l = 0; l < L; ++l) {
        for (size_t i = 0; i < B; ++i) ba[(i * B + i) * L + l] += 6;
        for (size_t i = 0; i < B; ++i) for (size_t j = 0; j < B; ++j) bb[i * L + l] += ba[(i * B + j) * L + l] * bx[j * L + l];
    }
    for (size_t j = 0; j < B; ++j) for (size_t i = 0; i < B; ++i) if (i == 0) ba[(i * B + j) * L + 20] = 0;  // lane 20 singular
    pgm_dlu_batch(B, L, ba.data(), q.data());
    pgm_dlu_solve_batch(B, L, ba.data(), bb.data());
    e = 0;
    for (size_t l = 0; l < 20; ++l) { check(q[l] > 0.1, "batched LU quality", q[l]); for (size_t i = 0; i < B; ++i) e = std::max(e, std::fabs(bb[i * L + l] - bx[i * L + l])); }
    below(e, 1e-14, "batched LU solution");
    check(q[20] == 0, "batched LU flags the singular lane", q[20]);
    const size_t T = 30;
    Vec lo = uniform(T * L, 14), di = uniform(T * L, 15, 3, 4), up = uniform(T * L, 16), tx = uniform(T * L, 17), tb(T * L), work(T * L);
    for (size_t i = 0; i < T; ++i) for (size_t l = 0; l < L; ++l)
        tb[i * L + l] = di[i * L + l] * tx[i * L + l] + (i ? lo[i * L + l] * tx[(i - 1) * L + l] : 0) + (i + 1 < T ? up[i * L + l] * tx[(i + 1) * L + l] : 0);
    pgm_dtridiag_batch(T, L, lo.data(), di.data(), up.data(), tb.data(), work.data());
    e = 0;
    for (size_t i = 0; i < T * L; ++i) e = std::max(e, std::fabs(tb[i] - tx[i]));
    below(e, 1e-14, "batched tridiagonal solution");
}

// --- time stepping ---------------------------------------------------------------------------------

static int oscillator(void *ctx, size_t lanes, const double *, const double *y, double *d) {
    const double *w = (const double *)ctx;
    for (size_t l = 0; l < lanes; ++l) { d[l] = y[lanes + l]; d[lanes + l] = -w[l] * w[l] * y[l]; }
    return 0;
}
static int robertson(void *, double, const double *y, double *f) {  // index-1 DAE form
    f[0] = -0.04 * y[0] + 1e4 * y[1] * y[2];
    f[1] = 0.04 * y[0] - 1e4 * y[1] * y[2] - 3e7 * y[1] * y[1];
    f[2] = y[0] + y[1] + y[2] - 1;
    return 0;
}
static int forced(void *, double t, const double *y, double *f) { f[0] = -50 * (y[0] - std::cos(t)); return 0; }  // stiff, time dependent

static void test_steps() {
    // OU: stationary variance, and the importance weight gives back the unshifted mean.
    const size_t n = 200000;
    const double b = std::exp(-0.25), sd = std::sqrt(1 - b * b);
    Vec y(n, 0), z(n), logw(n, 0);
    for (uint32_t s = 0; s < 40; ++s) { pgm_dnormal(3, 0, n, s, 0, z.data()); pgm_dou_step(n, b, sd, 0, z.data(), y.data(), nullptr); }
    pgm_moments m;
    pgm_moments_init(&m, 0);
    pgm_moments_add(&m, n, y.data());
    below(std::fabs(pgm_moments_summary(&m).variance - 1), 5 * std::sqrt(2.0 / n), "OU stationary variance");
    std::fill(y.begin(), y.end(), 0.0);
    pgm_dnormal(3, 0, n, 0, 1, z.data());
    pgm_dou_step(n, 0, 1, -4, z.data(), y.data(), logw.data());  // P(Z < -4) with the mean moved to -4
    double p = 0;
    for (size_t i = 0; i < n; ++i) if (y[i] < -4) p += std::exp(logw[i]) / n;
    below(std::fabs(p / 3.167124183311992e-05 - 1), 0.02, "importance sampling of P(Z < -4)");
    std::fill(logw.begin(), logw.end(), 0.0);
    pgm_dou_step(n, 0, 1, -1, z.data(), y.data(), logw.data());
    below(std::fabs(pgm_ess(n, logw.data()) / n * std::exp(1.0) - 1), 0.05, "effective sample size is exp(-delta^2)");
    double th = 20, target = 80;
    for (int i = 0; i < 10; ++i) pgm_drelax_step(1, std::exp(-0.1), &target, &th);
    below(std::fabs(th - (80 - 60 * std::exp(-1.0))), 1e-12, "first-order lag is exact");

    // DOPRI5: lanes with very different stiffness, each held to its own tolerance.
    const size_t L = 13;
    Vec w(L), s(2 * L), reached(L);
    for (size_t l = 0; l < L; ++l) { w[l] = std::pow(1.6, (double)l); s[l] = 1; s[L + l] = 0; }
    check(pgm_dopri5(oscillator, w.data(), 2, L, 0, 3, 0.1, 1e-10, 1e-10, 100000, s.data(), reached.data()) == 0, "DOPRI5 finishes");
    double e = 0;
    for (size_t l = 0; l < L; ++l) { e = std::max(e, std::fabs(s[l] - std::cos(3 * w[l]))); check(reached[l] == 3, "lane reached the end"); }
    below(e, 1e-6, "DOPRI5 oscillators");
    Vec a{1, 0}, c{1, 0};  // an easy lane is not disturbed by a hard neighbour beyond its tolerance
    double we = 1, wp[2] = {1, 300};
    Vec pair{1, 1, 0, 0};
    pgm_dopri5(oscillator, &we, 2, 1, 0, 5, 0.1, 1e-9, 1e-9, 100000, a.data(), nullptr);
    pgm_dopri5(oscillator, wp, 2, 2, 0, 5, 0.1, 1e-9, 1e-9, 100000, pair.data(), nullptr);
    check(a[0] == pair[0] && a[1] == pair[2], "a lane's result does not depend on its neighbours");
    check(pgm_dopri5(oscillator, &we, 2, 1, 0, 50, 0.1, 1e-9, 1e-9, 5, c.data(), reached.data()) == PGM_ERR_STEPS && reached[0] < 50, "step limit is reported");

    // Going on from the step size that was reached costs fewer steps than starting again and is as exact.
    const double wr[2] = {1, 7};
    Vec h{0.01, 0.01}, go{1, 1, 0, 0};
    for (int i = 0; i < 10; ++i) check(pgm_dopri5_resume(oscillator, (void *)wr, 2, 2, i * 0.5, i * 0.5 + 0.5, h.data(), 1e-9, 1e-9, 100, go.data(), reached.data()) == 0, "resumed steps");
    below(std::max(std::fabs(go[0] - std::cos(5.0)), std::fabs(go[1] - std::cos(35.0))), 1e-6, "DOPRI5 in pieces");
    check(h[0] > 0.02 && h[0] / h[1] > 4 && h[0] / h[1] < 12, "step sizes follow the speed, 1 to 7", h[0] / h[1], 7);
    // Two machines against each other: kinetic plus potential energy is kept without damping and losses.
    const double g0[4] = {0}, bm[4] = {0, 2, 2, 0}, pm[2] = {0.5, -0.5}, dm[2] = {0, 0}, im[2] = {0.2, 0.4};
    const pgm_swing sw = {2, g0, bm, pm, dm, im, nullptr};
    struct Job { const pgm_swing *m; Vec work; } job{&sw, Vec(4 * L)};
    Vec ys(4 * L, 0.0), hs(L, 1e-2), e0(L);
    const auto energy = [&](size_t l) { return ys[2 * L + l] * ys[2 * L + l] / (2 * im[0]) + ys[3 * L + l] * ys[3 * L + l] / (2 * im[1])
                                             - 2 * std::cos(ys[l] - ys[L + l]) - pm[0] * ys[l] - pm[1] * ys[L + l]; };
    for (size_t l = 0; l < L; ++l) ys[l] = 0.05 * (double)l, e0[l] = energy(l);
    const auto swing = [](void *c, size_t lanes, const double *, const double *yy, double *d) { Job &j = *(Job *)c; pgm_dswing_rate(j.m, lanes, yy, d, j.work.data()); return 0; };
    check(pgm_dopri5_resume(swing, &job, 4, L, 0, 20, hs.data(), 1e-9, 1e-9, 10000, ys.data(), reached.data()) == 0, "swing finishes");
    e = 0;
    for (size_t l = 0; l < L; ++l) e = std::max(e, std::fabs(energy(l) - e0[l]));
    below(e, 1e-6, "swing keeps its energy");

    // RODAS3 on Robertson's problem as a DAE; reference values from the literature at t = 40.
    const double mass[3] = {1, 1, 0}, want[3] = {0.7158270688, 9.185534765e-6, 0.2841637457};
    Vec r{1, 0, 0};
    size_t steps;
    check(pgm_rodas3(robertson, nullptr, nullptr, 3, mass, 0, 40, 1e-4, 1e-7, 1e-11, 100000, r.data(), &steps) == 0, "RODAS3 finishes");
    for (int i = 0; i < 3; ++i) below(std::fabs(r[i] / want[i] - 1), 1e-5, "RODAS3 Robertson DAE");
    below(std::fabs(r[0] + r[1] + r[2] - 1), 1e-12, "RODAS3 keeps the algebraic constraint");
    // Observed order: the error falls in step with the cube of the step count.
    double err[2];
    size_t cnt[2];
    for (int i = 0; i < 2; ++i) {
        double v = 0;
        pgm_rodas3(forced, nullptr, nullptr, 1, nullptr, 0, 2, 1e-3, 0, i ? 1e-9 : 1e-6, 1000000, &v, &cnt[i]);
        const double exact = (2500 * std::cos(2.0) + 50 * std::sin(2.0)) / 2501 - 2500.0 / 2501 * std::exp(-100.0);
        err[i] = std::fabs(v - exact);
    }
    below(err[1], 1e-7, "RODAS3 forced stiff equation");
    check(std::log(err[0] / err[1]) / std::log((double)cnt[1] / cnt[0]) > 2, "RODAS3 order", std::log(err[0] / err[1]) / std::log((double)cnt[1] / cnt[0]), 2);
}

// --- bits, tables, losses, filters --------------------------------------------------------------------

static void test_rest() {
    const size_t n = 1000, words = 16;
    const Vec u = uniform(n, 1);
    Vec half(n, 0.3), out(n);
    Bits b(words);
    pgm_dlt_bits(n, u.data(), half.data(), b.data());
    size_t want = 0;
    Vec picked;
    for (double v : u) if (v < 0.3) { ++want; picked.push_back(v); }
    check(pgm_popcount(words, b.data()) == want, "popcount");
    check(pgm_dpack(n, u.data(), b.data(), out.data()) == want && std::equal(picked.begin(), picked.end(), out.begin()), "pack keeps order");
    std::vector<uint32_t> ix(n);
    check(pgm_bit_indices(words, b.data(), ix.data()) == want && u[ix[3]] == picked[3], "bit indices");

    Bits count(3 * words, 0), ge(words);
    std::vector<int> truth(n, 0);
    for (uint32_t c = 0; c < 7; ++c) {
        const Vec v = uniform(n, 50 + c);
        pgm_dlt_bits(n, v.data(), half.data(), b.data());
        check(pgm_bits_count_add(words, 3, count.data(), b.data()) == 0, "no counter overflow");
        for (size_t i = 0; i < n; ++i) truth[i] += v[i] < 0.3;
    }
    for (uint64_t k = 0; k <= 9; ++k) {
        pgm_bits_count_ge(words, 3, count.data(), k, ge.data());
        bool ok = true;
        for (size_t i = 0; i < n; ++i) ok &= (ge[i / 64] >> (i % 64) & 1) == (uint64_t)((uint64_t)truth[i] >= k);
        check(ok, "k-out-of-n counting", (double)k);
    }
    Vec table(2001), x = uniform(n, 2, -60, 60), y(n), exact(n);
    for (int i = 0; i <= 2000; ++i) table[i] = std::exp(-0.05 * (-50 + 0.05 * i));
    pgm_dlut(n, x.data(), -50, 20, 2001, table.data(), y.data());
    double e = 0;
    for (size_t i = 0; i < n; ++i) { const double c = std::min(50.0, std::max(-50.0, x[i])); e = std::max(e, std::fabs(y[i] / std::exp(-0.05 * c) - 1)); }
    below(e, 1e-6, "interpolated table");

    // Gradients against central differences.
    const size_t k = 9;
    Vec eta = uniform(k, 3, -2, 2), obs = uniform(k, 4), w = uniform(k, 5), g(k);
    for (int which = 0; which < 3; ++which) {
        auto f = [&](double *grad) {
            return which == 0 ? pgm_dlogistic_nll(k, eta.data(), obs.data(), w.data(), grad)
                 : which == 1 ? pgm_dpoisson_nll(k, eta.data(), obs.data(), w.data(), grad) : pgm_dpinball(k, 0.2, eta.data(), obs.data(), grad);
        };
        f(g.data());
        for (size_t i = 0; i < k; ++i) {
            const double keep = eta[i], h = 1e-6;
            eta[i] = keep + h; const double hi = f(nullptr);
            eta[i] = keep - h; const double lo = f(nullptr);
            eta[i] = keep;
            below(std::fabs((hi - lo) / (2 * h) - g[i]), 1e-8, "loss gradient");
        }
    }
    const double mu = 1, sg = 2, ob = 2.5;  // CRPS by numerical integration of (F - 1{x >= ob})^2
    double c, num = 0;
    pgm_dcrps_normal(1, &mu, &sg, &ob, &c);
    for (int i = 0; i < 400000; ++i) { const double t = -19 + 40.0 * (i + 0.5) / 400000, F = 0.5 * std::erfc(-(t - mu) / sg / std::sqrt(2.0)) - (t >= ob); num += F * F * 1e-4; }
    below(std::fabs(c - num), 1e-7, "normal CRPS");
    Vec soft(6);
    const double in[6] = {1, 2, 3, 1000, 1001, 1002};
    pgm_dsoftmax(2, 3, in, 3, soft.data(), 3);
    below(std::fabs(soft[0] + soft[1] + soft[2] - 1) + std::fabs(soft[0] - soft[3]), 1e-12, "softmax");

    // Adam finds the minimum of a quadratic; Kalman matches the closed-form posterior.
    Vec p(3, 5), m(3, 0), v(3, 0), gr(3);
    for (uint64_t t = 1; t <= 3000; ++t) { for (int i = 0; i < 3; ++i) gr[i] = 2 * (p[i] - i); pgm_dadam(3, gr.data(), m.data(), v.data(), p.data(), 0.02, 0.9, 0.999, 1e-8, t); }
    below(std::fabs(p[0]) + std::fabs(p[1] - 1) + std::fabs(p[2] - 2), 1e-3, "Adam");
    double mean = 0, var = 4, ll = 0, q = 0, r = 2, sum = 0;
    for (int i = 0; i < 10; ++i) { const double z = 1 + 0.1 * i; sum += z; pgm_dkalman_step(1, &z, &q, &r, &mean, &var, &ll); }
    pgm_dkalman_step(1, &NaN, &q, &r, &mean, &var, &ll);
    below(std::fabs(var - 1 / (1 / 4.0 + 10 / 2.0)) + std::fabs(mean - var * sum / 2), 1e-13, "Kalman posterior");

    const Vec data = uniform(5000, 6, 10, 14);
    pgm_moments all, left, right;
    pgm_moments_init(&all, 12); pgm_moments_init(&left, 12); pgm_moments_init(&right, 12);
    pgm_moments_add(&all, 5000, data.data()); pgm_moments_add(&left, 1234, data.data()); pgm_moments_add(&right, 3766, data.data() + 1234);
    check(pgm_moments_merge(&left, &right) == 0, "moments merge");
    const pgm_summary s1 = pgm_moments_summary(&all), s2 = pgm_moments_summary(&left);
    below(std::fabs(s1.mean - s2.mean) + std::fabs(s1.variance - s2.variance) + std::fabs(s1.excess_kurtosis - s2.excess_kurtosis), 1e-12, "merged moments");
    below(std::fabs(s1.excess_kurtosis + 1.2), 0.05, "uniform kurtosis");
    const double lw[3] = {-1000, -1000 + std::log(2.0), -INF};
    below(std::fabs(pgm_dlogsumexp(3, lw, 1) - (-1000 + std::log(3.0))), 1e-12, "logsumexp far from zero");
    check(pgm_dlogsumexp(0, lw, 1) == -INF && pgm_dlogsumexp(1, lw + 2, 1) == -INF, "logsumexp of nothing");
}

static void test_scenarios() {
    const size_t n = 100000;
    // A Markov chain in steady state: share of time out = failure / (failure + repair).
    std::vector<uint8_t> out(n, 0);
    Vec fail(n, std::log(0.02)), fix(n), u(n);
    pgm_dmarkov_rates(n, 0.1, 6, fail.data(), fix.data());
    below(std::fabs(fail[0] - 0.02 / 0.12 * -std::expm1(-0.72)), 1e-15, "probability of a failure within a step");
    for (uint32_t s = 0; s < 60; ++s) { pgm_duniform(5, 0, n, s, 0, u.data()); pgm_dmarkov_flip(n, u.data(), fail.data(), fix.data(), 1, out.data()); }
    double share = 0;
    for (uint8_t o : out) share += o / (double)n;
    below(std::fabs(share - 1.0 / 6), 5 * std::sqrt(5.0 / 36 / n), "steady share of time out");
    const double x[4] = {1, 2, 3, NaN};
    uint8_t yes[4];
    pgm_dbetween(4, x, 2, 3, yes);
    check(!yes[0] && yes[1] && yes[2] && !yes[3], "dbetween includes its ends and no NaN");
}

static void test_processes() {
    const size_t n = 200000;
    // dY = 0.1 Y dt + 0.4 Y dW has E Y(1) = e^0.1; Milstein's path error halves with the step, Euler's does not.
    Vec z(n), y(n), f(n), g(n), s(n, 0.4), w(n);
    double error[2];
    for (int fine = 0; fine < 2; ++fine) {
        const uint32_t steps = fine ? 64 : 32;
        std::fill(y.begin(), y.end(), 1);
        std::fill(w.begin(), w.end(), 0);
        for (uint32_t k = 0; k < steps; ++k) {
            pgm_dnormal(6, 0, n, k, (uint32_t)fine, z.data());
            for (size_t i = 0; i < n; ++i) f[i] = 0.1 * y[i], g[i] = 0.4 * y[i], w[i] += z[i] / std::sqrt(steps);
            pgm_dmilstein_step(n, 1.0 / steps, f.data(), g.data(), s.data(), z.data(), y.data());
        }
        error[fine] = 0;
        for (size_t i = 0; i < n; ++i) error[fine] += std::fabs(y[i] - std::exp(0.1 - 0.08 + 0.4 * w[i])) / n;
    }
    check(error[0] / error[1] > 1.85 && error[0] / error[1] < 2.15 && error[1] < 2e-3, "Milstein converges with order 1");

    // Regimes: long-run shares of a chain that leaves with 0.1 and 0.3, and a level for each.
    const double cum[4] = {0.9, 1, 0.3, 1}, b[2] = {0.5, 0.5}, level[2] = {0, 10}, sd[2] = {1, 1};
    Vec state(n, 0), u(n);
    std::fill(y.begin(), y.end(), 0);
    for (uint32_t k = 0; k < 60; ++k) {
        pgm_duniform(7, 0, n, k, 0, u.data());
        pgm_dnormal(7, 0, n, k, 1, z.data());
        pgm_dregime_next(n, 2, cum, u.data(), state.data());
        pgm_dswitch_step(n, 2, state.data(), b, level, sd, z.data(), y.data());
    }
    below(std::fabs(pgm_dsum(n, state.data()) / n - 0.25), 0.005, "long-run share of a regime");
    below(std::fabs(pgm_dsum(n, y.data()) / n - 2.5), 0.06, "long-run mean of a switching process");

    // GARCH: long-run variance c0 / (1 - c1 - c2 - c3 / 2).
    const double c[4] = {0.1, 0.05, 0.8, 0.1};
    Vec h(n, 1), e(n);
    for (uint32_t k = 0; k < 100; ++k) { pgm_dnormal(8, 0, n, k, 0, z.data()); pgm_dgarch_step(n, c, z.data(), h.data(), e.data()); }
    below(std::fabs(pgm_dsum(n, h.data()) / n - 1), 0.01, "long-run variance of GARCH");

    // Gradients by central differences.
    const Vec x = uniform(60, 5, -2, 2);
    Vec par(6 * 13), nll(13), grad(6 * 13), at = {0.1, 0.5, 0.2, 0.1, 0.6, 0.15};
    for (int l = 0; l < 13; ++l) for (int j = 0; j < 6; ++j) par[j * 13 + l] = at[j] + (l == 2 * j + 1 ? 1e-5 : l == 2 * j + 2 ? -1e-5 : 0);
    pgm_dgarch_nll(60, 13, x.data(), par.data(), 1.2, nll.data(), grad.data());
    for (int j = 0; j < 6; ++j) below(std::fabs((nll[2 * j + 1] - nll[2 * j + 2]) / 2e-5 - grad[j * 13]), 1e-5 * (1 + std::fabs(grad[j * 13])), "GARCH gradient");
    const Vec eta = uniform(9, 1, -2, 2);
    const double obs[9] = {0, 1, 2, 5, 0, 3, 1, 0, 9};
    Vec ge(9), gk(9);
    pgm_dnegbin_nll(9, eta.data(), obs, 1.3, ge.data(), gk.data());
    for (int j = 0; j < 9; ++j) {
        Vec up = eta, down = eta;
        up[j] += 1e-5, down[j] -= 1e-5;
        below(std::fabs((pgm_dnegbin_nll(9, up.data(), obs, 1.3, nullptr, nullptr) - pgm_dnegbin_nll(9, down.data(), obs, 1.3, nullptr, nullptr)) / 2e-5 - ge[j]), 1e-7, "count gradient");
    }
    below(std::fabs((pgm_dnegbin_nll(9, eta.data(), obs, 1.3 + 1e-5, nullptr, nullptr) - pgm_dnegbin_nll(9, eta.data(), obs, 1.3 - 1e-5, nullptr, nullptr)) / 2e-5 - pgm_dsum(9, gk.data())), 1e-6, "count gradient by kappa");

    // A hidden Markov model against the sum over all 2^10 paths.
    const size_t T = 10;
    const Vec dens = uniform(T * 2, 3, -3, 0);
    const double start[2] = {0.3, 0.7}, move[4] = {0.8, 0.2, 0.35, 0.65};
    double all = 0, late = 0, moves = 0;
    for (int path = 0; path < 1 << T; ++path) {
        double p = start[path & 1], count = 0;
        for (size_t k = 0; k < T; ++k) {
            const int now = path >> k & 1;
            p *= std::exp(dens[k * 2 + now]);
            if (k) { const int was = path >> (k - 1) & 1; p *= move[was * 2 + now]; count += !was && now; }
        }
        all += p, late += (path >> 4 & 1) * p, moves += count * p;
    }
    Vec alpha(T * 2), gamma(T * 2), pairs(4);
    double ll;
    pgm_dhmm_smooth(T, 2, 1, start, move, dens.data(), alpha.data(), gamma.data(), pairs.data(), &ll);
    below(std::fabs(ll - std::log(all)) + std::fabs(gamma[4 * 2 + 1] - late / all) + std::fabs(pairs[1] - moves / all), 1e-12, "hidden Markov model against all paths");
}

int main(int argc, char **argv) {
    report = argc > 1 && !std::strcmp(argv[1], "--report");
    std::vector<size_t> sizes;
    for (size_t n = 0; n <= 70; ++n) sizes.push_back(n);
    for (size_t n : {127, 128, 129, 200, 300, 517}) sizes.push_back(n);
    pgm_set_isa(PGM_SCALAR);
    std::vector<Log> want;
    uint64_t hash = 14695981039346656037ull;  // FNV-1a over every kernel output
    for (size_t n : sizes) {
        want.push_back(run_all(n));
        for (unsigned char b : want.back().bytes) hash = (hash ^ b) * 1099511628211ull;
    }
    std::printf("output fingerprint %016llx (the same on every compiler and system)\n", (unsigned long long)hash);
#ifdef PGM_EMULATE_AVX512
    const int top = PGM_AVX512;
    std::printf("AVX-512 source with emulated intrinsics\n");
#else
    const int top = pgm_best_isa();
#endif
    for (int isa = 0; isa <= top; ++isa) {
        if (pgm_set_isa((pgm_isa)isa)) { check(false, "select instruction set"); continue; }
        const int before = failures;
        test_functions();
        test_random();
        test_bitwise(want, sizes);
        test_linalg();
        test_steps();
        test_rest();
        test_scenarios();
        test_processes();
        std::printf("%-7s %s\n", pgm_isa_name((pgm_isa)isa), failures == before ? "ok" : "FAILED");
        report = false;  // accuracy is identical on every path
    }
    if (top < PGM_AVX512) std::printf("avx512  not run: this CPU does not support it\n");
    std::printf("%d checks, %d failures\n", checks, failures);
    return failures != 0;
}
