// Single-thread timings for each instruction set. Run on an otherwise idle machine.
#include "kernels.h"
#include "pgmath/pgmath.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <vector>

// Best of several runs of at least 20 ms: the least disturbed one.
static double seconds(const std::function<void()> &f) {
    using clock = std::chrono::steady_clock;
    size_t reps = 1;
    double best = 1e30;
    for (int good = 0; good < 5;) {
        const auto t0 = clock::now();
        for (size_t i = 0; i < reps; ++i) f();
        const double s = std::chrono::duration<double>(clock::now() - t0).count();
        if (s < 0.02) { reps *= 2; continue; }
        best = std::min(best, s / (double)reps);
        ++good;
    }
    return best;
}

int main() {
    const size_t n = 1024;  // one block of scenarios, inside L1
    std::vector<double> x(n), y(n), z(n), w(n, 0.0), o(n);
    std::vector<float> xf(n), yf(n), zf(n), of(n);
    pgm_duniform(1, 0, n, 0, 0, x.data());
    pgm_duniform(1, 0, n, 0, 1, y.data());
    for (size_t i = 0; i < n; ++i) { xf[i] = (float)x[i]; yf[i] = (float)y[i]; }
    std::vector<uint64_t> bits(n / 64);
    std::vector<double> table(2001, 1.0);
    uint32_t step = 0;
    volatile double sink = 0;

    struct Row { const char *name; std::function<void()> f; };
    const std::vector<Row> rows = {
        {"dexp", [&] { pgm_dexp(n, x.data(), o.data()); }},
        {"dlog", [&] { pgm_dlog(n, x.data(), o.data()); }},
        {"dsincos", [&] { pgm_dsincos(n, x.data(), o.data(), z.data()); }},
        {"dpow1", [&] { pgm_dpow1(n, x.data(), 0.8, o.data()); }},
        {"dnorm_cdf", [&] { pgm_dnorm_cdf(n, x.data(), o.data()); }},
        {"dnorm_ppf", [&] { pgm_dnorm_ppf(n, x.data(), o.data()); }},
        {"sexp", [&] { pgm_sexp(n, xf.data(), of.data()); }},
        {"duniform", [&] { pgm_duniform(1, 0, n, ++step, 2, o.data()); }},
        {"dnormal", [&] { pgm_dnormal(1, 0, n, ++step, 2, o.data()); }},
        {"snormal", [&] { pgm_snormal(1, 0, n, ++step, 2, of.data()); }},
        {"ddot", [&] { sink = sink + pgm_ddot(n, x.data(), y.data()); }},
        {"dou_step with weight", [&] { pgm_dou_step(n, 0.9, 0.1, -1, x.data(), o.data(), w.data()); }},
        {"OU step incl. normals", [&] { pgm_dnormal(1, 0, n, ++step, 3, z.data()); pgm_dou_step(n, 0.9, 0.1, -1, z.data(), o.data(), w.data()); }},
        {"float OU incl. normals", [&] { pgm_snormal(1, 0, n, ++step, 3, zf.data()); pgm_sou_step(n, 0.9f, 0.1f, -1, zf.data(), of.data(), w.data()); }},
        {"dlt_bits", [&] { pgm_dlt_bits(n, x.data(), y.data(), bits.data()); }},
        {"dpack", [&] { sink = sink + (double)pgm_dpack(n, x.data(), bits.data(), o.data()); }},
        {"dlut", [&] { pgm_dlut(n, x.data(), 0, 2000, 2001, table.data(), o.data()); }},
        {"dpoisson_nll", [&] { sink = sink + pgm_dpoisson_nll(n, x.data(), y.data(), nullptr, o.data()); }},
    };
    const int top = pgm_best_isa();
    std::printf("ns per element, one thread, n = %zu\n%-24s", n, "kernel");
    for (int i = 0; i <= top; ++i) std::printf("%10s", pgm_isa_name((pgm_isa)i));
    std::printf("\n");
    for (const Row &r : rows) {
        std::printf("%-24s", r.name);
        for (int i = 0; i <= top; ++i) { pgm_set_isa((pgm_isa)i); std::printf("%10.3f", seconds(r.f) / (double)n * 1e9); }
        std::printf("\n");
    }
    std::vector<double> lib(n);
    std::printf("standard library, same machine: exp %.3f, cos %.3f\n",
                seconds([&] { for (size_t i = 0; i < n; ++i) lib[i] = std::exp(x[i]); sink = sink + lib[7]; }) / (double)n * 1e9,
                seconds([&] { for (size_t i = 0; i < n; ++i) lib[i] = std::cos(x[i]); sink = sink + lib[7]; }) / (double)n * 1e9);

    const size_t m = 768;
    std::vector<double> a(m * m, 0.5), b(m * m, 0.25), c(m * m);
    std::vector<float> af(m * m, 0.5f), bf(m * m, 0.25f), cf(m * m);
    const double flops = 2.0 * (double)m * (double)m * (double)m * 1e-9;
    std::printf("\nmatrix multiply %zu x %zu, GFLOP/s%9s%10s\n", m, m, "double", "float");
    for (int i = 1; i <= top; ++i) {
        pgm_set_isa((pgm_isa)i);
        std::printf("%-30s%10.1f%10.1f\n", pgm_isa_name((pgm_isa)i),
                    flops / seconds([&] { pgm_dgemm(0, 0, m, m, m, 1, a.data(), m, b.data(), m, 0, c.data(), m); }),
                    flops / seconds([&] { pgm_sgemm(0, 0, m, m, m, 1, af.data(), m, bf.data(), m, 0, cf.data(), m); }));
        const pgm_table *k = pgm_kernels();
        const double one = 1, tile = 2.0 * 6 * k->dnr * 256 * 1e-9;
        std::printf("  inner tile only: assembly %.1f, compiled %.1f (double)\n",
                    tile / seconds([&] { k->dtile(256, a.data(), b.data(), c.data(), k->dnr, &one); }),
                    tile / seconds([&] { k->dtile_c(256, a.data(), b.data(), c.data(), k->dnr, &one); }));
    }
    return 0;
}
