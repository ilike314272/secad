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
    std::vector<uint8_t> flag(n);
    const double branch[8] = {1, -9, -1, 9, -1, 9, 1, -9};
    uint32_t step = 0;
    const double move3[9] = {0.8, 0.9, 1, 0.2, 0.9, 1, 0.3, 0.6, 1}, b3[3] = {0.5, 0.6, 0.7}, level3[3] = {-1, 0, 1}, sd3[3] = {1, 0.5, 1};
    const double garch[4] = {0.1, 0.1, 0.8, 0.05};
    std::vector<double> regime(n, 0.0), variance(n, 1.0);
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
        {"dloading", [&] { pgm_dloading(n, 2, 0.1, x.data(), y.data(), x.data(), o.data()); }},
        {"dac_loading", [&] { pgm_dac_loading(n, branch, x.data(), y.data(), y.data(), x.data(), 100, x.data(), o.data()); }},
        {"dhinge", [&] { pgm_dhinge(n, 0.1, 0.5, 1, x.data(), o.data()); }},
        {"dbetween", [&] { pgm_dbetween(n, x.data(), 0.2, 0.8, flag.data()); }},
        {"dmarkov_rates", [&] { std::copy(x.begin(), x.end(), z.begin()); pgm_dmarkov_rates(n, 0.1, 1, z.data(), o.data()); }},
        {"dmarkov_flip", [&] { pgm_dmarkov_flip(n, x.data(), y.data(), y.data(), 0, flag.data()); }},
        {"dmilstein_step", [&] { pgm_dmilstein_step(n, 1e-3, x.data(), y.data(), x.data(), y.data(), o.data()); }},
        {"djump_add", [&] { pgm_djump_add(n, 0.1, 0.1, 0.1, x.data(), y.data(), o.data()); }},
        {"dregime_next, 3 regimes", [&] { pgm_dregime_next(n, 3, move3, x.data(), regime.data()); }},
        {"dswitch_step, 3 regimes", [&] { pgm_dswitch_step(n, 3, regime.data(), b3, level3, sd3, x.data(), o.data()); }},
        {"dgarch_step", [&] { pgm_dgarch_step(n, garch, x.data(), variance.data(), o.data()); }},
        {"dnegbin_nll", [&] { sink = sink + pgm_dnegbin_nll(n, x.data(), y.data(), 2, o.data(), nullptr); }},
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

    // Inner loops over scenario lanes: the assembly against the same loop written in C++ and compiled for the same instruction set.
    constexpr int64_t rows_l = 48, machines = 10, stages = 6;
    std::vector<double> big(64 * 64), lx(8 * rows_l * rows_l), rhs(16), out8(64), ks(stages * 2 * machines * 8);
    pgm_duniform(1, 0, big.size(), 0, 5, big.data());
    for (size_t i = 0; i < lx.size(); ++i) lx[i] = 1e-3 * big[i % big.size()];
    std::vector<int64_t> lp{0};
    std::vector<int32_t> li, ui, idx;
    for (int32_t i = 0; i < rows_l; ++i) {  // three entries per column, as in power networks
        for (int32_t j = i + 1; j < rows_l && j < i + 10; j += 3) li.push_back(64 * j);
        lp.push_back((int64_t)li.size());
        if (i % 4 == 0 && i + 1 < rows_l) ui.push_back(i);
    }
    for (int32_t i = 0; i < 8; ++i) idx.push_back(i * 7 % 64);
    const pgm_l8 l = {lp.data(), li.data(), lx.data()};
    const double *stage[stages];
    for (int j = 0; j < stages; ++j) stage[j] = ks.data() + j * 2 * machines * 8;
    const pgm_rk8 rk = {big.data(), big.data() + 8, big.data() + 2048};
    std::vector<double> work(big);
    uint64_t key[20];
    for (uint64_t &k : key) k = 2654435761u * (uint64_t)(&k - key + 1) % 4294967296u;
    std::vector<uint64_t> numbers(16 * 64);
    std::printf("\nassembly against compiled, ns per call%10s%10s%8s\n", "assembly", "compiled", "gain");
    for (int i = 1; i <= top; ++i) {
        pgm_set_isa((pgm_isa)i);
        const pgm_table *k = pgm_kernels();
        const auto compare = [&](const char *name, const std::function<void()> &fast, const std::function<void()> &plain) {
            const double a = seconds(fast) * 1e9, c = seconds(plain) * 1e9;
            std::printf("%-7s%-31s%10.1f%10.1f%7.2fx\n", pgm_isa_name((pgm_isa)i), name, a, c, c / a);
        };
#define PAIR(name, kernel, ...) compare(name, [&] { k->kernel(__VA_ARGS__); }, [&] { k->kernel##_c(__VA_ARGS__); })
        PAIR("LU elimination, 12 columns", lu8_eliminate, ui.data(), (int64_t)ui.size(), work.data(), big.data(), rhs.data(), &l);
        PAIR("LU back substitution, 48 rows", lu8_back, rows_l, &l, work.data());
        PAIR("sparse row, 8 x 32 lanes", sparse32, (int64_t)idx.size(), idx.data(), big.data(), big.data(), (int64_t)40, out8.data(), 0.5);
        PAIR("swing sums, 10 machines", swing8, machines, big.data(), big.data() + 64, big.data() + 128, big.data() + 1024, (int64_t)64, out8.data());
        PAIR("Runge-Kutta stage, 160 values", rk8, (int64_t)(2 * machines), stages, big.data(), stage, (int64_t)0, &rk);
        PAIR("Philox, 64 x 8 numbers", philox, (int64_t)64, (uint64_t)0, key, numbers.data(), (uint64_t)1, (uint64_t)2);
#undef PAIR
    }

    // A whole differential equation: ten machines swinging for one second in 64 scenarios.
    constexpr size_t count = 10, lanes = 64;
    std::vector<double> g(count * count), sus(count * count), power(count), damping(count, 0.002), inverse(count), start(2 * count * lanes), state, hs(lanes), space(2 * count * lanes);
    for (size_t i = 0; i < count * count; ++i) { g[i] = i % (count + 1) ? 0.05 : 0.2; sus[i] = i % (count + 1) ? 0.8 + 0.4 * big[i] : 0; }
    for (size_t i = 0; i < count; ++i) { power[i] = 0.4 + 0.5 * big[i]; inverse[i] = 60 + 40 * big[i + 20]; }
    for (size_t i = 0; i < count * lanes; ++i) start[i] = big[i % big.size()];
    const pgm_swing swing = {count, g.data(), sus.data(), power.data(), damping.data(), inverse.data(), nullptr};
    struct Ode { const pgm_swing *m; double *work; } ode = {&swing, space.data()};
    const pgm_ode_batch rate = [](void *c, size_t w, const double *, const double *y0, double *dy) { const Ode *e = (const Ode *)c; pgm_dswing_rate(e->m, w, y0, dy, e->work); return 0; };
    std::printf("\nten machines, 1 s, 64 scenarios at 1e-6, microseconds per scenario:");
    for (int i = 0; i <= top; ++i) {
        pgm_set_isa((pgm_isa)i);
        std::printf("  %s %.1f", pgm_isa_name((pgm_isa)i), seconds([&] { state = start; std::fill(hs.begin(), hs.end(), 1e-3); pgm_dopri5_resume(rate, &ode, 2 * count, lanes, 0, 1, hs.data(), 1e-6, 1e-8, 100000, state.data(), nullptr); sink = sink + state[0]; }) / (double)lanes * 1e6);
    }
    std::printf("\n");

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
