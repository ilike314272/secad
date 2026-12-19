// Kernels for random processes and for learning their parameters. Included by kernels.inl inside its namespace.

// --- stochastic differential equations, one step for n scenarios ------------------------------------------

static void dmilstein_step(size_t n, double dt, const double *drift, const double *diffusion, const double *slope, const double *z, double *y) {
    const double root = __builtin_sqrt(dt);
    loop<8>(n, BODY {
        const D g = ld(diffusion + i, t), v = ld(z + i, t);
        D next = fma(ld(drift + i, t), setd(dt), fma(g * setd(root), v, ld(y + i, t)));
        if (slope) next = fma(g * ld(slope + i, t) * setd(0.5 * dt), fma(v, v, setd(-1)), next);
        st(y + i, next, t);
    });
}
static void djump_add(size_t n, double chance, double mean, double sd, const double *u, const double *z, double *y) {
    loop<8>(n, BODY {
        const D size = fma(setd(sd), ld(z + i, t), setd(mean));
        st(y + i, ld(y + i, t) + sel(lt(ld(u + i, t), setd(chance)), size, setd(0)), t);
    });
}
OP I row_of(D state, size_t k) { return kbits(vmin(vmax(state, setd(0)), setd((double)(k - 1)))) & set_I(0xffffffffu); }
static void dregime_next(size_t n, size_t k, const double *cumulative, const double *u, double *state) {
    loop<8>(n, BODY {
        const I at = kbits(vmin(vmax(ld(state + i, t), setd(0)), setd((double)(k - 1))) * setd((double)k)) & set_I(0xffffffffu);
        const D v = ld(u + i, t);
        D next = setd(0);
        for (size_t j = 0; j + 1 < k; ++j) next = next + sel(le(gather(cumulative + j, at), v), setd(1), setd(0));
        st(state + i, next, t);
    });
}
static void dswitch_step(size_t n, size_t k, const double *state, const double *b, const double *level, const double *sd, const double *z, double *y) {
    loop<8>(n, BODY {
        const I at = row_of(ld(state + i, t), k);
        const D m = gather(level, at);
        st(y + i, fma(gather(b, at), ld(y + i, t) - m, fma(gather(sd, at), ld(z + i, t), m)), t);
    });
}

// --- GARCH ----------------------------------------------------------------------------------------------

static void dgarch_step(size_t n, const double c[4], const double *z, double *h, double *e) {
    loop<8>(n, BODY {
        const D v = ld(z + i, t), was = ld(h + i, t), shock = vsqrt(was) * v;
        const D k = setd(c[1]) + sel(lt(v, setd(0)), setd(c[3]), setd(0));
        st(e + i, shock, t);
        st(h + i, fma(k, shock * shock, fma(setd(c[2]), was, setd(c[0]))), t);
    });
}
static void dgarch_nll(size_t steps, size_t lanes, const double *x, const double *par, double h0, double *nll, double *grad) {
    loop<8>(lanes, BODY {
        D p[6], d[6], g[6];  // c, phi, omega, alpha, beta, gamma; dh/dp; gradient
        for (size_t j = 0; j < 6; ++j) p[j] = ld(par + j * lanes + i, t), d[j] = g[j] = setd(0);
        D h = setd(h0), sum = setd(0);
        for (size_t s = 1; s < steps; ++s) {
            const D before = setd(x[s - 1]), e = fnma(p[1], before, setd(x[s]) - p[0]), w = setd(1) / h, r = e * w, e2 = e * e;
            sum = sum + fma(e, r, vlog(h));
            const M8 fell = lt(e, setd(0));
            const D k = p[3] + sel(fell, p[5], setd(0));
            if (grad) {
                const D q = setd(0.5) * fnma(r, r, w), ke = setd(-2) * k * e;  // d nll / d h
                for (size_t j = 0; j < 6; ++j) g[j] = fma(q, d[j], g[j]);
                g[0] = g[0] - r;
                g[1] = fnma(r, before, g[1]);
                d[0] = fma(p[4], d[0], ke);
                d[1] = fma(p[4], d[1], ke * before);
                d[2] = fma(p[4], d[2], setd(1));
                d[3] = fma(p[4], d[3], e2);
                d[4] = fma(p[4], d[4], h);
                d[5] = fma(p[4], d[5], sel(fell, e2, setd(0)));
            }
            h = fma(k, e2, fma(p[4], h, p[2]));
        }
        st(nll + i, setd(0.5) * sum, t);
        if (grad) for (size_t j = 0; j < 6; ++j) st(grad + j * lanes + i, g[j], t);
    });
}

// --- hidden Markov models: every lane is its own model or series ------------------------------------------

static void dhmm_smooth(size_t steps, size_t k, size_t lanes, const double *start, const double *move, const double *logdens, double *alpha, double *gamma,
                        double *pairs, double *loglik) {
    loop<8>(lanes, BODY {
        D m[64], a[8], b[8], xi[64], total = setd(0);
        for (size_t j = 0; j < k * k; ++j) m[j] = ld(move + j * lanes + i, t), xi[j] = setd(0);
        const auto density = [&](size_t s, D *d) __attribute__((always_inline)) {  // scaled so that the largest is 1
            const double *l = logdens + s * k * lanes + i;
            D top = ld(l, t);
            for (size_t j = 1; j < k; ++j) top = vmax(top, ld(l + j * lanes, t));
            for (size_t j = 0; j < k; ++j) d[j] = vexp(ld(l + j * lanes, t) - top);
            return top;
        };
        for (size_t s = 0; s < steps; ++s) {
            D d[8], next[8], sum = setd(0);
            const D top = density(s, d);
            for (size_t j = 0; j < k; ++j) {
                D v = setd(0);
                if (s) for (size_t r = 0; r < k; ++r) v = fma(a[r], m[r * k + j], v);
                else v = ld(start + j * lanes + i, t);
                next[j] = v * d[j];
                sum = sum + next[j];
            }
            total = total + top + vlog(sum);
            const D w = setd(1) / sum;
            for (size_t j = 0; j < k; ++j) { a[j] = next[j] * w; st(alpha + (s * k + j) * lanes + i, a[j], t); }
        }
        st(loglik + i, total, t);
        if (!gamma) return;
        for (size_t j = 0; j < k; ++j) b[j] = setd(1);
        for (size_t s = steps; s--;) {
            D sum = setd(0), g[8];
            for (size_t j = 0; j < k; ++j) { g[j] = ld(alpha + (s * k + j) * lanes + i, t) * b[j]; sum = sum + g[j]; }
            for (size_t j = 0; j < k; ++j) st(gamma + (s * k + j) * lanes + i, g[j] / sum, t);
            if (!s) break;
            D d[8], weight[64], back[8], all = setd(0);
            density(s, d);
            for (size_t j = 0; j < k; ++j) d[j] = d[j] * b[j];
            for (size_t r = 0; r < k; ++r) {
                const D from = ld(alpha + ((s - 1) * k + r) * lanes + i, t);
                back[r] = setd(0);
                for (size_t j = 0; j < k; ++j) {
                    const D v = m[r * k + j] * d[j];
                    back[r] = back[r] + v;
                    weight[r * k + j] = from * v;
                    all = all + weight[r * k + j];
                }
            }
            const D w = setd(1) / all;
            D most = back[0];
            for (size_t j = 1; j < k; ++j) most = vmax(most, back[j]);
            for (size_t j = 0; j < k * k; ++j) xi[j] = fma(weight[j], w, xi[j]);
            for (size_t j = 0; j < k; ++j) b[j] = back[j] / most;
        }
        for (size_t j = 0; j < k * k; ++j) st(pairs + j * lanes + i, xi[j], t);
    });
}

// --- counts that vary more than independent events -----------------------------------------------------------

static double dnegbin_nll(size_t n, const double *eta, const double *y, double kappa, double *grad, double *by_kappa) {
    const D k = setd(kappa);
    return reduce(n, ADD {
        const D e = ld(eta + i, t), v = ld(y + i, t), mean = vexp(e), all = mean + k, w = setd(1) / all, part = (v + k) * w, l = vlog(all);
        if (grad) st(grad + i, k * (mean - v) * w, t);
        if (by_kappa) st(by_kappa + i, l + part, t);
        return a + live(fnma(v, e, (v + k) * l), t);
    });
}
