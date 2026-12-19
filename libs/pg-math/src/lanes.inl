// Kernels for many scenarios side by side: networks, Markov chains and rotor swings. Included by kernels.inl inside
// its namespace. Functions ending in _c have an assembly twin in lanes.inc with the same operations in the same order.

// --- sparse systems ------------------------------------------------------------------

static PGM_SYSV void sparse32_c(int64_t count, const int32_t *idx, const double *val, const double *w, int64_t stride, double *y, double scale) {
    D a = load(y), b = load(y + 8), c = load(y + 16), d = load(y + 24);
    for (int64_t q = 0; q < count; ++q) {
        const double *p = w + idx[q] * stride;
        const D v = setd(val[q]);
        a = fnma(v, load(p), a); b = fnma(v, load(p + 8), b); c = fnma(v, load(p + 16), c); d = fnma(v, load(p + 24), d);
    }
    const D s = setd(scale);
    store(y, a * s); store(y + 8, b * s); store(y + 16, c * s); store(y + 24, d * s);
}
static void dsparse_row(size_t lanes, size_t count, const int32_t *idx, const double *val, const double *w, size_t stride, double *y, double scale) {
    size_t first = 0;
    for (; first + 32 <= lanes; first += 32) PGM_LANE(sparse32)((int64_t)count, idx, val, w + first, (int64_t)stride, y + first, scale);
    w += first;
    y += first;
    loop<8>(lanes - first, BODY {
        D a = ld(y + i, t);
        for (size_t q = 0; q < count; ++q) a = fnma(setd(val[q]), ld(w + (size_t)idx[q] * stride + i, t), a);
        st(y + i, a * setd(scale), t);
    });
}
static PGM_SYSV void lu8_eliminate_c(const int32_t *ui, int64_t count, double *x, const double *w, double *rhs, const pgm_l8 *l) {
    D s = load(rhs);
    for (int64_t q = 0; q < count; ++q) {
        const size_t i = (size_t)ui[q];
        const D u = load(x + 8 * i);
        store(x + 8 * i, setd(0));
        s = fnma(u, load(w + 8 * i), s);
        for (int64_t r = l->lp[i]; r < l->lp[i + 1]; ++r) {
            double *p = x + l->li[r] / 8;
            store(p, fnma(u, load(l->lx + 8 * r), load(p)));
        }
    }
    store(rhs, s);
}
static PGM_SYSV void lu8_back_c(int64_t rows, const pgm_l8 *l, double *w) {
    for (int64_t k = rows; k-- > 0;) {
        const int64_t end = l->lp[k + 1];
        int64_t r = l->lp[k];
        if (r == end) continue;
        D a = load(w + 8 * k), b = setd(0);
        for (; r + 2 <= end; r += 2) {
            a = fnma(load(l->lx + 8 * r), load(w + l->li[r] / 8), a);
            b = fnma(load(l->lx + 8 * r + 8), load(w + l->li[r + 1] / 8), b);
        }
        if (r < end) a = fnma(load(l->lx + 8 * r), load(w + l->li[r] / 8), a);
        store(w + 8 * k, a + b);
    }
}

// --- AC power flow, eight scenarios ---------------------------------------------------

// Admittances of row i: shared by all lanes, or a block of its own when branches are open in some lane.
#define ROW_VALUES(i) const bool own = s->special[i] >= 0; \
    const double *g = own ? s->gl + 8 * s->special[i] : s->g + s->ptr[i], *b = own ? s->bl + 8 * s->special[i] : s->b + s->ptr[i]; \
    const size_t wide = own ? 8 : 1;
OP D value(const double *p, size_t wide) { return wide == 8 ? load(p) : setd(*p); }
static void dac_mismatch8(const pgm_ac8 *s, double *worst) {
    D most = setd(0);
    for (size_t i = 0; i < s->n; ++i) {
        ROW_VALUES(i)
        D re = setd(0), im = re;  // current
        for (int64_t k = s->ptr[i]; k < s->ptr[i + 1]; ++k, g += wide, b += wide) {
            const D ej = load(s->e + 8 * s->col[k]), fj = load(s->f + 8 * s->col[k]), gv = value(g, wide), bv = value(b, wide);
            re = fma(gv, ej, fnma(bv, fj, re));
            im = fma(gv, fj, fma(bv, ej, im));
        }
        const D ei = load(s->e + 8 * i), fi = load(s->f + 8 * i), pc = fma(ei, re, fi * im), qc = fma(fi, re, neg(ei * im));
        store(s->pc + 8 * i, pc);
        store(s->qc + 8 * i, qc);
        const D a = vabs(vand(load(s->p + 8 * i) - pc, load(s->angle + 8 * i))), c = vabs(vand(load(s->q + 8 * i) - qc, load(s->volt + 8 * i)));
        most = sel(isnan_(a + c), setd(INF_D), vmax(a, vmax(c, most)));
    }
    store(worst, most);
}
static void dac_step8(const pgm_ac8 *s, double *d, uint32_t *weak) {
    const pgm_l8 l = {s->lp, s->li, s->lx};
    const D one = setd(1);
    unsigned bad = 0;
    for (size_t k = 0; k < 2 * s->n; ++k) {
        const size_t i = (size_t)s->order[k] / 2;
        const bool reactive = s->order[k] & 1;
        const D ei = load(s->e + 8 * i), fi = load(s->f + 8 * i), row = load((reactive ? s->volt : s->angle) + 8 * i);
        ROW_VALUES(i)
        for (int64_t t = s->ptr[i]; t < s->ptr[i + 1]; ++t, g += wide, b += wide) {
            const size_t j = (size_t)s->col[t];
            const D gv = value(g, wide), bv = value(b, wide);
            D by_angle, by_volt;  // derivatives of this row by the angle and by the log of the voltage at bus j
            if (i == j) {
                const D v2 = fma(ei, ei, fi * fi), pc = load(s->pc + 8 * i), qc = load(s->qc + 8 * i);
                by_angle = reactive ? fnma(gv, v2, pc) : neg(fma(bv, v2, qc));
                by_volt = reactive ? fnma(bv, v2, qc) : fma(gv, v2, pc);
            } else {
                const D ej = load(s->e + 8 * j), fj = load(s->f + 8 * j);
                const D re = fnma(bv, fj, gv * ej), im = fma(bv, ej, gv * fj);
                const D with = fma(ei, re, fi * im), across = fma(fi, re, neg(ei * im));
                by_angle = reactive ? neg(with) : across;
                by_volt = reactive ? across : with;
            }
            by_angle = vand(vand(by_angle, load(s->angle + 8 * j)), row);  // quantities held fixed have no column
            by_volt = vand(vand(by_volt, load(s->volt + 8 * j)), row);
            if (i == j) {  // rows without an equation read x = 0
                const D idle = one - vand(one, row);
                if (reactive) by_volt = by_volt + idle; else by_angle = by_angle + idle;
            }
            store(s->x + 8 * s->place[2 * t], by_angle);
            store(s->x + 8 * s->place[2 * t + 1], by_volt);
        }
        double rhs[8];
        store(rhs, vand(reactive ? load(s->q + 8 * i) - load(s->qc + 8 * i) : load(s->p + 8 * i) - load(s->pc + 8 * i), row));
        PGM_LANE(lu8_eliminate)(s->ui + s->up[k], s->up[k + 1] - s->up[k], s->x, s->w, rhs, &l);
        const D pivot = load(s->x + 8 * k), inv = one / pivot, size = vabs(pivot);
        store(s->x + 8 * k, setd(0));
        D largest = size;
        for (int64_t r = s->lp[k]; r < s->lp[k + 1]; ++r) {
            double *at = s->x + s->li[r] / 8;
            const D v = load(at);
            store(at, setd(0));
            largest = vmax(vabs(v), largest);
            store(s->lx + 8 * r, v * inv);
        }
        bad |= 255u & ~(to_bits(le(setd(s->weakest) * largest, size)) & to_bits(lt(setd(0), size)) & to_bits(lt(largest, setd(INF_D))));
        store(s->w + 8 * k, load(rhs) * inv);
    }
    PGM_LANE(lu8_back)((int64_t)(2 * s->n), &l, s->w);
    for (size_t k = 0; k < 2 * s->n; ++k) store(d + 8 * s->out[k], load(s->w + 8 * k));
    *weak = bad;
}
#undef ROW_VALUES
static void dac_update8(size_t n, const double *d, double *vm, double *va, double *e, double *f, uint32_t lanes) {
    D angle = setd(1.5), volt = setd(0.4);  // keeps a wild first step from making a voltage negative
    for (size_t i = 0; i < n; ++i) angle = vmax(vabs(load(d + 16 * i)), angle), volt = vmax(vabs(load(d + 16 * i + 8)), volt);
    const D scale = sel(m8_from(lanes), vmin(setd(1.5) / angle, setd(0.4) / volt), setd(0));
    for (size_t i = 0; i < n; ++i) {
        const D m = load(vm + 8 * i), v = fma(m * scale, load(d + 16 * i + 8), m), a = fma(scale, load(d + 16 * i), load(va + 8 * i));
        D sn, cs;
        vsincos(a, sn, cs);
        store(vm + 8 * i, v);
        store(va + 8 * i, a);
        store(e + 8 * i, v * cs);
        store(f + 8 * i, v * sn);
    }
}
static void dac_loading(size_t n, const double y[8], const double *ef, const double *ff, const double *et, const double *ft, double mva, const double *limit, double *part) {
    loop<8>(n, BODY {
        const D a = ld(ef + i, t), b = ld(ff + i, t), c = ld(et + i, t), d = ld(ft + i, t), lim = ld(limit + i, t);
        const D cs = fma(a, c, b * d), sn = fma(b, c, neg(a * d)), vf = fma(a, a, b * b), vt = fma(c, c, d * d);
        const D pf = fma(vf, setd(y[0]), fma(cs, setd(y[2]), sn * setd(y[3]))), qf = fma(sn, setd(y[2]), fnma(cs, setd(y[3]), neg(vf * setd(y[1]))));
        const D pt = fma(vt, setd(y[6]), fnma(sn, setd(y[5]), cs * setd(y[4]))), qt = neg(fma(vt, setd(y[7]), fma(sn, setd(y[4]), cs * setd(y[5]))));
        const D big = vsqrt(vmax(fma(pf, pf, qf * qf), fma(pt, pt, qt * qt)));
        st(part + i, sel(lt(setd(0), lim), setd(mva) * big / lim, setd(0)), t);
    });
}

// --- dispatch, conditions and Markov chains --------------------------------------------

static void dloading(size_t n, double k, double shift, const double *from, const double *to, const double *limit, double *part) {
    loop<8>(n, BODY {
        const D lim = ld(limit + i, t);
        st(part + i, sel(lt(setd(0), lim), vabs(setd(k) * (ld(from + i, t) - ld(to + i, t) - setd(shift))) / lim, setd(0)), t);
    });
}
static void dshare(size_t n, const double *want, const double *have, double *part) {
    loop<8>(n, BODY {
        const D h = ld(have + i, t);
        st(part + i, sel(lt(setd(0), h), vmin(ld(want + i, t) / h, setd(1)), setd(0)), t);
    });
}
static void dmuladd(size_t n, const double *x, const double *y, double *product, double *total) {
    loop<8>(n, BODY {
        const D v = ld(x + i, t) * ld(y + i, t);
        if (product) st(product + i, v, t);
        st(total + i, ld(total + i, t) + v, t);
    });
}
static void dmax_into(size_t n, const double *x, double *y) { loop<8>(n, BODY { st(y + i, vmax(ld(y + i, t), ld(x + i, t)), t); }); }
static void dmin_into(size_t n, const double *x, double *y) { loop<8>(n, BODY { st(y + i, vmin(ld(y + i, t), ld(x + i, t)), t); }); }
static void dhinge(size_t n, double coefficient, double reference, int side, const double *x, double *y) {
    loop<8>(n, BODY {
        D d = ld(x + i, t) - setd(reference);
        if (side) d = vmax(setd(0), side > 0 ? d : neg(d));
        st(y + i, fma(setd(coefficient), d, ld(y + i, t)), t);
    });
}
static void dbetween(size_t n, const double *x, double lo, double hi, uint8_t *yes) {
    loop<8>(n, BODY {
        const D v = ld(x + i, t);
        const unsigned m = to_bits(le(setd(lo), v)) & to_bits(le(v, setd(hi)));
        const size_t count = n - i < 8 ? n - i : 8;
        for (size_t j = 0; j < count; ++j) yes[i + j] = (uint8_t)(m >> j & 1);
    });
}
static void dmarkov_rates(size_t n, double repair, double hours, double *fail, double *fix) {
    loop<8>(n, BODY {
        const D rate = vexp(vmin(setd(20), ld(fail + i, t))), sum = rate + setd(repair);  // the bound keeps the rate finite
        const D moved = neg(vexpm1(neg(sum * setd(hours)))) / sum;
        st(fail + i, moved * rate, t);
        st(fix + i, moved * setd(repair), t);
    });
}
static void dmarkov_flip(size_t n, const double *u, const double *fail, const double *fix, int shared, uint8_t *out) {
    loop<8>(n, BODY {
        const size_t count = n - i < 8 ? n - i : 8;
        unsigned down = 0;
        for (size_t j = 0; j < count; ++j) down |= (unsigned)(out[i + j] != 0) << j;
        const D a = shared ? setd(*fail) : ld(fail + i, t), b = shared ? setd(*fix) : ld(fix + i, t);
        const unsigned m = live_bits(to_bits(lt(ld(u + i, t), sel(m8_from(down), b, a))), t);
        if (m) for (size_t j = 0; j < count; ++j) out[i + j] ^= (uint8_t)(m >> j & 1);
    });
}

// --- rotor swings and Runge-Kutta ---------------------------------------------------------

static PGM_SYSV void swing8_c(int64_t n, const double *g, const double *b, const double *s, const double *c, int64_t stride, double *out) {
    D gc = setd(0), bs = gc, gs = gc, bc = gc;
    for (int64_t j = 0; j < n; ++j) {
        const size_t o = (size_t)(j * stride) / sizeof(double);
        const D sj = load(s + o), cj = load(c + o);
        gc = fma(setd(g[j]), cj, gc); bs = fma(setd(b[j]), sj, bs); gs = fma(setd(g[j]), sj, gs); bc = fma(setd(b[j]), cj, bc);
    }
    store(out, gc - bs);
    store(out + 8, gs + bc);
}
static void dswing_rate(const pgm_swing *m, size_t lanes, const double *y, double *dy, double *work) {
    const size_t n = m->n, whole = lanes / 8 * 8;
    double *s = work, *c = work + n * lanes;
    dsincos(n * lanes, y, s, c);
    for (size_t k = 0; k < n; ++k) {
        const double *speed = y + (n + k) * lanes, *sk = s + k * lanes, *ck = c + k * lanes;
        const auto finish = [&](size_t i, auto t, D across, D along) __attribute__((always_inline)) {
            const D time = m->scale ? ld(m->scale + i, t) : setd(1), w = ld(speed + i, t);
            const D power = fma(ld(ck + i, t), across, ld(sk + i, t) * along), a = fnma(setd(m->damping[k]), w, setd(m->power[k])) - power;
            st(dy + k * lanes + i, time * w, t);
            st(dy + (n + k) * lanes + i, a * (time * setd(m->inverse_mass[k])), t);
        };
        for (size_t i = 0; i < whole; i += 8) {
            double out[16];
            PGM_LANE(swing8)((int64_t)n, m->g + k * n, m->b + k * n, s + i, c + i, (int64_t)(lanes * sizeof(double)), out);
            finish(i, Full{}, load(out), load(out + 8));
        }
        if (whole < lanes) {
            const Part t{lanes - whole};
            D gc = setd(0), bs = gc, gs = gc, bc = gc;
            for (size_t j = 0; j < n; ++j) {
                const D gj = setd(m->g[k * n + j]), bj = setd(m->b[k * n + j]), sj = ld(s + j * lanes + whole, t), cj = ld(c + j * lanes + whole, t);
                gc = fma(gj, cj, gc); bs = fma(bj, sj, bs); gs = fma(gj, sj, gs); bc = fma(bj, cj, bc);
            }
            finish(whole, t, gc - bs, gs + bc);
        }
    }
}
static PGM_SYSV void rk8_c(int64_t blocks, int64_t m, const double *coef, const double *const *k, int64_t at, const pgm_rk8 *a) {
    const size_t o = (size_t)at / sizeof(double);
    for (size_t i = 0; i < (size_t)blocks * 8; i += 8) {
        D s = setd(coef[0]) * load(k[0] + o + i);
        for (int64_t j = 1; j < m; ++j) s = fma(setd(coef[j]), load(k[j] + o + i), s);
        store(a->y + i, fma(load(a->h + i), s, load(a->y0 + i)));
    }
}
static void drk_combine(size_t nvar, size_t lanes, size_t m, const double *coef, const double *const *k,
                        const double *h, const double *y0, double *y) {
    if (!m) { if (y != y0) memcpy(y, y0, nvar * lanes * sizeof(double)); return; }
    const size_t blocks = lanes / 8, i = blocks * 8;
    for (size_t v = 0; v < nvar; ++v) {
        const pgm_rk8 a = {h, y0 + v * lanes, y + v * lanes};
        if (blocks) PGM_LANE(rk8)((int64_t)blocks, (int64_t)m, coef, k, (int64_t)(v * lanes * sizeof(double)), &a);
        if (i < lanes) {
            const Part t{lanes - i};
            const size_t o = v * lanes + i;
            D s = setd(coef[0]) * ld(k[0] + o, t);
            for (size_t j = 1; j < m; ++j) s = fma(setd(coef[j]), ld(k[j] + o, t), s);
            st(y + o, fma(ld(h + i, t), s, ld(y0 + o, t)), t);
        }
    }
}
static void drk_accept(size_t nvar, size_t lanes, const double *err, const double *from, double *to) {
    for (size_t v = 0; v < nvar; ++v)
        loop<8>(lanes, BODY { st(to + v * lanes + i, sel(le(ld(err + i, t), setd(1)), ld(from + v * lanes + i, t), ld(to + v * lanes + i, t)), t); });
}
