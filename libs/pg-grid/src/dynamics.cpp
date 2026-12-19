// Rotor swings, energy function, oscillation modes and system frequency.
#include <pgmath/pgmath.h>

#include <algorithm>
#include <cmath>
#include <new>

#include "network.hpp"

using namespace pgg;

namespace {
constexpr double PI = 3.14159265358979323846;
template <class F> int guard(F f) { try { return f(); } catch (const std::bad_alloc &) { return PGG_ERR_MEMORY; } }

struct Swing {
  const pgg_machines *s;
  const double *g, *b;
  const double *scale = nullptr;  // time runs `scale` times faster per lane
  Vec pm, sn, cs;
  explicit Swing(const pgg_machines *m) : s(m), g(nullptr), b(nullptr), pm(m->n) {
    for (size_t i = 0; i < m->n; ++i) {  // mechanical power balances the state before the fault
      pm[i] = 0;
      for (size_t j = 0; j < m->n; ++j) {
        const double d = m->delta[i] - m->delta[j];
        pm[i] += m->e[i] * m->e[j] * (m->pre_g[i * m->n + j] * std::cos(d) + m->pre_b[i * m->n + j] * std::sin(d));
      }
    }
  }
  static int rate(void *ctx, size_t lanes, const double *, const double *y, double *dy) {
    Swing &w = *(Swing *)ctx;
    const pgg_machines &s = *w.s;
    const size_t n = s.n;
    w.sn.resize(n * lanes);
    w.cs.resize(n * lanes);
    pgm_dsincos(n * lanes, y, w.sn.data(), w.cs.data());
    for (size_t i = 0; i < n; ++i) {
      double *a = dy + (n + i) * lanes;
      const double *speed = y + (n + i) * lanes, *si = &w.sn[i * lanes], *ci = &w.cs[i * lanes];
      for (size_t l = 0; l < lanes; ++l) a[l] = w.pm[i] - s.d[i] * speed[l];
      for (size_t j = 0; j < n; ++j) {
        const double eg = s.e[i] * s.e[j] * w.g[i * n + j], eb = s.e[i] * s.e[j] * w.b[i * n + j];
        const double *sj = &w.sn[j * lanes], *cj = &w.cs[j * lanes];
        for (size_t l = 0; l < lanes; ++l) a[l] -= eg * (ci[l] * cj[l] + si[l] * sj[l]) + eb * (si[l] * cj[l] - ci[l] * sj[l]);
      }
      for (size_t l = 0; l < lanes; ++l) {
        const double k = w.scale ? w.scale[l] : 1;
        dy[i * lanes + l] = k * speed[l];
        a[l] *= k / s.m[i];
      }
    }
    return 0;
  }
  int advance(size_t lanes, double time, Vec &y) {
    return pgm_dopri5(rate, this, 2 * s->n, lanes, 0, time, std::min(time, 1e-3), 1e-8, 1e-8, 200000, y.data(), nullptr);
  }
  Vec start(size_t lanes) const {
    Vec y(2 * s->n * lanes, 0);
    for (size_t i = 0; i < s->n; ++i) std::fill_n(&y[i * lanes], lanes, s->delta[i]);
    return y;
  }
  // Widen spread[l] to the largest angle from the centre of inertia.
  void measure(size_t lanes, const Vec &y, double *spread) const {
    double total = 0;
    for (size_t i = 0; i < s->n; ++i) total += s->m[i];
    for (size_t l = 0; l < lanes; ++l) {
      double centre = 0;
      for (size_t i = 0; i < s->n; ++i) centre += s->m[i] * y[i * lanes + l] / total;
      for (size_t i = 0; i < s->n; ++i) {
        const double a = std::fabs(y[i * lanes + l] - centre);
        spread[l] = std::max(spread[l], a < PI ? a : PI);
      }
    }
  }
};

int invalid(const pgg_machines *s) {
  if (!s || s->n < 2) return 1;
  for (size_t i = 0; i < s->n; ++i) if (!(s->m[i] > 0) || !(s->d[i] >= 0)) return 1;
  return 0;
}

double potential(const Swing &w, const double *delta, size_t stride) {
  const pgg_machines &s = *w.s;
  const size_t n = s.n;
  double total = 0, centre = 0, excess = 0, energy = 0;
  for (size_t i = 0; i < n; ++i) total += s.m[i], centre += s.m[i] * delta[i * stride], excess += w.pm[i] - s.e[i] * s.e[i] * s.post_g[i * n + i];
  centre /= total;
  for (size_t i = 0; i < n; ++i) {
    const double p = w.pm[i] - s.e[i] * s.e[i] * s.post_g[i * n + i] - s.m[i] / total * excess;
    energy -= p * (delta[i * stride] - centre);
    for (size_t j = 0; j < i; ++j) energy -= s.e[i] * s.e[j] * s.post_b[i * n + j] * std::cos(delta[i * stride] - delta[j * stride]);
  }
  return energy;
}
double kinetic(const Swing &w, const double *omega, size_t stride) {
  const pgg_machines &s = *w.s;
  double total = 0, centre = 0, energy = 0;
  for (size_t i = 0; i < s.n; ++i) total += s.m[i], centre += s.m[i] * omega[i * stride];
  centre /= total;
  for (size_t i = 0; i < s.n; ++i) energy += s.m[i] * (omega[i * stride] - centre) * (omega[i * stride] - centre) / 2;
  return energy;
}
}  // namespace

extern "C" {

int pgg_reduce(const pgg_case *c, const double *vm, const double *va, const double *gen_p, const double *gen_q, const double *xd,
               int32_t fault_bus, int32_t open_branch, double *g, double *b, double *e, double *delta) {
  return guard([&]() -> int {
    const size_t n = c->buses;
    std::vector<size_t> machine;
    for (size_t i = 0; i < c->gens; ++i) if (c->gen_on[i]) { if (!(xd[i] > 0)) return PGG_ERR_ARG; machine.push_back(i); }
    const size_t k = machine.size();
    if (!k || fault_bus >= (int32_t)n || open_branch >= (int32_t)c->branches) return PGG_ERR_ARG;
    // Admittances of the network, loads, shunts, machines and the fault, as real 2 x 2 blocks [G -B; B G].
    std::vector<std::vector<std::pair<int32_t, std::pair<double, double>>>> rows(n);
    const auto add = [&](size_t i, size_t j, double re, double im) {
      for (auto &x : rows[i]) if ((size_t)x.first == j) { x.second.first += re; x.second.second += im; return; }
      rows[i].push_back({(int32_t)j, {re, im}});
    };
    for (size_t i = 0; i < n; ++i) {
      const double v2 = vm[i] * vm[i];
      add(i, i, (v2 > 0 ? c->pd[i] / v2 : 0) / c->base_mva + c->gs[i] / c->base_mva, (v2 > 0 ? -c->qd[i] / v2 : 1) / c->base_mva + c->bs[i] / c->base_mva);
    }
    for (size_t j = 0; j < c->branches; ++j) {
      if (!c->branch_on[j] || (int32_t)j == open_branch) continue;
      const BranchY y = two_port(c->r[j], c->x[j], c->b[j], c->ratio[j], c->shift[j]);
      const size_t f = (size_t)c->from[j], t = (size_t)c->to[j];
      add(f, f, y.ffg, y.ffb); add(f, t, y.ftg, y.ftb); add(t, f, y.tfg, y.tfb); add(t, t, y.ttg, y.ttb);
    }
    for (size_t i : machine) add((size_t)c->gen_bus[i], (size_t)c->gen_bus[i], 0, -1 / xd[i]);
    if (fault_bus >= 0) add((size_t)fault_bus, (size_t)fault_bus, 1e7, 0);
    Csr a;
    a.rows = 2 * n;
    a.ptr.assign(1, 0);
    for (size_t i = 0; i < n; ++i)
      for (int half = 0; half < 2; ++half) {
        for (const auto &[j, y] : rows[i]) {
          a.col.push_back(2 * j); a.val.push_back(half ? y.second : y.first);
          a.col.push_back(2 * j + 1); a.val.push_back(half ? y.first : -y.second);
        }
        a.ptr.push_back((int64_t)a.col.size());
      }
    SparseLU lu;
    if (!lu.factor(a)) return PGG_ERR_SINGULAR;
    // Current into the bus from machine j at unit internal voltage is -j/xd; V = Y^-1 I; current back through each xd.
    Vec z(2 * n * k, 0), work;
    for (size_t j = 0; j < k; ++j) z[(2 * (size_t)c->gen_bus[machine[j]] + 1) * k + j] = -1 / xd[machine[j]];
    lu.solve(z.data(), k, k, work);
    for (size_t i = 0; i < k; ++i)
      for (size_t j = 0; j < k; ++j) {
        const size_t bus = (size_t)c->gen_bus[machine[i]];
        const double re = (i == j) - z[2 * bus * k + j], im = -z[(2 * bus + 1) * k + j], y = -1 / xd[machine[i]];  // (E - V) (j y)
        g[i * k + j] = -im * y;
        b[i * k + j] = re * y;
      }
    for (size_t i = 0; i < k; ++i) {
      const size_t m = machine[i], bus = (size_t)c->gen_bus[m];
      const double p = gen_p[m] / c->base_mva, q = gen_q[m] / c->base_mva, re = vm[bus] + q * xd[m] / vm[bus], im = p * xd[m] / vm[bus];
      if (e) e[i] = std::hypot(re, im);
      if (delta) delta[i] = va[bus] + std::atan2(im, re);
    }
    return (int)k;
  });
}

int pgg_swing(const pgg_machines *s, size_t lanes, const double *clearing, double horizon, uint8_t *stable, double *spread) {
  return guard([&]() -> int {
    if (invalid(s) || !(horizon > 0)) return PGG_ERR_ARG;
    for (size_t l = 0; l < lanes; ++l) if (!(clearing[l] >= 0)) return PGG_ERR_ARG;
    Swing w(s);
    Vec y = w.start(lanes);
    std::fill_n(spread, lanes, 0.0);
    w.g = s->fault_g; w.b = s->fault_b; w.scale = clearing;
    if (int e = w.advance(lanes, 1, y)) return e < 0 ? PGG_ERR_CONVERGENCE : e;
    w.measure(lanes, y, spread);
    w.g = s->post_g; w.b = s->post_b; w.scale = nullptr;
    for (double t = 0; t < horizon; t += 0.05) {
      if (std::all_of(spread, spread + lanes, [](double v) { return v >= PI; })) break;
      if (w.advance(lanes, std::min(0.05, horizon - t), y)) return PGG_ERR_CONVERGENCE;
      w.measure(lanes, y, spread);
    }
    for (size_t l = 0; l < lanes; ++l) stable[l] = spread[l] < PI;
    return 0;
  });
}

int pgg_critical_clearing(const pgg_machines *s, double t_max, double horizon, double accuracy, double *seconds) {
  constexpr size_t LANES = 16;
  double low = 0, high = t_max, time[LANES], spread[LANES];
  uint8_t stable[LANES];
  if (!(t_max > 0) || !(accuracy > 0)) return PGG_ERR_ARG;
  *seconds = 0;
  for (bool first = true; first || high - low > accuracy; first = false) {
    for (size_t l = 0; l < LANES; ++l) time[l] = low + (high - low) * (double)(l + !first) / (double)(LANES - first + !first);
    const int e = pgg_swing(s, LANES, time, horizon, stable, spread);
    if (e < 0) return e;
    size_t good = 0;
    while (good < LANES && stable[good]) ++good;  // the first instability counts, even if later times recover
    if (good == LANES && first) { *seconds = t_max; return 0; }
    if (!good && first) return 0;                  // unstable without any fault
    const double from = good ? time[good - 1] : low, to = good < LANES ? time[good] : high;
    low = from; high = to;
  }
  *seconds = low;
  return 0;
}

int pgg_energy_clearing(const pgg_machines *s, double t_max, double *seconds, double *critical_energy) {
  return guard([&]() -> int {
    if (invalid(s) || !(t_max > 0)) return PGG_ERR_ARG;
    Swing w(s);
    w.g = s->fault_g; w.b = s->fault_b;
    Vec y = w.start(1);
    const double dt = 0.002;
    const double begin = potential(w, y.data(), 1);
    Vec h(1, begin);
    double peak = begin, before = begin;
    bool found = false;
    for (double t = 0; t < 10 * t_max && !found; t += dt) {
      if (w.advance(1, dt, y)) return PGG_ERR_CONVERGENCE;
      const double v = potential(w, y.data(), 1);
      h.push_back(v + kinetic(w, &y[s->n], 1));
      peak = std::max(peak, v);
      found = v < before && before == peak && before > begin;
      before = v;
    }
    *critical_energy = peak - begin;
    *seconds = t_max;
    if (found)
      for (size_t i = 1; i < h.size(); ++i)
        if (h[i] >= peak) { *seconds = std::min(t_max, dt * ((double)i - (h[i] - peak) / std::max(1e-300, h[i] - h[i - 1]))); break; }
    return 0;
  });
}

void pgg_energy(const pgg_machines *s, size_t lanes, const double *delta, const double *omega, double *h) {
  const Swing w(s);
  for (size_t l = 0; l < lanes; ++l) h[l] = potential(w, delta + l, lanes) + kinetic(w, omega + l, lanes);
}

int pgg_modes(const pgg_machines *s, double *hz) {
  return guard([&]() -> int {
    if (invalid(s)) return PGG_ERR_ARG;
    const size_t n = s->n;
    Vec a(n * n, 0), w(n), v(n * n);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < i; ++j) {
        const double k = s->e[i] * s->e[j] * (s->post_b[i * n + j] + s->post_b[j * n + i]) / 2 * std::cos(s->delta[i] - s->delta[j]);
        a[i * n + j] = a[j * n + i] = -k / std::sqrt(s->m[i] * s->m[j]);
        a[i * n + i] += k / s->m[i];
        a[j * n + j] += k / s->m[j];
      }
    if (pgm_dsyev(n, a.data(), n, w.data(), v.data(), n)) return PGG_ERR_CONVERGENCE;
    for (size_t i = 1; i < n; ++i) hz[i - 1] = w[i] > 0 ? std::sqrt(w[i]) / (2 * PI) : 0;  // the first is the common motion
    return 0;
  });
}

int pgg_frequency(size_t lanes, const double *loss, const double *h, const double *reserve, double d, double r, double tg,
                  size_t stages, const double *trip, const double *shed, double horizon, double *nadir, double *cut) {
  if (!(r > 0) || !(tg > 0) || !(d >= 0) || !(horizon > 0)) return PGG_ERR_ARG;
  constexpr double DT = 0.01;
  for (size_t l = 0; l < lanes; ++l) {
    if (!(h[l] > 0)) return PGG_ERR_ARG;
    double f = 0, gov = 0, gone = 0;
    size_t stage = 0;
    nadir[l] = 0;
    const auto df = [&](double x, double y) { return (y + gone - loss[l] - d * x) / (2 * h[l]); };
    const auto dg = [&](double x, double y) { return (std::min(reserve[l], std::max(0.0, -x / r)) - y) / tg; };
    for (double t = 0; t < horizon; t += DT) {  // midpoint rule
      const double fm = f + DT / 2 * df(f, gov), gm = gov + DT / 2 * dg(f, gov);
      f += DT * df(fm, gm);
      gov += DT * dg(fm, gm);
      nadir[l] = std::min(nadir[l], f);
      while (stage < stages && f <= trip[stage]) gone += shed[stage++];
    }
    cut[l] = gone;
  }
  return 0;
}
}
