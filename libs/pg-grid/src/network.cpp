#include "network.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <numeric>

namespace pgg {

int islands(size_t n, size_t m, const int32_t *from, const int32_t *to, const uint8_t *on, std::vector<int> &of) {
  std::vector<int32_t> root(n);
  std::iota(root.begin(), root.end(), 0);
  const auto find = [&](int32_t i) { while (root[(size_t)i] != i) i = root[(size_t)i] = root[(size_t)root[(size_t)i]]; return i; };
  for (size_t k = 0; k < m; ++k)
    if (!on || on[k]) { const int32_t a = find(from[k]), b = find(to[k]); root[(size_t)std::max(a, b)] = std::min(a, b); }
  of.resize(n);
  int count = 0;
  for (size_t i = 0; i < n; ++i) { const size_t r = (size_t)find((int32_t)i); of[i] = r == i ? count++ : of[r]; }
  return count;
}

namespace {
// The pattern of a symmetric matrix with a full diagonal and one entry pair per branch; parallel branches share.
Csr pattern(size_t n, size_t m, const int32_t *from, const int32_t *to, std::vector<int64_t> &diagonal, std::vector<int64_t> &place) {
  std::vector<std::vector<int32_t>> rows(n);
  for (size_t i = 0; i < n; ++i) rows[i].push_back((int32_t)i);
  for (size_t k = 0; k < m; ++k) rows[(size_t)from[k]].push_back(to[k]), rows[(size_t)to[k]].push_back(from[k]);
  Csr a;
  a.rows = n;
  a.ptr.assign(1, 0);
  for (size_t i = 0; i < n; ++i) {
    std::sort(rows[i].begin(), rows[i].end());
    rows[i].erase(std::unique(rows[i].begin(), rows[i].end()), rows[i].end());
    a.col.insert(a.col.end(), rows[i].begin(), rows[i].end());
    a.ptr.push_back((int64_t)a.col.size());
  }
  const auto locate = [&](size_t i, int32_t j) { return (int64_t)(std::lower_bound(a.col.begin() + a.ptr[i], a.col.begin() + a.ptr[i + 1], j) - a.col.begin()); };
  diagonal.resize(n);
  place.resize(2 * m);
  for (size_t i = 0; i < n; ++i) diagonal[i] = locate(i, (int32_t)i);
  for (size_t k = 0; k < m; ++k) place[2 * k] = locate((size_t)from[k], to[k]), place[2 * k + 1] = locate((size_t)to[k], from[k]);
  a.val.assign(a.col.size(), 0);
  return a;
}
}  // namespace

Csr dc_matrix(size_t n, size_t m, const int32_t *from, const int32_t *to, const double *y, const uint8_t *on, const std::vector<uint8_t> &fixed) {
  std::vector<int64_t> diagonal, place;
  Csr a = pattern(n, m, from, to, diagonal, place);
  for (size_t k = 0; k < m; ++k) {
    if (on && !on[k]) continue;
    const size_t f = (size_t)from[k], t = (size_t)to[k];
    if (!fixed[f]) a.val[(size_t)diagonal[f]] += y[k];
    if (!fixed[t]) a.val[(size_t)diagonal[t]] += y[k];
    if (!fixed[f] && !fixed[t]) a.val[(size_t)place[2 * k]] -= y[k], a.val[(size_t)place[2 * k + 1]] -= y[k];
  }
  for (size_t i = 0; i < n; ++i) if (fixed[i]) a.val[(size_t)diagonal[i]] = 1;
  return a;
}

BranchY two_port(double r, double x, double b, double ratio, double shift) {
  const double z = r * r + x * x, g = r / z, s = -x / z, t = ratio == 0 ? 1 : ratio, c = std::cos(shift), q = std::sin(shift);
  // y_ft = -y / (t e^{-j shift}), y_tf = -y / (t e^{j shift})
  return {g / (t * t), (s + b / 2) / (t * t), -(g * c - s * q) / t, -(g * q + s * c) / t, -(g * c + s * q) / t, -(s * c - g * q) / t, g, s + b / 2};
}

AcSolver::AcSolver(size_t n, std::vector<int32_t> from, std::vector<int32_t> to, std::vector<BranchY> y, Vec gs, Vec bs)
    : n_(n), from_(std::move(from)), to_(std::move(to)), y_(std::move(y)), gs_(std::move(gs)), bs_(std::move(bs)) {
  g_ = pattern(n, from_.size(), from_.data(), to_.data(), diagonal_, place_);
  susceptance_.assign(g_.val.size(), 0);
  jacobian_.rows = 2 * n;
  jacobian_.ptr.assign(1, 0);
  for (size_t i = 0; i < n; ++i)
    for (int half = 0; half < 2; ++half) {
      for (int64_t k = g_.ptr[i]; k < g_.ptr[i + 1]; ++k) jacobian_.col.push_back(2 * g_.col[(size_t)k]), jacobian_.col.push_back(2 * g_.col[(size_t)k] + 1);
      jacobian_.ptr.push_back((int64_t)jacobian_.col.size());
    }
  jacobian_.val.assign(jacobian_.col.size(), 0);
  for (Vec *v : {&e_, &f_, &pc_, &qc_, &load_}) v->assign(n, 0);
  rhs_.assign(2 * n, 0);
  set_branches(nullptr);
}

void AcSolver::set_branches(const uint8_t *on) {
  if (on && !on_.empty() && std::equal(on_.begin(), on_.end(), on)) return;
  if (on) on_.assign(on, on + from_.size()); else on_.assign(from_.size(), 1);
  std::fill(g_.val.begin(), g_.val.end(), 0.0);
  std::fill(susceptance_.begin(), susceptance_.end(), 0.0);
  for (size_t i = 0; i < n_; ++i) g_.val[(size_t)diagonal_[i]] = gs_[i], susceptance_[(size_t)diagonal_[i]] = bs_[i];
  for (size_t k = 0; k < from_.size(); ++k) {
    if (!on_[k]) continue;
    const BranchY &y = y_[k];
    const size_t f = (size_t)diagonal_[(size_t)from_[k]], t = (size_t)diagonal_[(size_t)to_[k]], ft = (size_t)place_[2 * k], tf = (size_t)place_[2 * k + 1];
    g_.val[f] += y.ffg; susceptance_[f] += y.ffb;
    g_.val[t] += y.ttg; susceptance_[t] += y.ttb;
    g_.val[ft] += y.ftg; susceptance_[ft] += y.ftb;
    g_.val[tf] += y.tfg; susceptance_[tf] += y.tfb;
  }
}

void AcSolver::powers(const double *vm, const double *va) {
  for (size_t i = 0; i < n_; ++i) e_[i] = vm[i] * std::cos(va[i]), f_[i] = vm[i] * std::sin(va[i]);
  for (size_t i = 0; i < n_; ++i) {
    double re = 0, im = 0;  // current
    for (int64_t k = g_.ptr[i]; k < g_.ptr[i + 1]; ++k) {
      const size_t j = (size_t)g_.col[(size_t)k];
      re += g_.val[(size_t)k] * e_[j] - susceptance_[(size_t)k] * f_[j];
      im += g_.val[(size_t)k] * f_[j] + susceptance_[(size_t)k] * e_[j];
    }
    pc_[i] = e_[i] * re + f_[i] * im;
    qc_[i] = f_[i] * re - e_[i] * im;
  }
}

int AcSolver::newton(const double *p, const double *q, double tolerance, const Bus *type, double *vm, double *va) {
  double before = std::numeric_limits<double>::infinity();
  for (int iteration = 0; iteration <= 30; ++iteration) {
    powers(vm, va);
    double worst = 0;
    for (size_t i = 0; i < n_; ++i) {
      rhs_[2 * i] = type[i] == Bus::PQ || type[i] == Bus::PV ? p[i] - pc_[i] : 0;
      rhs_[2 * i + 1] = type[i] == Bus::PQ ? q[i] - qc_[i] : 0;
      worst = std::max({worst, std::fabs(rhs_[2 * i]), std::fabs(rhs_[2 * i + 1])});
    }
    if (worst < tolerance) return iteration;
    if (!std::isfinite(worst) || (iteration > 12 && worst > before)) return PGG_ERR_CONVERGENCE;
    before = worst;
    size_t at = 0;
    for (size_t i = 0; i < n_; ++i) {  // derivatives by angle and by log of voltage
      const size_t width = 2 * (size_t)(g_.ptr[i + 1] - g_.ptr[i]);
      double *pr = &jacobian_.val[at], *qr = pr + width;
      at += 2 * width;
      const bool has_p = type[i] == Bus::PQ || type[i] == Bus::PV, has_q = type[i] == Bus::PQ;
      for (int64_t k = g_.ptr[i]; k < g_.ptr[i + 1]; ++k, pr += 2, qr += 2) {
        const size_t j = (size_t)g_.col[(size_t)k];
        if (i == j) {
          const double v2 = vm[i] * vm[i], g = g_.val[(size_t)k] * v2, b = susceptance_[(size_t)k] * v2;
          pr[0] = has_p ? -qc_[i] - b : 1; pr[1] = has_p ? pc_[i] + g : 0;
          qr[0] = has_q ? pc_[i] - g : 0; qr[1] = has_q ? qc_[i] - b : 1;
        } else {
          const double c = e_[i] * e_[j] + f_[i] * f_[j], s = f_[i] * e_[j] - e_[i] * f_[j], g = g_.val[(size_t)k], b = susceptance_[(size_t)k];
          const double with = g * c + b * s, across = g * s - b * c;
          // Columns of quantities that are held fixed are left out, which keeps the pivots strong.
          const bool angle = type[j] == Bus::PQ || type[j] == Bus::PV, voltage = type[j] == Bus::PQ;
          pr[0] = has_p && angle ? across : 0; pr[1] = has_p && voltage ? with : 0;
          qr[0] = has_q && angle ? -with : 0; qr[1] = has_q && voltage ? across : 0;
        }
      }
      if (type[i] == Bus::PV) jacobian_.val[at - 2 * width + 2 * (size_t)(diagonal_[i] - g_.ptr[i]) + 1] = 0;
    }
    const bool kept = factored_ && lu_.refactor(jacobian_.val.data());
    if (!kept) {
      if (!spare_.factor(jacobian_)) return PGG_ERR_CONVERGENCE;
      if (!frozen_) std::swap(lu_, spare_), factored_ = true;
    }
    (kept || !frozen_ ? lu_ : spare_).solve(rhs_.data(), 1, 1, work_);
    double scale = 1;  // keep a wild first step from making a voltage negative
    for (size_t i = 0; i < n_; ++i) scale = std::min({scale, 0.4 / std::max(0.4, std::fabs(rhs_[2 * i + 1])), 1.5 / std::max(1.5, std::fabs(rhs_[2 * i]))});
    for (size_t i = 0; i < n_; ++i) va[i] += scale * rhs_[2 * i], vm[i] *= 1 + scale * rhs_[2 * i + 1];
  }
  return PGG_ERR_CONVERGENCE;
}

int AcSolver::solve(const double *p, const double *q, const double *qmin, const double *qmax, bool limits, double tolerance, Bus *type,
                    double *vm, double *va, double *bus_p, double *bus_q) {
  for (size_t i = 0; i < n_; ++i) if (type[i] == Bus::DEAD) vm[i] = va[i] = 0;
  int total = -1;
  if (!limits) {
    total = newton(p, q, tolerance, type, vm, va);
  } else {
    const std::vector<Bus> type0(type, type + n_);
    const Vec vm0(vm, vm + n_), va0(va, va + n_);
    // Moving every violating bus to its limit at once can jump past a solution that exists, so first only the worst
    // are moved per round. All at once is the second try.
    for (double share : {0.5, 0.0}) {
      std::copy(type0.begin(), type0.end(), type);
      std::copy(vm0.begin(), vm0.end(), vm);
      std::copy(va0.begin(), va0.end(), va);
      total = limited(p, q, qmin, qmax, share, tolerance, type, vm0.data(), vm, va);
      if (total >= 0) break;
    }
  }
  if (total < 0) return PGG_ERR_CONVERGENCE;
  if (bus_p) std::copy(pc_.begin(), pc_.end(), bus_p);
  if (bus_q) for (size_t i = 0; i < n_; ++i) bus_q[i] = qc_[i] - q[i];
  return total;
}

// Voltage-controlled buses that need more reactive power than they have are held at the limit, and released again
// when the voltage has moved to the other side of the setpoint.
int AcSolver::limited(const double *p, const double *q, const double *qmin, const double *qmax, double share, double tolerance, Bus *type,
                      const double *set, double *vm, double *va) {
  std::copy_n(q, n_, load_.begin());
  std::vector<int8_t> held(n_, 0);
  int total = 0;
  for (int round = 0; round < 100; ++round) {
    const int steps = newton(p, load_.data(), tolerance, type, vm, va);
    if (steps < 0) return steps;
    total += steps;
    const auto excess = [&](size_t i) { return type[i] == Bus::PV ? std::max(qc_[i] - q[i] - qmax[i], qmin[i] - qc_[i] + q[i]) : 0; };
    double worst = 0;
    for (size_t i = 0; i < n_; ++i) worst = std::max(worst, excess(i));
    bool changed = false;
    for (size_t i = 0; i < n_; ++i) {
      if (worst > 1e-6 && excess(i) > std::max(1e-6, share * worst)) {
        held[i] = qc_[i] - q[i] > qmax[i] ? 1 : -1;
        load_[i] = q[i] + (held[i] > 0 ? qmax[i] : qmin[i]);
        type[i] = Bus::PQ;
        changed = true;
      } else if (held[i] && round < 50 && held[i] * (vm[i] - set[i]) > 1e-7) {  // after that, only tightening, so that it ends
        held[i] = 0;
        load_[i] = q[i];
        type[i] = Bus::PV;
        vm[i] = set[i];
        changed = true;
      }
    }
    if (!changed) return total;
  }
  return PGG_ERR_CONVERGENCE;
}

void AcSolver::flow(size_t k, const double *vm, const double *va, double out[4]) const {
  if (!on_[k]) { out[0] = out[1] = out[2] = out[3] = 0; return; }
  const size_t f = (size_t)from_[k], t = (size_t)to_[k];
  const BranchY &y = y_[k];
  const double c = vm[f] * vm[t] * std::cos(va[f] - va[t]), s = vm[f] * vm[t] * std::sin(va[f] - va[t]), vf = vm[f] * vm[f], vt = vm[t] * vm[t];
  out[0] = vf * y.ffg + c * y.ftg + s * y.ftb;
  out[1] = -vf * y.ffb + s * y.ftg - c * y.ftb;
  out[2] = vt * y.ttg + c * y.tfg - s * y.tfb;
  out[3] = -vt * y.ttb - s * y.tfg - c * y.tfb;
}

namespace {

struct BadCase {};
void check(const pgg_case *c) {
  if (!c || !c->buses || !(c->base_mva > 0)) throw BadCase{};
  for (size_t k = 0; k < c->branches; ++k)
    if (c->from[k] < 0 || c->to[k] < 0 || (size_t)c->from[k] >= c->buses || (size_t)c->to[k] >= c->buses || c->from[k] == c->to[k] || (c->x[k] == 0 && c->r[k] == 0)) throw BadCase{};
  for (size_t i = 0; i < c->gens; ++i) if (c->gen_bus[i] < 0 || (size_t)c->gen_bus[i] >= c->buses) throw BadCase{};
}
template <class F> int guard(F f) {
  try { return f(); } catch (const BadCase &) { return PGG_ERR_ARG; } catch (const std::bad_alloc &) { return PGG_ERR_MEMORY; }
}

struct Dc {
  Vec y, injection;  // branch susceptances and bus injections, per unit
  std::vector<uint8_t> fixed;
  SparseLU lu;
  bool ok;
  explicit Dc(const pgg_case *c) : y(c->branches), injection(c->buses, 0), fixed(c->buses, 0) {
    const double base = c->base_mva;
    for (size_t i = 0; i < c->buses; ++i) injection[i] = -(c->pd[i] + c->gs[i]) / base;
    for (size_t i = 0; i < c->gens; ++i) if (c->gen_on[i]) injection[(size_t)c->gen_bus[i]] += c->pg[i] / base;
    for (size_t k = 0; k < c->branches; ++k) {
      y[k] = 1 / ((c->x[k] == 0 ? 1e-5 : c->x[k]) * (c->ratio[k] == 0 ? 1 : c->ratio[k]));
      if (!c->branch_on[k]) continue;
      injection[(size_t)c->from[k]] += y[k] * c->shift[k];
      injection[(size_t)c->to[k]] -= y[k] * c->shift[k];
    }
    std::vector<int> island;
    std::vector<int> ref((size_t)islands(c->buses, c->branches, c->from, c->to, c->branch_on, island), -1);
    for (size_t i = 0; i < c->buses; ++i) if (c->type[i] == PGG_REF && ref[(size_t)island[i]] < 0) ref[(size_t)island[i]] = (int)i;
    for (size_t i = 0; i < c->buses; ++i) if (ref[(size_t)island[i]] < 0) ref[(size_t)island[i]] = (int)i;
    for (int r : ref) fixed[(size_t)r] = 1;
    ok = lu.factor(dc_matrix(c->buses, c->branches, c->from, c->to, y.data(), c->branch_on, fixed));
  }
};

// Angles per unit transfer across each of `count` branches: buses x count.
Vec transfers(const pgg_case *c, const Dc &dc, size_t count, const int32_t *k, Vec &work) {
  Vec z(c->buses * count, 0);
  for (size_t j = 0; j < count; ++j) z[(size_t)c->from[k[j]] * count + j] += 1, z[(size_t)c->to[k[j]] * count + j] -= 1;
  for (size_t i = 0; i < c->buses; ++i) if (dc.fixed[i]) std::fill_n(&z[i * count], count, 0.0);
  dc.lu.solve(z.data(), count, count, work);
  return z;
}

AcSolver solver_of(const pgg_case *c) {
  std::vector<BranchY> y;
  for (size_t k = 0; k < c->branches; ++k) y.push_back(two_port(c->r[k], c->x[k], c->b[k], c->ratio[k], c->shift[k]));
  Vec gs(c->buses), bs(c->buses);
  for (size_t i = 0; i < c->buses; ++i) gs[i] = c->gs[i] / c->base_mva, bs[i] = c->bs[i] / c->base_mva;
  return AcSolver(c->buses, {c->from, c->from + c->branches}, {c->to, c->to + c->branches}, std::move(y), std::move(gs), std::move(bs));
}

struct AcInput {  // per unit
  Vec p, q, qmin, qmax, set;
  std::vector<Bus> type;
  explicit AcInput(const pgg_case *c) : p(c->buses), q(c->buses), qmin(c->buses, 0), qmax(c->buses, 0), set(c->buses, 0), type(c->buses, Bus::PQ) {
    const double base = c->base_mva;
    Vec size(c->buses, 0);
    for (size_t i = 0; i < c->buses; ++i) p[i] = -c->pd[i] / base, q[i] = -c->qd[i] / base;
    for (size_t i = 0; i < c->gens; ++i) {
      if (!c->gen_on[i]) continue;
      const size_t b = (size_t)c->gen_bus[i];
      p[b] += c->pg[i] / base;
      qmin[b] += c->qmin[i] / base;
      qmax[b] += c->qmax[i] / base;
      size[b] += std::fabs(c->pg[i]) + 1e-9;
      set[b] = c->vg[i];
      if (c->type[b] != PGG_PQ) type[b] = Bus::PV;
    }
    std::vector<int> island;
    std::vector<int> ref((size_t)islands(c->buses, c->branches, c->from, c->to, c->branch_on, island), -1);
    for (size_t i = 0; i < c->buses; ++i) if (c->type[i] == PGG_REF && type[i] == Bus::PV) ref[(size_t)island[i]] = (int)i;
    for (size_t i = 0; i < c->buses; ++i) {  // otherwise the bus that generates most
      int &r = ref[(size_t)island[i]];
      if (type[i] == Bus::PV && (r < 0 || (c->type[r] != PGG_REF && size[i] > size[(size_t)r]))) r = (int)i;
    }
    for (size_t i = 0; i < c->buses; ++i) if (ref[(size_t)island[i]] < 0) type[i] = Bus::DEAD;
    for (int r : ref) if (r >= 0) type[(size_t)r] = Bus::REF;
  }
  // Voltage setpoints replace the guess where a generator holds the voltage.
  void guess(const std::vector<Bus> &t, double *vm) const {
    for (size_t i = 0; i < t.size(); ++i) {
      if (t[i] == Bus::PV || t[i] == Bus::REF) vm[i] = set[i];
      else if (t[i] == Bus::PQ && !(vm[i] > 0.1)) vm[i] = 1;
    }
  }
};
struct Ac : AcInput {
  AcSolver solver;
  explicit Ac(const pgg_case *c) : AcInput(c), solver(solver_of(c)) { solver.set_branches(c->branch_on); }
  int run(bool limits, double tolerance, double scale, double *vm, double *va, double *bus_p, double *bus_q) {
    Vec ps(p), qs(q);
    for (double &v : ps) v *= scale;
    for (double &v : qs) v *= scale;
    std::vector<Bus> t(type);
    guess(t, vm);
    return solver.solve(ps.data(), qs.data(), qmin.data(), qmax.data(), limits, tolerance, t.data(), vm, va, bus_p, bus_q);
  }
};
}  // namespace
}  // namespace pgg

using namespace pgg;

extern "C" {

int pgg_sparse_solve(size_t n, const int64_t *ptr, const int32_t *col, const double *val, size_t nrhs, double *b) {
  return guard([&]() -> int {
    for (int64_t k = 0; k < ptr[n]; ++k) if (col[k] < 0 || (size_t)col[k] >= n) return PGG_ERR_ARG;
    SparseLU lu;
    if (!lu.factor(n, ptr, col, val)) return PGG_ERR_SINGULAR;
    Vec work;
    lu.solve(b, nrhs, nrhs, work);
    return 0;
  });
}

int pgg_dc_flow(const pgg_case *c, double *angle, double *flow) {
  return guard([&]() -> int {
    check(c);
    const Dc dc(c);
    if (!dc.ok) return PGG_ERR_SINGULAR;
    Vec work;
    for (size_t i = 0; i < c->buses; ++i) angle[i] = dc.fixed[i] ? 0 : dc.injection[i];
    dc.lu.solve(angle, 1, 1, work);
    for (size_t k = 0; k < c->branches; ++k)
      flow[k] = c->branch_on[k] ? c->base_mva * dc.y[k] * (angle[c->from[k]] - angle[c->to[k]] - c->shift[k]) : 0;
    return 0;
  });
}

int pgg_ptdf(const pgg_case *c, double *ptdf) {
  return guard([&]() -> int {
    check(c);
    const Dc dc(c);
    if (!dc.ok) return PGG_ERR_SINGULAR;
    const size_t n = c->buses;
    Vec work, z;
    for (size_t first = 0; first < n; first += 64) {  // columns in groups, so memory stays small
      const size_t w = std::min<size_t>(64, n - first);
      z.assign(n * w, 0);
      for (size_t j = 0; j < w; ++j) if (!dc.fixed[first + j]) z[(first + j) * w + j] = 1;
      dc.lu.solve(z.data(), w, w, work);
      for (size_t k = 0; k < c->branches; ++k)
        for (size_t j = 0; j < w; ++j)
          ptdf[k * n + first + j] = c->branch_on[k] ? dc.y[k] * (z[(size_t)c->from[k] * w + j] - z[(size_t)c->to[k] * w + j]) : 0;
    }
    return 0;
  });
}

int pgg_lodf(const pgg_case *c, size_t count, const int32_t *outage, double *lodf) {
  return guard([&]() -> int {
    check(c);
    for (size_t j = 0; j < count; ++j) if (outage[j] < 0 || (size_t)outage[j] >= c->branches) return PGG_ERR_ARG;
    const Dc dc(c);
    if (!dc.ok) return PGG_ERR_SINGULAR;
    Vec work;
    const Vec z = transfers(c, dc, count, outage, work);
    for (size_t j = 0; j < count; ++j) {
      const size_t o = (size_t)outage[j];
      const double own = dc.y[o] * (z[(size_t)c->from[o] * count + j] - z[(size_t)c->to[o] * count + j]);
      const double factor = !c->branch_on[o] ? 0 : 1 - own > 1e-9 ? 1 / (1 - own) : std::numeric_limits<double>::quiet_NaN();
      for (size_t k = 0; k < c->branches; ++k)
        lodf[k * count + j] = k == o ? -1 : c->branch_on[k] ? factor * dc.y[k] * (z[(size_t)c->from[k] * count + j] - z[(size_t)c->to[k] * count + j]) : 0;
    }
    return 0;
  });
}

int pgg_n1(const pgg_case *c, double *loading, int32_t *where) {
  return guard([&]() -> int {
    check(c);
    Vec angle(c->buses), flow(c->branches), work;
    const int e = pgg_dc_flow(c, angle.data(), flow.data());
    if (e < 0) return e;
    const Dc dc(c);
    std::vector<int32_t> group;
    for (size_t first = 0; first < c->branches; first += 64) {
      group.resize(std::min<size_t>(64, c->branches - first));
      std::iota(group.begin(), group.end(), (int32_t)first);
      const size_t w = group.size();
      const Vec z = transfers(c, dc, w, group.data(), work);
      for (size_t j = 0; j < w; ++j) {
        const size_t o = first + j;
        const double left = 1 - dc.y[o] * (z[(size_t)c->from[o] * w + j] - z[(size_t)c->to[o] * w + j]);
        loading[o] = 0;
        where[o] = -1;
        if (c->branch_on[o] && left <= 1e-9) { loading[o] = std::numeric_limits<double>::quiet_NaN(); where[o] = -2; continue; }
        const double moved = c->branch_on[o] ? flow[o] / left : 0;
        for (size_t k = 0; k < c->branches; ++k) {
          if (k == o || !c->branch_on[k] || !(c->rate[k] > 0)) continue;
          const double l = std::fabs(flow[k] + moved * dc.y[k] * (z[(size_t)c->from[k] * w + j] - z[(size_t)c->to[k] * w + j])) / c->rate[k];
          if (l > loading[o]) loading[o] = l, where[o] = (int32_t)k;
        }
      }
    }
    return 0;
  });
}

int pgg_ac_flow(const pgg_case *c, int enforce_q, double tolerance, double *vm, double *va, double *flow, double *bus_p, double *bus_q) {
  return guard([&]() -> int {
    check(c);
    Ac ac(c);
    const int steps = ac.run(enforce_q != 0, tolerance, 1, vm, va, bus_p, bus_q);
    if (steps < 0) return steps;
    for (size_t k = 0; flow && k < c->branches; ++k) {
      ac.solver.flow(k, vm, va, flow + 4 * k);
      for (size_t j = 0; j < 4; ++j) flow[4 * k + j] *= c->base_mva;
    }
    for (size_t i = 0; i < c->buses; ++i) {
      const bool makes = ac.type[i] == Bus::PV || ac.type[i] == Bus::REF;
      if (bus_p) bus_p[i] = ac.type[i] == Bus::DEAD ? 0 : bus_p[i] * c->base_mva + c->pd[i];
      if (bus_q) bus_q[i] = makes ? bus_q[i] * c->base_mva : 0;
    }
    return steps;
  });
}

int pgg_ac_flow_many(const pgg_case *c, size_t count, const double *pd, const double *qd, const double *pg, const uint8_t *gen_on, const uint8_t *branch_on,
                     double tolerance, double *vm, double *va, int32_t *steps) {
  return guard([&]() -> int {
    check(c);
    const size_t n = c->buses;
    Ac ready(c);
    {  // settle the pivot order on the given case, with everything in service and no limits
      Vec v(n, 1), a(n, 0);
      ready.solver.set_branches(nullptr);
      ready.run(false, tolerance, 0, v.data(), a.data(), nullptr, nullptr);
      ready.solver.freeze();
    }
    AcBatch batch(ready.solver);
    constexpr size_t GROUP = 64;
    int solved = 0;
    for (size_t first = 0; first < count; first += GROUP) {
      const size_t m = std::min(GROUP, count - first);
      std::vector<AcInput> in;
      std::vector<std::vector<int32_t>> open(m);
      std::vector<AcJob> jobs;
      Vec e(n * m), f(n * m);
      for (size_t j = 0; j < m; ++j) {
        const size_t s = first + j;
        pgg_case one = *c;
        if (pd) one.pd = pd + s * n;
        if (qd) one.qd = qd + s * n;
        if (pg) one.pg = pg + s * c->gens;
        if (gen_on) one.gen_on = gen_on + s * c->gens;
        if (branch_on) one.branch_on = branch_on + s * c->branches;
        in.emplace_back(&one);
        for (size_t k = 0; k < c->branches; ++k) if (!one.branch_on[k]) open[j].push_back((int32_t)k);
        in[j].guess(in[j].type, vm + s * n);
      }
      for (size_t j = 0; j < m; ++j)
        jobs.push_back({open[j].data(), open[j].size(), 1, in[j].p.data(), in[j].q.data(), in[j].qmin.data(), in[j].qmax.data(), in[j].type.data(),
                        vm + (first + j) * n, va + (first + j) * n, &e[j * n], &f[j * n], 0});
      batch.solve(m, jobs.data(), tolerance);
      for (size_t j = 0; j < m; ++j) {
        steps[first + j] = jobs[j].steps;
        solved += jobs[j].steps >= 0;
        for (size_t i = 0; i < n; ++i) {
          if (jobs[j].steps < 0) vm[(first + j) * n + i] = va[(first + j) * n + i] = std::numeric_limits<double>::quiet_NaN();
          else va[(first + j) * n + i] = std::atan2(f[j * n + i], e[j * n + i]);
        }
      }
    }
    return solved;
  });
}

int pgg_loading_margin(const pgg_case *c, int enforce_q, double t_max, double accuracy, double *margin) {
  return guard([&]() -> int {
    check(c);
    if (!(t_max > 0) || !(accuracy > 0)) return PGG_ERR_ARG;
    Ac ac(c);
    Vec vm(c->buses, 1), va(c->buses, 0);
    if (ac.run(enforce_q != 0, 1e-8, 1, vm.data(), va.data(), nullptr, nullptr) < 0) return PGG_ERR_CONVERGENCE;
    double good = 0, step = std::min(t_max, 0.25);
    while (step > accuracy && good < t_max) {  // walk toward the nose from the last solution, halving the step on failure
      const double t = std::min(t_max, good + step);
      Vec v(vm), a(va);
      if (ac.run(enforce_q != 0, 1e-8, 1 + t, v.data(), a.data(), nullptr, nullptr) >= 0) good = t, vm.swap(v), va.swap(a); else step /= 2;
    }
    *margin = good;
    return 0;
  });
}
}
