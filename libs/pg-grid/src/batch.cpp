// Newton's method for eight networks at a time. The pattern and pivot order are those of a frozen AcSolver; the loops
// over lanes are kernels of pg-math. Every lane goes through the same states as AcSolver::solve.
#include <pgmath/pgmath.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

#include "network.hpp"

namespace pgg {

namespace {
constexpr size_t W = AcBatch::WIDTH;
const double INF = std::numeric_limits<double>::infinity();
const double ON = [] { const uint64_t ones = ~0ull; double d; std::memcpy(&d, &ones, sizeof d); return d; }();  // all bits set
}  // namespace

AcBatch::AcBatch(const AcSolver &ready) : scalar_(ready), n_(ready.n_), ready_(ready.factored_) {
  if (!ready_) return;
  const SparseLU &lu = ready.lu_;
  order_ = lu.order_; out_ = lu.row_; ui_ = lu.ui_; up_ = lu.up_; lp_ = lu.lp_;
  li_.resize(lu.li_.size());
  for (size_t i = 0; i < li_.size(); ++i) li_[i] = lu.li_[i] * (int32_t)(W * sizeof(double));
  for (int32_t c : ready.g_.col) place_.push_back(lu.at_[2 * (size_t)c]), place_.push_back(lu.at_[2 * (size_t)c + 1]);
  scalar_.set_branches(nullptr);
  g_ = scalar_.g_.val;
  b_ = scalar_.susceptance_;
  special_.assign(n_, -1);
  for (Vec *v : {&p_, &q_, &load_, &angle_, &volt_, &e_, &f_, &vm_, &va_, &pc_, &qc_}) v->assign(n_ * W, 0);
  for (Vec *v : {&x_, &w_, &d_}) v->assign(2 * n_ * W, 0);
  lx_.assign(li_.size() * W, 0);
  held_.assign(n_ * W, 0);
}

// Rows touched by an open branch in some lane get values of their own for all lanes.
void AcBatch::set_rows() {
  for (int32_t i : own_) special_[(size_t)i] = -1;
  own_.clear();
  int64_t used = 0;
  for (const Lane &lane : lanes_)
    for (int32_t k : lane.open)
      for (int32_t i : {scalar_.from_[(size_t)k], scalar_.to_[(size_t)k]})
        if (special_[(size_t)i] < 0) own_.push_back(i), special_[(size_t)i] = used, used += scalar_.g_.ptr[(size_t)i + 1] - scalar_.g_.ptr[(size_t)i];
  if (gl_.size() < (size_t)used * W) gl_.resize((size_t)used * W), bl_.resize((size_t)used * W);
  for (int32_t i : own_) {
    const size_t first = (size_t)scalar_.g_.ptr[(size_t)i], count = (size_t)scalar_.g_.ptr[(size_t)i + 1] - first, to = (size_t)special_[(size_t)i];
    for (size_t k = 0; k < count; ++k) std::fill_n(&gl_[(to + k) * W], W, g_[first + k]), std::fill_n(&bl_[(to + k) * W], W, b_[first + k]);
  }
  for (size_t l = 0; l < W; ++l)
    for (int32_t k : lanes_[l].open) {
      const BranchY &y = scalar_.y_[(size_t)k];
      const auto take = [&](int32_t bus, int64_t entry, double g, double b) {
        const size_t at = (size_t)(special_[(size_t)bus] + entry - scalar_.g_.ptr[(size_t)bus]) * W + l;
        gl_[at] -= g;
        bl_[at] -= b;
      };
      const int32_t f = scalar_.from_[(size_t)k], t = scalar_.to_[(size_t)k];
      take(f, scalar_.diagonal_[(size_t)f], y.ffg, y.ffb);
      take(t, scalar_.diagonal_[(size_t)t], y.ttg, y.ttb);
      take(f, scalar_.place_[2 * (size_t)k], y.ftg, y.ftb);
      take(t, scalar_.place_[2 * (size_t)k + 1], y.tfg, y.tfb);
    }
}

void AcBatch::mark(size_t i, size_t l, Bus type) {
  angle_[i * W + l] = type == Bus::PQ || type == Bus::PV ? ON : 0;
  volt_[i * W + l] = type == Bus::PQ ? ON : 0;
}

void AcBatch::place(size_t i, size_t l, double vm, double va) {
  vm_[i * W + l] = vm;
  va_[i * W + l] = va;
  e_[i * W + l] = vm * std::cos(va);
  f_[i * W + l] = vm * std::sin(va);
}

void AcBatch::begin(size_t l) {
  Lane &lane = lanes_[l];
  const AcJob &job = *lane.job;
  for (size_t i = 0, s = 0; i < n_; ++i, s += job.stride) {
    const bool dead = job.type[s] == Bus::DEAD;
    p_[i * W + l] = job.p[s];
    q_[i * W + l] = load_[i * W + l] = job.q[s];
    place(i, l, dead ? 0 : job.vm[s], dead ? 0 : job.va[s]);
    mark(i, l, job.type[s]);
    held_[i * W + l] = 0;
  }
  lane.iteration = lane.round = lane.total = 0;
  lane.before = INF;
}

// The rules of AcSolver::limited for one lane whose power balance holds. True if the lane has to go on.
bool AcBatch::limit(size_t l) {
  Lane &lane = lanes_[l];
  const AcJob &job = *lane.job;
  const auto excess = [&](size_t i) {
    if (volt_[i * W + l] != 0 || angle_[i * W + l] == 0) return 0.0;  // not voltage controlled
    const double made = qc_[i * W + l] - q_[i * W + l];
    return std::max(made - job.qmax[i * job.stride], job.qmin[i * job.stride] - made);
  };
  double worst = 0;
  for (size_t i = 0; i < n_; ++i) worst = std::max(worst, excess(i));
  const double least = worst > 1e-6 ? std::max(1e-6, (lane.second ? 0.0 : 0.5) * worst) : INF;
  bool changed = false;
  for (size_t i = 0; i < n_; ++i) {
    const size_t at = i * W + l, s = i * job.stride;
    if (excess(i) > least) {
      held_[at] = qc_[at] - q_[at] > job.qmax[s] ? 1 : -1;
      load_[at] = q_[at] + (held_[at] > 0 ? job.qmax[s] : job.qmin[s]);
      mark(i, l, Bus::PQ);
      changed = true;
    } else if (held_[at] && lane.round < 50 && held_[at] * (vm_[at] - job.vm[s]) > 1e-7) {
      held_[at] = 0;
      load_[at] = q_[at];
      mark(i, l, Bus::PV);
      place(i, l, job.vm[s], va_[at]);
      changed = true;
    }
  }
  lane.iteration = 0;
  lane.before = INF;
  return changed;
}

void AcBatch::finish(size_t l) {
  const AcJob &job = *lanes_[l].job;
  for (size_t i = 0, s = 0; i < n_; ++i, s += job.stride) job.vm[s] = vm_[i * W + l], job.e[s] = e_[i * W + l], job.f[s] = f_[i * W + l];
}

void AcBatch::alone(AcJob &job) {
  one_.resize(6 * n_);
  types_.resize(n_);
  double *v[6];
  for (size_t j = 0; j < 6; ++j) v[j] = &one_[j * n_];
  for (size_t i = 0, s = 0; i < n_; ++i, s += job.stride) v[0][i] = job.p[s], v[1][i] = job.q[s], v[2][i] = job.qmin[s], v[3][i] = job.qmax[s], v[4][i] = job.vm[s], v[5][i] = job.va[s], types_[i] = job.type[s];
  std::vector<uint8_t> on(scalar_.from_.size(), 1);
  for (size_t k = 0; k < job.open_count; ++k) on[(size_t)job.open[k]] = 0;
  scalar_.set_branches(on.data());
  job.steps = scalar_.solve(v[0], v[1], v[2], v[3], true, tolerance_, types_.data(), v[4], v[5], nullptr, nullptr);
  if (job.steps >= 0) for (size_t i = 0, s = 0; i < n_; ++i, s += job.stride) job.vm[s] = v[4][i], job.e[s] = v[4][i] * std::cos(v[5][i]), job.f[s] = v[4][i] * std::sin(v[5][i]);
}

void AcBatch::solve(size_t count, AcJob *jobs, double tolerance) {
  tolerance_ = tolerance;
  if (!ready_) { for (size_t j = 0; j < count; ++j) alone(jobs[j]); return; }
  size_t next = 0, busy = 0;
  bool rows = !own_.empty();
  const auto refill = [&](size_t l) {  // the next scenario, or none
    Lane &lane = lanes_[l];
    rows |= !lane.open.empty();
    lane.open.clear();
    if (next < count) {
      lane.job = &jobs[next++];
      lane.open.assign(lane.job->open, lane.job->open + lane.job->open_count);
      rows |= !lane.open.empty();
      lane.second = false;
      begin(l);
      return;
    }
    if (lane.job) --busy;
    lane.job = nullptr;
    for (size_t i = 0; i < n_; ++i) mark(i, l, Bus::DEAD), place(i, l, 0, 0);
  };
  for (size_t l = 0; l < W; ++l) { lanes_[l].job = nullptr; if (next < count) ++busy; refill(l); }
  const auto fail = [&](size_t l) {  // the second try moves every violating bus at once
    Lane &lane = lanes_[l];
    if (lane.second) { lane.job->steps = PGG_ERR_CONVERGENCE; refill(l); } else { lane.second = true; begin(l); }
  };
  while (busy) {
    if (rows) set_rows(), rows = false;
    const pgm_ac8 s = {n_, scalar_.g_.ptr.data(), scalar_.g_.col.data(), g_.data(), b_.data(), special_.data(), gl_.data(), bl_.data(),
                       order_.data(), place_.data(), out_.data(), lp_.data(), up_.data(), li_.data(), ui_.data(), scalar_.lu_.weakest_,
                       angle_.data(), volt_.data(), p_.data(), load_.data(), e_.data(), f_.data(), pc_.data(), qc_.data(), lx_.data(), x_.data(), w_.data()};
    double worst[W];
    pgm_dac_mismatch8(&s, worst);
    bool changed = false;
    uint32_t moving = 0;
    for (size_t l = 0; l < W; ++l) {
      Lane &lane = lanes_[l];
      if (!lane.job) continue;
      if (worst[l] < tolerance) {
        lane.total += lane.iteration;
        if (limit(l)) {
          if (++lane.round == 100) fail(l);
        } else {
          finish(l);
          lane.job->steps = lane.total;
          refill(l);
        }
        changed = true;
      } else if (!std::isfinite(worst[l]) || (lane.iteration > 12 && worst[l] > lane.before)) {
        fail(l);
        changed = true;
      } else {
        moving |= 1u << l;
      }
    }
    if (changed) continue;  // the balances of the other lanes stay as they are
    uint32_t weak;
    pgm_dac_step8(&s, d_.data(), &weak);
    pgm_dac_update8(n_, d_.data(), vm_.data(), va_.data(), e_.data(), f_.data(), moving & ~weak);
    for (size_t l = 0; l < W; ++l) {
      Lane &lane = lanes_[l];
      if (!(moving >> l & 1)) continue;
      if (weak >> l & 1) {  // the shared pivot order does not suit this one
        alone(*lane.job);
        refill(l);
        continue;
      }
      lane.before = worst[l];
      if (++lane.iteration > 30) fail(l);
    }
  }
}

}  // namespace pgg
