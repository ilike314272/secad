// Learning from data: Hamiltonian Monte Carlo, hierarchical failure counts, neural networks, and paths of stochastic
// differential equations.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <new>
#include <numeric>

#include "internal.hpp"

namespace {
using Vec = std::vector<double>;
constexpr double INF = std::numeric_limits<double>::infinity();

double dot(const Vec &a, const Vec &b) { return pgm_ddot(a.size(), a.data(), b.data()); }
void add(double k, const Vec &x, Vec &y) { pgm_daxpy(x.size(), k, x.data(), y.data()); }
double log_add(double a, double b) { const double top = std::max(a, b); return top == -INF ? top : top + std::log1p(std::exp(std::min(a, b) - top)); }

// Numbers that depend on seed and chain only.
class Random {
  uint64_t seed, next = 0;
  uint32_t chain;
  size_t at = 256;
  double cache[256];

 public:
  Random(uint64_t s, uint32_t c) : seed(s), chain(c) {}
  double uniform() {
    if (at == 256) pgm_duniform(seed, next, 256, 1, chain, cache), next += 256, at = 0;
    return cache[at++];
  }
  void normal(Vec &z, uint32_t step) { pgm_dnormal(seed, 0, z.size(), step, chain | 1u << 31, z.data()); }
};

// --- the no-U-turn sampler (Hoffman and Gelman 2014, with the multinomial weights of Betancourt 2017) -------------
// It works in coordinates u with q = L u, where L L' estimates the covariance of q, so the mass matrix is the identity.

struct Point { Vec u, p, g; double logp = -INF; };

class Nuts {
  const size_t n;
  const pgp_logp f;
  void *const ctx;
  const int max_depth;
  Vec lower, q, gq;
  Random random;

  // Reads L as rows; only the lower triangle is used.
  void to_q(const Vec &u, double *out) const { for (size_t i = 0; i < n; ++i) out[i] = pgm_ddot(i + 1, &lower[i * n], u.data()); }
  void evaluate(Point &z) {
    to_q(z.u, q.data());
    z.logp = f(ctx, q.data(), gq.data());
    if (!std::isfinite(z.logp)) z.logp = -INF;
    std::fill(z.g.begin(), z.g.end(), 0.0);
    if (z.logp > -INF) for (size_t i = 0; i < n; ++i) pgm_daxpy(i + 1, gq[i], &lower[i * n], z.g.data());
  }
  void leap(Point &z, double step) {
    add(step / 2, z.g, z.p);
    add(step, z.p, z.u);
    evaluate(z);
    add(step / 2, z.g, z.p);
    ++leaps;
  }
  static double energy(const Point &z) { const double h = 0.5 * dot(z.p, z.p) - z.logp; return std::isnan(h) ? INF : h; }
  static bool onward(const Vec &a, const Vec &b, const Vec &rho) { return dot(a, rho) > 0 && dot(b, rho) > 0; }
  static Vec sum(const Vec &a, const Vec &b) { Vec s = a; add(1, b, s); return s; }

  bool tree(int depth, double step, double start, Point &z, Point &pick, Vec &rho, Vec &first, Vec &last, double &weight) {
    if (!depth) {
      leap(z, step);
      const double h = energy(z);
      weight = log_add(weight, start - h);
      accepted += std::min(1.0, std::exp(start - h));
      pick = z;
      add(1, z.p, rho);
      first = last = z.p;
      const bool fine = h - start < 1000;
      diverged |= !fine;
      return fine;
    }
    Vec rho1(n, 0), rho2(n, 0), end1, begin2;
    double w1 = -INF, w2 = -INF;
    if (!tree(depth - 1, step, start, z, pick, rho1, first, end1, w1)) return false;
    Point other;
    if (!tree(depth - 1, step, start, z, other, rho2, begin2, last, w2)) return false;
    const double both = log_add(w1, w2);
    weight = log_add(weight, both);
    if (std::log(random.uniform()) < w2 - both) pick = std::move(other);
    const Vec whole = sum(rho1, rho2);
    add(1, whole, rho);
    return onward(first, last, whole) && onward(first, begin2, sum(rho1, begin2)) && onward(end1, last, sum(rho2, end1));
  }

 public:
  uint64_t leaps = 0;
  double accepted = 0, step = 0.1;
  bool diverged = false;
  int depth = 0;
  Point now;

  Nuts(size_t size, pgp_logp logp, void *c, const double *start, const double *chol, int deepest, uint64_t seed, uint32_t chain)
      : n(size), f(logp), ctx(c), max_depth(deepest), lower(n * n, 0), q(start, start + n), gq(n), random(seed, chain) {
    if (chol) for (size_t i = 0; i < n; ++i) std::copy_n(chol + i * n, i + 1, &lower[i * n]);
    else for (size_t i = 0; i < n; ++i) lower[i * n + i] = 1;
    now.u.resize(n), now.p.resize(n), now.g.resize(n);
    from_q();
  }
  void from_q() {  // u = L^-1 q
    const Vec at = q;
    for (size_t i = 0; i < n; ++i) now.u[i] = (at[i] - pgm_ddot(i, &lower[i * n], now.u.data())) / lower[i * n + i];
    evaluate(now);
  }
  void position(double *out) const { to_q(now.u, out); }
  void set_metric(const Vec &l) { position(q.data()); lower = l; from_q(); }
  const Vec &metric() const { return lower; }

  void find_step(uint32_t iteration) {  // a step whose first move is accepted about 80% of the time
    int direction = 0;
    for (int tries = 0; tries < 60; ++tries) {
      Point z = now;
      random.normal(z.p, iteration);
      const double start = energy(z);
      leap(z, step);
      const int way = start - energy(z) > std::log(0.8) ? 1 : -1;
      if (direction && way != direction) return;
      direction = way;
      step *= way > 0 ? 2 : 0.5;
    }
  }
  double move(uint32_t iteration) {  // returns the mean acceptance probability
    random.normal(now.p, iteration);
    const double start = energy(now);
    Point ahead = now, behind = now, pick = now, other;
    Vec rho = now.p, front_first = now.p, front_last = now.p, back_first = now.p, back_last = now.p;  // "last" is outermost
    double weight = 0;
    const uint64_t before = leaps;
    accepted = 0;
    diverged = false;
    for (depth = 0; depth < max_depth;) {
      Vec rho_front(n, 0), rho_back(n, 0);
      double w = -INF;
      bool fine;
      if (random.uniform() > 0.5) {
        rho_back = rho;
        back_first = front_last;
        fine = tree(depth, step, start, ahead, other, rho_front, front_first, front_last, w);
      } else {
        rho_front = rho;
        front_first = back_last;
        fine = tree(depth, -step, start, behind, other, rho_back, back_first, back_last, w);
      }
      if (!fine) break;
      ++depth;
      if (std::log(random.uniform()) < w - weight) pick = other;
      weight = log_add(weight, w);
      rho = sum(rho_front, rho_back);
      if (!(onward(back_last, front_last, rho) && onward(back_last, front_first, sum(rho_back, front_first)) && onward(back_first, front_last, sum(rho_front, back_first)))) break;
    }
    now = std::move(pick);
    return accepted / (double)(leaps - before);
  }
};

bool cholesky(size_t n, Vec &a) {
  if (pgm_dpotrf(n, a.data(), n)) return false;
  for (size_t i = 0; i < n; ++i) std::fill(a.begin() + (long long)(i * n + i + 1), a.begin() + (long long)((i + 1) * n), 0.0);
  return true;
}

// Covariance of the draws, in units of the present metric, pulled toward it as far as the draws are few.
Vec better_metric(size_t n, const Vec &draws, const Vec &l) {
  const size_t m = draws.size() / n;
  Vec u = draws, mean(n, 0), cov(n * n, 0);
  for (size_t d = 0; d < m; ++d) {
    double *v = &u[d * n];
    for (size_t i = 0; i < n; ++i) v[i] = (v[i] - pgm_ddot(i, &l[i * n], v)) / l[i * n + i];
    pgm_daxpy(n, 1.0 / (double)m, v, mean.data());
  }
  for (size_t d = 0; d < m; ++d) pgm_daxpy(n, -1, mean.data(), &u[d * n]);
  const double w = (double)m / (double)(m + n + 5);
  pgm_dgemm(1, 0, n, n, m, w / (double)std::max<size_t>(1, m - 1), u.data(), n, u.data(), n, 0, cov.data(), n);
  for (size_t i = 0; i < n; ++i) cov[i * n + i] += 1 - w;
  if (!cholesky(n, cov)) return l;
  Vec out(n * n);
  pgm_dgemm(0, 0, n, n, n, 1, l.data(), n, cov.data(), n, 0, out.data(), n);
  return out;
}

// --- failure counts ---------------------------------------------------------------------------------------------

// The sum of log(kappa + j) over j < y, for all rows, needs only how many rows have more than j failures.
struct Counts {
  pgp_counts m;
  Vec more;
  explicit Counts(const pgp_counts &c) : m(c) {
    for (size_t i = 0; i < m.rows; ++i) {
      const size_t y = (size_t)m.y[i];
      if (more.size() < y) more.resize(y, 0.0);
      for (size_t j = 0; j < y; ++j) ++more[j];
    }
  }
  double operator()(const double *q, double *grad) const {
    const size_t k = m.shared, v = m.varying;
    const double *beta = q, *mu = q + k, *tau = mu + v, *theta = tau + v;  // tau: logarithms
    const size_t last = k + 2 * v + m.groups * v;
    const double kappa = std::exp(q[last]);
    if (!(kappa > 1e-6 && kappa < 1e9)) return -INF;
    std::fill_n(grad, last + 1, 0.0);
    double nll = 0, by_kappa = 0;
    constexpr size_t CHUNK = 512;
    alignas(64) double eta[CHUNK], slope[CHUNK], dk[CHUNK];
    for (size_t g = 0; g < m.groups; ++g)
      for (size_t a = (size_t)m.first[g]; a < (size_t)m.first[g + 1]; a += CHUNK) {
        const size_t n = std::min(CHUNK, (size_t)m.first[g + 1] - a);
        std::copy_n(m.offset + a, n, eta);
        for (size_t j = 0; j < k; ++j) pgm_daxpy(n, beta[j], m.x + j * m.rows + a, eta);
        for (size_t j = 0; j < v; ++j) pgm_daxpy(n, theta[g * v + j], m.z + j * m.rows + a, eta);
        nll += pgm_dnegbin_nll(n, eta, m.y + a, kappa, slope, dk);
        by_kappa += pgm_dsum(n, dk);
        for (size_t j = 0; j < k; ++j) grad[j] -= pgm_ddot(n, slope, m.x + j * m.rows + a);
        for (size_t j = 0; j < v; ++j) grad[k + 2 * v + g * v + j] -= pgm_ddot(n, slope, m.z + j * m.rows + a);
      }
    for (size_t j = 0; j < more.size(); ++j) nll -= more[j] * std::log(kappa + (double)j), by_kappa -= more[j] / (kappa + (double)j);
    nll -= (double)m.rows * kappa * q[last];
    by_kappa -= (double)m.rows * (q[last] + 1);
    double logp = -nll;
    grad[last] = -by_kappa * kappa;
    for (size_t j = 0; j < k + v; ++j) {  // normal priors of the shared effects and the fleet's means
      const double d = (q[j] - m.prior_mean[j]) / m.prior_sd[j];
      logp -= 0.5 * d * d;
      grad[j] -= d / m.prior_sd[j];
    }
    for (size_t j = 0; j < v; ++j) {  // groups around the fleet, with a half-normal prior on their spread
      const double s = std::exp(tau[j]), w = 1 / (s * s), r = s / m.spread;
      logp += tau[j] - 0.5 * r * r - (double)m.groups * tau[j];
      grad[k + v + j] += 1 - r * r - (double)m.groups;
      for (size_t g = 0; g < m.groups; ++g) {
        const double d = theta[g * v + j] - mu[j];
        logp -= 0.5 * w * d * d;
        grad[k + 2 * v + g * v + j] -= w * d;
        grad[k + j] += w * d;
        grad[k + v + j] += w * d * d;
      }
    }
    const double d = q[last] / 3;  // log(kappa) ~ N(0, 3^2)
    grad[last] -= d / 3;
    return logp - 0.5 * d * d;
  }
};
double counts_logp(void *ctx, const double *q, double *grad) { return (*static_cast<const Counts *>(ctx))(q, grad); }
bool valid(const pgp_counts *m) {
  if (!m || !m->rows || !m->groups || m->first[0] != 0 || (size_t)m->first[m->groups] != m->rows || !(m->spread > 0)) return false;
  for (size_t g = 0; g < m->groups; ++g) if (m->first[g] > m->first[g + 1]) return false;
  for (size_t i = 0; i < m->rows; ++i) if (!(m->y[i] >= 0 && m->y[i] <= 1e6 && m->y[i] == std::floor(m->y[i]))) return false;
  return true;
}

// --- neural networks ---------------------------------------------------------------------------------------------

struct Net {
  size_t layers;
  const size_t *width;
  std::vector<Vec> value;  // per layer: [row][unit]
  Net(size_t l, const size_t *w) : layers(l), width(w), value(l + 1) {}
  size_t size() const { size_t s = 0; for (size_t l = 0; l < layers; ++l) s += (width[l] + 1) * width[l + 1]; return s; }
  // x: [row][input]. Each layer holds its weights [from][to], then one offset per unit.
  const double *forward(const double *p, size_t n, const double *x) {
    for (size_t l = 0; l < layers; ++l) {
      const size_t in = width[l], out = width[l + 1];
      Vec &y = value[l + 1];
      y.resize(n * out);
      for (size_t i = 0; i < n; ++i) std::copy_n(p + in * out, out, &y[i * out]);
      pgm_dgemm(0, 0, n, out, in, 1, l ? value[l].data() : x, in, p, out, 1, y.data(), out);
      if (l + 1 < layers) pgm_dtanh(n * out, y.data(), y.data());
      p += (in + 1) * out;
    }
    return value[layers].data();
  }
  // error: the derivative of the loss by every output; overwritten. Adds to grad.
  void backward(const double *p, size_t n, const double *x, Vec &error, double *grad) const {
    size_t at = size();
    for (size_t l = layers; l--;) {
      const size_t in = width[l], out = width[l + 1];
      at -= (in + 1) * out;
      const double *from = l ? value[l].data() : x;
      pgm_dgemm(1, 0, in, out, n, 1, from, in, error.data(), out, 1, grad + at, out);
      for (size_t i = 0; i < n; ++i) pgm_daxpy(out, 1, &error[i * out], grad + at + in * out);
      if (!l) return;
      Vec before(n * in);
      pgm_dgemm(0, 1, n, in, out, 1, error.data(), out, p + at, out, 0, before.data(), in);
      for (size_t i = 0; i < n * in; ++i) before[i] *= 1 - from[i] * from[i];
      error.swap(before);
    }
  }
};
double net_loss(int kind, size_t n, const double *eta, const double *y, double *error) {
  if (kind == PGP_LOSS_COUNT) return pgm_dpoisson_nll(n, eta, y, nullptr, error);
  if (kind == PGP_LOSS_EVENT) return pgm_dlogistic_nll(n, eta, y, nullptr, error);
  double sum = 0;
  for (size_t i = 0; i < n; ++i) { const double d = eta[i] - y[i]; sum += 0.5 * d * d; if (error) error[i] = d; }
  return sum;
}
bool valid(size_t layers, const size_t *width, int kind) {
  if (!layers || layers > 16 || width[layers] != 1 || kind < PGP_LOSS_SQUARE || kind > PGP_LOSS_COUNT) return false;
  for (size_t l = 0; l < layers; ++l) if (!width[l] || width[l] > 4096) return false;
  return true;
}
}  // namespace

extern "C" {

int pgp_nuts(size_t n, pgp_logp f, void *ctx, const double *start, const double *chol, int warmup, int draws, double target, int max_depth, uint64_t seed,
             uint32_t chain, double *out, pgp_chain *stats) try {
  if (!n || n > 5000 || !f || !start || !out || warmup < 20 || draws < 1 || !(target > 0 && target < 1) || max_depth < 1 || max_depth > 15 || chain >> 31) return PGP_ERR_ARG;
  Nuts s(n, f, ctx, start, chol, max_depth, seed, chain);
  if (s.now.logp == -INF) return PGP_ERR_ARG;
  uint32_t iteration = 1;
  // Dual averaging of the step size (Hoffman and Gelman 2014, section 3.2).
  double centre = 0, off = 0, smooth = 0;
  int count = 0;
  const auto restart = [&] { s.find_step(iteration++); centre = std::log(10 * s.step); off = smooth = 0; count = 0; };
  restart();
  // The metric is learned in windows of doubling length between a start and an end phase.
  const int opening = std::max(10, warmup * 15 / 100), closing = std::max(10, warmup / 10);
  int window = std::max(10, warmup / 40), until = opening + window;
  Vec seen, at(n);
  for (int i = 0; i < warmup; ++i) {
    const double accept = s.move(iteration++);
    ++count;
    const double share = 1.0 / (count + 10);
    off = (1 - share) * off + share * (target - accept);
    const double x = centre - std::sqrt((double)count) / 0.05 * off, w = std::pow((double)count, -0.75);
    smooth = w * x + (1 - w) * smooth;
    s.step = std::exp(x);
    if (i < opening || i >= warmup - closing) continue;
    s.position(at.data());
    seen.insert(seen.end(), at.begin(), at.end());
    if (i + 1 < until) continue;
    s.set_metric(better_metric(n, seen, s.metric()));
    seen.clear();
    restart();
    window *= 2;
    until += window;
    if (until + 2 * window > warmup - closing) until = warmup - closing;
  }
  s.step = std::exp(smooth);
  pgp_chain report{s.step, 0, 0, 0, 0};
  s.leaps = 0;
  for (int i = 0; i < draws; ++i) {
    report.accept += s.move(iteration++) / draws;
    report.divergent += s.diverged;
    report.truncated += s.depth == max_depth;
    s.position(out + (size_t)i * n);
  }
  report.leaps = (double)s.leaps / draws;
  if (stats) *stats = report;
  return 0;
} catch (const std::bad_alloc &) {
  return PGP_ERR_MEMORY;
}

size_t pgp_counts_size(const pgp_counts *m) { return m->shared + 2 * m->varying + m->groups * m->varying + 1; }
int pgp_counts_logp(const pgp_counts *m, const double *q, double *logp, double *grad) try {
  if (!valid(m)) return PGP_ERR_ARG;
  *logp = Counts(*m)(q, grad);
  return 0;
} catch (const std::bad_alloc &) {
  return PGP_ERR_MEMORY;
}
int pgp_sample_counts(const pgp_counts *m, const double *start, const double *chol, int warmup, int draws, double target, int max_depth, uint64_t seed, uint32_t chain,
                      double *out, pgp_chain *stats) try {
  if (!valid(m)) return PGP_ERR_ARG;
  Counts c(*m);
  return pgp_nuts(pgp_counts_size(m), counts_logp, &c, start, chol, warmup, draws, target, max_depth, seed, chain, out, stats);
} catch (const std::bad_alloc &) {
  return PGP_ERR_MEMORY;
}

size_t pgp_net_size(size_t layers, const size_t *width) { return Net(layers, width).size(); }
int pgp_net_eval(size_t layers, const size_t *width, const double *p, size_t n, const double *x, double *y) try {
  if (!valid(layers, width, 0)) return PGP_ERR_ARG;
  Net net(layers, width);
  for (size_t a = 0; a < n; a += 1024) {
    const size_t m = std::min<size_t>(1024, n - a);
    std::copy_n(net.forward(p, m, x + a * width[0]), m, y + a);
  }
  return 0;
} catch (const std::bad_alloc &) {
  return PGP_ERR_MEMORY;
}
int pgp_net_loss(size_t layers, const size_t *width, const double *p, int kind, size_t n, const double *x, const double *offset, const double *y, double *loss, double *grad) try {
  if (!valid(layers, width, kind) || !n) return PGP_ERR_ARG;
  Net net(layers, width);
  if (grad) std::fill_n(grad, net.size(), 0.0);
  *loss = 0;
  Vec eta, error;
  for (size_t a = 0; a < n; a += 1024) {
    const size_t m = std::min<size_t>(1024, n - a);
    const double *out = net.forward(p, m, x + a * width[0]);
    eta.assign(out, out + m);
    error.resize(m);
    if (offset) pgm_daxpy(m, 1, offset + a, eta.data());
    *loss += net_loss(kind, m, eta.data(), y + a, error.data());
    if (grad) net.backward(p, m, x + a * width[0], error, grad);
  }
  return 0;
} catch (const std::bad_alloc &) {
  return PGP_ERR_MEMORY;
}
int pgp_net_train(size_t layers, const size_t *width, double *p, const pgp_training *t, size_t n, const double *x, const double *offset, const double *y, size_t held,
                  const double *hx, const double *hoffset, const double *hy, double *history, int *epochs) try {
  if (!valid(layers, width, t->loss) || !n || !t->batch || t->epochs < 1 || !(t->rate > 0) || t->decay < 0 || n > UINT32_MAX) return PGP_ERR_ARG;
  Net net(layers, width);
  const size_t size = net.size(), in = width[0], batch = std::min(t->batch, n);
  Random random(t->seed, 0x7ffffff);
  {  // random start: variance 1 / inputs
    Vec z(size);
    random.normal(z, 0);
    size_t at = 0;
    for (size_t l = 0; l < layers; at += (width[l] + 1) * width[l + 1], ++l) {
      const size_t weights = width[l] * width[l + 1];
      for (size_t i = 0; i < weights; ++i) p[at + i] = z[at + i] * std::sqrt(1.0 / (double)width[l]) * (l + 1 < layers ? 1 : 0.1);
      std::fill_n(p + at + weights, width[l + 1], 0.0);
    }
    double total = 0, exposure = 0;
    for (size_t i = 0; i < n; ++i) total += y[i], exposure += offset && t->loss == PGP_LOSS_COUNT ? std::exp(offset[i]) : 1;
    const double mean = total / exposure;
    p[size - 1] = t->loss == PGP_LOSS_COUNT ? std::log(std::max(mean, 1e-12)) : t->loss == PGP_LOSS_EVENT ? std::log(std::max(mean, 1e-9) / std::max(1 - mean, 1e-9)) : mean;
  }
  Vec grad(size), m1(size, 0), m2(size, 0), best(p, p + size), bx(batch * in), by(batch), bo(batch), eta, error;
  std::vector<uint32_t> order(n);
  std::iota(order.begin(), order.end(), 0u);
  double least = INF;
  int since = 0, epoch = 0;
  uint64_t step = 0;
  const uint64_t steps = (uint64_t)t->epochs * ((n + batch - 1) / batch);
  for (; epoch < t->epochs; ++epoch) {
    for (size_t i = n - 1; i; --i) std::swap(order[i], order[std::min(i, (size_t)(random.uniform() * (double)(i + 1)))]);
    double seen = 0;
    for (size_t a = 0; a < n; a += batch) {
      const size_t m = std::min(batch, n - a);
      for (size_t i = 0; i < m; ++i) {
        const size_t r = order[a + i];
        std::copy_n(x + r * in, in, &bx[i * in]);
        by[i] = y[r];
        bo[i] = offset ? offset[r] : 0;
      }
      const double *out = net.forward(p, m, bx.data());
      eta.assign(out, out + m);
      pgm_daxpy(m, 1, bo.data(), eta.data());
      error.resize(m);
      seen += net_loss(t->loss, m, eta.data(), by.data(), error.data());
      pgm_dscal(m, 1.0 / (double)m, error.data());
      std::fill(grad.begin(), grad.end(), 0.0);
      net.backward(p, m, bx.data(), error, grad.data());
      const double rate = t->rate * 0.5 * (1 + std::cos(3.14159265358979323846 * (double)step / (double)steps));
      const double keep = p[size - 1];
      pgm_dscal(size, 1 - rate * t->decay, p);  // weight decay apart from the gradient (AdamW); not for the level
      p[size - 1] = keep;
      pgm_dadam(size, grad.data(), m1.data(), m2.data(), p, rate, 0.9, 0.999, 1e-8, ++step);
    }
    double check = seen / (double)n;
    if (held) {
      const int code = pgp_net_loss(layers, width, p, t->loss, held, hx, hoffset, hy, &check, nullptr);
      if (code) return code;
      check /= (double)held;
    }
    if (!std::isfinite(check)) return PGP_ERR_FIT;
    if (history) history[2 * epoch] = seen / (double)n, history[2 * epoch + 1] = check;
    if (check < least) least = check, since = 0, std::copy_n(p, size, best.data());
    else if (held && ++since >= t->patience) { ++epoch; break; }
  }
  std::copy(best.begin(), best.end(), p);
  if (epochs) *epochs = epoch;
  return 0;
} catch (const std::bad_alloc &) {
  return PGP_ERR_MEMORY;
}

void pgp_log_gamma(size_t n, const double *x, double *y) { pgm_dlgamma(n, x, y); }
int pgp_hmm(size_t steps, size_t k, size_t lanes, const double *start, const double *move, const double *logdens, double *alpha, double *gamma, double *pairs, double *loglik) {
  if (!steps || !k || k > 8) return PGP_ERR_ARG;
  pgm_dhmm_smooth(steps, k, lanes, start, move, logdens, alpha, gamma, pairs, loglik);
  return 0;
}
int pgp_garch_nll(size_t steps, size_t lanes, const double *x, const double *par, double h0, double *nll, double *grad) {
  if (steps < 2 || !(h0 > 0)) return PGP_ERR_ARG;
  pgm_dgarch_nll(steps, lanes, x, par, h0, nll, grad);
  return 0;
}

int pgp_sde(pgp_sde_fn f, void *ctx, size_t n, size_t steps, size_t inner, double t0, double dt, double jumps, double jump_mean, double jump_sd, uint64_t seed, uint32_t entity,
            uint64_t first, double *path) try {
  if (!f || !n || !inner || !(dt > 0) || !(jumps >= 0) || steps * inner > UINT32_MAX || entity >= 1u << 28) return PGP_ERR_ARG;
  const double h = dt / (double)inner, chance = -std::expm1(-jumps * h);
  Vec y(path, path + n), drift(n), diffusion(n), slope(n), z(n), u(n);
  for (size_t s = 0; s < steps; ++s) {
    for (size_t i = 0; i < inner; ++i) {
      const uint32_t k = (uint32_t)(s * inner + i);
      std::fill(slope.begin(), slope.end(), 0.0);
      if (f(ctx, t0 + h * k, n, y.data(), drift.data(), diffusion.data(), slope.data())) return PGP_ERR_ARG;
      pgm_dnormal(seed, first, n, k, entity, z.data());
      pgm_dmilstein_step(n, h, drift.data(), diffusion.data(), slope.data(), z.data(), y.data());
      if (chance > 0) {
        pgm_duniform(seed, first, n, k, entity | 1u << 28, u.data());
        pgm_dnormal(seed, first, n, k, entity | 2u << 28, z.data());
        pgm_djump_add(n, chance, jump_mean, jump_sd, u.data(), z.data(), y.data());
      }
    }
    std::copy(y.begin(), y.end(), path + (s + 1) * n);
  }
  return 0;
} catch (const std::bad_alloc &) {
  return PGP_ERR_MEMORY;
}
}
