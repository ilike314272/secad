// Time-series and degradation models. Each likelihood is maximized over everything but one parameter in closed form
// (generalized least squares), which leaves a search along a line.
#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <vector>

#include "internal.hpp"

using namespace pgp;

namespace {
constexpr double INF = std::numeric_limits<double>::infinity(), DAY = 6.283185307179586 / 24, LOG_2PI = 1.8378770664093453;

template <class F> int guard(F f) { try { return f(); } catch (const std::bad_alloc &) { return PGP_ERR_MEMORY; } }

// Largest value of f on [lo, hi]: a grid to find the right hill, then golden sections.
template <class F> double maximize(F f, double lo, double hi, int grid) {
  double best = -INF, at = lo;
  const double step = (hi - lo) / grid;
  for (int i = 0; i <= grid; ++i) { const double v = f(lo + step * i); if (v > best) best = v, at = lo + step * i; }
  double a = std::max(lo, at - step), b = std::min(hi, at + step);
  constexpr double R = 0.6180339887498949;
  double c = b - R * (b - a), d = a + R * (b - a), fc = f(c), fd = f(d);
  while (b - a > 1e-7 * (1 + std::fabs(a))) {
    if (fc > fd) { b = d; d = c; fd = fc; c = b - R * (b - a); fc = f(c); }
    else { a = c; c = d; fc = fd; d = a + R * (b - a); fd = f(d); }
  }
  const double mid = (a + b) / 2;
  return f(mid) >= best ? mid : at;
}

// Weighted least squares from independent rows: variance is each row's, up to the common factor sigma2.
struct Squares {
  size_t k, rows = 0;
  std::vector<double> a, b, x, cov;  // a: normal matrix
  double yy = 0, logs = 0, sigma2 = 0;
  explicit Squares(size_t k_) : k(k_), a(k_ * k_), b(k_), x(k_) {}
  void add(const double *row, double y, double variance) {
    const double w = 1 / variance;
    for (size_t i = 0; i < k; ++i) { b[i] += w * row[i] * y; for (size_t j = 0; j <= i; ++j) a[i * k + j] += w * row[i] * row[j]; }
    yy += w * y * y;
    logs += std::log(variance);
    ++rows;
  }
  bool solve() {
    for (size_t i = 0; i < k; ++i) for (size_t j = 0; j < i; ++j) a[j * k + i] = a[i * k + j];
    cov = a;
    for (size_t i = 0; i < k; ++i) if (!(cov[i * k + i] > 0)) return false;
    if (k && !invert(k, cov)) return false;
    double left = yy;
    for (size_t i = 0; i < k; ++i) { x[i] = 0; for (size_t j = 0; j < k; ++j) x[i] += cov[i * k + j] * b[j]; left -= x[i] * b[i]; }
    sigma2 = std::max(left, 1e-14 * yy) / (double)rows;
    return sigma2 > 0;
  }
  double loglik() const { return -0.5 * ((double)rows * (std::log(sigma2) + 1 + LOG_2PI) + logs); }
  double error(size_t i) const { return std::sqrt(sigma2 * cov[i * k + i]); }
};
}  // namespace

extern "C" {

int pgp_fit_series(size_t n, const double *hours, const double *x, int cycle, pgp_series *s, double error[5], double *loglik) {
  return guard([&]() -> int {
    std::vector<double> t, y;
    double step = INF;
    for (size_t i = 0; i < n; ++i) {
      if (!std::isfinite(hours[i])) return PGP_ERR_ARG;
      if (!std::isfinite(x[i])) continue;
      if (!t.empty()) { if (!(hours[i] > t.back())) return PGP_ERR_ARG; step = std::min(step, hours[i] - t.back()); }
      t.push_back(hours[i]);
      y.push_back(x[i]);
    }
    const size_t m = t.size(), k = cycle ? 3 : 1;
    if (m < 8) return PGP_ERR_ARG;
    std::vector<double> c(m), z(m), keep(m, 0);
    for (size_t i = 0; i < m; ++i) z[i] = DAY * t[i];
    pgm_dsincos(m, z.data(), z.data(), c.data());
    const auto fit = [&](double log_tau, Squares &q) {
      const double rate = std::exp(-log_tau);
      for (size_t i = 1; i < m; ++i) keep[i] = -(t[i] - t[i - 1]) * rate;
      pgm_dexp(m, keep.data(), keep.data());
      keep[0] = 0;
      for (size_t i = 0; i < m; ++i) {
        const double b = keep[i], p = i ? b : 0;
        const size_t j = i ? i - 1 : 0;
        const double row[3] = {1 - p, c[i] - p * c[j], z[i] - p * z[j]};
        q.add(row, y[i] - p * y[j], (1 - b) * (1 + b));
      }
      return q.solve();
    };
    const auto value = [&](double v) { Squares q(k); return fit(v, q) ? q.loglik() : -INF; };
    const double lo = std::log(step / 40), hi = std::log(20 * (t.back() - t.front()));
    const double at = maximize(value, lo, hi, 40);
    Squares q(k);
    if (!fit(at, q)) return PGP_ERR_FIT;
    const double best = q.loglik(), a = cycle ? q.x[1] : 0, b = cycle ? q.x[2] : 0, swing = std::hypot(a, b);
    const bool memory = best - value(lo) > 1e-6;  // otherwise the values are independent
    s->mean = q.x[0];
    s->swing = swing;
    s->peak = swing > 0 ? std::fmod(std::atan2(b, a) / DAY + 24, 24) : 0;
    s->sigma = std::sqrt(q.sigma2);
    s->reversion = memory ? std::exp(at) : 0;
    if (loglik) *loglik = best;
    if (error) {
      const double h = 0.05, bend = -(value(at + h) - 2 * best + value(at - h)) / (h * h), spread = bend > 1e-9 ? 1 / std::sqrt(bend) : 0;
      error[0] = q.error(0);
      error[1] = error[2] = 0;
      if (cycle && swing > 0) {
        const double vaa = q.sigma2 * q.cov[4], vbb = q.sigma2 * q.cov[8], vab = q.sigma2 * q.cov[5], u = a / swing, w = b / swing;
        error[1] = std::sqrt(u * u * vaa + 2 * u * w * vab + w * w * vbb);
        error[2] = std::sqrt(std::max(0.0, w * w * vaa - 2 * u * w * vab + u * u * vbb)) / swing / DAY;
      }
      // How far sigma moves along the likelihood's ridge when the reversion does, plus its own error.
      Squares up(k), down(k);
      const double slope = memory && fit(at + h, up) && fit(at - h, down) ? (std::log(up.sigma2) - std::log(down.sigma2)) / (4 * h) : 0;
      error[3] = s->sigma * std::sqrt(0.5 / (double)m + slope * slope * spread * spread);
      error[4] = memory ? s->reversion * spread : 0;
    }
    return 0;
  });
}

int pgp_fit_wear(size_t n, const double *t, const double *y, const int32_t *segment, size_t k, const double *covariates,
                 double ratio, pgp_wear *w, double *effects, double *error) {
  return guard([&]() -> int {
    const size_t cols = k + 1;
    std::vector<size_t> last;  // reading i + 1 of each difference
    double shortest = INF, longest = 0;
    for (size_t i = 0; i < n; ++i) if (!std::isfinite(t[i]) || !std::isfinite(y[i])) return PGP_ERR_ARG;
    for (size_t i = 1; i < n; ++i) {
      if (segment[i] != segment[i - 1]) continue;
      const double dt = t[i] - t[i - 1];
      if (!(dt > 0)) return PGP_ERR_ARG;
      shortest = std::min(shortest, dt);
      longest = std::max(longest, dt);
      last.push_back(i);
    }
    if (last.size() < cols + 2) return PGP_ERR_ARG;
    // Neighbouring differences share a reading: their covariance over sigma^2 is dt + 2 r on the diagonal and -r beside it.
    const auto fit = [&](double r, Squares &q) {
      std::vector<double> row(cols), before(cols);
      double var = 0, left = 0;
      for (size_t d = 0; d < last.size(); ++d) {
        const size_t i = last[d];
        const bool joined = d && last[d - 1] == i - 1;
        const double l = joined ? -r / var : 0, dt = t[i] - t[i - 1];
        row[0] = dt - l * before[0];
        for (size_t c = 0; c < k; ++c) row[c + 1] = covariates[c * n + i] - covariates[c * n + i - 1] - l * before[c + 1];
        const double v = y[i] - y[i - 1] - l * left;
        var = dt + 2 * r + l * r;
        q.add(row.data(), v, var);
        before = row;
        left = v;
      }
      return q.solve();
    };
    const auto value = [&](double r) { Squares q(cols); return fit(r, q) ? q.loglik() : -INF; };
    double r = ratio;
    if (!(r >= 0)) {
      const double at = std::exp(maximize([&](double v) { return value(std::exp(v)); }, std::log(shortest * 1e-5), std::log(longest * 1e5), 60));
      r = value(0) >= value(at) - 1e-9 ? 0 : at;
    }
    Squares q(cols);
    if (!fit(r, q)) return PGP_ERR_FIT;
    // Least squares divides by the number of differences; correct for the coefficients fitted.
    q.sigma2 *= (double)q.rows / (double)(q.rows - cols);
    *w = {q.x[0], std::sqrt(q.sigma2), std::sqrt(q.sigma2 * r), r, value(r), q.rows};
    for (size_t c = 0; c < k; ++c) effects[c] = q.x[c + 1];
    if (error) for (size_t c = 0; c < cols; ++c) error[c] = q.error(c);
    return 0;
  });
}

int pgp_fit_gamma_process(size_t n, const double *days, const double *increment, double *drift, double *sigma, double *loglik) {
  return guard([&]() -> int {
    if (n < 3) return PGP_ERR_ARG;
    double time = 0, total = 0;
    std::vector<double> logs(n), shape(n), g(n);
    for (size_t i = 0; i < n; ++i) { if (!(days[i] > 0) || !(increment[i] > 0)) return PGP_ERR_ARG; time += days[i]; total += increment[i]; }
    pgm_dlog(n, increment, logs.data());
    const auto value = [&](double log_rate) {  // shape grows by exp(log_rate) per day
      const double a = std::exp(log_rate), scale = total / (a * time);
      for (size_t i = 0; i < n; ++i) shape[i] = a * days[i];
      pgm_dlgamma(n, shape.data(), g.data());
      return pgm_ddot(n, shape.data(), logs.data()) - pgm_dsum(n, logs.data()) - total / scale - a * time * std::log(scale) - pgm_dsum(n, g.data());
    };
    const double mean = time / (double)n, at = maximize(value, std::log(1e-4 / mean), std::log(1e6 / mean), 60), a = std::exp(at);
    *drift = total / time;
    *sigma = std::sqrt(*drift * *drift / a);
    if (loglik) *loglik = value(at);
    return 0;
  });
}

int pgp_first_passage(int gamma, double level, double drift, double sigma, double drift_error, size_t n, const double *t, double *p) {
  if (!(sigma >= 0) || !(drift_error >= 0) || (gamma && !(drift > 0))) return PGP_ERR_ARG;
  const auto passed = [&](double rate, double time) {  // with this drift exactly
    if (level <= 0) return 1.0;
    if (!(time > 0)) return 0.0;
    if (gamma) {
      if (!(rate > 0)) return 0.0;
      if (sigma == 0) return rate * time >= level ? 1.0 : 0.0;
      double below, above;
      const double shape = drift * drift / (sigma * sigma);
      pgp_gamma_pq(shape * time, level * shape / rate, &below, &above);
      return above;
    }
    if (sigma == 0) return rate * time >= level ? 1.0 : 0.0;
    const double s = sigma * std::sqrt(time), z[2] = {(rate * time - level) / s, -(rate * time + level) / s};
    double c[2];
    pgm_dnorm_cdf(2, z, c);
    const double reflect = 2 * rate * level / (sigma * sigma);
    // exp(reflect) can overflow while the normal tail is tiny, so use the tail's expansion there.
    const double x = -z[1], tail = x > 30 ? std::exp(reflect - x * x / 2) / (x * 2.5066282746310002) * (1 - 1 / (x * x)) : std::exp(reflect) * c[1];
    return std::min(1.0, c[0] + tail);
  };
  constexpr int NODES = 64;  // midpoints in probability, so that both tails of the drift count
  double score[NODES];
  for (int j = 0; j < NODES; ++j) score[j] = (j + 0.5) / NODES;
  pgm_dnorm_ppf(NODES, score, score);
  for (size_t i = 0; i < n; ++i) {
    if (drift_error == 0) { p[i] = passed(drift, t[i]); continue; }
    p[i] = 0;
    for (double z : score) p[i] += passed(drift + drift_error * z, t[i]) / NODES;
  }
  return 0;
}
}
