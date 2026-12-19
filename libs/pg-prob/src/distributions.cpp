// Distribution functions, quantiles and maximum likelihood.
#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <vector>

#include "internal.hpp"

using namespace pgp;

namespace {
constexpr double INF = std::numeric_limits<double>::infinity(), LOG_2PI = 1.8378770664093453;
constexpr size_t BLOCK = 256;
bool flat(double xi) { return std::fabs(xi) < 1e-9; }

// Solve tail(y) = target for a tail probability that falls as y rises, by Newton's method on its logarithm inside a bracket.
// f(y, &slope) returns the tail and minus its derivative.
template <class F> double solve_tail(F f, double target, double lo, double hi, double y) {
  const double want = std::log(target);
  for (int i = 0; i < 200 && hi - lo > 1e-15 * (1 + std::fabs(lo)); ++i) {
    if (!(y > lo && y < hi)) y = (lo + hi) / 2;
    double slope;
    const double t = f(y, &slope), off = std::log(t) - want;
    if (off > 0) lo = y; else hi = y;
    const double step = slope > 0 && t > 0 ? off * t / slope : 0;
    if (off == 0 || (step != 0 && std::fabs(step) < 1e-15 * (1 + std::fabs(y)))) return y;
    y = step != 0 ? y + step : (lo + hi) / 2;
  }
  return (lo + hi) / 2;
}

// x with P(a, x) = p and Q(a, x) = q. Works on log x, since small shapes put most of the mass near 0.
double gamma_inverse(double a, double p, double q) {
  if (p <= 0) return 0;
  if (q <= 0) return INF;
  const double z = normal_quantile(p, q), w = 1 - 1 / (9 * a) + z / (3 * std::sqrt(a));
  const double guess = a > 0.5 && w > 0.1 ? std::log(a) + 3 * std::log(w) : std::min(std::log(a + 10), (std::log(p) + std::lgamma(a + 1)) / a);
  const auto density = [&](double y) { return std::exp(a * y - std::exp(y) - std::lgamma(a)); };  // by log x
  if (guess < -700) return std::exp(guess);  // only the first term of the series matters
  double y;
  if (q <= p) y = solve_tail([&](double v, double *s) { double l, u; pgp_gamma_pq(a, std::exp(v), &l, &u); *s = density(v); return u; }, q, -745, 745, guess);
  else y = -solve_tail([&](double v, double *s) { double l, u; pgp_gamma_pq(a, std::exp(-v), &l, &u); *s = density(-v); return l; }, p, -745, 745, -guess);
  return std::exp(y);
}

double student_above(double v, double t) {  // t >= 0
  return pgp_beta_inc(v / 2, 0.5, v / (v + t * t)) / 2;
}
double student_inverse(double v, double tail) {  // positive value with this much above it, tail <= 1/2
  if (tail >= 0.5) return 0;
  if (tail <= 0) return INF;
  const double c = std::lgamma((v + 1) / 2) - std::lgamma(v / 2) - std::log(v * 3.14159265358979323846) / 2;
  const double z = normal_quantile(1 - tail, tail);
  return std::exp(solve_tail([&](double y, double *s) { const double t = std::exp(y); *s = t * std::exp(c - (v + 1) / 2 * std::log1p(t * t / v)); return student_above(v, t); },
                             tail, -700, 350, std::log(z)));
}

// The value with probability p below and q above; both are given so that neither tail loses accuracy.
double value_at(const pgp_dist &d, double p, double q) {
  const double cum = p < 0.5 ? -std::log(p) : -std::log1p(-q), hazard = q < 0.5 ? -std::log(q) : -std::log1p(-p);  // -log F, -log(1 - F)
  switch (d.family) {
    case PGP_NORMAL: return d.location + d.scale * normal_quantile(p, q);
    case PGP_LOGNORMAL: return d.location + d.scale * std::exp(d.shape * normal_quantile(p, q));
    case PGP_WEIBULL: return d.location + d.scale * std::pow(hazard, 1 / d.shape);
    case PGP_GAMMA: return d.location + d.scale * gamma_inverse(d.shape, p, q);
    case PGP_GUMBEL: return d.location - d.scale * std::log(cum);
    case PGP_GEV: return d.location + d.scale * (flat(d.shape) ? -std::log(cum) : std::expm1(-d.shape * std::log(cum)) / d.shape);
    case PGP_GPD: return d.location + d.scale * (flat(d.shape) ? hazard : std::expm1(d.shape * hazard) / d.shape);
    default: return p < 0.5 ? d.location - d.scale * student_inverse(d.shape, p) : d.location + d.scale * student_inverse(d.shape, q);
  }
}

int free_parameters(int family, bool at[3]) {
  at[0] = family == PGP_NORMAL || family == PGP_GUMBEL || family == PGP_GEV || family == PGP_STUDENT;
  at[1] = true;
  at[2] = family != PGP_NORMAL && family != PGP_GUMBEL;
  return at[0] + at[1] + at[2];
}

// Nelder and Mead's simplex search, restarted until it stops improving.
template <class F> std::vector<double> minimize(F f, std::vector<double> x, double size) {
  const size_t n = x.size();
  double best = f(x);
  for (int start = 0; start < 20; ++start) {
    std::vector<std::vector<double>> s(n + 1, x);
    std::vector<double> v(n + 1, best);
    for (size_t i = 0; i < n; ++i) s[i + 1][i] += size, v[i + 1] = f(s[i + 1]);
    for (int it = 0; it < 400; ++it) {
      std::vector<size_t> o(n + 1);
      for (size_t i = 0; i <= n; ++i) o[i] = i;
      std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return v[a] < v[b]; });
      const size_t low = o[0], high = o[n];
      double width = 0;
      for (size_t i = 0; i < n; ++i) for (size_t j = 0; j <= n; ++j) width = std::max(width, std::fabs(s[j][i] - s[low][i]));
      if (width < 1e-7 || (std::isfinite(v[high]) && v[high] - v[low] < 1e-11 * (1 + std::fabs(v[low])))) break;
      std::vector<double> mid(n, 0);
      for (size_t j = 0; j < n; ++j) for (size_t i = 0; i < n; ++i) mid[i] += s[o[j]][i] / (double)n;
      const auto along = [&](double k) { std::vector<double> y(n); for (size_t i = 0; i < n; ++i) y[i] = mid[i] + k * (s[high][i] - mid[i]); return y; };
      std::vector<double> y = along(-1);
      double w = f(y);
      if (w < v[low]) {
        std::vector<double> far = along(-2);
        const double u = f(far);
        if (u < w) y.swap(far), w = u;
      } else if (w >= v[o[n - 1]]) {
        y = along(w < v[high] ? -0.5 : 0.5);
        w = f(y);
        if (w >= v[high]) {
          for (size_t j = 1; j <= n; ++j) { for (size_t i = 0; i < n; ++i) s[o[j]][i] = (s[o[j]][i] + s[low][i]) / 2; v[o[j]] = f(s[o[j]]); }
          continue;
        }
      }
      s[high] = y;
      v[high] = w;
    }
    const size_t low = (size_t)(std::min_element(v.begin(), v.end()) - v.begin());
    const double gain = best - v[low];
    x = s[low];
    best = v[low];
    size = 0.05;
    if (start && !(gain > 1e-9 * (1 + std::fabs(best)))) break;
  }
  return x;
}
}  // namespace

namespace pgp {
double normal_quantile(double p, double q) {
  double z;
  const double tail = std::min(p, q);
  if (tail <= 0) return p < q ? -INF : INF;
  pgm_dnorm_ppf(1, &tail, &z);
  return p < q ? z : -z;
}
bool invert(size_t n, std::vector<double> &a) {  // a symmetric positive definite matrix
  if (pgm_dpotrf(n, a.data(), n)) return false;
  std::vector<double> x(n * n, 0);
  for (size_t i = 0; i < n; ++i) x[i * n + i] = 1;
  pgm_dpotrs(n, n, a.data(), n, x.data(), n);
  a = x;
  return true;
}
}  // namespace pgp

extern "C" {

void pgp_gamma_pq(double a, double x, double *p, double *q) {
  if (!(x > 0)) { *p = 0; *q = 1; return; }
  if (std::isinf(x)) { *p = 1; *q = 0; return; }
  const double front = std::exp(a * std::log(x) - x - std::lgamma(a));
  if (x < a + 1) {  // series
    double term = 1 / a, sum = term;
    for (double k = a + 1; std::fabs(term) > 1e-17 * sum; ++k) term *= x / k, sum += term;
    *p = std::min(1.0, sum * front);
    *q = 1 - *p;
  } else {          // continued fraction, by Lentz's method
    double b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (int i = 1; i < 100000; ++i) {
      const double an = -i * (i - a);
      b += 2;
      d = an * d + b; if (std::fabs(d) < 1e-300) d = 1e-300;
      c = b + an / c; if (std::fabs(c) < 1e-300) c = 1e-300;
      d = 1 / d;
      const double step = d * c;
      h *= step;
      if (std::fabs(step - 1) < 1e-16) break;
    }
    *q = std::min(1.0, h * front);
    *p = 1 - *q;
  }
}

double pgp_beta_inc(double a, double b, double x) {
  if (!(x > 0)) return 0;
  if (x >= 1) return 1;
  if (x > (a + 1) / (a + b + 2)) return 1 - pgp_beta_inc(b, a, 1 - x);
  const double front = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + a * std::log(x) + b * std::log1p(-x)) / a;
  double c = 1, d = 1 - (a + b) * x / (a + 1), h;
  if (std::fabs(d) < 1e-300) d = 1e-300;
  h = d = 1 / d;
  for (int m = 1; m < 100000; ++m) {
    double step = 1;
    for (int odd = 0; odd < 2; ++odd) {
      const double e = odd ? -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1)) : m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m));
      d = 1 + e * d; if (std::fabs(d) < 1e-300) d = 1e-300;
      c = 1 + e / c; if (std::fabs(c) < 1e-300) c = 1e-300;
      d = 1 / d;
      step = d * c;
      h *= step;
    }
    if (std::fabs(step - 1) < 1e-16) break;
  }
  return std::min(1.0, front * h);
}

int pgp_binomial_interval(double k, double n, double confidence, double *low, double *high) {
  if (!(n > 0) || !(k >= 0) || k > n || !(confidence > 0 && confidence < 1)) return PGP_ERR_ARG;
  const double tail = (1 - confidence) / 2;
  // P(at least k of n) rises with the probability x as I_x(k, n - k + 1).
  const auto solve = [&](double a, double b, double want) {
    double lo = 0, hi = 1;
    for (int i = 0; i < 200 && hi - lo > 1e-16 * hi; ++i) { const double x = (lo + hi) / 2; (pgp_beta_inc(a, b, x) < want ? lo : hi) = x; }
    return (lo + hi) / 2;
  };
  *low = k > 0 ? solve(k, n - k + 1, tail) : 0;
  *high = k < n ? solve(k + 1, n - k, 1 - tail) : 1;
  return 0;
}

void pgp_count(size_t n, const double *fail, double *p) {
  p[0] = 1;
  for (size_t i = 0; i < n; ++i) {
    p[i + 1] = fail[i] * p[i];
    for (size_t k = i; k > 0; --k) p[k] = p[k] * (1 - fail[i]) + p[k - 1] * fail[i];
    p[0] *= 1 - fail[i];
  }
}

int pgp_valid(const pgp_dist *d) {
  if (d->family < 0 || d->family >= PGP_FAMILIES || !std::isfinite(d->location) || !(d->scale > 0) || !std::isfinite(d->scale)) return 0;
  if (d->family == PGP_NORMAL || d->family == PGP_GUMBEL) return 1;
  if (d->family == PGP_GEV || d->family == PGP_GPD) return std::fabs(d->shape) <= 5;
  return d->shape >= 1e-3 && d->shape <= 1e6;
}

void pgp_from_normal(const pgp_dist *d, size_t n, const double *z, double *x) {
  double p[BLOCK], q[BLOCK], m[BLOCK];
  for (size_t i = 0; i < n; i += BLOCK) {
    const size_t k = std::min(BLOCK, n - i);
    for (size_t j = 0; j < k; ++j) m[j] = -z[i + j];
    pgm_dnorm_cdf(k, z + i, p);
    pgm_dnorm_cdf(k, m, q);
    for (size_t j = 0; j < k; ++j) x[i + j] = d->family == PGP_NORMAL ? d->location - d->scale * m[j] : d->family == PGP_LOGNORMAL ? d->location + d->scale * std::exp(-d->shape * m[j]) : value_at(*d, p[j], q[j]);
  }
}

void pgp_quantile(const pgp_dist *d, size_t n, const double *p, double *x) { for (size_t i = 0; i < n; ++i) x[i] = value_at(*d, p[i], 1 - p[i]); }

void pgp_cdf(const pgp_dist *d, size_t n, const double *x, double *below, double *above) {
  for (size_t i = 0; i < n; ++i) {
    const double z = (x[i] - d->location) / d->scale, k = d->shape;
    double p = 0, q = 1;
    const auto from_hazard = [&](double h) { p = -std::expm1(-h); q = std::exp(-h); };  // h = -log(1 - F)
    const auto from_cumulative = [&](double h) { p = std::exp(-h); q = -std::expm1(-h); };  // h = -log F
    const auto from_score = [&](double s) { const double both[2] = {s, -s}; double r[2]; pgm_dnorm_cdf(2, both, r); p = r[0]; q = r[1]; };
    switch (d->family) {
      case PGP_NORMAL: from_score(z); break;
      case PGP_LOGNORMAL: if (z > 0) from_score(std::log(z) / k); break;
      case PGP_WEIBULL: if (z > 0) from_hazard(std::pow(z, k)); break;
      case PGP_GAMMA: pgp_gamma_pq(k, z, &p, &q); break;
      case PGP_GUMBEL: from_cumulative(std::exp(-z)); break;
      case PGP_GEV: if (flat(k)) from_cumulative(std::exp(-z)); else if (1 + k * z > 0) from_cumulative(std::exp(-std::log1p(k * z) / k)); else if (k < 0) p = 1, q = 0; break;
      case PGP_GPD: if (z > 0) { if (flat(k)) from_hazard(z); else if (1 + k * z > 0) from_hazard(std::log1p(k * z) / k); else p = 1, q = 0; } break;
      default: { const double t = student_above(k, std::fabs(z)); p = z > 0 ? 1 - t : t; q = z > 0 ? t : 1 - t; }
    }
    if (x[i] != x[i]) p = q = x[i];
    if (below) below[i] = p;
    if (above) above[i] = q;
  }
}

void pgp_logpdf(const pgp_dist *d, size_t n, const double *x, double *out) {
  const double k = d->shape, scale = std::log(d->scale);
  double z[BLOCK], l[BLOCK], e[BLOCK];
  for (size_t i = 0; i < n; i += BLOCK) {
    const size_t m = std::min(BLOCK, n - i);
    double *o = out + i;
    for (size_t j = 0; j < m; ++j) z[j] = (x[i + j] - d->location) / d->scale;
    const bool curved = (d->family == PGP_GEV || d->family == PGP_GPD) && !flat(k);
    switch (d->family) {
      case PGP_NORMAL: for (size_t j = 0; j < m; ++j) o[j] = -z[j] * z[j] / 2 - scale - LOG_2PI / 2; break;
      case PGP_LOGNORMAL:
        pgm_dlog(m, z, l);
        for (size_t j = 0; j < m; ++j) o[j] = z[j] > 0 ? -l[j] * l[j] / (2 * k * k) - l[j] - scale - std::log(k) - LOG_2PI / 2 : -INF;
        break;
      case PGP_WEIBULL:
        pgm_dlog(m, z, l);
        for (size_t j = 0; j < m; ++j) e[j] = k * l[j];
        pgm_dexp(m, e, e);
        for (size_t j = 0; j < m; ++j) o[j] = z[j] > 0 ? std::log(k) - scale + (k - 1) * l[j] - e[j] : -INF;
        break;
      case PGP_GAMMA:
        pgm_dlog(m, z, l);
        for (size_t j = 0; j < m; ++j) o[j] = z[j] > 0 ? (k - 1) * l[j] - z[j] - scale - std::lgamma(k) : -INF;
        break;
      case PGP_STUDENT: {
        const double c = std::lgamma((k + 1) / 2) - std::lgamma(k / 2) - std::log(k * 3.14159265358979323846) / 2 - scale;
        for (size_t j = 0; j < m; ++j) l[j] = z[j] * z[j] / k;
        pgm_dlog1p(m, l, l);
        for (size_t j = 0; j < m; ++j) o[j] = c - (k + 1) / 2 * l[j];
        break;
      }
      default:
        for (size_t j = 0; j < m; ++j) l[j] = curved ? k * z[j] : z[j];
        if (curved) { pgm_dlog1p(m, l, l); for (size_t j = 0; j < m; ++j) l[j] = 1 + k * z[j] > 0 ? l[j] / k : INF; }
        if (d->family == PGP_GPD) {  // l = -log(1 - F)
          for (size_t j = 0; j < m; ++j) o[j] = z[j] >= 0 && l[j] < INF ? -(1 + (curved ? k : 0)) * l[j] - scale : -INF;
        } else {                     // l = -log(-log F)
          for (size_t j = 0; j < m; ++j) e[j] = -l[j];
          pgm_dexp(m, e, e);
          for (size_t j = 0; j < m; ++j) o[j] = l[j] < INF ? -(1 + (curved ? k : 0)) * l[j] - e[j] - scale : -INF;
        }
    }
  }
}

int pgp_fit(pgp_dist *d, size_t n, const double *x, double error[3], double *loglik) {
  try {
    bool at[3];
    if (d->family < 0 || d->family >= PGP_FAMILIES || n < 5) return PGP_ERR_ARG;
    const int free = free_parameters(d->family, at);
    std::vector<double> v(x, x + n), density(n);
    for (double y : v) if (!std::isfinite(y)) return PGP_ERR_ARG;
    if (!at[0]) {
      double least = INF;
      for (double y : v) if (y > d->location) least = std::min(least, y - d->location);
      if (least == INF) return PGP_ERR_FIT;
      for (double &y : v) if (!(y > d->location)) y = d->location + least / 2;
    } else {
      d->location = 0;
    }
    // Moments for the first guess, on the logarithm where that is the natural scale.
    const auto moments = [&](auto f, double &mean, double &sd) {
      double s = 0, s2 = 0;
      for (double y : v) s += f(y);
      mean = s / (double)n;
      for (double y : v) s2 += (f(y) - mean) * (f(y) - mean);
      sd = std::sqrt(s2 / (double)n);
    };
    double mean, sd, log_mean = 0, log_sd = 1;
    const double origin = d->location;
    moments([&](double y) { return y - origin; }, mean, sd);
    if (!(sd > 1e-12 * (std::fabs(mean) + 1e-300))) return PGP_ERR_FIT;  // all values equal
    if (!at[0]) moments([&](double y) { return std::log(y - origin); }, log_mean, log_sd);
    double location = origin, scale = sd, shape = 0;
    bool log_shape = true;
    switch (d->family) {
      case PGP_NORMAL: location = mean; break;
      case PGP_LOGNORMAL: scale = std::exp(log_mean); shape = log_sd; break;
      case PGP_WEIBULL: shape = std::min(100.0, 1.2825 / log_sd); scale = std::exp(log_mean + 0.5772 / shape); break;
      case PGP_GAMMA: shape = std::min(1e5, std::max(0.01, mean * mean / (sd * sd))); scale = mean / shape; break;
      case PGP_GUMBEL: scale = sd * 0.7797; location = mean - 0.5772 * scale; break;
      case PGP_GEV: scale = sd * 0.7797; location = mean - 0.5772 * scale; shape = 0.05; log_shape = false; break;
      case PGP_GPD: scale = mean; shape = 0.05; log_shape = false; break;
      default: location = mean; scale = sd * 0.8; shape = 6;
    }
    // Search in coordinates of order 1: location by standard deviations, scale (and positive shapes) by logarithms.
    const double unit = scale;
    const auto parameters = [&](const std::vector<double> &u) {
      pgp_dist t{d->family, location, 0, 0};
      size_t i = 0;
      if (at[0]) t.location = location + unit * u[i++];
      t.scale = unit * std::exp(u[i++]);
      if (at[2]) t.shape = log_shape ? shape * std::exp(u[i]) : shape + u[i];
      return t;
    };
    const auto cost = [&](const std::vector<double> &u) {
      const pgp_dist t = parameters(u);
      if (!pgp_valid(&t) || (t.family == PGP_STUDENT && t.shape > 1e3) || ((t.family == PGP_GEV || t.family == PGP_GPD) && t.shape < -1)) return INF;  // below -1 the likelihood has no maximum
      pgp_logpdf(&t, n, v.data(), density.data());
      const double s = pgm_dsum(n, density.data());
      return std::isfinite(s) ? -s : INF;
    };
    std::vector<double> u((size_t)free, 0.0);
    if (!std::isfinite(cost(u)) && at[2] && !log_shape) u.back() = -shape + 0.3;  // heavier tail: no upper end
    if (d->family != PGP_NORMAL && d->family != PGP_LOGNORMAL) u = minimize(cost, u, 0.2);
    const double best = cost(u);
    if (!std::isfinite(best)) return PGP_ERR_FIT;
    *d = parameters(u);
    if (loglik) *loglik = -best;
    if (error) {
      error[0] = error[1] = error[2] = 0;
      const size_t m = u.size();
      std::vector<double> h(m * m);
      const double s = 1e-3;
      const auto shifted = [&](size_t i, double a, size_t j, double b) { std::vector<double> w(u); w[i] += a; w[j] += b; return cost(w); };
      for (size_t i = 0; i < m; ++i)
        for (size_t j = 0; j <= i; ++j)
          h[i * m + j] = h[j * m + i] = (shifted(i, s, j, s) - shifted(i, s, j, -s) - shifted(i, -s, j, s) + shifted(i, -s, j, -s)) / (4 * s * s);
      if (invert(m, h)) {
        size_t i = 0;
        const auto sd_of = [&] { const double q = std::sqrt(h[i * m + i]); ++i; return q; };
        if (at[0]) error[0] = unit * sd_of();
        error[1] = d->scale * sd_of();
        if (at[2]) error[2] = (log_shape ? d->shape : 1) * sd_of();
      }
    }
    return 0;
  } catch (const std::bad_alloc &) {
    return PGP_ERR_MEMORY;
  }
}

void pgp_distance(const pgp_dist *d, size_t n, const double *sorted, double *ks, double *ad) {
  double worst = 0, sum = 0;
  for (size_t i = 0; i < n; ++i) {
    double p, q, p2, q2;
    pgp_cdf(d, 1, &sorted[i], &p, &q);
    pgp_cdf(d, 1, &sorted[n - 1 - i], &p2, &q2);
    worst = std::max({worst, p - (double)i / (double)n, (double)(i + 1) / (double)n - p});
    sum += (2 * (double)i + 1) * (std::log(std::max(p, 1e-300)) + std::log(std::max(q2, 1e-300)));
  }
  *ks = worst;
  *ad = -(double)n - sum / (double)n;
}
}
