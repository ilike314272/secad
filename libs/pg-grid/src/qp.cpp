// Primal-dual interior point method with Mehrotra's predictor and corrector, for bounded variables.
#include <algorithm>
#include <cmath>
#include <new>

#include "pggrid/pggrid.h"
#include "sparse.hpp"

using namespace pgg;

// A small regularization of both diagonal blocks lets every pivot stay on the diagonal, which keeps the factors
// sparse (a 2,000-bus dispatch is 1,000 times faster than with ordinary pivoting). Refinement and the outer
// iteration remove its effect.
static constexpr double REG = 1e-7, PREFER = 1e-7;

static int minimize(size_t n, size_t m, const double *q, const double *c0, const int64_t *ptr, const int32_t *col, const double *val,
                    const double *b0, const double *lo0, const double *hi0, double *x_out, double *price) {
  for (size_t j = 0; j < n; ++j) if (!(lo0[j] <= hi0[j]) || !(q[j] >= 0) || !std::isfinite(c0[j])) return PGG_ERR_ARG;
  for (int64_t k = 0; k < ptr[m]; ++k) if (col[k] < 0 || (size_t)col[k] >= n) return PGG_ERR_ARG;
  // Scale rows to size 1, and the right-hand side and cost to about 1.
  Vec row(m, 0), b(m), c(c0, c0 + n), lo(lo0, lo0 + n), hi(hi0, hi0 + n), a(val, val + ptr[m]), q2(n), x(n), y(m, 0), zl(n, 0), zu(n, 0);
  double sx = 1, sc = 1;
  for (size_t i = 0; i < m; ++i) {
    for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) row[i] = std::max(row[i], std::fabs(val[k]));
    row[i] = row[i] > 0 ? 1 / row[i] : 1;
    for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) a[(size_t)k] *= row[i];
    b[i] = b0[i] * row[i];
    sx = std::max(sx, std::fabs(b[i]));
  }
  for (size_t j = 0; j < n; ++j) sc = std::max({sc, std::fabs(c[j]), q[j] * sx});
  for (double &v : b) v /= sx;
  std::vector<uint8_t> fixed(n), has_lo(n), has_hi(n);
  size_t bounds = 0;
  for (size_t j = 0; j < n; ++j) {
    lo[j] /= sx; hi[j] /= sx; c[j] /= sc; q2[j] = q[j] * sx / sc;
    fixed[j] = hi[j] - lo[j] < 1e-12;
    has_lo[j] = !fixed[j] && std::isfinite(lo[j]);
    has_hi[j] = !fixed[j] && std::isfinite(hi[j]);
    const double room = has_lo[j] && has_hi[j] ? std::min(1.0, (hi[j] - lo[j]) / 2) : 1;
    x[j] = fixed[j] ? lo[j] : has_lo[j] ? lo[j] + room : has_hi[j] ? hi[j] - room : 0;
    zl[j] = has_lo[j]; zu[j] = has_hi[j];
    bounds += (size_t)has_lo[j] + (size_t)has_hi[j];
  }
  for (size_t i = 0; i < m; ++i)
    for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k)
      if (fixed[(size_t)col[k]]) b[i] -= a[(size_t)k] * x[(size_t)col[k]], a[(size_t)k] = 0;

  // Quasi-definite system [-D A'; A REG] [dx; dy], which can be factored in any order.
  Csr kkt;
  kkt.rows = n + m;
  kkt.ptr.assign(n + m + 1, 0);
  for (size_t j = 0; j < n; ++j) kkt.ptr[j + 1] = 1;
  for (int64_t k = 0; k < ptr[m]; ++k) ++kkt.ptr[(size_t)col[k] + 1];
  for (size_t i = 0; i < m; ++i) kkt.ptr[n + i + 1] = ptr[i + 1] - ptr[i] + 1;
  for (size_t i = 0; i < n + m; ++i) kkt.ptr[i + 1] += kkt.ptr[i];
  kkt.col.resize((size_t)kkt.ptr[n + m]);
  kkt.val.assign(kkt.col.size(), 0);
  std::vector<int64_t> fill(kkt.ptr.begin(), kkt.ptr.end() - 1);
  for (size_t i = 0; i < n + m; ++i) kkt.col[(size_t)fill[i]++] = (int32_t)i;  // the diagonal comes first in each row
  for (size_t i = 0; i < m; ++i)
    for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) {
      const size_t j = (size_t)col[k];
      kkt.val[(size_t)fill[j]] = kkt.val[(size_t)fill[n + i]] = a[(size_t)k];
      kkt.col[(size_t)fill[j]++] = (int32_t)(n + i);
      kkt.col[(size_t)fill[n + i]++] = (int32_t)j;
    }
  for (size_t i = 0; i < m; ++i) kkt.val[(size_t)kkt.ptr[n + i]] = REG;

  SparseLU lu;
  Vec work, rhs(n + m), sol(n + m), rest(n + m), rd(n), rp(m), dx(n), dy(m), dzl(n), dzu(n), cl(n, 0), cu(n, 0);
  double bn = 0, cn = 0;
  for (double v : b) bn = std::max(bn, std::fabs(v));
  for (double v : c) cn = std::max(cn, std::fabs(v));
  bool factored = false, quadratic = false;
  for (double v : q2) quadratic |= v > 0;

  const auto direction = [&] {  // the step for complementarity targets cl and cu
    for (size_t j = 0; j < n; ++j) rhs[j] = fixed[j] ? 0 : rd[j] - (has_lo[j] ? cl[j] / (x[j] - lo[j]) : 0) + (has_hi[j] ? cu[j] / (hi[j] - x[j]) : 0);
    std::copy(rp.begin(), rp.end(), rhs.begin() + (long)n);
    sol = rhs;
    lu.solve(sol.data(), 1, 1, work);
    for (int refine = 0; refine < 2; ++refine) {
      rest = rhs;
      for (size_t i = 0; i < n + m; ++i)
        for (int64_t k = kkt.ptr[i]; k < kkt.ptr[i + 1]; ++k) rest[i] -= kkt.val[(size_t)k] * sol[(size_t)kkt.col[(size_t)k]];
      lu.solve(rest.data(), 1, 1, work);
      for (size_t i = 0; i < n + m; ++i) sol[i] += rest[i];
    }
    std::copy_n(sol.begin(), n, dx.begin());
    std::copy_n(sol.begin() + (long)n, m, dy.begin());
    for (size_t j = 0; j < n; ++j) {
      dzl[j] = has_lo[j] ? (cl[j] - zl[j] * dx[j]) / (x[j] - lo[j]) : 0;
      dzu[j] = has_hi[j] ? (cu[j] + zu[j] * dx[j]) / (hi[j] - x[j]) : 0;
    }
  };
  double ap, ad;
  const auto longest = [&] {
    ap = ad = 1;
    for (size_t j = 0; j < n; ++j) {
      if (has_lo[j] && dx[j] < 0) ap = std::min(ap, (lo[j] - x[j]) / dx[j]);
      if (has_hi[j] && dx[j] > 0) ap = std::min(ap, (hi[j] - x[j]) / dx[j]);
      if (has_lo[j] && dzl[j] < 0) ad = std::min(ad, -zl[j] / dzl[j]);
      if (has_hi[j] && dzu[j] < 0) ad = std::min(ad, -zu[j] / dzu[j]);
    }
  };

  for (int iteration = 0; iteration < 200; ++iteration) {
    for (size_t j = 0; j < n; ++j) rd[j] = fixed[j] ? 0 : c[j] + q2[j] * x[j] - zl[j] + zu[j];
    rp = b;
    for (size_t i = 0; i < m; ++i)
      for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) if (!fixed[(size_t)col[k]]) rp[i] -= a[(size_t)k] * x[(size_t)col[k]], rd[(size_t)col[k]] -= a[(size_t)k] * y[i];
    double mu = 0, ep = 0, ed = 0, cost = 0;
    for (size_t j = 0; j < n; ++j) {
      if (has_lo[j]) mu += zl[j] * (x[j] - lo[j]);
      if (has_hi[j]) mu += zu[j] * (hi[j] - x[j]);
      ed = std::max(ed, std::fabs(rd[j]));
      cost += (c[j] + q2[j] * x[j] / 2) * x[j];
    }
    for (double v : rp) ep = std::max(ep, std::fabs(v));
    if (!std::isfinite(mu + ep + ed)) return PGG_ERR_CONVERGENCE;
    if (ep <= 1e-9 * (1 + bn) && ed <= 1e-9 * (1 + cn) && mu <= 1e-9 * (1 + std::fabs(cost))) {
      for (size_t j = 0; j < n; ++j) x_out[j] = x[j] * sx;
      if (price) for (size_t i = 0; i < m; ++i) price[i] = y[i] * sc * row[i];
      return iteration;
    }
    const double count = (double)std::max<size_t>(1, bounds);
    mu /= count;
    for (size_t j = 0; j < n; ++j) {
      const double d = fixed[j] ? 1 : q2[j] + (has_lo[j] ? zl[j] / (x[j] - lo[j]) : 0) + (has_hi[j] ? zu[j] / (hi[j] - x[j]) : 0);
      kkt.val[(size_t)kkt.ptr[j]] = -(d + REG);
    }
    if (!factored || !lu.refactor(kkt.val.data())) {
      factored = lu.factor(kkt, PREFER);
      if (!factored) return PGG_ERR_CONVERGENCE;  // the regularized system is never singular; the numbers ran off
    }
    for (size_t j = 0; j < n; ++j) cl[j] = has_lo[j] ? -zl[j] * (x[j] - lo[j]) : 0, cu[j] = has_hi[j] ? -zu[j] * (hi[j] - x[j]) : 0;
    direction();
    longest();
    double after = 0;
    for (size_t j = 0; j < n; ++j) {
      if (has_lo[j]) after += (zl[j] + ad * dzl[j]) * (x[j] + ap * dx[j] - lo[j]);
      if (has_hi[j]) after += (zu[j] + ad * dzu[j]) * (hi[j] - x[j] - ap * dx[j]);
    }
    const double target = mu > 0 ? std::pow(after / count / mu, 3) * mu : 0;
    for (size_t j = 0; j < n; ++j) {
      if (has_lo[j]) cl[j] += target - dx[j] * dzl[j];
      if (has_hi[j]) cu[j] += target + dx[j] * dzu[j];
    }
    direction();
    longest();
    ap = std::min(1.0, 0.995 * ap);
    ad = std::min(1.0, 0.995 * ad);
    if (quadratic) ap = ad = std::min(ap, ad);  // the cost's gradient moves with x
    for (size_t j = 0; j < n; ++j) {
      if (fixed[j]) continue;
      x[j] += ap * dx[j];
      if (has_lo[j]) zl[j] += ad * dzl[j];
      if (has_hi[j]) zu[j] += ad * dzu[j];
    }
    for (size_t i = 0; i < m; ++i) y[i] += ad * dy[i];
  }
  return PGG_ERR_CONVERGENCE;
}

extern "C" int pgg_qp(size_t n, size_t m, const double *q, const double *c, const int64_t *ptr, const int32_t *col, const double *val,
                      const double *b, const double *lo, const double *hi, double *x, double *price) {
  try { return minimize(n, m, q, c, ptr, col, val, b, lo, hi, x, price); } catch (const std::bad_alloc &) { return PGG_ERR_MEMORY; }
}
