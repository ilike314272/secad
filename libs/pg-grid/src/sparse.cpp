#include "sparse.hpp"

#include <pgmath/pgmath.h>

#include <algorithm>
#include <cmath>

namespace pgg {

// Quotient-graph minimum degree with the approximate external degree of Amestoy, Davis and Duff (1996).
// An eliminated vertex becomes an "element" that stands for the clique among its neighbours.
std::vector<int32_t> minimum_degree(size_t n, const int64_t *ptr, const int32_t *col) {
  std::vector<std::vector<int32_t>> near(n), elements(n), members(n);
  for (size_t i = 0; i < n; ++i)
    for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k)
      if ((size_t)col[k] != i) near[i].push_back(col[k]), near[(size_t)col[k]].push_back((int32_t)i);
  std::vector<int32_t> head(n + 1, -1), next(n, -1), prev(n, -1), degree(n), order;
  const auto insert = [&](int32_t i) {
    const size_t d = (size_t)degree[(size_t)i];
    prev[(size_t)i] = -1;
    next[(size_t)i] = head[d];
    if (head[d] >= 0) prev[(size_t)head[d]] = i;
    head[d] = i;
  };
  const auto unlink = [&](int32_t i) {
    if (prev[(size_t)i] >= 0) next[(size_t)prev[(size_t)i]] = next[(size_t)i]; else head[(size_t)degree[(size_t)i]] = next[(size_t)i];
    if (next[(size_t)i] >= 0) prev[(size_t)next[(size_t)i]] = prev[(size_t)i];
  };
  for (size_t i = n; i-- > 0;) {
    std::sort(near[i].begin(), near[i].end());
    near[i].erase(std::unique(near[i].begin(), near[i].end()), near[i].end());
    degree[i] = (int32_t)near[i].size();
    insert((int32_t)i);
  }
  std::vector<int64_t> mark(n, -1), outside(n, 0), seen(n, -1);
  order.reserve(n);
  size_t least = 0;
  for (int64_t step = 0; order.size() < n; ++step) {
    while (head[least] < 0) ++least;
    const int32_t p = head[least];
    unlink(p);
    order.push_back(p);
    // Its neighbours, directly or through elements, form the new element p.
    std::vector<int32_t> &clique = members[(size_t)p];
    mark[(size_t)p] = step;
    const auto take = [&](const std::vector<int32_t> &v) { for (int32_t i : v) if (mark[(size_t)i] != step) mark[(size_t)i] = step, clique.push_back(i); };
    take(near[(size_t)p]);
    for (int32_t e : elements[(size_t)p]) { take(members[(size_t)e]); std::vector<int32_t>().swap(members[(size_t)e]); }
    std::vector<int32_t>().swap(near[(size_t)p]);
    std::vector<int32_t>().swap(elements[(size_t)p]);
    for (int32_t i : clique)
      for (int32_t e : elements[(size_t)i]) {
        if (members[(size_t)e].empty()) continue;
        if (seen[(size_t)e] != step) seen[(size_t)e] = step, outside[(size_t)e] = (int64_t)members[(size_t)e].size();
        --outside[(size_t)e];
      }
    for (int32_t i : clique) {
      auto &v = near[(size_t)i];
      auto &el = elements[(size_t)i];
      v.erase(std::remove_if(v.begin(), v.end(), [&](int32_t j) { return mark[(size_t)j] == step; }), v.end());
      int64_t d = (int64_t)(v.size() + clique.size()) - 1;
      size_t kept = 0;
      for (int32_t e : el) if (!members[(size_t)e].empty() && outside[(size_t)e] > 0) d += outside[(size_t)e], el[kept++] = e;
      el.resize(kept);
      el.push_back(p);
      unlink(i);
      degree[(size_t)i] = (int32_t)std::min<int64_t>(d, (int64_t)(n - order.size()) - 1);
      insert(i);
      least = std::min(least, (size_t)degree[(size_t)i]);
    }
  }
  return order;
}

// Left-looking LU (Gilbert and Peierls, 1988) of the columns of A', which are the rows of A.
bool SparseLU::factor(size_t n, const int64_t *ptr, const int32_t *col, const double *val, double prefer) {
  weakest_ = prefer / 100;
  const bool same = n == n_ && std::equal(ptr, ptr + n + 1, aptr_.begin()) && std::equal(col, col + ptr[n], acol_.begin());
  if (!same) {
    n_ = n;
    aptr_.assign(ptr, ptr + n + 1);
    acol_.assign(col, col + ptr[n]);
    order_ = minimum_degree(n, ptr, col);
  }
  lp_.assign(1, 0); up_.assign(1, 0);
  li_.clear(); ui_.clear(); lx_.clear(); ux_.clear();
  at_.assign(n, -1); row_.assign(n, -1);
  inverse_.assign(n, 0);
  x_.assign(n, 0);
  std::vector<int64_t> visited(n, -1), resume(n);
  std::vector<int32_t> stack, found;
  std::vector<std::pair<int32_t, double>> upper;
  for (size_t k = 0; k < n; ++k) {
    const size_t c = (size_t)order_[k];
    found.clear();
    for (int64_t q = ptr[c]; q < ptr[c + 1]; ++q) {  // depth-first search: which entries fill in
      if (visited[(size_t)col[q]] == (int64_t)k) continue;
      stack.assign(1, col[q]);
      visited[(size_t)col[q]] = (int64_t)k;
      resume[(size_t)col[q]] = at_[(size_t)col[q]] >= 0 ? lp_[(size_t)at_[(size_t)col[q]]] : 0;
      while (!stack.empty()) {
        const size_t i = (size_t)stack.back();
        bool deeper = false;
        if (at_[i] >= 0)
          while (resume[i] < lp_[(size_t)at_[i] + 1]) {
            const size_t j = (size_t)li_[(size_t)resume[i]++];
            if (visited[j] == (int64_t)k) continue;
            visited[j] = (int64_t)k;
            resume[j] = at_[j] >= 0 ? lp_[(size_t)at_[j]] : 0;
            stack.push_back((int32_t)j);
            deeper = true;
            break;
          }
        if (!deeper) found.push_back((int32_t)i), stack.pop_back();
      }
    }
    for (int64_t q = ptr[c]; q < ptr[c + 1]; ++q) x_[(size_t)col[q]] = val[q];
    for (size_t f = found.size(); f-- > 0;) {
      const size_t i = (size_t)found[f];
      if (at_[i] < 0) continue;
      const double u = x_[i];
      for (int64_t q = lp_[(size_t)at_[i]]; q < lp_[(size_t)at_[i] + 1]; ++q) x_[(size_t)li_[(size_t)q]] -= u * lx_[(size_t)q];
    }
    double largest = 0;
    int32_t pivot = -1;
    for (int32_t i : found) if (at_[(size_t)i] < 0 && std::fabs(x_[(size_t)i]) > largest) largest = std::fabs(x_[(size_t)i]), pivot = i;
    const bool good = largest > 0 && std::isfinite(largest);
    if (good && at_[c] < 0 && visited[c] == (int64_t)k && std::fabs(x_[c]) >= prefer * largest) pivot = (int32_t)c;  // the diagonal keeps fill low
    if (!good) { n_ = 0; return false; }
    const double d = x_[(size_t)pivot];
    at_[(size_t)pivot] = (int32_t)k;
    row_[k] = pivot;
    inverse_[k] = 1 / d;
    upper.clear();
    for (int32_t i : found) {
      const double v = x_[(size_t)i];
      x_[(size_t)i] = 0;
      if (i == pivot) continue;
      if (at_[(size_t)i] >= 0) upper.push_back({at_[(size_t)i], v}); else li_.push_back(i), lx_.push_back(v / d);
    }
    std::sort(upper.begin(), upper.end(), [](const auto &a, const auto &b) { return a.first < b.first; });  // also an elimination order
    for (const auto &[i, v] : upper) ui_.push_back(i), ux_.push_back(v);
    lp_.push_back((int64_t)li_.size());
    up_.push_back((int64_t)ui_.size());
  }
  for (int32_t &i : li_) i = at_[(size_t)i];
  return true;
}

bool SparseLU::refactor(const double *val) {
  if (!n_) return false;
  for (size_t k = 0; k < n_; ++k) {
    const size_t c = (size_t)order_[k];
    for (int64_t q = aptr_[c]; q < aptr_[c + 1]; ++q) x_[(size_t)at_[(size_t)acol_[(size_t)q]]] = val[q];
    for (int64_t q = up_[k]; q < up_[k + 1]; ++q) {
      const size_t i = (size_t)ui_[(size_t)q];
      const double u = x_[i];
      x_[i] = 0;
      ux_[(size_t)q] = u;
      for (int64_t r = lp_[i]; r < lp_[i + 1]; ++r) x_[(size_t)li_[(size_t)r]] -= u * lx_[(size_t)r];
    }
    const double d = x_[k];
    x_[k] = 0;
    double largest = std::fabs(d);
    for (int64_t r = lp_[k]; r < lp_[k + 1]; ++r) largest = std::max(largest, std::fabs(x_[(size_t)li_[(size_t)r]]));
    if (!(std::fabs(d) >= weakest_ * largest) || d == 0 || !std::isfinite(largest)) { std::fill(x_.begin(), x_.end(), 0.0); return false; }
    inverse_[k] = 1 / d;
    for (int64_t r = lp_[k]; r < lp_[k + 1]; ++r) { double &v = x_[(size_t)li_[(size_t)r]]; lx_[(size_t)r] = v * inverse_[k]; v = 0; }
  }
  return true;
}

void SparseLU::solve(double *b, size_t lanes, size_t stride, Vec &work) const {
  if (work.size() < n_ * lanes) work.resize(n_ * lanes);
  double *w = work.data();
  if (lanes == 1) {
    for (size_t k = 0; k < n_; ++k) {
      double s = b[(size_t)order_[k] * stride];
      for (int64_t q = up_[k]; q < up_[k + 1]; ++q) s -= ux_[(size_t)q] * w[(size_t)ui_[(size_t)q]];
      w[k] = s * inverse_[k];
    }
    for (size_t k = n_; k-- > 0;) {
      double s = w[k];
      for (int64_t q = lp_[k]; q < lp_[k + 1]; ++q) s -= lx_[(size_t)q] * w[(size_t)li_[(size_t)q]];
      w[k] = s;
    }
  } else {
    for (size_t k = 0; k < n_; ++k) {
      double *y = w + k * lanes;
      std::copy_n(b + (size_t)order_[k] * stride, lanes, y);
      for (int64_t q = up_[k]; q < up_[k + 1]; ++q) pgm_daxpy(lanes, -ux_[(size_t)q], w + (size_t)ui_[(size_t)q] * lanes, y);
      pgm_dscal(lanes, inverse_[k], y);
    }
    for (size_t k = n_; k-- > 0;)
      for (int64_t q = lp_[k]; q < lp_[k + 1]; ++q) pgm_daxpy(lanes, -lx_[(size_t)q], w + (size_t)li_[(size_t)q] * lanes, w + k * lanes);
  }
  for (size_t k = 0; k < n_; ++k) std::copy_n(w + k * lanes, lanes, b + (size_t)row_[k] * stride);
}

}  // namespace pgg
