// Sparse LU with a minimum-degree ordering. One solver serves power flow, optimization and dynamics.
#pragma once
#include <cstddef>
#include <cstdint>
#include <vector>

namespace pgg {

using Vec = std::vector<double>;

struct Csr {  // square or rectangular; entries of a row may be in any order but not repeated
  size_t rows = 0;
  std::vector<int64_t> ptr;
  std::vector<int32_t> col;
  Vec val;
};

/** Elimination order that keeps fill low, from the pattern of A + A'. */
std::vector<int32_t> minimum_degree(size_t n, const int64_t *ptr, const int32_t *col);

class SparseLU {
 public:
  /** Factor a square matrix in CSR. False if it is singular to working precision. The diagonal entry is the pivot when it is at
   *  least `prefer` times the largest candidate; a small value keeps fill low where any order is stable. */
  bool factor(size_t n, const int64_t *ptr, const int32_t *col, const double *val, double prefer = 1e-3);
  bool factor(const Csr &a, double prefer = 1e-3) { return factor(a.rows, a.ptr.data(), a.col.data(), a.val.data(), prefer); }
  /** New values in the same pattern, same pivots: several times faster. False if a pivot became weak; then call factor. */
  bool refactor(const double *val);
  /** Solve A X = B in place. B is n rows of `lanes` right-hand sides, `stride` apart; work is resized as needed. */
  void solve(double *b, size_t lanes, size_t stride, Vec &work) const;
  size_t size() const { return n_; }
  size_t entries() const { return li_.size() + ui_.size() + n_; }

 private:
  friend class AcBatch;
  size_t n_ = 0;
  std::vector<int64_t> aptr_, lp_, up_;
  std::vector<int32_t> acol_, order_, row_, at_, li_, ui_;  // order_: A's row per step; row_: A's column per step; at_: its inverse
  double weakest_ = 1e-5;
  Vec lx_, ux_, inverse_;
  mutable Vec x_;
};

}  // namespace pgg
