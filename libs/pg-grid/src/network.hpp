// Network models shared by the C interface and the Monte Carlo engine.
#pragma once
#include "pggrid/pggrid.h"
#include "sparse.hpp"

namespace pgg {

/** Island number of every bus, counted from 0; returns how many. */
int islands(size_t buses, size_t branches, const int32_t *from, const int32_t *to, const uint8_t *on, std::vector<int> &of);

/** The matrix of P = B angle, with the equation replaced by angle = 0 at each bus marked fixed. */
Csr dc_matrix(size_t buses, size_t branches, const int32_t *from, const int32_t *to, const double *susceptance, const uint8_t *on, const std::vector<uint8_t> &fixed);

struct BranchY { double ffg, ffb, ftg, ftb, tfg, tfb, ttg, ttb; };  // two-port admittance
BranchY two_port(double r, double x, double b, double ratio, double shift);

enum class Bus : uint8_t { PQ, PV, REF, DEAD };

/** Newton's method for one network; the pattern and pivots are kept between solves. Per unit. */
class AcSolver {
 public:
  AcSolver() = default;
  AcSolver(size_t buses, std::vector<int32_t> from, std::vector<int32_t> to, std::vector<BranchY> y, Vec gs, Vec bs);
  void set_branches(const uint8_t *on);
  /** p and q are net injections without the generators' reactive power; qmin and qmax bound that at PV buses if `limits`.
   *  Buses held at a bound are PQ in `type` afterwards. vm and va hold the first guess. Returns iterations or a PGG_ error.
   *  bus_q receives generator reactive power. Both outputs may be NULL. */
  int solve(const double *p, const double *q, const double *qmin, const double *qmax, bool limits, double tolerance, Bus *type,
            double *vm, double *va, double *bus_p, double *bus_q);
  /** Keep the pivot order of the last solve for good, so that later results do not depend on what was solved before. */
  void freeze() { frozen_ = true; }
  /** P and Q entering branch k at each end. */
  void flow(size_t k, const double *vm, const double *va, double out[4]) const;

 private:
  friend class AcBatch;
  size_t n_ = 0;
  std::vector<int32_t> from_, to_;
  std::vector<BranchY> y_;
  Vec gs_, bs_;
  std::vector<uint8_t> on_;
  Csr g_;                                  // conductance; susceptance_ shares the pattern
  Vec susceptance_;
  std::vector<int64_t> diagonal_, place_;  // place_: the two off-diagonal positions of each branch
  Csr jacobian_;
  SparseLU lu_, spare_;  // spare_: for matrices that the kept pivots do not suit
  bool factored_ = false, frozen_ = false;
  Vec work_, rhs_, e_, f_, pc_, qc_, load_;
  void powers(const double *vm, const double *va);
  int limited(const double *p, const double *q, const double *qmin, const double *qmax, double share, double tolerance, Bus *type, const double *set, double *vm, double *va);
  int newton(const double *p, const double *q, double tolerance, const Bus *type, double *vm, double *va);
};

/** One scenario for AcBatch. Value i of every array is at [i * stride]. Reactive limits always apply. */
struct AcJob {
  const int32_t *open;  // open branches
  size_t open_count, stride;
  const double *p, *q, *qmin, *qmax;
  const Bus *type;
  double *vm;           // in: first guess and setpoints; out: the solution, with its two parts in e and f
  const double *va;     // first guess
  double *e, *f;
  int steps;            // as AcSolver::solve returns; the outputs hold only if it is not negative
};

/** Many scenarios of one network, eight at a time. Results do not depend on which scenarios run together. */
class AcBatch {
 public:
  static constexpr size_t WIDTH = 8;
  /** `ready` has solved one case and is frozen. */
  explicit AcBatch(const AcSolver &ready);
  void solve(size_t count, AcJob *jobs, double tolerance);

 private:
  struct Lane { AcJob *job = nullptr; std::vector<int32_t> open; int iteration = 0, round = 0, total = 0; double before = 0; bool second = false; };
  AcSolver scalar_;  // for scenarios that the shared pivot order does not suit
  size_t n_;
  bool ready_;
  double tolerance_ = 0;
  Lane lanes_[WIDTH];
  std::vector<int32_t> order_, out_, place_, li_, ui_, own_;  // own_: rows with values per lane
  std::vector<int64_t> lp_, up_, special_;
  Vec g_, b_, gl_, bl_, p_, q_, load_, angle_, volt_, e_, f_, vm_, va_, pc_, qc_, lx_, x_, w_, d_, one_;
  std::vector<int8_t> held_;
  std::vector<Bus> types_;
  void set_rows();
  void mark(size_t bus, size_t lane, Bus type);
  void place(size_t bus, size_t lane, double vm, double va);
  void begin(size_t lane);
  bool limit(size_t lane);
  void finish(size_t lane);
  void alone(AcJob &job);
};

}  // namespace pgg
