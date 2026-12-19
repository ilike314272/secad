// Scenarios run in blocks. Arrays inside a block are [item * LANES + lane]. Random numbers depend
// only on (seed, scenario, step, element id) and block sums are merged in block order, so the answer does
// not depend on threads, and adding an element does not change the draws of the others.
#include <pgmath/pgmath.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <system_error>
#include <thread>
#include <unordered_map>

#include "network.hpp"
#include "pgmc/pgmc.h"
#include "study.pb.hpp"

namespace {

using Vec = std::vector<double>;
using Bytes = std::vector<uint8_t>;
// Scenarios per block. A block's arrays should fit in the L2 cache; otherwise threads compete for memory
// bandwidth, and on the desktop more than four of them gain almost nothing. The choice depends on the study only.
constexpr size_t SMALL_NETWORK = 512, SMALL_NETWORK_LANES = 128, LARGE_NETWORK = 4096, LARGE_NETWORK_LANES = 32, HUGE_NETWORK_LANES = 8;
constexpr size_t MAX_BUSES = 20000, MAX_ITEMS = 50000, MAX_DRIVERS = 64, MAX_STEPS = 8784;
constexpr double MAX_WORK = 2e11;  // scenarios * steps * elements
constexpr int CASCADE_ROUNDS = 20;
constexpr double MVA = 100;
// Separate random streams; element ids use the low 28 bits.
enum Stream : uint32_t { DRIVER = 1u << 28, GEN_STATE = 2u << 28, GEN_WEAR = 3u << 28, BRANCH_STATE = 4u << 28, BRANCH_WEAR_ = 5u << 28, BOOST = 6u << 28 };

struct Invalid : std::runtime_error { using runtime_error::runtime_error; };
struct Cancelled {};

// --- the study, checked and with ids replaced by indexes -----------------------------------

struct Effect { int driver; double coefficient, reference; uint32_t side; };
struct Component {  // the reliability part of a generator or branch
  uint32_t id;
  bool can_change, starts_out, wears;
  double log_rate, repair_rate, initial_wear, drift, sigma, wear_effect;
  std::vector<Effect> effects;
};
struct Branch { int from, to; double b, shift, rating, trip; bool thermal; int ambient; double ambient_c, rise, decay, exponent; std::vector<Effect> effects; };
struct Unit { int bus; double mw; std::vector<Effect> effects; double swing, peak, mvar; };
struct Control { double voltage, qmin, qmax; bool holds; };  // a generator's reactive power
struct Driver { uint32_t id; size_t place; double mean, swing, peak, sigma, b, start, shift; bool fixed; Vec observed; };
struct Condition { uint32_t quantity; int element; bool at_least; double threshold; uint32_t when; };

std::string number(double v) { char s[32]; snprintf(s, sizeof s, "%g", v); return s; }

struct Problem {
  size_t buses, steps, scenarios;
  double hours, start_hour;
  uint64_t seed;
  std::vector<Branch> branches;
  std::vector<Unit> generators, loads;
  std::vector<Control> controls;
  std::vector<std::vector<uint32_t>> merit;  // generators by rising cost; those in one entry cost the same
  Vec phase;                                 // injections that stand for the phase shifts
  bool ac;
  double boost;
  std::vector<pgg::BranchY> admittance;      // with ac
  Vec shunt;
  std::vector<Component> gen_parts, branch_parts;
  std::vector<Driver> drivers;          // observed ones first
  size_t observed = 0;
  Vec chol_start, chol_step;            // lower factors of the driver inputs
  std::vector<Condition> conditions;    // targets, then givens
  size_t targets;
  bool need_network, keep_driver_series;
  std::vector<uint32_t> bus_ids;

  explicit Problem(const pb::Study &s);

 private:
  std::unordered_map<uint32_t, int> bus_at, driver_at;

  static void require(bool ok, const std::string &message) { if (!ok) throw Invalid(message); }
  static double range(double v, double lo, double hi, const std::string &what) {
    require(std::isfinite(v) && v >= lo && v <= hi, what + " must be between " + number(lo) + " and " + number(hi) + ", not " + number(v));
    return v;
  }
  template <class T> static std::unordered_map<uint32_t, int> index(const std::vector<T> &items, const char *kind, size_t limit) {
    require(items.size() <= limit, std::string("Too many ") + kind + "s: the limit is " + std::to_string(limit));
    std::unordered_map<uint32_t, int> at;
    for (size_t i = 0; i < items.size(); ++i) {
      require(items[i].id > 0 && items[i].id < 1u << 28, std::string(kind) + " ids must be positive and below 2^28");
      require(at.emplace(items[i].id, (int)i).second, std::string("Two ") + kind + "s have id " + std::to_string(items[i].id));
    }
    return at;
  }
  static int find(const std::unordered_map<uint32_t, int> &at, uint32_t id, const std::string &what) {
    const auto it = at.find(id);
    require(it != at.end(), what + " refers to id " + std::to_string(id) + ", which does not exist");
    return it->second;
  }
  std::vector<Effect> effects(const std::vector<pb::Effect> &in, const std::string &who) {
    require(in.size() <= 32, who + ": at most 32 effects");
    std::vector<Effect> out;
    for (const pb::Effect &e : in) {
      require(e.side <= pb::BELOW, who + ": unknown effect side");
      out.push_back({find(driver_at, e.driver, who + ": effect"), range(e.coefficient, -1e6, 1e6, who + ": effect coefficient"),
                     range(e.reference, -1e9, 1e9, who + ": effect reference"), e.side});
    }
    return out;
  }
  Component component(uint32_t id, const pb::Reliability &r, const std::string &who) {
    Component c;
    const double rate = range(r.failures_per_year, 0, 1e6, who + ": failures per year") / 8760;
    const double repair = range(r.repair_hours, 0, 1e6, who + ": repair hours");
    c.id = id;
    c.starts_out = r.starts_out;
    c.can_change = rate > 0 || (r.starts_out && repair > 0);
    c.log_rate = rate > 0 ? std::log(rate) : -745;
    c.repair_rate = repair > 0 ? 1 / repair : 0;
    c.effects = effects(r.effects, who);
    c.initial_wear = range(r.initial_wear, -1e6, 1e6, who + ": initial wear");
    c.drift = range(r.wear_per_day, -1e6, 1e6, who + ": wear per day") / 24 * hours;
    c.sigma = range(r.wear_sigma, 0, 1e6, who + ": wear sigma") * std::sqrt(hours / 24);
    c.wear_effect = range(r.wear_effect, -1e3, 1e3, who + ": wear effect");
    c.wears = c.initial_wear != 0 || c.drift != 0 || c.sigma > 0;
    return c;
  }
  // Factor of the covariance of the drivers' Gaussian inputs, in solver order.
  Vec factor(Vec a, const char *when) {
    const size_t n = drivers.size();
    for (size_t i = 0; i < n; ++i) a[i * n + i] += 1e-12;  // allow perfectly correlated drivers
    require(n == 0 || pgm_dpotrf(n, a.data(), n) == 0, std::string("The driver correlations contradict each other") + when);
    for (size_t i = 0; i < n; ++i) std::fill(a.begin() + (long)(i * n + i + 1), a.begin() + (long)((i + 1) * n), 0.0);
    return a;
  }
  void read_conditions(const std::vector<pb::Condition> &in, const char *kind, const std::unordered_map<uint32_t, int> &branch_at, const std::unordered_map<uint32_t, int> &gen_at) {
    require(in.size() <= 64, "At most 64 conditions of each kind");
    for (size_t i = 0; i < in.size(); ++i) {
      const pb::Condition &c = in[i];
      const std::string who = std::string(kind) + " " + std::to_string(i + 1);
      require(c.quantity <= pb::VOLTAGE_COLLAPSE && c.comparison <= pb::AT_MOST && c.when <= pb::LAST_STEP, who + ": unknown option");
      Condition out{c.quantity, -1, c.comparison == pb::AT_LEAST, range(c.threshold, -1e12, 1e12, who + ": threshold"), c.when};
      switch (c.quantity) {
        case pb::GENERATORS_OUT: case pb::BRANCHES_OUT: case pb::VOLTAGE_COLLAPSE: break;
        case pb::UNSERVED_MW: case pb::BUS_VOLTAGE: if (c.element) out.element = find(bus_at, c.element, who); break;
        case pb::DRIVER_VALUE: out.element = find(driver_at, c.element, who); break;
        case pb::GENERATOR_OUT: case pb::GENERATOR_WEAR: out.element = find(gen_at, c.element, who); break;
        default: out.element = find(branch_at, c.element, who);
      }
      require(c.quantity != pb::BRANCH_TEMPERATURE || branches[(size_t)out.element].thermal, who + ": this branch has no temperature model (rise is 0)");
      require(ac || (c.quantity != pb::BUS_VOLTAGE && c.quantity != pb::VOLTAGE_COLLAPSE), who + " needs voltages; turn on AC power flow");
      conditions.push_back(out);
    }
  }
};

Problem::Problem(const pb::Study &s) {
  const pb::RunSettings &run = s.run;
  require(run.scenarios >= 1 && run.scenarios <= 100000000, "Scenarios must be between 1 and 100,000,000");
  require(run.steps >= 1 && run.steps <= MAX_STEPS, "Steps must be between 1 and " + std::to_string(MAX_STEPS));
  scenarios = run.scenarios;
  steps = run.steps;
  hours = range(run.hours_per_step, 1.0 / 60, 168, "Hours per step");
  start_hour = range(run.start_hour, 0, 8784, "Start hour");
  seed = run.seed;
  ac = run.ac;
  boost = range(run.failure_boost, 0, 1e6, "Failure boost");
  require(boost == 0 || boost >= 1, "Failure boost must be 0 or at least 1");
  if (boost == 0) boost = 1;

  require(!s.buses.empty(), "The network has no buses");
  bus_at = index(s.buses, "bus", MAX_BUSES);
  buses = s.buses.size();
  for (const pb::Bus &b : s.buses) bus_ids.push_back(b.id), shunt.push_back(range(b.shunt_mvar, -1e6, 1e6, "Bus " + b.name + ": shunt") / MVA);

  index(s.drivers, "driver", MAX_DRIVERS);
  for (int pass = 0; pass < 2; ++pass)
    for (const pb::Driver &d : s.drivers) {
      if (d.observed.empty() != (pass == 1)) continue;
      const std::string who = "Driver " + d.name;
      Driver out{d.id, (size_t)(&d - s.drivers.data()), range(d.mean, -1e9, 1e9, who + ": mean"), range(d.daily_swing, -1e9, 1e9, who + ": daily swing"), range(d.peak_hour, 0, 24, who + ": peak hour"),
                 range(d.sigma, 0, 1e9, who + ": sigma"), 0, range(d.start_deviation, -1e9, 1e9, who + ": start deviation"), range(d.shift, -10, 10, who + ": shift"),
                 d.fixed_start, d.observed};
      const double tau = range(d.reversion_hours, 0, 1e6, who + ": reversion hours");
      out.b = tau > 0 ? std::exp(-hours / tau) : 0;
      require(out.observed.size() <= MAX_STEPS, who + ": too many observed values");
      for (double v : out.observed) range(v, -1e9, 1e9, who + ": observed value");
      if (!out.observed.empty()) out.shift = 0, ++observed;
      driver_at[d.id] = (int)drivers.size();
      drivers.push_back(out);
    }
  const size_t n = drivers.size();
  Vec start(n * n, 0), step(n * n, 0);
  for (size_t i = 0; i < n; ++i) start[i * n + i] = step[i * n + i] = 1;
  require(s.correlations.size() <= MAX_DRIVERS * MAX_DRIVERS, "Too many correlations");
  for (const pb::Correlation &c : s.correlations) {
    const size_t a = (size_t)find(driver_at, c.a, "Correlation"), b = (size_t)find(driver_at, c.b, "Correlation");
    require(a != b, "A driver cannot be correlated with itself");
    const double rho = range(c.rho, -1, 1, "Correlation"), ba = drivers[a].b, bb = drivers[b].b;
    step[a * n + b] = step[b * n + a] = rho;
    // Long-run correlation that this step correlation produces.
    start[a * n + b] = start[b * n + a] = rho * std::sqrt((1 - ba * ba) * (1 - bb * bb)) / (1 - ba * bb);
  }
  chol_step = factor(step, "");
  chol_start = factor(start, " at the start");

  const auto branch_at = index(s.branches, "branch", MAX_ITEMS);
  phase.assign(buses, 0);
  for (const pb::Branch &b : s.branches) {
    const std::string who = "Branch " + b.name;
    const double x = range(b.reactance_pu, -1e3, 1e3, who + ": reactance"), ratio = b.tap_ratio == 0 ? 1 : range(b.tap_ratio, 0.1, 10, who + ": tap ratio");
    require(std::fabs(x) >= 1e-6, who + ": reactance must not be 0");
    const double shift = range(b.phase_shift_deg, -360, 360, who + ": phase shift") * (3.14159265358979323846 / 180);
    admittance.push_back(pgg::two_port(range(b.resistance_pu, -1e3, 1e3, who + ": resistance"), x, range(b.charging_pu, -1e3, 1e3, who + ": charging"), ratio, shift));
    Branch out{find(bus_at, b.from_bus, who), find(bus_at, b.to_bus, who), 1 / (x * ratio), shift, range(b.rating_mw, 0, 1e6, who + ": rating"),
               range(b.trip_loading, 0, 1e3, who + ": trip loading"), false, -1, 0, 0, 0, 0, effects(b.rating_effects, who + " rating")};
    require(out.from != out.to, who + " starts and ends at the same bus");
    const pb::Thermal &t = b.thermal;
    out.rise = range(t.rise_c, 0, 1e4, who + ": temperature rise");
    if (out.rise > 0) {
      out.thermal = true;
      out.ambient = t.ambient_driver ? find(driver_at, t.ambient_driver, who + ": ambient") : -1;
      out.ambient_c = range(t.ambient_c, -100, 200, who + ": ambient");
      const double tau = range(t.tau_hours, 0, 1e5, who + ": thermal time constant");
      out.decay = tau > 0 ? std::exp(-hours / tau) : 0;
      out.exponent = range(t.exponent, 0.1, 4, who + ": thermal exponent");
    }
    branches.push_back(out);
    phase[(size_t)out.from] += MVA * out.b * shift;
    phase[(size_t)out.to] -= MVA * out.b * shift;
    branch_parts.push_back(component(b.id, b.reliability, who));
  }
  const auto gen_at = index(s.generators, "generator", MAX_ITEMS);
  for (const pb::Generator &g : s.generators) {
    const std::string who = "Generator " + g.name;
    generators.push_back({find(bus_at, g.bus, who), range(g.capacity_mw, 0, 1e6, who + ": capacity"), effects(g.capacity_effects, who + " capacity"), 0, 0, 0});
    const double voltage = g.voltage_pu == 0 ? 1 : range(g.voltage_pu, 0.5, 1.5, who + ": voltage");
    const double least = range(g.min_mvar, -1e6, 1e6, who + ": lowest reactive power"), most = range(g.max_mvar, -1e6, 1e6, who + ": highest reactive power");
    require(least <= most, who + ": the lowest reactive power is above the highest");
    const bool free = least == 0 && most == 0;
    controls.push_back({voltage, free ? -1e9 : least / MVA, free ? 1e9 : most / MVA, !g.no_voltage_control});
    range(g.cost_per_mwh, -1e6, 1e6, who + ": cost");
    gen_parts.push_back(component(g.id, g.reliability, who));
  }
  std::vector<uint32_t> order(generators.size());
  std::iota(order.begin(), order.end(), 0u);
  std::stable_sort(order.begin(), order.end(), [&](uint32_t x, uint32_t y) { return s.generators[x].cost_per_mwh < s.generators[y].cost_per_mwh; });
  for (size_t i = 0; i < order.size(); ++i) {
    if (!i || s.generators[order[i]].cost_per_mwh != s.generators[order[i - 1]].cost_per_mwh) merit.emplace_back();
    merit.back().push_back(order[i]);
  }
  index(s.loads, "load", MAX_ITEMS);
  for (const pb::Load &l : s.loads) {
    const std::string who = "Load " + l.name;
    loads.push_back({find(bus_at, l.bus, who), range(l.demand_mw, 0, 1e6, who + ": demand"), effects(l.demand_effects, who + " demand"),
                     range(l.daily_swing, -1, 1, who + ": daily swing"), range(l.peak_hour, 0, 24, who + ": peak hour"), range(l.demand_mvar, -1e6, 1e6, who + ": reactive demand")});
  }
  read_conditions(s.targets, "Target", branch_at, gen_at);
  targets = conditions.size();
  require(targets > 0, "Add at least one target condition");
  read_conditions(s.givens, "Given", branch_at, gen_at);
  need_network = !branches.empty() || !loads.empty();
  keep_driver_series = n * steps <= 4096;
  require((double)scenarios * (double)steps * (double)(buses + branches.size() + generators.size() + loads.size() + n) * (ac ? 20 : 1) <= MAX_WORK,
          "This run is too large. Use fewer scenarios or steps.");
}

// --- network -----------------------------------------------------------------------------------

// Bus angles for one set of open branches. Without losing connection, opening branches changes the intact
// network's solution X q by a term of low rank (the Woodbury identity):
//   angles = X q + W M^-1 A' X q,   W = X A,   M = diag(1/b) - A' X A
// where A has one column per open branch. If the network splits, its matrix is factored again.
struct Topology {
  std::vector<int> island;  // per bus
  int islands = 0;
  bool corrected = false;   // use the intact factors with the correction below
  std::vector<size_t> open;
  Vec w, m;                 // W: buses x open; M^-1 is kept as a factor
  std::vector<size_t> pivot;
  std::vector<size_t> reference;  // one bus per island, at angle 0
  pgg::SparseLU lu;               // otherwise
  size_t numbers() const { return w.size() + m.size() + 2 * lu.entries() + island.size(); }

  void solve(double *q, size_t lanes, size_t stride, Vec &work) const {
    for (size_t r : reference) std::fill_n(q + r * stride, lanes, 0.0);
    lu.solve(q, lanes, stride, work);
  }
};
constexpr size_t MAX_CORRECTION = 32;

std::unique_ptr<Topology> solve_topology(const Problem &p, const std::string &out, const Topology *intact) {
  auto t = std::make_unique<Topology>();
  const size_t n = p.buses, count = p.branches.size();
  std::vector<int32_t> from(count), to(count);
  Vec y(count);
  Bytes on(count);
  for (size_t k = 0; k < count; ++k) {
    from[k] = p.branches[k].from; to[k] = p.branches[k].to; y[k] = p.branches[k].b; on[k] = !out[k];
    if (out[k]) t->open.push_back(k);
  }
  t->islands = pgg::islands(n, count, from.data(), to.data(), on.data(), t->island);
  const size_t k = t->open.size();
  if (intact && t->islands == intact->islands && k <= MAX_CORRECTION) {
    t->corrected = true;
    t->w.assign(n * k, 0);
    t->m.resize(k * k);
    t->pivot.resize(k);
    if (!k) return t;
    for (size_t c = 0; c < k; ++c) t->w[(size_t)from[t->open[c]] * k + c] += 1, t->w[(size_t)to[t->open[c]] * k + c] -= 1;
    Vec work;
    intact->solve(t->w.data(), k, k, work);
    for (size_t r = 0; r < k; ++r) {
      const Branch &br = p.branches[t->open[r]];
      for (size_t c = 0; c < k; ++c) t->m[r * k + c] = (r == c ? 1 / br.b : 0) - (t->w[(size_t)br.from * k + c] - t->w[(size_t)br.to * k + c]);
    }
    if (pgm_dgetrf(k, t->m.data(), k, t->pivot.data()) == 0) return t;
    t->corrected = false;
    t->w.clear();
  }
  Bytes fixed(n, 0), met((size_t)t->islands, 0);
  for (size_t i = 0; i < n; ++i) if (!met[(size_t)t->island[i]]) met[(size_t)t->island[i]] = fixed[i] = 1, t->reference.push_back(i);
  const pgg::Csr a = pgg::dc_matrix(n, count, from.data(), to.data(), y.data(), on.data(), fixed);
  if (intact) t->lu = intact->lu;  // the same pattern and pivot order
  if (!(intact && t->lu.refactor(a.val.data())) && !t->lu.factor(a)) throw std::runtime_error("The network equations have no unique solution; check the reactances");
  return t;
}

// --- results of one block ------------------------------------------------------------------------

struct Pair { double w = 0, w2 = 0; uint64_t n = 0; void add(double x) { w += x; w2 += x * x; ++n; } void add(const Pair &o) { w += o.w; w2 += o.w2; n += o.n; } };
struct Tally {
  Pair all, given, joint, unserved, collapse;
  std::vector<Pair> targets;
  double weight = 0, weight2 = 0, largest = 0, unserved_mwh = 0;
  Vec voltage, joint_by_step, peak, overload, branch_out, gen_out, bus_mwh, driver_sum, driver_square;
  uint64_t limit_hits = 0;

  explicit Tally(const Problem &p)
      : targets(p.targets), voltage(p.ac ? p.buses : 0), joint_by_step(p.steps), peak(p.branches.size()), overload(p.branches.size()), branch_out(p.branches.size()), gen_out(p.generators.size()),
        bus_mwh(p.buses), driver_sum(p.keep_driver_series ? p.drivers.size() * p.steps : 0), driver_square(driver_sum.size()) {}
  void add(const Tally &o) {
    all.add(o.all); given.add(o.given); joint.add(o.joint); unserved.add(o.unserved); collapse.add(o.collapse);
    for (size_t i = 0; i < targets.size(); ++i) targets[i].add(o.targets[i]);
    weight += o.weight; weight2 += o.weight2; unserved_mwh += o.unserved_mwh; limit_hits += o.limit_hits;
    largest = std::max(largest, o.largest);
    Vec Tally::*const sums[] = {&Tally::voltage, &Tally::joint_by_step, &Tally::peak, &Tally::overload, &Tally::branch_out, &Tally::gen_out, &Tally::bus_mwh, &Tally::driver_sum, &Tally::driver_square};
    for (auto m : sums) for (size_t i = 0; i < (this->*m).size(); ++i) (this->*m)[i] += (o.*m)[i];
  }
};

// --- one thread's workspace -------------------------------------------------------------------------

template <size_t LANES> class Worker {
  const Problem &p;
  const size_t nd, nb, nbr, ng;
  size_t lanes = 0, step = 0;
  const volatile int32_t *cancel;
  uint64_t first = 0;

  Vec input, deviation, value, logw;           // drivers
  Bytes gen_out, branch_out, gen_ever, branch_ever;
  Vec gen_wear, branch_wear;
  Vec capacity, demand, rating, loading, peak, highest, temperature, unserved, bus_unserved, bus_mwh, total_unserved;
  Vec a, b, c, u, injection, angle, island_need, island_have, left, work;
  Vec log_boost, change_ratio;                 // failure importance sampling
  Bytes boosted;
  pgg::AcSolver solver;                        // the rest: voltages, with ac
  Vec reactive, voltage, lowest, least, collapsed, output, bus_p, bus_q, qmin, qmax, vm, va, vp;
  std::vector<pgg::Bus> type;
  Bytes closed, collapse_ever;
  Vec series;
  Bytes step_joint, holds;                     // holds: [condition][lane], running ANY or EVERY
  const Topology *intact;                      // shared by all threads
  std::unordered_map<std::string, std::unique_ptr<Topology>> cache;
  size_t cached = 0;                           // numbers held by the cache

  static double *row(Vec &v, size_t i) { return v.data() + i * LANES; }
  static uint8_t *row(Bytes &v, size_t i) { return v.data() + i * LANES; }

  // out += sum of effects
  void add_effects(const std::vector<Effect> &effects, double *out) {
    for (const Effect &e : effects) {
      const double *y = row(value, (size_t)e.driver);
      if (e.side == pb::BOTH) for (size_t l = 0; l < lanes; ++l) out[l] += e.coefficient * (y[l] - e.reference);
      else if (e.side == pb::ABOVE) for (size_t l = 0; l < lanes; ++l) out[l] += e.coefficient * std::max(0.0, y[l] - e.reference);
      else for (size_t l = 0; l < lanes; ++l) out[l] += e.coefficient * std::max(0.0, e.reference - y[l]);
    }
  }
  static double cycle(double hour, double peak) { return std::cos((hour - peak) * (6.283185307179586 / 24)); }
  double hour() const { return p.start_hour + (double)step * p.hours; }

  void step_drivers() {
    const Vec &chol = step ? p.chol_step : p.chol_start;
    for (size_t i = 0; i < nd; ++i) {
      const Driver &d = p.drivers[i];
      const double base = d.mean + d.swing * cycle(hour(), d.peak);
      double *z = row(input, i), *x = row(deviation, i), *y = row(value, i);
      // The step from x to the next deviation is b x + sd * e, with e = sum over j of chol[i][j] z[j].
      const double carry = step ? d.b : 0, sd = step ? d.sigma * std::sqrt(1 - d.b * d.b) : d.sigma;
      double *e = a.data();
      std::fill_n(e, lanes, 0.0);
      for (size_t j = 0; j < i; ++j) if (chol[i * nd + j] != 0) pgm_daxpy(lanes, chol[i * nd + j], row(input, j), e);
      if (i < p.observed) {
        // The observed path fixes this input, which in turn informs correlated drivers later in the order.
        const double next = d.observed[std::min(step, d.observed.size() - 1)] - base;
        for (size_t l = 0; l < lanes; ++l) {
          z[l] = sd > 0 ? ((next - carry * x[l]) / sd - e[l]) / chol[i * nd + i] : 0;
          x[l] = next;
        }
      } else {
        pgm_dnormal(p.seed, first, lanes, (uint32_t)step, DRIVER | d.id, z);
        if (d.shift != 0) {
          pgm_daxpy(lanes, -d.shift, z, logw.data());
          for (size_t l = 0; l < lanes; ++l) logw[l] -= 0.5 * d.shift * d.shift, z[l] += d.shift;
        }
        if (!step && d.fixed) {
          std::fill_n(x, lanes, d.start);
        } else {
          pgm_daxpy(lanes, chol[i * nd + i], z, e);
          if (!step) std::fill_n(x, lanes, 0.0);
          pgm_dou_step(lanes, carry, sd, 0, e, x, nullptr);
        }
      }
      for (size_t l = 0; l < lanes; ++l) y[l] = base + x[l];
    }
  }

  // Exact two-state transition over the step, with rates held at their current values.
  void step_component(const Component &m, uint8_t *out, double *wear, uint32_t state_stream, uint32_t wear_stream) {
    if (m.wears) {
      if (m.sigma > 0) {
        pgm_dnormal(p.seed, first, lanes, (uint32_t)step, wear_stream | m.id, a.data());
        pgm_daxpy(lanes, m.sigma, a.data(), wear);
      }
      for (size_t l = 0; l < lanes; ++l) wear[l] += m.drift;
    }
    if (!m.can_change) return;
    std::fill_n(a.data(), lanes, m.log_rate);
    add_effects(m.effects, a.data());
    if (m.wears && m.wear_effect != 0) pgm_daxpy(lanes, m.wear_effect, wear, a.data());
    for (size_t l = 0; l < lanes; ++l) a[l] = std::min(a[l], 20.0);  // keeps the rate finite
    pgm_dexp(lanes, a.data(), a.data());
    for (size_t l = 0; l < lanes; ++l) b[l] = -(a[l] + m.repair_rate) * p.hours;
    pgm_dexpm1(lanes, b.data(), b.data());
    pgm_duniform(p.seed, first, lanes, (uint32_t)step, state_stream | m.id, u.data());
    for (size_t l = 0; l < lanes; ++l) {
      double change = -b[l] * (out[l] ? m.repair_rate : a[l]) / (a[l] + m.repair_rate);
      if (p.boost > 1 && !out[l] && change < 0.5) {
        const double more = std::min(0.5, p.boost * change), used = boosted[l] ? more : change;
        change_ratio[l] *= change <= 0 ? 1 : u[l] < used ? more / change : (1 - more) / (1 - change);
        change = used;
      }
      out[l] ^= u[l] < change;
    }
  }

  void scale(const std::vector<Effect> &effects, double base, double floor, double *out) {
    std::fill_n(out, lanes, 1.0);
    add_effects(effects, out);
    for (size_t l = 0; l < lanes; ++l) out[l] = base * std::max(floor, out[l]);
  }

  const Topology &topology(const std::string &open) {
    auto it = cache.find(open);
    if (it == cache.end()) {
      if (cached > (64u << 20) / sizeof(double)) cache.clear(), cached = 0;
      it = cache.emplace(open, solve_topology(p, open, intact)).first;
      cached += it->second->numbers() + nbr;
    }
    return *it->second;
  }

  // Dispatch, DC flow and loading for lanes that share a set of open branches. They sit next to each other
  // in `injection` and `angle`, whose rows are `stride` long, starting at column `at`.
  void dispatch(const Topology &t, const std::vector<uint32_t> &group, size_t at, size_t stride) {
    const size_t g = group.size();
    std::fill_n(island_need.begin(), (size_t)t.islands * g, 0.0);
    std::fill_n(island_have.begin(), (size_t)t.islands * g, 0.0);
    for (size_t i = 0; i < ng; ++i) {
      double *have = &island_have[(size_t)t.island[(size_t)p.generators[i].bus] * g];
      for (size_t j = 0; j < g; ++j) if (!gen_out[i * LANES + group[j]]) have[j] += capacity[i * LANES + group[j]];
    }
    for (size_t i = 0; i < nb; ++i) {
      double *need = &island_need[(size_t)t.island[i] * g];
      for (size_t j = 0; j < g; ++j) need[j] += demand[i * LANES + group[j]];
    }
    for (size_t j = 0; j < g; ++j) total_unserved[group[j]] = 0;
    for (size_t i = 0; i < nb; ++i) {  // loads: shortage is shared in proportion to demand
      const double *need = &island_need[(size_t)t.island[i] * g], *have = &island_have[(size_t)t.island[i] * g];
      double *q = &injection[i * stride + at];
      for (size_t j = 0; j < g; ++j) {
        const double d = demand[i * LANES + group[j]], missing = need[j] > have[j] ? d * (1 - have[j] / need[j]) : 0;
        bus_unserved[i * LANES + group[j]] = missing;
        total_unserved[group[j]] += missing;
        q[j] = missing - d;
      }
    }
    // The cheapest generators serve the demand first; those of equal cost share it in proportion to capacity.
    for (const std::vector<uint32_t> &tier : p.merit) {
      const auto each = [&](auto f) {
        for (uint32_t i : tier) {
          const size_t bus = (size_t)p.generators[i].bus, s = (size_t)t.island[bus] * g;
          for (size_t j = 0; j < g; ++j) if (!gen_out[i * LANES + group[j]]) f(i, bus, s + j, j, capacity[i * LANES + group[j]]);
        }
      };
      if (p.merit.size() > 1) {
        for (uint32_t i : tier) std::fill_n(&island_have[(size_t)t.island[(size_t)p.generators[i].bus] * g], g, 0.0);
        each([&](size_t, size_t, size_t s, size_t, double mw) { island_have[s] += mw; });
      }
      each([&](size_t i, size_t bus, size_t s, size_t j, double mw) {
        const double used = island_have[s] > 0 ? mw * std::min(1.0, island_need[s] / island_have[s]) : 0;
        injection[bus * stride + at + j] += used;
        if (p.ac) output[i * LANES + group[j]] = used;
      });
      if (p.merit.size() > 1)
        for (uint32_t i : tier) {  // what is left for the next ones; an island counts once
          double *have = &island_have[(size_t)t.island[(size_t)p.generators[i].bus] * g], *need = &island_need[(size_t)t.island[(size_t)p.generators[i].bus] * g];
          for (size_t j = 0; j < g; ++j) need[j] = std::max(0.0, need[j] - have[j]), have[j] = 0;
        }
    }
    if (p.ac) for (size_t i = 0; i < nb; ++i) for (size_t j = 0; j < g; ++j) bus_p[i * LANES + group[j]] = injection[i * stride + at + j] / MVA;
    for (size_t i = 0; i < nb; ++i) if (p.phase[i] != 0) for (size_t j = 0; j < g; ++j) injection[i * stride + at + j] += p.phase[i];
    for (size_t k : t.open) {
      const Branch &br = p.branches[k];
      if (br.shift != 0) for (size_t j = 0; j < g; ++j) injection[(size_t)br.from * stride + at + j] -= MVA * br.b * br.shift, injection[(size_t)br.to * stride + at + j] += MVA * br.b * br.shift;
    }
    for (size_t i = 0; i < nb; ++i) for (size_t j = 0; j < g; ++j) injection[i * stride + at + j] /= MVA;
  }
  // Voltages of one lane, starting from its DC angles.
  void solve_voltages(const Topology &t, size_t l, size_t column, size_t stride) {
    std::fill(type.begin(), type.end(), pgg::Bus::PQ);
    std::fill(vm.begin(), vm.end(), 1.0);
    std::fill(qmin.begin(), qmin.end(), 0.0);
    std::fill(qmax.begin(), qmax.end(), 0.0);
    std::fill(left.begin(), left.end(), 0.0);  // generation per bus
    std::vector<int> reference((size_t)t.islands, -1);
    for (size_t i = 0; i < nb; ++i) {
      const double d = demand[i * LANES + l];
      bus_q[i] = -reactive[i * LANES + l] * (d > 0 ? 1 - bus_unserved[i * LANES + l] / d : 1) / MVA;
      vp[i] = bus_p[i * LANES + l];
      va[i] = angle[i * stride + column];
    }
    for (size_t i = 0; i < ng; ++i) {
      if (gen_out[i * LANES + l] || !(capacity[i * LANES + l] > 0)) continue;
      const size_t bus = (size_t)p.generators[i].bus;
      const Control &c = p.controls[i];
      left[bus] += output[i * LANES + l] + 1e-9;
      if (!c.holds) continue;
      if (type[bus] != pgg::Bus::PV) type[bus] = pgg::Bus::PV, vm[bus] = c.voltage;
      qmin[bus] += c.qmin;
      qmax[bus] += c.qmax;
    }
    // The reference bus covers the losses: the one that generates most, if possible with voltage control.
    for (size_t i = 0; i < nb; ++i) {
      int &r = reference[(size_t)t.island[i]];
      if (left[i] <= 0) continue;
      const bool holds = type[i] == pgg::Bus::PV, before = r >= 0 && type[(size_t)r] == pgg::Bus::PV;
      if (r < 0 || (holds && !before) || (holds == before && left[i] > left[(size_t)r])) r = (int)i;
    }
    for (size_t i = 0; i < nb; ++i) if (reference[(size_t)t.island[i]] < 0) type[i] = pgg::Bus::DEAD;
    for (int r : reference) if (r >= 0) type[(size_t)r] = pgg::Bus::REF;
    for (size_t k = 0; k < nbr; ++k) closed[k] = !branch_out[k * LANES + l];
    solver.set_branches(closed.data());
    const bool solved = solver.solve(vp.data(), bus_q.data(), qmin.data(), qmax.data(), true, 1e-8, type.data(), vm.data(), va.data(), nullptr, nullptr) >= 0;
    if (!solved) collapsed[l] = 1;
    double worst = 1e9;
    for (size_t i = 0; i < nb; ++i) {
      double &v = voltage[i * LANES + l];
      v = solved ? vm[i] : 0;
      if (type[i] != pgg::Bus::DEAD) worst = std::min(worst, v);
    }
    lowest[l] = worst == 1e9 ? 0 : worst;
    for (size_t k = 0; solved && k < nbr; ++k) {  // without a solution, the DC loading stays
      const double limit = rating[k * LANES + l];
      if (!closed[k] || !(limit > 0)) continue;
      double f[4];
      solver.flow(k, vm.data(), va.data(), f);
      loading[k * LANES + l] = MVA * std::sqrt(std::max(f[0] * f[0] + f[1] * f[1], f[2] * f[2] + f[3] * f[3])) / limit;
    }
  }
  void correct(const Topology &t, size_t g, size_t at, size_t stride) {
    const size_t k = t.open.size();
    if (!k) return;
    Vec y(k * g);
    for (size_t r = 0; r < k; ++r) {
      const Branch &br = p.branches[t.open[r]];
      for (size_t j = 0; j < g; ++j) y[r * g + j] = angle[(size_t)br.from * stride + at + j] - angle[(size_t)br.to * stride + at + j];
    }
    pgm_dgetrs(k, g, t.m.data(), k, t.pivot.data(), y.data(), g);
    pgm_dgemm(0, 0, nb, g, k, 1, t.w.data(), k, y.data(), g, 1, &angle[at], stride);
  }
  void measure(const Topology &t, const std::vector<uint32_t> &group, size_t at, size_t stride) {
    for (size_t k = 0; k < nbr; ++k) {
      const Branch &br = p.branches[k];
      const double *f = &angle[(size_t)br.from * stride + at], *e = &angle[(size_t)br.to * stride + at], *limit = row(rating, k);
      double *load = row(loading, k);
      const uint8_t *open = row(branch_out, k);
      for (size_t j = 0; j < group.size(); ++j) {
        const size_t l = group[j];
        load[l] = open[l] || !(limit[l] > 0) ? 0 : std::fabs(MVA * br.b * (f[j] - e[j] - br.shift)) / limit[l];
      }
    }
    if (p.ac) for (size_t j = 0; j < group.size(); ++j) solve_voltages(t, group[j], at + j, stride);
    for (size_t k = 0; k < nbr; ++k) {
      const double *load = row(loading, k);
      double *top = row(peak, k);
      for (uint32_t l : group) top[l] = std::max(top[l], load[l]);
    }
  }

  void solve_network(Tally &tally) {
    for (size_t k = 0; k < nbr; ++k) scale(p.branches[k].effects, p.branches[k].rating, 0.01, row(rating, k));
    for (size_t i = 0; i < ng; ++i) scale(p.generators[i].effects, p.generators[i].mw, 0, row(capacity, i));
    std::fill(demand.begin(), demand.end(), 0.0);
    std::fill(reactive.begin(), reactive.end(), 0.0);
    std::fill(collapsed.begin(), collapsed.end(), 0.0);
    for (const Unit &d : p.loads) {
      std::fill_n(a.data(), lanes, 1 + d.swing * cycle(hour(), d.peak));
      add_effects(d.effects, a.data());
      double *out = row(demand, (size_t)d.bus);
      for (size_t l = 0; l < lanes; ++l) out[l] += d.mw * std::max(0.0, a[l]);
      if (p.ac && d.mvar != 0) for (size_t l = 0; l < lanes; ++l) reactive[(size_t)d.bus * LANES + l] += d.mvar * std::max(0.0, a[l]);
    }
    std::fill(peak.begin(), peak.end(), 0.0);
    std::vector<uint32_t> todo(lanes), next;
    std::iota(todo.begin(), todo.end(), 0u);
    for (int round = 0; !todo.empty(); ++round) {
      // Group lanes by open branches. Flows do not depend on how lanes are grouped.
      std::unordered_map<std::string, size_t> seen;
      std::vector<std::pair<std::string, std::vector<uint32_t>>> groups;
      std::string open(nbr, 0);
      for (uint32_t l : todo) {
        for (size_t k = 0; k < nbr; ++k) open[k] = (char)branch_out[k * LANES + l];
        const auto [it, fresh] = seen.emplace(open, groups.size());
        if (fresh) groups.push_back({open, {}});
        groups[it->second].second.push_back(l);
      }
      // Lanes whose network is still connected are solved together with the intact factors.
      size_t shared = 0;
      const size_t stride = todo.size();
      std::vector<std::pair<const std::vector<uint32_t> *, std::pair<size_t, std::string>>> joined;
      for (const auto &[key, group] : groups) {
        if (cancel && *cancel) throw Cancelled{};
        const Topology &t = topology(key);
        if (t.corrected) {
          dispatch(t, group, shared, stride);
          joined.push_back({&group, {shared, key}});
          shared += group.size();
        }
      }
      if (shared && nbr) {
        std::copy_n(injection.data(), nb * stride, angle.data());
        intact->solve(angle.data(), shared, stride, work);
        for (const auto &[group, where] : joined) {
          const Topology &t = topology(where.second);
          correct(t, group->size(), where.first, stride);
          measure(t, *group, where.first, stride);
        }
      }
      for (const auto &[key, group] : groups) {
        if (cancel && *cancel) throw Cancelled{};
        const Topology &t = topology(key);
        if (t.corrected) continue;
        const size_t g = group.size();
        dispatch(t, group, 0, g);
        std::copy_n(injection.data(), nb * g, angle.data());
        t.solve(angle.data(), g, g, work);
        measure(t, group, 0, g);
      }
      // Protection opens overloaded branches, which moves their flow elsewhere.
      next.clear();
      for (uint32_t l : todo) {
        bool tripped = false;
        for (size_t k = 0; k < nbr; ++k)
          if (p.branches[k].trip > 0 && loading[k * LANES + l] >= p.branches[k].trip) {
            if (round < CASCADE_ROUNDS) branch_out[k * LANES + l] = 1;
            tripped = true;
          }
        if (tripped) next.push_back(l);
      }
      if (round == CASCADE_ROUNDS) { tally.limit_hits += next.size(); break; }
      todo.swap(next);
    }
  }

  void step_temperature() {
    for (size_t k = 0; k < nbr; ++k) {
      const Branch &br = p.branches[k];
      if (!br.thermal) continue;
      pgm_dpow1(lanes, row(loading, k), br.exponent, a.data());
      pgm_dscal(lanes, br.rise, a.data());
      // The lag applies to the rise; temperature is reported with the ambient added.
      if (!step) std::copy_n(a.data(), lanes, row(temperature, k));
      else pgm_drelax_step(lanes, br.decay, a.data(), row(temperature, k));
    }
  }

  double quantity(const Condition &q, size_t l) {
    const size_t at = (size_t)std::max(0, q.element) * LANES + l;
    switch (q.quantity) {
      case pb::BRANCH_LOADING: return peak[at];
      case pb::BRANCH_TEMPERATURE: {
        const Branch &br = p.branches[(size_t)q.element];
        return temperature[at] + (br.ambient >= 0 ? value[(size_t)br.ambient * LANES + l] : br.ambient_c);
      }
      case pb::BRANCH_OUT: return branch_out[at];
      case pb::GENERATOR_OUT: return gen_out[at];
      case pb::GENERATORS_OUT: { int n = 0; for (size_t i = 0; i < ng; ++i) n += gen_out[i * LANES + l]; return n; }
      case pb::BRANCHES_OUT: { int n = 0; for (size_t i = 0; i < nbr; ++i) n += branch_out[i * LANES + l]; return n; }
      case pb::UNSERVED_MW: return q.element < 0 ? total_unserved[l] : bus_unserved[at];
      case pb::DRIVER_VALUE: return value[at];
      case pb::BUS_VOLTAGE: return q.element < 0 ? lowest[l] : voltage[at];
      case pb::VOLTAGE_COLLAPSE: return collapsed[l];
      case pb::GENERATOR_WEAR: return gen_wear[at];
      default: return branch_wear[at];
    }
  }

  void observe() {
    uint8_t *now = row(step_joint, step);
    std::fill_n(now, lanes, (uint8_t)1);
    for (size_t i = 0; i < p.conditions.size(); ++i) {
      const Condition &q = p.conditions[i];
      uint8_t *held = row(holds, i);
      for (size_t l = 0; l < lanes; ++l) {
        const double v = quantity(q, l);
        const uint8_t yes = q.at_least ? v >= q.threshold : v <= q.threshold;
        held[l] = q.when == pb::ANY_STEP ? (uint8_t)(held[l] | yes) : q.when == pb::EVERY_STEP ? (uint8_t)(held[l] & yes) : yes;
        if (i < p.targets) now[l] &= yes;
      }
    }
    for (size_t i = 0; i < nbr * LANES; ++i) highest[i] = std::max(highest[i], peak[i]), branch_ever[i] |= branch_out[i];
    for (size_t i = 0; i < ng * LANES; ++i) gen_ever[i] |= gen_out[i];
    pgm_daxpy(nb * LANES, p.hours, bus_unserved.data(), bus_mwh.data());
    for (size_t i = 0; i < voltage.size(); ++i) least[i] = std::min(least[i], voltage[i]);
    for (size_t l = 0; l < lanes; ++l) collapse_ever[l] |= collapsed[l] != 0;
    if (p.keep_driver_series) std::copy_n(value.data(), nd * LANES, series.data() + step * nd * LANES);
  }

 public:
  Worker(const Problem &q, const Topology &whole, const pgg::AcSolver &ready, const volatile int32_t *stop)
      : p(q), nd(q.drivers.size()), nb(q.buses), nbr(q.branches.size()), ng(q.generators.size()), cancel(stop), input(nd * LANES), deviation(nd * LANES), value(nd * LANES), logw(LANES),
        gen_out(ng * LANES), branch_out(nbr * LANES), gen_ever(ng * LANES), branch_ever(nbr * LANES), gen_wear(ng * LANES), branch_wear(nbr * LANES), capacity(ng * LANES),
        demand(nb * LANES), rating(nbr * LANES), loading(nbr * LANES), peak(nbr * LANES), highest(nbr * LANES), temperature(nbr * LANES), bus_unserved(nb * LANES),
        bus_mwh(nb * LANES), total_unserved(LANES), a(LANES), b(LANES), c(LANES), u(LANES), injection(nb * LANES), angle(nb * LANES), island_need(nb * LANES),
        island_have(nb * LANES), left(nb), log_boost(LANES), change_ratio(LANES), boosted(LANES), solver(ready), reactive(q.ac ? nb * LANES : 0), voltage(reactive.size()),
        lowest(LANES), least(reactive.size()), collapsed(LANES), output(q.ac ? ng * LANES : 0), bus_p(reactive.size()), bus_q(nb), qmin(nb), qmax(nb), vm(nb), va(nb), vp(nb), type(nb), closed(nbr),
        collapse_ever(LANES), series(q.keep_driver_series ? nd * q.steps * LANES : 0), step_joint(q.steps * LANES), holds(q.conditions.size() * LANES), intact(&whole) {}

  void run(size_t block, Tally &t) {
    first = (uint64_t)block * LANES;
    lanes = std::min(LANES, p.scenarios - block * LANES);
    for (Vec *v : {&logw, &highest, &temperature, &bus_unserved, &bus_mwh, &total_unserved, &peak, &loading, &deviation, &log_boost, &collapsed}) std::fill(v->begin(), v->end(), 0.0);
    std::fill(least.begin(), least.end(), 1e9);
    std::fill(collapse_ever.begin(), collapse_ever.end(), (uint8_t)0);
    if (p.boost > 1) {
      pgm_duniform(p.seed, first, lanes, 0, BOOST, u.data());
      for (size_t l = 0; l < lanes; ++l) boosted[l] = u[l] < 0.5;
    }
    std::fill(gen_ever.begin(), gen_ever.end(), (uint8_t)0);
    std::fill(branch_ever.begin(), branch_ever.end(), (uint8_t)0);
    const auto reset = [](const std::vector<Component> &parts, Bytes &out, Vec &wear) {
      for (size_t i = 0; i < parts.size(); ++i) {
        std::fill_n(row(out, i), LANES, (uint8_t)parts[i].starts_out);
        std::fill_n(row(wear, i), LANES, parts[i].initial_wear);
      }
    };
    reset(p.gen_parts, gen_out, gen_wear);
    reset(p.branch_parts, branch_out, branch_wear);
    for (size_t i = 0; i < p.conditions.size(); ++i) std::fill_n(row(holds, i), LANES, (uint8_t)(p.conditions[i].when == pb::EVERY_STEP));

    for (step = 0; step < p.steps; ++step) {
      if (cancel && *cancel) throw Cancelled{};
      step_drivers();
      std::fill(change_ratio.begin(), change_ratio.end(), 1.0);
      for (size_t i = 0; i < ng; ++i) step_component(p.gen_parts[i], row(gen_out, i), row(gen_wear, i), GEN_STATE, GEN_WEAR);
      for (size_t i = 0; i < nbr; ++i) step_component(p.branch_parts[i], row(branch_out, i), row(branch_wear, i), BRANCH_STATE, BRANCH_WEAR_);
      if (p.boost > 1) for (size_t l = 0; l < lanes; ++l) log_boost[l] += std::log(change_ratio[l]);
      if (p.need_network) solve_network(t);
      step_temperature();
      observe();
    }

    pgm_dexp(lanes, logw.data(), c.data());
    // Both halves of the samples are one mixture, so a weight is never above 2 (the balance heuristic).
    if (p.boost > 1) for (size_t l = 0; l < lanes; ++l) c[l] *= 2 / (1 + std::exp(std::min(700.0, log_boost[l])));
    for (size_t l = 0; l < lanes; ++l) {
      bool given = true, joint = true;
      for (size_t i = p.targets; i < p.conditions.size(); ++i) given &= holds[i * LANES + l] != 0;
      t.all.add(c[l]);
      if (!given) { c[l] = 0; continue; }
      const double w = c[l];
      t.given.add(w);
      t.weight += w;
      t.weight2 += w * w;
      t.largest = std::max(t.largest, w);
      for (size_t i = 0; i < p.targets; ++i) {
        const bool held = holds[i * LANES + l] != 0;
        joint &= held;
        if (held) t.targets[i].add(w);
      }
      if (joint) t.joint.add(w);
      if (collapse_ever[l]) t.collapse.add(w);
      double mwh = 0;
      for (size_t i = 0; i < nb; ++i) mwh += bus_mwh[i * LANES + l];
      if (mwh > 1e-9) t.unserved.add(w);
      t.unserved_mwh += w * mwh;
    }
    const auto flags = [&](const uint8_t *x) { double s = 0; for (size_t l = 0; l < lanes; ++l) s += x[l] ? c[l] : 0; return s; };
    for (size_t k = 0; k < p.steps; ++k) t.joint_by_step[k] += flags(row(step_joint, k));
    for (size_t i = 0; i < nb; ++i) t.bus_mwh[i] += pgm_ddot(lanes, c.data(), row(bus_mwh, i));
    if (p.ac) {  // a collapse has no voltage to average
      for (size_t l = 0; l < lanes; ++l) a[l] = collapse_ever[l] ? 0 : c[l];
      for (size_t i = 0; i < nb; ++i) t.voltage[i] += pgm_ddot(lanes, a.data(), row(least, i));
    }
    for (size_t i = 0; i < ng; ++i) t.gen_out[i] += flags(row(gen_ever, i));
    for (size_t i = 0; i < nbr; ++i) {
      t.branch_out[i] += flags(row(branch_ever, i));
      t.peak[i] += pgm_ddot(lanes, c.data(), row(highest, i));
      for (size_t l = 0; l < lanes; ++l) if (highest[i * LANES + l] > 1) t.overload[i] += c[l];
    }
    if (p.keep_driver_series)
      for (size_t k = 0; k < p.steps; ++k)
        for (size_t i = 0; i < nd; ++i) {
          const double *y = series.data() + (k * nd + i) * LANES, mean = p.drivers[i].mean;
          for (size_t l = 0; l < lanes; ++l) {
            const double d = y[l] - mean;  // centred for a more accurate variance
            t.driver_sum[i * p.steps + k] += c[l] * d;
            t.driver_square[i * p.steps + k] += c[l] * d * d;
          }
        }
  }
};

// --- estimates ------------------------------------------------------------------------------------------

// An unconditional probability. The weights average 1 in truth, so how far these samples miss 1 tells how far the
// event's share is likely to be off too (a control variate). Without weights this is the plain share.
pb::Estimate share(const Pair &event, const Pair &all) {
  pb::Estimate e;
  const double n = (double)all.n, mean = all.w / n, p = event.w / n;
  const double spread = all.w2 / n - mean * mean, together = event.w2 / n - p * mean, slope = spread > 1e-12 ? together / spread : 0;
  e.events = (uint32_t)event.n;
  e.probability = std::min(1.0, std::max(0.0, p - slope * (mean - 1)));
  e.standard_error = std::sqrt(std::max(0.0, event.w2 / n - p * p - slope * together) / n);
  return e;
}

// With givens this is a ratio of two weighted means.
pb::Estimate ratio(const Problem &p, const Pair &event, const Pair &given, const Pair &all, double effective) {
  pb::Estimate e;
  e.events = (uint32_t)event.n;
  if (p.conditions.size() > p.targets) {
    if (given.w <= 0) { e.upper_95 = 1; return e; }
    const double q = event.w / given.w;
    e.probability = q;
    e.standard_error = std::sqrt(std::max(0.0, event.w2 * (1 - 2 * q) + q * q * given.w2)) / given.w;
  } else {
    e = share(event, all);
  }
  if (!event.n) e.upper_95 = effective > 0 ? std::min(1.0, 3 / effective) : 1;
  return e;
}

pb::Result summarize(const Problem &p, const Tally &t) {
  pb::Result r;
  const double w = t.weight, ess = t.weight2 > 0 ? w * w / t.weight2 : 0;
  r.joint = ratio(p, t.joint, t.given, t.all, ess);
  for (const Pair &x : t.targets) r.targets.push_back(ratio(p, x, t.given, t.all, ess));
  r.given = share(t.given, t.all);
  if (p.conditions.size() > p.targets) {
    if (!t.given.n) r.given.upper_95 = std::min(1.0, 3.0 / (double)p.scenarios);
  } else {
    r.given.probability = 1;
  }
  r.effective_samples = ess;
  r.scenarios = (uint32_t)p.scenarios;
  r.cascade_limit_hits = (uint32_t)std::min<uint64_t>(t.limit_hits, UINT32_MAX);
  if (w <= 0) return r;  // no scenario met the givens
  r.largest_weight_share = t.largest / w;
  for (double x : t.joint_by_step) r.joint_by_step.push_back(x / w);
  for (size_t i = 0; i < p.branches.size(); ++i) {
    pb::BranchResult b;
    b.id = p.branch_parts[i].id;
    b.mean_peak_loading = t.peak[i] / w;
    b.overload_probability = t.overload[i] / w;
    b.out_probability = t.branch_out[i] / w;
    r.branches.push_back(b);
  }
  for (size_t i = 0; i < p.generators.size(); ++i) {
    pb::GeneratorResult g;
    g.id = p.gen_parts[i].id;
    g.out_probability = t.gen_out[i] / w;
    r.generators.push_back(g);
  }
  for (size_t i = 0; i < p.buses; ++i) {
    pb::BusResult b;
    b.id = p.bus_ids[i];
    b.expected_unserved_mwh = t.bus_mwh[i] / w;
    if (p.ac && t.collapse.n < t.given.n) b.mean_lowest_voltage = t.voltage[i] / (w - t.collapse.w);
    r.buses.push_back(b);
  }
  if (p.keep_driver_series) {
    r.drivers.resize(p.drivers.size());  // in the order of the study
    for (size_t i = 0; i < p.drivers.size(); ++i) {
      pb::DriverResult &d = r.drivers[p.drivers[i].place];
      d.id = p.drivers[i].id;
      for (size_t k = 0; k < p.steps; ++k) {
        const double m = t.driver_sum[i * p.steps + k] / w;
        d.mean.push_back(p.drivers[i].mean + m);
        d.sd.push_back(std::sqrt(std::max(0.0, t.driver_square[i * p.steps + k] / w - m * m)));
      }
    }
  }
  r.expected_unserved_mwh = t.unserved_mwh / w;
  r.unserved = ratio(p, t.unserved, t.given, t.all, ess);
  if (p.ac) r.collapse = ratio(p, t.collapse, t.given, t.all, ess);
  return r;
}

// A solver whose pivot order is settled by the unloaded network, so that every thread computes the same numbers.
pgg::AcSolver prepare(const Problem &p) {
  std::vector<int32_t> from, to;
  for (const Branch &b : p.branches) from.push_back(b.from), to.push_back(b.to);
  pgg::AcSolver solver(p.buses, from, to, p.admittance, Vec(p.buses, 0), p.shunt);
  std::vector<int> island;
  Bytes met((size_t)pgg::islands(p.buses, from.size(), from.data(), to.data(), nullptr, island), 0);
  std::vector<pgg::Bus> type(p.buses, pgg::Bus::DEAD);
  std::vector<uint8_t> made(p.buses, 0);
  for (const Unit &g : p.generators) made[(size_t)g.bus] = 1;
  Vec p0(p.buses, 1e-3), q0(p.buses, 0), vm(p.buses, 1), va(p.buses, 0);
  for (size_t i = 0; i < p.buses; ++i) if (made[i] && !met[(size_t)island[i]]) met[(size_t)island[i]] = 1, type[i] = pgg::Bus::REF;
  for (size_t i = 0; i < p.buses; ++i) if (type[i] != pgg::Bus::REF && met[(size_t)island[i]]) type[i] = made[i] ? pgg::Bus::PV : pgg::Bus::PQ;
  solver.solve(p0.data(), q0.data(), nullptr, nullptr, false, 1e-8, type.data(), vm.data(), va.data(), nullptr, nullptr);
  solver.freeze();
  return solver;
}

template <size_t LANES> pb::Result simulate(const Problem &p, int threads, const volatile int32_t *cancel) {
  const auto start = std::chrono::steady_clock::now();
  const size_t blocks = (p.scenarios + LANES - 1) / LANES;
  if (threads <= 0) threads = (int)std::max(1u, std::thread::hardware_concurrency());
  const size_t count = std::min<size_t>((size_t)std::min(threads, 1024), blocks);

  // Blocks join fixed groups of consecutive blocks, so partial sums, and the result, ignore thread timing.
  const size_t groups = std::min<size_t>(blocks, 256);
  const std::unique_ptr<Topology> intact = solve_topology(p, std::string(p.branches.size(), 0), nullptr);
  const pgg::AcSolver ready = p.ac ? prepare(p) : pgg::AcSolver();
  std::vector<std::unique_ptr<Tally>> partial(groups);
  std::atomic<size_t> next{0};
  std::atomic<bool> stop{false}, cancelled{false};
  std::vector<std::string> errors(count);
  const auto work = [&](size_t id) {
    try {
      Worker<LANES> worker(p, *intact, ready, cancel);
      for (size_t g; !stop && (g = next++) < groups;) {
        auto tally = std::make_unique<Tally>(p);
        for (size_t b = g * blocks / groups; b < (g + 1) * blocks / groups && !stop; ++b) worker.run(b, *tally);
        partial[g] = std::move(tally);
      }
    } catch (const Cancelled &) {
      cancelled = stop = true;
    } catch (const std::exception &e) {
      errors[id] = e.what();
      stop = true;
    }
  };
  std::vector<std::thread> pool;
  try {
    for (size_t i = 1; i < count; ++i) pool.emplace_back(work, i);
  } catch (const std::system_error &) {  // carry on with the threads that did start
  }
  work(0);
  for (std::thread &t : pool) t.join();
  for (const std::string &e : errors) if (!e.empty()) throw std::runtime_error(e);
  if (cancelled) throw Cancelled{};

  Tally total(p);
  for (const auto &t : partial) total.add(*t);
  pb::Result r = summarize(p, total);
  r.elapsed_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  r.threads = (uint32_t)(pool.size() + 1);
  r.instruction_set = pgm_isa_name(pgm_get_isa());
  return r;
}

pb::Result run(const pb::Study &study, int threads, const volatile int32_t *cancel) {
  const Problem p(study);
  const size_t size = p.buses + p.branches.size();
  return size <= SMALL_NETWORK ? simulate<SMALL_NETWORK_LANES>(p, threads, cancel) : size <= LARGE_NETWORK ? simulate<LARGE_NETWORK_LANES>(p, threads, cancel) : simulate<HUGE_NETWORK_LANES>(p, threads, cancel);
}

int give(const std::string &s, int code, uint8_t **out, size_t *size) {
  *out = (uint8_t *)malloc(s.size() + 1);
  if (!*out) { *size = 0; return PGMC_FAILED; }
  memcpy(*out, s.data(), s.size());
  *size = s.size();
  return code;
}

pb::Study decode(const uint8_t *data, size_t size) {
  pb::Study s;
  pb::Reader r(data, size);
  s.read(r);
  if (!r.ok) throw Invalid("The study file is damaged or is not a study");
  return s;
}

template <class F> int guard(F f, uint8_t **out, size_t *size) {
  try {
    return give(f(), PGMC_OK, out, size);
  } catch (const Invalid &e) {
    return give(e.what(), PGMC_INVALID, out, size);
  } catch (const Cancelled &) {
    return give("Cancelled", PGMC_CANCELLED, out, size);
  } catch (const std::bad_alloc &) {
    return give("Not enough memory", PGMC_FAILED, out, size);
  } catch (const std::exception &e) {
    return give(e.what(), PGMC_FAILED, out, size);
  }
}

}  // namespace

extern "C" {
int pgmc_run(const uint8_t *study, size_t size, int threads, const volatile int32_t *cancel, uint8_t **out, size_t *out_size) {
  return guard([&] { pb::Writer w; run(decode(study, size), threads, cancel).write(w); return w.out; }, out, out_size);
}
int pgmc_echo(const uint8_t *study, size_t size, uint8_t **out, size_t *out_size) {
  return guard([&] { pb::Writer w; decode(study, size).write(w); return w.out; }, out, out_size);
}
void pgmc_free(uint8_t *p) { free(p); }
}
