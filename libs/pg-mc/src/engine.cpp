// Scenarios run in blocks. Arrays inside a block are [item * LANES + lane]. Random numbers depend
// only on (seed, scenario, step, element id) and block sums are merged in block order, so the answer does
// not depend on threads, and adding an element does not change the draws of the others.
#include <pgmath/pgmath.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <system_error>
#include <thread>
#include <unordered_map>

#include "network.hpp"
#include "pgmc/pgmc.h"
#include "pgprob/pgprob.h"
#include "study.pb.hpp"

namespace {

using Vec = std::vector<double>;
using Bytes = std::vector<uint8_t>;
// Scenarios per block. A block's arrays should fit in the L2 cache; otherwise threads compete for memory
// bandwidth, and on the desktop more than four of them gain almost nothing. The choice depends on the study only.
constexpr size_t MAX_BUSES = 20000, MAX_ITEMS = 50000, MAX_DRIVERS = 64, MAX_STEPS = 8784;
constexpr double MAX_WORK = 2e11;  // scenarios * steps * elements
constexpr int CASCADE_ROUNDS = 20;
constexpr double MVA = 100;
constexpr double SCORES = 8.5;           // tables by normal score run from -SCORES to SCORES
constexpr size_t TABLE = 4097;
constexpr size_t MAX_SAMPLES = 1 << 16;  // scenarios kept to describe ranges and responses
constexpr size_t MAX_PATHS = 4096;       // of these, with every step
constexpr int QUANTILES = 41, BINS = 20;
constexpr size_t MAX_REGIMES = 8, MAX_DRAWS = 10000, FACTOR_BINS = 12;
constexpr double YEAR = 365.25;
// Separate random streams; element ids use the low 28 bits.
enum Stream : uint32_t { DRIVER = 1u << 28, GEN_STATE = 2u << 28, GEN_WEAR = 3u << 28, BRANCH_STATE = 4u << 28, BRANCH_WEAR_ = 5u << 28, BOOST = 6u << 28, WEATHER = 7u << 28 };

struct Invalid : std::runtime_error { using runtime_error::runtime_error; };
struct Cancelled {};

// --- the study, checked and with ids replaced by indexes -----------------------------------

struct Effect { int driver; double coefficient, reference; uint32_t side; int uncertain; };  // uncertain: -1 = none
struct Component {  // the reliability part of a generator or branch
  uint32_t id;
  bool can_change, starts_out, wears, steady;  // steady: the failure rate never changes
  double log_rate, repair_rate, initial_wear, drift, sigma, wear_effect;
  double fail, fix;  // chances within a step, if steady
  double limit, drift_error;
  int uncertain;  // of the log rate
  std::shared_ptr<const Vec> rise;  // gamma process: the wear of a step by normal score
  std::vector<Effect> effects;
};
struct Branch { int from, to; double b, shift, rating, trip; bool thermal; int ambient; double ambient_c, rise, decay, exponent; std::vector<Effect> effects; };
struct Unit { int bus; double mw; std::vector<Effect> effects; double swing, peak, mvar; };
struct Control { double voltage, qmin, qmax; bool holds; };  // a generator's reactive power
struct Driver {
  uint32_t id; size_t place; double mean, swing, peak, sigma, b, start, shift; bool fixed; Vec observed;
  Vec shape;  // deviation by normal score, if it is not Gaussian; sigma is then 1
  double yearly, yearly_peak, spread, spread_peak;
  Vec level, sd, memory;  // by regime; sd: long-run
  Vec start_level, start_sd;  // of the deviation once the regimes have been running for long
  Vec garch;              // c0, alpha, beta, gamma for a mean variance of 1
  int uncertain;
  double score(double deviation) const {  // the inverse of the table
    const size_t i = (size_t)std::min<std::ptrdiff_t>(std::max<std::ptrdiff_t>(std::upper_bound(shape.begin(), shape.end(), deviation) - shape.begin(), 1), (std::ptrdiff_t)TABLE - 1);
    const double low = shape[i - 1], high = shape[i], part = high > low ? std::min(1.0, std::max(0.0, (deviation - low) / (high - low))) : 0;
    return -SCORES + 2 * SCORES * ((double)(i - 1) + part) / (TABLE - 1);
  }
};
struct Condition { uint32_t quantity; int element; double low, high; uint32_t when; };  // holds while low <= value <= high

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
  size_t regimes = 0;
  int start_regime = -1;
  Vec move, share;                      // cumulative: [from][to] for one step, and the long-run shares in every row
  Vec chance, part;                     // the same, not cumulative; part: one row
  size_t draws = 0;
  std::vector<Vec> uncertain;           // [parameter][draw]
  bool need_network, keep_driver_series, can_trip = false;
  Bytes has_load;                       // per bus
  std::vector<uint32_t> bus_ids;

  explicit Problem(const pb::Study &s);

 private:
  std::unordered_map<uint32_t, int> bus_at, driver_at, uncertain_at;
  std::vector<std::pair<std::pair<double, double>, std::shared_ptr<const Vec>>> rises;  // many components wear alike

  static Vec scores() { Vec z(TABLE); for (size_t i = 0; i < TABLE; ++i) z[i] = -SCORES + 2 * SCORES * (double)i / (TABLE - 1); return z; }
  static Vec tabulate(const pb::Distribution &d, const std::string &who) {
    Vec z = scores();
    if (d.family == pb::EMPIRICAL) {
      const size_t n = d.quantiles.size();
      require(n >= 2 && n <= 10001, who + ": an empirical distribution needs 2 to 10,001 quantiles");
      for (size_t i = 0; i < n; ++i) {
        range(d.quantiles[i], -1e9, 1e9, who + ": quantile");
        require(!i || d.quantiles[i] >= d.quantiles[i - 1], who + ": the quantiles must ascend");
      }
      pgm_dnorm_cdf(TABLE, z.data(), z.data());
      pgm_dlut(TABLE, z.data(), 0, (double)(n - 1), n, d.quantiles.data(), z.data());
      return z;
    }
    const int families[] = {PGP_NORMAL, PGP_LOGNORMAL, PGP_WEIBULL, PGP_GAMMA, PGP_GUMBEL, PGP_GEV, PGP_GPD, PGP_STUDENT};
    require(d.family < pb::EMPIRICAL, who + ": unknown distribution");
    const pgp_dist f{families[d.family], range(d.location, -1e9, 1e9, who + ": location"), range(d.scale, 0, 1e9, who + ": scale"), range(d.shape, -1e6, 1e6, who + ": shape")};
    require(pgp_valid(&f), who + ": the scale and shape do not make a distribution");
    Vec out(TABLE);
    pgp_from_normal(&f, TABLE, z.data(), out.data());
    for (double &v : out) v = std::min(1e12, std::max(-1e12, v));  // an endless tail ends somewhere
    return out;
  }

  static void require(bool ok, const std::string &message) { if (!ok) throw Invalid(message); }
  static double range(double v, double lo, double hi, const std::string &what) {
    if (!(v >= lo && v <= hi)) throw Invalid(what + " must be between " + number(lo) + " and " + number(hi) + ", not " + number(v));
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
  int draws_of(uint32_t id, const std::string &who) const { return id ? find(uncertain_at, id, who + ": uncertain") : -1; }
  void read_uncertain(const std::vector<pb::Uncertain> &in) {
    uncertain_at = index(in, "uncertain number", 4096);
    for (const pb::Uncertain &u : in) {
      const std::string who = "Uncertain number " + u.name;
      require(!u.draws.empty() && u.draws.size() <= MAX_DRAWS, who + ": needs 1 to " + std::to_string(MAX_DRAWS) + " draws");
      require(uncertain.empty() || u.draws.size() == draws, who + ": every uncertain number needs the same number of draws");
      for (double v : u.draws) range(v, -1e9, 1e9, who + ": draw");
      draws = u.draws.size();
      uncertain.push_back(u.draws);
    }
    require(!draws || scenarios >= 20 * draws, "Use at least 20 scenarios for each of the " + std::to_string(draws) + " draws of the uncertain numbers");
    require((double)draws * (double)uncertain.size() <= 1e7, "Too many draws of uncertain numbers");
  }
  static Vec times(size_t k, const Vec &a, const Vec &b) {
    Vec c(k * k, 0);
    for (size_t i = 0; i < k; ++i) for (size_t m = 0; m < k; ++m) for (size_t j = 0; j < k; ++j) c[i * k + j] += a[i * k + m] * b[m * k + j];
    return c;
  }
  static void tidy(size_t k, Vec &a) {  // rows sum to 1
    for (size_t i = 0; i < k; ++i) {
      double sum = 0;
      for (size_t j = 0; j < k; ++j) sum += a[i * k + j];
      for (size_t j = 0; j < k; ++j) a[i * k + j] /= sum;
    }
  }
  static Vec solve(size_t k, Vec a, Vec x, const std::string &problem) {
    std::vector<size_t> pivot(k);
    require(pgm_dgetrf(k, a.data(), k, pivot.data()) == 0, problem);
    pgm_dgetrs(k, 1, a.data(), k, pivot.data(), x.data(), 1);
    return x;
  }
  // Chances after one step of regimes that change at any time: the exponential of the matrix of rates. The series of
  // exp(top t I + Q t) has no negative terms, so no accuracy is lost.
  Vec chances_in_time(const pb::Study &s) {
    const size_t k = regimes;
    Vec rate(k * k, 0);
    double top = 0;
    for (size_t i = 0; i < k; ++i) {
      const pb::Regime &r = s.regimes[i];
      const double stay = range(r.days, 1e-3, 1e6, "Regime " + r.name + ": days") * 24;
      double sum = 0;
      for (size_t j = 0; j < k; ++j) if (j != i) sum += rate[i * k + j] = r.next.empty() ? 1 : r.next[j];
      require(k == 1 || sum > 0, "Regime " + r.name + ": no regime can follow it");
      for (size_t j = 0; j < k; ++j) if (j != i) rate[i * k + j] /= sum * stay;
      if (k > 1) top = std::max(top, 1 / stay);
    }
    for (size_t i = 0; i < k; ++i) {
      double out = 0;
      for (size_t j = 0; j < k; ++j) out += rate[i * k + j];
      rate[i * k + i] = top - out;
    }
    int halvings = 0;
    double t = hours;
    while (top * t > 0.5) t /= 2, ++halvings;
    Vec term(k * k, 0), sum(k * k, 0);
    for (size_t i = 0; i < k; ++i) term[i * k + i] = sum[i * k + i] = 1;
    for (int n = 1; n < 20; ++n) {
      term = times(k, term, rate);
      for (size_t i = 0; i < k * k; ++i) term[i] *= t / n, sum[i] += term[i];
    }
    tidy(k, sum);
    for (int i = 0; i < halvings; ++i) sum = times(k, sum, sum), tidy(k, sum);
    return sum;
  }
  // The same for regimes that change every `every` hours.
  Vec chances_in_steps(const pb::Study &s, double every) {
    const size_t k = regimes;
    const double many = std::round(hours / every);
    require(many >= 1 && std::fabs(many * every - hours) < 1e-9 * hours, "The regimes change every " + number(every) + " h, so the step must be a multiple of that");
    Vec once, out(k * k, 0);
    for (const pb::Regime &r : s.regimes) {
      require(r.next.size() == k && std::accumulate(r.next.begin(), r.next.end(), 0.0) > 0, "Regime " + r.name + ": give the chance of every regime after " + number(every) + " h");
      once.insert(once.end(), r.next.begin(), r.next.end());
    }
    tidy(k, once);
    for (size_t i = 0; i < k; ++i) out[i * k + i] = 1;
    for (int n = (int)many; n; n >>= 1, once = times(k, once, once), tidy(k, once)) if (n & 1) out = times(k, out, once), tidy(k, out);
    return out;
  }
  void read_regimes(const pb::Study &s) {
    const size_t k = regimes = s.regimes.size();
    require(k <= MAX_REGIMES, "At most " + std::to_string(MAX_REGIMES) + " regimes");
    require(s.start_regime <= k, "The regime at the start does not exist");
    start_regime = (int)s.start_regime - 1;
    if (!k) return;
    for (const pb::Regime &r : s.regimes) {
      require(r.next.empty() || r.next.size() == k, "Regime " + r.name + ": give a chance for each regime to come next");
      for (double v : r.next) range(v, 0, 1e9, "Regime " + r.name + ": chance of the next regime");
    }
    const double every = range(s.regime_hours, 0, 168, "Hours between changes of the regime");
    chance = every > 0 ? chances_in_steps(s, every) : chances_in_time(s);
    // The long-run shares x solve x P = x: the last equation is replaced by their sum.
    Vec a(k * k), one(k, 0);
    double scale = 0;
    for (size_t i = 0; i < k; ++i) scale = std::max(scale, 1 - chance[i * k + i]);
    for (size_t i = 0; i < k; ++i) for (size_t j = 0; j < k; ++j) a[j * k + i] = j + 1 == k ? 1 : (chance[i * k + j] - (i == j)) / (scale > 0 ? scale : 1);
    one[k - 1] = 1;
    part = solve(k, a, one, "The regimes fall into groups that never meet");
    for (double &v : part) v = std::max(0.0, v);
    for (size_t i = 0; i < k; ++i) share.insert(share.end(), part.begin(), part.end());
    move = chance;
    for (Vec *m : {&move, &share}) for (size_t i = 0; i < k; ++i) for (size_t j = 1; j < k; ++j) (*m)[i * k + j] += (*m)[i * k + j - 1];
  }
  // Mean and spread of the deviation in each regime after a long time. The deviation lags behind the regime, so they differ from
  // the regime's own level and sigma. With x' = a + b x + noise, the parts m_j = E[x; regime j] and s_j = E[x^2; j] solve
  // linear equations.
  void settle(Driver &d, const std::string &who) const {
    const size_t k = regimes;
    Vec first(k * k), second(k * k), m(k, 0), s(k, 0);
    for (size_t j = 0; j < k; ++j)
      for (size_t i = 0; i < k; ++i) {
        const double b = d.memory[j], from = chance[i * k + j];
        first[j * k + i] = (i == j) - b * from;
        second[j * k + i] = (i == j) - b * b * from;
        m[j] += from * part[i] * d.level[j] * (1 - b);
      }
    m = solve(k, first, m, who + ": its regimes never settle");
    for (size_t j = 0; j < k; ++j) {
      const double b = d.memory[j], shift = d.level[j] * (1 - b), noise = d.sd[j] * d.sd[j] * (1 - b * b);
      for (size_t i = 0; i < k; ++i) s[j] += chance[i * k + j] * (part[i] * (shift * shift + noise) + 2 * shift * b * m[i]);
    }
    s = solve(k, second, s, who + ": its regimes never settle");
    for (size_t j = 0; j < k; ++j) {
      const bool met = part[j] > 1e-12;
      const double mean = met ? m[j] / part[j] : d.level[j];
      d.start_level.push_back(mean);
      d.start_sd.push_back(met ? std::sqrt(std::max(0.0, s[j] / part[j] - mean * mean)) : d.sd[j]);
    }
  }
  void read_movement(const pb::Driver &d, const std::string &who, Driver &out) {
    out.yearly = range(d.yearly_swing, -1e9, 1e9, who + ": yearly swing");
    out.yearly_peak = range(d.yearly_peak_day, 0, 366, who + ": day of the yearly peak");
    out.spread = range(d.spread_swing, -0.99, 0.99, who + ": yearly change of the spread");
    out.spread_peak = range(d.spread_peak_day, 0, 366, who + ": day of the largest spread");
    out.uncertain = draws_of(d.uncertain, who);
    const pb::Garch &g = d.garch;
    const bool clustered = g.alpha != 0 || g.beta != 0 || g.gamma != 0;
    require((d.distribution.family != pb::NORMAL) + !d.regimes.empty() + clustered <= 1, who + ": use only one of a distribution, regimes and GARCH");
    require(d.observed.empty() || (d.regimes.empty() && !clustered), who + ": an observed driver cannot have regimes or GARCH");
    if (!d.regimes.empty()) {
      require(d.regimes.size() == regimes, who + ": needs one entry for each regime of the study");
      double mean_memory = 0;
      for (size_t i = 0; i < regimes; ++i) {
        const pb::DriverRegime &r = d.regimes[i];
        out.level.push_back(range(r.level, -1e9, 1e9, who + ": level in a regime"));
        out.sd.push_back(range(r.sigma, 0, 1e9, who + ": sigma in a regime"));
        const double tau = range(r.reversion_hours, 0, 1e6, who + ": reversion hours in a regime");
        out.memory.push_back(tau > 0 ? std::exp(-hours / tau) : 0);
        mean_memory += out.memory[i] * part[i];
      }
      out.b = mean_memory;  // only for correlations at the start
      settle(out, who);
    }
    if (clustered) {
      const double alpha = range(g.alpha, 0, 1, who + ": GARCH alpha"), beta = range(g.beta, 0, 1, who + ": GARCH beta"), gamma = range(g.gamma, -1, 2, who + ": GARCH gamma");
      require(alpha + gamma >= 0 && alpha + beta + gamma / 2 < 1, who + ": GARCH needs alpha + gamma of at least 0 and alpha + beta + gamma / 2 below 1");
      require(std::fabs(g.hours - hours) < 1e-9 * hours, who + ": its GARCH was fitted to steps of " + number(g.hours) + " h; set the study to the same step");
      out.garch = {1 - alpha - beta - gamma / 2, alpha, beta, gamma};
    }
  }
  std::vector<Effect> effects(const std::vector<pb::Effect> &in, const std::string &who) {
    require(in.size() <= 32, who + ": at most 32 effects");
    std::vector<Effect> out;
    for (const pb::Effect &e : in) {
      require(e.side <= pb::BELOW, who + ": unknown effect side");
      out.push_back({find(driver_at, e.driver, who + ": effect"), range(e.coefficient, -1e6, 1e6, who + ": effect coefficient"),
                     range(e.reference, -1e9, 1e9, who + ": effect reference"), e.side, draws_of(e.uncertain, who + ": effect")});
    }
    return out;
  }
  Component component(uint32_t id, const pb::Reliability &r, const std::string &who) {
    Component c;
    const double rate = range(r.failures_per_year, 0, 1e6, who + ": failures per year") / 8760;
    const double repair = range(r.repair_hours, 0, 1e6, who + ": repair hours");
    c.id = id;
    c.starts_out = r.starts_out;
    c.limit = range(r.wear_limit, 0, 1e6, who + ": wear limit");
    c.can_change = rate > 0 || ((r.starts_out || c.limit > 0) && repair > 0);
    c.log_rate = rate > 0 ? std::log(rate) : -745;
    c.repair_rate = repair > 0 ? 1 / repair : 0;
    c.effects = effects(r.effects, who);
    c.initial_wear = range(r.initial_wear, -1e6, 1e6, who + ": initial wear");
    c.drift = range(r.wear_per_day, -1e6, 1e6, who + ": wear per day") / 24 * hours;
    c.sigma = range(r.wear_sigma, 0, 1e6, who + ": wear sigma") * std::sqrt(hours / 24);
    c.wear_effect = range(r.wear_effect, -1e3, 1e3, who + ": wear effect");
    c.wears = c.initial_wear != 0 || c.drift != 0 || c.sigma > 0;
    c.drift_error = range(r.wear_per_day_error, 0, 1e6, who + ": error of the wear per day") / 24 * hours;
    c.wears |= c.drift_error > 0;
    require(r.wear_process <= pb::GAMMA_PROCESS, who + ": unknown wear process");
    if (r.wear_process == pb::GAMMA_PROCESS && (c.wears || c.limit > 0)) {
      require(c.drift > 0 && c.sigma > 0, who + ": wear that never falls needs a positive wear per day and wear sigma");
      for (const auto &[key, table] : rises) if (key == std::make_pair(c.drift, c.sigma)) c.rise = table;
      if (!c.rise) {
        const pgp_dist f{PGP_GAMMA, 0, c.sigma * c.sigma / c.drift, c.drift * c.drift / (c.sigma * c.sigma)};
        require(pgp_valid(&f), who + ": the wear sigma is too large or too small for the wear per day");
        const Vec z = scores();
        Vec table(TABLE);
        pgp_from_normal(&f, TABLE, z.data(), table.data());
        c.rise = std::make_shared<const Vec>(std::move(table));
        rises.push_back({{c.drift, c.sigma}, c.rise});
      }
    }
    c.uncertain = draws_of(r.uncertain, who);
    c.steady = c.effects.empty() && (!c.wears || c.wear_effect == 0) && c.uncertain < 0;
    c.fail = c.log_rate;
    if (c.can_change) pgm_dmarkov_rates(1, c.repair_rate, hours, &c.fail, &c.fix);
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
      require(c.quantity <= pb::REGIME && c.comparison <= pb::BETWEEN && c.when <= pb::LAST_STEP, who + ": unknown option");
      const double threshold = range(c.threshold, -1e12, 1e12, who + ": threshold"), upper = range(c.upper, -1e12, 1e12, who + ": upper threshold");
      require(c.comparison != pb::BETWEEN || threshold <= upper, who + ": the lower threshold is above the upper one");
      Condition out{c.quantity, -1, c.comparison == pb::AT_MOST ? -INFINITY : threshold, c.comparison == pb::AT_LEAST ? INFINITY : c.comparison == pb::AT_MOST ? threshold : upper, c.when};
      switch (c.quantity) {
        case pb::GENERATORS_OUT: case pb::BRANCHES_OUT: case pb::VOLTAGE_COLLAPSE: break;
        case pb::REGIME: require(regimes > 0, who + ": this study has no regimes"); break;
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

  read_uncertain(s.uncertain);
  read_regimes(s);
  index(s.drivers, "driver", MAX_DRIVERS);
  for (int pass = 0; pass < 2; ++pass)
    for (const pb::Driver &d : s.drivers) {
      if (d.observed.empty() != (pass == 1)) continue;
      const std::string who = "Driver " + d.name;
      Driver out{d.id, (size_t)(&d - s.drivers.data()), range(d.mean, -1e9, 1e9, who + ": mean"), range(d.daily_swing, -1e9, 1e9, who + ": daily swing"), range(d.peak_hour, 0, 24, who + ": peak hour"),
                 range(d.sigma, 0, 1e9, who + ": sigma"), 0, range(d.start_deviation, -1e9, 1e9, who + ": start deviation"), range(d.shift, -10, 10, who + ": shift"),
                 d.fixed_start, d.observed, {}, 0, 0, 0, 0, {}, {}, {}, {}, {}, {}, -1};
      if (d.distribution.family != pb::NORMAL) out.shape = tabulate(d.distribution, who), out.sigma = 1, out.start = out.score(out.start);
      const double tau = range(d.reversion_hours, 0, 1e6, who + ": reversion hours");
      out.b = tau > 0 ? std::exp(-hours / tau) : 0;
      read_movement(d, who, out);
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
  has_load.assign(buses, 0);
  for (const Unit &l : loads) has_load[(size_t)l.bus] = 1;
  for (const Branch &b : branches) can_trip |= b.trip > 0;
  need_network = !branches.empty() || !loads.empty();
  keep_driver_series = n * steps <= 4096;
  require((double)scenarios * (double)steps * (double)(buses + branches.size() + generators.size() + loads.size() + n) * (ac ? 20 : 1) <= MAX_WORK,
          "This run is too large. Use fewer scenarios or steps.");
}

// --- network -----------------------------------------------------------------------------------

// Bus angles for one set of open branches. Without losing connection, opening branches changes the intact
// network's solution X q by a term of low rank (the Woodbury identity):
//   angles = X q + W M^-1 A' X q,   W = X A,   M = diag(1/b) - A' X A
// where A has one column per open branch. An open phase shifter also stops injecting b * shift at its ends, which moves
// the angles by -W (b * shift). If the network splits, its matrix is factored again.
struct Topology {
  std::vector<int> island;  // per bus
  int islands = 0;
  bool corrected = false;   // use the intact factors with the correction below
  std::vector<int32_t> open;
  Vec shift, before;        // what the open branches' phase shifts injected, and the angle that made across each of them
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

std::unique_ptr<Topology> solve_topology(const Problem &p, const std::string &open, const Topology *intact) {  // open: bytes of int32
  auto t = std::make_unique<Topology>();
  const size_t n = p.buses, count = p.branches.size();
  std::vector<int32_t> from(count), to(count);
  Vec y(count);
  Bytes on(count, 1);
  t->open.resize(open.size() / sizeof(int32_t));
  if (!open.empty()) memcpy(t->open.data(), open.data(), open.size());
  for (int32_t k : t->open) on[(size_t)k] = 0;
  for (size_t k = 0; k < count; ++k) {
    from[k] = p.branches[k].from; to[k] = p.branches[k].to; y[k] = p.branches[k].b;
  }
  t->islands = pgg::islands(n, count, from.data(), to.data(), on.data(), t->island);
  const size_t k = t->open.size();
  if (intact && t->islands == intact->islands && k <= MAX_CORRECTION) {
    t->corrected = true;
    t->w.assign(n * k, 0);
    t->m.resize(k * k);
    t->pivot.resize(k);
    if (!k) return t;
    for (size_t c = 0; c < k; ++c) t->w[(size_t)from[(size_t)t->open[c]] * k + c] += 1, t->w[(size_t)to[(size_t)t->open[c]] * k + c] -= 1;
    Vec work;
    intact->solve(t->w.data(), k, k, work);
    for (int32_t o : t->open) t->shift.push_back(p.branches[(size_t)o].b * p.branches[(size_t)o].shift);
    t->before.assign(k, 0);
    for (size_t r = 0; r < k; ++r) {
      const Branch &br = p.branches[(size_t)t->open[r]];
      for (size_t c = 0; c < k; ++c) {
        const double across = t->w[(size_t)br.from * k + c] - t->w[(size_t)br.to * k + c];
        t->before[r] += across * t->shift[c];
        t->m[r * k + c] = (r == c ? 1 / br.b : 0) - across;
      }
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
  Vec voltage, joint_by_step, peak, overload, branch_out, gen_out, branch_joint, gen_joint, bus_mwh, driver_sum, driver_square;
  uint64_t limit_hits = 0;
  std::vector<Pair> draw_all, draw_given, draw_joint;  // by draw of the uncertain numbers

  explicit Tally(const Problem &p)
      : targets(p.targets), voltage(p.ac ? p.buses : 0), joint_by_step(p.steps), peak(p.branches.size()), overload(p.branches.size()), branch_out(p.branches.size()), gen_out(p.generators.size()),
        branch_joint(p.branches.size()), gen_joint(p.generators.size()),
        bus_mwh(p.buses), driver_sum(p.keep_driver_series ? p.drivers.size() * p.steps : 0), driver_square(driver_sum.size()),
        draw_all(p.draws), draw_given(p.draws), draw_joint(p.draws) {}
  void add(const Tally &o) {
    all.add(o.all); given.add(o.given); joint.add(o.joint); unserved.add(o.unserved); collapse.add(o.collapse);
    for (size_t i = 0; i < targets.size(); ++i) targets[i].add(o.targets[i]);
    for (size_t i = 0; i < draw_all.size(); ++i) draw_all[i].add(o.draw_all[i]), draw_given[i].add(o.draw_given[i]), draw_joint[i].add(o.draw_joint[i]);
    weight += o.weight; weight2 += o.weight2; unserved_mwh += o.unserved_mwh; limit_hits += o.limit_hits;
    largest = std::max(largest, o.largest);
    Vec Tally::*const sums[] = {&Tally::voltage, &Tally::joint_by_step, &Tally::peak, &Tally::overload, &Tally::branch_out, &Tally::gen_out, &Tally::branch_joint, &Tally::gen_joint, &Tally::bus_mwh, &Tally::driver_sum, &Tally::driver_square};
    for (auto m : sums) for (size_t i = 0; i < (this->*m).size(); ++i) (this->*m)[i] += (o.*m)[i];
  }
};

// The first scenarios, kept one by one. Every thread writes its own, so the content does not depend on threads.
struct Samples {
  size_t count, paths, steps;
  Vec weight, raw, decided, drivers;  // raw: the weight before the givens; decided: [target][scenario]; drivers: [driver][mean, lowest, highest][scenario]
  Bytes joint;                   // all targets held, whatever the givens
  std::vector<float> path;       // [target][step][scenario]
  explicit Samples(const Problem &p)
      : count(std::min(p.scenarios, MAX_SAMPLES)), paths(std::min({p.scenarios, MAX_PATHS, ((size_t)1 << 24) / (p.targets * p.steps)})), steps(p.steps) {
    if (paths < 200 && paths < p.scenarios) paths = 0;  // too few to tell a range
    weight.resize(count);
    raw.resize(count);
    joint.resize(count);
    decided.resize(p.targets * count);
    drivers.resize(p.drivers.size() * 3 * count);
    path.resize(p.targets * p.steps * paths);
  }
};

// --- one thread's workspace -------------------------------------------------------------------------

// Rows of scenarios go through kernels of pg-math; loops written out here are for rare cases or bytes.
template <size_t LANES> class Worker {
  const Problem &p;
  const size_t nd, nb, nbr, ng;
  size_t lanes = 0, step = 0;
  const volatile int32_t *cancel;
  uint64_t first = 0;

  Vec input, deviation, value, logw;           // drivers
  Vec weather, variance, shock;                // the regime; per driver, for GARCH
  Vec delta, spare;                            // [uncertain number][lane]
  Bytes gen_out, branch_out, gen_ever, branch_ever;
  Vec gen_wear, branch_wear, gen_rate, branch_rate;  // rate: wear per step (Wiener) or factor on it (gamma), where it is uncertain
  Vec capacity, available, demand, steady, rating, loading, peak, highest, temperature, bus_unserved, bus_mwh, total_unserved;
  std::vector<const double *> ready_capacity, part_capacity;  // rows of what each generator could give now
  Vec a, b, c, u, injection, base, angle, island_need, island_have, part, lack, work;
  Vec log_boost, change_ratio;                 // failure importance sampling
  Bytes boosted;
  pgg::AcBatch batch;                          // the rest: voltages, with ac
  std::vector<pgg::AcJob> jobs;
  Vec reactive, voltage, lowest, least, collapsed, output, bus_p, bus_q, qmin, qmax, e, f, made;
  std::vector<pgg::Bus> type;
  std::vector<int> reference;
  Bytes unsolved, collapse_ever;               // unsolved: in the last round of trips
  Vec series;
  Bytes step_joint, holds, now, before;        // holds: [condition][lane], running ANY or EVERY
  Vec decided, sums, lows, highs;              // per target and driver
  Samples &samples;
  const Topology *intact;                      // shared by all threads
  std::unordered_map<std::string, std::unique_ptr<Topology>> cache;
  size_t cached = 0;                           // numbers held by the cache
  std::vector<std::string> opened;             // per lane: the open branches, as bytes of int32
  struct Group { const Topology *t; std::vector<uint32_t> lanes; };
  Vec few;                                     // rows of one group of lanes

  static double *row(Vec &v, size_t i) { return v.data() + i * LANES; }
  static uint8_t *row(Bytes &v, size_t i) { return v.data() + i * LANES; }
  bool any(const uint8_t *flags) const { return memchr(flags, 1, lanes) != nullptr; }
  static void add(size_t n, const double *x, double *y) { pgm_daxpy(n, 1, x, y); }

  // out += sum of effects
  void add_effects(const std::vector<Effect> &effects, double *out) {
    for (const Effect &x : effects) {
      const int side = x.side == pb::BOTH ? 0 : x.side == pb::ABOVE ? 1 : -1;
      const double *y = row(value, (size_t)x.driver);
      pgm_dhinge(lanes, x.coefficient, x.reference, side, y, out);
      if (x.uncertain < 0) continue;
      std::fill_n(spare.data(), lanes, 0.0);
      pgm_dhinge(lanes, 1, x.reference, side, y, spare.data());
      pgm_dmuladd(lanes, spare.data(), row(delta, (size_t)x.uncertain), nullptr, out);
    }
  }
  // base * max(floor, 1 + sum of effects)
  void scale(const std::vector<Effect> &effects, double size, double floor, double *out) {
    std::fill_n(out, lanes, 1.0);
    add_effects(effects, out);
    std::fill_n(a.data(), lanes, floor);
    pgm_dmax_into(lanes, a.data(), out);
    pgm_dscal(lanes, size, out);
  }
  static double cycle(double hour, double peak) { return std::cos((hour - peak) * (6.283185307179586 / 24)); }
  static double season(double day, double peak) { return std::cos((day - peak) * (6.283185307179586 / YEAR)); }
  double hour() const { return p.start_hour + (double)step * p.hours; }

  void step_drivers() {
    if (p.regimes && !step && p.start_regime >= 0) {
      std::fill_n(weather.data(), lanes, (double)p.start_regime);
    } else if (p.regimes) {
      pgm_duniform(p.seed, first, lanes, (uint32_t)step, WEATHER, u.data());
      pgm_dregime_next(lanes, p.regimes, step ? p.move.data() : p.share.data(), u.data(), weather.data());
    }
    const Vec &chol = step ? p.chol_step : p.chol_start;
    for (size_t i = 0; i < nd; ++i) {
      const Driver &d = p.drivers[i];
      const double day = hour() / 24, mid = d.mean + d.swing * cycle(hour(), d.peak) + (d.yearly != 0 ? d.yearly * season(day, d.yearly_peak) : 0);
      const double spread = d.spread != 0 ? 1 + d.spread * season(day, d.spread_peak) : 1;
      double *z = row(input, i), *x = row(deviation, i), *y = row(value, i);
      // The step from x to the next deviation is b x + sd * s, with s = sum over j of chol[i][j] z[j].
      const double carry = step ? d.b : 0, sd = step ? d.sigma * std::sqrt(1 - d.b * d.b) : d.sigma;
      double *s = a.data();
      std::fill_n(s, lanes, 0.0);
      for (size_t j = 0; j < i; ++j) if (chol[i * nd + j] != 0) pgm_daxpy(lanes, chol[i * nd + j], row(input, j), s);
      if (i < p.observed) {
        // The observed path fixes this input, which in turn informs correlated drivers later in the order.
        const double seen = d.observed[std::min(step, d.observed.size() - 1)], from = (seen - mid) / spread, next = d.shape.empty() ? from : d.score(from);
        for (size_t l = 0; l < lanes; ++l) {
          z[l] = sd > 0 ? ((next - carry * x[l]) / sd - s[l]) / chol[i * nd + i] : 0;
          x[l] = next;
        }
        std::fill_n(y, lanes, seen);
        continue;
      } else {
        pgm_dnormal(p.seed, first, lanes, (uint32_t)step, DRIVER | d.id, z);
        if (d.shift != 0) {
          pgm_daxpy(lanes, -d.shift, z, logw.data());
          for (size_t l = 0; l < lanes; ++l) logw[l] -= 0.5 * d.shift * d.shift, z[l] += d.shift;
        }
        if (!step) std::fill_n(row(variance, i), lanes, 1.0);
        if (!step && d.fixed) {
          std::fill_n(x, lanes, d.start);
          if (!d.garch.empty()) pgm_dgarch_step(lanes, d.garch.data(), z, row(variance, i), row(shock, i));
        } else if (!d.level.empty()) {  // the exact step while the regime lasts
          double sds[MAX_REGIMES], memory[MAX_REGIMES];
          for (size_t r = 0; r < p.regimes; ++r) memory[r] = step ? d.memory[r] : 0, sds[r] = step ? d.sd[r] * std::sqrt(1 - memory[r] * memory[r]) : d.start_sd[r];
          pgm_daxpy(lanes, chol[i * nd + i], z, s);
          if (!step) std::fill_n(x, lanes, 0.0);
          pgm_dswitch_step(lanes, p.regimes, weather.data(), memory, step ? d.level.data() : d.start_level.data(), sds, s, x);
        } else {
          pgm_daxpy(lanes, chol[i * nd + i], z, s);
          if (!step) std::fill_n(x, lanes, 0.0);
          if (!d.garch.empty()) pgm_dgarch_step(lanes, d.garch.data(), s, row(variance, i), row(shock, i)), s = row(shock, i);
          pgm_dou_step(lanes, carry, sd, 0, s, x, nullptr);
        }
      }
      std::fill_n(y, lanes, mid);
      if (!d.shape.empty()) pgm_dlut(lanes, x, -SCORES, (TABLE - 1) / (2 * SCORES), TABLE, d.shape.data(), a.data()), x = a.data();
      pgm_daxpy(lanes, spread, x, y);
      if (d.uncertain >= 0) add(lanes, row(delta, (size_t)d.uncertain), y);
    }
  }

  // Exact two-state transition over the step, with rates held at their current values.
  void step_component(const Component &m, uint8_t *out, double *wear, const double *rate, uint32_t state_stream, uint32_t wear_stream) {
    if (m.limit > 0) std::copy_n(out, lanes, before.begin());
    change_state(m, out, wear, rate, state_stream, wear_stream);
    if (m.limit > 0)
      for (size_t l = 0; l < lanes; ++l)
        if (wear[l] >= m.limit) {  // worn out, or just renewed by a repair
          if (before[l] && !out[l]) wear[l] = 0; else out[l] = 1;
        }
  }
  void change_state(const Component &m, uint8_t *out, double *wear, const double *rate, uint32_t state_stream, uint32_t wear_stream) {
    if (m.rise) {
      pgm_dnormal(p.seed, first, lanes, (uint32_t)step, wear_stream | m.id, a.data());
      pgm_dlut(lanes, a.data(), -SCORES, (TABLE - 1) / (2 * SCORES), TABLE, m.rise->data(), b.data());
      if (m.drift_error > 0) pgm_dmuladd(lanes, b.data(), rate, nullptr, wear); else add(lanes, b.data(), wear);
    } else if (m.wears) {
      if (m.sigma > 0) {
        pgm_dnormal(p.seed, first, lanes, (uint32_t)step, wear_stream | m.id, a.data());
        pgm_daxpy(lanes, m.sigma, a.data(), wear);
      }
      if (m.drift_error > 0) add(lanes, rate, wear);
      else if (m.drift != 0) for (size_t l = 0; l < lanes; ++l) wear[l] += m.drift;
    }
    if (!m.can_change) return;
    const double *fail = &m.fail, *fix = &m.fix;
    if (!m.steady) {
      std::fill_n(a.data(), lanes, m.log_rate);
      add_effects(m.effects, a.data());
      if (m.uncertain >= 0) add(lanes, row(delta, (size_t)m.uncertain), a.data());
      if (m.wears && m.wear_effect != 0) pgm_daxpy(lanes, m.wear_effect, wear, a.data());
      pgm_dmarkov_rates(lanes, m.repair_rate, p.hours, a.data(), b.data());
      fail = a.data();
      fix = b.data();
    }
    pgm_duniform(p.seed, first, lanes, (uint32_t)step, state_stream | m.id, u.data());
    if (p.boost > 1) {
      const double *chance = fail;
      for (size_t l = 0; l < lanes; ++l) {
        const double change = m.steady ? m.fail : chance[l];
        double used = change;
        if (!out[l] && change < 0.5) {
          const double more = std::min(0.5, p.boost * change);
          used = boosted[l] ? more : change;
          change_ratio[l] *= change <= 0 ? 1 : u[l] < used ? more / change : (1 - more) / (1 - change);
        }
        c[l] = used;
      }
      if (m.steady) std::fill_n(b.data(), lanes, m.fix);
      pgm_dmarkov_flip(lanes, u.data(), c.data(), b.data(), 0, out);
      return;
    }
    pgm_dmarkov_flip(lanes, u.data(), fail, fix, m.steady, out);
  }

  const Topology &topology(const std::string &open) {
    auto it = cache.find(open);
    if (it == cache.end()) {
      it = cache.emplace(open, solve_topology(p, open, intact)).first;
      cached += it->second->numbers() + open.size();
    }
    return *it->second;
  }

  // Share generation and shortage in every island, for n lanes next to each other in rows `stride` long.
  struct Rows { size_t n, stride; const std::vector<const double *> &available; const double *demand; double *unserved, *total, *injection, *output, *net; };
  void dispatch(const Topology &t, const Rows &r) {
    const size_t n = r.n;
    const auto bus_of = [&](uint32_t i) { return (size_t)p.generators[i].bus; };
    const auto need = [&](size_t bus) { return &island_need[(size_t)t.island[bus] * LANES]; };
    const auto have = [&](size_t bus) { return &island_have[(size_t)t.island[bus] * LANES]; };
    const auto share = [&](size_t bus) { return &part[(size_t)t.island[bus] * LANES]; };
    std::fill_n(island_need.begin(), (size_t)t.islands * LANES, 0.0);
    std::fill_n(island_have.begin(), (size_t)t.islands * LANES, 0.0);
    std::fill_n(r.total, n, 0.0);
    for (uint32_t i = 0; i < ng; ++i) add(n, r.available[i], have(bus_of(i)));
    for (size_t i = 0; i < nb; ++i) if (p.has_load[i]) add(n, r.demand + i * r.stride, need(i));
    // A shortage is shared in proportion to demand: lack is the part not served.
    for (size_t s = 0; s < (size_t)t.islands; ++s) {
      double *served = row(part, s), *missing = row(lack, s);
      pgm_dshare(n, row(island_have, s), row(island_need, s), served);
      for (size_t l = 0; l < n; ++l) missing[l] = 1 - served[l], served[l] = -served[l];
    }
    for (size_t i = 0; i < nb; ++i) {
      double *q = r.injection + i * r.stride, *unserved = r.unserved + i * r.stride;
      if (!p.has_load[i]) { std::fill_n(q, n, 0.0); std::fill_n(unserved, n, 0.0); continue; }
      const double *d = r.demand + i * r.stride;
      std::fill_n(q, n, 0.0);
      pgm_dmuladd(n, d, share(i), nullptr, q);
      pgm_dmuladd(n, d, row(lack, (size_t)t.island[i]), unserved, r.total);
    }
    // The cheapest generators serve the demand first; those of equal cost share it in proportion to capacity.
    const bool tiers = p.merit.size() > 1;
    if (!tiers) for (size_t s = 0; s < (size_t)t.islands; ++s) pgm_dshare(n, row(island_need, s), row(island_have, s), row(part, s));
    for (const std::vector<uint32_t> &tier : p.merit) {
      if (tiers) {
        for (uint32_t i : tier) std::fill_n(have(bus_of(i)), n, 0.0);
        for (uint32_t i : tier) add(n, r.available[i], have(bus_of(i)));
        for (uint32_t i : tier) pgm_dshare(n, need(bus_of(i)), have(bus_of(i)), share(bus_of(i)));
      }
      for (uint32_t i : tier) pgm_dmuladd(n, r.available[i], share(bus_of(i)), p.ac ? r.output + i * r.stride : nullptr, r.injection + bus_of(i) * r.stride);
      if (tiers)
        for (uint32_t i : tier) {  // what is left for the next ones; an island counts once, as its supply is then 0
          double *left = need(bus_of(i)), *had = have(bus_of(i));
          for (size_t l = 0; l < n; ++l) left[l] = std::max(0.0, left[l] - had[l]), had[l] = 0;
        }
    }
    for (size_t i = 0; i < nb; ++i) {
      double *q = r.injection + i * r.stride;
      pgm_dscal(n, 1 / MVA, q);
      if (p.ac) std::copy_n(q, n, r.net + i * r.stride);
      if (p.phase[i] != 0) for (size_t l = 0; l < n; ++l) q[l] += p.phase[i] / MVA;
    }
  }

  // Angles of lanes whose open branches leave the network connected, from those of the intact network.
  void correct(const Topology &t, const std::vector<uint32_t> &group) {
    const size_t k = t.open.size(), g = group.size();
    if (!k) return;
    few.resize((k + nb) * g);
    double *y = few.data(), *z = y + k * g;
    for (size_t r = 0; r < k; ++r) {
      const Branch &br = p.branches[(size_t)t.open[r]];
      const double *from = row(base, (size_t)br.from), *to = row(base, (size_t)br.to);
      for (size_t j = 0; j < g; ++j) y[r * g + j] = from[group[j]] - to[group[j]] - t.before[r];
    }
    pgm_dgetrs(k, g, t.m.data(), k, t.pivot.data(), y, g);
    for (size_t r = 0; r < k; ++r) for (size_t j = 0; j < g; ++j) y[r * g + j] -= t.shift[r];
    if (k * g <= 4) {
      for (size_t i = 0; i < nb; ++i) for (size_t j = 0; j < g; ++j) { double s = 0; for (size_t r = 0; r < k; ++r) s += t.w[i * k + r] * y[r * g + j]; z[i * g + j] = s; }
    } else {
      pgm_dgemm(0, 0, nb, g, k, 1, t.w.data(), k, y, g, 0, z, g);
    }
    for (size_t i = 0; i < nb; ++i) for (size_t j = 0; j < g; ++j) angle[i * LANES + group[j]] = base[i * LANES + group[j]] + z[i * g + j];
  }

  // Dispatch and angles of lanes whose network has split in the same way.
  void solve_split(const Topology &t, const std::vector<uint32_t> &group) {
    const size_t g = group.size(), out_rows = p.ac ? ng : 0;
    few.resize((ng + 4 * nb + out_rows + 1) * g);
    double *gen = few.data(), *want = gen + ng * g, *missing = want + nb * g, *q = missing + nb * g, *net = q + nb * g, *used = net + nb * g, *total = used + out_rows * g;
    for (size_t i = 0; i < ng; ++i) { part_capacity[i] = gen + i * g; for (size_t j = 0; j < g; ++j) gen[i * g + j] = ready_capacity[i][group[j]]; }
    for (size_t i = 0; i < nb; ++i) for (size_t j = 0; j < g; ++j) want[i * g + j] = demand[i * LANES + group[j]];
    dispatch(t, {g, g, part_capacity, want, missing, total, q, used, net});
    for (size_t r = 0; r < t.open.size(); ++r) {
      const Branch &br = p.branches[(size_t)t.open[r]];
      if (br.shift != 0) for (size_t j = 0; j < g; ++j) q[(size_t)br.from * g + j] -= br.b * br.shift, q[(size_t)br.to * g + j] += br.b * br.shift;
    }
    t.solve(q, g, g, work);
    const auto scatter = [&](const double *from, size_t rows, Vec &to) { for (size_t i = 0; i < rows; ++i) for (size_t j = 0; j < g; ++j) to[i * LANES + group[j]] = from[i * g + j]; };
    scatter(q, nb, angle);
    scatter(missing, nb, bus_unserved);
    scatter(total, 1, total_unserved);
    if (p.ac) scatter(net, nb, bus_p), scatter(used, ng, output);
  }

  // The voltage problem of one lane, starting from its DC angles.
  void pose(const Topology &t, size_t l) {
    reference.assign((size_t)t.islands, -1);
    std::fill(made.begin(), made.end(), 0.0);  // generation per bus
    for (size_t i = 0, s = l; i < nb; ++i, s += LANES) {
      const double d = demand[s];
      type[s] = pgg::Bus::PQ;
      voltage[s] = 1;
      qmin[s] = qmax[s] = 0;
      bus_q[s] = -reactive[s] * (d > 0 ? 1 - bus_unserved[s] / d : 1) / MVA;
    }
    for (size_t i = 0; i < ng; ++i) {
      if (!(ready_capacity[i][l] > 0)) continue;
      const size_t bus = (size_t)p.generators[i].bus, s = bus * LANES + l;
      const Control &held = p.controls[i];
      made[bus] += output[i * LANES + l] + 1e-9;
      if (!held.holds) continue;
      if (type[s] != pgg::Bus::PV) type[s] = pgg::Bus::PV, voltage[s] = held.voltage;
      qmin[s] += held.qmin;
      qmax[s] += held.qmax;
    }
    // The reference bus covers the losses: the one that generates most, if possible with voltage control.
    const auto holds_voltage = [&](size_t i) { return type[i * LANES + l] == pgg::Bus::PV; };
    for (size_t i = 0; i < nb; ++i) {
      int &r = reference[(size_t)t.island[i]];
      if (made[i] <= 0) continue;
      const bool here = holds_voltage(i), before = r >= 0 && holds_voltage((size_t)r);
      if (r < 0 || (here && !before) || (here == before && made[i] > made[(size_t)r])) r = (int)i;
    }
    for (size_t i = 0; i < nb; ++i) if (reference[(size_t)t.island[i]] < 0) type[i * LANES + l] = pgg::Bus::DEAD;
    for (int r : reference) if (r >= 0) type[(size_t)r * LANES + l] = pgg::Bus::REF;
    jobs.push_back({t.open.data(), t.open.size(), LANES, &bus_p[l], &bus_q[l], &qmin[l], &qmax[l], &type[l], &voltage[l], &angle[l], &e[l], &f[l], 0});
  }
  void solve_voltages(const std::vector<Group> &groups) {
    jobs.clear();
    for (const Group &g : groups) for (uint32_t l : g.lanes) pose(*g.t, l);
    batch.solve(jobs.size(), jobs.data(), 1e-8);
    size_t j = 0;
    for (const Group &g : groups)
      for (uint32_t l : g.lanes) {
        const bool solved = jobs[j++].steps >= 0;
        unsolved[l] = !solved;
        if (!solved) collapsed[l] = 1;  // also if a later trip leaves a network that has a solution
        double worst = 1e9;
        for (size_t i = 0, s = l; i < nb; ++i, s += LANES) {
          if (!solved) voltage[s] = e[s] = f[s] = 0;
          if (type[s] != pgg::Bus::DEAD) worst = std::min(worst, voltage[s]);
        }
        lowest[l] = worst == 1e9 ? 0 : worst;
      }
  }
  // Loading of every branch in every lane. Lanes that did not change give the same numbers again.
  void measure() {
    bool failed = false;
    if (p.ac) for (size_t l = 0; l < lanes; ++l) failed |= unsolved[l] != 0;
    for (size_t k = 0; k < nbr; ++k) {
      const Branch &br = p.branches[k];
      const size_t i = (size_t)br.from, j = (size_t)br.to;
      const double *limit = row(rating, k);
      double *load = row(loading, k);
      const uint8_t *open = row(branch_out, k);
      if (any(open)) {
        for (size_t l = 0; l < lanes; ++l) a[l] = open[l] ? 0 : limit[l];
        limit = a.data();
      }
      if (!p.ac || failed) pgm_dloading(lanes, MVA * br.b, br.shift, row(angle, i), row(angle, j), limit, load);
      if (!p.ac) continue;
      double *result = failed ? b.data() : load;
      pgm_dac_loading(lanes, &p.admittance[k].ffg, row(e, i), row(f, i), row(e, j), row(f, j), MVA, limit, result);
      if (failed) for (size_t l = 0; l < lanes; ++l) if (!unsolved[l]) load[l] = result[l];  // without a solution, the DC loading stays
    }
  }

  void set_limits_and_demand() {
    for (size_t k = 0; k < nbr; ++k) if (!p.branches[k].effects.empty()) scale(p.branches[k].effects, p.branches[k].rating, 0.01, row(rating, k));
    for (size_t i = 0; i < ng; ++i) {
      double *full = row(capacity, i);
      if (!p.generators[i].effects.empty()) scale(p.generators[i].effects, p.generators[i].mw, 0, full);
      ready_capacity[i] = full;
      const uint8_t *out = row(gen_out, i);
      if (!any(out)) continue;
      double *left = row(available, i);
      for (size_t l = 0; l < lanes; ++l) left[l] = out[l] ? 0 : full[l];
      ready_capacity[i] = left;
    }
    std::fill(steady.begin(), steady.end(), 0.0);
    for (const Unit &d : p.loads)
      if (d.effects.empty()) {
        const double now_ = std::max(0.0, 1 + d.swing * cycle(hour(), d.peak));
        steady[(size_t)d.bus * 2] += d.mw * now_, steady[(size_t)d.bus * 2 + 1] += d.mvar * now_;
      }
    for (size_t i = 0; i < nb; ++i) {
      std::fill_n(row(demand, i), lanes, steady[2 * i]);
      if (p.ac) std::fill_n(row(reactive, i), lanes, steady[2 * i + 1]);
    }
    for (const Unit &d : p.loads) {
      if (d.effects.empty()) continue;
      std::fill_n(a.data(), lanes, 1 + d.swing * cycle(hour(), d.peak));
      add_effects(d.effects, a.data());
      std::fill_n(b.data(), lanes, 0.0);
      pgm_dmax_into(lanes, b.data(), a.data());
      pgm_daxpy(lanes, d.mw, a.data(), row(demand, (size_t)d.bus));
      if (p.ac && d.mvar != 0) pgm_daxpy(lanes, d.mvar, a.data(), row(reactive, (size_t)d.bus));
    }
  }

  void solve_network(Tally &tally) {
    set_limits_and_demand();
    std::fill(peak.begin(), peak.end(), 0.0);
    std::fill(collapsed.begin(), collapsed.end(), 0.0);
    std::vector<uint32_t> todo(lanes), next;
    std::iota(todo.begin(), todo.end(), 0u);
    std::vector<Group> groups;
    for (int round = 0; !todo.empty(); ++round) {
      if (cancel && *cancel) throw Cancelled{};
      if (cached > (64u << 20) / sizeof(double)) cache.clear(), cached = 0;
      // Group lanes by open branches. Flows do not depend on how lanes are grouped.
      for (uint32_t l : todo) opened[l].clear();
      for (size_t k = 0; k < nbr; ++k) {
        const uint8_t *out = row(branch_out, k);
        if (!any(out)) continue;
        const int32_t id = (int32_t)k;
        for (uint32_t l : todo) if (out[l]) opened[l].append(reinterpret_cast<const char *>(&id), sizeof id);
      }
      groups.clear();
      std::unordered_map<std::string, size_t> seen;
      size_t none = SIZE_MAX;
      bool connected = false;
      for (uint32_t l : todo) {
        size_t &at = opened[l].empty() ? none : seen.emplace(opened[l], SIZE_MAX).first->second;
        if (at == SIZE_MAX) {
          at = groups.size();
          groups.push_back({&topology(opened[l]), {}});
          connected |= groups.back().t->corrected;
        }
        groups[at].lanes.push_back(l);
      }
      // Lanes whose network is still connected share one dispatch and the intact factors. Later trips change only the
      // correction as long as the network stays connected.
      if (!round && connected) {
        dispatch(*intact, {lanes, LANES, ready_capacity, demand.data(), bus_unserved.data(), total_unserved.data(), injection.data(), output.data(), bus_p.data()});
        base.swap(injection);
        intact->solve(base.data(), lanes, LANES, work);
        std::copy(base.begin(), base.end(), angle.begin());
      }
      for (const Group &g : groups) if (g.t->corrected) correct(*g.t, g.lanes); else solve_split(*g.t, g.lanes);
      if (p.ac) solve_voltages(groups);
      measure();
      pgm_dmax_into(nbr * LANES, loading.data(), peak.data());
      // Protection opens overloaded branches, which moves their flow elsewhere.
      if (!p.can_trip) break;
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

  // The present value of a condition's quantity in every lane; may use `spare`.
  const double *quantity(const Condition &q, double *spare) {
    const size_t at = (size_t)std::max(0, q.element);
    const auto flags = [&](const uint8_t *x) { for (size_t l = 0; l < lanes; ++l) spare[l] = x[l]; return spare; };
    const auto count = [&](Bytes &out, size_t n) {
      std::fill_n(spare, lanes, 0.0);
      for (size_t i = 0; i < n; ++i) if (any(row(out, i))) for (size_t l = 0; l < lanes; ++l) spare[l] += row(out, i)[l];
      return spare;
    };
    switch (q.quantity) {
      case pb::BRANCH_LOADING: return row(peak, at);
      case pb::BRANCH_TEMPERATURE: {
        const Branch &br = p.branches[at];
        std::fill_n(spare, lanes, br.ambient_c);
        if (br.ambient >= 0) std::copy_n(row(value, (size_t)br.ambient), lanes, spare);
        add(lanes, row(temperature, at), spare);
        return spare;
      }
      case pb::BRANCH_OUT: return flags(row(branch_out, at));
      case pb::GENERATOR_OUT: return flags(row(gen_out, at));
      case pb::GENERATORS_OUT: return count(gen_out, ng);
      case pb::BRANCHES_OUT: return count(branch_out, nbr);
      case pb::UNSERVED_MW: return q.element < 0 ? total_unserved.data() : row(bus_unserved, at);
      case pb::DRIVER_VALUE: return row(value, at);
      case pb::BUS_VOLTAGE: return q.element < 0 ? lowest.data() : row(voltage, at);
      case pb::VOLTAGE_COLLAPSE: return collapsed.data();
      case pb::REGIME: for (size_t l = 0; l < lanes; ++l) spare[l] = weather[l] + 1; return spare;
      case pb::GENERATOR_WEAR: return row(gen_wear, at);
      default: return row(branch_wear, at);
    }
  }

  void observe() {
    uint8_t *joint = row(step_joint, step);
    std::fill_n(joint, lanes, (uint8_t)1);
    for (size_t i = 0; i < p.conditions.size(); ++i) {
      const Condition &q = p.conditions[i];
      uint8_t *held = row(holds, i);
      const double *v = quantity(q, a.data());
      pgm_dbetween(lanes, v, q.low, q.high, now.data());
      if (q.when == pb::ANY_STEP) for (size_t l = 0; l < lanes; ++l) held[l] |= now[l];
      else if (q.when == pb::EVERY_STEP) for (size_t l = 0; l < lanes; ++l) held[l] &= now[l];
      else std::copy_n(now.begin(), lanes, held);
      if (i >= p.targets) continue;
      for (size_t l = 0; l < lanes; ++l) joint[l] &= now[l];
      // Keep the value that decides: the one deepest inside for "any step", the one farthest outside for "every step".
      double *kept = row(decided, i);
      const bool any_step = q.when == pb::ANY_STEP;
      if (!step || q.when == pb::LAST_STEP) std::copy_n(v, lanes, kept);
      else if (std::isinf(q.high)) any_step ? pgm_dmax_into(lanes, v, kept) : pgm_dmin_into(lanes, v, kept);
      else if (std::isinf(q.low)) any_step ? pgm_dmin_into(lanes, v, kept) : pgm_dmax_into(lanes, v, kept);
      else {
        const auto margin = [&](double x) { return std::min(x - q.low, q.high - x); };
        for (size_t l = 0; l < lanes; ++l) if (any_step ? margin(v[l]) > margin(kept[l]) : margin(v[l]) < margin(kept[l])) kept[l] = v[l];
      }
      float *path = samples.path.data() + (i * p.steps + step) * samples.paths;
      for (size_t l = 0; l < lanes && first + l < samples.paths; ++l) path[first + l] = (float)v[l];
    }
    if (first < samples.count && nd) {
      if (!step) sums = lows = highs = value;
      else add(nd * LANES, value.data(), sums.data()), pgm_dmin_into(nd * LANES, value.data(), lows.data()), pgm_dmax_into(nd * LANES, value.data(), highs.data());
    }
    pgm_dmax_into(nbr * LANES, peak.data(), highest.data());
    const auto record = [&](Bytes &out, Bytes &ever, size_t n) {
      for (size_t i = 0; i < n; ++i) {
        const uint8_t *from = row(out, i);
        if (any(from)) { uint8_t *to = row(ever, i); for (size_t l = 0; l < LANES; ++l) to[l] |= from[l]; }
      }
    };
    record(branch_out, branch_ever, nbr);
    record(gen_out, gen_ever, ng);
    pgm_daxpy(nb * LANES, p.hours, bus_unserved.data(), bus_mwh.data());
    if (p.ac) pgm_dmin_into(nb * LANES, voltage.data(), least.data());
    for (size_t l = 0; l < lanes; ++l) collapse_ever[l] |= collapsed[l] != 0;
    if (p.keep_driver_series) std::copy_n(value.data(), nd * LANES, series.data() + step * nd * LANES);
  }

 public:
  Worker(const Problem &q, const Topology &whole, const pgg::AcSolver &ready, Samples &kept, const volatile int32_t *stop)
      : p(q), nd(q.drivers.size()), nb(q.buses), nbr(q.branches.size()), ng(q.generators.size()), cancel(stop), input(nd * LANES), deviation(nd * LANES), value(nd * LANES), logw(LANES),
        weather(LANES), variance(nd * LANES), shock(nd * LANES), delta(q.uncertain.size() * LANES), spare(LANES),
        gen_out(ng * LANES), branch_out(nbr * LANES), gen_ever(ng * LANES), branch_ever(nbr * LANES), gen_wear(ng * LANES), branch_wear(nbr * LANES), gen_rate(ng * LANES), branch_rate(nbr * LANES), capacity(ng * LANES), available(ng * LANES),
        demand(nb * LANES), steady(nb * 2), rating(nbr * LANES), loading(nbr * LANES), peak(nbr * LANES), highest(nbr * LANES), temperature(nbr * LANES), bus_unserved(nb * LANES),
        bus_mwh(nb * LANES), total_unserved(LANES), ready_capacity(ng), part_capacity(ng), a(LANES), b(LANES), c(LANES), u(LANES), injection(nb * LANES), base(nb * LANES), angle(nb * LANES), island_need(nb * LANES),
        island_have(nb * LANES), part(nb * LANES), lack(nb * LANES), log_boost(LANES), change_ratio(LANES), boosted(LANES), batch(ready), reactive(q.ac ? nb * LANES : 0), voltage(reactive.size()),
        lowest(LANES), least(reactive.size()), collapsed(LANES), output(q.ac ? ng * LANES : 0), bus_p(reactive.size()), bus_q(reactive.size()), qmin(reactive.size()), qmax(reactive.size()),
        e(reactive.size()), f(reactive.size()), made(nb), type(reactive.size()), unsolved(LANES), collapse_ever(LANES), series(q.keep_driver_series ? nd * q.steps * LANES : 0), step_joint(q.steps * LANES),
        holds(q.conditions.size() * LANES), now(LANES), before(LANES), decided(q.targets * LANES), samples(kept), intact(&whole), opened(LANES) {
    for (size_t k = 0; k < nbr; ++k) std::fill_n(row(rating, k), LANES, p.branches[k].rating);
    for (size_t i = 0; i < ng; ++i) std::fill_n(row(capacity, i), LANES, p.generators[i].mw);
  }

  void run(size_t block, Tally &t) {
    first = (uint64_t)block * LANES;
    lanes = std::min(LANES, p.scenarios - block * LANES);
    for (size_t i = 0; i < p.uncertain.size(); ++i) for (size_t l = 0; l < lanes; ++l) row(delta, i)[l] = p.uncertain[i][(first + l) % p.draws];
    for (Vec *v : {&weather, &logw, &highest, &temperature, &bus_unserved, &bus_mwh, &total_unserved, &peak, &loading, &deviation, &log_boost, &collapsed}) std::fill(v->begin(), v->end(), 0.0);
    std::fill(least.begin(), least.end(), 1e9);
    std::fill(collapse_ever.begin(), collapse_ever.end(), (uint8_t)0);
    if (p.boost > 1) {
      pgm_duniform(p.seed, first, lanes, 0, BOOST, u.data());
      for (size_t l = 0; l < lanes; ++l) boosted[l] = u[l] < 0.5;
    }
    std::fill(gen_ever.begin(), gen_ever.end(), (uint8_t)0);
    std::fill(branch_ever.begin(), branch_ever.end(), (uint8_t)0);
    const auto reset = [&](const std::vector<Component> &parts, Bytes &out, Vec &wear, Vec &rate, uint32_t stream) {
      for (size_t i = 0; i < parts.size(); ++i) {
        const Component &m = parts[i];
        if (m.drift_error > 0) {  // each scenario has its own rate of wear
          pgm_dnormal(p.seed, first, lanes, UINT32_MAX, stream | m.id, row(rate, i));
          for (size_t l = 0; l < lanes; ++l) {
            double &v = row(rate, i)[l];
            v = m.rise ? std::max(0.0, 1 + m.drift_error / m.drift * v) : m.drift + m.drift_error * v;
          }
        }
        std::fill_n(row(out, i), LANES, (uint8_t)parts[i].starts_out);
        std::fill_n(row(wear, i), LANES, parts[i].initial_wear);
      }
    };
    reset(p.gen_parts, gen_out, gen_wear, gen_rate, GEN_WEAR);
    reset(p.branch_parts, branch_out, branch_wear, branch_rate, BRANCH_WEAR_);
    for (size_t i = 0; i < p.conditions.size(); ++i) std::fill_n(row(holds, i), LANES, (uint8_t)(p.conditions[i].when == pb::EVERY_STEP));

    for (step = 0; step < p.steps; ++step) {
      if (cancel && *cancel) throw Cancelled{};
      step_drivers();
      std::fill(change_ratio.begin(), change_ratio.end(), 1.0);
      for (size_t i = 0; i < ng; ++i) step_component(p.gen_parts[i], row(gen_out, i), row(gen_wear, i), row(gen_rate, i), GEN_STATE, GEN_WEAR);
      for (size_t i = 0; i < nbr; ++i) step_component(p.branch_parts[i], row(branch_out, i), row(branch_wear, i), row(branch_rate, i), BRANCH_STATE, BRANCH_WEAR_);
      if (p.boost > 1) for (size_t l = 0; l < lanes; ++l) log_boost[l] += std::log(change_ratio[l]);
      if (p.need_network) solve_network(t);
      step_temperature();
      observe();
    }

    pgm_dexp(lanes, logw.data(), c.data());
    // Both halves of the samples are one mixture, so a weight is never above 2 (the balance heuristic).
    if (p.boost > 1) for (size_t l = 0; l < lanes; ++l) c[l] *= 2 / (1 + std::exp(std::min(700.0, log_boost[l])));
    std::fill_n(b.data(), lanes, 0.0);  // the weight of scenarios in which all targets hold
    for (size_t l = 0; l < lanes; ++l) {
      bool given = true, joint = true;
      if (first + l < samples.count) {
        for (size_t i = 0; i < p.targets; ++i) joint &= holds[i * LANES + l] != 0;
        samples.raw[first + l] = c[l];
        samples.joint[first + l] = joint;
        joint = true;
      }
      for (size_t i = p.targets; i < p.conditions.size(); ++i) given &= holds[i * LANES + l] != 0;
      t.all.add(c[l]);
      const size_t draw = p.draws ? (size_t)((first + l) % p.draws) : 0;
      if (p.draws) t.draw_all[draw].add(c[l]);
      if (!given) { c[l] = 0; continue; }
      const double w = c[l];
      t.given.add(w);
      if (p.draws) t.draw_given[draw].add(w);
      t.weight += w;
      t.weight2 += w * w;
      t.largest = std::max(t.largest, w);
      for (size_t i = 0; i < p.targets; ++i) {
        const bool held = holds[i * LANES + l] != 0;
        joint &= held;
        if (held) t.targets[i].add(w);
      }
      if (joint) {
        t.joint.add(w), b[l] = w;
        if (p.draws) t.draw_joint[draw].add(w);
      }
      if (collapse_ever[l]) t.collapse.add(w);
      double mwh = 0;
      for (size_t i = 0; i < nb; ++i) mwh += bus_mwh[i * LANES + l];
      if (mwh > 1e-9) t.unserved.add(w);
      t.unserved_mwh += w * mwh;
    }
    for (size_t l = 0; l < lanes && first + l < samples.count; ++l) {
      const size_t s = first + l;
      samples.weight[s] = c[l];
      for (size_t i = 0; i < p.targets; ++i) samples.decided[i * samples.count + s] = decided[i * LANES + l];
      for (size_t i = 0; i < nd; ++i) {
        double *to = &samples.drivers[i * 3 * samples.count + s];
        to[0] = sums[i * LANES + l] / (double)p.steps; to[samples.count] = lows[i * LANES + l]; to[2 * samples.count] = highs[i * LANES + l];
      }
    }
    const auto weigh = [&](const uint8_t *x, const Vec &w) { double s = 0; if (any(x)) for (size_t l = 0; l < lanes; ++l) s += x[l] ? w[l] : 0; return s; };
    const auto flags = [&](const uint8_t *x) { return weigh(x, c); };
    for (size_t k = 0; k < p.steps; ++k) t.joint_by_step[k] += flags(row(step_joint, k));
    for (size_t i = 0; i < nb; ++i) t.bus_mwh[i] += pgm_ddot(lanes, c.data(), row(bus_mwh, i));
    if (p.ac) {  // a collapse has no voltage to average
      for (size_t l = 0; l < lanes; ++l) a[l] = collapse_ever[l] ? 0 : c[l];
      for (size_t i = 0; i < nb; ++i) t.voltage[i] += pgm_ddot(lanes, a.data(), row(least, i));
    }
    for (size_t i = 0; i < ng; ++i) t.gen_out[i] += flags(row(gen_ever, i)), t.gen_joint[i] += weigh(row(gen_ever, i), b);
    for (size_t i = 0; i < nbr; ++i) {
      t.branch_out[i] += flags(row(branch_ever, i));
      t.branch_joint[i] += weigh(row(branch_ever, i), b);
      t.peak[i] += pgm_ddot(lanes, c.data(), row(highest, i));
      for (size_t l = 0; l < lanes; ++l) if (highest[i * LANES + l] > 1 + 1e-9) t.overload[i] += c[l];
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

// Splits the variance of a probability between the uncertain numbers and the limited number of scenarios. Event and base are by
// draw. The spread between draws contains some noise of the scenarios; the range is narrowed by what that adds.
pb::Credible credible(const std::vector<Pair> &event, const std::vector<Pair> &base, pb::Estimate &e) {
  pb::Credible c;
  Vec q;
  double noise = 0, total = 0, count = 0;
  for (size_t i = 0; i < event.size(); ++i) {
    if (base[i].w <= 0) continue;
    const double v = event[i].w / base[i].w;
    q.push_back(v);
    count += (double)base[i].n;
    noise += std::max(0.0, event[i].w2 * (1 - 2 * v) + v * v * base[i].w2) / (base[i].w * base[i].w);
  }
  const double n = (double)q.size();
  c.sampling_error = e.standard_error;
  c.low = c.high = e.probability;
  if (n < 10) { c.low = 0, c.high = 1; return c; }  // too few to tell
  const double mean = std::accumulate(q.begin(), q.end(), 0.0) / n;
  for (double v : q) total += (v - mean) * (v - mean) / (n - 1);
  const double between = std::max(0.0, total - noise / n), narrow = total > 0 ? std::sqrt(between / total) : 0;
  std::sort(q.begin(), q.end());
  const auto at = [&](double part) {
    const double x = part * (n - 1), low = q[(size_t)x], high = q[std::min(q.size() - 1, (size_t)x + 1)];
    return std::min(1.0, std::max(0.0, e.probability + narrow * (low + (high - low) * (x - std::floor(x)) - mean)));
  };
  c.low = at(0.05);
  c.high = at(0.95);
  c.parameter_sd = std::sqrt(between);
  c.sampling_error = std::sqrt(std::max(0.0, e.standard_error * e.standard_error - between / count));
  e.standard_error = std::sqrt(c.sampling_error * c.sampling_error + between / n);  // the draws are themselves a sample
  return c;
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
  r.both = share(t.joint, t.all);
  if (!t.joint.n) r.both.upper_95 = std::min(1.0, 3.0 / (double)p.scenarios);
  if (p.draws > 1) {
    r.joint_range = credible(t.draw_joint, t.draw_given, r.joint);
    r.both_range = credible(t.draw_joint, t.draw_all, r.both);
    if (p.conditions.size() > p.targets) r.given_range = credible(t.draw_given, t.draw_all, r.given);
    else r.given_range.low = r.given_range.high = 1;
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
    b.joint_if_out = t.branch_out[i] > 0 ? t.branch_joint[i] / t.branch_out[i] : 0;
    r.branches.push_back(b);
  }
  for (size_t i = 0; i < p.generators.size(); ++i) {
    pb::GeneratorResult g;
    g.id = p.gen_parts[i].id;
    g.out_probability = t.gen_out[i] / w;
    g.joint_if_out = t.gen_out[i] > 0 ? t.gen_joint[i] / t.gen_out[i] : 0;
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

// Values at evenly spaced probabilities, from weighted samples.
template <class T> std::vector<double> quantiles(const T *value, const Vec &weight, size_t n, const std::vector<double> &at) {
  std::vector<std::pair<T, double>> v;
  double total = 0;
  for (size_t i = 0; i < n; ++i) if (weight[i] > 0) v.push_back({value[i], weight[i]}), total += weight[i];
  std::vector<double> out;
  if (v.empty()) return out;
  std::sort(v.begin(), v.end());
  size_t i = 0;
  double sum = v[0].second;
  for (double p : at) {
    while (i + 1 < v.size() && sum < p * total) sum += v[++i].second;
    out.push_back((double)(p >= 1 ? v.back().first : v[i].first));
  }
  return out;
}

// Success by one driver: which of its summaries tells most, the curve, and the share of variance that the curve explains.
pb::Response respond(const Samples &s, const Vec &weight, size_t driver, uint32_t id) {
  pb::Response best;
  best.driver = id;
  std::vector<std::pair<double, uint32_t>> v(s.count);
  for (uint32_t k = 0; k < 3; ++k) {
    const double *x = &s.drivers[(driver * 3 + k) * s.count];
    v.clear();
    double total = 0, joint = 0;
    for (size_t i = 0; i < s.count; ++i) if (weight[i] > 0) v.push_back({x[i], (uint32_t)i}), total += weight[i], joint += s.joint[i] ? weight[i] : 0;
    if (v.size() < 20 * BINS) return best;
    std::sort(v.begin(), v.end());
    if (!(v.back().first > v.front().first)) continue;  // it does not vary
    const double mean = joint / total;
    double between = 0;
    std::vector<double> value, chance;
    for (size_t b = 0; b < BINS; ++b) {
      double w = 0, wx = 0, wj = 0;
      for (size_t i = b * v.size() / BINS; i < (b + 1) * v.size() / BINS; ++i) { const double u = weight[v[i].second]; w += u; wx += u * v[i].first; wj += s.joint[v[i].second] ? u : 0; }
      value.push_back(wx / w);
      chance.push_back(wj / w);
      between += w * (wj / w - mean) * (wj / w - mean);
    }
    // Bins differ by chance too; this takes out what that adds on average.
    const double n = (double)v.size(), raw = between / (total * mean * (1 - mean)), share = std::max(0.0, 1 - (1 - raw) * (n - 1) / (n - BINS));
    if (best.value.empty() || share > best.share) best.summary = k, best.share = share, best.value = std::move(value), best.probability = std::move(chance);
  }
  return best;
}

// P(stress) and P(success | stress) in bins of equal width over the range that holds 99.8% of the scenarios.
pb::Factors factor(const Samples &s, size_t driver, uint32_t id, bool telling) {
  pb::Factors f;
  f.driver = id;
  if (telling) f.summary = respond(s, s.raw, driver, id).summary;
  const double *x = &s.drivers[(driver * 3 + f.summary) * s.count];
  const std::vector<double> ends = quantiles(x, s.raw, s.count, {0.001, 0.999});
  if (ends.size() != 2 || !(ends[1] - ends[0] > 1e-9 * std::fabs(ends[0]))) return f;
  for (size_t i = 0; i <= FACTOR_BINS; ++i) f.edge.push_back(ends[0] + (ends[1] - ends[0]) * (double)i / FACTOR_BINS);
  f.stress.assign(FACTOR_BINS, 0);
  f.success.assign(FACTOR_BINS, 0);
  double total = 0;
  for (size_t i = 0; i < s.count; ++i) {
    const double at = std::floor((x[i] - ends[0]) / (ends[1] - ends[0]) * FACTOR_BINS);
    const size_t bin = (size_t)std::min((double)FACTOR_BINS - 1, std::max(0.0, at));
    total += s.raw[i];
    f.stress[bin] += s.raw[i];
    f.success[bin] += s.joint[i] ? s.raw[i] : 0;
  }
  for (size_t i = 0; i < FACTOR_BINS; ++i) f.success[i] = f.stress[i] > 0 ? f.success[i] / f.stress[i] : 0, f.stress[i] /= total;
  return f;
}

void describe(const Problem &p, const Samples &s, size_t threads, pb::Result &r) {
  size_t held = 0;
  for (size_t i = 0; i < s.count; ++i) held += s.joint[i] && s.raw[i] > 0;
  std::vector<pb::Factors> factors(p.drivers.size() - p.observed);
  size_t successes = 0, used = 0;
  for (size_t i = 0; i < s.count; ++i) if (s.weight[i] > 0) ++used, successes += s.joint[i];
  const bool telling = successes >= BINS && used - successes >= BINS;
  if (used) r.outcomes.resize(p.targets);
  std::vector<pb::Response> responses(telling ? p.drivers.size() : 0);
  std::vector<double> even;
  for (int i = 0; i < QUANTILES; ++i) even.push_back((double)i / (QUANTILES - 1));
  for (pb::Outcome &o : r.outcomes) for (auto v : {&o.low, &o.middle, &o.high}) v->resize(s.paths ? p.steps : 0);
  const size_t curves = s.paths && used ? p.targets * p.steps : 0, jobs = factors.size() + r.outcomes.size() + responses.size() + curves;
  std::atomic<size_t> next{0};
  const auto work = [&] {
    for (size_t j; (j = next++) < jobs;) {
      if (j < factors.size()) { const size_t d = p.observed + j; factors[j] = factor(s, d, p.drivers[d].id, held >= BINS && s.count - held >= BINS); continue; }
      j -= factors.size();
      if (j < r.outcomes.size()) { r.outcomes[j].quantiles = quantiles(&s.decided[j * s.count], s.weight, s.count, even); continue; }
      j -= r.outcomes.size();
      if (j < responses.size()) { responses[j] = respond(s, s.weight, j, p.drivers[j].id); continue; }
      j -= responses.size();
      const std::vector<double> q = quantiles(&s.path[j * s.paths], s.weight, s.paths, {0.05, 0.5, 0.95});
      pb::Outcome &o = r.outcomes[j / p.steps];
      if (q.size() == 3) o.low[j % p.steps] = q[0], o.middle[j % p.steps] = q[1], o.high[j % p.steps] = q[2];
    }
  };
  std::vector<std::thread> pool;
  try { for (size_t i = 1; i < std::min(threads, jobs); ++i) pool.emplace_back(work); } catch (const std::system_error &) {}
  work();
  for (std::thread &t : pool) t.join();
  for (pb::Factors &x : factors) if (!x.edge.empty()) r.factors.push_back(std::move(x));
  for (pb::Response &x : responses) if (!x.value.empty()) r.responses.push_back(std::move(x));
  std::stable_sort(r.responses.begin(), r.responses.end(), [](const pb::Response &x, const pb::Response &y) { return x.share > y.share; });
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
  const std::unique_ptr<Topology> intact = solve_topology(p, "", nullptr);
  const pgg::AcSolver ready = p.ac ? prepare(p) : pgg::AcSolver();
  std::vector<std::unique_ptr<Tally>> partial(groups);
  Samples samples(p);
  std::atomic<size_t> next{0};
  std::atomic<bool> stop{false}, cancelled{false};
  std::vector<std::string> errors(count);
  const auto work = [&](size_t id) {
    try {
      Worker<LANES> worker(p, *intact, ready, samples, cancel);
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
  describe(p, samples, count, r);
  r.elapsed_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  r.threads = (uint32_t)(pool.size() + 1);
  r.instruction_set = pgm_isa_name(pgm_get_isa());
  return r;
}

pb::Result run(const pb::Study &study, int threads, const volatile int32_t *cancel) {
  const Problem p(study);
  const size_t size = p.buses + p.branches.size();
  // Scenarios per block: many make good use of vectors, few keep a thread's arrays in its cache. From timings with all cores
  // busy. The number of threads must not matter here, or it would change the last digits of the result.
  const auto go = size <= 100 ? simulate<128> : size <= 200 ? simulate<64> : size <= 800 ? simulate<32> : size <= 2500 ? simulate<16> : simulate<8>;
  return go(p, threads, cancel);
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
