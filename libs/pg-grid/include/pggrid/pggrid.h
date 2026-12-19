/* pg-grid: power network kernels on top of pg-math. Plain C interface; no I/O, no threads, no global state.
 * Powers are in MW and MVAr, impedances per unit on base_mva, angles in radians, unless noted.
 * Functions return 0 or a positive count on success and a negative PGG_ error otherwise. */
#ifndef PGGRID_H
#define PGGRID_H
#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32) && defined(PGG_BUILD_SHARED)
#define PGG_API __declspec(dllexport)
#elif defined(PGG_BUILD_SHARED)
#define PGG_API __attribute__((visibility("default")))
#else
#define PGG_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

enum { PGG_ERR_ARG = -1, PGG_ERR_MEMORY = -2, PGG_ERR_SINGULAR = -3, PGG_ERR_CONVERGENCE = -4 };
enum { PGG_PQ = 1, PGG_PV = 2, PGG_REF = 3 };

/* A network. Buses are numbered from 0. ratio 0 means no tap (1). rate 0 means unrated. */
typedef struct {
  size_t buses, branches, gens;
  double base_mva;
  const int32_t *type;                                  /* PGG_PQ, PGG_PV or PGG_REF */
  const double *pd, *qd, *gs, *bs;                      /* gs, bs: shunt MW and MVAr at 1 pu voltage */
  const int32_t *from, *to;
  const double *r, *x, *b, *ratio, *shift, *rate;
  const uint8_t *branch_on;
  const int32_t *gen_bus;
  const double *pg, *qmin, *qmax, *vg;
  const uint8_t *gen_on;
} pgg_case;

/* Solve A X = B for a sparse square matrix in CSR; b is n x nrhs, row-major, and receives X. */
PGG_API int pgg_sparse_solve(size_t n, const int64_t *ptr, const int32_t *col, const double *val, size_t nrhs, double *b);

/* --- steady state --------------------------------------------------------------------------------- */
/* DC flow, with phase shifters and shunts. Islands are balanced at their reference, or lowest, bus. */
PGG_API int pgg_dc_flow(const pgg_case *c, double *angle, double *flow);
/* Sensitivity of branch flows to bus injections, branches x buses, withdrawn at the reference bus. */
PGG_API int pgg_ptdf(const pgg_case *c, double *ptdf);
/* Change of each branch's flow per MW that outage k carried before: branches x count. Outages that split the
 * network give NaN. */
PGG_API int pgg_lodf(const pgg_case *c, size_t count, const int32_t *outage, double *lodf);
/* For each single outage: the highest loading it causes, and where (-1 if nothing is rated). Outages that
 * split the network give loading NaN and -2. */
PGG_API int pgg_n1(const pgg_case *c, double *loading, int32_t *where);

/* AC power flow by Newton's method. vm and va hold the first guess. enforce_q turns generator buses at a
 * reactive limit into load buses. Buses in an island without a generator get voltage 0. Outputs may be NULL:
 * flow is branches x 4 (P and Q entering at `from`, then at `to`); bus_q is the generators' MVAr per bus;
 * bus_p their MW, which differs from pg only at reference buses. Returns the number of iterations. */
PGG_API int pgg_ac_flow(const pgg_case *c, int enforce_q, double tolerance, double *vm, double *va, double *flow, double *bus_p, double *bus_q);
/* AC flow of `count` variants of one case, eight at a time and always with reactive limits. pd and qd are count x buses, pg and
 * gen_on count x gens, branch_on count x branches; each may be NULL to keep the values of the case. vm and va are count x
 * buses: first guesses that receive the solutions, or NaN where steps[j] is negative because none was found. Returns how many
 * were solved. A variant's result does not depend on the others. */
PGG_API int pgg_ac_flow_many(const pgg_case *c, size_t count, const double *pd, const double *qd, const double *pg, const uint8_t *gen_on,
                             const uint8_t *branch_on, double tolerance, double *vm, double *va, int32_t *steps);
/* Distance to voltage collapse: the largest t for which the flow with all loads and generation multiplied by
 * 1 + t still has a solution, up to t_max, to within `accuracy`. */
PGG_API int pgg_loading_margin(const pgg_case *c, int enforce_q, double t_max, double accuracy, double *margin);

/* --- optimization ------------------------------------------------------------------------------------ */
/* minimize sum(q x^2 / 2 + c x) subject to A x = b, lo <= x <= hi (infinite bounds allowed), q >= 0.
 * price = d cost / d b. Interior point method; A needs no particular rank. Returns the iterations. */
PGG_API int pgg_qp(size_t n, size_t m, const double *q, const double *c, const int64_t *ptr, const int32_t *col, const double *val,
                   const double *b, const double *lo, const double *hi, double *x, double *price);

/* --- stability ------------------------------------------------------------------------------------------ */
/* Classical machines behind xd (pu on base_mva) with loads as fixed admittances, reduced to the n machines
 * (generators in service, in order). fault_bus < 0: no fault; open_branch < 0: none opened. g and b are n x n.
 * e and delta (internal voltage and angle) may be NULL. vm, va, gen_p, gen_q describe the solved state. */
PGG_API int pgg_reduce(const pgg_case *c, const double *vm, const double *va, const double *gen_p, const double *gen_q, const double *xd,
                       int32_t fault_bus, int32_t open_branch, double *g, double *b, double *e, double *delta);
typedef struct {
  size_t n;
  const double *e, *delta, *m, *d;                      /* m = 2 H / (2 pi f), d: pu per rad/s */
  const double *pre_g, *pre_b, *fault_g, *fault_b, *post_g, *post_b;
} pgg_machines;
/* Swing for `lanes` clearing times (s) at once, until `horizon` after clearing. stable[l] = 1 if no machine moved
 * more than pi from the centre of inertia; spread[l] is the largest such angle, capped there. */
PGG_API int pgg_swing(const pgg_machines *s, size_t lanes, const double *clearing, double horizon, uint8_t *stable, double *spread);
/* Longest clearing time that stays stable, by simulation, up to t_max. */
PGG_API int pgg_critical_clearing(const pgg_machines *s, double t_max, double horizon, double accuracy, double *seconds);
/* The same from the energy function: potential energy at the boundary crossed by the sustained-fault path (PEBS).
 * Ignores transfer conductance and damping, so use it to screen. Also returns the critical energy (pu). */
PGG_API int pgg_energy_clearing(const pgg_machines *s, double t_max, double *seconds, double *critical_energy);
/* Energy H of states (delta, omega) after the fault, n x lanes each, up to a constant. */
PGG_API void pgg_energy(const pgg_machines *s, size_t lanes, const double *delta, const double *omega, double *h);
/* Electromechanical oscillation frequencies (Hz) at delta, n - 1 of them ascending; undamped, no transfer conductance. */
PGG_API int pgg_modes(const pgg_machines *s, double *hz);
/* System frequency after losing `loss` (pu of load): one mass 2 h with load damping d, governors of droop r,
 * lag tg and limited reserve, and load shedding in `stages` steps at frequency deviations trip[k] < 0 (pu) of
 * shed[k] each. Per lane; nadir is the lowest deviation in pu, cut the load shed. */
PGG_API int pgg_frequency(size_t lanes, const double *loss, const double *h, const double *reserve, double d, double r, double tg,
                          size_t stages, const double *trip, const double *shed, double horizon, double *nadir, double *cut);

/* --- weather and adequacy -------------------------------------------------------------------------------- */
typedef struct { double diameter_mm, ohm_per_m_low, ohm_per_m_high, t_low, t_high, emissivity, absorptivity, elevation_m; } pgg_conductor;
/* Steady current limit (A) of a bare overhead conductor from its heat balance (IEEE 738-2012 correlations).
 * ambient in C, wind in m/s at wind_angle degrees to the line, solar in W/m2 on the conductor. */
PGG_API void pgg_line_rating(size_t n, const pgg_conductor *c, double limit_c, const double *ambient, const double *wind,
                             const double *wind_angle, const double *solar, double *ampere);
/* Distribution of capacity on outage for independent units: p[k] = P(outage = k steps), k = 0..size-1, where
 * size must exceed the sum of steps. */
PGG_API int pgg_outage_table(size_t units, const int32_t *steps, const double *unavailability, size_t size, double *p);
/* Per load value: probability of shortage and expected shortage, in steps, for `total` installed steps. */
PGG_API void pgg_adequacy(size_t size, const double *p, double total, size_t n, const double *load, double *lolp, double *shortage);

#ifdef __cplusplus
}
#endif
#endif
