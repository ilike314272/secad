// Conductor ratings from weather, and capacity adequacy.
#include <algorithm>
#include <cmath>

#include "pggrid/pggrid.h"

extern "C" {

void pgg_line_rating(size_t n, const pgg_conductor *c, double limit, const double *ambient, const double *wind, const double *wind_angle, const double *solar, double *ampere) {
  const double d = c->diameter_mm / 1000, pi = 3.14159265358979323846;
  const double ohm = c->ohm_per_m_low + (c->ohm_per_m_high - c->ohm_per_m_low) * (limit - c->t_low) / (c->t_high - c->t_low);
  for (size_t i = 0; i < n; ++i) {
    const double rise = limit - ambient[i], film = (limit + ambient[i]) / 2, sun = c->absorptivity * solar[i] * d;
    if (!(rise > 0)) { ampere[i] = 0; continue; }
    const double he = c->elevation_m, density = (1.293 - 1.525e-4 * he + 6.379e-9 * he * he) / (1 + 0.00367 * film);
    const double viscosity = 1.458e-6 * std::pow(film + 273, 1.5) / (film + 383.4), conductivity = 2.424e-2 + 7.477e-5 * film - 4.407e-9 * film * film;
    const double re = d * density * wind[i] / viscosity, angle = wind_angle[i] * pi / 180;
    const double direction = 1.194 - std::cos(angle) + 0.194 * std::cos(2 * angle) + 0.368 * std::sin(2 * angle);
    const double forced = direction * conductivity * rise * std::max(1.01 + 1.35 * std::pow(re, 0.52), 0.754 * std::pow(re, 0.6));
    const double still = 3.645 * std::sqrt(density) * std::pow(d, 0.75) * std::pow(rise, 1.25);
    const double radiated = 17.8 * d * c->emissivity * (std::pow((limit + 273) / 100, 4) - std::pow((ambient[i] + 273) / 100, 4));
    ampere[i] = std::sqrt(std::max(0.0, std::max(forced, still) + radiated - sun) / ohm);
  }
}

int pgg_outage_table(size_t units, const int32_t *steps, const double *q, size_t size, double *p) {
  size_t top = 0;
  std::fill_n(p, size, 0.0);
  if (!size) return PGG_ERR_ARG;
  p[0] = 1;
  for (size_t u = 0; u < units; ++u) {
    if (steps[u] < 0 || !(q[u] >= 0 && q[u] <= 1) || top + (size_t)steps[u] >= size) return PGG_ERR_ARG;
    const size_t s = (size_t)steps[u];
    top += s;
    for (size_t k = top + 1; k-- > 0;) p[k] = p[k] * (1 - q[u]) + (k >= s ? p[k - s] * q[u] : 0);
  }
  return 0;
}

void pgg_adequacy(size_t size, const double *p, double total, size_t n, const double *load, double *lolp, double *shortage) {
  for (size_t i = 0; i < n; ++i) {
    double chance = 0, expected = 0;
    for (size_t k = size; k-- > 0;) {  // from the tail, so that small terms add up exactly enough
      const double missing = load[i] - (total - (double)k);
      if (missing <= 1e-9) break;
      chance += p[k];
      expected += p[k] * missing;
    }
    lolp[i] = chance;
    shortage[i] = expected;
  }
}
}
