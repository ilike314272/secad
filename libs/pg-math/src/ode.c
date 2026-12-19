/* Adaptive integrators for ordinary differential equations and index-1 DAEs. */
#include "kernels.h"
#include "pgmath/pgmath.h"

#include <math.h>
#include <string.h>

int pgm_dopri5_resume(pgm_ode_batch f, void *ctx, size_t nvar, size_t lanes, double t0, double t1, double *h, double rtol,
                      double atol, size_t max_steps, double *y, double *reached) {
    static const double C[7] = {0, 1.0 / 5, 3.0 / 10, 4.0 / 5, 8.0 / 9, 1, 1};
    static const double A[7][6] = {
        {0}, {1.0 / 5}, {3.0 / 40, 9.0 / 40}, {44.0 / 45, -56.0 / 15, 32.0 / 9},
        {19372.0 / 6561, -25360.0 / 2187, 64448.0 / 6561, -212.0 / 729},
        {9017.0 / 3168, -355.0 / 33, 46732.0 / 5247, 49.0 / 176, -5103.0 / 18656},
        {35.0 / 384, 0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84}};
    static const double E[7] = {71.0 / 57600, 0, -71.0 / 16695, 71.0 / 1920, -17253.0 / 339200, 22.0 / 525, -1.0 / 40};
    const pgm_table *kt = pgm_kernels();
    if (!(t1 > t0) || !(rtol >= 0) || !(atol > 0)) return PGM_ERR_ARG;
    for (size_t l = 0; l < lanes; ++l) if (!(h[l] > 0)) return PGM_ERR_ARG;
    if (lanes == 0 || nvar == 0) return PGM_OK;
    const size_t size = nvar * lanes;
    double *work = pgm_alloc((8 * size + 4 * lanes) * sizeof(double));
    if (!work) return PGM_ERR_MEMORY;
    double *k[7], *ynew = work + 7 * size, *t = ynew + size, *step = t + lanes, *ts = step + lanes, *err = ts + lanes;
    for (int i = 0; i < 7; ++i) k[i] = work + (size_t)i * size;
    for (size_t l = 0; l < lanes; ++l) t[l] = t0;
    int status = f(ctx, lanes, t, y, k[0]) ? PGM_ERR_CALLBACK : PGM_ERR_STEPS;
    for (size_t n = 0; n < max_steps && status == PGM_ERR_STEPS; ++n) {
        for (size_t l = 0; l < lanes; ++l) step[l] = h[l] < t1 - t[l] ? h[l] : t1 - t[l];  /* 0 once finished */
        for (int s = 1; s < 7; ++s) {
            kt->drk_combine(nvar, lanes, (size_t)s, A[s], (const double *const *)k, step, y, ynew);
            for (size_t l = 0; l < lanes; ++l) ts[l] = t[l] + C[s] * step[l];
            if (f(ctx, lanes, ts, ynew, k[s])) { status = PGM_ERR_CALLBACK; goto done; }
        }
        kt->drk_error(nvar, lanes, 7, E, (const double *const *)k, step, y, ynew, rtol, atol, err);
        kt->drk_accept(nvar, lanes, err, ynew, y);
        kt->drk_accept(nvar, lanes, err, k[6], k[0]);  /* the last stage is the next first stage */
        size_t left = 0;
        for (size_t l = 0; l < lanes; ++l) {
            if (err[l] <= 1) t[l] = h[l] < t1 - t[l] ? t[l] + step[l] : t1;
            left += t[l] < t1;
            ts[l] = err[l] > 1e-10 ? err[l] : 1e-10;
        }
        kt->dpow1(lanes, ts, -0.2, ts);
        for (size_t l = 0; l < lanes; ++l) {
            const double g = 0.9 * ts[l];
            const double next = step[l] * (g < 0.2 ? 0.2 : g > 5 ? 5 : g);
            /* An accepted step that was cut short at t1 says nothing against the longer one planned. */
            if (step[l] > 0 && (err[l] > 1 || step[l] == h[l] || next > h[l])) h[l] = next;
        }
        if (!left) status = PGM_OK;
    }
done:
    if (reached) memcpy(reached, t, lanes * sizeof(double));
    pgm_free(work);
    return status;
}

int pgm_dopri5(pgm_ode_batch f, void *ctx, size_t nvar, size_t lanes, double t0, double t1, double h0, double rtol,
               double atol, size_t max_steps, double *y, double *reached) {
    if (!(h0 > 0)) return PGM_ERR_ARG;
    double *h = pgm_alloc((lanes ? lanes : 1) * sizeof(double));
    if (!h) return PGM_ERR_MEMORY;
    for (size_t l = 0; l < lanes; ++l) h[l] = h0;
    const int status = pgm_dopri5_resume(f, ctx, nvar, lanes, t0, t1, h, rtol, atol, max_steps, y, reached);
    pgm_free(h);
    return status;
}

/* Coefficients of RODAS3 (Sandu et al., 1997) in the form that avoids products with the Jacobian:
 * (M/(h g) - J) u_i = f(t + a_i h, y + sum A_ij u_j) + M sum C_ij u_j / h + h G_i df/dt. */
int pgm_rodas3(pgm_ode f, pgm_jac jac, void *ctx, size_t n, const double *mass, double t0, double t1, double h0,
               double rtol, double atol, size_t max_steps, double *y, size_t *steps) {
    static const double g = 0.5, al[4] = {0, 0, 1, 1}, G[4] = {0.5, 1.5, 0, 0};
    static const double A[4][3] = {{0, 0, 0}, {0, 0, 0}, {2, 0, 0}, {2, 0, 1}};
    static const double Cc[4][3] = {{0, 0, 0}, {4, 0, 0}, {1, -1, 0}, {1, -1, -8.0 / 3}};
    static const double B[4] = {2, 0, 1, 1};
    if (!(h0 > 0) || !(t1 > t0) || !(rtol >= 0) || !(atol > 0)) return PGM_ERR_ARG;
    if (n == 0) return PGM_OK;
    double *w = pgm_alloc((2 * n * n + 8 * n) * sizeof(double));
    size_t *piv = pgm_alloc(n * sizeof(size_t)), count = 0;
    int status = w && piv ? PGM_ERR_STEPS : PGM_ERR_MEMORY, fresh = 1;
    double *J = w, *lu = w ? J + n * n : w, *u[4], *f0 = NULL, *ft = NULL, *fs = NULL, *ys = NULL, t = t0, h = h0;
    if (w) {
        for (size_t i = 0; i < 4; ++i) u[i] = lu + n * n + i * n;
        f0 = u[3] + n; ft = f0 + n; fs = ft + n; ys = fs + n;
    }
    for (; status == PGM_ERR_STEPS && count < max_steps; ++count) {
        const double s = h < t1 - t ? h : t1 - t;
        if (fresh) {  /* new point: evaluate f, df/dt and the Jacobian once */
            const double dt = 1e-8 * (fabs(t) > s ? fabs(t) : s);
            if (f(ctx, t, y, f0) || f(ctx, t + dt, y, ft)) { status = PGM_ERR_CALLBACK; break; }
            for (size_t i = 0; i < n; ++i) ft[i] = (ft[i] - f0[i]) / dt;
            if (jac) {
                if (jac(ctx, t, y, J)) { status = PGM_ERR_CALLBACK; break; }
            } else {
                for (size_t c = 0; c < n; ++c) {
                    const double keep = y[c], d = 1.5e-8 * (fabs(keep) > 1e-5 ? fabs(keep) : 1e-5);
                    y[c] = keep + d;
                    const double real_d = y[c] - keep;
                    const int bad = f(ctx, t, y, fs);
                    y[c] = keep;
                    if (bad) { status = PGM_ERR_CALLBACK; break; }
                    for (size_t r = 0; r < n; ++r) J[r * n + c] = (fs[r] - f0[r]) / real_d;
                }
                if (status != PGM_ERR_STEPS) break;
            }
            fresh = 0;
        }
        for (size_t i = 0; i < n * n; ++i) lu[i] = -J[i];
        for (size_t i = 0; i < n; ++i) lu[i * n + i] += (mass ? mass[i] : 1) / (s * g);
        const int singular = pgm_dgetrf(n, lu, n, piv);
        if (singular < 0) { status = singular; break; }
        if (singular) { h = s * 0.5; continue; }
        for (size_t i = 0; i < 4; ++i) {
            const double *fi = i < 2 ? f0 : fs;  /* the second stage is at the same point as the first */
            if (i >= 2) {
                for (size_t v = 0; v < n; ++v) ys[v] = y[v] + A[i][0] * u[0][v] + A[i][1] * u[1][v] + (i == 3 ? A[3][2] * u[2][v] : 0);
                if (f(ctx, t + al[i] * s, ys, fs)) { status = PGM_ERR_CALLBACK; break; }
            }
            for (size_t v = 0; v < n; ++v) {
                double c = 0;
                for (size_t j = 0; j < i; ++j) c += Cc[i][j] * u[j][v];
                u[i][v] = fi[v] + (mass ? mass[v] : 1) * c / s + s * G[i] * ft[v];
            }
            pgm_dgetrs(n, 1, lu, n, piv, u[i], 1);
        }
        if (status != PGM_ERR_STEPS) break;
        double err = 0;
        for (size_t v = 0; v < n; ++v) {
            ys[v] = y[v] + B[0] * u[0][v] + B[1] * u[1][v] + B[2] * u[2][v] + B[3] * u[3][v];
            const double big = fabs(y[v]) > fabs(ys[v]) ? fabs(y[v]) : fabs(ys[v]), e = fabs(u[3][v]) / (atol + rtol * big);
            if (!(e <= err)) err = e;  /* also keeps NaN */
            if (isnan(e)) { err = 1e30; break; }
        }
        if (err < 1e-10) err = 1e-10;
        double factor;
        pgm_dpow1(1, &err, -1.0 / 3, &factor);  /* not cbrt, which differs between C libraries */
        factor *= 0.9;
        factor = factor < 0.2 ? 0.2 : factor > 5 ? 5 : factor;
        if (err <= 1) {
            const int last = !(h < t1 - t);
            t = last ? t1 : t + s;
            memcpy(y, ys, n * sizeof(double));
            fresh = 1;
            if (last) status = PGM_OK;
        }
        h = s * factor;
    }
    if (steps) *steps = count;
    pgm_free(w);
    pgm_free(piv);
    return status;
}
