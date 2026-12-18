/* Per-observation average of the negative log likelihood and its first
   two derivatives in (gamma, mu, log sigma). R handles the constraints. */
#include <R.h>
#include <Rinternals.h>
#include <math.h>

SEXP gev_derivatives(SEXP data, SEXP parameters) {
    const double *x = REAL(data), *p = REAL(parameters);
    const int n = LENGTH(data);
    const double g = p[0], location = p[1], inverse_scale = exp(-p[2]);
    double sums[10] = {0};
    for (int i = 0; i < n; ++i) {
        const double z = (x[i] - location) * inverse_scale;
        const double t = g * z;
        if (t <= -1.0) return R_NilValue;
        const double b = 1.0 / (1.0 + t);
        double w, wg, wgg;
        if (fabs(t) < 0.005) {
            w = z * (1 + t * (-0.5 + t * (1.0/3 + t * (-0.25 + t * (0.2 + t * (-1.0/6 + t/7))))));
            wg = z*z * (-0.5 + t * (2.0/3 + t * (-0.75 + t * (0.8 + t * (-5.0/6 + t * (6.0/7 - 0.875*t))))));
            wgg = z*z*z * (2.0/3 + t * (-1.5 + t * (2.4 + t * (-10.0/3 + t * (30.0/7 - 5.25*t)))));
        } else {
            w = log1p(t) / g;
            wg = (z*b - w) / g;
            wgg = (-z*z*b*b - 2*wg) / g;
        }
        const double u = exp(-w);
        if (!R_FINITE(u)) return R_NilValue;
        const double a = 1 + g - u;
        const double wm = -inverse_scale * b, ws = -z * b;
        sums[0] += (1 + g) * w + u;
        sums[1] += w + a * wg;
        sums[2] += a * wm;
        sums[3] += a * ws;
        /* Upper triangle gg, gm, gs, mm, ms, ss. */
        sums[4] += 2*wg + a*wgg + u*wg*wg;
        sums[5] += wm + a*wm*ws + u*wg*wm;
        sums[6] += ws + a*ws*ws + u*wg*ws;
        sums[7] += (u - a*g)*wm*wm;
        sums[8] += -a*wm*b + u*wm*ws;
        sums[9] += -a*ws*b + u*ws*ws;
    }
    SEXP result = PROTECT(allocVector(REALSXP,10));
    for (int k = 0; k < 10; ++k) REAL(result)[k] = sums[k] / n;
    REAL(result)[0] += p[2];
    REAL(result)[3] += 1;
    UNPROTECT(1);
    return result;
}
