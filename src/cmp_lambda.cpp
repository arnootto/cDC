#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// Online log-sum-exp for Z, mean, var at t = log(lambda).
// Returns 1 if the tail could not be certified within max_y, else 0.
static int cmp_mom(double t, double nu, int max_y, double tol_tail,
                   double* logZ, double* mean, double* var) {
  // Weights peak near y* = exp(t/nu). If that is past max_y we cannot certify,
  // and the mean is enormous -- bail out instead of summing max_y terms.
  if (!R_finite(t) || !R_finite(nu) || nu <= 0.0) {
    *logZ = R_PosInf; *mean = R_PosInf; *var = R_PosInf;
    return 1;
  }
  if (t / nu > std::log(0.5 * (double)max_y)) {
    *logZ = R_PosInf; *mean = R_PosInf; *var = R_PosInf;
    return 1;
  }

  double M  = 0.0;                       // running max log-weight (y=0 gives 0)
  double S0 = 1.0, S1 = 0.0, S2 = 0.0;   // rescaled sums of w, y*w, y^2*w
  int truncated = 1;

  for (int y = 1; y <= max_y; y++) {
    double lw = y * t - nu * R::lgammafn((double)y + 1.0);

    if (lw > M) {                        // rescale to keep exp() in range
      double sh = std::exp(M - lw);
      S0 *= sh; S1 *= sh; S2 *= sh;
      M = lw;
    }
    double w = std::exp(lw - M);
    S0 += w; S1 += y * w; S2 += (double)y * y * w;

    // log-ratio of the NEXT term; decreasing in y, so it bounds all later ones
    double inc = t - nu * std::log((double)y + 1.0);
    if (inc < -1e-10) {
      double r  = std::exp(inc);
      double q  = r / (1.0 - r);
      double t0 = w * q;                                     // bound on sum_{j>y} w_j
      double t1 = w * ((double)y * q + r / ((1.0 - r) * (1.0 - r)));
      if (t0 < tol_tail * S0 && t1 < tol_tail * (S1 + 1.0)) { truncated = 0; break; }
    }
  }
  *logZ = M + std::log(S0);
  *mean = S1 / S0;
  *var  = S2 / S0 - (*mean) * (*mean);
  if (*var < 0.0) *var = 0.0;            // guard cancellation in S2/S0 - mean^2
  return truncated;
}

// [[Rcpp::export]]
List comp_lambda2(NumericVector mu, NumericVector nu,
                  double tol = 1e-12, int max_y = 2000000,
                  int max_iter = 400, double tol_tail = 1e-14) {
  int nmu = mu.size(), nnu = nu.size();
  if (nmu < 1) stop("mu must have length >= 1");
  if (nnu < 1) stop("nu must have length >= 1");
  if (nnu != 1 && nnu != nmu)
    stop("nu must have length 1 or length(mu) (got %d vs %d)", nnu, nmu);

  int n = nmu;
  NumericVector lam(n), lt(n), lz(n), mn(n), vr(n), resid(n), lmode(n);
  IntegerVector ok(n), trunc(n);

  for (int i = 0; i < n; i++) {
    double v = nu[nnu == 1 ? 0 : i];     // RECYCLE: never read past the end
    double m = mu[i];
    double lZ, me, va;

    // reject non-finite / non-positive input instead of solving garbage
    if (!R_finite(m) || m <= 0.0 || !R_finite(v) || v <= 0.0) {
      lt[i] = NA_REAL; lam[i] = NA_REAL; lz[i] = NA_REAL; lmode[i] = NA_REAL;
      mn[i] = NA_REAL; vr[i]  = NA_REAL; resid[i] = NA_REAL;
      trunc[i] = 1; ok[i] = 0;
      continue;
    }

    // continuous initial guess: Poisson-type blended into the geometric limit
    double gpois = v * std::log(m + (v - 1.0) / (2.0 * v) + 1e-8);
    double ggeom = std::log(m / (1.0 + m));
    double wg    = 1.0 / (1.0 + std::exp(-(v - 0.5) / 0.15));
    double t     = R_finite(gpois) ? (wg * gpois + (1.0 - wg) * ggeom) : ggeom;
    if (!R_finite(t)) t = ggeom;

    // KEY: step in units of nu, so log(mode) = t/nu moves by a bounded amount
    double h = 0.5 * v;
    if (h < 1e-9) h = 1e-9;
    if (h > 20.0) h = 20.0;

    double lo = t - h, hi = t + h;
    double step = h;
    int g = 0;
    cmp_mom(lo, v, max_y, tol_tail, &lZ, &me, &va);
    while (R_finite(me) && me > m && g++ < 2000) {
      hi = lo; step *= 2.0; lo -= step;
      cmp_mom(lo, v, max_y, tol_tail, &lZ, &me, &va);
    }
    step = h; g = 0;
    cmp_mom(hi, v, max_y, tol_tail, &lZ, &me, &va);
    while (R_finite(me) && me < m && g++ < 2000) {
      lo = hi; step *= 2.0; hi += step;
      cmp_mom(hi, v, max_y, tol_tail, &lZ, &me, &va);
    }

    t = 0.5 * (lo + hi);
    cmp_mom(t, v, max_y, tol_tail, &lZ, &me, &va);
    double f = me - m;

    for (int it = 0; it < max_iter; it++) {
      if (!R_finite(f) || f > 0) hi = t; else lo = t;
      double tn;
      if (R_finite(f) && R_finite(va) && va > 0) {
        tn = t - f / va;                       // dm/dt = Var(Y), exact
        if (!(tn > lo && tn < hi)) tn = 0.5 * (lo + hi);
      } else {
        tn = 0.5 * (lo + hi);
      }
      if (std::fabs(tn - t) < tol * (std::fabs(t) + 1.0)) { t = tn; break; }
      t = tn;
      cmp_mom(t, v, max_y, tol_tail, &lZ, &me, &va);
      f = me - m;
    }

    // single authoritative evaluation AT the root -- flag is not accumulated
    int tr = cmp_mom(t, v, max_y, tol_tail, &lZ, &me, &va);
    f = me - m;

    lt[i]  = t;  lam[i] = std::exp(t);  lz[i] = lZ;  lmode[i] = t / v;
    mn[i]  = me; vr[i]  = va;           resid[i] = f;  trunc[i] = tr;
    ok[i]  = (R_finite(f) && std::fabs(f) <= 1e-9 * (m + 1.0)
                && tr == 0 && R_finite(lZ)) ? 1 : 0;
  }
  return List::create(_["lambda"] = lam, _["loglambda"] = lt, _["logZ"] = lz,
                      _["mean"] = mn, _["var"] = vr, _["resid"] = resid,
                        _["logmode"] = lmode, _["ok"] = ok, _["truncated"] = trunc);
}

// [[Rcpp::export]]
NumericVector dCMP_log(IntegerVector y, double t, double nu, double logZ) {
  int n = y.size(); NumericVector out(n);
  for (int i = 0; i < n; i++) {
    if (y[i] == NA_INTEGER || y[i] < 0) { out[i] = R_NegInf; continue; }
    out[i] = y[i] * t - nu * R::lgammafn((double)y[i] + 1.0) - logZ;
  }
  return out;
}
