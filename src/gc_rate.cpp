#include <Rcpp.h>
#include <cfloat>
using namespace Rcpp;

static double gcm(double b, double a, int max_y) {
  double s = 0.0;
  for (int k = 1; k <= max_y; k++) {
    double p = R::pgamma(b, k * a, 1.0, 1, 0);
    s += p;
    if (p < 1e-16) break;
  }
  return s;
}
static double gcd(double b, double a, int max_y) {   // d/db of gcm
  double s = 0.0;
  for (int k = 1; k <= max_y; k++) {
    double d = R::dgamma(b, k * a, 1.0, 0);
    s += d;
    if (d < 1e-16 && k * a > b) break;
  }
  return s;
}

// [[Rcpp::export]]
List comp_betas2(NumericVector mu, NumericVector kappa,
                 double tol = 1e-12, int max_y = 100000, int max_iter = 200) {
  int n = mu.size();
  NumericVector beta(n), resid(n);
  IntegerVector ok(n);

  for (int i = 0; i < n; i++) {
    double a = kappa[i], m = mu[i];
    double lo = std::log(m * a) - 2.0, hi = lo + 4.0;
    int g = 0;
    while (gcm(std::exp(lo), a, max_y) > m && g++ < 300) { hi = lo; lo -= 4.0; }
    g = 0;
    while (gcm(std::exp(hi), a, max_y) < m && g++ < 300) { lo = hi; hi += 4.0; }

    double t = 0.5 * (lo + hi), f = gcm(std::exp(t), a, max_y) - m;
    for (int it = 0; it < max_iter; it++) {
      if (f > 0) hi = t; else lo = t;
      double b  = std::exp(t);
      double df = gcd(b, a, max_y) * b;            // chain rule for log scale
      double tn = (df > 0) ? t - f / df : 0.5 * (lo + hi);
      if (!(tn > lo && tn < hi)) tn = 0.5 * (lo + hi);
      if (std::fabs(tn - t) < tol * (std::fabs(t) + 1.0)) { t = tn; break; }
      t = tn;
      f = gcm(std::exp(t), a, max_y) - m;
    }
    beta[i]  = std::exp(t);
    resid[i] = f;
    ok[i]    = (std::fabs(f) <= 1e-9 * (m + 1.0)) ? 1 : 0;
  }
  return List::create(_["beta"] = beta, _["ok"] = ok, _["resid"] = resid);
}
