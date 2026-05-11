// Port of the `covariance` C routine from the hapsim package
// (Giovanni Montana, GPL >= 2). Given a target correlation matrix for binary
// loci and the marginal allele frequencies, finds the covariance matrix of an
// underlying multivariate normal whose dichotomized values reproduce the
// requested binary correlations.

#include <Rcpp.h>
#include <cmath>

using namespace Rcpp;

static const double HS_PI = 3.141592654;

static inline double hs_max(double a, double b) { return a > b ? a : b; }
static inline double hs_min(double a, double b) { return a > b ? b : a; }
static inline double hs_sgn(double a) {
  if (a > 0) return 1.0;
  if (a < 0) return -1.0;
  return 0.0;
}

// standard normal density
static inline double ndf(double t) {
  return 0.398942280401433 * std::exp(-t * t / 2.0);
}

// standard normal CDF (Abramowitz & Stegun 26.2.17)
static double nc(double x) {
  static const double a[5] = {
    0.31938153, -0.356563782, 1.781477937, -1.821255978, 1.330274429
  };
  double result;
  if (x < -7.0) {
    result = ndf(x) / std::sqrt(1.0 + x * x);
  } else if (x > 7.0) {
    result = 1.0 - nc(-x);
  } else {
    double k = 0.2316419;
    k = 1.0 / (1.0 + k * std::fabs(x));
    result = 1.0 - ndf(x) * (k * (a[0] + k * (a[1] + k * (a[2] + k * (a[3] + k * a[4])))));
    if (x <= 0.0) result = 1.0 - result;
  }
  return result;
}

static inline double fxy(double x, double y, double a, double b, double rho) {
  double a_s = a / std::sqrt(2.0 * (1.0 - rho * rho));
  double b_s = b / std::sqrt(2.0 * (1.0 - rho * rho));
  return std::exp(a_s * (2.0 * x - a_s) + b_s * (2.0 * y - b_s)
                  + 2.0 * rho * (x - a_s) * (y - b_s));
}

// Drezner-style approximation; valid for a, b, rho <= 0
static double Ntwo(double a, double b, double rho) {
  static const double aij[4] = { 0.325303, 0.4211071, 0.1334425, 0.006374323 };
  static const double bij[4] = { 0.1337764, 0.6243247, 1.3425378, 2.2626645 };
  double result = 0.0;
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) {
      result += aij[i] * aij[j] * fxy(bij[i], bij[j], a, b, rho);
    }
  }
  return result * std::sqrt(1.0 - rho * rho) / HS_PI;
}

// bivariate standard normal CDF
static double pnorm2(double a, double b, double rho) {
  if (rho > 0.9999) return nc(hs_min(a, b));
  if (rho < -0.9999) return hs_max(0.0, nc(a) - nc(-b));

  double result;
  if (a * b * rho <= 0.0) {
    if (a <= 0.0 && b <= 0.0 && rho <= 0.0)
      result = Ntwo(a, b, rho);
    else if (a <= 0.0 && b * rho >= 0.0)
      result = nc(a) - Ntwo(a, -b, -rho);
    else if (b <= 0.0 && rho >= 0.0)
      result = nc(b) - Ntwo(-a, b, -rho);
    else
      result = nc(a) + nc(b) - 1.0 + Ntwo(-a, -b, rho);
  } else {
    double denom = std::sqrt(a * a - 2.0 * rho * a * b + b * b);
    double rho1 = (rho * a - b) * hs_sgn(a) / denom;
    double rho2 = (rho * b - a) * hs_sgn(b) / denom;
    result = pnorm2(a, 0.0, rho1) + pnorm2(b, 0.0, rho2)
             - (1.0 - hs_sgn(a) * hs_sgn(b)) / 4.0;
  }
  if (result < 0.0) result = 0.0;
  return result;
}

// bisection: rho s.t. pnorm2(x, y, rho) = c
static double findrho(double x, double y, double c) {
  double a = -1.0, b = 1.0, m = 0.0;
  const double precision = 0.00001;
  while ((b - a) > precision) {
    m = (a + b) / 2.0;
    double v = pnorm2(x, y, m);
    if (v == c) break;
    if (v < c) a = m; else b = m;
  }
  return m;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix hapsim_covariance(const Rcpp::NumericMatrix& cormat,
                                      const Rcpp::NumericVector& probs,
                                      const Rcpp::NumericVector& quants) {
  int n = cormat.nrow();
  if (cormat.ncol() != n) Rcpp::stop("cormat must be square.");
  if (probs.size() != n || quants.size() != n) {
    Rcpp::stop("probs and quants must have length equal to nrow(cormat).");
  }
  Rcpp::NumericMatrix V(n, n);
  for (int i = 0; i < n; ++i) {
    for (int j = i; j < n; ++j) {
      double c = cormat(i, j) * std::sqrt(probs[i] * (1.0 - probs[i])
                                          * probs[j] * (1.0 - probs[j]))
                 + probs[i] * probs[j];
      double r = findrho(quants[i], quants[j], c);
      V(i, j) = r;
      V(j, i) = r;
    }
  }
  return V;
}
