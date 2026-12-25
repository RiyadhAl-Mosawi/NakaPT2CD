// =============================================================================
// NakagamiPT2C.cpp
// C++ functions for: classical and Bayesian inference of the capability index
// S'_pmk for the Nakagami distribution under progressive type-II censoring.
//
// Parameterization (as in the paper): lambda = (nu, xi), nu = shape, xi = scale,
//     Y^2 ~ Gamma(shape = nu, scale = xi/nu),   nu >= 0.5, xi > 0.
//
// Source file of the R package NakaPT2CD.
// spec = c(L, U, T, gamma)
// =============================================================================
#include <Rcpp.h>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

static const double NU_MIN = 0.5;           // lower bound of the shape parameter

// -----------------------------------------------------------------------------
// 1. Data generation: Balakrishnan and Sandhu (1995)
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
NumericVector rpt2c_naka(double nu, double xi, NumericVector r) {
  int m = r.size();
  std::vector<double> lv(m);
  double cumr = 0.0;
  for (int i = 0; i < m; i++) {             // V_i = W_i^{1/(i + r_m + ... + r_{m-i+1})}
    cumr += r[m - 1 - i];
    lv[i] = std::log(unif_rand()) / (i + 1.0 + cumr);
  }
  NumericVector y(m);
  double ls = 0.0;                          // log survival prob. of the i-th failure
  for (int i = 0; i < m; i++) {             // 1 - U_i = V_m V_{m-1} ... V_{m-i+1}
    ls += lv[m - 1 - i];
    y[i] = std::sqrt(R::qgamma(ls, nu, xi / nu, 0, 1));
  }
  return y;
}

// -----------------------------------------------------------------------------
// 2. Log-likelihood and log-PS functions
// -----------------------------------------------------------------------------
static double logpdf(double y, double nu, double xi) {
  return M_LN2 + nu * std::log(nu / xi) - R::lgammafn(nu)
       + (2.0 * nu - 1.0) * std::log(y) - nu * y * y / xi;
}
static double logsurv(double y, double nu, double xi) {
  return R::pgamma(nu * y * y / xi, nu, 1.0, 0, 1);
}
// log(exp(a) - exp(b)), a > b
static double logdiff(double a, double b) { return a + std::log(-std::expm1(b - a)); }

static double loglik(double nu, double xi, const NumericVector& y, const NumericVector& r) {
  if (!(nu > 0) || !(xi > 0)) return R_NegInf;
  double s = 0.0;
  for (int i = 0; i < y.size(); i++) {
    s += logpdf(y[i], nu, xi);
    if (r[i] > 0) s += r[i] * logsurv(y[i], nu, xi);
  }
  return s;
}
static double logps(double nu, double xi, const NumericVector& y, const NumericVector& r) {
  if (!(nu > 0) || !(xi > 0)) return R_NegInf;
  int m = y.size();
  // each spacing is computed from the tail in which it is numerically accurate
  double s = 0.0, w0 = 0.0, lF0 = R_NegInf, lS0 = 0.0;
  bool hasS = true;                           // is lS0 = log S(y_{i-1}) available?
  for (int i = 0; i < m; i++) {
    double w = nu * y[i] * y[i] / xi, lS = 0.0, lF = 0.0;
    bool upper = w > nu, needS = upper || r[i] > 0 || i == m - 1;
    if (needS)  lS = R::pgamma(w, nu, 1.0, 0, 1);
    if (!upper) lF = R::pgamma(w, nu, 1.0, 1, 1);
    if (i > 0 && y[i] <= y[i - 1]) s += logpdf(y[i], nu, xi);   // tied failure times
    else if (upper) {
      if (!hasS) lS0 = R::pgamma(w0, nu, 1.0, 0, 1);
      s += logdiff(lS0, lS);
    } else s += i == 0 ? lF : logdiff(lF, lF0);
    if (r[i] > 0) s += r[i] * lS;
    w0 = w; lF0 = lF; lS0 = lS; hasS = needS;
  }
  return s + lS0;                             // last spacing: 1 - F(y_m)
}
// [[Rcpp::export]]
double logU(NumericVector par, NumericVector y, NumericVector r, std::string type) {
  return type == "PS" ? logps(par[0], par[1], y, r) : loglik(par[0], par[1], y, r);
}
// log of Jeffreys' prior (complete sample): sqrt(nu*trigamma(nu) - 1)/xi
static double logprior(double nu, double xi) {
  double a = nu * R::trigamma(nu) - 1.0;
  if (nu > 1e4) a = 0.5 / nu;                 // asymptotic value, avoids cancellation
  return 0.5 * std::log(a) - std::log(xi);
}

// -----------------------------------------------------------------------------
// 3. The index S'_pmk and its gradient
// -----------------------------------------------------------------------------
static double naka_mean(double nu, double xi) {
  return std::exp(R::lgammafn(nu + 0.5) - R::lgammafn(nu)) * std::sqrt(xi / nu);
}
// exp(d) - d - 1 without cancellation
static double linex0(double d) {
  return std::fabs(d) < 1e-3 ? d * d * (0.5 + d * (1.0 / 6.0 + d / 24.0)) : std::expm1(d) - d;
}
static double spmk(double nu, double xi, const NumericVector& spec) {
  double L = spec[0], U = spec[1], T = spec[2], g = spec[3];
  double mu = naka_mean(nu, xi), s2 = xi - mu * mu;
  double p = R::pgamma(nu * L * L / xi, nu, 1.0, 1, 0) + R::pgamma(nu * U * U / xi, nu, 1.0, 0, 0);
  double Q = R::qnorm(0.5 * p, 0.0, 1.0, 0, 0);            // Phi^{-1}(1 - p/2)
  return Q / (3.0 * std::sqrt(1.0 + 2.0 * linex0(g * (mu - T)) / (s2 * g * g)));
}
// [[Rcpp::export]]
double spmk_fun(NumericVector par, NumericVector spec) { return spmk(par[0], par[1], spec); }

// -----------------------------------------------------------------------------
// 4. Moments of W = nu Y^2/xi ~ Gamma(nu, 1) truncated to (a, b)
//    Composite 16-point Gauss-Legendre rule; variable x = log(w) for w < 1.
//    The weights are normalized, so narrow intervals cause no cancellation.
// -----------------------------------------------------------------------------
static const double GX[8] = {0.0950125098376374, 0.2816035507792589, 0.4580167776572274,
  0.6178762444026438, 0.7554044083550030, 0.8656312023878318, 0.9445750230732326, 0.9894009349916499};
static const double GW[8] = {0.1894506104550685, 0.1826034150449236, 0.1691565193950025,
  0.1495959888165767, 0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541};

struct Mom { double Elog, Ew, Vlog, Vw, Clw; };

static Mom trunc_mom(double a, double b, double nu) {
  std::vector<double> lw, w, le;              // log(w), w, log(weight)
  lw.reserve(512); w.reserve(512); le.reserve(512);
  if (!R_finite(b)) {                         // effective upper limit
    double mx = std::max(a, nu);
    b = mx + 40.0 + 9.0 * std::sqrt(mx);
  }
  if (a < 1.0) {                              // part below 1, in x = log(w)
    double hi = std::log(std::min(b, 1.0));
    double lo = std::max(a > 0 ? std::log(a) : R_NegInf, hi - 45.0 / nu);
    int K = std::max(1, (int)std::ceil((hi - lo) / 2.0));
    double h = (hi - lo) / K;
    for (int k = 0; k < K; k++) for (int j = 0; j < 8; j++) for (int s = -1; s <= 1; s += 2) {
      double x = lo + h * (k + 0.5 + 0.5 * s * GX[j]);
      double ex = std::exp(x);
      lw.push_back(x); w.push_back(ex); le.push_back(std::log(GW[j] * h) + nu * x - ex);
    }
  }
  if (b > 1.0) {                              // part above 1, in w
    double lo = std::max(a, 1.0);
    int K = std::max(1, (int)std::ceil((b - lo) / 3.0));
    double h = (b - lo) / K;
    for (int k = 0; k < K; k++) for (int j = 0; j < 8; j++) for (int s = -1; s <= 1; s += 2) {
      double x = lo + h * (k + 0.5 + 0.5 * s * GX[j]);
      double lx = std::log(x);
      lw.push_back(lx); w.push_back(x); le.push_back(std::log(GW[j] * h) + (nu - 1.0) * lx - x);
    }
  }
  double mx = *std::max_element(le.begin(), le.end());
  double s0 = 0, s1 = 0, s2 = 0;
  size_t n = le.size();
  for (size_t i = 0; i < n; i++) {
    le[i] = std::exp(le[i] - mx);
    s0 += le[i]; s1 += le[i] * lw[i]; s2 += le[i] * w[i];
  }
  Mom M; M.Elog = s1 / s0; M.Ew = s2 / s0; M.Vlog = M.Vw = M.Clw = 0.0;
  for (size_t i = 0; i < n; i++) {
    double d1 = lw[i] - M.Elog, d2 = w[i] - M.Ew;
    M.Vlog += le[i] * d1 * d1; M.Vw += le[i] * d2 * d2; M.Clw += le[i] * d1 * d2;
  }
  M.Vlog /= s0; M.Vw /= s0; M.Clw /= s0;
  return M;
}
// Exported for checking: E1 = E(Z^2 | c1<Z<c2), E2 = E(log Z | c1<Z<c2)
// [[Rcpp::export]]
NumericVector E12(double c1, double c2, double nu, double xi) {
  double k = nu / xi;
  Mom M = trunc_mom(k * c1 * c1, R_finite(c2) ? k * c2 * c2 : R_PosInf, nu);
  return NumericVector::create(_["E1"] = M.Ew / k, _["E2"] = 0.5 * (M.Elog - std::log(k)));
}

// Gradient of S'_pmk with respect to (nu, xi)
// [[Rcpp::export]]
NumericVector spmk_grad(NumericVector par, NumericVector spec) {
  double nu = par[0], xi = par[1];
  double L = spec[0], U = spec[1], T = spec[2], g = spec[3];
  double psi = R::digamma(nu), lg = R::lgammafn(nu);
  double dp_nu = 0.0, dp_xi = 0.0, p = 0.0;
  if (L > 0) {                                // d F(L)
    double u = nu * L * L / xi, f = std::exp(nu * std::log(u) - u - lg);
    double F = R::pgamma(u, nu, 1.0, 1, 0);
    p += F; dp_xi -= f / xi;
    dp_nu += F * (trunc_mom(0.0, u, nu).Elog - psi) + f / nu;
  }
  if (R_finite(U)) {                          // d {1 - F(U)}
    double u = nu * U * U / xi, f = std::exp(nu * std::log(u) - u - lg);
    double S = R::pgamma(u, nu, 1.0, 0, 0);
    p += S; dp_xi += f / xi;
    if (S > 0) dp_nu += S * (trunc_mom(u, R_PosInf, nu).Elog - psi) - f / nu;
  }
  double Q = R::qnorm(0.5 * p, 0.0, 1.0, 0, 0), phi = R::dnorm(Q, 0.0, 1.0, 0);
  double mu = naka_mean(nu, xi), s2 = xi - mu * mu;
  double mu_nu = mu * (R::digamma(nu + 0.5) - psi - 0.5 / nu), mu_xi = 0.5 * mu / xi;
  double s2_nu = -2.0 * mu * mu_nu, s2_xi = s2 / xi;
  double A = linex0(g * (mu - T)), eA = g * std::expm1(g * (mu - T));   // eA = dA/dmu
  double D = 1.0 + 2.0 * A / (g * g * s2);
  double D_nu = 2.0 / (g * g) * (eA * mu_nu / s2 - A * s2_nu / (s2 * s2));
  double D_xi = 2.0 / (g * g) * (eA * mu_xi / s2 - A * s2_xi / (s2 * s2));
  double c1 = 1.0 / (3.0 * std::sqrt(D)), c2 = Q / (6.0 * std::pow(D, 1.5));
  // chain rule: dQ = -dp / {2 phi(Q)}
  return NumericVector::create(-c1 * dp_nu / (2.0 * phi) - c2 * D_nu,
                               -c1 * dp_xi / (2.0 * phi) - c2 * D_xi);
}

// -----------------------------------------------------------------------------
// 5. EM algorithm and missing-information matrix (LK and PS functions)
// -----------------------------------------------------------------------------
// Root of digamma(v) - log(v) = -s, s > 0 (unique; Newton iterations in 1/v)
static double solve_nu(double s) {
  double v = (3.0 - s + std::sqrt((s - 3.0) * (s - 3.0) + 24.0 * s)) / (12.0 * s);
  for (int k = 0; k < 50; k++) {
    double f = std::log(v) - R::digamma(v) - s;
    double iv = 1.0 / v + f / (v * v * (1.0 / v - R::trigamma(v)));
    double vn = iv > 0 ? 1.0 / iv : 0.5 * v;
    if (std::fabs(vn - v) < 1e-12 * v) return vn;
    v = vn;
  }
  return v;
}

struct Suff { double S1, S2; double I11, I12, I22; };   // E-step sums and missing information

// S1 = sum of x^2, S2 = sum of log(x) (conditional expectations), I = missing information
static Suff estep(double nu, double xi, const NumericVector& y, const NumericVector& r, bool ps) {
  int m = y.size();
  double k = nu / xi, lk = std::log(k);
  Suff s = {0, 0, 0, 0, 0};
  auto add = [&](double a, double b, double n) {
    Mom M = trunc_mom(a, b, nu);
    s.S1 += n * M.Ew / k;
    s.S2 += n * 0.5 * (M.Elog - lk);
    // conditional covariance of the score (log W - W/nu, W/xi)
    s.I11 += n * (M.Vlog - 2.0 * M.Clw / nu + M.Vw / (nu * nu));
    s.I12 += n * (M.Clw - M.Vw / nu) / xi;
    s.I22 += n * M.Vw / (xi * xi);
  };
  for (int i = 0; i < m; i++) {
    double b = k * y[i] * y[i], a = i > 0 ? k * y[i - 1] * y[i - 1] : 0.0;
    if (ps && b > a) add(a, b, 1.0);
    else { s.S1 += y[i] * y[i]; s.S2 += std::log(y[i]); }    // observed value (or tie)
    double n = r[i] + ((ps && i == m - 1) ? 1.0 : 0.0);      // PS: last spacing (y_m, Inf)
    if (n > 0) add(b, R_PosInf, n);
  }
  return s;
}

// [[Rcpp::export]]
List em_fit(NumericVector y, NumericVector r, std::string type, NumericVector spec,
            double tol = 1e-8, int maxit = 5000) {
  bool ps = type == "PS";
  double n = y.size() + sum(r) + (ps ? 1.0 : 0.0);
  double nu = 1.0, xi = 0.0;
  for (int i = 0; i < y.size(); i++) xi += (1.0 + r[i]) * y[i] * y[i];
  xi /= (n - (ps ? 1.0 : 0.0));
  int it = 0; bool conv = false;
  while (it < maxit && !conv) {
    it++;
    Suff s = estep(nu, xi, y, r, ps);
    double xin = s.S1 / n;                                   // M-step
    double nun = std::max(NU_MIN, solve_nu(std::log(xin) - 2.0 * s.S2 / n));
    conv = std::fabs(nun - nu) < tol * (1 + nu) && std::fabs(xin - xi) < tol * (1 + xi);
    nu = nun; xi = xin;
  }
  // observed information = E(complete information | y) - missing information
  Suff s = estep(nu, xi, y, r, ps);
  double a = n * (R::trigamma(nu) - 1.0 / nu) - s.I11;
  double b = n / xi - s.S1 / (xi * xi) - s.I12;
  double d = -n * nu / (xi * xi) + 2.0 * nu * s.S1 / (xi * xi * xi) - s.I22;
  double det = a * d - b * b;
  NumericMatrix I(2, 2), V(2, 2);
  I(0, 0) = a; I(0, 1) = I(1, 0) = b; I(1, 1) = d;
  V(0, 0) = d / det; V(0, 1) = V(1, 0) = -b / det; V(1, 1) = a / det;
  NumericVector par = NumericVector::create(nu, xi);
  NumericVector g = spmk_grad(par, spec);
  double vs = g[0] * g[0] * V(0, 0) + 2 * g[0] * g[1] * V(0, 1) + g[1] * g[1] * V(1, 1);
  bool ok = conv && det > 0 && a > 0;
  return List::create(_["est"] = NumericVector::create(nu, xi, spmk(nu, xi, spec)),
    _["se"] = NumericVector::create(ok ? std::sqrt(V(0, 0)) : NA_REAL,
                                    ok ? std::sqrt(V(1, 1)) : NA_REAL,
                                    ok ? std::sqrt(vs) : NA_REAL),
    _["info"] = I, _["vcov"] = V, _["iter"] = it, _["conv"] = conv,
    _["boundary"] = nu <= NU_MIN, _["value"] = logU(par, y, r, type));
}

// -----------------------------------------------------------------------------
// 6. Tierney-Kadane approximation
// -----------------------------------------------------------------------------
// kind: 0 = log posterior only; 1 = + a*log(g); 2 = + a*g
// k: 0 = nu, 1 = xi, 2 = S'_pmk.   n*H (or n*H*) as a function of (nu, xi).
struct TKobj {
  const NumericVector &y, &r, &spec; bool ps; int kind, k; double a;
  double operator()(double nu, double xi) const {
    if (!(nu > 0) || !(xi > 0)) return R_NegInf;
    double v = (ps ? logps(nu, xi, y, r) : loglik(nu, xi, y, r)) + logprior(nu, xi);
    if (kind > 0) {
      double g = k == 0 ? nu : (k == 1 ? xi : spmk(nu, xi, spec));
      v += kind == 1 ? a * std::log(g) : a * g;
    }
    return v;
  }
};
// Newton-Raphson maximization with numerical derivatives. Returns false on failure.
static bool maximize(const TKobj& f, double& nu, double& xi, double& val, double& det) {
  double H11 = 0, H12 = 0, H22 = 0;
  val = f(nu, xi);
  if (!R_finite(val)) return false;
  bool done = false;
  for (int it = 0; it < 200; it++) {
    double h = 1e-3 * nu, e = 1e-3 * xi;
    double fp = f(nu + h, xi), fm = f(nu - h, xi), gp = f(nu, xi + e), gm = f(nu, xi - e);
    double pp = f(nu + h, xi + e), pm = f(nu + h, xi - e), mp = f(nu - h, xi + e), mm = f(nu - h, xi - e);
    double g1 = (fp - fm) / (2 * h), g2 = (gp - gm) / (2 * e);
    H11 = -(fp - 2 * val + fm) / (h * h); H22 = -(gp - 2 * val + gm) / (e * e);
    H12 = -(pp - pm - mp + mm) / (4 * h * e);
    det = H11 * H22 - H12 * H12;
    if (done) return det > 0 && H11 > 0;
    double d1, d2;
    if (det > 0 && H11 > 0) { d1 = (H22 * g1 - H12 * g2) / det; d2 = (H11 * g2 - H12 * g1) / det; }
    else { d1 = 0.1 * nu * (g1 > 0 ? 1 : -1); d2 = 0.1 * xi * (g2 > 0 ? 1 : -1); }
    double s = 1.0;                                        // stay in the domain, then ascend
    while (nu + s * d1 < 0.3 * nu || xi + s * d2 < 0.3 * xi || nu + s * d1 > 3 * nu || xi + s * d2 > 3 * xi) s *= 0.5;
    double nv = f(nu + s * d1, xi + s * d2); int j = 0;
    while (!(nv >= val - 1e-10) && j++ < 40) { s *= 0.5; nv = f(nu + s * d1, xi + s * d2); }
    if (!(nv >= val - 1e-10)) return false;
    nu += s * d1; xi += s * d2; val = nv;
    done = std::fabs(s * d1) < 1e-7 * nu && std::fabs(s * d2) < 1e-7 * xi;
  }
  return false;
}
// Returns a 3 x 3 matrix: rows = nu, xi, S'_pmk; columns = SL, GL, LL.
// NOTE: the Laplace expansion ignores the constraint nu >= 0.5, so it is not
// accurate when the posterior mode of nu is close to 0.5.
// [[Rcpp::export]]
NumericMatrix tk_fit(NumericVector y, NumericVector r, std::string type, NumericVector start,
                     NumericVector spec, double q, double c) {
  NumericMatrix out(3, 3); std::fill(out.begin(), out.end(), NA_REAL);
  TKobj f0 = {y, r, spec, type == "PS", 0, 0, 0.0};
  double n0 = start[0], x0 = start[1], v0, D0;
  if (!maximize(f0, n0, x0, v0, D0)) return out;
  for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) {
    double a = l == 0 ? 1.0 : (l == 1 ? -q : -c);          // log(phi) = a*log(g) or a*g
    TKobj f = {y, r, spec, type == "PS", l == 2 ? 2 : 1, k, a};
    double nu = n0, xi = x0, v, D;
    if (!maximize(f, nu, xi, v, D)) continue;
    double lE = v - v0 + 0.5 * std::log(D0 / D);           // log E(phi | y)
    out(k, l) = l == 0 ? std::exp(lE) : (l == 1 ? std::exp(-lE / q) : -lE / c);
  }
  return out;
}

// -----------------------------------------------------------------------------
// 7. Robust adaptive Metropolis (RAM) algorithm of Vihola (2012)
//    step size kappa_i = min(1, kap0 * i^(-kap)); returns the retained draws
//    of (nu, xi, S'_pmk)
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
List ram_mcmc(NumericVector y, NumericVector r, std::string type, NumericVector start,
              NumericMatrix V0, NumericVector spec, int M, int burn,
              double target = 0.234, double kap = 2.0 / 3.0, double kap0 = 1.0) {
  bool ps = type == "PS";
  double nu = std::max(start[0], NU_MIN + 0.01), xi = start[1];
  // B0: lower Cholesky factor of (2.38^2/2) V0; diagonal fallback
  double c = 2.38 / std::sqrt(2.0), b11 = 0.2 * nu, b21 = 0.0, b22 = 0.2 * xi;
  double dt = V0(0, 0) * V0(1, 1) - V0(0, 1) * V0(0, 1);
  if (R_finite(dt) && dt > 0 && V0(0, 0) > 0) {
    b11 = c * std::sqrt(V0(0, 0)); b21 = c * V0(0, 1) / std::sqrt(V0(0, 0));
    b22 = c * std::sqrt(dt / V0(0, 0));
  }
  double lp = (ps ? logps(nu, xi, y, r) : loglik(nu, xi, y, r)) + logprior(nu, xi);
  NumericMatrix ch(M - burn, 3);
  double acc = 0;
  for (int i = 1; i <= M; i++) {
    double e1 = norm_rand(), e2 = norm_rand();
    double nn = nu + b11 * e1, xn = xi + b21 * e1 + b22 * e2, al = 0.0, lq = R_NegInf;
    if (nn >= NU_MIN && xn > 0) {
      lq = (ps ? logps(nn, xn, y, r) : loglik(nn, xn, y, r)) + logprior(nn, xn);
      al = lq >= lp ? 1.0 : std::exp(lq - lp);
      if (!(al >= 0)) al = 0.0;                            // NaN guard
    }
    if (unif_rand() < al) { nu = nn; xi = xn; lp = lq; if (i > burn) acc++; }
    // B_i B_i' = B {I + kappa (al - target) e e'/|e|^2} B'
    double k = std::min(1.0, kap0 * std::pow((double)i, -kap)) * (al - target) / (e1 * e1 + e2 * e2);
    double z1 = b11 * e1, z2 = b21 * e1 + b22 * e2;
    double S11 = b11 * b11 + k * z1 * z1, S12 = b11 * b21 + k * z1 * z2;
    double S22 = b21 * b21 + b22 * b22 + k * z2 * z2;
    b11 = std::sqrt(S11); b21 = S12 / b11; b22 = std::sqrt(std::max(S22 - b21 * b21, 1e-300));
    if (i > burn) { int j = i - burn - 1; ch(j, 0) = nu; ch(j, 1) = xi; ch(j, 2) = spmk(nu, xi, spec); }
    if (i % 5000 == 0) checkUserInterrupt();
  }
  return List::create(_["chain"] = ch, _["accept"] = acc / (M - burn));
}

// Bayes estimates (rows nu, xi, S'; columns SL, GL, LL), HPD intervals and ESS
// [[Rcpp::export]]
List mcmc_summary(NumericMatrix ch, double q, double c, double level = 0.95) {
  int M = ch.nrow(), d = (int)std::floor(level * M);
  NumericMatrix est(3, 3), hpd(3, 2); NumericVector ess(3);
  int B = (int)std::floor(std::sqrt((double)M)), nb = M / B;     // batch means
  for (int k = 0; k < 3; k++) {
    std::vector<double> x(M);
    double s = 0, sg = 0, sl = 0;
    for (int i = 0; i < M; i++) {
      x[i] = ch(i, k); s += x[i]; sg += std::pow(x[i], -q); sl += std::exp(-c * x[i]);
    }
    double mean = s / M, var = 0, vb = 0;
    est(k, 0) = mean; est(k, 1) = std::pow(sg / M, -1.0 / q); est(k, 2) = -std::log(sl / M) / c;
    for (int i = 0; i < M; i++) var += (x[i] - mean) * (x[i] - mean) / (M - 1.0);
    for (int b = 0; b < nb; b++) {
      double t = 0; for (int i = b * B; i < (b + 1) * B; i++) t += x[i] / B;
      vb += (t - mean) * (t - mean) / (nb - 1.0);
    }
    ess[k] = std::min((double)M, M * var / (B * vb));
    std::sort(x.begin(), x.end());
    int js = 0; double best = R_PosInf;
    for (int j = 0; j + d < M; j++) if (x[j + d] - x[j] < best) { best = x[j + d] - x[j]; js = j; }
    hpd(k, 0) = x[js]; hpd(k, 1) = x[js + d];
  }
  return List::create(_["est"] = est, _["hpd"] = hpd, _["ess"] = ess);
}
