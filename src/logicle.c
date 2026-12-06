/*
 * Logicle and Hyperlog scales
 *
 * Algorithms from:
 *   Moore WA, Parks DR. Update for the logicle data scale including
 *   operational code implementations. Cytometry A. 2012;81A(4):273-277.
 *   Bagwell CB. Hyperlog - a flexible log-like transform for negative, zero,
 *   and positive valued data. Cytometry A. 2005;64(1):34-42.
 *
 * Numerical behaviour mirrors the FlowUtils implementation used by FlowKit
 * so results agree with the Python package to machine precision.
 */
#include <R.h>
#include <Rinternals.h>
#include <float.h>
#include <math.h>

#define N_TAYLOR 16

typedef struct {
  double a, b, c, d, f;
  double w, x0, x1, x2;
  double x_taylor;
  double taylor[N_TAYLOR];
  double inverse; /* Hyperlog only */
} scale_params;

/* Solve for "d" given "b" and "w" (RTSAFE from Numerical Recipes) */
static double solve_d(double b, double w) {
  if (w == 0) return b;
  double tolerance = 2*b*DBL_EPSILON;
  double d_lo = 0, d_hi = b;
  double d = (d_lo + d_hi)/2;
  double last_delta = d_hi - d_lo;
  double f_b = -2*log(b) + w*b;
  double f = 2*log(d) + w*d + f_b;
  double last_f = NAN;
  double delta, df, t;
  for (int i = 1; i < 40; ++i) {
    df = 2/d + w;
    if (((d - d_hi)*df - f)*((d - d_lo)*df - f) >= 0 || fabs(1.9*f) > fabs(last_delta*df)) {
      delta = (d_hi - d_lo)/2;
      d = d_lo + delta;
      if (d == d_lo) return d;
    } else {
      delta = f/df;
      t = d;
      d -= delta;
      if (d == t) return d;
    }
    if (fabs(delta) < tolerance) return d;
    last_delta = delta;
    f = 2*log(d) + w*d + f_b;
    if (f == 0 || f == last_f) return d;
    last_f = f;
    if (f < 0) {
      d_lo = d;
    } else {
      d_hi = d;
    }
  }
  return -1;
}

/* Logicle -------------------------------------------------------------- */

static void logicle_init(scale_params *p, double T, double W, double M, double A) {
  p->w = W/(M + A);
  p->x2 = A/(M + A);
  p->x1 = p->x2 + p->w;
  p->x0 = p->x2 + 2*p->w;
  p->b = (M + A)*log(10.0);
  p->d = solve_d(p->b, p->w);
  double c_a = exp(p->x0*(p->b + p->d));
  double mf_a = exp(p->b*p->x1) - c_a/exp(p->d*p->x1);
  p->a = T/((exp(p->b) - mf_a) - c_a/exp(p->d));
  p->c = c_a*p->a;
  p->f = -mf_a*p->a;
  p->x_taylor = p->x1 + p->w/4;
  double pos_coef = p->a*exp(p->b*p->x1);
  double neg_coef = -p->c/exp(p->d*p->x1);
  for (int i = 0; i < N_TAYLOR; ++i) {
    pos_coef *= p->b/(i + 1);
    neg_coef *= -p->d/(i + 1);
    p->taylor[i] = pos_coef + neg_coef;
  }
  /* Exact result of the Logicle condition */
  p->taylor[1] = 0;
}

/* Taylor series around x1, skipping the (zero) 2nd coefficient */
static double series_biexponential(const scale_params *p, double scale) {
  double x = scale - p->x1;
  double sum = p->taylor[N_TAYLOR - 1]*x;
  for (int i = N_TAYLOR - 2; i >= 2; --i) sum = (sum + p->taylor[i])*x;
  return (sum*x + p->taylor[0])*x;
}

static double logicle_scale_value(const scale_params *p, double value) {
  if (value == 0) return p->x1;
  int negative = value < 0;
  if (negative) value = -value;
  double x;
  if (value < p->f) {
    x = p->x1 + value/p->taylor[0];
  } else {
    x = log(value/p->a)/p->b;
  }
  double tolerance = 3*DBL_EPSILON;
  if (x > 1) tolerance = 3*x*DBL_EPSILON;
  for (int i = 0; i < 40; ++i) {
    double ae2bx = p->a*exp(p->b*x);
    double ce2mdx = p->c/exp(p->d*x);
    double y;
    if (x < p->x_taylor) {
      y = series_biexponential(p, x) - value;
    } else {
      y = (ae2bx + p->f) - (ce2mdx + value);
    }
    double abe2bx = p->b*ae2bx;
    double cde2mdx = p->d*ce2mdx;
    double dy = abe2bx + cde2mdx;
    double ddy = p->b*abe2bx - p->d*cde2mdx;
    /* Halley's method */
    double delta = y/(dy*(1 - y*ddy/(2*dy*dy)));
    x -= delta;
    if (fabs(delta) < tolerance) return negative ? 2*p->x1 - x : x;
  }
  return -1;
}

static double logicle_inverse_value(const scale_params *p, double value) {
  int negative = value < p->x1;
  if (negative) value = 2*p->x1 - value;
  double out;
  if (value < p->x_taylor) {
    out = series_biexponential(p, value);
  } else {
    out = (p->a*exp(p->b*value) + p->f) - p->c/exp(p->d*value);
  }
  return negative ? -out : out;
}

/* Hyperlog ------------------------------------------------------------- */

static double taylor_series(const scale_params *p, double scale) {
  double x = scale - p->x1;
  double sum = p->taylor[N_TAYLOR - 1]*x;
  for (int i = N_TAYLOR - 2; i >= 0; --i) sum = (sum + p->taylor[i])*x;
  return sum;
}

static void hyperlog_init(scale_params *p, double T, double W, double M, double A) {
  p->w = W/(M + A);
  p->x2 = A/(M + A);
  p->x1 = p->x2 + p->w;
  p->x0 = p->x2 + 2*p->w;
  p->b = (M + A)*log(10.0);
  double e0 = exp(p->b*p->x0);
  double c_a = e0/p->w;
  double f_a = exp(p->b*p->x1) + c_a*p->x1;
  p->a = T/(exp(p->b) + c_a - f_a);
  p->c = c_a*p->a;
  p->f = f_a*p->a;
  p->x_taylor = p->x1 + p->w/4;
  double coef = p->a*exp(p->b*p->x1);
  for (int i = 0; i < N_TAYLOR; ++i) {
    coef *= p->b/(i + 1);
    p->taylor[i] = coef;
  }
  p->taylor[0] += p->c;
  /* Value where the linear initial guess is switched to the log guess */
  int is_negative = p->x0 < p->x1;
  double tmp_x0 = is_negative ? 2*p->x1 - p->x0 : p->x0;
  if (tmp_x0 < p->x_taylor) {
    /* Kept identical to FlowUtils (uses the Logicle series) */
    p->inverse = series_biexponential(p, tmp_x0);
  } else {
    p->inverse = p->a*exp(p->b*tmp_x0) + p->c*tmp_x0;
  }
  if (is_negative) p->inverse = -p->inverse;
}

static double hyperlog_scale_value(const scale_params *p, double value) {
  if (value == 0) return p->x1;
  int negative = value < 0;
  if (negative) value = -value;
  double x;
  if (value < p->inverse) {
    x = p->x1 + value*p->w/p->inverse;
  } else {
    x = log(value/p->a)/p->b;
  }
  double tolerance = 3*DBL_EPSILON;
  for (int i = 0; i < 10; ++i) {
    double ae2bx = p->a*exp(p->b*x);
    double y;
    if (x < p->x_taylor) {
      y = taylor_series(p, x) - value;
    } else {
      y = (ae2bx + p->c*x) - (p->f + value);
    }
    double abe2bx = p->b*ae2bx;
    double dy = abe2bx + p->c;
    double ddy = p->b*abe2bx;
    double delta = y/(dy*(1 - y*ddy/(2*dy*dy)));
    x -= delta;
    if (fabs(delta) < tolerance) return negative ? 2*p->x1 - x : x;
  }
  return -1;
}

static double hyperlog_inverse_value(const scale_params *p, double value) {
  int negative = value < p->x1;
  if (negative) value = 2*p->x1 - value;
  double out;
  if (value < p->x_taylor) {
    out = taylor_series(p, value);
  } else {
    out = (p->a*exp(p->b*value) + p->c*value) - p->f;
  }
  return negative ? -out : out;
}

/* R entry points ------------------------------------------------------- */

SEXP C_logicle(SEXP x, SEXP t, SEXP w, SEXP m, SEXP a, SEXP inverse, SEXP hyperlog) {
  scale_params p;
  double T = asReal(t), W = asReal(w), M = asReal(m), A = asReal(a);
  int is_hyperlog = asLogical(hyperlog);
  int is_inverse = asLogical(inverse);
  if (is_hyperlog) {
    hyperlog_init(&p, T, W, M, A);
  } else {
    logicle_init(&p, T, W, M, A);
  }
  R_xlen_t n = XLENGTH(x);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  double *px = REAL(x), *po = REAL(out);
  for (R_xlen_t i = 0; i < n; ++i) {
    double v = px[i];
    if (ISNAN(v)) {
      po[i] = v;
    } else if (is_hyperlog) {
      po[i] = is_inverse ? hyperlog_inverse_value(&p, v) : hyperlog_scale_value(&p, v);
    } else {
      po[i] = is_inverse ? logicle_inverse_value(&p, v) : logicle_scale_value(&p, v);
    }
  }
  UNPROTECT(1);
  return out;
}

/* FlowJo biex helper: root of 2*log(d) + w*d - 2*log(b) + w*b */
SEXP C_wsp_log_root(SEXP b_, SEXP w_) {
  double b = asReal(b_), w = asReal(w_);
  double x_lo = 0, x_hi = b;
  double d = (x_lo + x_hi)/2;
  double dx_last = fabs((double) (long long) (x_lo - x_hi));
  double dx;
  double fb = -2*log(b) + w*b;
  double f = 2*log(d) + w*b + fb;
  double df = 2/d + w;
  if (w == 0) return ScalarReal(b);
  for (int i = 0; i < 100; ++i) {
    if ((((d - x_hi)*df - f) - ((d - x_lo)*df - f)) > 0 || fabs(2*f) > fabs(dx_last*df)) {
      dx = (x_hi - x_lo)/2;
      d = x_lo + dx;
      if (d == x_lo) return ScalarReal(d);
    } else {
      dx = f/df;
      double t = d;
      d -= dx;
      if (d == t) return ScalarReal(d);
    }
    if (fabs(dx) < 1.0E-12) return ScalarReal(d);
    dx_last = dx;
    f = 2*log(d) + w*d + fb;
    df = 2/d + w;
    if (f < 0) {
      x_lo = d;
    } else {
      x_hi = d;
    }
  }
  return ScalarReal(d);
}
