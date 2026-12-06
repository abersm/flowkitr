/*
 * Point-in-polygon test using the winding number method
 * (after Dan Sunday, "Inclusion of a Point in a Polygon"). Robust to
 * self-intersecting polygons. Returns the winding count for each point;
 * a point is inside when the count is odd.
 */
#include <R.h>
#include <Rinternals.h>

static double is_left(double ax, double ay, double bx, double by, double px, double py) {
  return ((bx - ax)*(py - ay)) - ((px - ax)*(by - ay));
}

SEXP C_points_in_polygon(SEXP vx_, SEXP vy_, SEXP px_, SEXP py_) {
  int n_vert = LENGTH(vx_);
  R_xlen_t n_pts = XLENGTH(px_);
  double *vx = REAL(vx_), *vy = REAL(vy_), *px = REAL(px_), *py = REAL(py_);
  SEXP out = PROTECT(allocVector(INTSXP, n_pts));
  int *po = INTEGER(out);
  if (n_vert == 0) {
    for (R_xlen_t i = 0; i < n_pts; ++i) po[i] = 0;
    UNPROTECT(1);
    return out;
  }
  /* Bounding box for a fast reject */
  double min_x = vx[0], max_x = vx[0], min_y = vy[0], max_y = vy[0];
  for (int j = 1; j < n_vert; ++j) {
    if (vx[j] < min_x) {
      min_x = vx[j];
    } else if (vx[j] > max_x) {
      max_x = vx[j];
    }
    if (vy[j] < min_y) {
      min_y = vy[j];
    } else if (vy[j] > max_y) {
      max_y = vy[j];
    }
  }
  for (R_xlen_t i = 0; i < n_pts; ++i) {
    double x = px[i], y = py[i];
    int wind = 0;
    if (ISNAN(x) || ISNAN(y) || x < min_x || x > max_x || y < min_y || y > max_y) {
      po[i] = 0;
      continue;
    }
    for (int j = 0; j < n_vert; ++j) {
      double ax = vx[j], ay = vy[j];
      int k = (j >= n_vert - 1) ? 0 : j + 1;
      double bx = vx[k], by = vy[k];
      if (ay <= y) {
        if (y < by && is_left(ax, ay, bx, by, x, y) > 0) wind += 1;
      } else {
        if (by <= y && is_left(ax, ay, bx, by, x, y) < 0) wind -= 1;
      }
    }
    po[i] = wind;
  }
  UNPROTECT(1);
  return out;
}
