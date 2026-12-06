#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP C_logicle(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_wsp_log_root(SEXP, SEXP);
extern SEXP C_points_in_polygon(SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef call_methods[] = {
  {"C_logicle", (DL_FUNC) &C_logicle, 7},
  {"C_wsp_log_root", (DL_FUNC) &C_wsp_log_root, 2},
  {"C_points_in_polygon", (DL_FUNC) &C_points_in_polygon, 4},
  {NULL, NULL, 0}
};

void R_init_flowkitr(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
