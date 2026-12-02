#include <R.h>
#include <Rinternals.h>
#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

// Generated with tools::package_native_routine_registration_skeleton(getwd(),,,FALSE) (R 4.0)

/* .Call calls */
extern SEXP _langevinSSM_extract_sdf_rcpp(SEXP, SEXP, SEXP, SEXP);
extern SEXP _langevinSSM_measurementError_LS_rcpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _langevinSSM_measurementError_rcpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _langevinSSM_lssm_omp_num_procs(void);
extern SEXP _langevinSSM_simulate_langevin_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _langevinSSM_simulate_langevin_tracks_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _langevinSSM_simulate_regionprob_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _langevinSSM_simulate_ud_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"_langevinSSM_extract_sdf_rcpp",         (DL_FUNC) &_langevinSSM_extract_sdf_rcpp,          4},
  {"_langevinSSM_measurementError_LS_rcpp", (DL_FUNC) &_langevinSSM_measurementError_LS_rcpp,  9},
  {"_langevinSSM_measurementError_rcpp",    (DL_FUNC) &_langevinSSM_measurementError_rcpp,    14},
  {"_langevinSSM_lssm_omp_num_procs",       (DL_FUNC) &_langevinSSM_lssm_omp_num_procs,        0},
  {"_langevinSSM_simulate_langevin_cpp",    (DL_FUNC) &_langevinSSM_simulate_langevin_cpp,    14},
  {"_langevinSSM_simulate_langevin_tracks_cpp", (DL_FUNC) &_langevinSSM_simulate_langevin_tracks_cpp, 12},
  {"_langevinSSM_simulate_regionprob_cpp",  (DL_FUNC) &_langevinSSM_simulate_regionprob_cpp,  10},
  {"_langevinSSM_simulate_ud_cpp",          (DL_FUNC) &_langevinSSM_simulate_ud_cpp,           9},
  {NULL, NULL, 0}
};

void R_init_langevinSSM(DllInfo *dll)
{
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
