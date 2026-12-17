#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

// Avoid fused multiply-add rounding that would change the optimiser's path.
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("-ffp-contract=off")
#endif

typedef struct { double A, B, ell, avg; } State;

// One state during estimation, one per path during simulation.
// Retain the R expression order and use R's own power and normal routines.
static SEXP run_ssm(SEXP params, SEXP dims, SEXP y) {
    if (TYPEOF(params) != REALSXP || XLENGTH(params) != 7 ||
        TYPEOF(dims) != INTSXP || XLENGTH(dims) != 4)
        Rf_error("Invalid state or dimensions");
    const int n = INTEGER(dims)[0], h = INTEGER(dims)[1];
    const int draws = INTEGER(dims)[2], dynamic = INTEGER(dims)[3];
    const int fitting = !Rf_isNull(y), paths = draws ? draws : 1;
    if (n < 1 || h < 1 || draws < 0 || (dynamic != 0 && dynamic != 1) ||
        (fitting && (TYPEOF(y) != REALSXP || XLENGTH(y) != h || draws)))
        Rf_error("Invalid series or horizon");
    const double *p = REAL(params);
    const double a = p[0], decay = 1-a, weight = 1-1/p[1], sd = p[6];
    SEXP ans = PROTECT(fitting ? Rf_allocVector(REALSXP,h) : Rf_allocMatrix(REALSXP,h,paths));
    double *out = REAL(ans);
    State single;
    State *s = paths == 1 ? &single : (State *) R_alloc(paths, sizeof(State));
    for (int k=0; k<paths; ++k) s[k] = (State){p[2],p[3],p[4],p[5]};
    if (fitting) {
        s->avg = REAL(y)[0];
        if (dynamic) {
            s->A = s->avg;
            s->B = 0;
            out[0] = s->avg;
        } else out[0] = s->ell + weight*(s->A+s->B);
        s->ell = a*s->avg + decay*s->ell;
    }
    // Draw in horizon order, matching one rnorm(draws) call per step in R.
    if (draws) GetRNGstate();
    for (int j=fitting; j<h; ++j) {
        const double i = fitting ? j : (double)n+j;
        const double di = R_pow(decay,i), next = 1-R_pow(decay,i+1);
        for (int k=0; k<paths; ++k) {
            State *u = s+k;
            const double mu = u->ell + weight*(u->A*di + u->B*next/a);
            const double z = fitting ? REAL(y)[j] : (draws ? mu+rnorm(0,sd) : mu);
            out[j+(R_xlen_t)k*h] = fitting ? mu : z;
            u->ell = a*z + decay*u->ell;
            // The slope uses the previous mean. Static trends stay fixed.
            if (dynamic) u->B = ((i-1)*u->B + 6*(z-u->avg)/(i+1))/(i+2);
            if (dynamic || fitting) u->avg = (i*u->avg+z)/(i+1);
            if (dynamic) u->A = u->avg - u->B*(i+2)/2;
        }
    }
    if (draws) PutRNGstate();
    if (!fitting) {
        UNPROTECT(1);
        return ans;
    }
    SEXP end = PROTECT(Rf_allocVector(REALSXP,4));
    REAL(end)[0] = s->A; REAL(end)[1] = s->B;
    REAL(end)[2] = s->ell; REAL(end)[3] = s->avg;
    SEXP res = PROTECT(Rf_allocVector(VECSXP,2));
    SET_VECTOR_ELT(res,0,ans);
    SET_VECTOR_ELT(res,1,end);
    UNPROTECT(3);
    return res;
}

static const R_CallMethodDef calls[] = {
    {"theta_ssm", (DL_FUNC)&run_ssm, 3}, {NULL,NULL,0}
};
void attribute_visible R_init_forecTheta(DllInfo *dll) {
    R_registerRoutines(dll,NULL,calls,NULL,NULL);
    R_useDynamicSymbols(dll,FALSE);
    R_forceSymbols(dll,TRUE);
}
