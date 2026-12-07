/* Small optional telemetry helper; no scientific package or optimizer changes. */
#include <R.h>
#include <Rinternals.h>
#include <sys/resource.h>
#include <unistd.h>

SEXP scrope_memory_self(void) {
    struct rusage usage;
    int ok = getrusage(RUSAGE_SELF, &usage) == 0;
    double bytes = NA_REAL;
    if (ok) {
#if defined(__APPLE__)
        bytes = (double) usage.ru_maxrss;
#elif defined(__linux__)
        bytes = (double) usage.ru_maxrss * 1024.0;
#else
        ok = 0; /* No guessed conversion on unsupported systems. */
#endif
    }
    SEXP ans = PROTECT(allocVector(VECSXP, 3));
    SEXP names = PROTECT(allocVector(STRSXP, 3));
    SET_STRING_ELT(names, 0, mkChar("available"));
    SET_STRING_ELT(names, 1, mkChar("peak_rss_bytes"));
    SET_STRING_ELT(names, 2, mkChar("pid"));
    SET_VECTOR_ELT(ans, 0, ScalarLogical(ok));
    SET_VECTOR_ELT(ans, 1, ScalarReal(bytes));
    SET_VECTOR_ELT(ans, 2, ScalarInteger((int) getpid()));
    setAttrib(ans, R_NamesSymbol, names);
    UNPROTECT(2);
    return ans;
}
