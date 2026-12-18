#include <R.h>
#include <Rinternals.h>

/* R remaps match to Rf_match in Rinternals.h. That breaks LLVM omp.h clauses
 * such as: #pragma omp begin declare variant match(device={kind(host)}) */
#ifdef match
#undef match
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

/* Cap the OpenMP team after Matrix/terra may already have started the runtime.
 * Env vars such as OMP_THREAD_LIMIT set in .onLoad are too late and can deadlock
 * LLVM libomp on the CRAN fedora-clang builder. */
SEXP setOpenmpThreads(SEXP nThreads)
{
	int n = asInteger(nThreads);
	if (n < 1)
		n = 1;
#ifdef _OPENMP
	omp_set_num_threads(n);
#endif
	return R_NilValue;
}
