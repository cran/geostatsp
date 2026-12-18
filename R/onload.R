.onLoad <- function(libname, pkgname) {
  # During R CMD check, _R_CHECK_LIMIT_CORES_ is typically set.
  # Cap OpenMP and BLAS threads to avoid example/test hangs on constrained builders.
  # Do not set OMP_THREAD_LIMIT or KMP_*_THREAD_LIMIT here: Matrix and terra may
  # already have started LLVM OpenMP at the machine size, and those limits then
  # deadlock on the CRAN fedora-clang builder (OMP warning #96).
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = ""))) {
    Sys.setenv(
      OMP_NUM_THREADS = "2",
      OMP_DYNAMIC = "FALSE",
      OPENBLAS_NUM_THREADS = "2",
      MKL_NUM_THREADS = "2",
      MKL_DYNAMIC = "FALSE",
      BLIS_NUM_THREADS = "2",
      VECLIB_MAXIMUM_THREADS = "2"
    )
    options(mc.cores = if (.Platform$OS.type == "windows") 1L else 2L)
    .Call(C_setOpenmpThreads, 2L)
  }
}
