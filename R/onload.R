.onLoad <- function(libname, pkgname) {
  # During R CMD check, _R_CHECK_LIMIT_CORES_ is typically set.
  # Cap OpenMP and BLAS threads to avoid example/test hangs on constrained builders.
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = ""))) {
    Sys.setenv(
      OMP_NUM_THREADS = "2",
      OMP_THREAD_LIMIT = "2",
      OMP_DYNAMIC = "FALSE",
      KMP_DEVICE_THREAD_LIMIT = "2",
      KMP_TEAMS_THREAD_LIMIT = "2",
      OPENBLAS_NUM_THREADS = "2",
      MKL_NUM_THREADS = "2",
      MKL_DYNAMIC = "FALSE",
      BLIS_NUM_THREADS = "2",
      VECLIB_MAXIMUM_THREADS = "2"
    )
    options(mc.cores = if (.Platform$OS.type == "windows") 1L else 2L)
  }
}
