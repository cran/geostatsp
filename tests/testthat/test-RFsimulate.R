Sys.setenv(
  OMP_NUM_THREADS = "2",
  OMP_THREAD_LIMIT = "2",
  OMP_DYNAMIC = "FALSE",
  OPENBLAS_NUM_THREADS = "2",
  MKL_NUM_THREADS = "2",
  MKL_DYNAMIC = "FALSE",
  BLIS_NUM_THREADS = "2",
  VECLIB_MAXIMUM_THREADS = "2"
)

param <- c(variance = 1.5, range = 3, shape = 1)

small_raster <- function() {
  terra::rast(nrows = 8, ncols = 8, xmin = 0, xmax = 8, ymin = 0, ymax = 8)
}

small_points <- function(n = 12) {
  terra::vect(
    cbind(
      seq(0.2, 7.5, length.out = n),
      rep(c(1, 4), length.out = n)
    ),
    type = "points"
  )
}

with_rf <- function(use, code) {
  old <- options(useRandomFields = use)
  on.exit(options(old))
  force(code)
}

expect_raster_sim <- function(sim, template, n = 1) {
  expect_s4_class(sim, "SpatRaster")
  expect_equal(terra::nrow(sim), terra::nrow(template))
  expect_equal(terra::ncol(sim), terra::ncol(template))
  expect_equal(as.vector(terra::ext(sim)), as.vector(terra::ext(template)))
  expect_equal(terra::nlyr(sim), n)
  expect_true(all(is.finite(terra::values(sim))))
  if (n == 1) {
    expect_identical(names(sim), "sim")
  } else {
    expect_identical(names(sim), paste0("sim", seq_len(n)))
  }
}

expect_point_sim <- function(sim, template) {
  expect_s4_class(sim, "SpatVector")
  expect_equal(nrow(sim), nrow(template))
  expect_true("sim" %in% names(sim))
  expect_true(all(is.finite(sim$sim)))
}

test_that("RFsimulate without RandomFields returns a SpatRaster", {
  with_rf(FALSE, {
    expect_false(geostatsp:::useRandomFields())
    r <- small_raster()
    set.seed(1)
    sim <- RFsimulate(param, r)
    expect_raster_sim(sim, r)

    set.seed(1)
    sim2 <- RFsimulate(param, r, n = 2)
    expect_raster_sim(sim2, r, n = 2)
  })
})

test_that("RFsimulate without RandomFields returns a SpatVector", {
  with_rf(FALSE, {
    pts <- small_points()
    set.seed(1)
    sim <- RFsimulate(param, pts)
    expect_point_sim(sim, pts)
  })
})

test_that("simLgcp without RandomFields returns intensity", {
  with_rf(FALSE, {
    out <- simLgcp(
      c(mean = 0, variance = 1, range = 3, shape = 1),
      rasterTemplate = small_raster()
    )
    expect_s4_class(out$raster, "SpatRaster")
    expect_true("intensity" %in% names(out$raster))
    expect_true(all(is.finite(terra::values(out$raster[["intensity"]]))))
  })
})

test_that("RFsimulate with RandomFields returns a SpatRaster", {
  skip_if_not_installed("RandomFields")
  with_rf(TRUE, {
    expect_true(geostatsp:::useRandomFields())
    r <- small_raster()
    set.seed(1)
    sim <- RFsimulate(param, r)
    expect_raster_sim(sim, r)

    set.seed(1)
    sim2 <- RFsimulate(param, r, n = 2)
    expect_raster_sim(sim2, r, n = 2)
  })
})

test_that("RFsimulate with RandomFields returns a SpatVector", {
  skip_if_not_installed("RandomFields")
  with_rf(TRUE, {
    pts <- small_points()
    set.seed(1)
    sim <- RFsimulate(param, pts)
    expect_point_sim(sim, pts)
  })
})

test_that("simLgcp with RandomFields returns intensity", {
  skip_if_not_installed("RandomFields")
  with_rf(TRUE, {
    out <- simLgcp(
      c(mean = 0, variance = 1, range = 3, shape = 1),
      rasterTemplate = small_raster()
    )
    expect_s4_class(out$raster, "SpatRaster")
    expect_true("intensity" %in% names(out$raster))
    expect_true(all(is.finite(terra::values(out$raster[["intensity"]]))))
  })
})

test_that("RandomFields raster values keep terra cell order", {
  skip_if_not_installed("RandomFields")
  with_rf(TRUE, {
    on.exit(RandomFields::RFoptions(seed = NA, spConform = TRUE), add = TRUE)
    r <- terra::rast(nrows = 4, ncols = 3, xmin = 0, xmax = 3, ymin = 0, ymax = 4)
    p <- c(variance = 1, range = 2, shape = 1)
    RandomFields::RFoptions(seed = NA)
    RandomFields::RFoptions(seed = 2, spConform = FALSE)
    raw <- RandomFields::RFsimulate(modelRandomFields(p), x = r, n = 1)
    RandomFields::RFoptions(seed = NA)
    RandomFields::RFoptions(seed = 2)
    sim <- RFsimulate(p, r)
    yrev <- rev(seq_len(dim(raw)[2]))
    expect_equal(
      as.vector(terra::values(sim)),
      as.vector(raw[, yrev, drop = FALSE]),
      tolerance = 1e-8
    )
  })
})

test_that("modelRandomFields builds RandomFields' RMmodel", {
  skip_if_not_installed("RandomFields")
  m <- modelRandomFields(param)
  expect_s4_class(m, "RMmodel")
  expect_identical(attr(class(m), "package"), "RandomFields")
})

test_that("matern agrees with RandomFields::RFcov", {
  skip_if_not_installed("RandomFields")
  dist_vec <- seq(0, 12, length.out = 30)
  range <- 4
  max_abs <- 0
  for (shape in c(0.5, 1, 2)) {
    g <- as.numeric(matern(dist_vec, param = c(range = range, shape = shape)))
    rf <- RandomFields::RFcov(
      x = dist_vec,
      model = RandomFields::RMmatern(nu = shape, var = 1, scale = range / 2)
    )
    max_abs <- max(max_abs, max(abs(g - as.numeric(rf))))
  }
  expect_lt(max_abs, 1e-6)
})
