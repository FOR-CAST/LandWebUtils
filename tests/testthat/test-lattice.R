## A 30 m LandWebCRS raster with its upper-left corner at (x0, y0); values default to the cell numbers.
grid30 <- function(x0, y0, ncol, nrow, vals = seq_len(ncol * nrow)) {
  r <- terra::rast(
    nrows = nrow,
    ncols = ncol,
    xmin = x0,
    xmax = x0 + 30 * ncol,
    ymin = y0 - 30 * nrow,
    ymax = y0,
    crs = LandWebCRS
  )
  terra::values(r) <- vals
  r
}

## An s x s square study area (SpatVector) with its lower-left corner at (x0, y0).
sq <- function(x0, y0, s) {
  terra::vect(sf::st_sfc(square(x0, y0, s), crs = LandWebCRS))
}

a <- landweb_lattice_anchor()
ax <- a[["x"]]
ay <- a[["y"]]

## The cell centres of `r` inside `area`, as a two-column matrix.
centres_in <- function(r, area) {
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  xy[terra::is.related(terra::vect(xy, crs = terra::crs(r)), area, "intersects"), , drop = FALSE]
}

test_that("the anchor is the SCANFI v2 30 m grid's upper-left corner", {
  expect_identical(landweb_lattice_anchor(), c(x = -2341500, y = 9436500))
})

test_that("each edge moves outward to the next lattice line", {
  e <- terra::ext(ax + 1000, ax + 5000, ay - 7000, ay - 2000)
  expect_equal(
    as.vector(.lattice_extent(e, 240, a)),
    c(xmin = ax + 960, xmax = ax + 5040, ymin = ay - 7200, ymax = ay - 1920)
  )
})

test_that("an extent left of and above the anchor still snaps outward", {
  e <- terra::ext(ax - 1000, ax + 100, ay - 100, ay + 500)
  expect_equal(
    as.vector(.lattice_extent(e, 240, a)),
    c(xmin = ax - 1200, xmax = ax + 240, ymin = ay - 240, ymax = ay + 720)
  )
})

test_that("an extent already on the lattice is unchanged", {
  e <- terra::ext(ax + 240, ax + 480, ay - 480, ay - 240)
  expect_equal(as.vector(.lattice_extent(e, 240, a)), as.vector(e))
})

test_that("overlapping study areas share origin, resolution and every whole-block value", {
  set.seed(1)
  ## corner off the 240 m lattice, on the 30 m sub-grid
  r <- grid30(ax + 90, ay - 150, 600, 600, sample(1:9, 360000, TRUE))
  A <- sq(ax + 1000, ay - 15000, 9000)
  B <- sq(ax + 5500, ay - 13000, 9000)
  cropA <- landweb_lattice_crop(r, A, 240)
  expect_equal(terra::res(cropA), c(30, 30))
  rA <- terra::aggregate(cropA, 8, "modal")
  rB <- terra::aggregate(landweb_lattice_crop(r, B, 240), 8, "modal")
  expect_true(landweb_on_lattice(rA) && landweb_on_lattice(rB))
  expect_equal(terra::origin(rA), terra::origin(rB))
  expect_equal(terra::res(rA), c(240, 240))
  ## cells whose 8 x 8 block lies inside both areas: 17 x 27 of them, identical in A and B
  inner <- terra::buffer(terra::intersect(A, B), -240)
  pts <- centres_in(rA, inner)
  expect_equal(nrow(pts), 17L * 27L)
  vA <- terra::extract(rA, pts)[[1]]
  vB <- terra::extract(rB, pts)[[1]]
  expect_false(anyNA(vA))
  expect_identical(vA, vB)
})

test_that("near resampling takes the same 30 m cell of each block in both areas", {
  r <- grid30(ax + 90, ay - 150, 600, 600) ## values = cell numbers
  A <- sq(ax + 1000, ay - 15000, 9000)
  B <- sq(ax + 5500, ay - 13000, 9000)
  rA <- terra::aggregate(landweb_lattice_crop(r, A, 240), 8)
  rB <- terra::aggregate(landweb_lattice_crop(r, B, 240), 8)
  tA <- terra::project(r, rA, method = "near")
  tB <- terra::project(r, rB, method = "near")
  inner <- terra::buffer(terra::intersect(A, B), -240)
  pts <- centres_in(rA, inner)
  expect_equal(nrow(pts), 17L * 27L)
  vA <- terra::extract(tA, pts)[[1]]
  vB <- terra::extract(tB, pts)[[1]]
  expect_false(anyNA(vA))
  expect_identical(vA, vB)
  ## each value is a 30 m cell of r that lies inside the 240 m block it was taken for ...
  picked <- terra::xyFromCell(r, vA)
  expect_identical(terra::cellFromXY(rA, picked), terra::cellFromXY(rA, pts))
  ## ... and it is the same position within every block
  pos <- round((picked - matrix(c(ax + 15, ay - 15), nrow(picked), 2L, byrow = TRUE)) / 30)
  expect_length(unique(abs(pos[, 1]) %% 8), 1L)
  expect_length(unique(abs(pos[, 2]) %% 8), 1L)
})

test_that("sf, sfc and SpatVector study areas give the same crop", {
  r <- grid30(ax + 90, ay - 150, 200, 200)
  A <- sq(ax + 1000, ay - 5000, 3000)
  asSf <- sf::st_as_sf(A)
  ref <- landweb_lattice_crop(r, A)
  expect_equal(terra::values(landweb_lattice_crop(r, asSf)), terra::values(ref))
  expect_equal(terra::values(landweb_lattice_crop(r, sf::st_geometry(asSf))), terra::values(ref))
  expect_true(landweb_on_lattice(terra::aggregate(ref, 8)))
})

test_that("a raster off the SCANFI sub-grid is an error", {
  expect_error(
    landweb_lattice_crop(grid30(ax + 15, ay, 100, 100), sq(ax + 600, ay - 2400, 1200)),
    "not on the LandWeb lattice"
  )
  expect_error(
    landweb_lattice_crop(grid30(ax, ay - 15, 100, 100), sq(ax + 600, ay - 2400, 1200)),
    "not on the LandWeb lattice"
  )
})

test_that("a lattice step the raster's resolution does not divide is an error", {
  r100 <- terra::rast(
    nrows = 50,
    ncols = 50,
    xmin = ax,
    xmax = ax + 5000,
    ymin = ay - 5000,
    ymax = ay,
    crs = LandWebCRS
  )
  terra::values(r100) <- 1
  expect_error(landweb_lattice_crop(r100, sq(ax + 500, ay - 3000, 1000)), "does not divide")
})

test_that("a study area past the raster's edge still gives a crop on the lattice", {
  r <- grid30(ax + 90, ay - 150, 100, 100) ## x to ax + 3090
  area <- sq(ax + 1500, ay - 2900, 3000) ## reaches ax + 4500, past the right edge
  out <- landweb_lattice_crop(r, area, 240)
  expect_equal(as.vector(terra::ext(out)), as.vector(.lattice_extent(area, 240, a)))
  expect_equal(terra::res(out), c(30, 30))
  ## the part past the raster is NA, the part inside it is not
  right <- terra::values(out, mat = FALSE)[seq_len(terra::ncell(out)) %% terra::ncol(out) == 0L]
  expect_true(all(is.na(right)))
  expect_false(all(is.na(terra::values(out))))
})

test_that("a study area that misses the raster is an error", {
  expect_error(
    landweb_lattice_crop(grid30(ax, ay, 100, 100), sq(ax + 50000, ay - 90000, 1000)),
    "does not overlap"
  )
})

test_that("landweb_on_lattice() is FALSE one 30 m cell off, or at another resolution", {
  mk <- function(x0, y0, res) {
    terra::rast(
      nrows = 10,
      ncols = 10,
      xmin = x0,
      xmax = x0 + 10 * res,
      ymin = y0 - 10 * res,
      ymax = y0,
      crs = LandWebCRS
    )
  }
  expect_true(landweb_on_lattice(mk(ax + 2400, ay - 4800, 240)))
  expect_true(landweb_on_lattice(mk(ax - 480, ay + 240, 240)))
  expect_false(landweb_on_lattice(mk(ax + 2400 + 30, ay - 4800, 240)))
  expect_false(landweb_on_lattice(mk(ax + 2400, ay - 4800 - 30, 240)))
  expect_false(landweb_on_lattice(mk(ax + 2400, ay - 4800, 30)))
  expect_true(landweb_on_lattice(mk(ax + 3000, ay - 6000, 30), res = 30))
})

test_that("a raster in another coordinate reference system is an error, whatever its numbers", {
  ## The same numbers as an on-lattice LandWebCRS raster, in the LCC 2020 land cover's CRS
  ## (EPSG:3979, another false origin), where they name other places.
  r <- grid30(ax, ay, 100, 100)
  terra::crs(r) <- "EPSG:3979"
  area <- terra::vect(sf::st_sfc(square(ax + 600, ay - 2400, 1200), crs = 3979))
  expect_error(landweb_lattice_crop(r, area), "coordinate reference system")
  expect_error(landweb_on_lattice(r, res = 30), "coordinate reference system")
})

test_that("the CRS test compares definitions, not names", {
  ## SCANFI's own name for LandWebCRS, as ESRI WKT
  esri <- paste0(
    'PROJCS["NAD_1983_Canada_Lambert",GEOGCS["GCS_North_American_1983",',
    'DATUM["D_North_American_1983",SPHEROID["GRS_1980",6378137.0,298.257222101]],',
    'PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],',
    'PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",0.0],',
    'PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",-95.0],',
    'PARAMETER["Standard_Parallel_1",49.0],PARAMETER["Standard_Parallel_2",77.0],',
    'PARAMETER["Latitude_Of_Origin",0.0],UNIT["Meter",1.0]]'
  )
  r <- grid30(ax, ay, 100, 100)
  terra::crs(r) <- esri
  expect_true(landweb_on_lattice(r, res = 30))
  out <- landweb_lattice_crop(r, sq(ax + 600, ay - 2400, 1200))
  expect_equal(terra::res(out), c(30, 30))
})

test_that("`crs` names the lattice's coordinate reference system", {
  r <- grid30(ax, ay, 100, 100)
  terra::crs(r) <- "EPSG:3979"
  area <- terra::vect(sf::st_sfc(square(ax + 600, ay - 2400, 1200), crs = 3979))
  expect_true(landweb_on_lattice(r, res = 30, crs = "EPSG:3979"))
  out <- landweb_lattice_crop(r, area, crs = "EPSG:3979")
  expect_true(terra::same.crs(out, "EPSG:3979"))
  expect_equal(as.vector(terra::ext(out)), as.vector(.lattice_extent(area, 240, a)))
})
