test_that("the LandWeb area is the outline of the fire-cycle polygons, without holes", {
  holed <- sf::st_difference(square(0, 0, 10), square(4, 4, 2))
  lthfc <- sf::st_sf(
    LTHFC = c(100, 60),
    geometry = sf::st_sfc(holed, square(10, 0, 10), crs = 3400)
  )
  a <- landweb_area(lthfc)
  expect_s3_class(a, "sfc")
  expect_length(a, 1L)
  expect_equal(as.numeric(sf::st_area(a)), 200)
})

test_that("the fitting area keeps whole the ecological units that touch the area", {
  ## shapefile field names stop at 10 characters: the national layer's is ECOPROVINC
  eco <- sf::st_sf(
    ECOPROVINC = c("A", "B", "C"),
    geometry = sf::st_sfc(square(0, 0, 10), square(10, 0, 10), square(30, 0, 10), crs = 3400)
  )
  dest <- withr::local_tempdir()
  dir.create(file.path(dest, "Ecoprovinces"))
  sf::st_write(eco, file.path(dest, "Ecoprovinces", "ecoprovinces.shp"), quiet = TRUE)
  testthat::local_mocked_bindings(
    download_once = function(...) invisible(NULL),
    archive_extract_once = function(...) invisible(NULL),
    .package = "workflowtools"
  )
  area <- sf::st_transform(sf::st_sfc(square(5, 2, 2), crs = 3400), 3978)
  out <- landweb_anpp_area(area, "ecoprovince", destinationPath = dest)
  expect_identical(out$ECOPROVINC, "A")
  expect_equal(sf::st_crs(out), sf::st_crs(area))
  expect_equal(
    as.numeric(sf::st_area(out)),
    as.numeric(sf::st_area(sf::st_transform(eco[1, ], 3978)))
  )
})

test_that("landweb_anpp_area stops on a shapefile whose .dbf is cut short", {
  testthat::local_mocked_bindings(
    download_once = function(...) invisible(NULL),
    archive_extract_once = function(...) invisible(NULL),
    .package = "workflowtools"
  )
  dest <- withr::local_tempdir()
  local_cut_shapefile(
    keep = 2L,
    cols = list(ECOPROVINC = c("A", "B", "C")),
    dir = file.path(dest, "Ecoprovinces"),
    name = "ecoprovinces"
  )
  area <- sf::st_sfc(square(0, 0, 1), crs = 3857)
  expect_error(
    landweb_anpp_area(area, "ecoprovince", destinationPath = dest),
    "2 complete records.*3 shapes"
  )
})

test_that("landweb_lthfc stops on a shapefile whose .dbf is cut short", {
  testthat::local_mocked_bindings(
    drive_download_once = function(...) invisible(NULL),
    archive_extract_once = function(...) invisible(NULL),
    .package = "workflowtools"
  )
  dest <- withr::local_tempdir()
  local_cut_shapefile(
    keep = 2L,
    cols = list(LTFC10 = c(60, 100, 170)),
    dir = file.path(dest, "lthfc")
  )
  expect_error(landweb_lthfc(dest), "2 complete records.*3 shapes")
})

test_that(".lthfc_add_back keeps v10 and adds only v8c's area outside it", {
  v10 <- terra::vect(sf::st_sf(LTHFC = 100, geometry = sf::st_sfc(square(0, 0, 10e3), crs = 3400)))
  v8c <- terra::vect(sf::st_sf(
    LTHFC = c(60, 80),
    geometry = sf::st_sfc(square(0, 0, 10e3), square(10e3, 0, 5e3), crs = 3400)
  ))
  out <- .lthfc_add_back(v10, v8c)
  expect_setequal(out$source, c("v10", "v8c"))
  expect_equal(out$LTHFC[out$source == "v10"], 100)
  expect_equal(out$LTHFC[out$source == "v8c"], 80)
  ## planar area: the squares sit near the origin, where geodesic and planar km^2 differ
  expect_equal(sum(terra::expanse(out, transform = FALSE)) / 1e6, 100 + 25, tolerance = 1e-6)
})

test_that(".lthfc_add_back drops added pieces under minKm2", {
  v10 <- terra::vect(sf::st_sf(LTHFC = 100, geometry = sf::st_sfc(square(0, 0, 10e3), crs = 3400)))
  v8c <- terra::vect(sf::st_sf(LTHFC = 60, geometry = sf::st_sfc(square(0, 0, 10.04e3), crs = 3400)))
  out <- .lthfc_add_back(v10, v8c, minKm2 = 1)
  expect_identical(out$source, "v10")
})

test_that("landweb_lthfc stops on a source with no CRS", {
  testthat::local_mocked_bindings(
    drive_download_once = function(...) invisible(NULL),
    archive_extract_once = function(...) invisible(NULL),
    .package = "workflowtools"
  )
  dest <- withr::local_tempdir()
  local_cut_shapefile(cols = list(LTFC10 = c(60, 100, 170)), dir = file.path(dest, "lthfc"))
  v8c <- terra::vect(sf::st_sf(LTHFC = 60, geometry = sf::st_sfc(square(0, 0, 1), crs = 3400)))
  terra::crs(v8c) <- ""
  v8cDir <- file.path(dest, "lthfc", "v8c")
  dir.create(v8cDir)
  terra::writeVector(v8c, file.path(v8cDir, "landweb_ltfc_v8c.shp"))
  expect_false(file.exists(file.path(v8cDir, "landweb_ltfc_v8c.prj")))
  expect_error(landweb_lthfc(dest), "no coordinate reference system in .*landweb_ltfc_v8c")
})

test_that("landweb_lthfc without addBack returns v10 alone", {
  testthat::local_mocked_bindings(
    drive_download_once = function(...) invisible(NULL),
    archive_extract_once = function(...) invisible(NULL),
    .package = "workflowtools"
  )
  dest <- withr::local_tempdir()
  local_cut_shapefile(cols = list(LTFC10 = c(60, 100, 170)), dir = file.path(dest, "lthfc"))
  out <- landweb_lthfc(dest, addBack = FALSE)
  expect_identical(unique(out$source), "v10")
  expect_named(out, c("LTHFC", "area", "source"))
})

## `x` buffered by terra, as a SpatVector.
buffered_expanse <- function(x, width) {
  terra::expanse(terra::buffer(terra::vect(x), width))
}

test_that("landweb_buffer() buffers without the convex hull", {
  ## an L of two 10 x 2 km rectangles
  L <- sf::st_polygon(list(rbind(
    c(0, 0),
    c(10000, 0),
    c(10000, 2000),
    c(2000, 2000),
    c(2000, 10000),
    c(0, 10000),
    c(0, 0)
  )))
  x <- sf::st_sfc(L, crs = 3400)
  out <- landweb_buffer(x, 1000)
  ## closed form: area + perimeter * w + 5 convex corners * pi/4 * w^2 - 1 reflex corner * w^2
  expect_equal(as.numeric(sf::st_area(out)) / 1e6, 75 + 5 * pi / 4, tolerance = 1e-3)
  expect_equal(terra::expanse(terra::vect(out)), buffered_expanse(x, 1000), tolerance = 1e-6)
  hull <- sf::st_convex_hull(x)
  expect_lt(terra::expanse(terra::vect(out)), buffered_expanse(hull, 1000))
})

test_that("two pieces become one feature with no attributes", {
  x <- sf::st_sf(
    id = 1:2,
    name = c("a", "b"),
    geometry = sf::st_sfc(square(0, 0, 2000), square(7000, 0, 2000), crs = 3400)
  )
  out <- landweb_buffer(x, 1000)
  expect_s3_class(out, "sf")
  expect_identical(nrow(out), 1L)
  expect_identical(names(out), attr(out, "sf_column"))
  ## 5 km apart: the 1 km buffers do not meet, so the one feature has two parts
  expect_identical(length(sf::st_cast(sf::st_geometry(out), "POLYGON")), 2L)
})

test_that("a reversed-ring polygon keeps its full area", {
  ## the tenure of test-studyAreaPartition.R: its true outline (20 x 10 km, less a 2 x 2 km hole) is
  ## stored as a hole of the 2 x 2 km "exterior" ring; sf::st_make_valid() would drop it
  tr <- sf::st_polygon(list(ring_km(12, 4, 14, 6), ring_km(10, 0, 30, 10)))
  out <- landweb_buffer(sf::st_sfc(tr, crs = part_crs), 1000)
  ## the buffer fills the hole, so it is the 20 x 10 km rectangle buffered 1 km
  expect_equal(as.numeric(sf::st_area(out)) / 1e6, 22 * 12 - (4 - pi), tolerance = 5e-3)
})

test_that("sf, sfc and SpatVector give the same buffer in the input's CRS", {
  x <- sf::st_sf(id = 1L, geometry = sf::st_sfc(square(0, 0, 4000), crs = 3400))
  fromSf <- landweb_buffer(x, 1500)
  fromSfc <- landweb_buffer(sf::st_geometry(x), 1500)
  fromVect <- landweb_buffer(terra::vect(x), 1500)
  for (out in list(fromSf, fromSfc, fromVect)) {
    expect_s3_class(out, "sf")
    expect_identical(nrow(out), 1L)
  }
  expect_equal(sf::st_crs(fromSf), sf::st_crs(x))
  expect_equal(sf::st_crs(fromSfc), sf::st_crs(x))
  expect_true(terra::same.crs(terra::crs(terra::vect(fromVect)), terra::crs(terra::vect(x))))
  expect_equal(as.numeric(sf::st_area(fromSfc)), as.numeric(sf::st_area(fromSf)))
  expect_equal(as.numeric(sf::st_area(fromVect)), as.numeric(sf::st_area(fromSf)))
  expect_equal(
    sum(as.numeric(sf::st_area(sf::st_sym_difference(
      sf::st_geometry(fromSf),
      sf::st_geometry(fromVect)
    )))),
    0,
    tolerance = 1e-6
  )
})

test_that("landweb_buffer() in LandWebCRS gives no warning and keeps the CRS", {
  x <- sf::st_sfc(square(0, 0, 4000), crs = LandWebCRS)
  expect_no_warning(out <- landweb_buffer(x, 500))
  expect_equal(sf::st_crs(out), sf::st_crs(x))
  expect_no_warning(landweb_buffer(terra::vect(x), 500))
})

test_that("landweb_buffer() stops when nothing usable is left or the buffer is empty", {
  flat <- sf::st_sfc(sf::st_polygon(list(rbind(c(0, 0), c(1, 0), c(2, 0), c(0, 0)))), crs = 3400)
  expect_error(landweb_buffer(flat, 1000), "no usable polygons")
  x <- sf::st_sfc(square(0, 0, 1000), crs = 3400)
  expect_error(landweb_buffer(x, -2000), "buffer is empty")
})
