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
