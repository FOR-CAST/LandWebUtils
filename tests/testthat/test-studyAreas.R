test_that("extractFMA matches the canonical Name column when present", {
  fmas <- data.frame(
    Name = c("SprayLake", "AlPac"),
    FMA_NAME = c("Spray Lake Sawmills (1980) Ltd.", "Alberta-Pacific Forest Industries Inc.")
  )
  out <- extractFMA(fmas, "SprayLake")
  expect_equal(nrow(out), 1L)
  expect_equal(out$Name, "SprayLake")
})

test_that("extractFMA falls back to LandWebStudyAreas$Description vs FMA_NAME (v10 shapefile)", {
  ## v10 shapefile: canonical short names absent from `Name`; full name in `FMA_NAME`.
  fmas <- data.frame(
    Name = c(NA_character_, NA_character_),
    FMA_NAME = c("Spray Lake Sawmills (1980) Ltd.", "Sundre Forest Products Inc.")
  )
  out <- extractFMA(fmas, "SprayLake")
  expect_equal(nrow(out), 1L)
  expect_equal(out$FMA_NAME, "Spray Lake Sawmills (1980) Ltd.")
})

test_that("extractFMA returns no rows for a name absent from both Name and Description", {
  fmas <- data.frame(
    Name = c(NA_character_, NA_character_),
    FMA_NAME = c("Spray Lake Sawmills (1980) Ltd.", "Sundre Forest Products Inc.")
  )
  expect_equal(nrow(extractFMA(fmas, "Mistik")), 0L)
})

## ---- prepStudyArea() and prepStudyAreaTenures() on the partition ---------------------------------

sq_m <- function(x0, x1, y0, y1) {
  sf::st_polygon(list(rbind(c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1), c(x0, y0))))
}

partition_tiles <- function() {
  sf::st_sf(
    group = c("GroupA", "Untenured"),
    area_km2 = c(1600, 400),
    geometry = sf::st_sfc(
      sf::st_polygon(list(rbind(c(0, 0), c(4e4, 0), c(4e4, 4e4), c(0, 4e4), c(0, 0)))),
      sf::st_polygon(list(rbind(c(4e4, 0), c(6e4, 0), c(6e4, 2e4), c(4e4, 2e4), c(4e4, 0)))),
      crs = 3400
    )
  )
}

test_that("prepStudyArea returns the tile of a partition group", {
  testthat::local_mocked_bindings(
    studyAreaPartition = function(...) list(tiles = partition_tiles()),
    studyAreaCrosswalk = function(...) stop("the crosswalk must not be read for a tile")
  )
  sa <- prepStudyArea("Untenured", destinationPath = tempdir())
  expect_s3_class(sa, "sf")
  expect_identical(sa$studyAreaName, "Untenured")
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 400)
  sa <- prepStudyArea("GroupA", destinationPath = tempdir())
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 1600)
})

test_that("prepStudyAreaTenures returns the group's tenures and the dropped ones in its tile", {
  fmas <- sf::st_sf(
    FMA_NAME = c("FMA One", "Dropped In", "Dropped Elsewhere", "FMA Other"),
    FMU_NAME = NA_character_,
    TSA_NUMB_1 = NA_character_,
    FOREST_NAM = NA_character_,
    FML_NAME = NA_character_,
    Name = NA_character_,
    LICENSEE_N = NA_character_,
    geometry = sf::st_sfc(
      sq_m(0, 4e4, 0, 4e4), # GroupA's crosswalk tenure
      sq_m(4e4, 5e4, 0, 1e4), # dropped, joined GroupA's tile
      sq_m(6e4, 7e4, 0, 1e4), # dropped, in another tile
      sq_m(2e5, 2.4e5, 0, 4e4), # another group's tenure
      crs = 3400
    )
  )
  out <- structure(
    list(
      tiles = partition_tiles(),
      crosswalk = data.frame(
        group = c("GroupA", "GroupB"),
        fma_name = c("FMA One", "FMA Other"),
        stringsAsFactors = FALSE
      )
    ),
    dropped_members = data.frame(
      fma_name = c("Dropped In", "Dropped Elsewhere"),
      area_km2 = c(100, 100),
      tile = c("GroupA", "Untenured"),
      stringsAsFactors = FALSE
    )
  )
  testthat::local_mocked_bindings(studyAreaPartition = function(...) out, prepFMAs = function(...) {
    fmas
  })
  sa <- prepStudyAreaTenures("GroupA", destinationPath = tempdir())
  expect_equal(sa$studyAreaName, "GroupA")
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 1600 + 100)
  ## a tile with no crosswalk tenure but a dropped one holds just that
  sa <- prepStudyAreaTenures("Untenured", destinationPath = tempdir())
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 100)
  expect_error(prepStudyAreaTenures("Nowhere", destinationPath = tempdir()), "no FMA polygons")
})

test_that("prepStudyArea stops for a group whose tenures all lie outside the jurisdictions", {
  ## BigTroutLake is a current group, but its tenures are in Ontario: no tile, no crosswalk rows here
  testthat::local_mocked_bindings(
    studyAreaPartition = function(...) {
      list(
        tiles = partition_tiles(),
        crosswalk = data.frame(group = "GroupA", fma_name = "FMA One", stringsAsFactors = FALSE)
      )
    },
    studyAreaCrosswalk = function(...) {
      data.frame(
        group = c("GroupA", "BigTroutLake"),
        fma_name = c("FMA One", "FMU Two"),
        stringsAsFactors = FALSE
      )
    },
    prepFMAs = function(...) stop("the Ontario tenures must not be read")
  )
  expect_error(
    prepStudyArea("BigTroutLake", destinationPath = tempdir()),
    "BigTroutLake.*outside the simulated jurisdictions"
  )
})
