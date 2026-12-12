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
    members = c("ONE", ""),
    area_km2 = c(1600, 400),
    geometry = sf::st_sfc(
      sf::st_polygon(list(rbind(c(0, 0), c(4e4, 0), c(4e4, 4e4), c(0, 4e4), c(0, 0)))),
      sf::st_polygon(list(rbind(c(4e4, 0), c(6e4, 0), c(6e4, 2e4), c(4e4, 2e4), c(4e4, 0)))),
      crs = 3400
    )
  )
}

test_that("prepStudyArea returns the tile of a partition group", {
  testthat::local_mocked_bindings(studyAreaCrosswalk = function(...) {
    stop("the crosswalk must not be read for a tile")
  })
  part <- list(tiles = partition_tiles())
  sa <- prepStudyArea("Untenured", destinationPath = tempdir(), partition = part)
  expect_s3_class(sa, "sf")
  expect_identical(sa$studyAreaName, "Untenured")
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 400)
  sa <- prepStudyArea("GroupA", destinationPath = tempdir(), partition = part)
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
        name_short = c("ONE", "OTHER"),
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
  testthat::local_mocked_bindings(prepFMAs = function(...) fmas)
  sa <- prepStudyAreaTenures("GroupA", destinationPath = tempdir(), partition = out)
  expect_equal(sa$studyAreaName, "GroupA")
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 1600 + 100)
  ## a tile with no crosswalk tenure but a dropped one holds just that
  sa <- prepStudyAreaTenures("Untenured", destinationPath = tempdir(), partition = out)
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 100)
  expect_error(
    prepStudyAreaTenures("Nowhere", destinationPath = tempdir(), partition = out),
    "no tile .Nowhere."
  )
})

## A partition whose tile "Renamed" holds the tenure ONE of current group GroupA, and whose tile
## "GroupB" holds TWO but not THREE, the other tenure of current group GroupB (a split set).
renamed_partition <- function() {
  tiles <- sf::st_sf(
    group = c("Renamed", "GroupB", "Other"),
    members = c("ONE", "TWO", "THREE"),
    area_km2 = c(1600, 400, 100),
    geometry = sf::st_sfc(
      sq_m(0, 4e4, 0, 4e4),
      sq_m(4e4, 6e4, 0, 2e4),
      sq_m(0, 1e4, 5e4, 6e4),
      crs = 3400
    )
  )
  structure(
    list(
      tiles = tiles,
      crosswalk = data.frame(
        group = c("GroupA", "GroupB", "GroupB"),
        fma_name = c("FMA One", "FMA Two", "FMA Three"),
        name_short = c("ONE", "TWO", "THREE"),
        stringsAsFactors = FALSE
      )
    ),
    dropped_members = data.frame(
      fma_name = character(0),
      area_km2 = numeric(0),
      tile = character(0)
    )
  )
}

test_that("prepStudyArea and prepStudyAreaTenures stop for a group renamed in the partition", {
  ## GroupA has tenures in the jurisdictions but no tile of that name: it must not fall back to
  ## its tenures
  testthat::local_mocked_bindings(
    studyAreaCrosswalk = function(...) renamed_partition()$crosswalk,
    prepFMAs = function(...) stop("the tenures must not be read")
  )
  expect_error(
    prepStudyArea("GroupA", destinationPath = tempdir(), partition = renamed_partition()),
    "GroupA.* no tile of that name.*Renamed"
  )
  expect_error(
    prepStudyAreaTenures("GroupA", destinationPath = tempdir(), partition = renamed_partition()),
    "GroupA.* no tile of that name.*Renamed"
  )
})

test_that("prepStudyAreaTenures returns a tile's own tenures when its set was split", {
  ## tile GroupB holds TWO; the set's other tenure, THREE, is in tile Other
  fmas <- sf::st_sf(
    FMA_NAME = c("FMA One", "FMA Two", "FMA Three"),
    FMU_NAME = NA_character_,
    TSA_NUMB_1 = NA_character_,
    FOREST_NAM = NA_character_,
    FML_NAME = NA_character_,
    Name = NA_character_,
    LICENSEE_N = NA_character_,
    geometry = sf::st_sfc(
      sq_m(0, 4e4, 0, 4e4),
      sq_m(4e4, 6e4, 0, 2e4),
      sq_m(0, 1e4, 5e4, 6e4),
      crs = 3400
    )
  )
  testthat::local_mocked_bindings(prepFMAs = function(...) fmas)
  sa <- prepStudyAreaTenures("GroupB", destinationPath = tempdir(), partition = renamed_partition())
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 400)
  expect_identical(sa$studyAreaName, "GroupB")
})

test_that("prepStudyArea stops for a group whose tenures all lie outside the jurisdictions", {
  ## BigTroutLake is a current group, but its tenures are in Ontario: no tile, no crosswalk rows here
  part <- list(
    tiles = partition_tiles(),
    crosswalk = data.frame(group = "GroupA", fma_name = "FMA One", stringsAsFactors = FALSE)
  )
  testthat::local_mocked_bindings(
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
    prepStudyArea("BigTroutLake", destinationPath = tempdir(), partition = part),
    "BigTroutLake.*outside the simulated jurisdictions"
  )
})

## ---- prepStudyArea() and prepStudyAreaTenures(): the groups table and a built partition -----------

test_that("prepStudyArea returns the groups table's tile, not the proposal's", {
  w <- local_partition_inputs(row_inputs())
  run <- function(name, ...) {
    prepStudyArea(
      name,
      w$dir,
      part_crs,
      crosswalk = row_inputs()$crosswalk,
      small_km2 = 150,
      max_km2 = 1000,
      hull_buffer_m = 1000,
      min_km2 = 0,
      ...
    )
  }
  part <- suppressMessages(studyAreaPartition(
    w$dir,
    part_crs,
    small_km2 = 150,
    max_km2 = 1000,
    hull_buffer_m = 1000,
    min_km2 = 0
  ))
  prop <- attr(part, "proposal")
  ## the proposal joins Aspen Parkland and Boreal Transition in group g
  g <- prop$group[prop$unit_id == "BorealTransition_AB_1"]
  expect_identical(prop$group[prop$unit_id == "AspenParkland_AB_1"], g)
  km2 <- c(AspenParkland_AB_1 = 90, BorealTransition_AB_1 = 100, MidBorealUplands_AB_1 = 100)
  inG <- names(km2)[prop$group[match(names(km2), prop$unit_id)] == g]
  ## the table moves Aspen Parkland out of g, to "Parkland", a group the proposal does not have
  tab <- prop[, c("unit_id", "group")]
  tab$group[tab$unit_id == "AspenParkland_AB_1"] <- "Parkland"
  expect_false("Parkland" %in% prop$group)

  msgs <- testthat::capture_messages(sa <- run(g, groups = tab))
  expect_equal(area_km2(sa), sum(km2[setdiff(inG, "AspenParkland_AB_1")]), tolerance = 1e-6)
  expect_identical(sa$studyAreaName, g)
  expect_false(any(grepl("builder's proposal", msgs)))
  ## a name only the table has
  msgs <- testthat::capture_messages(sa <- run("Parkland", groups = tab))
  expect_equal(area_km2(sa), 90, tolerance = 1e-6)

  ## without the table: the proposal's tile, and a message saying so
  msgs <- testthat::capture_messages(sa <- run(g))
  expect_equal(area_km2(sa), sum(km2[inG]), tolerance = 1e-6)
  expect_true(any(grepl("builder's proposal", msgs)))
  expect_error(suppressMessages(run("Parkland")), "'Parkland' is not a tile.*'Q'")
})

test_that("prepStudyArea uses a partition it is given and builds nothing", {
  testthat::local_mocked_bindings(
    studyAreaPartition = function(...) stop("the partition must not be built or read"),
    studyAreaCrosswalk = function(...) stop("the crosswalk must not be read for a tile")
  )
  part <- list(tiles = partition_tiles())
  msgs <- testthat::capture_messages(
    sa <- prepStudyArea("Untenured", destinationPath = tempdir(), partition = part)
  )
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 400)
  expect_length(msgs, 0L)
  expect_error(
    prepStudyArea("Untenured", tempdir(), partition = part, groups = data.frame()),
    "either `partition` or"
  )
})

test_that("prepStudyAreaTenures passes the groups table on, or uses a partition it is given", {
  fmas <- sf::st_sf(
    FMA_NAME = c("FMA One", "FMA Two", "FMA Three"),
    FMU_NAME = NA_character_,
    TSA_NUMB_1 = NA_character_,
    FOREST_NAM = NA_character_,
    FML_NAME = NA_character_,
    Name = NA_character_,
    LICENSEE_N = NA_character_,
    geometry = sf::st_sfc(
      sq_m(0, 4e4, 0, 4e4),
      sq_m(4e4, 6e4, 0, 2e4),
      sq_m(0, 1e4, 5e4, 6e4),
      crs = 3400
    )
  )
  tab <- data.frame(unit_id = c("ONE", "TWO", "THREE"), group = c("Renamed", "GroupB", "Other"))
  seen <- NULL
  testthat::local_mocked_bindings(
    studyAreaPartition = function(destinationPath, targetCRS, ...) {
      seen <<- list(...)
      renamed_partition()
    },
    prepFMAs = function(...) fmas
  )
  msgs <- testthat::capture_messages(
    sa <- prepStudyAreaTenures("GroupB", tempdir(), groups = tab, max_km2 = 1000)
  )
  expect_identical(seen, list(groups = tab, max_km2 = 1000))
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 400)
  expect_length(msgs, 0L)
  ## no table: the proposal, said in a message
  expect_message(prepStudyAreaTenures("GroupB", tempdir()), "builder's proposal")

  testthat::local_mocked_bindings(studyAreaPartition = function(...) {
    stop("the partition must not be built or read")
  })
  sa <- prepStudyAreaTenures("GroupB", tempdir(), partition = renamed_partition())
  expect_equal(as.numeric(sf::st_area(sa)) / 1e6, 400)
  expect_error(
    prepStudyAreaTenures("Nowhere", tempdir(), partition = renamed_partition()),
    "'GroupB'"
  )
})
