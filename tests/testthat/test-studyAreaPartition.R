test_that("every target cell is in exactly one tile, outside tenure overlaps", {
  p <- fixture_partition()
  tg <- target_area(p$inputs)
  u <- sf::st_union(p$out$tiles)
  expect_equal(as.numeric(sf::st_area(u)), as.numeric(sf::st_area(tg)), tolerance = 1e-6)
  pieces <- sf::st_intersection(p$out$tiles)
  ov <- sum(as.numeric(sf::st_area(pieces[lengths(pieces$origins) > 1, ])))
  expect_equal(ov, p$inputs$tenure_overlap_m2, tolerance = 1e-6)
})

test_that("a tenure set stays whole in one tile that keeps its current group name", {
  ## GroupA's tenure T1 lies mostly in Region One and crosses into Region Two
  p <- fixture_partition()
  expect_true(all(sf::st_covered_by(tenure_geom(p, "T1"), tile_geom(p, "GroupA"), sparse = FALSE)))
  expect_identical(p$out$crosswalk, p$inputs$crosswalk)
})

test_that("an oversized ecoregion splits into ceiling(area / cap) contiguous parts", {
  ## X is 30 x 10 km (300 km2) in 5 km ecodistricts, with a 40 km2 tenure set; cap 120 -> 3 parts
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 30, 10)),
    eco = eco_layer("X", list(rect_km(0, 0, 30, 10))),
    tenures = tenure_layer("TX", list(rect_km(0, 0, 10, 4))),
    crosswalk = partition_crosswalk("TX", "X", "X"),
    districts = district_grid(0, 0, 30, 10, 5)
  )
  tiles <- run_partition(inputs, cap_km2 = 120, min_km2 = 1)$out$tiles
  expect_setequal(tiles$group[tiles$eco_unit == "X"], c("X", "X2", "X3"))
  multi <- sf::st_cast(tiles[tiles$eco_unit == "X", ], "MULTIPOLYGON")
  expect_true(all(lengths(sf::st_geometry(multi)) == 1L))
  expect_true(all(tiles$area_km2[tiles$eco_unit == "X"] <= 120 + 40))
})

test_that("an untenured ecoregion split k ways is named token1..tokenk", {
  ## Y is 20 x 10 km with no tenure; cap 120 -> 2 parts. Q holds the only tenure set, apart.
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 20, 10), rect_km(0, 30, 10, 40)),
    eco = eco_layer(c("Y", "Q"), list(rect_km(0, 0, 20, 10), rect_km(0, 30, 10, 40))),
    tenures = tenure_layer("TQ", list(rect_km(0, 30, 5, 35))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 40, 40, 5)
  )
  tiles <- run_partition(inputs, cap_km2 = 120, min_km2 = 1)$out$tiles
  expect_setequal(tiles$group[tiles$eco_unit == "Y"], c("Y1", "Y2"))
})

test_that("a part under min_km2 merges into the neighbour it shares most border with", {
  ## P (5 x 4 km, 20 km2; min 25) shares 14 km of border with Q, a U around it, and 4 km with the
  ## 3 km strip R, whose centroid is nearer P's (4 km vs 11 km)
  q <- Reduce(
    sf::st_union,
    list(rect_km(0, 0, 20, 10), rect_km(20, 0, 25, 2), rect_km(20, 6, 25, 10))
  )
  eco <- eco_layer(c("Q", "P", "R"), list(q, rect_km(20, 2, 25, 6), rect_km(25, 0, 28, 10)))
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 28, 10)),
    eco = eco,
    tenures = tenure_layer("TQ", list(rect_km(0, 0, 5, 5))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 30, 10, 5)
  )
  p <- run_partition(inputs, cap_km2 = 1000, min_km2 = 25)
  expect_true(sf::st_covered_by(eco_geom(p, "P"), tile_geom(p, "Q"), sparse = FALSE)[1, 1])
})

test_that("excluded ecoregions keep their tenures but lose their untenured land", {
  ## Mixed Grassland (200 km2) holds the 30 km2 tenure set of its own group and 30 km2 of Kept's
  ## tenure TK; Kept is 200 km2. Tiles cover Kept plus both pieces of tenure in the grassland.
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 40, 10)),
    eco = eco_layer(
      c("Mixed Grassland", "Kept"),
      list(rect_km(0, 0, 20, 10), rect_km(20, 0, 40, 10))
    ),
    tenures = tenure_layer(c("TG", "TK"), list(rect_km(5, 2, 10, 8), rect_km(15, 2, 30, 8))),
    crosswalk = partition_crosswalk(
      c("TG", "TK"),
      c("MixedGrassland", "Kept"),
      c("Mixed Grassland", "Kept")
    ),
    districts = district_grid(0, 0, 40, 10, 5)
  )
  p <- run_partition(inputs, cap_km2 = 1000, min_km2 = 1)
  expect_equal(area_km2(sf::st_union(p$out$tiles)), 200 + 30 + 30, tolerance = 1e-6)
})

test_that("a unit over max_unit_km2 is cut on the grid before splitting", {
  ## W (20 x 10 km) lies in one ecodistrict, so it is one 200 km2 unit until the 5 km grid cuts it
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 20, 10), rect_km(0, 30, 10, 40)),
    eco = eco_layer(c("W", "Q"), list(rect_km(0, 0, 20, 10), rect_km(0, 30, 10, 40))),
    tenures = tenure_layer("TQ", list(rect_km(0, 30, 5, 35))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = sf::st_sf(ECODISTRIC = 1L, geometry = sfc_km(rect_km(0, 0, 50, 50)))
  )
  tiles <- run_partition(
    inputs,
    cap_km2 = 120,
    min_km2 = 1,
    max_unit_km2 = 50,
    grid_m = 5000
  )$out$tiles
  expect_true(all(tiles$area_km2[tiles$eco_unit == "W"] < 120))
})

test_that("a reversed-ring tenure keeps its full area", {
  ## TR's true outline (10-30 x 0-10 km) is stored as a hole of a 2 x 2 km "exterior" ring, the
  ## fault in the v10 tenure layer: sf reads its area as -396 km2 and sf::st_make_valid() drops
  ## it. Repaired, it is 396 km2 and its group's tile is Region E1 plus TR's half in E2.
  tr <- sf::st_polygon(list(ring_km(12, 4, 14, 6), ring_km(10, 0, 30, 10)))
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 40, 10)),
    eco = eco_layer(c("E1", "E2"), list(rect_km(0, 0, 20, 10), rect_km(20, 0, 40, 10))),
    tenures = tenure_layer("TR", list(tr)),
    crosswalk = partition_crosswalk("TR", "GroupR", "E1"),
    districts = district_grid(0, 0, 40, 10, 10)
  )
  p <- run_partition(inputs, cap_km2 = 1000, min_km2 = 1)
  expect_equal(area_km2(tile_geom(p, "GroupR")), 300, tolerance = 1e-6)
})

test_that("a disjoint ecoregion's pieces are all assigned", {
  ## Z is a 20 x 10 km block plus a 1 km2 island 10 km away; cap 120 -> 2 parts grown in the block
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 20, 10), rect_km(30, 0, 31, 1), rect_km(0, 30, 10, 40)),
    eco = eco_layer(
      c("Z", "Z", "Q"),
      list(rect_km(0, 0, 20, 10), rect_km(30, 0, 31, 1), rect_km(0, 30, 10, 40))
    ),
    tenures = tenure_layer("TQ", list(rect_km(0, 30, 5, 35))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 40, 40, 5)
  )
  p <- run_partition(inputs, cap_km2 = 120, min_km2 = 5)
  expect_equal(area_km2(p$out$tiles[p$out$tiles$eco_unit == "Z", ]), 201, tolerance = 1e-6)
})

test_that("units meeting only at a corner are not neighbours", {
  ## A and B meet at one corner; C shares an edge with each, so the grid's diagonal cells stay apart
  u <- terra::vect(sfc_km(rect_km(0, 0, 5, 5), rect_km(5, 5, 10, 10), rect_km(5, 0, 10, 5)))
  expect_equal(.unitAdjacency(u), list(3L, 3L, c(1L, 2L)))
})

test_that("a crosswalk eco_unit missing from eco is an error", {
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 10, 10)),
    eco = eco_layer("X", list(rect_km(0, 0, 10, 10))),
    tenures = tenure_layer("TX", list(rect_km(0, 0, 5, 5))),
    crosswalk = partition_crosswalk("TX", "X", "X Region"),
    districts = district_grid(0, 0, 10, 10, 5)
  )
  expect_error(run_partition(inputs), "not in `eco\\$REGION_NAM`: .X Region.")
})

test_that("a far piece of an ecoregion does not push the rest over the cap", {
  ## Z is a 19 x 10 km block (190 km2) plus a 1 x 10 km piece 50 km away; cap 120. Seeding the far
  ## piece would leave all 190 km2 of the block to the other part.
  z <- list(rect_km(0, 0, 19, 10), rect_km(69, 0, 70, 10))
  inputs <- list(
    area = sfc_km(c(z, list(rect_km(0, 30, 10, 40)))),
    eco = eco_layer(c("Z", "Z", "Q"), c(z, list(rect_km(0, 30, 10, 40)))),
    tenures = tenure_layer("TQ", list(rect_km(0, 30, 5, 35))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 70, 40, 5)
  )
  tiles <- run_partition(inputs, cap_km2 = 120, min_km2 = 5)$out$tiles
  expect_true(all(tiles$area_km2[tiles$eco_unit == "Z"] <= 120))
})

test_that("a piece over the cap splits on its own and the rest is packed beside it", {
  ## W is a 130 km2 piece and a 70 km2 piece, apart, in 1 km districts; cap 120. The big piece
  ## splits in two (about 65 km2 each); the small one fits beside neither, so it is a third part.
  w <- list(rect_km(0, 0, 13, 10), rect_km(30, 0, 37, 10))
  inputs <- list(
    area = sfc_km(c(w, list(rect_km(0, 30, 10, 40)))),
    eco = eco_layer(c("W", "W", "Q"), c(w, list(rect_km(0, 30, 10, 40)))),
    tenures = tenure_layer("TQ", list(rect_km(0, 30, 5, 35))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 40, 40, 1)
  )
  tiles <- run_partition(inputs, cap_km2 = 120, min_km2 = 5)$out$tiles
  expect_length(tiles$group[tiles$eco_unit == "W"], 3L)
  expect_true(all(tiles$area_km2[tiles$eco_unit == "W"] < 120))
})

test_that("an ecoregion under the cap stays one tile, however many pieces it has", {
  ## V is three separate pieces (40, 20 and 20 km2), the middle one holding V's tenure set
  v <- list(rect_km(0, 0, 8, 5), rect_km(20, 0, 24, 5), rect_km(40, 0, 44, 5))
  inputs <- list(
    area = sfc_km(v),
    eco = eco_layer(c("V", "V", "V"), v),
    tenures = tenure_layer("TV", list(rect_km(20, 0, 22, 5))),
    crosswalk = partition_crosswalk("TV", "V", "V"),
    districts = district_grid(0, 0, 45, 5, 5)
  )
  tiles <- run_partition(inputs, cap_km2 = 120, min_km2 = 5)$out$tiles
  expect_identical(tiles$group, "V")
})

test_that("tiles over the cap are warned about and named in attr(, \"over_cap\")", {
  ## G's tenure set is 150 km2, over the 120 km2 cap, and cannot be split
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 20, 10)),
    eco = eco_layer("G", list(rect_km(0, 0, 20, 10))),
    tenures = tenure_layer("TG", list(rect_km(0, 0, 15, 10))),
    crosswalk = partition_crosswalk("TG", "G", "G"),
    districts = district_grid(0, 0, 20, 10, 5)
  )
  expect_warning(p <- run_partition(inputs, cap_km2 = 120, min_km2 = 5), "over `cap_km2`")
  expect_identical(attr(p$out, "over_cap"), "G")
})

## P (20 km2; min 25) shares 14 km of border with Q, a U around it, and 4 km with the strip R
merge_inputs <- function(provinces) {
  q <- Reduce(
    sf::st_union,
    list(rect_km(0, 0, 20, 10), rect_km(20, 0, 25, 2), rect_km(20, 6, 25, 10))
  )
  eco <- list(q, rect_km(20, 2, 25, 6), rect_km(25, 0, 28, 10))
  list(
    area = sfc_km(rect_km(0, 0, 28, 10)),
    eco = eco_layer(c("Q", "P", "R"), eco),
    tenures = tenure_layer("TQ", list(rect_km(0, 0, 5, 5))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 30, 10, 5),
    ecoprovinces = province_layer(provinces, eco)
  )
}

test_that("a small part merges only within its ecoprovince", {
  ## P and R are in ecoprovince A, Q in B: P goes to R, though it shares more border with Q
  p <- run_partition(merge_inputs(c("B", "A", "A")), cap_km2 = 1000, min_km2 = 25)
  expect_true(sf::st_covered_by(eco_geom(p, "P"), tile_geom(p, "R"), sparse = FALSE)[1, 1])
})

test_that("a small part with no neighbour in its ecoprovince stays its own tile", {
  ## P is in ecoprovince A, its neighbours Q and R in B
  p <- run_partition(merge_inputs(c("B", "A", "B")), cap_km2 = 1000, min_km2 = 25)
  expect_equal(area_km2(tile_geom(p, "P")), 20, tolerance = 1e-6)
})

test_that("tiles carry their ecoprovince and every ecoregion with land in them", {
  ## GroupA: Region One plus T1's part in Region Two; GroupB: Region Two plus T2's part in the
  ## grassland. Both are of Region One's and Region Two's ecoprovince, P1.
  tiles <- fixture_partition()$out$tiles
  expect_identical(tiles$ecoprovince, c("P1", "P1"))
  expect_identical(tiles$ecoregions, c("Region One, Region Two", "Mixed Grassland, Region Two"))
})

test_that("a tenure the crosswalk dropped is never cut, even across a split", {
  ## D (6 x 5 km) is in no crosswalk group. It crosses the 5 km ecodistrict lines and x = 20 km,
  ## where X (300 km2, cap 130 -> 3 parts) splits when D is treated as untenured land.
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 30, 10)),
    eco = eco_layer("X", list(rect_km(0, 0, 30, 10))),
    tenures = tenure_layer(c("TX", "D"), list(rect_km(0, 0, 10, 4), rect_km(17, 3, 23, 8))),
    crosswalk = partition_crosswalk("TX", "X", "X"),
    districts = district_grid(0, 0, 30, 10, 5)
  )
  p <- run_partition(inputs, cap_km2 = 130, min_km2 = 1)
  expect_true(any(sf::st_covered_by(tenure_geom(p, "D"), p$out$tiles, sparse = FALSE)))
})

test_that("a tenure the crosswalk dropped goes whole to the tenure set it overlaps", {
  ## D overlaps G1's tenure T by 3 x 4 km and reaches 5 km into E2
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 40, 10)),
    eco = eco_layer(c("E1", "E2"), list(rect_km(0, 0, 20, 10), rect_km(20, 0, 40, 10))),
    tenures = tenure_layer(c("T", "D"), list(rect_km(5, 2, 15, 8), rect_km(12, 3, 25, 7))),
    crosswalk = partition_crosswalk("T", "G1", "E1"),
    districts = district_grid(0, 0, 40, 10, 5)
  )
  p <- run_partition(inputs, cap_km2 = 1000, min_km2 = 1)
  expect_true(sf::st_covered_by(tenure_geom(p, "D"), tile_geom(p, "G1"), sparse = FALSE)[1, 1])
  expect_identical(attr(p$out, "dropped_members")$tile, "G1")
})

test_that("the whole-tenure check stops on a tenure split between tiles", {
  ## M (100 km2) belongs to tile A, but half of it lies in tile B
  members <- sf::st_sf(fma_name = "M", tile = "A", geometry = sfc_km(rect_km(0, 0, 10, 10)))
  tiles <- sf::st_sf(
    group = c("A", "B"),
    geometry = sfc_km(rect_km(0, 0, 5, 10), rect_km(5, 0, 10, 10))
  )
  expect_error(.checkTenuresWhole(members, tiles), "M \\(tile A\\): 50")
})

test_that("an ecoregion over 120,000 km2 is one tile by default (no RAM-driven split)", {
  ## X is 400 x 400 km (160,000 km2) in 100 km ecodistricts, with a tenure set in one corner
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 400, 400)),
    eco = eco_layer("X", list(rect_km(0, 0, 400, 400))),
    tenures = tenure_layer("TX", list(rect_km(0, 0, 50, 50))),
    crosswalk = partition_crosswalk("TX", "X", "X"),
    districts = district_grid(0, 0, 400, 400, 100)
  )
  p <- run_partition(inputs)
  expect_identical(p$out$tiles$group, "X")
  expect_gt(p$out$tiles$area_km2, 120000)
  expect_identical(attr(p$out, "over_cap"), character(0))
})

## ---- studyAreaPartition(): the cache ------------------------------------------------------------

## A stand-in for the builder that counts its calls in `counter$n` and returns two tiles, with the
## attributes the real one sets. It has the real builder's formals, so the cache key sees the same
## parameters.
counting_builder <- function(counter, over_cap = "B", dropped = NULL, crs = part_crs) {
  if (is.null(dropped)) {
    dropped <- data.frame(fma_name = "D1", area_km2 = 12.5, tile = "A", stringsAsFactors = FALSE)
  }
  f <- function() {
    counter$n <- counter$n + 1L
    out <- list(
      tiles = sf::st_sf(
        group = c("A", "B"),
        eco_unit = c("A", "B"),
        ecoprovince = c("P1", "P1"),
        ecoregions = c("A", "B"),
        tenured = c(TRUE, FALSE),
        members = c("t1", ""),
        area_km2 = c(100, 100),
        geometry = sf::st_sfc(rect_km(0, 0, 10, 10), rect_km(10, 0, 20, 10), crs = crs)
      ),
      crosswalk = crosswalk
    )
    attr(out, "over_cap") <- over_cap
    attr(out, "dropped_members") <- dropped
    out
  }
  formals(f) <- formals(build_studyarea_partition)
  f
}

## Mock everything `studyAreaPartition()` reads or builds, and return the call counter and the
## input files the cache key covers.
mock_partition_world <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  files <- file.path(dir, c("layer1.shp", "layer2.dbf"))
  writeLines("one", files[[1]])
  writeLines("two", files[[2]])
  counter <- new.env()
  counter$n <- 0L
  cw <- partition_crosswalk("t1", "A", "A")
  testthat::local_mocked_bindings(
    .partitionInputs = function(...) {
      list(
        area = NULL,
        eco = NULL,
        tenures = NULL,
        crosswalk = cw,
        districts = NULL,
        ecoprovinces = NULL
      )
    },
    .partitionCrosswalk = function(...) cw,
    .partitionInputFiles = function(destinationPath) files,
    build_studyarea_partition = counting_builder(counter),
    .env = env
  )
  list(dir = dir, files = files, counter = counter, crosswalk = cw)
}

test_that("studyAreaPartition rebuilds when a parameter changes", {
  w <- mock_partition_world()
  suppressMessages(studyAreaPartition(w$dir))
  suppressMessages(studyAreaPartition(w$dir))
  expect_identical(w$counter$n, 1L)
  suppressMessages(studyAreaPartition(w$dir, cap_km2 = 50000))
  expect_identical(w$counter$n, 2L)
  suppressMessages(studyAreaPartition(w$dir, cap_km2 = 50000, jurisdictions = c("AB", "SK")))
  expect_identical(w$counter$n, 3L)
  suppressMessages(studyAreaPartition(w$dir, cap_km2 = 50000, jurisdictions = c("AB", "SK")))
  expect_identical(w$counter$n, 3L)
})

test_that("studyAreaPartition rebuilds when an input file changes", {
  w <- mock_partition_world()
  suppressMessages(studyAreaPartition(w$dir))
  ## the same bytes written again (a new modification time) do not change the md5
  writeLines("one", w$files[[1]])
  suppressMessages(studyAreaPartition(w$dir))
  expect_identical(w$counter$n, 1L)
  writeLines("one, edited", w$files[[1]])
  suppressMessages(studyAreaPartition(w$dir))
  expect_identical(w$counter$n, 2L)
})

test_that("studyAreaPartition writes the geopackage and its sidecar", {
  w <- mock_partition_world()
  suppressMessages(studyAreaPartition(w$dir))
  expect_true(file.exists(file.path(w$dir, "studyAreaPartition.gpkg")))
  meta <- jsonlite::read_json(file.path(w$dir, "studyAreaPartition.json"))
  expect_setequal(names(meta$inputs), c("layer1.shp", "layer2.dbf"))
  expect_true(all(nchar(unlist(meta$inputs)) == 32L))
  expect_identical(meta$params$cap_km2, "Inf")
  expect_identical(meta$params$jurisdictions, "AB, BC, MB, NT, SK")
})

test_that("a cache hit restores the crosswalk and the attributes of the build", {
  w <- mock_partition_world()
  built <- suppressMessages(studyAreaPartition(w$dir))
  hit <- suppressMessages(studyAreaPartition(w$dir))
  expect_identical(w$counter$n, 1L)
  expect_identical(hit$tiles$group, built$tiles$group)
  expect_identical(hit$tiles$tenured, built$tiles$tenured)
  expect_true(sf::st_crs(hit$tiles) == sf::st_crs(built$tiles))
  expect_equal(as.numeric(sf::st_area(hit$tiles)), as.numeric(sf::st_area(built$tiles)))
  expect_equal(hit$crosswalk, built$crosswalk, ignore_attr = TRUE)
  expect_identical(attr(hit, "over_cap"), attr(built, "over_cap"))
  expect_equal(attr(hit, "dropped_members"), attr(built, "dropped_members"))
})

test_that("a cache hit restores an empty over_cap and no dropped members", {
  w <- mock_partition_world()
  testthat::local_mocked_bindings(
    build_studyarea_partition = counting_builder(
      w$counter,
      over_cap = character(0),
      dropped = data.frame(fma_name = character(0), area_km2 = numeric(0), tile = character(0))
    )
  )
  suppressMessages(studyAreaPartition(w$dir))
  hit <- suppressMessages(studyAreaPartition(w$dir))
  expect_identical(attr(hit, "over_cap"), character(0))
  expect_identical(nrow(attr(hit, "dropped_members")), 0L)
  expect_named(attr(hit, "dropped_members"), c("fma_name", "area_km2", "tile"))
})

test_that("studyAreaPartition(cache = FALSE) always builds and writes nothing", {
  w <- mock_partition_world()
  suppressMessages(studyAreaPartition(w$dir, cache = FALSE))
  suppressMessages(studyAreaPartition(w$dir, cache = FALSE))
  expect_identical(w$counter$n, 2L)
  expect_false(file.exists(file.path(w$dir, "studyAreaPartition.gpkg")))
})

test_that("studyAreaPartition rejects a parameter the builder does not have", {
  w <- mock_partition_world()
  expect_error(studyAreaPartition(w$dir, capp_km2 = 1), "capp_km2")
})

## ---- studyAreaPartition(): the inputs -------------------------------------------------------------

test_that("the partition inputs are the LandWeb area and partner tenures in the jurisdictions", {
  ## the area is two squares side by side, the second in ON; a tenure in each, and a crosswalk of
  ## both
  testthat::local_mocked_bindings(
    landweb_lthfc = function(...) {
      v <- terra::vect(sf::st_sf(geometry = sfc_km(rect_km(0, 0, 20, 10), rect_km(20, 0, 40, 10))))
      v$LTHFC <- c(100, 100)
      v
    },
    .prepJurisdictions = function(...) {
      v <- terra::vect(sf::st_sf(
        geometry = sfc_km(rect_km(-5, -5, 20, 15), rect_km(20, -5, 45, 15))
      ))
      v$Name <- c("AB", "ON")
      v
    },
    prepFMAs = function(...) {
      x <- tenure_layer(c("T1", "T2"), list(rect_km(1, 1, 5, 5), rect_km(25, 1, 30, 5)))
      x$FMU_NAME <- c(NA, "T2") ## an FMU name and no FMA name is an Ontario tenure
      x$FMA_NAME <- c("T1", NA)
      x
    },
    prepEcoregionLayer = function(...) eco_layer("E", list(rect_km(0, 0, 40, 10))),
    prepEcoprovinceLayer = function(...) province_layer("P1", list(rect_km(0, 0, 40, 10))),
    prepEcodistrictLayer = function(...) district_grid(0, 0, 40, 10, 10),
    studyAreaCrosswalk = function(...) {
      cw <- partition_crosswalk(c("T1", "T2"), c("E", "E"), c("E", "E"))
      cw$province <- c("AB", "ON")
      cw
    }
  )
  inp <- .partitionInputs(tempdir(), 3400, c("AB", "SK"))
  expect_named(
    inp,
    c("area", "eco", "tenures", "crosswalk", "districts", "ecoprovinces"),
    ignore.order = TRUE
  )
  expect_identical(inp$crosswalk$fma_name, "T1")
  expect_identical(inp$tenures$FMA_NAME, "T1")
  ## only the AB half of the area is left
  expect_equal(area_km2(inp$area), 200, tolerance = 1e-3)
  expect_identical(inp$ecoprovinces$ECOPROVINC, "P1")
})

test_that("the builder reports its largest untenured unit and whether the grid cut ran", {
  ## X is 30 x 10 km in 10 km ecodistricts, so its units are 100 km2
  run <- function(max_unit_km2, grid_m = 5000) {
    build_studyarea_partition(
      area = sfc_km(rect_km(0, 0, 30, 10)),
      eco = eco_layer("X", list(rect_km(0, 0, 30, 10))),
      tenures = tenure_layer("TX", list(rect_km(0, 0, 5, 4))),
      crosswalk = partition_crosswalk("TX", "X", "X"),
      districts = district_grid(0, 0, 30, 10, 10),
      ecoprovinces = province_layer("P0", list(rect_km(-100, -100, 200, 200))),
      max_unit_km2 = max_unit_km2,
      grid_m = grid_m
    )
  }
  expect_message(
    run(1e9),
    "largest untenured unit before the grid cut: 100 km2 \\(X\\).*no grid cut"
  )
  expect_message(
    run(50),
    "largest untenured unit before the grid cut: 100 km2 \\(X\\).*cut on the 5000 m grid"
  )
})

## ---- studyAreaPartition(): the cache key, atomic writes ----------------------------------------

test_that("studyAreaPartition rebuilds when the target CRS changes", {
  w <- mock_partition_world()
  suppressMessages(studyAreaPartition(w$dir, 3400))
  suppressMessages(studyAreaPartition(w$dir, 3400))
  expect_identical(w$counter$n, 1L)
  suppressMessages(studyAreaPartition(w$dir, 3857))
  expect_identical(w$counter$n, 2L)
})

test_that("the real LandWebCRS survives the geopackage round trip", {
  w <- mock_partition_world()
  testthat::local_mocked_bindings(
    build_studyarea_partition = counting_builder(w$counter, crs = sf::st_crs(LandWebCRS))
  )
  suppressMessages(studyAreaPartition(w$dir, LandWebCRS))
  hit <- suppressMessages(studyAreaPartition(w$dir, LandWebCRS))
  expect_identical(w$counter$n, 1L)
  expect_true(sf::st_crs(hit$tiles) == sf::st_crs(LandWebCRS))
})

test_that("studyAreaPartition rebuilds when the package version changes", {
  w <- mock_partition_world()
  v <- "1.0.0"
  testthat::local_mocked_bindings(.partitionVersion = function() v)
  suppressMessages(studyAreaPartition(w$dir))
  suppressMessages(studyAreaPartition(w$dir))
  expect_identical(w$counter$n, 1L)
  v <- "1.0.1"
  suppressMessages(studyAreaPartition(w$dir))
  expect_identical(w$counter$n, 2L)
})

test_that("studyAreaPartition leaves no temporary files and rebuilds an unreadable cache", {
  w <- mock_partition_world()
  suppressMessages(studyAreaPartition(w$dir))
  expect_setequal(
    setdiff(list.files(w$dir), basename(w$files)),
    c("studyAreaPartition.gpkg", "studyAreaPartition.json")
  )
  ## a sidecar cut off mid-write, and then a damaged geopackage
  writeLines("{\"inputs\": {", file.path(w$dir, "studyAreaPartition.json"))
  expect_no_error(suppressMessages(studyAreaPartition(w$dir)))
  expect_identical(w$counter$n, 2L)
  writeLines("not a geopackage", file.path(w$dir, "studyAreaPartition.gpkg"))
  expect_no_error(suppressMessages(studyAreaPartition(w$dir)))
  expect_identical(w$counter$n, 3L)
  expect_identical(suppressMessages(studyAreaPartition(w$dir))$tiles$group, c("A", "B"))
  expect_identical(w$counter$n, 3L)
})
