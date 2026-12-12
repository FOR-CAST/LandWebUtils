## ---- build_studyarea_partition(): coverage, tenures, units --------------------------------------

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
  ## set RegionOne's tenure T1 lies mostly in Region One and crosses into Region Two
  p <- fixture_partition()
  expect_true(all(sf::st_covered_by(
    tenure_geom(p, "T1"),
    tile_geom(p, "RegionOne"),
    sparse = FALSE
  )))
  expect_identical(p$out$crosswalk, p$inputs$crosswalk)
})

test_that("tiles carry their ecoregions, units, compactness and provinces", {
  ## the small pieces merge, smallest first: Region Two's 10 km2 and 145 km2 pieces into T2's
  ## group, then T1 into Region One's land
  tiles <- fixture_partition()$out$tiles
  expect_identical(tiles$group, c("RegionOne", "RegionTwo"))
  expect_identical(tiles$ecoregions, c("Region One, Region Two", "Mixed Grassland, Region Two"))
  expect_identical(tiles$eco_unit, c("Region One", "Region Two"))
  expect_identical(tiles$ecoprovince, c("9.1", "9.1"))
  expect_identical(tiles$units, c(2L, 3L))
  expect_identical(tiles$provinces, c("AB", "AB"))
  expect_identical(tiles$tenured, c(TRUE, TRUE))
  expect_identical(tiles$members, c("T1", "T2"))
  ## RegionOne: Region One (0-20 x 0-20 km) and T1 (10-25 x 5-15 km); its hull cuts two 5 x 5 km
  ## corners off 0-25 x 0-20 km and is buffered by 1 km
  expect_equal(tiles$hull_ratio[1], (475 + 70 + 2 * sqrt(50) + pi) / 450, tolerance = 1e-3)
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
  p <- run_partition(inputs, max_km2 = 1000)
  expect_equal(area_km2(sf::st_union(p$out$tiles)), 200 + 30 + 30, tolerance = 1e-6)
})

test_that("a reversed-ring tenure keeps its full area", {
  ## TR's true outline (10-30 x 0-10 km, less a 2 x 2 km hole) is stored as a hole of the 2 x 2 km
  ## "exterior" ring, the fault in the v10 tenure layer: sf reads its area as -196 km2 and
  ## sf::st_make_valid() drops it. Repaired, its unit is 196 km2 and its tile covers it.
  tr <- sf::st_polygon(list(ring_km(12, 4, 14, 6), ring_km(10, 0, 30, 10)))
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 40, 10)),
    eco = eco_layer(c("E1", "E2"), list(rect_km(0, 0, 20, 10), rect_km(20, 0, 40, 10))),
    tenures = tenure_layer("TR", list(tr)),
    crosswalk = partition_crosswalk("TR", "E1", "E1"),
    districts = district_grid(0, 0, 40, 10, 10)
  )
  p <- run_partition(inputs, max_km2 = 1000)
  prop <- attr(p$out, "proposal")
  expect_equal(prop$area_km2[prop$unit_id == "TR"], 196, tolerance = 5e-3)
  expect_length(tile_at(p, 11, 1), 1L)
  expect_identical(tile_at(p, 11, 1), tile_at(p, 29, 9))
  ## the hole, untenured land of E1 enclosed by TR, is in exactly one tile
  expect_length(tile_at(p, 13, 5), 1L)
})

test_that("a disjoint ecoregion's pieces are all assigned, and an isolated small one is reported", {
  ## Z is a 20 x 10 km block plus a 2 km2 island 10 km away
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 20, 10), rect_km(30, 0, 32, 1), rect_km(0, 30, 10, 40)),
    eco = eco_layer(
      c("Z", "Z", "Q"),
      list(rect_km(0, 0, 20, 10), rect_km(30, 0, 32, 1), rect_km(0, 30, 10, 40))
    ),
    tenures = tenure_layer("TQ", list(rect_km(0, 30, 5, 35))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 40, 40, 5)
  )
  p <- run_partition(inputs, small_km2 = 50, max_km2 = 1000)
  expect_equal(area_km2(p$out$tiles[p$out$tiles$eco_unit == "Z", ]), 202, tolerance = 1e-6)
  expect_true(any(grepl("Z_AB_2 .* left alone: no neighbour", attr(p$out, "log"))))
})

test_that("units meeting only at a corner are not neighbours", {
  ## A and B meet at one corner; C shares an edge with each, so the grid's diagonal cells stay apart
  u <- terra::vect(sfc_km(rect_km(0, 0, 5, 5), rect_km(5, 5, 10, 10), rect_km(5, 0, 10, 5)))
  expect_equal(.unitAdjacency(u), list(3L, 3L, c(1L, 2L)))
})

test_that("an area in longitude/latitude is an error", {
  ## buffers, the grid and the compactness ratio are in CRS units, taken as metres
  inputs <- row_inputs()
  inputs$area <- sf::st_transform(inputs$area, 4326)
  expect_error(run_partition(inputs), "`area` is in longitude/latitude")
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

test_that("untenured land is cut into pieces at province borders", {
  ## Eco East spans AB (x 0-20 km) and SK (x 20-35 km); its last 5 km lie in no province
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 40, 10), rect_km(0, 50, 10, 60)),
    eco = eco_layer(c("Eco East", "Q"), list(rect_km(0, 0, 40, 10), rect_km(0, 50, 10, 60))),
    tenures = tenure_layer("TQ", list(rect_km(0, 50, 10, 60))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 40, 60, 10),
    provinces = jurisdiction_layer(
      c("AB", "SK"),
      list(rect_km(-10, -10, 20, 70), rect_km(20, -10, 35, 70))
    )
  )
  p <- run_partition(inputs, max_km2 = 1000)
  prop <- attr(p$out, "proposal")
  e <- prop[prop$ecoregion == "Eco East", ]
  e <- e[order(e$unit_id), ]
  expect_identical(e$unit_id, c("EcoEast_AB_1", "EcoEast_NA_1", "EcoEast_SK_1"))
  expect_identical(e$province, c("AB", NA, "SK"))
  expect_equal(e$area_km2, c(200, 50, 150), tolerance = 5e-3)
  msgs <- character()
  withCallingHandlers(
    do.call(
      build_studyarea_partition,
      c(
        inputs[c("area", "eco", "tenures", "crosswalk", "districts", "provinces")],
        list(
          ecoprovinces = province_layer("9.1", list(rect_km(-100, -100, 200, 200))),
          hull_buffer_m = 1000
        )
      )
    ),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("km2 of untenured land lies in no province", msgs)))
})

test_that("a piece under sliver_km2 joins the unit nearest its centroid", {
  ## S (1 x 0.5 km, 0.5 km2) lies in a notch of B; its centroid is 0.25 km from B, 0.5 km from A
  b <- sf::st_difference(rect_km(10, 0, 20, 10), rect_km(10, 0, 11, 0.5))
  geoms <- list(rect_km(0, 0, 10, 10), rect_km(10, 0, 11, 0.5), b, rect_km(0, 50, 10, 60))
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 20, 10), rect_km(0, 50, 10, 60)),
    eco = eco_layer(c("A", "S", "B", "Q"), geoms),
    tenures = tenure_layer("TQ", list(rect_km(0, 50, 10, 60))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 20, 60, 10)
  )
  ## max_km2 = 150 keeps A and B apart
  p <- run_partition(inputs, max_km2 = 150)
  prop <- attr(p$out, "proposal")
  expect_false("S" %in% prop$ecoregion)
  expect_identical(tile_at(p, 10.5, 0.25), tile_at(p, 15, 5))
  expect_false(identical(tile_at(p, 10.5, 0.25), tile_at(p, 5, 5)))
})

test_that("unit ids are readable, numbered by descending area, and the result is reproducible", {
  ## tenure T of set BigLakePlain cuts Big Lake Plain in two: 120 km2 west, 100 km2 east
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 30, 10)),
    eco = eco_layer("Big Lake Plain", list(rect_km(0, 0, 30, 10))),
    tenures = tenure_layer("T", list(rect_km(12, 0, 20, 10))),
    crosswalk = partition_crosswalk("T", "BigLakePlain", "Big Lake Plain"),
    districts = district_grid(0, 0, 30, 10, 5)
  )
  p1 <- run_partition(inputs, max_km2 = 1000)
  p2 <- run_partition(inputs, max_km2 = 1000)
  prop <- attr(p1$out, "proposal")
  expect_named(
    prop,
    c(
      "unit_id",
      "group",
      "unit_type",
      "ecoregion",
      "ecozone",
      "province",
      "area_km2",
      "point_x",
      "point_y"
    )
  )
  prop <- prop[order(-prop$area_km2), ]
  expect_identical(prop$unit_id, c("BigLakePlain_AB_1", "BigLakePlain_AB_2", "T"))
  expect_identical(prop$unit_type, c("piece", "piece", "tenure"))
  expect_identical(prop$ecozone, c("9", "9", "9"))
  ## each unit's point lies inside it: west of T, east of T, in T
  x <- (prop$point_x - part_origin[1]) / 1000
  expect_true(x[1] > 0 && x[1] < 12 && x[2] > 20 && x[2] < 30 && x[3] > 12 && x[3] < 20)
  expect_identical(attr(p1$out, "proposal"), attr(p2$out, "proposal"))
  expect_identical(sf::st_drop_geometry(p1$out$tiles), sf::st_drop_geometry(p2$out$tiles))
})

test_that("group names follow the ecoregion token, province and position", {
  ## Aspen Parkland: one group in AB, two in SK (north and south); Selwyn Lake Upland: three in MB;
  ## Hay River Lowland: a kept tenure-set name and one other group; Kazan River Upland: one group
  g <- data.frame(
    kept = c(NA, NA, NA, NA, NA, NA, "HayRiverLowland", NA, NA),
    token = c(
      "AspenParkland",
      "AspenParkland",
      "AspenParkland",
      "SelwynLakeUpland",
      "SelwynLakeUpland",
      "SelwynLakeUpland",
      "HayRiverLowland",
      "HayRiverLowland",
      "KazanRiverUpland"
    ),
    province = c("AB", "SK", "SK", "MB", "MB", "MB", "AB", "NT", "MB"),
    x = c(0, 0, 10, 0, 0, 0, 0, 0, 0),
    y = c(0, -50, 100, 0, 0, 0, 0, 0, 0),
    area = c(1, 1, 1, 3, 1, 2, 1, 1, 1),
    stringsAsFactors = FALSE
  )
  expect_identical(
    .nameGroups(g),
    c(
      "AspenParklandAB",
      "AspenParklandSKS",
      "AspenParklandSKN",
      "SelwynLakeUplandMB1",
      "SelwynLakeUplandMB3",
      "SelwynLakeUplandMB2",
      "HayRiverLowland",
      "HayRiverLowlandNT",
      "KazanRiverUpland"
    )
  )
  ## two groups side by side are east and west
  g2 <- data.frame(
    kept = NA,
    token = "E",
    province = "AB",
    x = c(0, 60),
    y = c(5, 0),
    area = 1,
    stringsAsFactors = FALSE
  )
  expect_identical(.nameGroups(g2), c("EABW", "EABE"))
})

test_that("a group of several ecoregions is named after those holding a fifth of its land", {
  expect_identical(
    .regionName(c("Peace Lowland" = 60, "Wabasca Lowland" = 40)),
    "PeaceWabascaLowland"
  )
  expect_identical(
    .regionName(c("Selwyn Lake Upland" = 70, "Kazan River Upland" = 30)),
    "SelwynLakeKazanRiverUpland"
  )
  ## a name that is the shared tail of another is the general one
  expect_identical(
    .regionName(c("Hudson Bay Lowland" = 60, "Coastal Hudson Bay Lowland" = 40)),
    "HudsonBayLowland"
  )
  ## leading words that are only directions are dropped when the rest is shared
  expect_identical(
    .regionName(c("Eastern Continental Ranges" = 55, "Western Continental Ranges" = 45)),
    "ContinentalRanges"
  )
  expect_identical(
    .regionName(c("Aspen Parkland" = 60, "Boreal Transition" = 40)),
    "AspenParklandBorealTransition"
  )
  ## an ecoregion under a fifth of the land is not named; one ecoregion keeps its token
  expect_identical(.regionName(c("Aspen Parkland" = 85, "Boreal Transition" = 15)), "AspenParkland")
  expect_identical(.regionName(c("Mid-Boreal Uplands" = 1)), "MidBorealUplands")
  ## at most three, largest first; over 40 characters, the smallest named is dropped
  expect_identical(.regionName(c(D = 20, B = 26, A = 30, C = 24)), "ABC")
  expect_identical(
    .regionName(c(
      "Eastern Continental Ranges" = 40,
      "Western Continental Ranges" = 35,
      "Northern Continental Divide" = 25
    )),
    "ContinentalRanges"
  )
})

test_that("a tenure set's group keeps its name only while the name describes its regions", {
  ## set PeaceLowland covers Peace Lowland (200 km2); Wabasca Lowland's land joins it
  run <- function(x1) {
    geoms <- list(rect_km(0, 0, 20, 10), rect_km(20, 0, x1, 10))
    inputs <- list(
      area = sfc_km(geoms),
      eco = eco_layer(c("Peace Lowland", "Wabasca Lowland"), geoms),
      tenures = tenure_layer("TP", list(rect_km(0, 0, 20, 10))),
      crosswalk = partition_crosswalk("TP", "PeaceLowland", "Peace Lowland"),
      districts = district_grid(0, 0, 40, 10, 5)
    )
    run_partition(inputs, max_km2 = 1000)$out$tiles$group
  }
  ## Wabasca Lowland a third of the group's land, then a sixth
  expect_identical(run(30), "PeaceWabascaLowland")
  expect_identical(run(24), "PeaceLowland")
})

test_that("the compactness ratio is the buffered convex hull's area over the land's", {
  ## a 10 x 10 km square buffered by 1 km: 100 + 4 * 10 * 1 + pi km2
  sq <- rbind(c(0, 0), c(1e4, 0), c(1e4, 1e4), c(0, 1e4))
  expect_equal(.hullRatio(sq, 100, 1000), (100 + 40 + pi) / 100)
})

## ---- build_studyarea_partition(): splits ---------------------------------------------------------

test_that("a piece over max_km2 splits along ecodistrict lines into contiguous parts", {
  ## X is 30 x 10 km (300 km2) in 5 km ecodistricts, with a 40 km2 tenure set; its 260 km2 piece is
  ## over max_km2 = 120, so it splits in three
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 30, 10)),
    eco = eco_layer("X", list(rect_km(0, 0, 30, 10))),
    tenures = tenure_layer("TX", list(rect_km(0, 0, 10, 4))),
    crosswalk = partition_crosswalk("TX", "X", "X"),
    districts = district_grid(0, 0, 30, 10, 5)
  )
  p <- run_partition(inputs, small_km2 = 0, max_km2 = 120)
  prop <- attr(p$out, "proposal")
  expect_setequal(prop$unit_id[prop$unit_type == "part"], c("X_AB_1_1", "X_AB_1_2", "X_AB_1_3"))
  parts <- p$out$tiles[p$out$tiles$group %in% prop$group[prop$unit_type == "part"], ]
  expect_length(parts$group, 3L)
  expect_true(all(parts$area_km2 <= 120))
  multi <- sf::st_cast(parts, "MULTIPOLYGON")
  expect_true(all(lengths(sf::st_geometry(multi)) == 1L))
})

test_that("a unit over max_unit_km2 is cut on the grid before splitting", {
  ## W (20 x 10 km) lies in one ecodistrict, so it can split only along the 5 km grid
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 20, 10), rect_km(0, 30, 10, 40)),
    eco = eco_layer(c("W", "Q"), list(rect_km(0, 0, 20, 10), rect_km(0, 30, 10, 40))),
    tenures = tenure_layer("TQ", list(rect_km(0, 30, 5, 35))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = sf::st_sf(ECODISTRIC = 1L, geometry = sfc_km(rect_km(0, 0, 50, 50)))
  )
  tiles <- run_partition(
    inputs,
    small_km2 = 0,
    max_km2 = 120,
    max_unit_km2 = 50,
    grid_m = 5000
  )$out$tiles
  w <- tiles$area_km2[tiles$eco_unit == "W"]
  expect_length(w, 2L)
  expect_true(all(w < 120))
})

test_that("a piece whose buffered hull is too large for its land splits into compact parts", {
  ## L is two 40 x 4 km arms meeting at a corner: buffered hull / land 3.6, over 2.5. Along its 2 km
  ## ecodistricts it splits into two parts within the limit, which are not merged back.
  l <- sf::st_union(rect_km(0, 0, 40, 4), rect_km(0, 4, 4, 40))
  inputs <- list(
    area = sfc_km(l, rect_km(60, 60, 70, 70)),
    eco = eco_layer(c("L", "Q"), list(l, rect_km(60, 60, 70, 70))),
    tenures = tenure_layer("TQ", list(rect_km(60, 60, 70, 70))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 70, 70, 2)
  )
  p <- run_partition(inputs, small_km2 = 0, max_km2 = 1000)
  prop <- attr(p$out, "proposal")
  parts <- prop[prop$ecoregion == "L", ]
  expect_setequal(parts$unit_id, c("L_AB_1_1", "L_AB_1_2"))
  expect_true(all(parts$unit_type == "part"))
  expect_length(unique(parts$group), 2L)
  lt <- p$out$tiles[p$out$tiles$group %in% parts$group, ]
  expect_true(all(lt$hull_ratio <= 2.5))
  expect_true(all(lengths(sf::st_geometry(sf::st_cast(lt, "MULTIPOLYGON"))) == 1L))
  expect_true(any(grepl("^split L_AB_1 .* into 2 parts", attr(p$out, "log"))))
})

test_that("a tenure set over the limits splits into groups of whole tenures", {
  ## set G is T1 and T2, 50 km apart: buffered hull / land 4.3; each tenure alone is 1.4. Neither
  ## part holds the whole set, so neither keeps its name: both are E in AB, told apart by position.
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 10, 10), rect_km(60, 0, 70, 10)),
    eco = eco_layer("E", list(rect_km(0, 0, 70, 10))),
    tenures = tenure_layer(c("T1", "T2"), list(rect_km(0, 0, 10, 10), rect_km(60, 0, 70, 10))),
    crosswalk = partition_crosswalk(c("T1", "T2"), c("G", "G"), c("E", "E")),
    districts = district_grid(0, 0, 70, 10, 5)
  )
  p <- run_partition(inputs, small_km2 = 0, max_km2 = 1000)
  expect_identical(c(tile_at(p, 5, 5), tile_at(p, 65, 5)), c("EABW", "EABE"))
  expect_true(sf::st_covered_by(tenure_geom(p, "T1"), tile_geom(p, "EABW"), sparse = FALSE)[1, 1])
  expect_true(sf::st_covered_by(tenure_geom(p, "T2"), tile_geom(p, "EABE"), sparse = FALSE)[1, 1])
  expect_true(any(grepl("^split G .* into 2 parts", attr(p$out, "log"))))
})

test_that("a tenure over the limits is never cut; its group is named in attr(, \"over_limits\")", {
  ## G's one tenure is 150 km2, over max_km2 = 120
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 20, 10)),
    eco = eco_layer("G", list(rect_km(0, 0, 20, 10))),
    tenures = tenure_layer("TG", list(rect_km(0, 0, 15, 10))),
    crosswalk = partition_crosswalk("TG", "G", "G"),
    districts = district_grid(0, 0, 20, 10, 5)
  )
  p <- run_partition(inputs, small_km2 = 0, max_km2 = 120)
  expect_identical(attr(p$out, "over_limits"), "G")
  expect_true(sf::st_covered_by(tenure_geom(p, "TG"), tile_geom(p, "G"), sparse = FALSE)[1, 1])
})

test_that("a tenure the crosswalk dropped is never cut, even across a split", {
  ## D (6 x 5 km) is in no crosswalk group. It crosses the 5 km ecodistrict lines in X, whose
  ## untenured land (230 km2) is over max_km2 = 130 and splits in two.
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 30, 10)),
    eco = eco_layer("X", list(rect_km(0, 0, 30, 10))),
    tenures = tenure_layer(c("TX", "D"), list(rect_km(0, 0, 10, 4), rect_km(17, 3, 23, 8))),
    crosswalk = partition_crosswalk("TX", "X", "X"),
    districts = district_grid(0, 0, 30, 10, 5)
  )
  p <- run_partition(inputs, small_km2 = 0, max_km2 = 130)
  expect_true(any(grepl("^split X_AB_1 ", attr(p$out, "log"))))
  expect_true(any(sf::st_covered_by(tenure_geom(p, "D"), p$out$tiles, sparse = FALSE)))
})

test_that("a tenure the crosswalk dropped goes whole to the tenure set it overlaps", {
  ## D overlaps tenure T (set E1) by 3 x 4 km and reaches 5 km into E2
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 40, 10)),
    eco = eco_layer(c("E1", "E2"), list(rect_km(0, 0, 20, 10), rect_km(20, 0, 40, 10))),
    tenures = tenure_layer(c("T", "D"), list(rect_km(5, 2, 15, 8), rect_km(12, 3, 25, 7))),
    crosswalk = partition_crosswalk("T", "E1", "E1"),
    districts = district_grid(0, 0, 40, 10, 5)
  )
  p <- run_partition(inputs, max_km2 = 1000)
  g <- tile_at(p, 10, 5)
  expect_true(sf::st_covered_by(tenure_geom(p, "D"), tile_geom(p, g), sparse = FALSE)[1, 1])
  expect_identical(attr(p$out, "dropped_members")$tile, g)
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

## ---- build_studyarea_partition(): merges ---------------------------------------------------------

test_that("groups join only ecoregions of one ecozone or an allowed pair", {
  ## with no pairs, Aspen Parkland (ecozone 10), the smallest, cannot join Boreal Transition (9),
  ## which joins Mid-Boreal Uplands (9) instead
  none <- data.frame(ecoregion_a = character(0), ecoregion_b = character(0))
  q <- run_partition(row_inputs(), pairs = none, small_km2 = 150, max_km2 = 1000)
  expect_identical(tile_at(q, 15, 5), tile_at(q, 25, 5))
  expect_false(identical(tile_at(q, 5, 5), tile_at(q, 15, 5)))
  expect_true(any(grepl("AspenParkland_AB_1 .* left alone: no compatible", attr(q$out, "log"))))
  ## the default pairs allow Aspen Parkland with Boreal Transition
  p <- run_partition(row_inputs(), small_km2 = 150, max_km2 = 1000)
  expect_identical(tile_at(p, 5, 5), tile_at(p, 15, 5))
})

test_that("a merge is judged on the two groups' dominant ecoregions", {
  ## Boreal Transition (9.2, 50 km2) joins Aspen Parkland (10.2, 200 km2) first, by the pair; Lake
  ## Plain (10.1, 100 km2) then joins them, as their dominant ecoregion is Aspen Parkland's ecozone,
  ## though Lake Plain and Boreal Transition are neither one ecozone nor a pair
  geoms <- list(
    rect_km(0, 0, 20, 10),
    rect_km(20, 0, 25, 10),
    rect_km(25, 0, 35, 10),
    rect_km(0, 50, 10, 60)
  )
  inputs <- list(
    area = sfc_km(geoms),
    eco = eco_layer(c("Aspen Parkland", "Boreal Transition", "Lake Plain", "Q"), geoms),
    tenures = tenure_layer("TQ", list(rect_km(0, 50, 10, 60))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 35, 60, 5),
    ecoprovinces = province_layer(c("10.2", "9.2", "10.1", "6.1"), geoms)
  )
  p <- run_partition(inputs, small_km2 = 150, max_km2 = 1000)
  expect_identical(c(tile_at(p, 22, 5), tile_at(p, 30, 5)), rep(tile_at(p, 10, 5), 2))
})

test_that("two thin parallel strips merge for compactness, two compact groups do not", {
  ## each 40 x 1 km strip's buffered hull / land is 3.1, over max_hull_ratio; together 2.1.
  ## Neither is under small_km2.
  strips <- list(rect_km(0, 0, 40, 1), rect_km(0, 1, 40, 2))
  geoms <- c(strips, list(rect_km(0, 50, 10, 60)))
  inputs <- list(
    area = sfc_km(geoms),
    eco = eco_layer(c("Eastern Ranges", "Western Ranges", "Q"), geoms),
    tenures = tenure_layer("TQ", list(rect_km(0, 50, 10, 60))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 40, 60, 10),
    ecoprovinces = province_layer(c("14.4", "14.4", "6.1"), geoms)
  )
  p <- run_partition(inputs, small_km2 = 10, max_km2 = 1000)
  expect_identical(tile_at(p, 20, 0.5), tile_at(p, 20, 1.5))
  expect_true(any(grepl("^merge \\(more compact\\)", attr(p$out, "log"))))
  ## not when the merged group would be over max_km2
  q <- run_partition(inputs, small_km2 = 10, max_km2 = 60)
  expect_false(identical(tile_at(q, 20, 0.5), tile_at(q, 20, 1.5)))
  ## two 10 x 10 km squares (1.43 each, 1.32 together) are each within max_hull_ratio: not merged
  squares <- list(rect_km(0, 0, 10, 10), rect_km(10, 0, 20, 10))
  inputs$area <- sfc_km(c(squares, list(rect_km(0, 50, 10, 60))))
  inputs$eco <- eco_layer(c("Eastern Ranges", "Western Ranges", "Q"), c(squares, geoms[3]))
  inputs$ecoprovinces <- province_layer(c("14.4", "14.4", "6.1"), c(squares, geoms[3]))
  r <- run_partition(inputs, small_km2 = 10, max_km2 = 1000)
  expect_false(identical(tile_at(r, 5, 5), tile_at(r, 15, 5)))
})

test_that("the globally smallest group that can merge merges first", {
  ## three 40 km strips, 0.9, 1 and 1.2 km wide, all over max_hull_ratio. By the lowest merged
  ## ratio the 1 and 1.2 km strips would merge first; the 0.9 km strip is smallest, so it merges
  ## with the 1 km strip, and max_km2 = 100 keeps the third apart.
  strips <- list(rect_km(0, 0, 40, 0.9), rect_km(0, 0.9, 40, 1.9), rect_km(0, 1.9, 40, 3.1))
  geoms <- c(strips, list(rect_km(0, 50, 10, 60)))
  inputs <- list(
    area = sfc_km(geoms),
    eco = eco_layer(c("S1", "S2", "S3", "Q"), geoms),
    tenures = tenure_layer("TQ", list(rect_km(0, 50, 10, 60))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 40, 60, 10)
  )
  p <- run_partition(inputs, small_km2 = 10, max_km2 = 100)
  expect_identical(tile_at(p, 20, 0.5), tile_at(p, 20, 1.5))
  expect_false(identical(tile_at(p, 20, 1.5), tile_at(p, 20, 2.5)))
})

test_that("a fragment with no compatible neighbour joins the group sharing most border", {
  ## P (20 km2, ecozone 5) shares 14 km of border with Q (9), a U around it, and 4 km with the strip
  ## R (6), whose centroid is nearer; no merge is compatible
  q <- Reduce(
    sf::st_union,
    list(rect_km(0, 0, 20, 10), rect_km(20, 0, 25, 2), rect_km(20, 6, 25, 10))
  )
  geoms <- list(q, rect_km(20, 2, 25, 6), rect_km(25, 0, 28, 10))
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 28, 10)),
    eco = eco_layer(c("Q", "P", "R"), geoms),
    tenures = tenure_layer("TQ", list(rect_km(0, 0, 5, 5))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 30, 10, 5),
    ecoprovinces = province_layer(c("9.1", "5.1", "6.1"), geoms)
  )
  p <- run_partition(inputs, small_km2 = 25, max_km2 = 1000, min_km2 = 25)
  expect_identical(tile_at(p, 22.5, 4), tile_at(p, 10, 5))
  expect_false(identical(tile_at(p, 22.5, 4), tile_at(p, 26.5, 5)))
  expect_true(any(grepl("^merge \\(fallback, most border\\): P_AB_1", attr(p$out, "log"))))
  ## without the fallback (min_km2 = 0) P stays alone
  r <- run_partition(inputs, small_km2 = 25, max_km2 = 1000)
  expect_false(identical(tile_at(r, 22.5, 4), tile_at(r, 10, 5)))
})

test_that("a fragment with no neighbour at all joins the nearest group", {
  ## a 2 km2 island of Aspen Parkland lies 10 km from Mid-Boreal Uplands' block and 20 km from Aspen
  ## Parkland's own; neither block is under min_km2
  geoms <- list(
    rect_km(0, 0, 10, 10),
    rect_km(10, 0, 20, 10),
    rect_km(30, 0, 32, 1),
    rect_km(0, 30, 10, 40)
  )
  inputs <- list(
    area = sfc_km(geoms),
    eco = eco_layer(c("Aspen Parkland", "Mid-Boreal Uplands", "Aspen Parkland", "Q"), geoms),
    tenures = tenure_layer("TQ", list(rect_km(0, 30, 10, 40))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 40, 40, 5),
    ecoprovinces = province_layer(c("10.2", "9.2", "10.2", "6.1"), geoms)
  )
  p <- run_partition(inputs, small_km2 = 150, max_km2 = 1000, min_km2 = 50)
  expect_identical(tile_at(p, 31, 0.5), tile_at(p, 15, 5))
  expect_false(identical(tile_at(p, 31, 0.5), tile_at(p, 5, 5)))
  expect_true(any(grepl("^merge \\(fallback, nearest\\): AspenParkland_AB_2", attr(p$out, "log"))))
})

test_that("the default limits keep a compact 160,000 km2 ecoregion whole with its tenure set", {
  ## X is 400 x 400 km in 100 km ecodistricts, with a 2,500 km2 tenure set in one corner
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 400, 400)),
    eco = eco_layer("X", list(rect_km(0, 0, 400, 400))),
    tenures = tenure_layer("TX", list(rect_km(0, 0, 50, 50))),
    crosswalk = partition_crosswalk("TX", "X", "X"),
    districts = district_grid(0, 0, 400, 400, 100),
    provinces = jurisdiction_layer("AB", list(rect_km(-10, -10, 410, 410)))
  )
  p <- run_partition(inputs, hull_buffer_m = 20000)
  expect_identical(p$out$tiles$group, "X")
  expect_gt(p$out$tiles$area_km2, 120000)
  expect_identical(attr(p$out, "over_limits"), character(0))
})

## ---- build_studyarea_partition(): the groups table ----------------------------------------------

test_that("a groups table replaces the proposal", {
  inputs <- row_inputs()
  p <- run_partition(inputs, small_km2 = 150, max_km2 = 1000)
  prop <- attr(p$out, "proposal")
  tab <- prop[, c("unit_id", "group")]
  tab$group[tab$unit_id %in% c("BorealTransition_AB_1", "MidBorealUplands_AB_1")] <- "Boreal"
  tab$group[tab$unit_id == "AspenParkland_AB_1"] <- "Parkland"
  expect_no_warning(q <- run_partition(inputs, groups = tab, small_km2 = 150, max_km2 = 1000))
  expect_identical(q$out$tiles$group, c("Boreal", "Parkland", "Q"))
  expect_identical(c(tile_at(q, 15, 5), tile_at(q, 25, 5)), c("Boreal", "Boreal"))
  ## the proposal is returned as before
  expect_identical(attr(q$out, "proposal"), prop)
  ## a CSV file of the table gives the same tiles
  f <- withr::local_tempfile(fileext = ".csv")
  utils::write.csv(tab, f, row.names = FALSE)
  r <- run_partition(inputs, groups = f, small_km2 = 150, max_km2 = 1000)
  expect_identical(sf::st_drop_geometry(r$out$tiles), sf::st_drop_geometry(q$out$tiles))
})

test_that("a groups table whose units changed under it is an error", {
  ## Big Lake Plain's two pieces swap rank when the eastern one grows from 100 to 140 km2, so the
  ## ids BigLakePlain_AB_1 and _AB_2 name each other's land
  run <- function(x1, ...) {
    inputs <- list(
      area = sfc_km(rect_km(0, 0, x1, 10)),
      eco = eco_layer("Big Lake Plain", list(rect_km(0, 0, 40, 10))),
      tenures = tenure_layer("T", list(rect_km(12, 0, 20, 10))),
      crosswalk = partition_crosswalk("T", "BigLakePlain", "Big Lake Plain"),
      districts = district_grid(0, 0, 40, 10, 5)
    )
    run_partition(inputs, small_km2 = 0, max_km2 = 1000, ...)
  }
  tab <- attr(run(30)$out, "proposal")
  tab$group <- c("Middle", "West", "East")[match(
    tab$unit_id,
    c("T", "BigLakePlain_AB_1", "BigLakePlain_AB_2")
  )]
  expect_no_error(run(30, groups = tab))
  expect_error(run(34, groups = tab), "BigLakePlain_AB_1.*BigLakePlain_AB_2")
  ## a table with ids and groups only is not checked
  expect_no_error(run(34, groups = tab[, c("unit_id", "group")]))
})

test_that("a groups table row of a small piece that moved is an error, though its area matches", {
  ## Big Lake Plain is a block and two islands of 1.6 and 1.5 km2, BigLakePlain_AB_2 and _AB_3 by
  ## area. When the first shrinks to 1.4 km2 they swap ids. Each row's area is still within 1 km2
  ## of its unit's, but its point now lies in the other island.
  run <- function(w, ...) {
    inputs <- list(
      area = sfc_km(rect_km(0, 0, 20, 10), rect_km(30, 0, 30 + w, 1), rect_km(40, 0, 41.5, 1)),
      eco = eco_layer("Big Lake Plain", list(rect_km(0, 0, 50, 10))),
      tenures = tenure_layer("T", list(rect_km(0, 0, 5, 10))),
      crosswalk = partition_crosswalk("T", "BigLakePlain", "Big Lake Plain"),
      districts = district_grid(0, 0, 50, 10, 5)
    )
    run_partition(inputs, small_km2 = 0, max_km2 = 1000, max_hull_ratio = 100, ...)
  }
  tab <- attr(run(1.6)$out, "proposal")
  islands <- match(c("BigLakePlain_AB_2", "BigLakePlain_AB_3"), tab$unit_id)
  expect_equal(tab$area_km2[islands], c(1.6, 1.5), tolerance = 5e-3)
  tab$group <- paste0("G", seq_len(nrow(tab)))
  expect_no_error(run(1.6, groups = tab))
  expect_error(
    run(1.4, groups = tab),
    "BigLakePlain_AB_2 \\(its point lies .* km outside it\\); BigLakePlain_AB_3 \\(its point"
  )
})

test_that("a groups table group of units that do not touch is warned as not contiguous", {
  ## Z's two pieces (100 km2 each) lie either side of Y, all three in ecozone 9
  geoms <- list(
    rect_km(0, 0, 10, 10),
    rect_km(10, 0, 20, 10),
    rect_km(20, 0, 30, 10),
    rect_km(0, 50, 10, 60)
  )
  inputs <- list(
    area = sfc_km(geoms),
    eco = eco_layer(c("Z", "Y", "Z", "Q"), geoms),
    tenures = tenure_layer("TQ", list(rect_km(0, 50, 5, 60))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 30, 60, 5),
    ecoprovinces = province_layer(c("9.2", "9.2", "9.2", "6.1"), geoms)
  )
  prop <- attr(run_partition(inputs, small_km2 = 0, max_km2 = 1000)$out, "proposal")
  tab <- prop[, c("unit_id", "group")]
  tab$group[tab$unit_id %in% c("Z_AB_1", "Z_AB_2")] <- "Z"
  tab$group[tab$unit_id == "Y_AB_1"] <- "Y"
  expect_warning(
    run_partition(inputs, groups = tab, small_km2 = 0, max_km2 = 1000, min_km2 = 50),
    "break the rules: Z: not contiguous \\(2 pieces\\)$"
  )
  ## pieces under min_km2 are fragments, which may lie apart
  expect_no_warning(run_partition(
    inputs,
    groups = tab,
    small_km2 = 0,
    max_km2 = 1000,
    min_km2 = 150
  ))
})

test_that("a groups table with unknown, missing or repeated units is an error", {
  inputs <- row_inputs()
  prop <- attr(run_partition(inputs, small_km2 = 150, max_km2 = 1000)$out, "proposal")
  tab <- prop[, c("unit_id", "group")]
  extra <- rbind(tab, data.frame(unit_id = "Nowhere_AB_9", group = "Q"))
  expect_error(run_partition(inputs, groups = extra), "unknown unit.*Nowhere_AB_9")
  expect_error(
    run_partition(inputs, groups = tab[tab$unit_id != "AspenParkland_AB_1", ]),
    "missing.*AspenParkland_AB_1"
  )
  expect_error(
    run_partition(inputs, groups = rbind(tab, tab[1, ])),
    paste0("more than once.*", tab$unit_id[1])
  )
  bad <- tab
  bad$group[1] <- "Not a name"
  expect_error(run_partition(inputs, groups = bad), "Not a name")
})

test_that("a groups table that breaks compatibility, contiguity or the limits is warned about", {
  inputs <- row_inputs()
  prop <- attr(run_partition(inputs, small_km2 = 150, max_km2 = 1000)$out, "proposal")
  tab <- prop[, c("unit_id", "group")]
  row <- c("AspenParkland_AB_1", "BorealTransition_AB_1", "MidBorealUplands_AB_1")
  tab$group[tab$unit_id %in% row] <- "Row"
  expect_warning(
    run_partition(inputs, groups = tab, small_km2 = 150, max_km2 = 250),
    "Row: over max_km2"
  )
  ## Aspen Parkland (ecozone 10) in Q's group, whose dominant ecoregion is Q (6), and apart from it
  apart <- prop[, c("unit_id", "group")]
  apart$group[apart$unit_id == "AspenParkland_AB_1"] <- "Q"
  expect_warning(
    run_partition(inputs, groups = apart, small_km2 = 150, max_km2 = 1000),
    "Q: not contiguous.*not compatible with its dominant Q: Aspen Parkland"
  )
})
## ---- studyAreaPartition(): the cache ------------------------------------------------------------

## A stand-in for the builder that counts its calls in `counter$n` and returns two tiles, with the
## attributes the real one sets. It has the real builder's formals, so the cache key sees the same
## parameters.
counting_builder <- function(counter, over_limits = "B", dropped = NULL, crs = part_crs) {
  if (is.null(dropped)) {
    dropped <- data.frame(fma_name = "D1", area_km2 = 12.5, tile = "A", stringsAsFactors = FALSE)
  }
  proposal <- data.frame(
    unit_id = c("t1", "B_AB_1"),
    group = c("A", "B"),
    unit_type = c("tenure", "piece"),
    ecoregion = c("A", "B"),
    ecozone = c("9", NA),
    province = c("AB", NA),
    area_km2 = c(100, 99.5),
    stringsAsFactors = FALSE
  )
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
        units = c(1L, 1L),
        hull_ratio = c(1.5, 2.6),
        provinces = c("AB", ""),
        area_km2 = c(100, 100),
        geometry = sf::st_sfc(rect_km(0, 0, 10, 10), rect_km(10, 0, 20, 10), crs = crs)
      ),
      crosswalk = crosswalk
    )
    attr(out, "proposal") <- proposal
    attr(out, "log") <- c("merge (small): x + y", "B (100 km2) left alone: no neighbour")
    attr(out, "over_limits") <- over_limits
    attr(out, "dropped_members") <- dropped
    out
  }
  formals(f) <- formals(build_studyarea_partition)
  f
}

## Mock everything `studyAreaPartition()` reads or builds, and return the call counter and the
## input files the cache key covers. A cache hit must not read the standalone crosswalk.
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
        ecoprovinces = NULL,
        provinces = NULL
      )
    },
    studyAreaCrosswalk = function(...) stop("a cache hit must not read the standalone crosswalk"),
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
  suppressMessages(studyAreaPartition(w$dir, max_km2 = 50000))
  expect_identical(w$counter$n, 2L)
  suppressMessages(studyAreaPartition(w$dir, max_km2 = 50000, jurisdictions = c("AB", "SK")))
  expect_identical(w$counter$n, 3L)
  suppressMessages(studyAreaPartition(w$dir, max_km2 = 50000, jurisdictions = c("AB", "SK")))
  expect_identical(w$counter$n, 3L)
})

test_that("studyAreaPartition rebuilds when the content of the groups or pairs table changes", {
  w <- mock_partition_world()
  tab <- data.frame(unit_id = c("t1", "B_AB_1"), group = c("A", "B"), area_km2 = c(1, 2))
  suppressMessages(studyAreaPartition(w$dir, groups = tab))
  expect_identical(w$counter$n, 1L)
  ## the same assignment, in another order, without the extra column and from a file: no rebuild
  f <- withr::local_tempfile(fileext = ".csv")
  utils::write.csv(tab[2:1, c("group", "unit_id")], f, row.names = FALSE)
  suppressMessages(studyAreaPartition(w$dir, groups = f))
  expect_identical(w$counter$n, 1L)
  tab$group[2] <- "C"
  suppressMessages(studyAreaPartition(w$dir, groups = tab))
  expect_identical(w$counter$n, 2L)
  pairs <- data.frame(ecoregion_a = "A", ecoregion_b = "B", note = "test")
  suppressMessages(studyAreaPartition(w$dir, groups = tab, pairs = pairs))
  expect_identical(w$counter$n, 3L)
  ## a pair is unordered and its note does not count
  flipped <- data.frame(ecoregion_a = "B", ecoregion_b = "A", note = "other")
  suppressMessages(studyAreaPartition(w$dir, groups = tab, pairs = flipped))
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
  expect_identical(meta$params$max_km2, "250000")
  expect_identical(meta$params$jurisdictions, "AB, BC, MB, NT, SK")
  expect_identical(meta$params$groups, "none")
  expect_identical(nchar(meta$params$pairs), 32L)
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
  expect_identical(attr(hit, "over_limits"), attr(built, "over_limits"))
  expect_identical(attr(hit, "proposal"), attr(built, "proposal"))
  expect_identical(attr(hit, "log"), attr(built, "log"))
  expect_equal(attr(hit, "dropped_members"), attr(built, "dropped_members"))
})

test_that("a cache hit returns the crosswalk stored with the tiles, a rebuild a fresh one", {
  w <- mock_partition_world()
  ## the crosswalk is built from the input files: here its `name_short` is the first file's text
  testthat::local_mocked_bindings(.partitionInputs = function(...) {
    cw <- partition_crosswalk("t1", "A", "A")
    cw$name_short <- readLines(w$files[[1]])
    list(
      area = NULL,
      eco = NULL,
      tenures = NULL,
      crosswalk = cw,
      districts = NULL,
      ecoprovinces = NULL,
      provinces = NULL
    )
  })
  built <- suppressMessages(studyAreaPartition(w$dir))
  expect_identical(built$crosswalk$name_short, "one")
  ## the standalone crosswalk, rebuilt since by another caller, is another crosswalk
  testthat::local_mocked_bindings(studyAreaCrosswalk = function(...) {
    cw <- partition_crosswalk("t1", "A", "A")
    cw$name_short <- "rebuilt since"
    cw
  })
  hit <- suppressMessages(studyAreaPartition(w$dir))
  expect_identical(w$counter$n, 1L)
  expect_equal(hit$crosswalk, built$crosswalk, ignore_attr = TRUE)
  ## an input file changes: the key changes, and the rebuild uses the crosswalk built from it
  writeLines("one, edited", w$files[[1]])
  rebuilt <- suppressMessages(studyAreaPartition(w$dir))
  expect_identical(w$counter$n, 2L)
  expect_identical(rebuilt$crosswalk$name_short, "one, edited")
  hit <- suppressMessages(studyAreaPartition(w$dir))
  expect_identical(w$counter$n, 2L)
  expect_identical(hit$crosswalk$name_short, "one, edited")
})

test_that("a cache hit restores an empty over_limits and no dropped members", {
  w <- mock_partition_world()
  testthat::local_mocked_bindings(
    build_studyarea_partition = counting_builder(
      w$counter,
      over_limits = character(0),
      dropped = data.frame(fma_name = character(0), area_km2 = numeric(0), tile = character(0))
    )
  )
  suppressMessages(studyAreaPartition(w$dir))
  hit <- suppressMessages(studyAreaPartition(w$dir))
  expect_identical(attr(hit, "over_limits"), character(0))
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

test_that("studyAreaPartition stops on a longitude/latitude targetCRS before building", {
  w <- mock_partition_world()
  expect_error(studyAreaPartition(w$dir, 4326), "`targetCRS` is in longitude/latitude")
  expect_identical(w$counter$n, 0L)
  expect_false(file.exists(file.path(w$dir, "studyAreaPartition.gpkg")))
})

test_that("studyAreaPartition rejects a parameter the builder does not have", {
  w <- mock_partition_world()
  expect_error(studyAreaPartition(w$dir, maxx_km2 = 1), "maxx_km2")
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
    studyAreaCrosswalk = function(..., cache = TRUE) {
      cached <<- cache
      cw <- partition_crosswalk(c("T1", "T2"), c("E", "E"), c("E", "E"))
      cw$province <- c("AB", "ON")
      cw
    }
  )
  cached <- NA
  inp <- .partitionInputs(tempdir(), 3400, c("AB", "SK"))
  ## the crosswalk is built afresh, not read from its own cache, which checks only its columns
  expect_false(cached)
  expect_named(
    inp,
    c("area", "eco", "tenures", "crosswalk", "districts", "ecoprovinces", "provinces"),
    ignore.order = TRUE
  )
  expect_identical(inp$crosswalk$fma_name, "T1")
  expect_identical(inp$tenures$FMA_NAME, "T1")
  ## only the AB half of the area is left
  expect_equal(area_km2(inp$area), 200, tolerance = 1e-3)
  expect_identical(inp$ecoprovinces$ECOPROVINC, "P1")
  expect_identical(inp$provinces$Name, "AB")
})

test_that("the cache key lists every file the partition's input readers read", {
  ## each download unpacks to shapefiles in the directory its reader chose, so the test sees where
  ## the readers look; the CanVec archive also holds a layer the partition does not read
  dest <- withr::local_tempdir()
  canvec <- function() {
    sf::st_sf(
      juri_en = "Alberta",
      ctry_en = "Canada",
      juri = 96L,
      geometry = sfc_km(rect_km(-5, -5, 25, 15))
    )
  }
  layers <- list(
    landweb_ltfc_v10 = sf::st_sf(LTFC10 = 100, geometry = sfc_km(rect_km(0, 0, 10, 10))),
    landweb_ltfc_v8c = sf::st_sf(LTHFC = 100, geometry = sfc_km(rect_km(0, 0, 20, 10))),
    FMAs = tenure_layer("T1", list(rect_km(1, 1, 5, 5))),
    ecoregions = eco_layer("E", list(rect_km(0, 0, 20, 10))),
    ecoprovinces = province_layer("9.1", list(rect_km(0, 0, 20, 10))),
    ecodistricts = district_grid(0, 0, 20, 10, 10),
    geo_political_region_2 = canvec(),
    geo_political_region_1 = canvec()
  )
  archives <- list(
    landweb_ltfc_v10.zip = "landweb_ltfc_v10",
    landweb_ltfc_v8c.zip = "landweb_ltfc_v8c",
    ecoregion_shp.zip = "ecoregions",
    ecoprovince_shp.zip = "ecoprovinces",
    ecodistrict_shp.zip = "ecodistricts",
    canvec_1M_CA_Admin_shp.zip = c("geo_political_region_2", "geo_political_region_1")
  )
  archives[[paste0(.fmaDriveId, ".zip")]] <- "FMAs"
  read <- character(0)
  realRead <- spatialutils::read_vector
  testthat::local_mocked_bindings(
    download_once = function(...) invisible(NULL),
    drive_download_once = function(...) invisible(NULL),
    archive_extract_once = function(archive, dir, ...) {
      expect_true(basename(archive) %in% names(archives))
      for (nm in archives[[basename(archive)]]) {
        f <- file.path(dir, paste0(nm, ".shp"))
        if (!file.exists(f)) {
          sf::st_write(layers[[nm]], f, quiet = TRUE)
        }
      }
      invisible(dir)
    },
    .package = "workflowtools"
  )
  testthat::local_mocked_bindings(
    read_vector = function(src, ...) {
      read <<- c(read, src)
      realRead(src, ...)
    },
    .package = "spatialutils"
  )
  testthat::local_mocked_bindings(studyAreaCrosswalk = function(...) {
    partition_crosswalk("T1", "E", "E")
  })
  inp <- suppressWarnings(suppressMessages(.partitionInputs(dest, "EPSG:3400", "AB")))
  expect_identical(inp$provinces$Name, "AB")
  read <- unique(normalizePath(read))
  ## v10 and v8c, the tenures, the three AAFC layers and the CanVec province layer
  expect_length(read, 7L)
  listed <- normalizePath(.partitionInputFiles(dest))
  parts <- unlist(lapply(read, function(f) {
    stem <- sub("\\.shp$", "", basename(f))
    list.files(dirname(f), paste0("^", stem, "\\.(shp|dbf|shx|prj)$"), full.names = TRUE)
  }))
  expect_length(parts, 4L * 7L)
  expect_true(all(normalizePath(parts) %in% listed))
  expect_false(any(grepl("geo_political_region_1", listed)))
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
