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
