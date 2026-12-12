## Fixtures for build_studyarea_partition(): km-scale rectangles in EPSG:3400 (metres). They sit
## near the projection's central meridian, so planar and geodesic areas agree to about 0.2%.
part_crs <- 3400
part_origin <- c(5e5, 6e6)

## The closed ring of a rectangle from (x0, y0) to (x1, y1), in km from the fixture origin.
ring_km <- function(x0, y0, x1, y1) {
  m <- rbind(c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1), c(x0, y0)) * 1000
  sweep(m, 2L, part_origin, "+")
}

rect_km <- function(x0, y0, x1, y1) {
  sf::st_polygon(list(ring_km(x0, y0, x1, y1)))
}

sfc_km <- function(...) {
  sf::st_sfc(..., crs = part_crs)
}

## An ecoregion layer; a name given twice is one ecoregion in two pieces.
eco_layer <- function(names, geoms) {
  sf::st_sf(REGION_NAM = names, geometry = sf::st_sfc(geoms, crs = part_crs))
}

## A tenure layer with the identity columns `.fmaMemberIdentity()` reads (Alberta-style FMA_NAME).
tenure_layer <- function(names, geoms) {
  sf::st_sf(
    FMA_NAME = names,
    FMU_NAME = NA_character_,
    TSA_NUMB_1 = NA_character_,
    FOREST_NAM = NA_character_,
    FML_NAME = NA_character_,
    Name = NA_character_,
    LICENSEE_N = NA_character_,
    geometry = sf::st_sfc(geoms, crs = part_crs)
  )
}

## A crosswalk with `build_studyarea_crosswalk()`'s columns.
partition_crosswalk <- function(fma_name, group, eco_unit) {
  data.frame(
    group = group,
    fma_name = fma_name,
    name_short = fma_name,
    company = fma_name,
    province = "AB",
    eco_unit = eco_unit,
    area_km2 = NA_real_,
    mpix = NA_real_,
    stringsAsFactors = FALSE
  )
}

## Square ecodistricts of side `step` km covering (x0, y0) to (x1, y1).
district_grid <- function(x0, y0, x1, y1, step) {
  cells <- expand.grid(x = seq(x0, x1 - step, by = step), y = seq(y0, y1 - step, by = step))
  geoms <- Map(function(x, y) rect_km(x, y, x + step, y + step), cells$x, cells$y)
  sf::st_sf(ECODISTRIC = seq_along(geoms), geometry = sf::st_sfc(geoms, crs = part_crs))
}

## An ecoprovince layer with the AAFC code column `ECOPROVINC`.
province_layer <- function(codes, geoms) {
  sf::st_sf(ECOPROVINC = codes, geometry = sf::st_sfc(geoms, crs = part_crs))
}

## A province and territory layer with the two-letter code column `Name`.
jurisdiction_layer <- function(codes, geoms) {
  sf::st_sf(Name = codes, geometry = sf::st_sfc(geoms, crs = part_crs))
}

## Run the partition on `inputs` (area, eco, tenures, crosswalk, districts and, optionally,
## ecoprovinces and provinces: one of each over everything if absent, ecoprovince "9.1" and province
## AB); `...` sets its parameters. As the fixtures are km-scale, the compactness ratio's buffer is
## 1 km and the fragment fallback is off (`min_km2 = 0`) unless given.
run_partition <- function(inputs, ...) {
  args <- utils::modifyList(list(hull_buffer_m = 1000, min_km2 = 0), list(...))
  out <- suppressMessages(do.call(build_studyarea_partition, c(partition_layers(inputs), args)))
  list(inputs = inputs, out = out)
}

## The builder's input layers from `inputs`, with one ecoprovince ("9.1") and one province (AB) over
## everything when they are absent.
partition_layers <- function(inputs) {
  if (is.null(inputs$ecoprovinces)) {
    inputs$ecoprovinces <- province_layer("9.1", list(rect_km(-100, -100, 200, 200)))
  }
  if (is.null(inputs$provinces)) {
    inputs$provinces <- jurisdiction_layer("AB", list(rect_km(-100, -100, 200, 200)))
  }
  inputs[c("area", "eco", "tenures", "crosswalk", "districts", "ecoprovinces", "provinces")]
}

## Make `studyAreaPartition()` build from `inputs` (as `run_partition()` takes them) with the real
## builder, caching in a temporary directory, with one input file for the cache key. Returns the
## directory and a counter of the builds (`counter$n`).
local_partition_inputs <- function(inputs, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  file <- file.path(dir, "layer.shp")
  writeLines("layer", file)
  counter <- new.env()
  counter$n <- 0L
  layers <- partition_layers(inputs)
  testthat::local_mocked_bindings(
    .partitionInputs = function(...) {
      counter$n <- counter$n + 1L
      layers
    },
    .partitionInputFiles = function(destinationPath) file,
    .partitionCrosswalk = function(...) layers$crosswalk,
    .env = env
  )
  list(dir = dir, counter = counter)
}

## The group of the tile holding the point (x, y), in km from the fixture origin.
tile_at <- function(p, x, y) {
  pt <- sf::st_sfc(sf::st_point(c(x, y) * 1000 + part_origin), crs = part_crs)
  p$out$tiles$group[lengths(sf::st_intersects(p$out$tiles, pt)) > 0]
}

## Three ecoregions in a row (Region One, Region Two, Mixed Grassland), each 20 x 30 km, with the
## area their lower 20 km. Set RegionOne's tenure T1 crosses into Region Two; set RegionTwo's T2
## (Region Two) overlaps T1 by 3 x 7 km, reaches into the grassland and leaves the area by 2 km.
## Regions One and Two are in ecoprovince 9.1, the grassland in 10.1. Groups under 200 km2 merge.
fixture_partition <- function() {
  inputs <- list(
    area = sfc_km(rect_km(0, 0, 60, 20)),
    eco = eco_layer(
      c("Region One", "Region Two", "Mixed Grassland"),
      list(rect_km(0, 0, 20, 30), rect_km(20, 0, 40, 30), rect_km(40, 0, 60, 30))
    ),
    tenures = tenure_layer(c("T1", "T2"), list(rect_km(10, 5, 25, 15), rect_km(22, 8, 45, 22))),
    crosswalk = partition_crosswalk(
      c("T1", "T2"),
      c("RegionOne", "RegionTwo"),
      c("Region One", "Region Two")
    ),
    districts = district_grid(0, 0, 60, 30, 10),
    ecoprovinces = province_layer(
      c("9.1", "10.1"),
      list(rect_km(0, 0, 40, 30), rect_km(40, 0, 60, 30))
    ),
    tenure_overlap_m2 = 3 * 7 * 1e6
  )
  run_partition(inputs, small_km2 = 200, max_km2 = 10000)
}

## Three untenured ecoregions in a row, 10 km high: Aspen Parkland (ecozone 10; 9 km wide), Boreal
## Transition and Mid-Boreal Uplands (both ecozone 9; 10 km wide), and apart from them the tenure
## set Q: tenure TQ on half of ecoregion Q.
row_inputs <- function() {
  geoms <- list(
    rect_km(1, 0, 10, 10),
    rect_km(10, 0, 20, 10),
    rect_km(20, 0, 30, 10),
    rect_km(0, 50, 10, 60)
  )
  list(
    area = sfc_km(rect_km(1, 0, 30, 10), rect_km(0, 50, 10, 60)),
    eco = eco_layer(c("Aspen Parkland", "Boreal Transition", "Mid-Boreal Uplands", "Q"), geoms),
    tenures = tenure_layer("TQ", list(rect_km(0, 50, 5, 60))),
    crosswalk = partition_crosswalk("TQ", "Q", "Q"),
    districts = district_grid(0, 0, 30, 60, 5),
    ecoprovinces = province_layer(c("10.2", "9.2", "9.2", "6.1"), geoms)
  )
}

## What the tiles must cover: the area less the excluded ecoregions' untenured land, plus every
## tenure whole.
target_area <- function(inputs, exclude = "Mixed Grassland") {
  ten <- sf::st_union(sf::st_geometry(inputs$tenures))
  grass <- sf::st_union(sf::st_geometry(inputs$eco)[inputs$eco$REGION_NAM %in% exclude])
  dropped <- sf::st_difference(sf::st_intersection(grass, inputs$area), ten)
  sf::st_union(sf::st_difference(inputs$area, dropped), ten)
}

tenure_geom <- function(p, name) {
  sf::st_geometry(p$inputs$tenures)[p$inputs$tenures$FMA_NAME == name]
}

tile_geom <- function(p, group) {
  sf::st_geometry(p$out$tiles)[p$out$tiles$group == group]
}

eco_geom <- function(p, name) {
  sf::st_union(sf::st_geometry(p$inputs$eco)[p$inputs$eco$REGION_NAM == name])
}

area_km2 <- function(x) {
  sum(as.numeric(sf::st_area(x))) / 1e6
}
