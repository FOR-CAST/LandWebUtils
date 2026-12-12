#' Divide the LandWeb area into regional study-area groups
#'
#' Builds the study-area groups ("tiles") that together cover the whole LandWeb area, from units:
#' every tenure, whole, and the untenured land in pieces. The builder proposes a grouping of the
#' units (below) and returns it as `attr(, "proposal")`; a `groups` table (unit to group) replaces
#' the proposal, so that a tracked table, edited by hand, fixes the groups later runs use.
#'
#' **Units.** Every tenure with a member identity (as in [build_studyarea_crosswalk()]) is one unit
#' and is never cut, including those the crosswalk dropped (under its `min_area_km2`). Its id is its
#' crosswalk `name_short` (for a dropped tenure, its short name in [tenureShortNames()], else its
#' `fma_name`). A tenure counts as its dominant ecoregion: its crosswalk `eco_unit`, or for a dropped
#' tenure the ecoregion holding most of its area. A dropped tenure that overlaps a tenure set by more
#' than 0.01 km^2 joins the set it overlaps most. Tenure polygons with no member identity are
#' untenured land and are listed in a message.
#'
#' The untenured land is the area less every tenure, less the untenured land of the `exclude`
#' ecoregions. It is cut by ecoregion and by province (`provinces`) into pieces, each one connected
#' (polygons meeting only at a corner are separate pieces). A piece's id is
#' `<ecoregion token>_<province>_<n>`, `n` numbering the ecoregion's pieces in that province by
#' descending area, e.g. `AspenParkland_AB_1` (`NA` for land in no province, which a message
#' reports). A piece under `sliver_km2` is a linework sliver, not a unit: it joins the unit nearest
#' its centroid.
#'
#' **Compactness.** A group's compactness ratio is the area of its convex hull buffered by
#' `hull_buffer_m` over its land area, both planar in the CRS of `area`. (The buffered hull's area is
#' the hull's area, plus its perimeter times the buffer, plus pi times the buffer squared.) Long,
#' curved or scattered groups have a high ratio: their simulated landscape is mostly not their land.
#'
#' **Proposal.**
#'
#' 1. Each tenure set (the tenures of one crosswalk `group`) starts as one group; every other unit
#'    starts alone.
#' 2. Split: a starting group over `max_km2` or `max_hull_ratio` is split into the fewest parts that
#'    each meet both limits, trying `max(2, ceiling(area / max_km2))` parts and up, while parts can
#'    still be large enough to meet the ratio. An untenured piece is cut along ecodistrict lines
#'    (`districts`, and a `grid_m` grid anchored at the CRS origin inside units over
#'    `max_unit_km2`) and grown into contiguous parts from seeds spread farthest apart, the smallest
#'    part taking the neighbouring cell nearest its centroid. The parts are units
#'    `<piece id>_<j>`, `j` by descending area. A tenure set is split the same way into groups of
#'    whole tenures. When no number of parts works, the group stays whole (one over `max_km2` is
#'    still split, into the fewest parts by area).
#' 3. Merge, repeatedly, always the smallest group that has a merge (re-evaluated after each).
#'    A group under `small_km2` joins the compatible adjacent group that gives the lowest
#'    compactness ratio, if the merged group is within `max_km2` and `max_hull_ratio`. Failing
#'    that, two compatible adjacent groups merge for compactness when one of them is over
#'    `max_hull_ratio`, the merged group is more compact than either and within `max_km2` (this
#'    joins thin parallel strips; two compact groups are not merged for compactness). It stops when
#'    no merge qualifies. Groups are adjacent when units of each share a border (not just a
#'    corner). Two groups are compatible when their dominant (largest) ecoregions are in one
#'    ecozone (the integer part of the ecoprovince code, "4.2" -> 4) or are a pair in `pairs`; a
#'    tenure counts as its dominant ecoregion.
#' 4. Fragments: a group still under `min_km2` then joins the adjacent group it shares the most
#'    border with, whatever their ecoregions (such pieces come from ecoregion lines crossing
#'    tenure lines), smallest first; one with no neighbour joins the nearest group.
#' 5. Names identify a group's regions: the ecoregions holding at least a fifth of its land (a
#'    tenure counts as its dominant ecoregion), largest first, at most three. One ecoregion gives
#'    its token. For several, trailing words they all share are written once after their distinct
#'    leading parts (Peace and Wabasca Lowland: `PeaceWabascaLowland`), and leading parts that are
#'    all directions are dropped (Eastern and Western Continental Ranges: `ContinentalRanges`), as
#'    are all of them when one name is the shared part itself (Hudson Bay Lowland and Coastal Hudson
#'    Bay Lowland: `HudsonBayLowland`);
#'    otherwise their tokens are joined (`AspenParklandBorealTransition`). Over 40 characters, the
#'    smallest named ecoregion is dropped. A group holding exactly one tenure set, whole, and no
#'    other tenure keeps the set's name when that is the name its regions give. The province (the
#'    one holding most of a group's land) is added when a name would belong to more than one group,
#'    then `N`/`S` or `E`/`W` (the axis their centroids differ most along) when two groups would
#'    still share it, or a number (by descending area) when more would. Duplicate names are an
#'    error.
#'
#' Every split and merge (those of step 4 as `fallback`), and every group left under `small_km2`
#' after step 3 with the reason, is in `attr(, "log")`. Groups that break the rules (more than one
#' connected piece of `min_km2` or more; a unit of `min_km2` or more whose ecoregion is not
#' compatible with the group's dominant ecoregion; over a limit) are listed in the log, and in a
#' message for the proposal or a warning for a `groups` table; the groups over a limit are also in
#' `attr(, "over_limits")`.
#'
#' Each ecoregion's ecoprovince is the one covering most of its land in `area` (the AAFC ecoregion
#' and ecodistrict layers carry no ecoprovince code). Areas (`small_km2`, `max_km2`, `sliver_km2`,
#' `max_unit_km2`, `area_km2`) are ellipsoidal ([terra::expanse()]). All overlays use terra;
#' geometries are repaired with terra ([spatialutils::repair_geoms()]), never `sf::st_make_valid()`,
#' which drops tenures whose rings are stored the wrong way round. Tiles overlap only where tenures
#' overlap. Before returning, the builder checks that every tenure lies whole in its tile (to
#' 0.01 km^2) and stops otherwise.
#'
#' @param area the LandWeb area (`sf`, `sfc` or `SpatVector`); its CRS is used throughout, and must
#'   be projected, in metres (a longitude/latitude CRS is an error).
#' @param eco ecoregions (`sf` or `SpatVector`), e.g. [prepEcoregionLayer()]; dissolved by
#'   `eco_field`.
#' @param tenures the tenure (FMA) layer, e.g. [prepFMAs()]; members are identified as in
#'   [build_studyarea_crosswalk()].
#' @param crosswalk the study-area crosswalk ([build_studyarea_crosswalk()]); each `group` is one
#'   tenure set.
#' @param districts polygons whose lines cut a piece being split, e.g. [prepEcodistrictLayer()].
#'   Land outside them is kept, uncut.
#' @param ecoprovinces ecoprovinces (`sf` or `SpatVector`), e.g. [prepEcoprovinceLayer()]. The AAFC
#'   ecodistrict and ecoregion layers carry no ecoprovince code, so it is taken from here.
#' @param provinces provinces and territories (`sf` or `SpatVector`), e.g. the `Province` layer of
#'   [nationalReportingLayers()], whose borders cut the untenured land.
#' @param groups `NULL` (use the proposal), or a `data.frame` or the path of a CSV file with columns
#'   `unit_id` and `group`, assigning every unit to a group. Every unit must be assigned exactly
#'   once; group names are letters and digits, starting with a letter. Unit ids number an
#'   ecoregion's pieces in a province by area, so they can name other land when the inputs change:
#'   when the table also has the proposal's columns `unit_type`, `ecoregion`, `province`,
#'   `area_km2`, `point_x` and `point_y` (a written proposal does), each row must still match its
#'   unit (area within the larger of 1 km^2 and 0.5%; the point within 100 m of the unit's land, so
#'   that two small pieces of about the same area that swap ids are caught), or it is an error
#'   naming the units. Each of these columns is checked when the table has it. Other columns are
#'   ignored.
#' @param pairs ecoregions of different ecozones that may share a group: a `data.frame` or the path
#'   of a CSV file with columns `ecoregion_a` and `ecoregion_b` (and, e.g., `note`), in the
#'   spelling of `eco_field`. The default is one pair: Aspen Parkland with Boreal Transition.
#' @param eco_field the column of `eco` holding the ecoregion name (default `"REGION_NAM"`).
#' @param ecoprovince_field the column of `ecoprovinces` holding the ecoprovince code (default
#'   `"ECOPROVINC"`, the AAFC code such as `"6.1"`).
#' @param province_field the column of `provinces` holding the province code (default `"Name"`,
#'   two letters such as `"AB"`).
#' @param exclude ecoregions whose untenured land is left out: the five grassland ecoregions, in the
#'   source layer's spelling ("Manotoba" sic). A name not found in `eco` is reported in a message.
#' @param small_km2 groups under this area (km^2) merge into a compatible neighbour where the
#'   limits allow.
#' @param min_km2 groups still under this area (km^2) after the compatible merges are fragments,
#'   which join the neighbour sharing most border (or the nearest group) whatever their ecoregions.
#' @param max_km2 the most land (km^2) a group may hold.
#' @param max_hull_ratio the highest compactness ratio a group may have.
#' @param hull_buffer_m the buffer of the convex hull in the compactness ratio, in CRS units
#'   (metres): the buffer of the simulated landscape around a group.
#' @param sliver_km2 pieces under this area (km^2) are slivers, which join the nearest unit.
#' @param max_unit_km2 when a piece is split, its ecodistrict cells larger than this (km^2) are cut
#'   on the grid first.
#' @param grid_m the grid's cell size, in CRS units (metres).
#'
#' @return A list:
#'   - `tiles`: `sf`, one row per group, sorted by `group`, with columns `group` (name), `eco_unit`
#'     (its dominant ecoregion), `ecoprovince` (that ecoregion's ecoprovince), `ecoregions` (every
#'     ecoregion with at least 0.01 km^2 of land in the tile, sorted and joined by `", "`),
#'     `tenured` (holds a tenure of the crosswalk?), `members` (the `name_short`s of its crosswalk
#'     tenures, sorted and joined by `", "`; `""` if none), `units` (the number of units),
#'     `hull_ratio` (compactness ratio), `provinces` (the provinces of its units, sorted and joined
#'     by `", "`; a tenure's is its jurisdiction) and `area_km2`;
#'   - `crosswalk`: the input `crosswalk`, unchanged.
#'
#'   Attributes: `"proposal"`, a `data.frame` with one row per unit and columns `unit_id`, `group`
#'   (the proposed group), `unit_type` (`"tenure"`, `"piece"` or `"part"`, a part of a split piece),
#'   `ecoregion`, `ecozone`, `province`, `area_km2`, and `point_x` and `point_y` (a point inside the
#'   unit, in the CRS of `area`, rounded to whole units), sorted by group; `"log"`, the splits,
#'   merges, small groups left alone and groups that break the rules; `"over_limits"`, the names of the tiles over `max_km2` or
#'   `max_hull_ratio` (`character(0)` if none); and `"dropped_members"`, a `data.frame` of the
#'   tenures the crosswalk dropped, kept whole: `fma_name`, `area_km2` and the `tile` each went to
#'   (no rows if none).
#'
#' @export
build_studyarea_partition <- function(
  area,
  eco,
  tenures,
  crosswalk,
  districts,
  ecoprovinces,
  provinces,
  groups = NULL,
  pairs = .defaultGroupPairs(),
  eco_field = "REGION_NAM",
  ecoprovince_field = "ECOPROVINC",
  province_field = "Name",
  exclude = c(
    "Mixed Grassland",
    "Moist Mixed Grassland",
    "Fescue Grassland",
    "Cypress Upland",
    "Southwest Manotoba Uplands"
  ),
  small_km2 = 30000,
  min_km2 = 5000,
  max_km2 = 250000,
  max_hull_ratio = 2.5,
  hull_buffer_m = 20000,
  sliver_km2 = 1,
  max_unit_km2 = 20000,
  grid_m = 50000
) {
  .stopIfLonLat(area, "`area`")
  .checkPartitionArgs(eco, crosswalk, eco_field)
  .checkLayerField(ecoprovinces, ecoprovince_field, "ecoprovince_field", "ecoprovinces")
  .checkLayerField(provinces, province_field, "province_field", "provinces")
  pairs <- .readGroupPairs(pairs, as.data.frame(eco)[[eco_field]])
  table <- if (is.null(groups)) NULL else .readGroupsTable(groups, describe = TRUE)
  lim <- list(
    small = small_km2,
    min = min_km2,
    max = max_km2,
    ratio = max_hull_ratio,
    buffer = hull_buffer_m
  )

  dom <- .partitionDomain(area)
  members <- .tenureMembers(tenures, crosswalk, terra::crs(dom))
  ecoV <- .ecoregionsNear(eco, eco_field, exclude, dom, members)
  members <- .placeDroppedMembers(members, ecoV)
  .reportUncovered(dom, ecoV)
  ecoInDom <- terra::intersect(ecoV, dom)
  ecoProv <- .ecoregionProvinces(ecoInDom, ecoV, ecoprovinces, ecoprovince_field)
  land <- .untenuredLand(ecoInDom, exclude, terra::aggregate(members))
  land <- .cutByProvinces(land, provinces, province_field)
  pieces <- .landPieces(land, sliver_km2)

  units <- .partitionUnits(pieces$pieces, members, crosswalk)
  split <- .splitPieces(units, districts, lim, max_unit_km2, grid_m)
  units <- split$units
  slivers <- .placeSlivers(pieces$slivers, units)
  st <- .unitTable(units, slivers, ecoProv)
  hulls <- .unitHulls(units)
  adj <- .unitAdjacency(units, edges = TRUE)
  cm <- .compatMatrix(st$eco, st$zone, pairs)
  message(sprintf(
    "partition: %d units (%d tenures, %d pieces, %d split parts; %d slivers joined to them)",
    nrow(st),
    sum(st$type == "tenure"),
    sum(st$type == "piece"),
    sum(st$type == "part"),
    nrow(slivers)
  ))

  start <- .splitTenureSets(.startGroups(st), st, hulls, adj, lim)
  merged <- .mergeGroups(start$groups, st, hulls, adj, units, cm, lim)
  log <- c(split$log, start$log, merged$log)
  ug <- integer(nrow(st))
  for (g in seq_along(merged$groups)) {
    ug[merged$groups[[g]]] <- g
  }
  facts <- .groupFacts(merged$groups, st, hulls, lim)
  proposed <- .nameGroups(facts)[ug]
  proposal <- .proposalTable(st, proposed)

  final <- if (is.null(table)) proposed else .applyGroupsTable(table, st, units)
  problems <- .groupProblems(final, st, hulls, adj, cm, lim)
  if (length(problems)) {
    ## in the log too: a long warning is cut short when printed
    log <- c(log, sprintf("breaks the rules: %s: %s", names(problems), problems))
    txt <- paste(sprintf("%s: %s", names(problems), problems), collapse = " | ")
    if (is.null(table)) {
      message(length(problems), " proposed group(s) break the rules: ", txt)
    } else {
      warning(length(problems), " group(s) of `groups` break the rules: ", txt, call. = FALSE)
    }
  }

  tiles <- .partitionTiles(units, slivers, st, final, hulls, crosswalk, ecoV, ecoProv, lim)
  out <- list(tiles = tiles, crosswalk = crosswalk)
  members$tile <- final[match(members$fma_name, st$member)]
  .checkTenuresWhole(members, out$tiles)
  over <- tiles$area_km2 > max_km2 | tiles$hull_ratio > max_hull_ratio
  attr(out, "proposal") <- proposal
  attr(out, "log") <- log
  attr(out, "over_limits") <- tiles$group[over]
  attr(out, "dropped_members") <- .droppedMembers(members)
  out
}

## The pairs of ecoregions of different ecozones allowed in one group by default.
.defaultGroupPairs <- function() {
  data.frame(
    ecoregion_a = "Aspen Parkland",
    ecoregion_b = "Boreal Transition",
    note = "user 2026-12-11",
    stringsAsFactors = FALSE
  )
}

.checkPartitionArgs <- function(eco, crosswalk, eco_field) {
  if (!eco_field %in% names(eco)) {
    stop("`eco_field` '", eco_field, "' is not a column of `eco`.", call. = FALSE)
  }
  need <- c("group", "fma_name", "name_short", "eco_unit")
  miss <- setdiff(need, names(crosswalk))
  if (length(miss)) {
    stop("`crosswalk` lacks column(s) ", paste(sQuote(miss), collapse = ", "), ".", call. = FALSE)
  }
  if (!nrow(crosswalk)) {
    stop("`crosswalk` has no rows.", call. = FALSE)
  }
  nEco <- tapply(crosswalk$eco_unit, crosswalk$group, function(x) length(unique(x)))
  if (any(nEco > 1L)) {
    stop(
      "crosswalk group(s) with more than one `eco_unit`: ",
      paste(sQuote(names(nEco)[nEco > 1L]), collapse = ", "),
      call. = FALSE
    )
  }
  ## a tenure set keyed to a name `eco` lacks would have no ecoregion, so no ecozone
  unknown <- setdiff(crosswalk$eco_unit, as.data.frame(eco)[[eco_field]])
  if (length(unknown)) {
    stop(
      "crosswalk `eco_unit`(s) not in `eco$",
      eco_field,
      "`: ",
      paste(sQuote(unknown), collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

## Stop on a longitude/latitude CRS (of `x`: a CRS, or a layer with one): the buffers, the grid and
## the compactness ratio are in CRS units, taken as metres.
.stopIfLonLat <- function(x, what) {
  if (inherits(x, "SpatVector")) {
    x <- terra::crs(x)
  }
  if (isTRUE(sf::st_is_longlat(sf::st_crs(x)))) {
    stop(
      what,
      " is in longitude/latitude: the partition's buffers, grid and compactness ratio are in ",
      "metres. Use a projected CRS such as `LandWebCRS`.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.checkLayerField <- function(x, field, arg, layer) {
  if (!field %in% names(x)) {
    stop("`", arg, "` '", field, "' is not a column of `", layer, "`.", call. = FALSE)
  }
  invisible(TRUE)
}

## The pairs table (a data.frame or a CSV path; NULL is no pairs) as `ecoregion_a`, `ecoregion_b`,
## each pair in sorted order and the rows sorted. Names absent from `known` (when given) are
## reported in a message: a misspelt pair would otherwise silently allow nothing.
.readGroupPairs <- function(pairs, known = NULL) {
  if (is.null(pairs)) {
    pairs <- data.frame(ecoregion_a = character(0), ecoregion_b = character(0))
  }
  if (is.character(pairs) && length(pairs) == 1L) {
    pairs <- utils::read.csv(pairs, colClasses = "character", na.strings = "", check.names = FALSE)
  }
  pairs <- as.data.frame(pairs, stringsAsFactors = FALSE)
  miss <- setdiff(c("ecoregion_a", "ecoregion_b"), names(pairs))
  if (length(miss)) {
    stop("`pairs` lacks column(s) ", paste(sQuote(miss), collapse = ", "), ".", call. = FALSE)
  }
  a <- as.character(pairs$ecoregion_a)
  b <- as.character(pairs$ecoregion_b)
  if (anyNA(a) || anyNA(b) || !all(nzchar(a)) || !all(nzchar(b))) {
    stop("`pairs` has an empty ecoregion name.", call. = FALSE)
  }
  out <- data.frame(ecoregion_a = pmin(a, b), ecoregion_b = pmax(a, b), stringsAsFactors = FALSE)
  out <- unique(out[order(out$ecoregion_a, out$ecoregion_b, method = "radix"), , drop = FALSE])
  rownames(out) <- NULL
  absent <- setdiff(c(out$ecoregion_a, out$ecoregion_b), known)
  if (!is.null(known) && length(absent)) {
    message("`pairs` name(s) not in `eco`: ", paste(sQuote(absent), collapse = ", "))
  }
  out
}

## The groups table (a data.frame or a CSV path) as `unit_id`, `group`, sorted by `unit_id`; with
## `describe = TRUE`, also the proposal's columns that describe each unit (`unit_type`,
## `ecoregion`, `province`, `area_km2`, `point_x`, `point_y`) that the table has. The cache key
## reads it without them, as they do not change the result.
.readGroupsTable <- function(groups, describe = FALSE) {
  if (is.character(groups) && length(groups) == 1L) {
    groups <- utils::read.csv(
      groups,
      colClasses = "character",
      na.strings = "",
      check.names = FALSE
    )
  }
  groups <- as.data.frame(groups, stringsAsFactors = FALSE)
  miss <- setdiff(c("unit_id", "group"), names(groups))
  if (length(miss)) {
    stop("`groups` lacks column(s) ", paste(sQuote(miss), collapse = ", "), ".", call. = FALSE)
  }
  out <- data.frame(
    unit_id = as.character(groups$unit_id),
    group = as.character(groups$group),
    stringsAsFactors = FALSE
  )
  if (describe) {
    for (cl in intersect(c("unit_type", "ecoregion", "province"), names(groups))) {
      out[[cl]] <- as.character(groups[[cl]])
    }
    for (cl in intersect(c("area_km2", "point_x", "point_y"), names(groups))) {
      out[[cl]] <- as.numeric(groups[[cl]])
    }
  }
  out <- out[order(out$unit_id, out$group, method = "radix"), , drop = FALSE]
  rownames(out) <- NULL
  out
}

## The group of each unit (`st`, one row per unit, and `units`, their polygons), from the groups
## table; stops naming any unit assigned more than once, unknown or missing, any group name that is
## not letters and digits, and any unit the table describes otherwise (`.checkTableUnits()`).
.applyGroupsTable <- function(table, st, units) {
  ids <- st$id
  say <- function(x) paste(sQuote(sort(unique(x), method = "radix")), collapse = ", ")
  dup <- table$unit_id[duplicated(table$unit_id)]
  if (length(dup)) {
    stop("`groups` assigns unit(s) more than once: ", say(dup), call. = FALSE)
  }
  unknown <- setdiff(table$unit_id, ids)
  if (length(unknown)) {
    stop("`groups` names unknown unit(s): ", say(unknown), call. = FALSE)
  }
  missing <- setdiff(ids, table$unit_id)
  if (length(missing)) {
    stop("`groups` is missing unit(s): ", say(missing), call. = FALSE)
  }
  bad <- is.na(table$group) | !grepl("^[A-Za-z][A-Za-z0-9]*$", table$group)
  if (any(bad)) {
    stop(
      "`groups` has group name(s) that are not letters and digits starting with a letter: ",
      say(table$group[bad]),
      call. = FALSE
    )
  }
  .checkTableUnits(table, st, units)
  table$group[match(ids, table$unit_id)]
}

## Stop when the table's description of a unit (its `unit_type`, `ecoregion`, `province`,
## `area_km2` or point, where the table has them) differs from the unit's: the id then names other
## land, as after an input change renumbers an ecoregion's pieces. Areas agree within the larger of
## `tol_km2` and `tol_share` of the unit's area, which small pieces of about the same area meet
## even when they swap ids; so the point (`point_x`, `point_y`) must lie within `tol_m` (CRS units)
## of the unit's polygons (`units`, in the order of `st`). Each mismatching unit is named, with
## what differs.
.checkTableUnits <- function(table, st, units, tol_km2 = 1, tol_share = 0.005, tol_m = 100) {
  t <- table[match(st$id, table$unit_id), , drop = FALSE]
  same <- function(a, b) {
    a <- ifelse(is.na(a) | a == "", "NA", a)
    b <- ifelse(is.na(b) | b == "", "NA", b)
    a == b
  }
  why <- rep("", nrow(st))
  note <- function(why, bad, text) {
    out <- why
    out[bad] <- ifelse(nzchar(why[bad]), paste0(why[bad], "; ", text[bad]), text[bad])
    out
  }
  if ("unit_type" %in% names(t)) {
    bad <- !same(t$unit_type, st$type)
    why <- note(why, bad, sprintf("type %s, not %s", t$unit_type, st$type))
  }
  if ("ecoregion" %in% names(t)) {
    bad <- !same(t$ecoregion, st$eco)
    why <- note(why, bad, sprintf("ecoregion %s, not %s", t$ecoregion, st$eco))
  }
  if ("province" %in% names(t)) {
    bad <- !same(t$province, st$prov)
    why <- note(why, bad, sprintf("province %s, not %s", t$province, st$prov))
  }
  if ("area_km2" %in% names(t)) {
    bad <- is.na(t$area_km2) | abs(t$area_km2 - st$area) > pmax(tol_km2, tol_share * st$area)
    why <- note(why, bad, sprintf("%.1f km2 in the table, %.1f km2 now", t$area_km2, st$area))
  }
  if (all(c("point_x", "point_y") %in% names(t))) {
    has <- !is.na(t$point_x) & !is.na(t$point_y)
    d <- rep(NA_real_, nrow(st))
    if (any(has)) {
      pts <- terra::vect(cbind(t$point_x[has], t$point_y[has]), crs = terra::crs(units))
      d[has] <- terra::distance(pts, units[has, ], pairwise = TRUE)
    }
    bad <- !has | d > tol_m
    why <- note(
      why,
      bad,
      ifelse(has, sprintf("its point lies %.2f km outside it", d / 1000), "no point in the table")
    )
  }
  bad <- nzchar(why)
  if (any(bad)) {
    stop(
      sum(bad),
      " unit(s) of `groups` no longer match their land (the inputs changed; rebuild the proposal ",
      "and carry the edits over): ",
      paste(sprintf("%s (%s)", st$id[bad], why[bad]), collapse = "; "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

## A repaired SpatVector from sf, sfc or SpatVector, projected to `crs` when given.
.asRepairedVect <- function(x, crs = NULL) {
  if (inherits(x, "sfc")) {
    x <- sf::st_as_sf(x)
  }
  if (!inherits(x, "SpatVector")) {
    x <- terra::vect(x)
  }
  if (!is.null(crs) && !terra::same.crs(x, crs)) {
    x <- terra::project(x, crs)
  }
  spatialutils::repair_geoms(x)
}

## The area dissolved to one geometry, without attributes.
.partitionDomain <- function(area) {
  dom <- terra::aggregate(.asRepairedVect(area))
  terra::values(dom) <- NULL
  dom
}

## Every tenure member (`.fmaMemberIdentity()`), dissolved to one geometry each, with `set` (its
## crosswalk group; `NA` for a member the crosswalk dropped), `dropped`, `eco` (`NA`, filled in for
## dropped members by `.placeDroppedMembers()`) and `prov` (its jurisdiction). Tenures are repaired
## with terra first; rows with no member identity are untenured land and are listed in a message.
.tenureMembers <- function(tenures, crosswalk, crs) {
  tenures$tenure_row <- seq_len(nrow(tenures))
  fv <- .repairGeom(tenures)
  ident <- .fmaMemberIdentity(sf::st_drop_geometry(fv))
  fv$fma_name <- ident$member
  fv$prov <- ident$province
  .reportUnidentified(fv)
  fv <- fv[!is.na(fv$fma_name), c("fma_name", "prov")]
  miss <- setdiff(crosswalk$fma_name, fv$fma_name)
  if (length(miss)) {
    stop(
      "no tenure polygons for crosswalk member(s): ",
      paste(sQuote(miss), collapse = ", "),
      call. = FALSE
    )
  }
  v <- terra::aggregate(.asRepairedVect(fv[, "fma_name"], crs), by = "fma_name")[, "fma_name"]
  v$set <- crosswalk$group[match(v$fma_name, crosswalk$fma_name)]
  v$dropped <- is.na(v$set)
  v$eco <- rep(NA_character_, nrow(v))
  v$prov <- fv$prov[match(v$fma_name, fv$fma_name)]
  v
}

## Tenure rows with no member identity: list each by input row and any name fields it has.
.reportUnidentified <- function(fv) {
  d <- sf::st_drop_geometry(fv)
  rows <- which(is.na(d$fma_name))
  if (!length(rows)) {
    return(invisible(character(0)))
  }
  nameCols <- intersect(
    c("FMA_NAME", "FMU_NAME", "TSA_NUMB_1", "FOREST_NAM", "FML_NAME", "Name", "LICENSEE_N"),
    names(d)
  )
  desc <- vapply(
    rows,
    function(r) {
      v <- vapply(nameCols, function(cl) as.character(d[[cl]][r]), character(1))
      v <- v[!is.na(v) & nzchar(v)]
      label <- paste(names(v), v, sep = " = ", collapse = ", ")
      if (nzchar(label)) {
        sprintf("row %d (%s)", d$tenure_row[r], label)
      } else {
        sprintf("row %d", d$tenure_row[r])
      }
    },
    character(1)
  )
  message(
    length(rows),
    " tenure polygon(s) with no member identity, treated as untenured land: ",
    paste(desc, collapse = "; ")
  )
  invisible(desc)
}

## Members the crosswalk dropped stay whole: one overlapping a tenure set by more than `tol_km2`
## joins the set it overlaps most (`set`). Each gets its dominant ecoregion (`eco`): the one holding
## most of its area, or the nearest one if it lies in none.
.placeDroppedMembers <- function(members, ecoV, tol_km2 = 0.01) {
  d <- which(members$dropped)
  if (!length(d)) {
    return(members)
  }
  setGeom <- terra::aggregate(members[!members$dropped, "set"], by = "set")[, "set"]
  members$set[d] <- .largestOverlap(members[d, ], setGeom, "set", tol_km2)
  members$eco[d] <- .largestOverlap(members[d, ], ecoV, "eco", 0)
  for (i in d[is.na(members$eco[d])]) {
    members$eco[i] <- ecoV$eco[which.min(terra::distance(members[i, ], ecoV))]
  }
  a <- terra::expanse(members[d, ], unit = "km")
  message(
    "tenure(s) not in the crosswalk, kept whole: ",
    paste(
      sprintf(
        "%s (%.1f km2) -> %s",
        members$fma_name[d],
        a,
        ifelse(
          is.na(members$set[d]),
          paste("unit of", members$eco[d]),
          paste("set", members$set[d])
        )
      ),
      collapse = "; "
    )
  )
  members
}

## For each member in `x`, the `field` value of the `y` feature it overlaps most, if by more than
## `tol_km2`; `NA` otherwise.
.largestOverlap <- function(x, y, field, tol_km2) {
  if (!any(terra::is.related(x, y, "intersects"))) {
    return(rep(NA_character_, nrow(x)))
  }
  ov <- terra::intersect(x[, "fma_name"], y[, field])
  if (!nrow(ov)) {
    return(rep(NA_character_, nrow(x)))
  }
  d <- stats::aggregate(
    list(a = terra::expanse(ov, unit = "km")),
    list(id = ov$fma_name, v = terra::values(ov)[[field]]),
    sum
  )
  d <- d[d$a > tol_km2, ]
  d <- d[order(d$id, -d$a, d$v, method = "radix"), ]
  d <- d[!duplicated(d$id), ]
  d$v[match(x$fma_name, d$id)]
}

## The ecoregions that touch `dom` or a tenure, dissolved to one row per name (column `eco`),
## excluded ones included.
.ecoregionsNear <- function(eco, eco_field, exclude, dom, sets) {
  e <- .asRepairedVect(eco, terra::crs(dom))[, eco_field]
  names(e) <- "eco"
  absent <- setdiff(exclude, e$eco)
  if (length(absent)) {
    message("`exclude` names not in `eco`: ", paste(sQuote(absent), collapse = ", "))
  }
  near <- terra::is.related(e, dom, "intersects") | terra::is.related(e, sets, "intersects")
  terra::aggregate(e[near, ], by = "eco")[, "eco"]
}

## Each ecoregion's ecoprovince, as a vector named by ecoregion: the one covering most of its land
## in the area (`ecoInDom`), or, for an ecoregion with no land there (reached only by a tenure), of
## its whole extent (`ecoV`).
.ecoregionProvinces <- function(ecoInDom, ecoV, provinces, field) {
  p <- .asRepairedVect(provinces, terra::crs(ecoV))[, field]
  names(p) <- "prov"
  p$prov <- as.character(p$prov)
  out <- .largestProvince(ecoInDom, p)
  rest <- ecoV[!ecoV$eco %in% names(out), ]
  if (nrow(rest)) {
    out <- c(out, .largestProvince(rest, p))
  }
  out
}

.largestProvince <- function(e, p) {
  if (!nrow(e)) {
    return(character(0))
  }
  ov <- terra::intersect(e, p[terra::is.related(p, e, "intersects"), ])
  if (!nrow(ov)) {
    return(character(0))
  }
  d <- stats::aggregate(
    list(a = terra::expanse(ov, unit = "km")),
    list(eco = ov$eco, prov = ov$prov),
    sum
  )
  d <- d[order(d$eco, -d$a, d$prov, method = "radix"), ]
  d <- d[!duplicated(d$eco), ]
  stats::setNames(d$prov, d$eco)
}

## The untenured land of each kept ecoregion in the area, one row per ecoregion (column `eco`).
.untenuredLand <- function(ecoInDom, exclude, tenured) {
  land <- ecoInDom[!ecoInDom$eco %in% exclude, ]
  if (nrow(land)) terra::erase(land, tenured) else land
}

## Land of `dom` in no ecoregion is in no tile; say how much, so it can be checked.
.reportUncovered <- function(dom, eco) {
  gap <- terra::erase(dom, terra::aggregate(eco))
  a <- if (nrow(gap)) sum(terra::expanse(gap, unit = "km")) else 0
  if (a > 0.01) {
    message(sprintf("%.2f km2 of `area` lies in no ecoregion of `eco` and is in no tile.", a))
  }
  invisible(a)
}

## `land` (column `eco`) cut along province borders, with the province code in `prov`. Land in no
## province is kept with `prov` `NA`, and its area reported.
.cutByProvinces <- function(land, provinces, field) {
  land <- land[, "eco"]
  land$prov <- rep(NA_character_, nrow(land))
  if (!nrow(land)) {
    return(land)
  }
  p <- .asRepairedVect(provinces, terra::crs(land))[, field]
  names(p) <- "prov"
  p$prov <- as.character(p$prov)
  p <- p[terra::is.related(p, land, "intersects"), ]
  if (!nrow(p)) {
    outside <- land
    inside <- land[0, ]
  } else {
    p <- terra::aggregate(p, by = "prov")[, "prov"]
    inside <- terra::intersect(land[, "eco"], p)[, c("eco", "prov")]
    outside <- terra::erase(land, terra::aggregate(p))
  }
  if (nrow(outside)) {
    a <- sum(terra::expanse(outside, unit = "km"))
    if (a > 0.01) {
      message(sprintf(
        "%.2f km2 of untenured land lies in no province of `provinces`; its province is NA.",
        a
      ))
    }
    outside$prov <- rep(NA_character_, nrow(outside))
    inside <- rbind(inside, outside[, c("eco", "prov")])
  }
  inside
}

## The connected pieces of each ecoregion's land in each province (`eco`, `prov`, `area` and the
## unit `id`), and those under `sliver_km2` apart as `slivers`.
.landPieces <- function(land, sliver_km2) {
  if (!nrow(land)) {
    land$area <- numeric(0)
    land$id <- character(0)
    return(list(pieces = land, slivers = land))
  }
  provCode <- ifelse(is.na(land$prov), "NA", land$prov)
  land$key <- paste(.groupToken(land$eco), provCode, sep = "_")
  look <- unique(data.frame(key = land$key, eco = land$eco, prov = land$prov))
  ## a polygon dissolved per ecoregion and province, then split into its connected polygons
  p <- terra::disagg(terra::aggregate(land[, "key"], by = "key")[, "key"])
  p$eco <- look$eco[match(p$key, look$key)]
  p$prov <- look$prov[match(p$key, look$key)]
  p$area <- terra::expanse(p, unit = "km")
  p <- p[p$area > 0, ]
  xy <- terra::crds(terra::centroids(p, inside = FALSE))
  p <- p[order(p$key, -p$area, xy[, 1], xy[, 2], method = "radix"), ]
  big <- p$area >= sliver_km2
  pieces <- p[big, ]
  pieces$id <- paste(
    pieces$key,
    stats::ave(seq_len(nrow(pieces)), pieces$key, FUN = seq_along),
    sep = "_"
  )
  list(
    pieces = pieces[, c("id", "eco", "prov", "area")],
    slivers = p[!big, c("eco", "prov", "area")]
  )
}

## The units: every tenure member and every piece, with `id`, `type` (`"tenure"` or `"piece"`),
## `eco` (a tenure's dominant ecoregion), `prov`, `set` (a tenure's set, `NA` if none) and `member`
## (a tenure's `fma_name`).
.partitionUnits <- function(pieces, members, crosswalk) {
  inCw <- match(members$fma_name, crosswalk$fma_name)
  id <- crosswalk$name_short[inCw]
  id[is.na(id)] <- shortNameFor(members$fma_name[is.na(id)])
  id[is.na(id)] <- members$fma_name[is.na(id)]
  eco <- members$eco
  eco[!is.na(inCw)] <- crosswalk$eco_unit[inCw[!is.na(inCw)]]
  ten <- members
  terra::values(ten) <- data.frame(
    id = id,
    type = "tenure",
    eco = eco,
    prov = members$prov,
    set = members$set,
    member = members$fma_name,
    stringsAsFactors = FALSE
  )
  u <- ten
  if (nrow(pieces)) {
    pc <- pieces
    terra::values(pc) <- data.frame(
      id = pieces$id,
      type = "piece",
      eco = pieces$eco,
      prov = pieces$prov,
      set = NA_character_,
      member = NA_character_,
      stringsAsFactors = FALSE
    )
    u <- rbind(ten, pc)
  }
  dup <- unique(u$id[duplicated(u$id)])
  if (length(dup)) {
    stop("unit ids are not unique: ", paste(sQuote(dup), collapse = ", "), call. = FALSE)
  }
  u
}

## Area (ellipsoidal km2), planar area (km2) and planar centroid of each feature.
.unitBasics <- function(v) {
  xy <- terra::crds(terra::centroids(v, inside = FALSE))
  data.frame(
    area = terra::expanse(v, unit = "km"),
    aplan = terra::expanse(v, transform = FALSE) / 1e6,
    x = xy[, 1],
    y = xy[, 2]
  )
}

## The vertices of each feature's convex hull, one matrix (x, y) per feature.
.unitHulls <- function(v) {
  g <- terra::geom(v)
  idx <- split(seq_len(nrow(g)), factor(g[, "geom"], levels = seq_len(nrow(v))))
  lapply(unname(idx), function(i) .hullPoints(list(g[i, c("x", "y"), drop = FALSE])))
}

## The convex hull vertices of the points in a list of matrices.
.hullPoints <- function(pts) {
  xy <- do.call(rbind, pts)
  xy[grDevices::chull(xy), , drop = FALSE]
}

## The compactness ratio of land of planar area `aplan` (km2) whose convex hull has vertices `h`:
## the area of the hull buffered by `d` (CRS units, metres) over `aplan`. A convex polygon buffered
## by `d` gains its perimeter times `d` and a disc of radius `d`.
.hullRatio <- function(h, aplan, d) {
  h <- h[grDevices::chull(h), , drop = FALSE]
  x <- h[, 1]
  y <- h[, 2]
  x2 <- c(x[-1], x[1])
  y2 <- c(y[-1], y[1])
  a <- abs(sum(x * y2 - x2 * y)) / 2
  p <- sum(sqrt((x2 - x)^2 + (y2 - y)^2))
  (a + p * d + pi * d^2) / 1e6 / aplan
}

## The smallest planar area (km2) a group can have and still meet the ratio: a disc of radius r
## meets it when ((r + d) / r)^2 <= ratio.
.minAreaForRatio <- function(lim) {
  if (lim$ratio <= 1) {
    return(Inf)
  }
  pi * (lim$buffer / 1000 / (sqrt(lim$ratio) - 1))^2
}

## The area, planar area and ratio of each part (1..k) of the features, by `part`.
.partSummary <- function(part, b, hulls, d) {
  k <- max(part)
  data.frame(
    area = vapply(seq_len(k), function(p) sum(b$area[part == p]), numeric(1)),
    ratio = vapply(
      seq_len(k),
      function(p) .hullRatio(.hullPoints(hulls[part == p]), sum(b$aplan[part == p]), d),
      numeric(1)
    )
  )
}

## The fewest parts (from `kmin`) into which features with basics `b`, hulls and adjacency `adj`
## grow such that each part is within the limits: `list(part, ok = TRUE)`. When no number works,
## features over `max_km2` still get `kmin` parts (`ok = FALSE`); otherwise `NULL`.
.searchSplit <- function(b, hulls, adj, lim, kmin) {
  n <- nrow(b)
  kmax <- min(n, floor(sum(b$aplan) / .minAreaForRatio(lim)))
  xy <- cbind(b$x, b$y)
  for (k in if (kmax >= kmin) seq.int(kmin, kmax) else integer(0)) {
    part <- .growInto(k, b$area, xy, adj)
    s <- .partSummary(part, b, hulls, lim$buffer)
    if (all(s$area <= lim$max & s$ratio <= lim$ratio)) {
      return(list(part = part, ok = TRUE))
    }
  }
  if (sum(b$area) > lim$max && kmin <= n) {
    return(list(part = .growInto(kmin, b$area, xy, adj), ok = FALSE))
  }
  NULL
}

## `k` parts grown from seeds spread farthest apart; features growth cannot reach (not joined by a
## border) go to the part of the nearest feature that it reached.
.growInto <- function(k, a, xy, adj) {
  part <- .growParts(a, xy, adj, .pickSeeds(k, a, xy, integer(0)))
  for (i in which(is.na(part))) {
    done <- which(!is.na(part))
    part[i] <- part[done[which.min(.dist2(xy[done, , drop = FALSE], xy[i, ]))]]
  }
  part
}

## Split each piece over a limit into the fewest contiguous parts that each meet the limits, along
## its ecodistrict (and grid) cells. Returns the units, each split piece replaced by its parts
## (`type` `"part"`, id `<piece id>_<j>`, `j` by descending area), and the log.
.splitPieces <- function(units, districts, lim, max_unit_km2, grid_m) {
  b <- .unitBasics(units)
  hulls <- .unitHulls(units)
  ratio <- vapply(
    seq_len(nrow(units)),
    function(i) .hullRatio(hulls[[i]], b$aplan[i], lim$buffer),
    numeric(1)
  )
  amin <- .minAreaForRatio(lim)
  kmin <- pmax(2L, ceiling(b$area / lim$max))
  ## pieces over a limit that can be split: over max_km2, or large enough for parts that meet the
  ## ratio
  todo <- which(
    units$type == "piece" & (b$area > lim$max | (ratio > lim$ratio & floor(b$aplan / amin) >= kmin))
  )
  log <- character(0)
  if (!length(todo)) {
    return(list(units = units, log = log))
  }
  dv <- .asRepairedVect(districts, terra::crs(units))
  new <- list()
  drop <- integer(0)
  for (i in todo) {
    cells <- .cutOnGrid(.cutByDistricts(units[i, c("eco", "prov")], dv), max_unit_km2, grid_m)
    cb <- .unitBasics(cells)
    ch <- .unitHulls(cells)
    res <- .searchSplit(cb, ch, .unitAdjacency(cells), lim, kmin[i])
    head <- sprintf("%s (%.0f km2, ratio %.2f)", units$id[i], b$area[i], ratio[i])
    if (is.null(res)) {
      log <- c(
        log,
        sprintf(
          "not split %s: no %d or more parts of its %d cells each meet the limits",
          head,
          kmin[i],
          nrow(cells)
        )
      )
      next
    }
    s <- .partSummary(res$part, cb, ch, lim$buffer)
    o <- order(-s$area)
    j <- match(res$part, o)
    cells$part <- j
    parts <- terra::aggregate(cells[, "part"], by = "part")
    parts <- parts[order(parts$part), ]
    terra::values(parts) <- data.frame(
      id = paste(units$id[i], seq_len(nrow(parts)), sep = "_"),
      type = "part",
      eco = units$eco[i],
      prov = units$prov[i],
      set = NA_character_,
      member = NA_character_,
      stringsAsFactors = FALSE
    )
    new <- c(new, list(parts))
    drop <- c(drop, i)
    log <- c(
      log,
      sprintf(
        "split %s into %d parts%s along %d cells: %s km2, ratios %s",
        head,
        nrow(parts),
        if (res$ok) "" else " (by area: not every part meets max_hull_ratio)",
        nrow(cells),
        paste(round(s$area[o]), collapse = "/"),
        paste(sprintf("%.2f", s$ratio[o]), collapse = "/")
      )
    )
  }
  if (length(drop)) {
    units <- do.call(rbind, c(list(units[-drop, ]), new))
  }
  list(units = units, log = log)
}

## Each sliver's unit: the one nearest the sliver's centroid (by distance to the unit's polygons;
## `terra::nearest()` would measure to their centroids). Returns the slivers with the unit `id` and
## their `area`.
.placeSlivers <- function(slivers, units) {
  s <- slivers[, "area"]
  s$id <- rep(NA_character_, nrow(s))
  if (nrow(s)) {
    from <- sf::st_as_sf(terra::centroids(s, inside = FALSE))
    s$id <- units$id[sf::st_nearest_feature(from, sf::st_as_sf(units))]
  }
  s
}

## One row per unit: `id`, `type`, `eco`, `zone` (ecozone), `prov`, `set`, `member`, `area`
## (ellipsoidal km2, its slivers included), `aplan` (planar km2), centroid `x`, `y` and a point
## inside the unit, `point_x`, `point_y` (rounded to whole CRS units).
.unitTable <- function(units, slivers, ecoProv) {
  st <- cbind(
    as.data.frame(units)[, c("id", "type", "eco", "prov", "set", "member")],
    .unitBasics(units)
  )
  inside <- round(terra::crds(terra::centroids(units, inside = TRUE)))
  st$point_x <- inside[, 1]
  st$point_y <- inside[, 2]
  if (nrow(slivers)) {
    add <- tapply(slivers$area, slivers$id, sum)
    i <- match(names(add), st$id)
    st$area[i] <- st$area[i] + add
  }
  st$zone <- .ecozone(unname(ecoProv[st$eco]))
  st
}

## The ecozone of AAFC ecoprovince codes: the part before the first ".".
.ecozone <- function(code) {
  sub("\\..*$", "", code)
}

## Whether two ecoregions may share a group, for every pair of the ecoregions in `eco`: the same
## ecoregion, the same ecozone, or a pair in `pairs`.
.compatMatrix <- function(eco, zone, pairs) {
  e <- sort(unique(eco), method = "radix")
  z <- zone[match(e, eco)]
  m <- outer(z, z, function(a, b) !is.na(a) & !is.na(b) & a == b)
  dimnames(m) <- list(e, e)
  diag(m) <- TRUE
  p <- pairs[pairs$ecoregion_a %in% e & pairs$ecoregion_b %in% e, , drop = FALSE]
  m[cbind(p$ecoregion_a, p$ecoregion_b)] <- TRUE
  m[cbind(p$ecoregion_b, p$ecoregion_a)] <- TRUE
  m
}

## Neighbours of each unit: units whose shared border is longer than about `4 * tol` (a `tol`
## buffer overlaps them by more than `4 * tol^2`), or that overlap; units meeting only at a corner
## are not neighbours. Only pairs whose buffers intersect are overlaid. With `edges = TRUE` the
## result carries `attr(, "edges")`: one row per neighbour pair (`i < j`) with `w`, the buffer
## overlap (m2), which is about the shared border's length times `tol`.
.unitAdjacency <- function(u, tol = 1, edges = FALSE) {
  n <- nrow(u)
  out <- rep(list(integer(0)), n)
  if (edges) {
    attr(out, "edges") <- data.frame(i = integer(0), j = integer(0), w = numeric(0))
  }
  if (n < 2L) {
    return(out)
  }
  v <- u
  terra::values(v) <- NULL
  b <- terra::buffer(v, tol, quadsegs = 1L)
  pr <- terra::relate(b, v, "intersects", pairs = TRUE)
  pr <- pr[pr[, 1L] < pr[, 2L], , drop = FALSE]
  if (!nrow(pr)) {
    return(out)
  }
  shared <- vapply(
    seq_len(nrow(pr)),
    function(k) {
      x <- terra::intersect(b[pr[k, 1L]], v[pr[k, 2L]])
      if (nrow(x)) sum(terra::expanse(x, transform = FALSE)) else 0
    },
    numeric(1)
  )
  keep <- shared > 4 * tol^2
  i <- c(pr[keep, 1L], pr[keep, 2L])
  j <- c(pr[keep, 2L], pr[keep, 1L])
  adj <- lapply(unname(split(j, factor(i, levels = seq_len(n)))), function(x) sort(unique(x)))
  if (edges) {
    attr(adj, "edges") <- data.frame(i = pr[keep, 1L], j = pr[keep, 2L], w = shared[keep])
  }
  adj
}

## Connected components (numbered 1, 2, ...) of the units, by `adj`.
.components <- function(adj) {
  comp <- rep(NA_integer_, length(adj))
  id <- 0L
  for (s in seq_along(adj)) {
    if (!is.na(comp[s])) {
      next
    }
    id <- id + 1L
    comp[s] <- id
    queue <- s
    while (length(queue)) {
      nb <- adj[[queue[1L]]]
      queue <- queue[-1L]
      nb <- nb[is.na(comp[nb])]
      comp[nb] <- id
      queue <- c(queue, nb)
    }
  }
  comp
}

## `adj` restricted to the units `m`, renumbered 1..length(m).
.subAdjacency <- function(adj, m) {
  lapply(adj[m], function(x) {
    y <- match(x, m)
    y[!is.na(y)]
  })
}

.dist2 <- function(m, p) {
  (m[, 1] - p[1])^2 + (m[, 2] - p[2])^2
}

## Seeds: `fixed`, then farthest-point picks among centroids until `k`; with none fixed, the first
## seed is the feature farthest from the area-weighted centre.
.pickSeeds <- function(k, a, xy, fixed) {
  seeds <- fixed
  if (!length(seeds)) {
    seeds <- which.max(.dist2(xy, colSums(xy * a) / sum(a)))
  }
  dmin <- Reduce(pmin, lapply(seeds, function(s) .dist2(xy, xy[s, ])))
  repeat {
    pool <- setdiff(seq_along(a), seeds)
    if (length(seeds) >= k || !length(pool)) {
      break
    }
    s <- pool[which.max(dmin[pool])]
    seeds <- c(seeds, s)
    dmin <- pmin(dmin, .dist2(xy, xy[s, ]))
  }
  seeds
}

## Region growing: the smallest part with an unassigned neighbour takes the neighbour whose centroid
## is nearest the part's area-weighted centroid. Returns the part index (into `seeds`) of each
## feature, `NA` where growth never reached.
.growParts <- function(a, xy, adj, seeds) {
  part <- rep(NA_integer_, length(a))
  part[seeds] <- seq_along(seeds)
  pa <- a[seeds]
  sw <- xy[seeds, , drop = FALSE] * a[seeds]
  frontier <- lapply(seeds, function(s) adj[[s]])
  repeat {
    frontier <- lapply(frontier, function(f) f[is.na(part[f])])
    open <- which(lengths(frontier) > 0L)
    if (!length(open)) {
      break
    }
    p <- open[which.min(pa[open])]
    f <- frontier[[p]]
    u <- f[which.min(.dist2(xy[f, , drop = FALSE], sw[p, ] / pa[p]))]
    part[u] <- p
    pa[p] <- pa[p] + a[u]
    sw[p, ] <- sw[p, ] + xy[u, ] * a[u]
    frontier[[p]] <- unique(c(frontier[[p]], adj[[u]]))
  }
  part
}

## The starting groups: each tenure set's units together, every other unit alone. Returns the units
## of each group (`members`), its `label` (the set's name, or the unit id) and its `set`.
.startGroups <- function(st) {
  sets <- sort(unique(st$set[!is.na(st$set)]), method = "radix")
  alone <- which(is.na(st$set))
  list(
    members = c(lapply(sets, function(s) which(st$set %in% s)), as.list(alone)),
    label = c(sets, st$id[alone]),
    set = c(sets, rep(NA_character_, length(alone)))
  )
}

## Split each tenure set over a limit into the fewest groups of whole tenures that each meet the
## limits (grown over the tenures' shared borders; a tenure apart goes to the nearest part).
.splitTenureSets <- function(start, st, hulls, adj, lim) {
  members <- list()
  label <- character(0)
  log <- character(0)
  for (g in seq_along(start$members)) {
    m <- start$members[[g]]
    keep <- TRUE
    if (!is.na(start$set[g])) {
      a <- sum(st$area[m])
      r <- .hullRatio(.hullPoints(hulls[m]), sum(st$aplan[m]), lim$buffer)
      head <- sprintf("%s (%.0f km2, ratio %.2f)", start$label[g], a, r)
      if (a > lim$max || r > lim$ratio) {
        res <- NULL
        if (length(m) < 2L) {
          log <- c(log, sprintf("not split %s: one tenure, which is never cut", head))
        } else {
          kmin <- max(2L, ceiling(a / lim$max))
          b <- st[m, c("area", "aplan", "x", "y")]
          res <- .searchSplit(b, hulls[m], .subAdjacency(adj, m), lim, kmin)
          if (is.null(res)) {
            log <- c(
              log,
              sprintf(
                "not split %s: no %d or more groups of its %d tenures each meet the limits",
                head,
                kmin,
                length(m)
              )
            )
          }
        }
        if (!is.null(res)) {
          s <- .partSummary(res$part, b, hulls[m], lim$buffer)
          o <- order(-s$area)
          parts <- lapply(o, function(p) m[res$part == p])
          members <- c(members, parts)
          label <- c(label, paste0(start$label[g], "/", seq_along(o)))
          keep <- FALSE
          log <- c(
            log,
            sprintf(
              "split %s into %d parts of whole tenures%s: %s km2, ratios %s",
              head,
              length(o),
              if (res$ok) "" else " (by area: not every part meets max_hull_ratio)",
              paste(round(s$area[o]), collapse = "/"),
              paste(sprintf("%.2f", s$ratio[o]), collapse = "/")
            )
          )
        }
      }
    }
    if (keep) {
      members <- c(members, list(m))
      label <- c(label, start$label[g])
    }
  }
  list(groups = list(members = members, label = label), log = log)
}

## The dominant ecoregion of named areas by ecoregion: the largest, ties by name.
.dominant <- function(a) {
  names(a)[order(-a, names(a), method = "radix")][1L]
}

## Areas by ecoregion summed over a vector of units, as a named numeric vector.
.ecoAreas <- function(eco, area) {
  s <- tapply(area, eco, sum)
  stats::setNames(as.vector(s), names(s))
}

## Merge the groups (see build_studyarea_partition()): compatible merges, smallest eligible group
## first, then the fragment fallback. `adj` carries the units' shared-border `edges`; `units`
## (the unit polygons) give the distance to the nearest group for a fragment with no neighbour.
## Returns the units of each final group and the log of merges and of the groups left under
## `small_km2`.
.mergeGroups <- function(groups, st, hulls, adj, units, cm, lim) {
  mem <- groups$members
  n <- length(mem)
  lab <- groups$label
  lead <- lab
  leadArea <- vapply(mem, function(m) sum(st$area[m]), numeric(1))
  nstart <- rep(1L, n)
  area <- leadArea
  aplan <- vapply(mem, function(m) sum(st$aplan[m]), numeric(1))
  hull <- lapply(mem, function(m) .hullPoints(hulls[m]))
  ratio <- mapply(.hullRatio, hull, aplan, MoreArgs = list(d = lim$buffer))
  ecoArea <- lapply(mem, function(m) .ecoAreas(st$eco[m], st$area[m]))
  dom <- vapply(ecoArea, .dominant, character(1))
  ug <- integer(nrow(st))
  for (g in seq_len(n)) {
    ug[mem[[g]]] <- g
  }
  nb <- lapply(seq_len(n), function(g) setdiff(unique(ug[unlist(adj[mem[[g]]])]), g))
  alive <- rep(TRUE, n)
  log <- character(0)
  cache <- new.env(hash = TRUE)
  ## a merge of groups i and j: compatible when their dominant ecoregions are in one ecozone or a pair
  pairOf <- function(i, j) {
    key <- paste(min(i, j), max(i, j))
    v <- cache[[key]]
    if (is.null(v)) {
      h <- .hullPoints(list(hull[[i]], hull[[j]]))
      v <- list(
        ok = cm[dom[i], dom[j]],
        area = area[i] + area[j],
        ratio = .hullRatio(h, aplan[i] + aplan[j], lim$buffer),
        hull = h
      )
      assign(key, v, envir = cache)
    }
    v
  }
  ## group g's best compatible merge, or NULL: under small_km2, into the neighbour giving the lowest
  ## ratio within both limits; else (or failing that) for compactness, when g or the neighbour is
  ## over max_hull_ratio and the merged group is more compact than both, within max_km2
  bestFor <- function(g) {
    best <- NULL
    for (k in nb[[g]]) {
      v <- pairOf(g, k)
      if (!v$ok || v$area > lim$max) {
        next
      }
      small <- area[g] < lim$small && v$ratio <= lim$ratio
      compact <- max(ratio[g], ratio[k]) > lim$ratio && v$ratio < min(ratio[g], ratio[k])
      if (!small && !compact) {
        next
      }
      better <- is.null(best) ||
        (small && best$rule != "small") ||
        ((small == (best$rule == "small")) && v$ratio < best$v$ratio)
      if (better) {
        best <- list(j = k, v = v, rule = if (small) "small" else "more compact")
      }
    }
    best
  }
  doMerge <- function(i, j, v, rule) {
    k <- length(mem) + 1L
    mem[[k]] <<- c(mem[[i]], mem[[j]])
    area[k] <<- v$area
    aplan[k] <<- aplan[i] + aplan[j]
    hull[[k]] <<- v$hull
    ratio[k] <<- v$ratio
    ecoArea[[k]] <<- .ecoAreas(names(c(ecoArea[[i]], ecoArea[[j]])), c(ecoArea[[i]], ecoArea[[j]]))
    dom[k] <<- .dominant(ecoArea[[k]])
    ug[mem[[k]]] <<- k
    nb[[k]] <<- setdiff(union(nb[[i]], nb[[j]]), c(i, j))
    for (q in nb[[k]]) {
      nb[[q]] <<- c(setdiff(nb[[q]], c(i, j)), k)
    }
    alive[c(i, j)] <<- FALSE
    alive[k] <<- TRUE
    nstart[k] <<- nstart[i] + nstart[j]
    big <- if (leadArea[i] >= leadArea[j]) i else j
    lead[k] <<- lead[big]
    leadArea[k] <<- leadArea[big]
    lab[k] <<- sprintf("%s +%d", lead[k], nstart[k] - 1L)
    log <<- c(
      log,
      sprintf(
        "merge (%s): %s (%.0f km2, ratio %.2f) + %s (%.0f km2, ratio %.2f) -> %.0f km2, ratio %.2f",
        rule,
        lab[i],
        area[i],
        ratio[i],
        lab[j],
        area[j],
        ratio[j],
        area[k],
        ratio[k]
      )
    )
    k
  }
  bySize <- function(g) g[order(area[g], lab[g], method = "radix")]
  ## compatible merges: always the smallest group that has one
  repeat {
    pick <- NULL
    for (g in bySize(which(alive))) {
      best <- bestFor(g)
      if (!is.null(best)) {
        pick <- c(list(i = g), best)
        break
      }
    }
    if (is.null(pick)) {
      break
    }
    doMerge(pick$i, pick$j, pick$v, pick$rule)
  }
  for (g in bySize(which(alive & area < lim$small))) {
    why <- "no neighbour"
    if (length(nb[[g]])) {
      vs <- lapply(nb[[g]], function(k) pairOf(g, k))
      ok <- vapply(vs, function(v) v$ok, logical(1))
      why <- "no compatible neighbour"
      if (any(ok)) {
        best <- vs[ok][[which.min(vapply(vs[ok], function(v) v$ratio, numeric(1)))]]
        why <- sprintf("limits (best merge %.0f km2, ratio %.2f)", best$area, best$ratio)
      }
    }
    log <- c(log, sprintf("%s (%.0f km2) left alone: %s", lab[g], area[g], why))
  }
  ## fragments: a group under min_km2 joins the neighbour it shares the most border with, whatever
  ## its ecoregions; with no neighbour, the nearest group
  edges <- attr(adj, "edges")
  repeat {
    frag <- bySize(which(alive & area < lim$min))
    if (!length(frag) || sum(alive) < 2L) {
      break
    }
    g <- frag[1L]
    how <- "most border"
    if (length(nb[[g]])) {
      e <- edges[ug[edges$i] == g | ug[edges$j] == g, , drop = FALSE]
      other <- ifelse(ug[e$i] == g, ug[e$j], ug[e$i])
      w <- tapply(e$w[other != g], other[other != g], sum)
      cand <- as.integer(names(w))
      k <- cand[order(-w, lab[cand], method = "radix")][1L]
    } else {
      how <- "nearest"
      others <- which(alive[ug] & ug != g)
      d <- terra::distance(units[mem[[g]], ], units[others, ])
      k <- ug[others[which.min(apply(d, 2L, min))]]
    }
    doMerge(g, k, pairOf(g, k), paste("fallback,", how))
  }
  list(groups = mem[alive], log = log)
}

## Per group (units `mem`): the kept tenure-set name (`kept`, `NA` if none), the dominant
## ecoregion (`eco`) and its `token`, the dominant `province`, the area-weighted centroid `x`, `y`,
## `area` and compactness `ratio`.
.groupFacts <- function(mem, st, hulls, lim) {
  top <- function(v, w) {
    s <- tapply(w, v, sum)
    names(s)[order(-s, names(s), method = "radix")][1L]
  }
  out <- lapply(mem, function(m) {
    sets <- unique(st$set[m][!is.na(st$set[m])])
    loose <- any(st$type[m] == "tenure" & is.na(st$set[m]))
    whole <- length(sets) == 1L && all(which(st$set %in% sets) %in% m)
    eco <- top(st$eco[m], st$area[m])
    token <- .regionName(.ecoAreas(st$eco[m], st$area[m]))
    data.frame(
      kept = if (whole && !loose && identical(sets, token)) sets else NA_character_,
      eco = eco,
      token = token,
      province = top(ifelse(is.na(st$prov[m]), "NA", st$prov[m]), st$area[m]),
      x = sum(st$x[m] * st$aplan[m]) / sum(st$aplan[m]),
      y = sum(st$y[m] * st$aplan[m]) / sum(st$aplan[m]),
      area = sum(st$area[m]),
      ratio = .hullRatio(.hullPoints(hulls[m]), sum(st$aplan[m]), lim$buffer),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

## The name of a group's regions, from its land by ecoregion `area` (named): the ecoregions holding
## at least `min_share` of it, largest first, at most `max_n`, joined by `.joinRegionNames()`; the
## largest alone if none does. Over `max_chars`, the smallest named ecoregion is dropped.
.regionName <- function(area, min_share = 0.2, max_n = 3L, max_chars = 40L) {
  area <- area[order(-area, names(area), method = "radix")]
  sel <- names(area)[area / sum(area) >= min_share]
  sel <- if (length(sel)) utils::head(sel, max_n) else names(area)[1L]
  repeat {
    name <- .joinRegionNames(sel)
    if (nchar(name) <= max_chars || length(sel) == 1L) {
      return(name)
    }
    sel <- sel[-length(sel)]
  }
}

## Ecoregion names joined into one token: trailing words all share written once after the distinct
## leading parts ("Peace Lowland", "Wabasca Lowland" -> "PeaceWabascaLowland"), the leading parts
## dropped when they are all directions ("Eastern/Western Continental Ranges" ->
## "ContinentalRanges") or when one name is the shared part itself ("Hudson Bay Lowland", "Coastal
## Hudson Bay Lowland" -> "HudsonBayLowland"); else the names' tokens one after another.
.joinRegionNames <- function(x) {
  words <- lapply(strsplit(x, "[[:space:]-]+"), .groupToken)
  if (length(words) == 1L) {
    return(paste(words[[1L]], collapse = ""))
  }
  ## the longest run of trailing words that every name shares
  k <- 0L
  while (all(lengths(words) > k)) {
    last <- vapply(words, function(w) w[length(w) - k], character(1))
    if (length(unique(last)) != 1L) {
      break
    }
    k <- k + 1L
  }
  if (k == 0L) {
    return(paste(unlist(words), collapse = ""))
  }
  shared <- paste(utils::tail(words[[1L]], k), collapse = "")
  leads <- lapply(words, function(w) w[seq_len(length(w) - k)])
  directions <- c("Eastern", "Western", "Northern", "Southern", "Central")
  if (
    any(lengths(leads) == 0L) || all(vapply(leads, function(w) all(w %in% directions), logical(1)))
  ) {
    return(shared)
  }
  paste0(paste(unlist(leads), collapse = ""), shared)
}

## Group names (see build_studyarea_partition()) from `kept`, `token`, `province`, `x`, `y` and
## `area`, one row per group.
.nameGroups <- function(g) {
  name <- g$kept
  free <- is.na(name)
  uses <- table(c(g$token[free], intersect(g$kept[!free], g$token[free])))
  base <- g$token
  shared <- free & as.vector(uses[g$token]) > 1L
  shared[is.na(shared)] <- FALSE
  base[shared] <- paste0(g$token[shared], g$province[shared])
  for (nm in unique(base[free])) {
    i <- which(free & base == nm)
    if (length(i) == 2L) {
      dx <- g$x[i[2]] - g$x[i[1]]
      dy <- g$y[i[2]] - g$y[i[1]]
      suffix <- if (abs(dy) >= abs(dx)) {
        ifelse(g$y[i] == max(g$y[i]), "N", "S")
      } else {
        ifelse(g$x[i] == max(g$x[i]), "E", "W")
      }
      base[i] <- paste0(nm, suffix)
    } else if (length(i) > 2L) {
      o <- order(-g$area[i], g$x[i], g$y[i])
      base[i[o]] <- paste0(nm, seq_along(i))
    }
  }
  name[free] <- base[free]
  dup <- unique(name[duplicated(name)])
  if (length(dup)) {
    stop(
      "study-area group names are not unique: ",
      paste(sQuote(dup), collapse = ", "),
      call. = FALSE
    )
  }
  name
}

## The proposal: one row per unit, sorted by group, then tenures, pieces and parts, then by
## descending area.
.proposalTable <- function(st, group) {
  p <- data.frame(
    unit_id = st$id,
    group = group,
    unit_type = st$type,
    ecoregion = st$eco,
    ecozone = st$zone,
    province = st$prov,
    area_km2 = st$area,
    point_x = st$point_x,
    point_y = st$point_y,
    stringsAsFactors = FALSE
  )
  rank <- match(p$unit_type, c("tenure", "piece", "part"))
  p <- p[order(p$group, rank, -p$area_km2, p$unit_id, method = "radix"), ]
  rownames(p) <- NULL
  p
}

## The rule breaks of each group of the assignment `group` (one per unit): not contiguous (more than
## one connected piece of `min_km2` or more: fragments may lie apart), a unit of `min_km2` or more
## whose ecoregion is not compatible with the group's dominant ecoregion, over max_km2 or
## max_hull_ratio. A character vector named by group.
.groupProblems <- function(group, st, hulls, adj, cm, lim) {
  out <- character(0)
  for (g in sort(unique(group), method = "radix")) {
    m <- which(group == g)
    p <- character(0)
    comp <- .components(.subAdjacency(adj, m))
    np <- sum(tapply(st$area[m], comp, sum) >= lim$min)
    if (np > 1L) {
      p <- c(p, sprintf("not contiguous (%d pieces)", np))
    }
    d <- .dominant(.ecoAreas(st$eco[m], st$area[m]))
    e <- sort(unique(st$eco[m][st$area[m] >= lim$min]), method = "radix")
    bad <- e[!cm[d, e]]
    if (length(bad)) {
      p <- c(
        p,
        sprintf(
          "ecoregions not compatible with its dominant %s: %s",
          d,
          paste(bad, collapse = ", ")
        )
      )
    }
    a <- sum(st$area[m])
    r <- .hullRatio(.hullPoints(hulls[m]), sum(st$aplan[m]), lim$buffer)
    if (a > lim$max) {
      p <- c(p, sprintf("over max_km2 (%.0f km2)", a))
    }
    if (r > lim$ratio) {
      p <- c(p, sprintf("hull ratio %.2f over max_hull_ratio", r))
    }
    if (length(p)) {
      out[g] <- paste(p, collapse = "; ")
    }
  }
  out
}

## The tenure members' tiles must hold them whole: stop unless each member (`fma_name`, `tile`) has
## at most `tol_km2` of its area outside the tile named `tile`. Land also in another tile, where
## another group's tenure overlaps it, does not count against it.
.checkTenuresWhole <- function(members, tiles, tol_km2 = 0.01) {
  m <- .asRepairedVect(members)
  t <- .asRepairedVect(tiles, terra::crs(m))
  outside <- vapply(
    seq_len(nrow(m)),
    function(i) {
      own <- t[t$group %in% m$tile[i], ]
      rest <- if (nrow(own)) terra::erase(m[i, ], own) else m[i, ]
      if (nrow(rest)) sum(terra::expanse(rest, unit = "km")) else 0
    },
    numeric(1)
  )
  bad <- which(outside > tol_km2)
  if (length(bad)) {
    stop(
      "tenure(s) not whole in their tile: ",
      paste(
        sprintf("%s (tile %s): %.2f km2 outside it", m$fma_name[bad], m$tile[bad], outside[bad]),
        collapse = "; "
      ),
      call. = FALSE
    )
  }
  invisible(outside)
}

## The members the crosswalk dropped, their area and the tile each went to.
.droppedMembers <- function(members) {
  i <- which(members$dropped)
  data.frame(
    fma_name = members$fma_name[i],
    area_km2 = terra::expanse(members, unit = "km")[i],
    tile = members$tile[i],
    stringsAsFactors = FALSE
  )
}

## Every ecoregion with at least `min_km2` of land in each tile (ignoring slivers along shared
## lines), sorted and joined by ", ".
.tileEcoregions <- function(tiles, ecoV, min_km2 = 0.01) {
  ov <- terra::intersect(tiles[, "group"], ecoV)
  ov <- ov[terra::expanse(ov, unit = "km") >= min_km2, ]
  vapply(
    tiles$group,
    function(g) paste(sort(unique(ov$eco[ov$group == g]), method = "radix"), collapse = ", "),
    character(1),
    USE.NAMES = FALSE
  )
}

## The tiles of the assignment `group` (one per unit): units and their slivers dissolved by group.
.partitionTiles <- function(units, slivers, st, group, hulls, crosswalk, ecoV, ecoProv, lim) {
  v <- units[, "id"]
  v$group <- group[match(v$id, st$id)]
  if (nrow(slivers)) {
    s <- slivers[, "id"]
    s$group <- group[match(s$id, st$id)]
    v <- rbind(v, s)
  }
  g <- terra::aggregate(v[, "group"], by = "group")[, "group"]
  g <- g[order(g$group, method = "radix"), ]
  mem <- lapply(g$group, function(x) which(group == x))
  facts <- .groupFacts(mem, st, hulls, lim)
  shorts <- vapply(
    mem,
    function(m) {
      cw <- crosswalk$name_short[crosswalk$fma_name %in% st$member[m]]
      paste(sort(cw, method = "radix"), collapse = ", ")
    },
    character(1)
  )
  provs <- vapply(
    mem,
    function(m) paste(sort(unique(stats::na.omit(st$prov[m])), method = "radix"), collapse = ", "),
    character(1)
  )
  tiles <- sf::st_sf(
    group = g$group,
    eco_unit = facts$eco,
    ecoprovince = unname(ecoProv[facts$eco]),
    ecoregions = .tileEcoregions(g, ecoV),
    tenured = vapply(mem, function(m) any(!is.na(st$set[m])), logical(1)),
    members = shorts,
    units = lengths(mem),
    hull_ratio = facts$ratio,
    provinces = provs,
    area_km2 = terra::expanse(g, unit = "km"),
    geometry = sf::st_geometry(sf::st_as_sf(g))
  )
  rownames(tiles) <- NULL
  tiles
}

## Cut `land` along the `districts` lines; land outside every district is kept as it is.
.cutByDistricts <- function(land, districts) {
  if (!nrow(land)) {
    return(land)
  }
  cols <- names(land)
  d <- .asRepairedVect(districts, terra::crs(land))
  d <- d[terra::is.related(d, land, "intersects"), ]
  if (!nrow(d)) {
    return(.singleParts(land))
  }
  terra::values(d) <- NULL
  d$district <- seq_len(nrow(d))
  inside <- terra::intersect(land, d)[, cols]
  outside <- terra::erase(land, terra::aggregate(d))
  .singleParts(if (nrow(outside)) rbind(inside, outside[, cols]) else inside)
}

## Single polygons with positive area, so every unit is one connected piece.
.singleParts <- function(x) {
  x <- terra::disagg(x)
  x[terra::expanse(x, unit = "km") > 0, ]
}

## Cut each unit over `max_km2` on a `step` grid anchored at the CRS origin.
.cutOnGrid <- function(units, max_km2, step) {
  if (!nrow(units)) {
    return(units)
  }
  cols <- names(units)
  big <- terra::expanse(units, unit = "km") > max_km2
  if (!any(big)) {
    return(units)
  }
  cut <- lapply(which(big), function(i) {
    u <- units[i, ]
    terra::intersect(u, .gridOver(u, step))[, cols]
  })
  .singleParts(do.call(rbind, c(list(units[!big, ]), cut)))
}

## Square polygons of side `step` covering `x`, on the lattice of multiples of `step`.
.gridOver <- function(x, step) {
  e <- terra::ext(x)
  lo <- floor(c(terra::xmin(e), terra::ymin(e)) / step) * step
  hi <- ceiling(c(terra::xmax(e), terra::ymax(e)) / step) * step
  r <- terra::rast(terra::ext(lo[1], hi[1], lo[2], hi[2]), resolution = step, crs = terra::crs(x))
  terra::values(r) <- seq_len(terra::ncell(r))
  g <- terra::as.polygons(r)
  terra::values(g) <- NULL
  g$cell <- seq_len(nrow(g))
  g
}

## ---- the cached partition of the LandWeb area ------------------------------------------------------

#' The study-area partition of the LandWeb area, built once and cached
#'
#' Assembles the inputs of [build_studyarea_partition()] from the packaged prep helpers, builds the
#' partition and keeps it under `destinationPath` as `studyAreaPartition.gpkg` (layer `tiles`) with a
#' sidecar `studyAreaPartition.json`. The sidecar holds the md5 of every input file (the LTHFC maps,
#' the tenure layer, the ecoregion, ecoprovince and ecodistrict layers and the province layer), every
#' parameter (the `groups` and `pairs` tables by the md5 of their content), the target CRS, the
#' version of this package (a fix to the builder changes the tiles), the crosswalk the tiles were
#' built from, and the builder's attributes `proposal`, `log`, `over_limits` and `dropped_members`.
#' A later call returns the cached partition, with that crosswalk, when the input files, parameters,
#' CRS and version are the same, and rebuilds it when any differs or the cache cannot be read. Each
#' build makes the crosswalk afresh from the tenure and ecoregion layers rather than reading
#' `studyAreaCrosswalk.rds`, which is checked only for its columns. Both files are written under
#' temporary names and renamed into place. Calls that start at the same time on a cold cache each
#' build; build once before running branches in parallel.
#'
#' The inputs are:
#'
#' - the area: the outline of the LTHFC map with the v8c areas added back
#'   (`landweb_area(polygonClean(landweb_lthfc(addBack = TRUE)))`), clipped to `jurisdictions`
#'   with the `Province` layer of [nationalReportingLayers()]. Land of the area in other provinces
#'   and territories (Ontario, Nunavut and Yukon) gets no tile; it is simulated only inside the
#'   buffers of neighbouring groups;
#' - the tenures: every tenure whose member identity is in `jurisdictions`, and the crosswalk
#'   ([studyAreaCrosswalk()]) rows of those tenures. A group whose tenures are all elsewhere (the
#'   Ontario groups) has no tenure set. Every tenure in the jurisdictions counts as a partner tenure
#'   for now, including a few that are not;
#' - the ecoregions, ecodistricts and ecoprovinces ([prepEcoregionLayer()], [prepEcodistrictLayer()]
#'   and [prepEcoprovinceLayer()], field `ECOPROVINC`), and the provinces and territories of
#'   `jurisdictions` (the `Province` layer, field `Name`), whose borders cut the untenured land.
#'
#' `targetCRS` must be a projected CRS in metres: a longitude/latitude CRS is an error, raised
#' before anything is read.
#'
#' @inheritParams prepFMAs
#' @param jurisdictions the two-letter codes of the provinces and territories that get tiles, as in
#'   the `Province` layer of [nationalReportingLayers()]. Default `c("AB", "BC", "SK", "MB", "NT")`.
#' @param ... parameters of [build_studyarea_partition()]: `groups`, `pairs`, `eco_field`,
#'   `ecoprovince_field`, `province_field`, `exclude`, the limits `small_km2`, `min_km2`, `max_km2`
#'   and `max_hull_ratio`, `hull_buffer_m`, `sliver_km2`, `max_unit_km2` and `grid_m`. A value that
#'   differs from the cached partition's rebuilds it; `groups` and `pairs` (a table or a CSV path)
#'   count by their content.
#' @param cache read and write the cache? `FALSE` always builds and writes nothing.
#'
#' @return As [build_studyarea_partition()]: a list with `tiles` (`sf`) and `crosswalk` (the crosswalk
#'   of the tenures in `jurisdictions` that the tiles were built from), and attributes `proposal`,
#'   `log`, `over_limits` and `dropped_members`.
#'
#' @export
studyAreaPartition <- function(
  destinationPath,
  targetCRS = LandWebCRS,
  jurisdictions = c("AB", "BC", "SK", "MB", "NT"),
  ...,
  cache = TRUE
) {
  .stopIfLonLat(targetCRS, "`targetCRS`")
  params <- .partitionParams(jurisdictions, ...)
  gpkg <- file.path(destinationPath, "studyAreaPartition.gpkg")
  sidecar <- file.path(destinationPath, "studyAreaPartition.json")
  key <- list(
    inputs = .partitionInputMd5(destinationPath),
    params = c(
      .partitionParamText(params),
      crs = sf::st_crs(targetCRS)$wkt,
      LandWebUtils = .partitionVersion()
    )
  )
  if (cache && file.exists(gpkg) && file.exists(sidecar)) {
    ## a sidecar or geopackage that cannot be read (a write cut off, or another process writing)
    ## is a cache that does not match
    meta <- tryCatch(jsonlite::read_json(sidecar, simplifyVector = TRUE), error = function(e) NULL)
    if (!is.null(meta) && length(key$inputs) && .sameKey(meta, key)) {
      hit <- tryCatch(.readPartition(gpkg, meta), error = function(e) NULL)
      if (!is.null(hit)) {
        return(hit)
      }
    }
    message(
      "The cached study-area partition at '",
      gpkg,
      "' was built from other input files, parameters, CRS or package version, or cannot be read; ",
      "rebuilding."
    )
  }
  inputs <- .partitionInputs(destinationPath, targetCRS, params$jurisdictions)
  out <- do.call(
    build_studyarea_partition,
    c(inputs, params[setdiff(names(params), "jurisdictions")])
  )
  if (cache) {
    ## the md5s are taken again: the first build downloads the inputs this call did not yet see
    key$inputs <- .partitionInputMd5(destinationPath)
    .writePartition(out, gpkg, sidecar, key)
  }
  out
}

## The parameters of a partition: `jurisdictions` (sorted) and every builder parameter that is not
## an input layer, from `...` or else the builder's default.
.partitionParams <- function(jurisdictions, ...) {
  dots <- list(...)
  builder <- formals(build_studyarea_partition)
  own <- setdiff(
    names(builder),
    c("area", "eco", "tenures", "crosswalk", "districts", "ecoprovinces", "provinces")
  )
  unnamed <- length(dots) && (is.null(names(dots)) || !all(nzchar(names(dots))))
  bad <- setdiff(names(dots), own)
  if (unnamed || length(bad)) {
    stop(
      "unused argument(s) to `studyAreaPartition()`: ",
      paste(sQuote(c(bad, if (unnamed) "(unnamed)")), collapse = ", "),
      ". Its parameters are ",
      paste(sQuote(own), collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  ## defaults are evaluated in this package (`pairs` calls an internal function)
  vals <- lapply(builder[own], eval, envir = topenv())
  vals[names(dots)] <- dots
  c(list(jurisdictions = sort(unique(jurisdictions), method = "radix")), vals)
}

## Each parameter as one string, so that `Inf` and vectors survive a round trip through JSON; the
## `groups` and `pairs` tables as the md5 of their content (`"none"` for no table).
.partitionParamText <- function(params) {
  out <- vapply(params, function(v) paste(as.character(v), collapse = ", "), character(1))
  if ("groups" %in% names(params)) {
    out[["groups"]] <- .tableMd5(params$groups, .readGroupsTable)
  }
  if ("pairs" %in% names(params)) {
    out[["pairs"]] <- .tableMd5(params$pairs, .readGroupPairs)
  }
  out
}

## The md5 of a table (a data.frame or a CSV path) as `read` normalises it, so the same content
## gives the same key whatever its order, extra columns or source; `"none"` for `NULL`.
.tableMd5 <- function(x, read) {
  if (is.null(x)) {
    return("none")
  }
  f <- tempfile(fileext = ".csv")
  on.exit(unlink(f), add = TRUE)
  utils::write.csv(read(x), f, row.names = FALSE)
  unname(as.character(tools::md5sum(f)))
}

## The input files whose content the partition depends on: the shapefile parts of every layer
## `.partitionInputs()` reads, under `destinationPath`. A layer not downloaded yet has no files.
.partitionInputFiles <- function(destinationPath) {
  shp <- "\\.(shp|dbf|shx|prj|cpg)$"
  where <- list(
    c("lthfc", shp),
    c(.fmaDriveId, shp),
    c("Ecoregions", shp),
    c("Ecoprovinces", shp),
    c("Ecodistricts", shp),
    ## the CanVec archive holds one shapefile per feature type; only the province layer is read
    c(.slug(.provinceLayerKey), paste0("^", .provinceLayerName, "\\.(shp|dbf|shx|prj|cpg)$"))
  )
  unlist(lapply(where, function(w) {
    dir <- file.path(destinationPath, w[[1L]])
    if (!dir.exists(dir)) {
      return(character(0))
    }
    list.files(dir, pattern = w[[2L]], recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  }))
}

## The md5 of each input file, named by its path relative to `destinationPath` and sorted by name.
.partitionInputMd5 <- function(destinationPath) {
  files <- .partitionInputFiles(destinationPath)
  if (!length(files)) {
    return(character(0))
  }
  md5 <- as.character(tools::md5sum(files))
  names(md5) <- as.character(fs::path_rel(files, destinationPath))
  md5[order(names(md5), method = "radix")]
}

## Does the sidecar read from disk (`meta`) hold the same input md5s and parameters as `key`?
.sameKey <- function(meta, key) {
  inputs <- unlist(meta$inputs)
  params <- unlist(meta$params)
  identical(inputs[order(names(inputs), method = "radix")], key$inputs) &&
    identical(params, key$params)
}

## The installed version of this package: part of the cache key, since a fix to the builder changes
## the tiles built from the same inputs.
.partitionVersion <- function() {
  as.character(utils::packageVersion("LandWebUtils"))
}

## Both files are written under temporary names beside the cache and renamed into place, the
## geopackage first and the sidecar last, so a reader never sees a file half written and the sidecar
## names a geopackage that is whole. (Parallel callers may still each build; the last rename wins.)
.writePartition <- function(out, gpkg, sidecar, key) {
  tmpGpkg <- tempfile("studyAreaPartition-", dirname(gpkg), ".gpkg")
  tmpSidecar <- tempfile("studyAreaPartition-", dirname(sidecar), ".json")
  on.exit(unlink(c(tmpGpkg, tmpSidecar)), add = TRUE)
  sf::st_write(out$tiles, tmpGpkg, layer = "tiles", quiet = TRUE)
  jsonlite::write_json(
    list(
      inputs = as.list(key$inputs),
      params = as.list(key$params),
      over_limits = as.character(attr(out, "over_limits")),
      log = as.character(attr(out, "log")),
      crosswalk = .frameForJson(out$crosswalk),
      proposal = .frameForJson(attr(out, "proposal")),
      dropped_members = .frameForJson(attr(out, "dropped_members"))
    ),
    tmpSidecar,
    auto_unbox = TRUE,
    pretty = TRUE,
    digits = NA,
    na = "null"
  )
  stopifnot(file.rename(tmpGpkg, gpkg), file.rename(tmpSidecar, sidecar))
  invisible(sidecar)
}

## The cached partition: its tiles from the geopackage; the crosswalk it was built from and the
## attributes from the sidecar `meta`.
.readPartition <- function(gpkg, meta) {
  tiles <- sf::st_read(gpkg, layer = "tiles", quiet = TRUE)
  geom <- attr(tiles, "sf_column")
  if (geom != "geometry") {
    names(tiles)[names(tiles) == geom] <- "geometry"
    sf::st_geometry(tiles) <- "geometry"
  }
  out <- list(tiles = tiles, crosswalk = .frameFromJson(meta$crosswalk))
  chr <- function(x) as.character(unlist(x))
  attr(out, "proposal") <- .frameFromJson(meta$proposal)
  attr(out, "log") <- chr(meta$log)
  attr(out, "over_limits") <- chr(meta$over_limits)
  attr(out, "dropped_members") <- .frameFromJson(meta$dropped_members)
  out
}

## A data.frame for the sidecar: its columns, each column's class and the number of rows, so that it
## reads back with its classes (`.frameFromJson()`), a column of NAs included.
.frameForJson <- function(x) {
  list(
    rows = nrow(x),
    class = as.list(vapply(x, function(v) class(v)[[1L]], character(1))),
    columns = as.list(x)
  )
}

## The data.frame `.frameForJson()` wrote, from the sidecar as `jsonlite::read_json(simplifyVector =
## TRUE)` reads it. Stops when it is missing or damaged, so the cache is rebuilt.
.frameFromJson <- function(j) {
  cls <- unlist(j$class)
  n <- j$rows
  if (!length(cls) || !is.numeric(n) || length(n) != 1L) {
    stop("a table is missing from the partition's sidecar.", call. = FALSE)
  }
  cols <- lapply(names(cls), function(nm) {
    v <- unlist(j$columns[[nm]])
    ## one NA is written as `null`, which reads back as nothing
    if (is.null(v)) {
      v <- rep(NA, n)
    }
    if (length(v) != n) {
      stop("column '", nm, "' of a sidecar table has the wrong length.", call. = FALSE)
    }
    switch(
      cls[[nm]],
      numeric = as.numeric(v),
      integer = as.integer(v),
      logical = as.logical(v),
      as.character(v)
    )
  })
  names(cols) <- names(cls)
  as.data.frame(cols, stringsAsFactors = FALSE, optional = TRUE)
}

## The crosswalk rows of the tenures in `jurisdictions`, built afresh from the tenure and ecoregion
## layers: the crosswalk's own cache (`studyAreaCrosswalk.rds`) checks only its columns, so it can be
## older than the input files the partition is keyed on.
.partitionCrosswalk <- function(destinationPath, targetCRS, jurisdictions) {
  cw <- studyAreaCrosswalk(destinationPath, targetCRS, cache = FALSE)
  cw <- cw[cw$province %in% jurisdictions, , drop = FALSE]
  rownames(cw) <- NULL
  cw
}

## The Province layer of `nationalReportingLayers()` near `area`: one feature per province or
## territory, `Name` its two-letter code.
.prepJurisdictions <- function(area, destinationPath, targetCRS) {
  layers <- nationalReportingLayers()
  layers <- layers[layers$NAME_SHORT == "Province", ]
  buildReportingPolygons(
    terra::vect(area),
    destinationPath,
    targetCRS,
    layers = layers,
    min_area_km2 = 0
  )[["Province"]]
}

## The builder's input layers: the LandWeb area clipped to `jurisdictions`, the tenures and the
## crosswalk rows in them, the ecoregions, ecodistricts and ecoprovinces, and the provinces.
.partitionInputs <- function(destinationPath, targetCRS, jurisdictions) {
  ## the cleaning only blanks fire cycles, so the outline is the LTHFC maps' own
  lthfc <- polygonClean(landweb_lthfc(destinationPath, targetCRS, addBack = TRUE), type = "LandWeb")
  area <- landweb_area(lthfc)
  prov <- .prepJurisdictions(area, destinationPath, targetCRS)
  prov <- prov[prov$Name %in% jurisdictions, ]
  if (!nrow(prov)) {
    stop("no province or territory of `jurisdictions` meets the LandWeb area.", call. = FALSE)
  }
  inside <- terra::intersect(.asRepairedVect(area), terra::aggregate(.asRepairedVect(prov)))
  area <- sf::st_geometry(sf::st_as_sf(terra::aggregate(inside)))

  fmas <- prepFMAs(destinationPath, targetCRS)
  ident <- .fmaMemberIdentity(sf::st_drop_geometry(fmas))
  list(
    area = area,
    eco = prepEcoregionLayer(destinationPath, targetCRS),
    tenures = fmas[ident$province %in% jurisdictions, ],
    crosswalk = .partitionCrosswalk(destinationPath, targetCRS, jurisdictions),
    districts = prepEcodistrictLayer(destinationPath, targetCRS),
    ecoprovinces = prepEcoprovinceLayer(destinationPath, targetCRS),
    provinces = prov[, "Name"]
  )
}
