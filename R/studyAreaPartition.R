#' Divide the LandWeb area into ecoregion study-area groups
#'
#' Builds the study-area groups ("tiles") that together cover the whole LandWeb area. Each tile is
#' land of one ecoregion inside `area`, plus the tenure set of a current group (the tenures that
#' [build_studyarea_crosswalk()] put in one `group`) assigned to that ecoregion. The untenured land of
#' the `exclude` ecoregions is left out, but their tenures are kept. A current group's tenures stay
#' together, whole, in one tile that keeps the group's name, even where they reach outside `area` or
#' into another ecoregion. Tiles overlap only where tenures of different groups overlap; every other
#' cell of the target is in exactly one tile.
#'
#' No tenure is ever split, so each tenure's results come from one simulation. Every tenure with a
#' member identity (as in [build_studyarea_crosswalk()]) is kept whole, including those the crosswalk
#' dropped (under its `min_area_km2`). A dropped tenure that overlaps a tenure set (by more than
#' 0.01 km^2) joins the set it overlaps most; any other is one uncuttable unit of the ecoregion
#' holding most of its area. Tenure polygons with no member identity are untenured land and are
#' listed in a message. Before returning, the builder checks that every tenure lies whole in its
#' tile (to 0.01 km^2) and stops otherwise.
#'
#' Each ecoregion's untenured land is cut into units along the `districts` lines (and, for a unit over
#' `max_unit_km2`, along a `grid_m` grid anchored at the CRS origin), and each tenure set is one unit.
#' An ecoregion whose units total `cap_km2` or less (with at most one tenure set) is one part, however
#' many separate pieces it has. A larger one is divided piece by piece, a piece being a set of units
#' joined by shared borders (not just corners):
#'
#' 1. A piece over `cap_km2`, or holding a tenure set, is split on its own into
#'    `k = ceiling(area / cap_km2)` contiguous parts (at least one per tenure set in it) by region
#'    growing. Seeds: its tenure-set units, then the unit whose centroid is farthest from the seeds
#'    already chosen, until there are `k` (without a tenure set, the first seed is the unit farthest
#'    from the piece's centre). Growth: the smallest part that still has an unassigned neighbour
#'    takes the one whose centroid is nearest its own (area-weighted) centroid, until the piece is
#'    used up. Pieces with tenure sets are done first.
#' 2. The other pieces, `cap_km2` or less and untenured (islands included), are packed largest first:
#'    each goes whole to the nearest part of the ecoregion (by unit centroids) that it fits beside
#'    within `cap_km2`, or else starts a new part.
#'
#' So no untenured part is over `cap_km2` before merging, unless region growing boxes a part in.
#'
#' Groups are meant to be ecologically coherent: species parameters are the same throughout a group
#' in the simulation, and traits may differ among ecoprovinces. So each ecoregion is given one
#' ecoprovince, the one covering most of its land in `area`, and merges stay within an ecoprovince.
#' An untenured part under `min_km2` is merged, smallest first, into the neighbouring part whose
#' ecoregion is in the same ecoprovince and which shares the most border with it (measured as the
#' overlap of a 1 km buffer). If no neighbour is in its ecoprovince, it stays a group of its own,
#' however small. A tenure-set part is never merged away: it keeps its name and may only absorb
#' small parts. Each merge, and each small part left alone, is reported in a message. Tiles still
#' over `cap_km2` after that (a tenure set larger than the cap, a merge, a boxed-in part) are listed
#' in a warning and returned in `attr(, "over_cap")`.
#'
#' Names: a tenure-set part keeps its current group name; the ecoregion's other parts are its name
#' token (the name without spaces or punctuation, as for crosswalk groups) numbered from 2. In an
#' ecoregion with no tenure set, one part is the bare token and several are numbered from 1.
#' Duplicate names are an error.
#'
#' Areas (`cap_km2`, `min_km2`, `max_unit_km2`, `area_km2`) are ellipsoidal ([terra::expanse()]). All
#' overlays use terra; geometries are repaired with terra ([spatialutils::repair_geoms()]), never
#' `sf::st_make_valid()`, which drops tenures whose rings are stored the wrong way round.
#'
#' @param area the LandWeb area (`sf`, `sfc` or `SpatVector`); its CRS is used throughout.
#' @param eco ecoregions (`sf` or `SpatVector`), e.g. [prepEcoregionLayer()]; dissolved by
#'   `eco_field`.
#' @param tenures the tenure (FMA) layer, e.g. [prepFMAs()]; members are identified as in
#'   [build_studyarea_crosswalk()].
#' @param crosswalk the study-area crosswalk ([build_studyarea_crosswalk()]); each `group` is one
#'   tenure set, assigned to its `eco_unit`.
#' @param districts polygons whose lines cut the untenured land into units, e.g.
#'   [prepEcodistrictLayer()]. Land outside them is kept, uncut.
#' @param ecoprovinces ecoprovinces (`sf` or `SpatVector`), e.g. [prepEcoprovinceLayer()]. The AAFC
#'   ecodistrict and ecoregion layers carry no ecoprovince code, so it is taken from here.
#' @param eco_field the column of `eco` holding the ecoregion name (default `"REGION_NAM"`).
#' @param ecoprovince_field the column of `ecoprovinces` holding the ecoprovince code (default
#'   `"ECOPROVINC"`, the AAFC code such as `"6.1"`).
#' @param exclude ecoregions whose untenured land is left out: the five grassland ecoregions, in the
#'   source layer's spelling ("Manotoba" sic). A name not found in `eco` is reported in a message.
#' @param cap_km2 the most land (km^2) an ecoregion may hold before it is split. It is a RAM-driven
#'   limit: a study-area group is ecological, and its size is limited only by the memory a
#'   simulation of it needs. The default `Inf` never splits an ecoregion; pass a finite limit to
#'   divide the larger ones.
#' @param min_km2 untenured parts smaller than this (km^2) are merged into a neighbour in the same
#'   ecoprovince, where there is one.
#' @param max_unit_km2 untenured units larger than this (km^2) are cut on the grid before splitting.
#' @param grid_m the grid's cell size, in CRS units (metres).
#'
#' @return A list:
#'   - `tiles`: `sf`, one row per study-area group, sorted by `group`, with columns `group` (name),
#'     `eco_unit` (the ecoregion it was built from), `ecoprovince` (that ecoregion's ecoprovince),
#'     `ecoregions` (every ecoregion with at least 0.01 km^2 of land in the tile, sorted and joined
#'     by `", "`), `tenured` (holds a tenure set?), `members` (the set's `name_short`s, sorted and
#'     joined by `", "`; `""` if none) and `area_km2`;
#'   - `crosswalk`: the input `crosswalk`, unchanged, so tenure membership is the same.
#'
#'   Its attribute `"over_cap"` holds the names of tiles over `cap_km2` (`character(0)` if none),
#'   and `"dropped_members"` a `data.frame` of the tenures the crosswalk dropped, kept whole:
#'   `fma_name`, `area_km2` and the `tile` each went to (no rows if none).
#'
#' @export
build_studyarea_partition <- function(
  area,
  eco,
  tenures,
  crosswalk,
  districts,
  ecoprovinces,
  eco_field = "REGION_NAM",
  ecoprovince_field = "ECOPROVINC",
  exclude = c(
    "Mixed Grassland",
    "Moist Mixed Grassland",
    "Fescue Grassland",
    "Cypress Upland",
    "Southwest Manotoba Uplands"
  ),
  cap_km2 = Inf,
  min_km2 = 5000,
  max_unit_km2 = 20000,
  grid_m = 50000
) {
  .checkPartitionArgs(eco, crosswalk, eco_field)
  if (!ecoprovince_field %in% names(ecoprovinces)) {
    stop(
      "`ecoprovince_field` '",
      ecoprovince_field,
      "' is not a column of `ecoprovinces`.",
      call. = FALSE
    )
  }
  dom <- .partitionDomain(area)
  members <- .tenureMembers(tenures, crosswalk, terra::crs(dom))
  ecoV <- .ecoregionsNear(eco, eco_field, exclude, dom, members)
  members <- .placeDroppedMembers(members, ecoV)
  sets <- .tenureSetUnits(members, crosswalk)
  .reportUncovered(dom, ecoV)
  ecoInDom <- terra::intersect(ecoV, dom)
  ecoProv <- .ecoregionProvinces(ecoInDom, ecoprovinces, ecoprovince_field)
  land <- .untenuredLand(ecoInDom, exclude, terra::aggregate(members))
  land <- .cutOnGrid(.cutByDistricts(land, districts), max_unit_km2, grid_m)
  units <- .partitionUnits(land, sets, members[is.na(members$set), ])
  message(sprintf(
    "partition: %d units (%d untenured pieces, %d tenure sets, %d other tenures)",
    nrow(units),
    nrow(land),
    nrow(sets),
    sum(is.na(members$set))
  ))
  units$part <- .splitEcoregions(units, cap_km2)
  parts <- .partGeoms(units)
  parts$prov <- unname(ecoProv[parts$eco])
  merged <- .mergeSmallParts(parts, min_km2)
  parts <- merged$parts
  parts$group <- .nameParts(parts$eco, parts$set)
  parts$ecoregions <- .tileEcoregions(parts, ecoV)
  out <- list(tiles = .partitionTiles(parts, crosswalk), crosswalk = crosswalk)
  members$tile <- .memberTiles(members, units, merged$remap, parts)
  .checkTenuresWhole(members, out$tiles)
  attr(out, "over_cap") <- .tilesOverCap(out$tiles, cap_km2)
  attr(out, "dropped_members") <- .droppedMembers(members)
  out
}

## Names of the tiles over `cap_km2`, with a warning listing them.
.tilesOverCap <- function(tiles, cap_km2) {
  over <- tiles$area_km2 > cap_km2
  if (any(over)) {
    warning(
      sum(over),
      " tile(s) over `cap_km2` (",
      cap_km2,
      " km2): ",
      paste(sprintf("%s (%.0f km2)", tiles$group[over], tiles$area_km2[over]), collapse = ", "),
      call. = FALSE
    )
  }
  tiles$group[over]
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
  ## a tenure set keyed to a name `eco` lacks would make a tile of its own beside its ecoregion's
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
## crosswalk group; `NA` for a member the crosswalk dropped), `dropped` and `eco` (`NA`, filled in
## for dropped members by `.placeDroppedMembers()`). Tenures are repaired with terra first; rows
## with no member identity are untenured land and are listed in a message.
.tenureMembers <- function(tenures, crosswalk, crs) {
  tenures$tenure_row <- seq_len(nrow(tenures))
  fv <- .repairGeom(tenures)
  fv$fma_name <- .fmaMemberIdentity(sf::st_drop_geometry(fv))$member
  .reportUnidentified(fv)
  fv <- fv[!is.na(fv$fma_name), "fma_name"]
  miss <- setdiff(crosswalk$fma_name, fv$fma_name)
  if (length(miss)) {
    stop(
      "no tenure polygons for crosswalk member(s): ",
      paste(sQuote(miss), collapse = ", "),
      call. = FALSE
    )
  }
  v <- terra::aggregate(.asRepairedVect(fv, crs), by = "fma_name")[, "fma_name"]
  v$set <- crosswalk$group[match(v$fma_name, crosswalk$fma_name)]
  v$dropped <- is.na(v$set)
  v$eco <- rep(NA_character_, nrow(v))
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
## joins the set it overlaps most (`set`); any other gets the ecoregion holding most of its area
## (`eco`; the nearest one if it lies in none).
.placeDroppedMembers <- function(members, ecoV, tol_km2 = 0.01) {
  d <- which(members$dropped)
  if (!length(d)) {
    return(members)
  }
  setGeom <- terra::aggregate(members[!members$dropped, "set"], by = "set")[, "set"]
  members$set[d] <- .largestOverlap(members[d, ], setGeom, "set", tol_km2)
  loose <- d[is.na(members$set[d])]
  if (length(loose)) {
    members$eco[loose] <- .largestOverlap(members[loose, ], ecoV, "eco", 0)
  }
  for (i in loose[is.na(members$eco[loose])]) {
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

## One unit per current group: the union of its members (including dropped members that joined
## it), with columns `eco` (the group's `eco_unit`) and `set` (the group name).
.tenureSetUnits <- function(members, crosswalk) {
  sets <- terra::aggregate(members[!is.na(members$set), "set"], by = "set")[, "set"]
  sets$eco <- crosswalk$eco_unit[match(sets$set, crosswalk$group)]
  sets[, c("eco", "set")]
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

## Each ecoregion's ecoprovince: the one covering most of its land in the area (`ecoInDom`), as a
## vector named by ecoregion (ecoregions with no land in the area are absent).
.ecoregionProvinces <- function(ecoInDom, provinces, field) {
  p <- .asRepairedVect(provinces, terra::crs(ecoInDom))[, field]
  names(p) <- "prov"
  p$prov <- as.character(p$prov)
  ov <- terra::intersect(ecoInDom, p[terra::is.related(p, ecoInDom, "intersects"), ])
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

## Cut `land` along the `districts` lines; land outside every district is kept as it is.
.cutByDistricts <- function(land, districts) {
  if (!nrow(land)) {
    return(land)
  }
  d <- .asRepairedVect(districts, terra::crs(land))
  d <- d[terra::is.related(d, land, "intersects"), ]
  if (!nrow(d)) {
    return(.singleParts(land))
  }
  terra::values(d) <- NULL
  d$district <- seq_len(nrow(d))
  inside <- terra::intersect(land, d)[, "eco"]
  outside <- terra::erase(land, terra::aggregate(d))
  .singleParts(if (nrow(outside)) rbind(inside, outside[, "eco"]) else inside)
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
  a <- terra::expanse(units, unit = "km")
  big <- a > max_km2
  message(sprintf(
    "largest untenured unit before the grid cut: %.0f km2 (%s); %d of %d over %.0f km2, %s",
    max(a),
    units$eco[which.max(a)],
    sum(big),
    length(a),
    max_km2,
    if (any(big)) sprintf("cut on the %.0f m grid", step) else "no grid cut"
  ))
  if (!any(big)) {
    return(units)
  }
  cut <- lapply(which(big), function(i) {
    u <- units[i, ]
    terra::intersect(u, .gridOver(u, step))[, "eco"]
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

## Untenured units, tenure sets and the dropped tenures in no set (`loose`, one uncut unit each,
## `member` naming it) together, with `area` (km2) and centroid `x`, `y`.
.partitionUnits <- function(land, sets, loose) {
  cols <- c("eco", "set", "member")
  land$set <- rep(NA_character_, nrow(land))
  land$member <- rep(NA_character_, nrow(land))
  sets$member <- rep(NA_character_, nrow(sets))
  pieces <- list(land[, cols], sets[, cols])
  if (nrow(loose)) {
    loose$member <- loose$fma_name
    pieces <- c(pieces, list(loose[, cols]))
  }
  u <- do.call(rbind, pieces)
  u$area <- terra::expanse(u, unit = "km")
  xy <- terra::crds(terra::centroids(u))
  u$x <- xy[, 1]
  u$y <- xy[, 2]
  u
}

## A part number for every unit, unique across ecoregions, numbered in creation order within each.
.splitEcoregions <- function(units, cap_km2) {
  part <- integer(nrow(units))
  offset <- 0L
  for (e in sort(unique(units$eco), method = "radix")) {
    i <- which(units$eco == e)
    p <- .splitEcoregion(units[i, ], e, cap_km2)
    part[i] <- p + offset
    offset <- offset + max(p)
  }
  part
}

## The parts of one ecoregion's units: one part when they fit under the cap (with at most one tenure
## set); otherwise its pieces (units joined by shared borders) are split or packed.
.splitEcoregion <- function(u, name, cap_km2) {
  a <- u$area
  isSet <- !is.na(u$set)
  if (sum(a) <= cap_km2 && sum(isSet) <= 1L) {
    return(rep(1L, length(a)))
  }
  xy <- cbind(u$x, u$y)
  adj <- .unitAdjacency(u)
  piece <- .components(adj)
  part <- .splitPieces(a, xy, adj, piece, isSet, cap_km2)
  part <- .packPieces(part, a, xy, piece, cap_km2)
  message(sprintf(
    "split %s (%.0f km2, %d units in %d pieces) into %d parts: %s km2",
    name,
    sum(a),
    length(a),
    max(piece),
    max(part),
    paste(round(tapply(a, part, sum)), collapse = "/")
  ))
  part
}

## Split each piece over `cap_km2`, or holding a tenure set, on its own into
## `ceiling(area / cap_km2)` parts (at least one per set) by region growing; pieces with sets first,
## then the largest. Units of the other pieces stay `NA`.
.splitPieces <- function(a, xy, adj, piece, isSet, cap_km2) {
  pieceArea <- as.vector(tapply(a, piece, sum))
  nSets <- as.vector(tapply(isSet, piece, sum))
  todo <- which(pieceArea > cap_km2 | nSets > 0L)
  todo <- todo[order(-nSets[todo], -pieceArea[todo])]
  part <- rep(NA_integer_, length(a))
  for (p in todo) {
    m <- which(piece == p)
    k <- max(ceiling(pieceArea[p] / cap_km2), nSets[p], 1L)
    seeds <- .pickSeeds(k, a[m], xy[m, , drop = FALSE], which(isSet[m]))
    grown <- .growParts(a[m], xy[m, , drop = FALSE], lapply(adj[m], match, m), seeds)
    ## a piece is connected, so growth reaches all of it
    stopifnot(!anyNA(grown))
    part[m] <- grown + max(c(0L, part), na.rm = TRUE)
  }
  part
}

## Pack the pieces not yet in a part (untenured, `cap_km2` or less), largest first: each goes whole to
## the nearest part it fits beside within `cap_km2`, or else starts a new part.
.packPieces <- function(part, a, xy, piece, cap_km2) {
  pieceArea <- as.vector(tapply(a, piece, sum))
  left <- unique(piece[is.na(part)])
  for (p in left[order(-pieceArea[left])]) {
    m <- which(piece == p)
    part[m] <- .nearestPartWithRoom(part, a, xy, m, cap_km2)
  }
  part
}

## The part, among those that units `m` fit beside within `cap_km2`, owning the unit whose centroid is
## nearest any of theirs; a new part number if none has room.
.nearestPartWithRoom <- function(part, a, xy, m, cap_km2) {
  done <- which(!is.na(part))
  room <- integer(0)
  if (length(done)) {
    partArea <- tapply(a[done], part[done], sum)
    room <- as.integer(names(partArea))[partArea + sum(a[m]) <= cap_km2]
  }
  if (!length(room)) {
    return(max(c(0L, part), na.rm = TRUE) + 1L)
  }
  cand <- done[part[done] %in% room]
  d <- Reduce(pmin, lapply(m, function(i) .dist2(xy[cand, , drop = FALSE], xy[i, ])))
  part[cand[which.min(d)]]
}

## Neighbours of each unit: units whose shared border is longer than about `4 * tol` (a 1 m buffer
## overlap of over 4 m2), so units meeting only at a corner are not neighbours.
.unitAdjacency <- function(u, tol = 1) {
  n <- nrow(u)
  b <- terra::buffer(u, tol)
  terra::values(b) <- NULL
  b$i <- seq_len(n)
  v <- u
  terra::values(v) <- NULL
  v$j <- seq_len(n)
  ov <- terra::intersect(b, v)
  if (!nrow(ov)) {
    return(rep(list(integer(0)), n))
  }
  keep <- ov$i != ov$j & terra::expanse(ov, transform = FALSE) > 4 * tol^2
  i <- c(ov$i[keep], ov$j[keep])
  j <- c(ov$j[keep], ov$i[keep])
  lapply(unname(split(j, factor(i, levels = seq_len(n)))), function(x) sort(unique(x)))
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

.dist2 <- function(m, p) {
  (m[, 1] - p[1])^2 + (m[, 2] - p[2])^2
}

## Seeds within one piece: its tenure-set units (`fixed`), then farthest-point picks among unit
## centroids until `k`; without a set, the first seed is the unit farthest from the piece's centre.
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
## is nearest the part's area-weighted centroid. Returns the part index (into `seeds`) of each unit,
## `NA` where growth never reached.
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

## One geometry per part, with its ecoregion (`eco`), tenure set (`set`, `NA` if none) and `area`.
.partGeoms <- function(units) {
  g <- terra::aggregate(units[, "part"], by = "part")[, "part"]
  g$eco <- units$eco[match(g$part, units$part)]
  withSet <- units[!is.na(units$set), ]
  g$set <- withSet$set[match(g$part, withSet$part)]
  g$area <- terra::expanse(g, unit = "km")
  g[order(g$part), ]
}

## Merge untenured parts under `min_km2`, smallest first, into the neighbour in the same ecoprovince
## (`prov`) that shares the most border; a part with no such neighbour is kept as it is. Returns the
## parts and `remap`, each original part number's final part, named by the original.
.mergeSmallParts <- function(parts, min_km2) {
  kept <- integer(0)
  remap <- stats::setNames(parts$part, parts$part)
  repeat {
    small <- which(parts$area < min_km2 & is.na(parts$set) & !parts$part %in% kept)
    if (!length(small)) {
      break
    }
    i <- small[which.min(parts$area[small])]
    j <- .mergeTarget(parts, i)
    if (is.na(j)) {
      message(sprintf(
        "%s (%.0f km2) kept: no neighbour in ecoprovince %s",
        .partLabel(parts, i),
        parts$area[i],
        parts$prov[i]
      ))
      kept <- c(kept, parts$part[i])
      next
    }
    message(sprintf(
      "%s (%.0f km2) -> %s",
      .partLabel(parts, i),
      parts$area[i],
      .partLabel(parts, j)
    ))
    remap[remap == parts$part[i]] <- parts$part[j]
    parts <- .mergeInto(parts, i, j)
  }
  tiny <- which(parts$area < min_km2 & !is.na(parts$set))
  if (length(tiny)) {
    message(
      "tenure-set part(s) under `min_km2`, kept whole: ",
      paste(sprintf("%s (%.0f km2)", parts$set[tiny], parts$area[tiny]), collapse = ", ")
    )
  }
  list(parts = parts, remap = remap)
}

## The tile of each member: its set's for a set member, else the final part of its own unit.
.memberTiles <- function(members, units, remap, parts) {
  tile <- members$set
  loose <- which(is.na(tile))
  if (length(loose)) {
    p <- remap[as.character(units$part[match(members$fma_name[loose], units$member)])]
    tile[loose] <- parts$group[match(p, parts$part)]
  }
  tile
}

## Stop unless each tenure member (`fma_name`, `tile`) lies whole in the tile named `tile`: its area
## outside that tile must be at most `tol_km2`. Land also in another tile, where another group's
## tenure overlaps it, does not count against it.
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

.partLabel <- function(parts, i) {
  sprintf("%s part %d", parts$eco[i], parts$part[i])
}

## Among the parts in part `i`'s ecoprovince, the one its `width` buffer overlaps most (the one it
## shares most border with); `NA` if none is that close.
.mergeTarget <- function(parts, i, width = 1000) {
  others <- setdiff(which(!is.na(parts$prov) & parts$prov == parts$prov[i]), i)
  if (is.na(parts$prov[i]) || !length(others)) {
    return(NA_integer_)
  }
  b <- terra::buffer(parts[i, ], width)
  terra::values(b) <- NULL
  o <- parts[others, ]
  terra::values(o) <- NULL
  o$k <- others
  ov <- terra::intersect(b, o)
  if (!nrow(ov)) {
    return(NA_integer_)
  }
  a <- tapply(terra::expanse(ov, transform = FALSE), ov$k, sum)
  as.integer(names(a))[which.max(a)]
}

## Part `i` dissolved into part `j`, which keeps its attributes.
.mergeInto <- function(parts, i, j) {
  m <- terra::aggregate(rbind(parts[j, ], parts[i, ]))
  terra::values(m) <- terra::values(parts[j, ])
  m$area <- terra::expanse(m, unit = "km")
  out <- rbind(parts[-c(i, j), ], m)
  out[order(out$part), ]
}

## Group names (see build_studyarea_partition()); `eco` and `set` in part order.
.nameParts <- function(eco, set) {
  name <- set
  tok <- .groupToken(eco)
  for (e in unique(eco)) {
    i <- which(eco == e & is.na(set))
    if (!length(i)) {
      next
    }
    name[i] <- if (any(eco == e & !is.na(set))) {
      paste0(tok[i], seq_along(i) + 1L)
    } else if (length(i) == 1L) {
      tok[i]
    } else {
      paste0(tok[i], seq_along(i))
    }
  }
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

## Every ecoregion with at least `min_km2` of land in each part (ignoring slivers along shared
## lines), sorted and joined by ", ".
.tileEcoregions <- function(parts, ecoV, min_km2 = 0.01) {
  ov <- terra::intersect(parts[, "part"], ecoV)
  ov <- ov[terra::expanse(ov, unit = "km") >= min_km2, ]
  vapply(
    parts$part,
    function(p) paste(sort(unique(ov$eco[ov$part == p]), method = "radix"), collapse = ", "),
    character(1)
  )
}

.partitionTiles <- function(parts, crosswalk) {
  members <- vapply(
    parts$set,
    function(s) {
      if (is.na(s)) {
        return("")
      }
      paste(sort(crosswalk$name_short[crosswalk$group == s], method = "radix"), collapse = ", ")
    },
    character(1),
    USE.NAMES = FALSE
  )
  tiles <- sf::st_sf(
    group = parts$group,
    eco_unit = parts$eco,
    ecoprovince = parts$prov,
    ecoregions = parts$ecoregions,
    tenured = !is.na(parts$set),
    members = members,
    area_km2 = parts$area,
    geometry = sf::st_geometry(sf::st_as_sf(parts))
  )
  tiles <- tiles[order(tiles$group, method = "radix"), ]
  rownames(tiles) <- NULL
  tiles
}

## ---- the cached partition of the LandWeb area ------------------------------------------------------

#' The study-area partition of the LandWeb area, built once and cached
#'
#' Assembles the inputs of [build_studyarea_partition()] from the packaged prep helpers, builds the
#' partition and keeps it under `destinationPath` as `studyAreaPartition.gpkg` (layer `tiles`) with a
#' sidecar `studyAreaPartition.json`. The sidecar holds the md5 of every input file (the LTHFC maps,
#' the tenure layer, the ecoregion, ecoprovince and ecodistrict layers and the province layer), every
#' parameter, the target CRS, the version of this package (a fix to the builder changes the tiles),
#' and the builder's attributes `over_cap` and `dropped_members`. A later call returns the cached
#' partition when all of these are the same, and rebuilds it when any differs or the cache cannot be
#' read. Both files are written under temporary names and renamed into place. Calls that start at the
#' same time on a cold cache each build; build once before running branches in parallel.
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
#'   and [prepEcoprovinceLayer()], field `ECOPROVINC`).
#'
#' @inheritParams prepFMAs
#' @param jurisdictions the two-letter codes of the provinces and territories that get tiles, as in
#'   the `Province` layer of [nationalReportingLayers()]. Default `c("AB", "BC", "SK", "MB", "NT")`.
#' @param ... parameters of [build_studyarea_partition()]: `eco_field`, `ecoprovince_field`,
#'   `exclude`, `cap_km2`, `min_km2`, `max_unit_km2` and `grid_m`. A value that differs from the
#'   cached partition's rebuilds it.
#' @param cache read and write the cache? `FALSE` always builds and writes nothing.
#'
#' @return As [build_studyarea_partition()]: a list with `tiles` (`sf`) and `crosswalk` (the crosswalk
#'   of the tenures in `jurisdictions`), and attributes `over_cap` and `dropped_members`.
#'
#' @export
studyAreaPartition <- function(
  destinationPath,
  targetCRS = LandWebCRS,
  jurisdictions = c("AB", "BC", "SK", "MB", "NT"),
  ...,
  cache = TRUE
) {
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
      crosswalk <- .partitionCrosswalk(destinationPath, targetCRS, params$jurisdictions)
      hit <- tryCatch(.readPartition(gpkg, meta, crosswalk), error = function(e) NULL)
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
    c("area", "eco", "tenures", "crosswalk", "districts", "ecoprovinces")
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
  vals <- lapply(builder[own], eval, envir = baseenv())
  vals[names(dots)] <- dots
  c(list(jurisdictions = sort(unique(jurisdictions), method = "radix")), vals)
}

## Each parameter as one string, so that `Inf` and vectors survive a round trip through JSON.
.partitionParamText <- function(params) {
  vapply(params, function(v) paste(as.character(v), collapse = ", "), character(1))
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
    ## the CanVec archive holds one shapefile per feature type; only this one is read
    c(.slug("Provinces and Territories"), "^geo_political_region_2\\.(shp|dbf|shx|prj|cpg)$")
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
      over_cap = as.character(attr(out, "over_cap")),
      dropped_members = as.list(attr(out, "dropped_members"))
    ),
    tmpSidecar,
    auto_unbox = TRUE,
    pretty = TRUE,
    na = "null"
  )
  stopifnot(file.rename(tmpGpkg, gpkg), file.rename(tmpSidecar, sidecar))
  invisible(sidecar)
}

## The cached partition: its tiles from the geopackage, the attributes from the sidecar `meta`.
.readPartition <- function(gpkg, meta, crosswalk) {
  tiles <- sf::st_read(gpkg, layer = "tiles", quiet = TRUE)
  geom <- attr(tiles, "sf_column")
  if (geom != "geometry") {
    names(tiles)[names(tiles) == geom] <- "geometry"
    sf::st_geometry(tiles) <- "geometry"
  }
  out <- list(tiles = tiles, crosswalk = crosswalk)
  dropped <- meta$dropped_members
  attr(out, "over_cap") <- as.character(unlist(meta$over_cap))
  attr(out, "dropped_members") <- data.frame(
    fma_name = as.character(unlist(dropped$fma_name)),
    area_km2 = as.numeric(unlist(dropped$area_km2)),
    tile = as.character(unlist(dropped$tile)),
    stringsAsFactors = FALSE
  )
  out
}

## The crosswalk rows of the tenures in `jurisdictions`.
.partitionCrosswalk <- function(destinationPath, targetCRS, jurisdictions) {
  cw <- studyAreaCrosswalk(destinationPath, targetCRS)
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
## crosswalk rows in them, the ecoregions, ecodistricts and ecoprovinces.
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
    ecoprovinces = prepEcoprovinceLayer(destinationPath, targetCRS)
  )
}
