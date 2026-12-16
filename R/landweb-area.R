#' The LandWeb long-term historic fire cycle (LTHFC) map
#'
#' Downloads the v10 LTHFC map once, reads it, projects it, and keeps its fire cycle as `LTHFC` and each
#' polygon's area in m^2 as `area`. Prepare it with [polygonClean()]; [landweb_area()] takes its outline.
#'
#' v10 dropped areas the earlier v8c map covered (northern Manitoba, the Northwest Territories, Nunavut,
#' British Columbia, Yukon and Ontario). With `addBack = TRUE` the parts of v8c outside v10 are added with
#' v8c's fire cycles, so the LandWeb area is the union of both maps. Added pieces under 1 km^2 are
#' dropped: they are differences in linework, not missing coverage.
#'
#' The downloads need Google Drive credentials (the LandWeb service account in a pipeline session).
#'
#' @param destinationPath directory under which the archives are downloaded and extracted (in `lthfc/`,
#'   and `lthfc/v8c/` for v8c).
#' @param targetCRS coordinate reference system to project to.
#' @param addBack add the areas of v8c that v10 lacks? `FALSE` returns v10 alone, for comparisons.
#'
#' @return `SpatVector` with columns `LTHFC`, `area` (m^2) and `source` (`"v10"` or `"v8c"`).
#'
#' @export
landweb_lthfc <- function(destinationPath, targetCRS = LandWebCRS, addBack = TRUE) {
  lthfcID <- "176yAq5NCfZZ5ZQX36zHcu0w3uh-V9qvf" ## landweb_ltfc_v10 (Google Drive)
  lthfcDir <- fs::dir_create(file.path(destinationPath, "lthfc"))
  lthfcZip <- file.path(lthfcDir, "landweb_ltfc_v10.zip")
  workflowtools::drive_download_once(googledrive::as_id(lthfcID), lthfcZip)
  workflowtools::archive_extract_once(lthfcZip, dir = lthfcDir)

  v10 <- .lthfc_read(list.files(lthfcDir, "\\.shp$", full.names = TRUE)[[1]], "LTFC10", targetCRS)
  v10$source <- "v10"
  if (!isTRUE(addBack)) {
    return(v10)
  }

  v8cID <- "1R9QLvW_yD482xv_6ZF1yhB32blaDPWjV" ## landweb_ltfc_v8c (Google Drive)
  v8cDir <- fs::dir_create(file.path(lthfcDir, "v8c")) ## its own directory: cannot shadow v10's files
  v8cZip <- file.path(v8cDir, "landweb_ltfc_v8c.zip")
  workflowtools::drive_download_once(googledrive::as_id(v8cID), v8cZip)
  workflowtools::archive_extract_once(v8cZip, dir = v8cDir)

  v8cShp <- list.files(v8cDir, "^landweb_ltfc_v8c\\.shp$", recursive = TRUE, full.names = TRUE)[[1]]
  v8c <- .lthfc_read(v8cShp, "LTHFC", targetCRS)
  .lthfc_add_back(v10, v8c)
}

## Read an LTHFC shapefile, project it, and keep its fire-cycle field `col` as `LTHFC`, with `area` (m^2).
.lthfc_read <- function(shp, col, targetCRS) {
  x <- spatialutils::read_vector(shp)
  if (identical(terra::crs(x), "")) {
    stop("no coordinate reference system in '", shp, "' (.prj missing); it cannot be projected.")
  }
  x <- terra::project(x, targetCRS)
  x <- x[, col]
  names(x) <- "LTHFC"
  x$area <- terra::expanse(x, unit = "m")
  x
}

## v10 plus the parts of v8c outside v10, each tagged in `source`. Added pieces under `minKm2` are dropped.
.lthfc_add_back <- function(v10, v8c, minKm2 = 1) {
  if ("source" %in% names(v10)) {
    v10 <- v10[, setdiff(names(v10), "source")]
  }
  v10 <- v10[, "LTHFC"]
  v10$source <- "v10"
  extra <- terra::erase(v8c[, "LTHFC"], terra::aggregate(v10)) |> terra::disagg()
  extra <- extra[terra::expanse(extra, unit = "km") >= minKm2, ]
  if (nrow(extra) == 0L) {
    v10$area <- terra::expanse(v10, unit = "m")
    return(v10)
  }
  extra$source <- "v8c"
  out <- rbind(v10, extra)
  out$area <- terra::expanse(out, unit = "m")
  out
}

#' The outline of the LandWeb area
#'
#' @param lthfc the cleaned LTHFC polygons: [polygonClean()] of [landweb_lthfc()].
#'
#' @return `sfc` polygon: the union of `lthfc`, made valid, without holes.
#'
#' @export
landweb_area <- function(lthfc) {
  sf::st_as_sf(lthfc) |> sf::st_union() |> sf::st_make_valid() |> nngeo::st_remove_holes()
}

#' An area buffered without the convex hull
#'
#' Buffers `x` outward by `width` and dissolves the result into one feature that follows the shape of
#' `x`. Where a hull would fill every concavity, this keeps them, so a study area with a bay or a gap
#' between its pieces gets a buffer of the same width all round.
#'
#' `x` is repaired with [spatialutils::repair_geoms()] first, never `sf::st_make_valid()`, which drops
#' polygons whose rings are wound the wrong way. The buffer is `terra::buffer()`.
#'
#' @param x `sf`, `sfc` or `SpatVector` polygons.
#' @param width buffer distance: in metres when `x` is in longitude/latitude (as `terra::buffer()`
#'   takes it), otherwise in the units of the coordinate reference system of `x` (metres for
#'   `LandWebCRS`).
#'
#' @return `sf` with one feature, no attribute columns, in the coordinate reference system of `x`.
#'
#' @export
landweb_buffer <- function(x, width) {
  crs <- if (inherits(x, c("sf", "sfc"))) {
    sf::st_crs(x)
  } else {
    sf::st_crs(terra::crs(x))
  }
  fixed <- spatialutils::repair_geoms(x)
  if (nrow(fixed) == 0L) {
    stop("landweb_buffer(): `x` has no usable polygons (none left after repair).")
  }
  b <- terra::buffer(fixed, width)
  if (nrow(b) == 0L || all(terra::is.empty(b))) {
    stop("landweb_buffer(): the buffer is empty (check `width` and the units of `x`).")
  }
  b <- terra::aggregate(b)
  ## rebuild the geometry with the input's CRS (st_set_crs() warns when it replaces one)
  g <- sf::st_geometry(sf::st_as_sf(b))
  sf::st_sf(geometry = sf::st_sfc(lapply(g, identity), crs = crs))
}

#' Ecological units that touch an area, for fitting growth curves
#'
#' The polygons of the national ecological framework, at ecozone or ecoprovince level, that intersect
#' `area`, kept whole. `LandWeb_preamble` builds each study area's `studyAreaANPP` this way from the
#' buffered study area; the shared growth-curve fit uses the ecoprovinces that touch the LandWeb area.
#'
#' @param area `sf`, `sfc` or `SpatVector` polygons.
#' @param ecoLevel `"ecoprovince"` or `"ecozone"`.
#' @param destinationPath directory the framework's archive is downloaded to and extracted in, once.
#'
#' @return `sf` of the intersecting polygons, in the coordinate reference system of `area`.
#'
#' @export
landweb_anpp_area <- function(area, ecoLevel = c("ecoprovince", "ecozone"), destinationPath) {
  ecoLevel <- match.arg(ecoLevel)
  src <- switch(
    ecoLevel,
    ecoprovince = c(
      url = "https://sis.agr.gc.ca/cansis/nsdb/ecostrat/province/ecoprovince_shp.zip",
      shp = "Ecoprovinces/ecoprovinces.shp"
    ),
    ecozone = c(
      url = "https://sis.agr.gc.ca/cansis/nsdb/ecostrat/zone/ecozone_shp.zip",
      shp = "Ecozones/ecozones.shp"
    )
  )
  if (inherits(area, "SpatVector")) {
    area <- sf::st_as_sf(area)
  }
  zip <- file.path(fs::dir_create(destinationPath), basename(src[["url"]]))
  workflowtools::download_once(src[["url"]], zip)
  workflowtools::archive_extract_once(zip, dir = destinationPath)
  eco <- sf::st_as_sf(spatialutils::read_vector(file.path(destinationPath, src[["shp"]])))
  eco <- sf::st_transform(eco, sf::st_crs(area))
  eco[which(lengths(sf::st_intersects(eco, area)) > 0), ]
}
