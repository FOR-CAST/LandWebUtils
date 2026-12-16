#' The shared 240 m lattice of the LandWeb study-area groups
#'
#' Every study-area group is simulated on one 240 m grid whose cell edges lie at whole multiples of
#' 240 m from the upper-left corner of the SCANFI v2 30 m grid (the anchor). Cropping each group's 30 m
#' layers to an extent snapped outward to that grid, before aggregating by a factor of 8, gives every
#' group the same origin and the same 240 m cells, so neighbouring groups overlap cell for cell and
#' their results can be mosaicked without resampling.
#'
#' * `landweb_lattice_anchor()` is the upper-left corner of the SCANFI v2 30 m grid.
#' * `landweb_lattice_crop()` crops `x` to the study area's extent snapped outward to the lattice
#'   (cells beyond the edge of `x` are `NA`) and masks the result to the study area.
#' * `landweb_on_lattice()` tests whether a raster is at resolution `res` with its cell edges on the
#'   lattice.
#'
#' Both stop when `x` is not in the lattice's coordinate reference system (`crs`): the anchor is a
#' point in that system, so in any other the same numbers name other places, and a raster whose edges
#' happen to fall on whole steps from the anchor would pass.
#'
#' @param x `SpatRaster` in the lattice's coordinate reference system (`crs`) at a resolution that
#'   divides `res` (30 m for the SCANFI layers), with its cell edges a whole number of its cells from
#'   the anchor.
#' @param studyArea `sf`, `sfc` or `SpatVector` polygons; projected to the coordinate reference system
#'   of `x`.
#' @param res lattice step in metres.
#' @param anchor named numeric `c(x =, y =)`: the upper-left corner of the lattice.
#' @param tol how far from a whole number of cells an edge may be and still count as on the lattice.
#' @param crs the coordinate reference system of the lattice, in which `anchor` is a point. `x` must be
#'   in it, as `terra::same.crs()` decides: it compares the definitions, not their names, so SCANFI's
#'   `NAD_1983_Canada_Lambert` counts as `LandWebCRS`.
#'
#' @return `landweb_lattice_anchor()` a named numeric `c(x, y)`. `landweb_lattice_crop()` a
#'   `SpatRaster` at the resolution of `x`, with the study area's extent snapped to the lattice.
#'   `landweb_on_lattice()` a single logical.
#'
#' @name landweb_lattice
NULL

#' @rdname landweb_lattice
#' @export
landweb_lattice_anchor <- function() {
  c(x = -2341500, y = 9436500)
}

## `x` (anything terra::ext() takes) with each edge moved outward to anchor + k * res. x increases to
## the right and y decreases downward, so the edges are counted from the anchor in opposite
## directions. `tol` keeps an edge that is on the lattice from moving a step on rounding error.
.lattice_extent <- function(x, res, anchor, tol = 1e-6) {
  e <- terra::ext(x)
  ax <- anchor[["x"]]
  ay <- anchor[["y"]]
  xmin <- ax + floor((e$xmin - ax) / res + tol) * res
  xmax <- ax + ceiling((e$xmax - ax) / res - tol) * res
  ymax <- ay - floor((ay - e$ymax) / res + tol) * res
  ymin <- ay - ceiling((ay - e$ymin) / res - tol) * res
  terra::ext(xmin, xmax, ymin, ymax)
}

## TRUE for whole numbers, within `tol`.
.is_whole <- function(v, tol) {
  abs(v - round(v)) <= tol
}

## Stop unless `x` is in the lattice's coordinate reference system.
.stop_if_off_lattice_crs <- function(x, crs) {
  if (!terra::same.crs(x, crs)) {
    stop(
      "the raster's coordinate reference system (",
      terra::crs(x, describe = TRUE)$name,
      ") is not the lattice's (`crs`): the anchor is a point in the lattice's system, so the ",
      "raster's cell edges cannot be checked against it."
    )
  }
}

#' @rdname landweb_lattice
#' @export
landweb_lattice_crop <- function(
  x,
  studyArea,
  res = 240,
  anchor = landweb_lattice_anchor(),
  crs = LandWebCRS
) {
  .stop_if_off_lattice_crs(x, crs)
  step <- res / terra::res(x)
  if (any(!.is_whole(step, 1e-6)) || any(round(step) < 1)) {
    stop(
      "the raster's resolution (",
      paste(terra::res(x), collapse = " x "),
      " m) does not divide the lattice step (",
      res,
      " m): the step must be a whole number of its cells."
    )
  }
  rx <- terra::res(x)
  if (
    !.is_whole((terra::xmin(x) - anchor[["x"]]) / rx[[1]], 1e-6) ||
      !.is_whole((anchor[["y"]] - terra::ymax(x)) / rx[[2]], 1e-6)
  ) {
    stop(
      "the raster is not on the LandWeb lattice: its cell edges are not a whole number of cells ",
      "from the anchor (",
      anchor[["x"]],
      ", ",
      anchor[["y"]],
      ")."
    )
  }
  if (inherits(studyArea, c("sf", "sfc"))) {
    studyArea <- terra::vect(studyArea)
  }
  studyArea <- terra::project(studyArea, terra::crs(x))
  e <- .lattice_extent(studyArea, res, anchor)
  if (is.null(terra::intersect(terra::ext(x), e))) {
    stop("the study area does not overlap the raster.")
  }
  out <- terra::crop(x, e) |> terra::extend(e)
  terra::mask(out, studyArea)
}

#' @rdname landweb_lattice
#' @export
landweb_on_lattice <- function(
  x,
  res = 240,
  anchor = landweb_lattice_anchor(),
  tol = 1e-6,
  crs = LandWebCRS
) {
  .stop_if_off_lattice_crs(x, crs)
  if (!isTRUE(all(abs(terra::res(x) - res) <= tol))) {
    return(FALSE)
  }
  .is_whole((terra::xmin(x) - anchor[["x"]]) / res, tol) &&
    .is_whole((anchor[["y"]] - terra::ymax(x)) / res, tol)
}
