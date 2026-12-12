utils::globalVariables(c("FMU_NAME", "Name"))

#' Study areas available for LandWeb simulations
#'
#' @return `LandWebStudyAreas` is a data.frame` with 4 columns:
#' - `Name` specifies the shortname of the study area for use with simulation setup;
#' - `Province` identifies the location of the study area;
#' - `ID` corresponds to the polygon ID of the Updated FMA Boundaries polygons;
#' - `Description` provides the full study area name and additional context (if any);
#'
#' @export
LandWebStudyAreas <- tibble::tribble(
  ~Name           , ~Province     , ~ID              , ~Description                                    ,

  ## by company / FMA
  "AlPac"         , "AB"          , "38"             , "ALPAC Forest Products Incorporated"            ,
  "ANC"           , "AB"          , "39"             , "ANC Timber Ltd."                               ,
  "BlueRidge"     , "AB"          , "40"             , "Blueridge Lumber Inc."                         ,
  "DMI"           , "AB"          , "42, 43"         , "Mercer Peace River Pulp Ltd. (formerly DMI)"   ,
  "Edson"         , "AB"          , "53"             , "West Fraser Mills Ltd. (Edson)"                ,
  "FMANWT"        , "NWT"         , "59"             , "Fort Resolution"                               ,
  "FMANWT2"       , "NWT"         , "58"             , "Fort Providence"                               ,
  "LP_BC"         , "BC"          , "5, 6"           , "Lousiana Pacific (British Columbia)"           ,
  "LP_MB"         , "MB"          , "32"             , "Lousiana Pacific (Manitoba)"                   ,
  "Manning"       , "AB"          , "45"             , "Manning Diversified Forest Products Ltd."      ,
  "MillarWestern" , "AB"          , "46"             , "Millar Western Forest Products Ltd."           ,
  "Mistik"        , "SK"          , "15"             , "Mistik"                                        ,
  "MPR"           , "AB"          , "42, 43"         , "Mercer Peace River Pulp Ltd. (formerly DMI)"   ,
  "SprayLake"     , "AB"          , "47"             , "Spray Lake Sawmills (1980) Ltd."               ,
  "Sundre"        , "AB"          , "48"             , "Sundre Forest Products Inc."                   ,
  "Tolko_AB_N"    , "AB"          , "50"             , "Tolko Industries Ltd. (Alberta North)"         ,
  "Tolko_AB_S"    , "AB"          , "44, 49, 51"     , "Tolko Industries Ltd. (Alberta South)"         ,
  "Tolko_SK"      , "SK"          , "22"             , "Tolko (Saskatchewan)"                          ,
  "Vanderwell"    , "AB"          , "51, 52"         , "Vanderwell Contractors (1971) Ltd."            ,
  "WestFraser_N"  , "AB"          , "44, 51, 55"     , "West Fraser Mills Ltd. (Slave Lake)"           ,
  "WestFraser_S"  , "AB"          , "53, 54"         , "West Fraser Mills Ltd. (Edson + Hinton)"       ,
  "WeyCo_GP"      , "AB"          , "56"             , "Weyerhauser Company Ltd. (Grand Prairie)"      ,
  "WeyCo_PT"      , "AB"          , "57"             , "Weyerhauser Company Ltd. (Pembina Timberland)" ,
  "WeyCo_SK"      , "SK"          , "21"             , "Weyerhauser Company Ltd. (Pasquia-Porcupine)"  ,

  ## Alberta subregions / by FMU
  "FMU"           , "AB"          , NA_character_    , "Alberta Forest Management Units"               ,
  "NWAB"          , "AB"          , "42, 43, 45, 50" , "Northwestern Alberta"                          ,

  ## Full LandWeb study area
  "LandWeb"       , NA_character_ , NA_character_    , "full LandWeb study area"                       ,

  ## by province
  "provAB"        , "AB"          , "38--57"         , "Alberta"                                       ,
  "provMB"        , "MB"          , "31, 32, 33"     , "Manitoba"                                      ,
  "provNWT"       , "NWT"         , "58, 59"         , "Northwest Territories"                         ,
  "provSK"        , "SK"          , "7--30"          , "Saskatchewan"                                  ,

  ## small test area
  "random"        , "AB"          , NA_character_    , "Small random study area used for testing"
) |>
  data.frame()

#' @param name character specifying the study area name. Must be one of `LandWebStudyAreas$Name`.
#'
#' @return `studyAreaProv` returns a character indicating the province the study area is in.
#'
#' @export
#' @rdname LandWebStudyAreas
studyAreaProv <- function(name) {
  ## use startsWith() to allow name with a runName suffix (e.g., '_v3')
  dplyr::filter(LandWebStudyAreas, startsWith(name, Name))[["Province"]]
}

#' @param prov character specifying the province abbreviation (i.e., "AB", "BC", "MB", "NWT", or "SK").
#'
#' @return `studyAreaIn` returns a logical indicating whether study area `name` is in `prov`.
#'
#' @export
#' @rdname LandWebStudyAreas
studyAreaIn <- function(name, prov) {
  Province <- studyAreaProv(name)
  is.na(Province) || (Province == prov)
}

#' Extract boundary polygon(s) for LandWeb forest management area(s)
#'
#' @param fmas  `sf` object with LandWeb FMA boundaries
#'
#' @param name  A character (regex) string to match.
#'
#' @return `sf` polygons object
#'
#' @export
extractFMA <- function(fmas, name) {
  sel <- grepl(name, fmas[["Name"]])
  if (!any(sel) && "FMA_NAME" %in% names(fmas)) {
    ## The v10 FMA shapefile lacks canonical short names in `Name`; fall back to matching the
    ## study area's full name (`LandWebStudyAreas$Description`) against `FMA_NAME`.
    ## TODO: many study areas' Description still differs from the v10 `FMA_NAME` values
    ## (e.g. "ALPAC Forest Products ..." vs "Alberta-Pacific Forest Industries Inc."); the v10
    ## file also uses a different ID scheme (FMA_NUM) -- needs a curated Name crosswalk.
    desc <- LandWebStudyAreas[["Description"]][startsWith(name, LandWebStudyAreas[["Name"]])]
    if (length(desc) == 1L) {
      sel <- !is.na(fmas[["FMA_NAME"]]) & fmas[["FMA_NAME"]] == desc
    }
  }
  fmas[sel, ]
}

#' Extract boundary polygon(s) for Alberta forest management unit(s)
#'
#' @param fmus  `sf` object with Alberta FMU boundaries
#'
#' @param name  A character (regex) string to match.
#'
#' @return `sf` polygons object
#'
#' @export
extractFMU <- function(fmus, name) {
  dplyr::filter(fmus, FMU_NAME == name)
}

#' Extract boundary polygon(s) for a LandWeb study area
#'
#' Resolves a study-area `name` to an `sf` boundary. The primary case is a **tile of the
#' partition** of the LandWeb area ([studyAreaPartition()]): the group's whole land, its tenures
#' and its untenured land. Alberta FMU names and the `"random"` test area are
#' handled specially. A name that is not a tile but is an **ecoregion study-area group** of the
#' crosswalk (see [build_studyarea_crosswalk()]) resolves to the union of its member FMA/TSA/FML
#' polygons, looked up in `crosswalk`, and legacy single-FMA registry names ([LandWebStudyAreas])
#' still resolve for back-compatibility. Two kinds of crosswalk group are an error instead: one
#' whose tenures all lie outside the partition's jurisdictions (the Ontario groups), and one whose
#' tenures are in the partition but in tiles of other names (a group merged, split or renamed by
#' the partition); the error names the tiles that hold its tenures. [prepStudyAreaTenures()] is the
#' union of a tile's own tenures.
#'
#' @param name A study-area group token (e.g. `"WesternAlbertaUpland"`), an Alberta
#'   FMU name, `"random"`, or a legacy [LandWebStudyAreas] name.
#' @param crosswalk the study-area grouping crosswalk (see [studyAreaCrosswalk()]).
#'   If `NULL` (default) it is built/loaded via [studyAreaCrosswalk()]; pass a
#'   precomputed one (e.g. a cached pipeline target) to avoid rebuilding it.
#'
#' @inheritParams prepFMAs
#'
#' @return `sf` polygons object.
#'
#' @export
prepStudyArea <- function(name, destinationPath, targetCRS = LandWebCRS, crosswalk = NULL) {
  if (grepl("random", name)) {
    return(prepTestStudyArea(destinationPath, targetCRS, .seed = 867))
  }
  if (grepl("FMU", name)) {
    return(prepFMUs(destinationPath, targetCRS) |> extractFMU(name))
  }
  ## a tile of the partition of the LandWeb area (the whole-area study-area groups)
  part <- studyAreaPartition(destinationPath, targetCRS)
  tiles <- part$tiles
  if (name %in% tiles[["group"]]) {
    tile <- tiles[tiles[["group"]] == name, ]
    return(sf::st_sf(studyAreaName = name, geometry = sf::st_geometry(tile)))
  }
  ## a current ecoregion study-area GROUP: union the group's member FMAs.
  if (is.null(crosswalk)) {
    crosswalk <- studyAreaCrosswalk(destinationPath, targetCRS)
  }
  .stopIfRenamed(name, part)
  ## a current group whose tenures are all outside the partition's jurisdictions (the Ontario
  ## groups) has no tile, and is not simulated: do not hand back its tenures instead
  if (name %in% crosswalk[["group"]] && !name %in% part$crosswalk[["group"]]) {
    stop(
      "study area '",
      name,
      "' is outside the simulated jurisdictions: it has no tile in `studyAreaPartition()`, ",
      "and all its tenures lie outside them.",
      call. = FALSE
    )
  }
  if (name %in% crosswalk[["group"]]) {
    return(.extractStudyAreaGroup(prepFMAs(destinationPath, targetCRS), name, crosswalk))
  }
  ## legacy single-FMA / registry name (backward compatible).
  if (grepl(paste(LandWebStudyAreas$Name, collapse = "|"), name)) {
    return(prepFMAs(destinationPath, targetCRS) |> extractFMA(name))
  }
  stop(
    "study area '",
    name,
    "' is not a grouping (see `studyAreaCrosswalk()$group`), ",
    "an Alberta FMU, or a legacy study area (`LandWebStudyAreas$Name`)."
  )
}

#' @return `prepStudyAreaTenures` returns the tenures of tile `name` as one `sf` polygon in column
#'   `studyAreaName`: the crosswalk tenures in the tile (its `members`, matched by `name_short` in
#'   the crosswalk of [studyAreaPartition()], or `crosswalk`) and the tenures the crosswalk dropped
#'   that joined the tile (the `dropped_members` attribute), so that it matches the tile's tenured
#'   land. Where the partition split a crosswalk group (e.g. its NT tenure went to another tile), a
#'   tile with the group's name holds only its own part. A crosswalk group with no tile of its name
#'   is an error naming the tiles that hold its tenures.
#'
#' @export
#' @rdname prepStudyArea
prepStudyAreaTenures <- function(name, destinationPath, targetCRS = LandWebCRS, crosswalk = NULL) {
  part <- studyAreaPartition(destinationPath, targetCRS)
  if (is.null(crosswalk)) {
    crosswalk <- part$crosswalk
  }
  .stopIfRenamed(name, part)
  tiles <- part$tiles
  if (!name %in% tiles[["group"]]) {
    stop("no tile '", name, "' in `studyAreaPartition()`.", call. = FALSE)
  }
  shorts <- strsplit(tiles[["members"]][tiles[["group"]] == name], ", ", fixed = TRUE)[[1L]]
  fma <- crosswalk[["fma_name"]][crosswalk[["name_short"]] %in% shorts]
  own <- data.frame(group = rep(name, length(fma)), fma_name = fma, stringsAsFactors = FALSE)
  dropped <- attr(part, "dropped_members")
  extra <- dropped[["fma_name"]][dropped[["tile"]] == name]
  .extractStudyAreaGroup(prepFMAs(destinationPath, targetCRS), name, own, extra)
}

## Stop for a group of the partition's crosswalk (tenures in the jurisdictions) that has no tile of
## its name: the partition merged, split or renamed it. Names the tiles holding its tenures.
.stopIfRenamed <- function(name, part) {
  cw <- part$crosswalk
  tiles <- part$tiles
  if (name %in% tiles[["group"]] || !name %in% cw[["group"]]) {
    return(invisible(FALSE))
  }
  shorts <- cw[["name_short"]][cw[["group"]] == name]
  held <- vapply(
    strsplit(tiles[["members"]], ", ", fixed = TRUE),
    function(m) any(shorts %in% m),
    logical(1)
  )
  stop(
    "study area '",
    name,
    "' is a current group whose tenures are in the partition, but there is no tile of that name: ",
    "its tenures are in tile(s) ",
    paste(sQuote(tiles[["group"]][held]), collapse = ", "),
    ". Use those names (see the groups table).",
    call. = FALSE
  )
}

#' @param .seed integer specifying the random seed to use to generate study area boundary
#'
#' @export
#' @rdname prepStudyArea
prepTestStudyArea <- function(destinationPath, targetCRS = LandWebCRS, .seed = 867) {
  ansrs <- prepANSRs(destinationPath, targetCRS) ## TODO: why is this needed/used?

  withr::with_seed(.seed, {
    ## random area in Central-East AB
    SpaDES.tools::randomPolygon(ansrs, area = 4e10)
  })
}
