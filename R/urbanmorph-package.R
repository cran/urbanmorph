#' urbanmorph: Urban Morphometrics and Urban-Fabric Typology
#'
#' The analytical core of the QGIS plugin 02Morphometrics in base R:
#' shape characters of building footprints, tessellation cells and blocks,
#' spatial weights (queen and rook contiguity, higher order, k nearest
#' neighbours, distance band), contextual statistics over k-order
#' neighbourhoods, standardisation, principal components, k-means++ and Ward
#' clustering with model-selection diagnostics, and rule-based type cards.
#'
#' Polygons are plain lists of two-column coordinate matrices with the same
#' nesting as sf (see [polygon_parts()] and [as_polygons()]), so sf objects can
#' be passed directly and sf is not required.
#'
#' @keywords internal
"_PACKAGE"
