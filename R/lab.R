#' Urban-fabric typology from buildings and cells
#'
#' The whole typology chain on cells that are already
#' given: building and cell characters, contextual statistics over k-order
#' queen contiguity, standardisation, principal components, the number of
#' types by the elbow rule, clustering and type cards.
#'
#' @param buildings List of building polygons, or an sf / sfc object.
#' @param cells List of cell polygons, or an sf / sfc object.
#' @param building_of Building index per cell (\code{NA} for an empty cell).
#' @param height Optional building heights in metres.
#' @param characters Optional primary character keys (building and cell
#'   level); default every available key.
#' @param order Contiguity order of the contextual neighbourhoods.
#' @param stats Contextual statistics, see [describe_neighbourhoods()].
#' @param standardise_method \code{"z"} or \code{"robust"}.
#' @param pca_variance Share of variance kept by the principal components.
#' @param k Number of types, at least 2; \code{NULL} chooses it with [select_k()].
#' @param k_min,k_max Range searched when \code{k} is \code{NULL}.
#' @param method \code{"kmeans"} or \code{"ward"}.
#' @param seed Seed.
#' @param n_init k-means starts of the final clustering (see [cluster_fit()]).
#' @return A list with \code{primary} (data frame of primary characters per
#'   cell), \code{context} (contextual characters), \code{pca} (see [pca()]),
#'   \code{diagnostics} (see [select_k()], \code{NULL} when \code{k} is given),
#'   \code{k}, \code{labels} (1..k per cell), \code{margin} (see
#'   [cluster_margin()]) and \code{types} (see [type_cards()]).
#' @examples
#' \donttest{
#' town <- demo_town()
#' lab <- morph_typology(town$buildings, town$cells, town$building_of, town$height, k = 6)
#' lab$types
#' adjusted_rand_index(lab$labels, town$truth)
#' }
#' @export
morph_typology <- function(buildings, cells, building_of, height = NULL, characters = NULL,
                           order = 3L, stats = c("mean", "iqr", "simpson"),
                           standardise_method = c("z", "robust"), pca_variance = 0.95, k = NULL,
                           k_min = 2L, k_max = 12L, method = c("kmeans", "ward"), seed = 42L,
                           n_init = 30L) {
  standardise_method <- match.arg(standardise_method)
  method <- match.arg(method)
  if (!is.null(k) && !(length(k) == 1L && is.finite(k) && k >= 2)) {
    stop("A typology needs at least two types: 'k' must be 2 or more (or NULL).", call. = FALSE)
  }
  buildings <- as_polygons(buildings)
  cells <- as_polygons(cells)
  reg <- registry_table()
  bkeys <- if (is.null(characters)) NULL else intersect(characters, reg$key[reg$level == "building"])
  ckeys <- if (is.null(characters)) NULL else intersect(characters, reg$key[reg$level == "cell"])
  bvals <- building_characters(buildings, height, keys = bkeys)
  w <- contiguity(cells, "queen")
  cvals <- cell_characters(cells, buildings, building_of, weights = w, height = height,
                           keys = ckeys, order = order)
  has_b <- !is.na(building_of)
  bcell <- bvals[ifelse(has_b, building_of, 1L), , drop = FALSE]
  bcell[!has_b, ] <- NA_real_
  rownames(bcell) <- NULL
  primary <- cbind(bcell, cvals)
  usable <- vapply(primary, function(v) sum(is.finite(v)) > 1L && stats::sd(v, na.rm = TRUE) > 0, TRUE)
  primary <- primary[, usable, drop = FALSE]
  ctx <- contextual(primary, w, stats = stats, order = order)
  feats <- cbind(primary, ctx)
  sc <- standardise(feats, standardise_method)$scores
  p <- pca(sc, pca_variance)
  diag <- NULL
  if (is.null(k)) {
    diag <- select_k(p$scores, k_min, k_max, seed = seed, method = method)
    k <- diag$chosen_k
  }
  labels <- cluster_fit(p$scores, k, method = method, seed = seed, n_init = n_init)
  area <- if ("cell_area" %in% names(primary)) primary$cell_area else vapply(cells, polygon_area, 0)
  naming <- intersect(c("bld_area", "bld_height", "bld_shared_walls", "bld_elongation",
                        "nbr_alignment", "cell_coverage", "bld_squareness"), names(primary))
  types <- type_cards(feats[, unique(c(names(primary), naming)), drop = FALSE], labels, area,
                      profile = names(primary))
  list(primary = primary, context = ctx, pca = p, diagnostics = diag, k = as.integer(k),
       labels = labels, margin = cluster_margin(p$scores, labels), types = types)
}
