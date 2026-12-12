#' Convert input to a list of polygons
#'
#' Accepts a list of polygons in the package's nesting (a ring matrix, a list
#' of rings, or a list of polygons per feature), an \code{sfc} geometry column,
#' or an \code{sf} data frame (its active geometry column). sf itself is not
#' needed: its geometries already use the same nesting of lists and matrices.
#' Coordinates beyond x and y are dropped.
#'
#' @param x Polygons, an sfc of POLYGON / MULTIPOLYGON, or an sf data frame.
#' @return A plain list, one element per feature.
#' @examples
#' sq <- rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 10))
#' length(as_polygons(list(sq, sq + 20)))
#' @export
as_polygons <- function(x) {
  if (inherits(x, "sf")) x <- x[[attr(x, "sf_column")]]
  if (is.matrix(x)) x <- list(x)
  if (inherits(x, "sfc")) {
    x <- lapply(x, unclass)
  } else {
    x <- unclass(x)
  }
  attributes(x) <- NULL
  x
}

#' Cell characters
#'
#' Characters of tessellation cells (or plots) linked to buildings: cell shape,
#' coverage, floor area ratio, neighbourhood counts and areas, and the
#' building-to-building relations along cell contiguity (alignment, neighbour
#' distance, mean interbuilding distance within three steps and building
#' adjacency). See [morph_indicators()] for the formulas.
#'
#' @param cells List of cell polygons, or an sf / sfc object.
#' @param buildings List of building polygons, or an sf / sfc object.
#' @param building_of Integer vector, for each cell the index of its building
#'   in \code{buildings}, \code{NA} for a cell without a building.
#' @param weights Optional \code{morph_weights} over the cells; queen
#'   contiguity by default.
#' @param height Optional building heights (one per building).
#' @param keys Optional character keys; default all cell keys.
#' @param floor_height Storey height in metres for the floor area ratio.
#' @param order Neighbourhood order for reach, interbuilding distance and adjacency.
#' @return Data frame, one row per cell.
#' @examples
#' sq <- function(x0, y0, w) rbind(c(x0, y0), c(x0 + w, y0), c(x0 + w, y0 + w), c(x0, y0 + w))
#' cells <- lapply(0:4, function(i) sq(16 * i, 0, 16))
#' bld <- lapply(0:4, function(i) sq(16 * i + 3, 3, 10))
#' cell_characters(cells, bld, 1:5)[, c("cell_coverage", "nbr_distance")]
#' @export
cell_characters <- function(cells, buildings, building_of, weights = NULL, height = NULL,
                            keys = NULL, floor_height = 3, order = 3L) {
  cells <- as_polygons(cells)
  buildings <- as_polygons(buildings)
  n <- length(cells)
  nb_b <- length(buildings)
  if (length(building_of) != n) stop("'building_of' must have one value per cell.", call. = FALSE)
  if (is.null(height)) height <- rep(NA_real_, nb_b)
  want <- want_keys(keys, "cell")
  reg <- registry_table()
  if (!any(is.finite(height))) want <- want[!want %in% reg$key[reg$needs == "height"]]
  w <- if (is.null(weights)) contiguity(cells, "queen") else weights
  if (w$n != n) stop("The weights do not match the cells (different unit count).", call. = FALSE)
  has_b <- !is.na(building_of)
  bp <- ifelse(has_b, building_of, 1L)
  brec <- lapply(buildings, shape_record)
  b_area_all <- vapply(brec, function(r) r$area, 0)
  b_orient_all <- vapply(brec, function(r) if (is.null(r$mrr_angle)) NA_real_ else cardinal_deviation(r$mrr_angle), 0)
  crec <- lapply(cells, shape_record)
  area <- vapply(crec, function(r) r$area, 0)
  pick <- function(f) vapply(crec, function(r) if (is.null(r$mrr_area)) NA_real_ else f(r), 0)
  out <- list()
  b_area <- ifelse(has_b, b_area_all[bp], NA_real_)
  b_orient <- ifelse(has_b, b_orient_all[bp], NA_real_)
  orient <- pick(function(r) cardinal_deviation(r$mrr_angle))
  if ("cell_area" %in% want) out$cell_area <- area
  if ("cell_circ_compact" %in% want) out$cell_circ_compact <- pick(function(r) ratio_or_na(r$area, pi * r$sec_r^2))
  if ("cell_elongation" %in% want) out$cell_elongation <- pick(function(r) ratio_or_na(r$mrr_width, r$mrr_length))
  if ("cell_orientation" %in% want) out$cell_orientation <- orient
  if ("cell_alignment" %in% want) out$cell_alignment <- abs(b_orient - orient)
  safe_area <- ifelse(area > 0, area, NA_real_)
  if ("cell_coverage" %in% want) out$cell_coverage <- ifelse(has_b, b_area / safe_area, 0)
  if ("cell_far" %in% want) {
    h <- ifelse(has_b, height[bp], NA_real_)
    fa <- ifelse(has_b, b_area * floor(h / floor_height), 0)
    out$cell_far <- ifelse(has_b & !is.finite(h), NA_real_, fa / safe_area)
  }
  nbrs <- w$neighbours
  if ("cell_neighbours" %in% want) out$cell_neighbours <- as.numeric(cardinalities(w))
  if ("cell_covered" %in% want) out$cell_covered <- area + vapply(nbrs, function(v) sum(area[v]), 0)
  wk <- NULL
  if (any(c("cell_reach_n", "cell_reach_area", "nbr_mibd", "nbr_adjacency") %in% want)) {
    wk <- higher_order(w, order)
    if ("cell_reach_n" %in% want) out$cell_reach_n <- as.numeric(cardinalities(wk)) + 1
    if ("cell_reach_area" %in% want) out$cell_reach_area <- area + vapply(wk$neighbours, function(v) sum(area[v]), 0)
  }
  if ("nbr_alignment" %in% want) {
    out$nbr_alignment <- vapply(seq_len(n), function(i) {
      v <- nbrs[[i]]
      v <- v[has_b[v]]
      if (!has_b[i] || !length(v)) NA_real_ else mean(abs(b_orient[i] - b_orient[v]))
    }, 0)
  }
  # distances between the buildings of contiguous cells (each pair once)
  pr_a <- rep(seq_len(n), lengths(nbrs))
  pr_b <- unlist(nbrs, use.names = FALSE)
  keep <- pr_a < pr_b & has_b[pr_a] & has_b[pr_b]
  pr_a <- pr_a[keep]
  pr_b <- pr_b[keep]
  pd <- NULL
  if (any(c("nbr_distance", "nbr_mibd") %in% want)) {
    pd <- vapply(seq_along(pr_a), function(t) {
      polygon_distance(buildings[[bp[pr_a[t]]]], buildings[[bp[pr_b[t]]]])
    }, 0)
  }
  if ("nbr_distance" %in% want) {
    s <- numeric(n); c0 <- numeric(n)
    for (t in seq_along(pr_a)) {
      s[pr_a[t]] <- s[pr_a[t]] + pd[t]; s[pr_b[t]] <- s[pr_b[t]] + pd[t]
      c0[pr_a[t]] <- c0[pr_a[t]] + 1; c0[pr_b[t]] <- c0[pr_b[t]] + 1
    }
    out$nbr_distance <- ifelse(has_b & c0 > 0, s / pmax(c0, 1), NA_real_)
  }
  if (any(c("nbr_mibd", "nbr_adjacency") %in% want)) {
    hoods <- with_self(wk)
    if ("nbr_adjacency" %in% want) {
      tp <- touching_pairs(buildings)
      struct <- components(nb_b, tp$i, tp$j)
      out$nbr_adjacency <- vapply(seq_len(n), function(i) {
        h <- hoods[[i]]
        h <- h[has_b[h]]
        if (!has_b[i] || !length(h)) NA_real_ else length(unique(struct[bp[h]])) / length(h)
      }, 0)
    }
    if ("nbr_mibd" %in% want) {
      out$nbr_mibd <- vapply(seq_len(n), function(i) {
        if (!has_b[i]) return(NA_real_)
        h <- hoods[[i]]
        h <- h[has_b[h]]
        sel <- pr_a %in% h & pr_b %in% h
        if (any(sel)) mean(pd[sel]) else NA_real_
      }, 0)
    }
  }
  as.data.frame(out[intersect(want, names(out))])
}

#' Block characters
#'
#' Characters of blocks (street enclosures): size, shape, the buildings whose
#' point on surface falls in the block, coverage and the number of cells per
#' hectare.
#'
#' @param blocks List of block polygons, or an sf / sfc object.
#' @param buildings List of building polygons, or an sf / sfc object.
#' @param cells Optional list of cell polygons for the weighted cell count.
#' @param keys Optional character keys; default all block keys.
#' @return Data frame, one row per block, with an attribute \code{"block_of"}
#'   giving the block index of each building (\code{NA} outside every block).
#' @examples
#' blk <- list(rbind(c(0, 0), c(100, 0), c(100, 50), c(0, 50)))
#' bld <- list(rbind(c(10, 10), c(20, 10), c(20, 20), c(10, 20)))
#' block_characters(blk, bld)
#' @export
block_characters <- function(blocks, buildings, cells = NULL, keys = NULL) {
  blocks <- as_polygons(blocks)
  buildings <- as_polygons(buildings)
  want <- want_keys(keys, "block")
  nb <- length(blocks)
  block_of <- function(polys) {
    vapply(polys, function(g) {
      p <- point_on_surface(g)
      for (c in seq_len(nb)) if (point_in_polygon(p[["x"]], p[["y"]], blocks[[c]])) return(c)
      NA_integer_
    }, 0L)
  }
  recs <- lapply(blocks, shape_record)
  area <- vapply(recs, function(r) r$area, 0)
  safe <- ifelse(area > 0, area, NA_real_)
  bb <- block_of(buildings)
  out <- list()
  if ("blk_area" %in% want) out$blk_area <- area
  if ("blk_perimeter" %in% want) out$blk_perimeter <- vapply(recs, function(r) r$perimeter, 0)
  pick <- function(f) vapply(recs, function(r) if (is.null(r$mrr_area)) NA_real_ else f(r), 0)
  if ("blk_circ_compact" %in% want) out$blk_circ_compact <- pick(function(r) ratio_or_na(r$area, pi * r$sec_r^2))
  if ("blk_elongation" %in% want) out$blk_elongation <- pick(function(r) ratio_or_na(r$mrr_width, r$mrr_length))
  if ("blk_cwa" %in% want) {
    out$blk_cwa <- pick(function(r) {
      if (r$perimeter > 0) 2 * r$sec_r * (4 / pi - 16 * r$area / r$perimeter^2) else NA_real_
    })
  }
  if ("blk_buildings" %in% want) out$blk_buildings <- as.numeric(tabulate(bb[!is.na(bb)], nbins = nb))
  if ("blk_coverage" %in% want) {
    ba <- vapply(buildings, polygon_area, 0)
    s <- vapply(seq_len(nb), function(c) sum(ba[!is.na(bb) & bb == c]), 0)
    out$blk_coverage <- s / safe
  }
  if ("blk_cells_ha" %in% want && !is.null(cells)) {
    cb <- block_of(as_polygons(cells))
    out$blk_cells_ha <- tabulate(cb[!is.na(cb)], nbins = nb) / (safe / 10000)
  }
  res <- as.data.frame(out)
  attr(res, "block_of") <- bb
  res
}
