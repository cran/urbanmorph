new_weights <- function(neighbours, kind = "weights", order = 1L) {
  structure(list(n = length(neighbours), neighbours = neighbours, kind = kind,
                 order = as.integer(order)), class = "morph_weights")
}

#' Spatial weights from index pairs
#'
#' Builds a neighbour list (class \code{morph_weights}) from pairs of 1-based
#' unit indices. Self pairs and duplicates are dropped; neighbours are sorted.
#'
#' @param n Number of units.
#' @param i,j Integer vectors of paired unit indices.
#' @param kind A label stored with the weights.
#' @param symmetric Add each pair in both directions.
#' @return An object of class \code{morph_weights}: a list with \code{n},
#'   \code{neighbours} (list of integer vectors, the unit itself excluded),
#'   \code{kind} and \code{order}.
#' @examples
#' w <- weights_from_pairs(4, c(1, 2, 3), c(2, 3, 4))
#' w$neighbours
#' @export
weights_from_pairs <- function(n, i, j, kind = "weights", symmetric = TRUE) {
  i <- as.integer(i)
  j <- as.integer(j)
  if (symmetric) {
    ii <- c(i, j)
    j <- c(j, i)
    i <- ii
  }
  keep <- i != j
  i <- i[keep]
  j <- j[keep]
  nb <- split(j, factor(i, levels = seq_len(n)))
  nb <- lapply(nb, function(v) sort(unique(v)))
  names(nb) <- NULL
  new_weights(nb, kind)
}

#' @export
print.morph_weights <- function(x, ...) {
  card <- cardinalities(x)
  cat(sprintf("<morph_weights> %s, order %d: %d units, mean %.2f neighbours (min %d, max %d)\n",
              x$kind, x$order, x$n, if (x$n) mean(card) else 0,
              if (x$n) min(card) else 0L, if (x$n) max(card) else 0L))
  invisible(x)
}

#' Number of neighbours of each unit
#'
#' @param w A \code{morph_weights} object.
#' @return Integer vector.
#' @examples
#' cardinalities(weights_from_pairs(3, c(1, 2), c(2, 3)))
#' @export
cardinalities <- function(w) vapply(w$neighbours, length, 0L)

#' Higher-order neighbourhoods
#'
#' Units within \code{k} topological steps (or exactly \code{k} steps).
#'
#' @param w A \code{morph_weights} object.
#' @param k Order, at least 1.
#' @param lower_order \code{TRUE}: every unit within \code{k} steps;
#'   \code{FALSE}: units exactly \code{k} steps away.
#' @return A \code{morph_weights} object of order \code{k}.
#' @examples
#' w <- weights_from_pairs(5, 1:4, 2:5)
#' higher_order(w, 2)$neighbours[[3]]
#' @export
higher_order <- function(w, k, lower_order = TRUE) {
  k <- as.integer(k)
  if (k < 1L) stop("The neighbourhood order must be at least 1.", call. = FALSE)
  if (k == 1L) return(w)
  nb <- w$neighbours
  out <- vector("list", w$n)
  for (i in seq_len(w$n)) {
    seen <- c(i, nb[[i]])
    frontier <- nb[[i]]
    level <- nb[[i]]
    for (s in seq_len(k - 1L)) {
      nxt <- unique(unlist(nb[frontier], use.names = FALSE))
      nxt <- nxt[!nxt %in% seen]
      if (!length(nxt)) {
        level <- integer(0)
        break
      }
      seen <- c(seen, nxt)
      frontier <- nxt
      level <- nxt
    }
    out[[i]] <- sort(if (lower_order) seen[-1L] else level)
  }
  new_weights(out, w$kind, k)
}

#' Neighbourhoods including the focal unit
#'
#' @param w A \code{morph_weights} object.
#' @return List of integer vectors, the focal unit first.
#' @examples
#' with_self(weights_from_pairs(3, c(1, 2), c(2, 3)))
#' @export
with_self <- function(w) Map(function(i, v) c(i, v), seq_len(w$n), w$neighbours)

grid_keys <- function(x, y, tol, shift) {
  kx <- floor(x / tol + shift)
  ky <- floor(y / tol + shift)
  paste(sprintf("%.0f", kx - min(kx)), sprintf("%.0f", ky - min(ky)))
}

pairs_sharing <- function(key, owner) {
  d <- unique(data.frame(key = key, owner = owner, stringsAsFactors = FALSE))
  groups <- split(d$owner, d$key)
  groups <- groups[lengths(groups) > 1L]
  if (!length(groups)) return(list(i = integer(0), j = integer(0)))
  pr <- lapply(groups, function(o) utils::combn(sort(o), 2L))
  m <- do.call(cbind, pr)
  list(i = m[1L, ], j = m[2L, ])
}

#' Contiguity weights of polygons
#'
#' Queen neighbours share at least one vertex, rook neighbours at least one
#' edge (the libpysal rule used by momepy). Vertices are matched on a grid of
#' \code{tolerance} metres, twice, the second grid offset by half a cell, so two
#' copies of a vertex a few nanometres apart are always matched.
#'
#' The tolerance is in the units of the coordinates, metres in a projected
#' system, and is not scaled to the data. The default of 1 mm suits layers
#' whose cells were made together (a tessellation, a cadastral export); cells
#' digitised separately or with rounded coordinates can leave gaps of
#' centimetres, and then no vertex is shared. A warning is given when no two
#' polygons are neighbours. Check [cardinalities()] in any case, raise the
#' tolerance to the size of the gaps (below the shortest real edge) or snap the
#' layer first.
#'
#' @param polygons List of polygons, or an sf / sfc object.
#' @param kind \code{"queen"} or \code{"rook"}.
#' @param tolerance Vertex matching tolerance, in coordinate units (metres for
#'   projected data).
#' @return A \code{morph_weights} object.
#' @examples
#' cell <- function(i, j) rbind(c(i, j), c(i + 1, j), c(i + 1, j + 1), c(i, j + 1)) * 10
#' grid <- unlist(lapply(0:4, function(i) lapply(0:4, function(j) cell(i, j))),
#'                recursive = FALSE)
#' cardinalities(contiguity(grid, "queen"))[13]
#' cardinalities(contiguity(grid, "rook"))[13]
#' @export
contiguity <- function(polygons, kind = c("queen", "rook"), tolerance = 1e-3) {
  kind <- match.arg(kind)
  polygons <- as_polygons(polygons)
  n <- length(polygons)
  xs <- list(); ys <- list(); own <- list(); nxt <- list()
  count <- 0L
  for (idx in seq_len(n)) {
    for (p in polygon_parts(polygons[[idx]])) for (ring in p) {
      r <- open_ring(ring)
      m <- nrow(r)
      if (m < 2L) next
      xs[[length(xs) + 1L]] <- r[, 1L]
      ys[[length(ys) + 1L]] <- r[, 2L]
      own[[length(own) + 1L]] <- rep(idx, m)
      nxt[[length(nxt) + 1L]] <- count + c(2:m, 1L)
      count <- count + m
    }
  }
  if (!count) return(new_weights(rep(list(integer(0)), n), kind))
  x <- unlist(xs); y <- unlist(ys); o <- unlist(own); nx <- unlist(nxt)
  pi_ <- integer(0); pj_ <- integer(0)
  for (shift in c(0, 0.5)) {
    vid <- grid_keys(x, y, tolerance, shift)
    if (kind == "queen") {
      pr <- pairs_sharing(vid, o)
    } else {
      v1 <- vid
      v2 <- vid[nx]
      ok <- v1 != v2
      ek <- ifelse(v1 < v2, paste(v1, v2, sep = "|"), paste(v2, v1, sep = "|"))
      pr <- pairs_sharing(ek[ok], o[ok])
    }
    pi_ <- c(pi_, pr$i)
    pj_ <- c(pj_, pr$j)
  }
  if (n > 1L && !length(pi_)) {
    warning(sprintf(paste("No two of the %d polygons share %s at tolerance = %g coordinate units;",
                          "the polygons do not touch, or gaps between them exceed the tolerance."),
                    n, if (kind == "queen") "a vertex" else "an edge", tolerance), call. = FALSE)
  }
  weights_from_pairs(n, pi_, pj_, kind)
}

#' k-nearest-neighbour weights
#'
#' Ties are broken by the lower index. The relation is not symmetric.
#'
#' @param xy Two-column coordinate matrix.
#' @param k Number of neighbours.
#' @return A \code{morph_weights} object.
#' @examples
#' knn_weights(cbind((0:5) * 3, 0), 2)$neighbours[[1]]
#' @export
knn_weights <- function(xy, k) {
  xy <- as_ring(xy)
  n <- nrow(xy)
  if (n < 2L) return(new_weights(rep(list(integer(0)), n), "knn"))
  kk <- min(as.integer(k), n - 1L)
  o <- xy[1L, ]
  xy <- sweep(xy, 2L, o)
  nb <- vector("list", n)
  for (i in seq_len(n)) {
    d <- sqrt((xy[, 1L] - xy[i, 1L])^2 + (xy[, 2L] - xy[i, 2L])^2)
    d[i] <- Inf
    nb[[i]] <- sort(order(d, seq_len(n))[seq_len(kk)])
  }
  new_weights(nb, "knn")
}

#' Distance-band weights
#'
#' Units within \code{threshold} (Euclidean, inclusive) of each other.
#'
#' @param xy Two-column coordinate matrix.
#' @param threshold Distance band.
#' @return A \code{morph_weights} object.
#' @examples
#' distance_band(cbind((0:5) * 3, 0), 6)$neighbours[[1]]
#' @export
distance_band <- function(xy, threshold) {
  xy <- as_ring(xy)
  n <- nrow(xy)
  if (n < 2L || threshold <= 0) return(new_weights(rep(list(integer(0)), n), "distance"))
  xy <- sweep(xy, 2L, xy[1L, ])
  nb <- vector("list", n)
  for (i in seq_len(n)) {
    d <- sqrt((xy[, 1L] - xy[i, 1L])^2 + (xy[, 2L] - xy[i, 2L])^2)
    nb[[i]] <- which(d <= threshold & seq_len(n) != i)
  }
  new_weights(nb, "distance")
}
