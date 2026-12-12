# Polygon representation (the same nesting as sf, without needing sf):
#   ring         numeric matrix, two columns (x, y), closed or open
#   polygon      list of rings, exterior first, holes after
#   multipolygon list of polygons
# A bare matrix is read as a polygon without holes. Every shape measure works on
# coordinates centred on the first vertex, so data far from the projection origin
# (UTM northings of millions of metres) loses no precision.

as_ring <- function(r) {
  r <- as.matrix(r)
  if (ncol(r) < 2L) stop("A ring needs two coordinate columns.", call. = FALSE)
  r <- r[, 1:2, drop = FALSE]
  storage.mode(r) <- "double"
  dimnames(r) <- NULL
  r
}

#' Normalise a polygon or multipolygon to a list of polygon parts
#'
#' Accepts a ring matrix, a polygon (list of rings) or a multipolygon (list of
#' polygons), including the matching \code{sfg} objects of the sf package, and
#' returns a list of parts, each a list of two-column ring matrices.
#'
#' @param g A ring matrix, polygon or multipolygon.
#' @return A list of polygon parts; each part is a list of rings (exterior first).
#' @examples
#' sq <- rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 10))
#' length(polygon_parts(sq))
#' @export
polygon_parts <- function(g) {
  if (is.null(g)) return(list())
  if (is.matrix(g) || is.data.frame(g)) return(list(list(as_ring(g))))
  g <- unclass(g)
  if (!length(g)) return(list())
  if (is.matrix(g[[1L]]) || is.data.frame(g[[1L]])) return(list(lapply(g, as_ring)))
  lapply(g, function(p) lapply(unclass(p), as_ring))
}

#' Drop the closing vertex and consecutive duplicate vertices of a ring
#'
#' @param ring Two-column coordinate matrix.
#' @return The open ring (first vertex not repeated at the end).
#' @examples
#' open_ring(rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 0)))
#' @export
open_ring <- function(ring) {
  r <- as_ring(ring)
  n <- nrow(r)
  if (n > 1L && all(r[1L, ] == r[n, ])) r <- r[-n, , drop = FALSE]
  if (nrow(r) > 1L) {
    keep <- c(TRUE, rowSums(r[-1L, , drop = FALSE] != r[-nrow(r), , drop = FALSE]) > 0)
    r <- r[keep, , drop = FALSE]
    n <- nrow(r)
    if (n > 1L && all(r[1L, ] == r[n, ])) r <- r[-n, , drop = FALSE]
  }
  r
}

shift_next <- function(v) c(v[-1L], v[1L])
shift_prev <- function(v) c(v[length(v)], v[-length(v)])

#' Signed area of a ring (shoelace formula)
#'
#' Counter-clockwise rings give a positive area.
#'
#' @param ring Two-column coordinate matrix (closed or open).
#' @return Signed area in squared coordinate units.
#' @examples
#' ring_area(rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 10)))
#' @export
ring_area <- function(ring) {
  r <- open_ring(ring)
  if (nrow(r) < 3L) return(0)
  x <- r[, 1L] - r[1L, 1L]
  y <- r[, 2L] - r[1L, 2L]
  0.5 * (sum(x * shift_next(y)) - sum(y * shift_next(x)))
}

#' Length of a ring or line
#'
#' @param ring Two-column coordinate matrix.
#' @param closed Add the closing segment when the ring is open.
#' @return Length in coordinate units.
#' @examples
#' ring_length(rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 10)))
#' @export
ring_length <- function(ring, closed = TRUE) {
  r <- as_ring(ring)
  n <- nrow(r)
  if (n < 2L) return(0)
  if (closed && !all(r[1L, ] == r[n, ])) r <- rbind(r, r[1L, ])
  d <- diff(r)
  sum(sqrt(d[, 1L]^2 + d[, 2L]^2))
}

#' Area, perimeter and centroid of a polygon or multipolygon
#'
#' Holes are subtracted from the area and counted in the perimeter.
#'
#' @param g A ring matrix, polygon or multipolygon (see [polygon_parts()]).
#' @return \code{polygon_area()} and \code{polygon_perimeter()} a number,
#'   \code{polygon_centroid()} a length-2 vector (x, y).
#' @examples
#' ring <- list(rbind(c(0, 0), c(30, 0), c(30, 30), c(0, 30)),
#'              rbind(c(10, 10), c(10, 20), c(20, 20), c(20, 10)))
#' polygon_area(ring)
#' polygon_perimeter(ring)
#' polygon_centroid(ring)
#' @export
polygon_area <- function(g) {
  parts <- polygon_parts(g)
  sum(vapply(parts, function(p) {
    abs(ring_area(p[[1L]])) - sum(vapply(p[-1L], function(r) abs(ring_area(r)), 0))
  }, 0))
}

#' @rdname polygon_area
#' @export
polygon_perimeter <- function(g) {
  parts <- polygon_parts(g)
  sum(vapply(parts, function(p) sum(vapply(p, ring_length, 0)), 0))
}

part_centroid <- function(rings, ox, oy) {
  a_tot <- 0
  cx <- 0
  cy <- 0
  for (k in seq_along(rings)) {
    r <- open_ring(rings[[k]])
    if (nrow(r) < 3L) next
    x <- r[, 1L] - ox
    y <- r[, 2L] - oy
    xn <- shift_next(x)
    yn <- shift_next(y)
    cr <- x * yn - xn * y
    s <- sum(cr)
    if (s == 0) next
    a <- abs(0.5 * s) * (if (k == 1L) 1 else -1)
    cxx <- sum((x + xn) * cr) / (3 * s)
    cyy <- sum((y + yn) * cr) / (3 * s)
    a_tot <- a_tot + a
    cx <- cx + a * cxx
    cy <- cy + a * cyy
  }
  c(a = a_tot, cx = cx, cy = cy)
}

#' @rdname polygon_area
#' @export
polygon_centroid <- function(g) {
  parts <- polygon_parts(g)
  if (!length(parts)) return(c(x = NA_real_, y = NA_real_))
  ox <- parts[[1L]][[1L]][1L, 1L]
  oy <- parts[[1L]][[1L]][1L, 2L]
  acc <- vapply(parts, part_centroid, numeric(3), ox = ox, oy = oy)
  a <- sum(acc["a", ])
  if (a == 0) {
    p <- colMeans(parts[[1L]][[1L]])
    return(c(x = p[[1L]], y = p[[2L]]))
  }
  c(x = sum(acc["cx", ]) / a + ox, y = sum(acc["cy", ]) / a + oy)
}

#' Convex hull of a point set
#'
#' Andrew's monotone chain; counter-clockwise, open, collinear points dropped.
#'
#' @param points Two-column coordinate matrix.
#' @return Two-column matrix of hull vertices (open ring).
#' @examples
#' convex_hull(rbind(c(0, 0), c(2, 0), c(1, 1), c(2, 2), c(0, 2)))
#' @export
convex_hull <- function(points) {
  p <- unique(as_ring(points))
  p <- p[order(p[, 1L], p[, 2L]), , drop = FALSE]
  n <- nrow(p)
  if (n < 3L) return(p)
  o <- p[1L, ]
  q <- sweep(p, 2L, o)
  cross <- function(a, b, c) (b[1L] - a[1L]) * (c[2L] - a[2L]) - (b[2L] - a[2L]) * (c[1L] - a[1L])
  chain <- function(idx) {
    h <- integer(0)
    for (i in idx) {
      while (length(h) >= 2L &&
             cross(q[h[length(h) - 1L], ], q[h[length(h)], ], q[i, ]) <= 0) {
        h <- h[-length(h)]
      }
      h <- c(h, i)
    }
    h
  }
  lower <- chain(seq_len(n))
  upper <- chain(rev(seq_len(n)))
  idx <- c(lower[-length(lower)], upper[-length(upper)])
  p[idx, , drop = FALSE]
}

#' Minimum-area rotated rectangle
#'
#' Rotating calipers over the edges of the convex hull.
#'
#' @param points Two-column coordinate matrix.
#' @param is_hull \code{TRUE} when \code{points} already is an open convex hull.
#' @return A list with \code{area}, \code{length} (longer side), \code{width}
#'   (shorter side), \code{angle} (direction of the longer side in degrees,
#'   \eqn{[0, 180)}) and \code{corners} (4 x 2 matrix).
#' @examples
#' r <- min_rotated_rectangle(rbind(c(0, 0), c(20, 0), c(20, 10), c(0, 10)))
#' r$length / r$width
#' @export
min_rotated_rectangle <- function(points, is_hull = FALSE) {
  hull <- if (is_hull) as_ring(points) else convex_hull(points)
  if (nrow(hull) < 3L) {
    if (nrow(hull) == 2L) {
      d <- hull[2L, ] - hull[1L, ]
      return(list(area = 0, length = sqrt(sum(d^2)), width = 0,
                  angle = (atan2(d[2L], d[1L]) * 180 / pi) %% 180, corners = hull))
    }
    return(list(area = 0, length = 0, width = 0, angle = 0, corners = hull))
  }
  o <- hull[1L, ]
  h <- sweep(hull, 2L, o)
  e <- h[c(2:nrow(h), 1L), , drop = FALSE] - h
  norms <- sqrt(e[, 1L]^2 + e[, 2L]^2)
  ok <- norms > 0
  u <- e[ok, , drop = FALSE] / norms[ok]
  v <- cbind(-u[, 2L], u[, 1L])
  pu <- h %*% t(u)
  pv <- h %*% t(v)
  wu <- apply(pu, 2L, max) - apply(pu, 2L, min)
  wv <- apply(pv, 2L, max) - apply(pv, 2L, min)
  areas <- wu * wv
  k <- which.min(round(areas, 9))
  a <- wu[k]
  b <- wv[k]
  uu <- u[k, ]
  vv <- v[k, ]
  umin <- min(pu[, k]); umax <- max(pu[, k])
  vmin <- min(pv[, k]); vmax <- max(pv[, k])
  corners <- rbind(umin * uu + vmin * vv, umax * uu + vmin * vv,
                   umax * uu + vmax * vv, umin * uu + vmax * vv)
  corners <- sweep(corners, 2L, o, "+")
  if (a >= b) {
    len <- a; wid <- b; d <- uu
  } else {
    len <- b; wid <- a; d <- vv
  }
  list(area = areas[[k]], length = len, width = wid,
       angle = (atan2(d[2L], d[1L]) * 180 / pi) %% 180, corners = corners)
}

circle2 <- function(a, b) {
  c0 <- (a + b) / 2
  list(c = c0, r = sqrt(sum((a - c0)^2)))
}

circle3 <- function(a, b, c) {
  bx <- b[1L] - a[1L]; by <- b[2L] - a[2L]
  cx <- c[1L] - a[1L]; cy <- c[2L] - a[2L]
  d <- 2 * (bx * cy - by * cx)
  if (abs(d) < 1e-18) {
    pts <- list(a, b, c)
    pairs <- list(c(1L, 2L), c(1L, 3L), c(2L, 3L))
    len <- vapply(pairs, function(pq) sqrt(sum((pts[[pq[1L]]] - pts[[pq[2L]]])^2)), 0)
    pq <- pairs[[which.max(len)]]
    return(circle2(pts[[pq[1L]]], pts[[pq[2L]]]))
  }
  ux <- (cy * (bx^2 + by^2) - by * (cx^2 + cy^2)) / d
  uy <- (bx * (cx^2 + cy^2) - cx * (bx^2 + by^2)) / d
  list(c = a + c(ux, uy), r = sqrt(ux^2 + uy^2))
}

#' Smallest enclosing circle
#'
#' Welzl's algorithm in its iterative form on the convex hull vertices.
#'
#' @param points Two-column coordinate matrix.
#' @return Named vector \code{x}, \code{y}, \code{r} (centre and radius).
#' @examples
#' enclosing_circle(rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 10)))
#' @export
enclosing_circle <- function(points) {
  hull <- convex_hull(points)
  if (nrow(hull) == 0L) return(c(x = NA_real_, y = NA_real_, r = NA_real_))
  o <- hull[1L, ]
  p <- sweep(hull, 2L, o)
  if (nrow(p) == 1L) return(c(x = o[[1L]], y = o[[2L]], r = 0))
  tol <- 1e-9 * max(max(abs(p)), 1)
  inside <- function(cc, q) sqrt(sum((q - cc$c)^2)) <= cc$r + tol
  cc <- list(c = p[1L, ], r = 0)
  for (i in 2:nrow(p)) {
    if (inside(cc, p[i, ])) next
    cc <- list(c = p[i, ], r = 0)
    for (j in seq_len(i - 1L)) {
      if (inside(cc, p[j, ])) next
      cc <- circle2(p[i, ], p[j, ])
      for (m in seq_len(j - 1L)) {
        if (!inside(cc, p[m, ])) cc <- circle3(p[i, ], p[j, ], p[m, ])
      }
    }
  }
  c(x = cc$c[[1L]] + o[[1L]], y = cc$c[[2L]] + o[[2L]], r = cc$r)
}

#' Interior angle at each vertex of a ring
#'
#' The angle, in degrees between 0 and 180, between the two edges that meet at
#' each vertex (the momepy convention: a reflex vertex also gives a value below 180).
#'
#' @param ring Two-column coordinate matrix.
#' @return Numeric vector, one angle per vertex of the open ring.
#' @examples
#' vertex_angles(rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 10)))
#' @export
vertex_angles <- function(ring) {
  r <- open_ring(ring)
  n <- nrow(r)
  if (n < 3L) return(numeric(0))
  r <- sweep(r, 2L, r[1L, ])
  prev <- r[c(n, seq_len(n - 1L)), , drop = FALSE] - r
  nxt <- r[c(2:n, 1L), , drop = FALSE] - r
  n1 <- sqrt(rowSums(prev^2))
  n2 <- sqrt(rowSums(nxt^2))
  cs <- rowSums(prev * nxt) / pmax(n1 * n2, 1e-300)
  acos(pmin(pmax(cs, -1), 1)) * 180 / pi
}

#' Deviation of a direction from the nearest cardinal direction
#'
#' @param angle Direction in degrees.
#' @return Deviation in degrees, between 0 and 45 (\code{NA} for a missing angle).
#' @examples
#' cardinal_deviation(c(0, 10, 60, 135))
#' @export
cardinal_deviation <- function(angle) {
  a <- angle %% 90
  out <- pmin(a, 90 - a)
  out[!is.finite(angle)] <- NA_real_
  out
}

#' Densify a ring
#'
#' Points along a closed ring at most \code{step} apart; original vertices are kept.
#'
#' @param ring Two-column coordinate matrix.
#' @param step Largest gap between consecutive points.
#' @return Two-column matrix (open ring).
#' @examples
#' nrow(densify_ring(rbind(c(0, 0), c(10, 0), c(10, 5), c(0, 5)), 0.5))
#' @export
densify_ring <- function(ring, step) {
  r <- open_ring(ring)
  n <- nrow(r)
  if (n < 2L) return(r)
  b <- r[c(2:n, 1L), , drop = FALSE]
  seg <- sqrt(rowSums((b - r)^2))
  m <- pmax(ceiling(seg / step), 1)
  idx <- rep(seq_len(n), m)
  within <- sequence(m) - 1
  t <- within / m[idx]
  r[idx, , drop = FALSE] + (b[idx, , drop = FALSE] - r[idx, , drop = FALSE]) * t
}

# distance from points (px, py) to segments (ax, ay)-(bx, by), all broadcast
point_segment_distance <- function(px, py, ax, ay, bx, by) {
  dx <- bx - ax
  dy <- by - ay
  ll <- dx * dx + dy * dy
  t <- ifelse(ll > 0, ((px - ax) * dx + (py - ay) * dy) / ifelse(ll > 0, ll, 1), 0)
  t <- pmin(pmax(t, 0), 1)
  sqrt((px - (ax + t * dx))^2 + (py - (ay + t * dy))^2)
}

# every boundary segment of a polygon / multipolygon: matrix ax, ay, bx, by
polygon_segments <- function(parts) {
  segs <- list()
  for (p in parts) for (r in p) {
    o <- open_ring(r)
    n <- nrow(o)
    if (n < 2L) next
    nx <- o[c(2:n, 1L), , drop = FALSE]
    segs[[length(segs) + 1L]] <- cbind(o, nx)
  }
  if (!length(segs)) return(matrix(numeric(0), 0L, 4L))
  do.call(rbind, segs)
}

#' Point in polygon test
#'
#' Even-odd rule over all rings, so points in a hole are outside.
#'
#' @param x,y Coordinates of the points.
#' @param g A ring matrix, polygon or multipolygon.
#' @return Logical vector.
#' @examples
#' point_in_polygon(c(5, 15), c(5, 5), rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 10)))
#' @export
point_in_polygon <- function(x, y, g) {
  segs <- polygon_segments(polygon_parts(g))
  inside <- logical(length(x))
  for (s in seq_len(nrow(segs))) {
    ay <- segs[s, 2L]; by <- segs[s, 4L]
    ax <- segs[s, 1L]; bx <- segs[s, 3L]
    hit <- ((ay > y) != (by > y)) & (x < (bx - ax) * (y - ay) / (by - ay) + ax)
    inside <- xor(inside, hit)
  }
  inside
}

#' A point guaranteed to lie inside a polygon
#'
#' The centroid when it falls inside; otherwise the midpoint of the widest
#' interior run of the horizontal line through the centroid (or through the
#' middle of the bounding box).
#'
#' @param g A ring matrix, polygon or multipolygon.
#' @return Named vector \code{x}, \code{y}.
#' @examples
#' l_shape <- rbind(c(0, 0), c(20, 0), c(20, 2), c(2, 2), c(2, 20), c(0, 20))
#' point_on_surface(l_shape)
#' @export
point_on_surface <- function(g) {
  c0 <- polygon_centroid(g)
  if (is.finite(c0[["x"]]) && point_in_polygon(c0[["x"]], c0[["y"]], g)) return(c0)
  segs <- polygon_segments(polygon_parts(g))
  ys <- range(c(segs[, 2L], segs[, 4L]))
  for (yy in c(c0[["y"]], mean(ys))) {
    cr <- ((segs[, 2L] > yy) != (segs[, 4L] > yy))
    if (sum(cr) < 2L) next
    s <- segs[cr, , drop = FALSE]
    xs <- sort(s[, 1L] + (yy - s[, 2L]) * (s[, 3L] - s[, 1L]) / (s[, 4L] - s[, 2L]))
    a <- xs[c(TRUE, FALSE)]
    b <- xs[c(FALSE, TRUE)]
    k <- which.max(b - a)
    return(c(x = (a[k] + b[k]) / 2, y = yy))
  }
  c0
}

seg_orient <- function(ax, ay, bx, by, cx, cy) sign((bx - ax) * (cy - ay) - (by - ay) * (cx - ax))

#' Distance between two polygons
#'
#' Zero when the polygons touch, overlap or one contains the other.
#'
#' @param a,b Ring matrices, polygons or multipolygons.
#' @return Euclidean distance between the two boundaries (0 when they intersect).
#' @examples
#' sq <- function(x0) rbind(c(x0, 0), c(x0 + 10, 0), c(x0 + 10, 10), c(x0, 10))
#' polygon_distance(sq(0), sq(16))
#' @export
polygon_distance <- function(a, b) {
  pa <- polygon_parts(a)
  pb <- polygon_parts(b)
  sa <- polygon_segments(pa)
  sb <- polygon_segments(pb)
  if (!nrow(sa) || !nrow(sb)) return(NA_real_)
  o <- sa[1L, 1:2]
  sa <- sweep(sa, 2L, c(o, o))
  sb <- sweep(sb, 2L, c(o, o))
  m <- nrow(sa)
  k <- nrow(sb)
  A <- sa[rep(seq_len(m), k), , drop = FALSE]
  B <- sb[rep(seq_len(k), each = m), , drop = FALSE]
  o1 <- seg_orient(A[, 1], A[, 2], A[, 3], A[, 4], B[, 1], B[, 2])
  o2 <- seg_orient(A[, 1], A[, 2], A[, 3], A[, 4], B[, 3], B[, 4])
  o3 <- seg_orient(B[, 1], B[, 2], B[, 3], B[, 4], A[, 1], A[, 2])
  o4 <- seg_orient(B[, 1], B[, 2], B[, 3], B[, 4], A[, 3], A[, 4])
  if (any(o1 != o2 & o3 != o4 & o1 != 0 & o2 != 0 & o3 != 0 & o4 != 0)) return(0)
  d <- min(point_segment_distance(A[, 1], A[, 2], B[, 1], B[, 2], B[, 3], B[, 4]),
           point_segment_distance(A[, 3], A[, 4], B[, 1], B[, 2], B[, 3], B[, 4]),
           point_segment_distance(B[, 1], B[, 2], A[, 1], A[, 2], A[, 3], A[, 4]),
           point_segment_distance(B[, 3], B[, 4], A[, 1], A[, 2], A[, 3], A[, 4]))
  if (d > 0) {
    if (point_in_polygon(sa[1L, 1L] + o[1L], sa[1L, 2L] + o[2L], b) ||
        point_in_polygon(sb[1L, 1L] + o[1L], sb[1L, 2L] + o[2L], a)) return(0)
  }
  d
}

#' Length of boundary shared by two polygons
#'
#' Sum of the collinear overlaps of their boundary segments (within
#' \code{tolerance}), the shared wall of two attached buildings.
#'
#' @param a,b Ring matrices, polygons or multipolygons.
#' @param tolerance Largest offset at which two segments count as collinear.
#' @return Shared length in coordinate units.
#' @examples
#' sq <- function(x0) rbind(c(x0, 0), c(x0 + 10, 0), c(x0 + 10, 10), c(x0, 10))
#' shared_length(sq(0), sq(10))
#' @export
shared_length <- function(a, b, tolerance = 1e-6) {
  sa <- polygon_segments(polygon_parts(a))
  sb <- polygon_segments(polygon_parts(b))
  if (!nrow(sa) || !nrow(sb)) return(0)
  o <- sa[1L, 1:2]
  sa <- sweep(sa, 2L, c(o, o))
  sb <- sweep(sb, 2L, c(o, o))
  m <- nrow(sa)
  k <- nrow(sb)
  A <- sa[rep(seq_len(m), k), , drop = FALSE]
  B <- sb[rep(seq_len(k), each = m), , drop = FALSE]
  dx <- A[, 3] - A[, 1]
  dy <- A[, 4] - A[, 2]
  len <- sqrt(dx^2 + dy^2)
  ok <- len > 0
  ux <- ifelse(ok, dx / len, 0)
  uy <- ifelse(ok, dy / len, 0)
  off1 <- abs((B[, 1] - A[, 1]) * uy - (B[, 2] - A[, 2]) * ux)
  off2 <- abs((B[, 3] - A[, 1]) * uy - (B[, 4] - A[, 2]) * ux)
  col <- ok & off1 <= tolerance & off2 <= tolerance
  if (!any(col)) return(0)
  t1 <- (B[col, 1] - A[col, 1]) * ux[col] + (B[col, 2] - A[col, 2]) * uy[col]
  t2 <- (B[col, 3] - A[col, 1]) * ux[col] + (B[col, 4] - A[col, 2]) * uy[col]
  lo <- pmax(pmin(t1, t2), 0)
  hi <- pmin(pmax(t1, t2), len[col])
  sum(pmax(hi - lo, 0))
}

polygon_bbox <- function(parts) {
  xy <- do.call(rbind, lapply(parts, function(p) p[[1L]]))
  c(range(xy[, 1L]), range(xy[, 2L]))
}
