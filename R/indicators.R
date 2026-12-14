reg_row <- function(key, level, category, label, formula, latex, reference, unit,
                    needs = "") {
  data.frame(key = key, level = level, category = category, label = label,
             formula = formula, latex = latex, reference = reference, unit = unit,
             needs = needs, stringsAsFactors = FALSE)
}

m2 <- "m\u00b2"
m3 <- "m\u00b3"

registry_table <- function() {
  rows <- list(
    reg_row("bld_area", "building", "dimension", "Footprint area", "A", "A",
            "Fleischmann et al. 2021", m2),
    reg_row("bld_perimeter", "building", "dimension", "Perimeter", "P (all rings)", "P",
            "Fleischmann et al. 2021", "m"),
    reg_row("bld_lal", "building", "dimension", "Longest axis length", "LAL = 2 r_SEC(hull)",
            "\\mathrm{LAL} = 2\\,r_{\\mathrm{SEC}}", "Fleischmann 2019", "m"),
    reg_row("bld_court_area", "building", "dimension", "Courtyard area", "A_exterior - A",
            "A_{\\mathrm{court}} = \\sum A_{\\mathrm{hole}}", "Schirmer & Axhausen 2016", m2),
    reg_row("bld_height", "building", "dimension", "Height", "H (input)", "H",
            "Schirmer & Axhausen 2016", "m", "height"),
    reg_row("bld_volume", "building", "dimension", "Volume", "V = A * H", "V = A\\,H",
            "Fleischmann et al. 2021", m3, "height"),
    reg_row("bld_floor_area", "building", "dimension", "Floor area", "A * floor(H / 3 m)",
            "A \\left\\lfloor H / 3\\,\\mathrm{m} \\right\\rfloor", "Fleischmann et al. 2021", m2,
            "height"),
    reg_row("bld_eri", "building", "shape", "Equivalent rectangular index",
            "sqrt(A / A_MRR) * P_MRR / P",
            "\\sqrt{A / A_{\\mathrm{MRR}}}\\; P_{\\mathrm{MRR}} / P", "Basaraner & Cetinkaya 2017",
            "ratio"),
    reg_row("bld_circ_compact", "building", "shape", "Circular compactness", "A / (pi r_SEC^2)",
            "A / (\\pi\\, r_{\\mathrm{SEC}}^{2})", "Dibble et al. 2019", "ratio"),
    reg_row("bld_sq_compact", "building", "shape", "Square compactness", "(4 sqrt(A) / P)^2",
            "(4\\sqrt{A} / P)^{2}", "Feliciotti 2018", "ratio"),
    reg_row("bld_convexity", "building", "shape", "Convexity", "A / A_hull",
            "A / A_{\\mathrm{hull}}", "Dibble et al. 2019", "ratio"),
    reg_row("bld_rectangularity", "building", "shape", "Rectangularity", "A / A_MRR",
            "A / A_{\\mathrm{MRR}}", "Dibble et al. 2019", "ratio"),
    reg_row("bld_elongation", "building", "shape", "Elongation", "w_MRR / l_MRR",
            "w_{\\mathrm{MRR}} / l_{\\mathrm{MRR}}", "Gil et al. 2012", "ratio"),
    reg_row("bld_shape_index", "building", "shape", "Shape index", "sqrt(A / pi) / (0.5 LAL)",
            "\\sqrt{A / \\pi} \\,/\\, (0.5\\,\\mathrm{LAL})", "Fleischmann et al. 2022", "ratio"),
    reg_row("bld_fractal", "building", "shape", "Fractal dimension", "2 ln(P / 4) / ln(A), A > 1",
            "2 \\ln(P/4) / \\ln A", "McGarigal & Marks 1995", "ratio"),
    reg_row("bld_corners", "building", "shape", "Corners",
            "exterior vertices with angle <= 180 - 10 deg",
            "\\#\\{v : \\theta_v \\le 180^\\circ - \\varepsilon\\}", "Steiniger et al. 2008", "count"),
    reg_row("bld_squareness", "building", "shape", "Squareness", "mean |90 - angle| over corners",
            "\\operatorname{mean}_{c}\\, \\lvert 90^\\circ - \\theta_c \\rvert", "Dibble et al. 2019",
            "deg"),
    reg_row("bld_cc_mean", "building", "shape", "Centroid-corner distance mean",
            "mean distance centroid -> corners (eps 5 deg)",
            "\\bar d = \\operatorname{mean}_{c}\\, \\lVert \\mathbf{c} - \\mathbf{g} \\rVert",
            "Schirmer & Axhausen 2016", "m"),
    reg_row("bld_cc_std", "building", "shape", "Centroid-corner distance deviation",
            "population std of distance centroid -> corners (eps 5 deg)",
            "\\sigma_d", "Schirmer & Axhausen 2016", "m"),
    reg_row("bld_court_index", "building", "shape", "Courtyard index", "courtyard area / A",
            "A_{\\mathrm{court}} / A", "Schirmer & Axhausen 2016", "ratio"),
    reg_row("bld_facade_ratio", "building", "shape", "Facade ratio", "A / P", "A / P",
            "Schirmer & Axhausen 2016", "m"),
    reg_row("bld_form_factor", "building", "shape", "Form factor", "(P * H + A) / V^(2/3)",
            "(P H + A) / V^{2/3}", "Bourdic et al. 2012", "ratio", "height"),
    reg_row("bld_vfr", "building", "shape", "Volume to facade ratio", "V / (P * H)",
            "V / (P H)", "Schirmer & Axhausen 2016", "m", "height"),
    reg_row("bld_orientation", "building", "distribution", "Orientation",
            "deviation of the MRR long side from the nearest cardinal direction, 0-45",
            "\\min(\\alpha \\bmod 90^\\circ,\\ 90^\\circ - \\alpha \\bmod 90^\\circ)",
            "Schirmer & Axhausen 2016", "deg"),
    reg_row("bld_shared_walls", "building", "distribution", "Shared walls ratio",
            "boundary length shared with touching buildings / P", "\\sum_j L_{ij} / P",
            "Hamaina et al. 2012", "ratio"),
    reg_row("cell_area", "cell", "dimension", "Cell area", "A_cell", "A_{\\mathrm{cell}}",
            "Fleischmann et al. 2020", m2),
    reg_row("cell_circ_compact", "cell", "shape", "Cell circular compactness",
            "A_cell / (pi r_SEC^2)", "A_{\\mathrm{cell}} / (\\pi\\, r_{\\mathrm{SEC}}^{2})",
            "Dibble et al. 2019", "ratio"),
    reg_row("cell_elongation", "cell", "shape", "Cell elongation", "w_MRR / l_MRR of the cell",
            "w_{\\mathrm{MRR}} / l_{\\mathrm{MRR}}", "Gil et al. 2012", "ratio"),
    reg_row("cell_orientation", "cell", "distribution", "Cell orientation",
            "deviation of the cell MRR from the nearest cardinal direction, 0-45",
            "\\min(\\alpha \\bmod 90^\\circ,\\ 90^\\circ - \\alpha \\bmod 90^\\circ)",
            "Fleischmann et al. 2022", "deg"),
    reg_row("cell_alignment", "cell", "distribution", "Cell-building alignment",
            "|orientation(building) - orientation(cell)|",
            "\\lvert o_{\\mathrm{bld}} - o_{\\mathrm{cell}} \\rvert", "Fleischmann et al. 2022", "deg"),
    reg_row("cell_coverage", "cell", "intensity", "Coverage ratio", "A_building / A_cell",
            "A_{\\mathrm{bld}} / A_{\\mathrm{cell}}", "Schirmer & Axhausen 2016", "ratio"),
    reg_row("cell_far", "cell", "intensity", "Floor area ratio", "floor area / A_cell",
            "A_{\\mathrm{bld}} \\left\\lfloor H / 3\\,\\mathrm{m} \\right\\rfloor / A_{\\mathrm{cell}}",
            "Schirmer & Axhausen 2016", "ratio", "height"),
    reg_row("cell_neighbours", "cell", "connectivity", "Neighbouring cells", "|N(i)|",
            "\\lvert N(i) \\rvert", "Hermosilla et al. 2012", "count"),
    reg_row("cell_covered", "cell", "intensity", "Covered area", "sum of A_cell over i and N(i)",
            "\\sum_{j \\in \\{i\\} \\cup N(i)} A_{\\mathrm{cell},j}", "Fleischmann et al. 2022", m2),
    reg_row("cell_reach_n", "cell", "intensity", "Reached cells", "|N_3(i)| (focal included)",
            "\\lvert N_3(i) \\rvert", "Fleischmann et al. 2022", "count"),
    reg_row("cell_reach_area", "cell", "intensity", "Reached area", "sum of A_cell over N_3(i)",
            "\\sum_{j \\in N_3(i)} A_{\\mathrm{cell},j}", "Fleischmann et al. 2022", m2),
    reg_row("nbr_alignment", "cell", "distribution", "Alignment with neighbours",
            "mean |o_i - o_j| over buildings of N(i)",
            "\\operatorname{mean}_{j \\in N(i)} \\lvert o_i - o_j \\rvert", "Gil et al. 2012", "deg"),
    reg_row("nbr_distance", "cell", "distribution", "Neighbour distance",
            "mean footprint distance to buildings of N(i)",
            "\\operatorname{mean}_{j \\in N(i)} d(B_i, B_j)", "Schirmer & Axhausen 2016", "m"),
    reg_row("nbr_mibd", "cell", "distribution", "Mean interbuilding distance",
            "mean neighbour distance over adjacent pairs inside N_3(i)",
            "\\operatorname{mean}_{a, b} d(B_a, B_b)", "Hamaina et al. 2012", "m"),
    reg_row("nbr_adjacency", "cell", "distribution", "Building adjacency",
            "joined structures / buildings within N_3(i)", "s_3(i) / n_3(i)",
            "Vanderhaegen & Canters 2017", "ratio"),
    reg_row("blk_area", "block", "dimension", "Block area", "A_block", "A_{\\mathrm{block}}",
            "Fleischmann et al. 2022", m2),
    reg_row("blk_perimeter", "block", "dimension", "Block perimeter", "P_block",
            "P_{\\mathrm{block}}", "Fleischmann et al. 2022", "m"),
    reg_row("blk_circ_compact", "block", "shape", "Block circular compactness",
            "A_block / (pi r_SEC^2)", "A_{\\mathrm{block}} / (\\pi\\, r_{\\mathrm{SEC}}^{2})",
            "Dibble et al. 2019", "ratio"),
    reg_row("blk_elongation", "block", "shape", "Block elongation", "w_MRR / l_MRR of the block",
            "w_{\\mathrm{MRR}} / l_{\\mathrm{MRR}}", "Gil et al. 2012", "ratio"),
    reg_row("blk_cwa", "block", "shape", "Compactness-weighted axis",
            "LAL * (4 / pi - 16 A / P^2)", "\\mathrm{LAL}\\,(4/\\pi - 16 A / P^{2})",
            "Dibble et al. 2019", "m"),
    reg_row("blk_buildings", "block", "intensity", "Buildings in block",
            "footprints whose point on surface lies in the block", "n_{\\mathrm{bld}}",
            "Fleischmann et al. 2022", "count"),
    reg_row("blk_coverage", "block", "intensity", "Block coverage", "sum A_building / A_block",
            "\\sum A_{\\mathrm{bld}} / A_{\\mathrm{block}}", "Schirmer & Axhausen 2016", "ratio"),
    reg_row("blk_cells_ha", "block", "intensity", "Weighted cell count",
            "cells in block / A_block (ha)",
            "n_{\\mathrm{cell}} / (A_{\\mathrm{block}} / 10^{4}\\,\\mathrm{m^2})",
            "Fleischmann et al. 2022", "1/ha")
  )
  do.call(rbind, rows)
}

#' Registry of morphometric characters
#'
#' One row per character computed by this package, with its level (building,
#' cell or block), category, label, plain-text formula, KaTeX formula, unit and
#' reference.
#'
#' @param level Optional level to filter on: \code{"building"}, \code{"cell"} or
#'   \code{"block"}.
#' @return A data frame.
#' @examples
#' reg <- morph_indicators()
#' table(reg$level)
#' morph_indicators("block")[, c("key", "formula")]
#' @export
morph_indicators <- function(level = NULL) {
  reg <- registry_table()
  if (!is.null(level)) {
    level <- match.arg(level, c("building", "cell", "block"))
    reg <- reg[reg$level == level, , drop = FALSE]
  }
  rownames(reg) <- NULL
  reg
}

want_keys <- function(keys, level) {
  reg <- registry_table()
  all <- reg$key[reg$level == level]
  if (is.null(keys)) return(all)
  bad <- setdiff(keys, reg$key)
  if (length(bad)) stop("Unknown character key(s): ", paste(bad, collapse = ", "), call. = FALSE)
  intersect(keys, all)
}

ratio_or_na <- function(a, b) {
  if (is.finite(a) && is.finite(b) && b > 0) a / b else NA_real_
}

#' Shape record of a polygon
#'
#' Every geometric quantity the building, cell and block characters need:
#' area, perimeter, exterior and hole areas, convex hull area, minimum rotated
#' rectangle, smallest enclosing circle radius, corners, squareness and the
#' centroid-corner distances.
#'
#' @param g A ring matrix, polygon or multipolygon.
#' @param corner_eps Corner tolerance in degrees for corners and squareness.
#' @param cc_eps Corner tolerance in degrees for the centroid-corner distances.
#' @return A named list.
#' @examples
#' str(shape_record(rbind(c(0, 0), c(20, 0), c(20, 10), c(0, 10))))
#' @export
shape_record <- function(g, corner_eps = 10, cc_eps = 5) {
  parts <- polygon_parts(g)
  rec <- list(area = polygon_area(parts), perimeter = polygon_perimeter(parts))
  ext <- lapply(parts, function(p) open_ring(p[[1L]]))
  ext <- ext[vapply(ext, nrow, 0L) >= 3L]
  if (!length(ext)) return(rec)
  allv <- do.call(rbind, ext)
  ext_area <- sum(vapply(ext, function(e) abs(ring_area(e)), 0))
  hole_area <- sum(unlist(lapply(parts, function(p) vapply(p[-1L], function(r) abs(ring_area(r)), 0))))
  hull <- convex_hull(allv)
  hull_area <- if (nrow(hull) >= 3L) abs(ring_area(hull)) else 0
  mrr <- min_rotated_rectangle(hull, is_hull = TRUE)
  r <- enclosing_circle(hull)[["r"]]
  n_corners <- 0L
  sq_dev <- numeric(0)
  cc_pts <- list()
  for (e in ext) {
    ang <- vertex_angles(e)
    mask <- ang <= 180 - corner_eps
    n_corners <- n_corners + sum(mask)
    sq_dev <- c(sq_dev, abs(90 - ang[mask]))
    m5 <- ang <= 180 - cc_eps
    if (any(m5)) cc_pts[[length(cc_pts) + 1L]] <- e[m5, , drop = FALSE]
  }
  cen <- polygon_centroid(parts)
  if (length(cc_pts)) {
    cp <- do.call(rbind, cc_pts)
    d <- sqrt((cp[, 1L] - cen[["x"]])^2 + (cp[, 2L] - cen[["y"]])^2)
    cc_mean <- mean(d)
    cc_std <- sqrt(mean((d - cc_mean)^2))
  } else {
    cc_mean <- NA_real_
    cc_std <- NA_real_
  }
  c(rec, list(ext_area = ext_area, hole_area = hole_area, hull_area = hull_area,
              mrr_area = mrr$area, mrr_length = mrr$length, mrr_width = mrr$width,
              mrr_angle = mrr$angle, sec_r = r, corners = n_corners,
              squareness = if (length(sq_dev)) mean(sq_dev) else NA_real_,
              cc_mean = cc_mean, cc_std = cc_std, cx = cen[["x"]], cy = cen[["y"]]))
}

building_values <- function(rec, h, floor_height = 3) {
  a <- rec$area
  p <- rec$perimeter
  out <- list(bld_area = a, bld_perimeter = p)
  if (is.null(rec$mrr_area)) return(out)
  r <- rec$sec_r
  lal <- 2 * r
  court <- rec$hole_area
  mrr_p <- 2 * (rec$mrr_length + rec$mrr_width)
  out <- c(out, list(
    bld_lal = lal,
    bld_court_area = court,
    bld_eri = if (rec$mrr_area > 0 && p > 0) sqrt(a / rec$mrr_area) * mrr_p / p else NA_real_,
    bld_circ_compact = ratio_or_na(a, pi * r * r),
    bld_sq_compact = if (p > 0) (4 * sqrt(a) / p)^2 else NA_real_,
    bld_convexity = ratio_or_na(a, rec$hull_area),
    bld_rectangularity = ratio_or_na(a, rec$mrr_area),
    bld_elongation = ratio_or_na(rec$mrr_width, rec$mrr_length),
    bld_shape_index = ratio_or_na(sqrt(a / pi), 0.5 * lal),
    bld_fractal = if (a > 1 && p > 0) 2 * log(p / 4) / log(a) else NA_real_,
    bld_corners = as.numeric(rec$corners),
    bld_squareness = rec$squareness,
    bld_cc_mean = rec$cc_mean,
    bld_cc_std = rec$cc_std,
    bld_court_index = ratio_or_na(court, a),
    bld_facade_ratio = ratio_or_na(a, p),
    bld_orientation = cardinal_deviation(rec$mrr_angle)
  ))
  if (!is.null(h) && is.finite(h) && h > 0) {
    v <- a * h
    out <- c(out, list(
      bld_height = h,
      bld_volume = v,
      bld_floor_area = a * floor(h / floor_height),
      bld_form_factor = if (v > 0) (p * h + a) / v^(2 / 3) else NA_real_,
      bld_vfr = ratio_or_na(v, p * h)
    ))
  }
  out
}

#' Touching building pairs
#'
#' Pairs of footprints at distance zero (sharing a wall or a corner) and the
#' boundary length they share.
#'
#' @param polygons List of polygons (see [polygon_parts()]).
#' @param tolerance Distance at or below which two footprints touch.
#' @return Data frame with columns \code{i}, \code{j} (1-based, \code{i < j})
#'   and \code{length}.
#' @examples
#' sq <- function(x0) rbind(c(x0, 0), c(x0 + 10, 0), c(x0 + 10, 10), c(x0, 10))
#' touching_pairs(list(sq(0), sq(10), sq(30)))
#' @export
touching_pairs <- function(polygons, tolerance = 1e-6) {
  parts <- lapply(polygons, polygon_parts)
  n <- length(parts)
  out_i <- integer(0); out_j <- integer(0); out_l <- numeric(0)
  if (n < 2L) return(data.frame(i = out_i, j = out_j, length = out_l))
  bb <- t(vapply(parts, polygon_bbox, numeric(4)))
  for (i in seq_len(n - 1L)) {
    js <- (i + 1L):n
    js <- js[bb[js, 1L] <= bb[i, 2L] + tolerance & bb[js, 2L] >= bb[i, 1L] - tolerance &
               bb[js, 3L] <= bb[i, 4L] + tolerance & bb[js, 4L] >= bb[i, 3L] - tolerance]
    for (j in js) {
      if (polygon_distance(parts[[i]], parts[[j]]) > tolerance) next
      out_i <- c(out_i, i)
      out_j <- c(out_j, j)
      out_l <- c(out_l, shared_length(parts[[i]], parts[[j]], tolerance))
    }
  }
  data.frame(i = out_i, j = out_j, length = out_l)
}

components <- function(n, i, j) {
  parent <- seq_len(n)
  find <- function(a) {
    while (parent[a] != a) a <- parent[a]
    a
  }
  for (t in seq_along(i)) {
    ra <- find(i[t])
    rb <- find(j[t])
    if (ra != rb) parent[max(ra, rb)] <- min(ra, rb)
  }
  vapply(seq_len(n), find, 0L)
}

# TRUE when the polygon has at least one part and every exterior ring has three or more
# distinct vertices.
rings_valid <- function(g) {
  parts <- polygon_parts(g)
  length(parts) > 0L && all(vapply(parts, function(p) {
    length(p) > 0L && nrow(unique(as_ring(p[[1L]]))) >= 3L
  }, TRUE))
}

#' Building characters
#'
#' Dimension, shape and distribution characters of building footprints
#' (see [morph_indicators()] for the formulas). Height characters are written
#' only when heights are given; undefined values are \code{NA}, never a
#' sentinel. A footprint whose exterior ring (of any part) has fewer than three
#' distinct vertices is kept, with its area, perimeter and shared walls and
#' \code{NA} shape and height characters, and a warning lists it.
#'
#' @param buildings List of polygons, or an sf / sfc object (see [as_polygons()]).
#' @param height Optional numeric vector of building heights in metres.
#' @param keys Optional character keys to compute; default all building keys.
#' @param floor_height Storey height in metres for the floor area.
#' @return Data frame, one row per building.
#' @examples
#' sq <- function(x0, w) rbind(c(x0, 0), c(x0 + w, 0), c(x0 + w, 10), c(x0, 10))
#' b <- list(sq(0, 10), sq(10, 20), sq(40, 10))
#' building_characters(b, height = c(9, 12, NA))[, c("bld_area", "bld_shared_walls")]
#' @export
building_characters <- function(buildings, height = NULL, keys = NULL, floor_height = 3) {
  buildings <- as_polygons(buildings)
  n <- length(buildings)
  if (is.null(height)) height <- rep(NA_real_, n)
  if (length(height) != n) stop("'height' must have one value per building.", call. = FALSE)
  want <- want_keys(keys, "building")
  reg <- registry_table()
  has_h <- any(is.finite(height))
  if (!has_h) want <- want[!want %in% reg$key[reg$needs == "height"]]
  bad <- which(!vapply(buildings, rings_valid, TRUE))
  if (length(bad)) {
    shown <- paste(utils::head(bad, 10L), collapse = ", ")
    if (length(bad) > 10L) shown <- sprintf("%s and %d more", shown, length(bad) - 10L)
    warning(sprintf(paste("%d footprint(s) have an exterior ring with fewer than three distinct",
                          "vertices (building %s); their shape and height characters are NA."),
                    length(bad), shown), call. = FALSE)
  }
  cols <- matrix(NA_real_, n, length(want), dimnames = list(NULL, want))
  for (i in seq_len(n)) {
    g <- buildings[[i]]
    rec <- if (i %in% bad) list(area = polygon_area(g), perimeter = polygon_perimeter(g)) else shape_record(g)
    v <- building_values(rec, height[i], floor_height)
    hit <- intersect(names(v), want)
    if (length(hit)) cols[i, hit] <- unlist(v[hit])
  }
  out <- as.data.frame(cols)
  if ("bld_shared_walls" %in% want) {
    tp <- touching_pairs(buildings)
    shared <- numeric(n)
    for (t in seq_len(nrow(tp))) {
      shared[tp$i[t]] <- shared[tp$i[t]] + tp$length[t]
      shared[tp$j[t]] <- shared[tp$j[t]] + tp$length[t]
    }
    per <- vapply(buildings, polygon_perimeter, 0)
    out$bld_shared_walls <- ifelse(per > 0, shared / ifelse(per > 0, per, 1), NA_real_)
  }
  out
}
