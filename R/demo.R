box_ring <- function(x0, y0, x1, y1) rbind(c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1))

rot_rect <- function(cx, cy, w, h, ang = 0) {
  p <- rbind(c(-w, -h), c(w, -h), c(w, h), c(-w, h)) / 2
  cbind(cx + p[, 1L] * cos(ang) - p[, 2L] * sin(ang), cy + p[, 1L] * sin(ang) + p[, 2L] * cos(ang))
}

#' Names of the planted fabrics of the demo town
#'
#' @return Character vector of six fabric names.
#' @examples
#' demo_fabrics()
#' @export
demo_fabrics <- function() {
  c("perimeter_block", "detached_houses", "slab_estate", "towers", "industrial", "historic_core")
}

#' A synthetic town with planted urban-fabric types
#'
#' Twelve 120 m blocks separated by 20 m road reserves, two per fabric: attached
#' perimeter blocks around courtyards, detached houses, slabs in open space,
#' point towers, industrial sheds and a dense historic core of small rotated
#' houses. Every block is cut into plots; each plot is a cell (a stand-in for a
#' tessellation cell) holding at most one building. Coordinates sit far from
#' the origin (500 000 E, 4 250 000 N), as in a UTM zone, so precision errors
#' cannot hide. The caller's random number stream is left unchanged.
#'
#' @param seed Seed for the plot sizes, jitter and heights.
#' @param origin Lower-left corner of the town.
#' @return A list with \code{buildings} (list of polygons), \code{height}
#'   (metres), \code{building_fabric}, \code{cells} (list of polygons),
#'   \code{building_of} (building index per cell, \code{NA} for an empty plot),
#'   \code{truth} (fabric per cell) and \code{blocks} (list of block polygons).
#' @examples
#' town <- demo_town()
#' length(town$buildings)
#' table(town$truth)
#' @export
demo_town <- function(seed = 7L, origin = c(500000, 4250000)) {
  with_seed(seed, make_town(origin))
}

make_town <- function(origin) {
  fabrics <- demo_fabrics()
  layout <- rep(fabrics, each = 2L)
  B <- 120
  pitch <- 140
  bld <- list(); hgt <- numeric(0); bfab <- character(0)
  cells <- list(); bof <- integer(0); truth <- character(0); blocks <- list()
  add_cell <- function(ring, fab) {
    cells[[length(cells) + 1L]] <<- ring
    bof[length(bof) + 1L] <<- NA_integer_
    truth[length(truth) + 1L] <<- fab
  }
  add_bld <- function(ring, h, fab) {
    bld[[length(bld) + 1L]] <<- ring
    hgt[length(hgt) + 1L] <<- h
    bfab[length(bfab) + 1L] <<- fab
    bof[length(bof)] <<- length(bld)
  }
  for (b in seq_along(layout)) {
    fab <- layout[b]
    x0 <- origin[1L] + ((b - 1L) %% 4L) * pitch
    y0 <- origin[2L] + ((b - 1L) %/% 4L) * pitch
    blocks[[b]] <- box_ring(x0 - 10, y0 - 10, x0 + B + 10, y0 + B + 10)
    if (fab == "perimeter_block") {
      p <- 20
      depth <- stats::runif(1L, 12, 15)
      h <- stats::runif(1L, 15, 21)
      for (i in 0:5) for (j in 0:5) {
        cx0 <- x0 + i * p; cy0 <- y0 + j * p
        add_cell(box_ring(cx0, cy0, cx0 + p, cy0 + p), fab)
        if (i %in% c(0, 5) || j %in% c(0, 5)) {
          bx0 <- cx0; bx1 <- cx0 + p; by0 <- cy0; by1 <- cy0 + p
          if (!(j %in% c(0, 5))) {
            if (i == 0) bx1 <- cx0 + depth else bx0 <- cx0 + p - depth
          } else if (!(i %in% c(0, 5))) {
            if (j == 0) by1 <- cy0 + depth else by0 <- cy0 + p - depth
          }
          add_bld(box_ring(bx0, by0, bx1, by1), h + stats::runif(1L, -1, 1), fab)
        }
      }
    } else if (fab == "detached_houses") {
      p <- 15
      for (i in 0:7) for (j in 0:7) {
        cx0 <- x0 + i * p; cy0 <- y0 + j * p
        add_cell(box_ring(cx0, cy0, cx0 + p, cy0 + p), fab)
        if (stats::runif(1L) < 0.08) next
        add_bld(rot_rect(cx0 + p / 2 + stats::runif(1L, -1, 1), cy0 + p / 2 + stats::runif(1L, -1, 1),
                         stats::runif(1L, 8, 10.5), stats::runif(1L, 7.5, 10)),
                stats::runif(1L, 5, 7), fab)
      }
    } else if (fab == "slab_estate") {
      for (j in 0:3) {
        cy0 <- y0 + j * 30
        add_cell(box_ring(x0, cy0, x0 + B, cy0 + 30), fab)
        add_bld(rot_rect(x0 + B / 2, cy0 + 15, stats::runif(1L, 80, 100), stats::runif(1L, 11, 13)),
                stats::runif(1L, 24, 36), fab)
      }
    } else if (fab == "towers") {
      p <- 40
      for (i in 0:2) for (j in 0:2) {
        cx0 <- x0 + i * p; cy0 <- y0 + j * p
        add_cell(box_ring(cx0, cy0, cx0 + p, cy0 + p), fab)
        s <- stats::runif(1L, 18, 22)
        add_bld(rot_rect(cx0 + p / 2, cy0 + p / 2, s, s), stats::runif(1L, 45, 75), fab)
      }
    } else if (fab == "industrial") {
      p <- 60
      for (i in 0:1) for (j in 0:1) {
        cx0 <- x0 + i * p; cy0 <- y0 + j * p
        add_cell(box_ring(cx0, cy0, cx0 + p, cy0 + p), fab)
        add_bld(rot_rect(cx0 + p / 2, cy0 + p / 2, stats::runif(1L, 38, 48), stats::runif(1L, 26, 34)),
                stats::runif(1L, 7, 9), fab)
      }
    } else {
      p <- 12
      for (i in 0:9) for (j in 0:9) {
        cx0 <- x0 + i * p; cy0 <- y0 + j * p
        add_cell(box_ring(cx0, cy0, cx0 + p, cy0 + p), fab)
        add_bld(rot_rect(cx0 + p / 2, cy0 + p / 2, stats::runif(1L, 7, 9), stats::runif(1L, 6, 8),
                         stats::runif(1L, -0.45, 0.45)),
                stats::runif(1L, 9, 12), fab)
      }
    }
  }
  list(buildings = bld, height = hgt, building_fabric = bfab, cells = cells, building_of = bof,
       truth = truth, blocks = blocks)
}
