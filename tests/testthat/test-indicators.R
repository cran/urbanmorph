# Analytic values of the building, cell and block characters.

test_that("registry: every key has a label, formula, KaTeX form, unit and reference", {
  reg <- morph_indicators()
  expect_true(all(nzchar(reg$label) & nzchar(reg$formula) & nzchar(reg$latex) &
                    nzchar(reg$unit) & nzchar(reg$reference)))
  expect_false(anyDuplicated(reg$key) > 0)
  expect_false(anyDuplicated(reg$label) > 0)
  expect_true(all(nchar(reg$key) <= 18))
  expect_setequal(unique(reg$level), c("building", "cell", "block"))
  expect_equal(nrow(morph_indicators("building")), 25)
  expect_true(all(grepl("^[ -~]*$", reg$latex)))
})

test_that("buildings: shared walls, volume, floor area, NA not sentinel", {
  n <- 128
  a <- 2 * pi * (0:(n - 1)) / n
  polys <- list(rect(0, 0, 10, 10), rect(10, 0, 10, 10), rect(40, 0, 20, 10),
                shift(cbind(80 + 10 * cos(a), 5 + 10 * sin(a))))
  out <- building_characters(polys, height = c(9, 6, NA, 3))
  expect_equal(out$bld_shared_walls[1:3], c(0.25, 0.25, 0))
  expect_equal(out$bld_volume[1:2], c(900, 600))
  expect_true(is.na(out$bld_volume[3]))
  expect_equal(out$bld_floor_area[1:2], c(300, 200))
  expect_true(is.na(out$bld_squareness[4]))
  expect_equal(out$bld_squareness[1], 0)
  expect_false(any(unlist(out) < 0, na.rm = TRUE))
  out2 <- building_characters(polys)
  expect_false("bld_volume" %in% names(out2))
  expect_true("bld_area" %in% names(out2))
  expect_equal(names(building_characters(polys, keys = c("bld_area", "cell_area"))), "bld_area")
  expect_error(building_characters(polys, keys = "nope"), "Unknown")
})

test_that("buildings: rings with fewer than three distinct vertices are kept with a warning", {
  line <- rbind(c(X0, Y0), c(X0 + 10, Y0 + 10))
  spike <- rbind(c(X0, Y0), c(X0 + 10, Y0), c(X0, Y0), c(X0 + 10, Y0))
  polys <- list(rect(0, 0, 10, 10), line, spike)
  expect_warning(out <- building_characters(polys), "2 footprint\\(s\\).*building 2, 3")
  expect_equal(nrow(out), 3)
  expect_equal(out$bld_area[2:3], c(0, 0))
  expect_true(all(is.na(out$bld_elongation[2:3])))
  expect_equal(out$bld_area[1], 100)
  expect_no_warning(building_characters(polys[1]))
})

test_that("touching pairs and joined structures", {
  tp <- touching_pairs(list(rect(0, 0, 10, 10), rect(10, 0, 10, 10), rect(20, 10, 5, 5),
                            rect(40, 0, 5, 5)))
  expect_equal(tp$i, c(1, 2))
  expect_equal(tp$j, c(2, 3))
  expect_equal(tp$length, c(10, 0))
})

test_that("cells: a row of five squares 6 m apart", {
  cells <- lapply(0:4, function(i) rect(16 * i - 3, -5, 16, 20))
  bld <- lapply(0:4, function(i) rect(16 * i, 0, 10, 10))
  cc <- cell_characters(cells, bld, 1:5)
  expect_equal(cc$nbr_distance, rep(6, 5))
  expect_equal(cc$cell_neighbours, c(1, 2, 2, 2, 1))
  expect_equal(cc$cell_coverage, 100 / cc$cell_area)
  expect_equal(cc$nbr_mibd, rep(6, 5))
  expect_equal(cc$nbr_adjacency, rep(1, 5))
  expect_equal(cc$cell_covered[1], cc$cell_area[1] + cc$cell_area[2])
  expect_equal(cc$cell_reach_n, c(4, 5, 5, 5, 4))
  expect_equal(cc$cell_alignment, rep(0, 5))
})

test_that("cells: an empty cell gives coverage 0 and NA building relations", {
  cells <- lapply(0:2, function(i) rect(20 * i, 0, 20, 20))
  bld <- list(rect(5, 5, 10, 10), rect(45, 5, 10, 10))
  cc <- cell_characters(cells, bld, c(1L, NA, 2L), height = c(9, 12))
  expect_equal(cc$cell_coverage, c(0.25, 0, 0.25))
  expect_equal(cc$cell_far, c(0.75, 0, 1))
  expect_true(all(is.na(cc$nbr_distance)))
  expect_true(is.na(cc$nbr_adjacency[2]))
})

test_that("cells: neighbour distance re-derived independently on a scatter", {
  set.seed(5)
  ox <- runif(25, 0, 8)
  oy <- runif(25, 0, 8)
  w <- runif(25, 8, 14)
  h <- runif(25, 8, 14)
  ij <- expand.grid(j = 0:4, i = 0:4)
  bld <- lapply(1:25, function(t) rect(30 * ij$i[t] + ox[t], 30 * ij$j[t] + oy[t], w[t], h[t]))
  cells <- lapply(1:25, function(t) rect(30 * ij$i[t] - 5, 30 * ij$j[t] - 5, 30, 30))
  wq <- contiguity(cells)
  cc <- cell_characters(cells, bld, 1:25, weights = wq)
  ref <- vapply(1:25, function(t) {
    mean(vapply(wq$neighbours[[t]], function(u) polygon_distance(bld[[t]], bld[[u]]), 0))
  }, 0)
  expect_equal(cc$nbr_distance, ref)
})

test_that("blocks: area, perimeter, buildings, coverage, cwa, elongation", {
  out <- block_characters(list(rect(0, 0, 100, 50)), list(rect(10, 10, 10, 10), rect(40, 10, 20, 10)),
                          cells = list(rect(0, 0, 50, 50), rect(50, 0, 50, 50)))
  expect_equal(out$blk_area, 5000)
  expect_equal(out$blk_perimeter, 300)
  expect_equal(out$blk_buildings, 2)
  expect_equal(out$blk_coverage, 0.06)
  lal <- 2 * sqrt(50^2 + 25^2)
  expect_equal(out$blk_cwa, lal * (4 / pi - 16 * 5000 / 300^2), tolerance = 1e-9)
  expect_equal(out$blk_elongation, 0.5)
  expect_equal(out$blk_cells_ha, 4)
  expect_equal(attr(out, "block_of"), c(1L, 1L))
})
