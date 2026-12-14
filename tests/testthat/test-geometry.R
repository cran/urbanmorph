# Analytic values of the building characters, then the Python reference values on a
# fixture (data-raw/make_fixtures.py).

test_that("square 10 m: every building character is analytic", {
  v <- bvals(rect(0, 0, 10, 10), h = 9)
  expected <- list(bld_area = 100, bld_perimeter = 40, bld_lal = 10 * sqrt(2), bld_eri = 1,
                   bld_circ_compact = 100 / (pi * 50), bld_sq_compact = 1, bld_convexity = 1,
                   bld_rectangularity = 1, bld_elongation = 1,
                   bld_shape_index = sqrt(100 / pi) / (5 * sqrt(2)), bld_fractal = 1,
                   bld_corners = 4, bld_squareness = 0, bld_cc_mean = 5 * sqrt(2), bld_cc_std = 0,
                   bld_court_area = 0, bld_court_index = 0, bld_facade_ratio = 2.5,
                   bld_orientation = 0, bld_height = 9, bld_volume = 900, bld_floor_area = 300,
                   bld_form_factor = (40 * 9 + 100) / 900^(2 / 3), bld_vfr = 900 / 360)
  for (k in names(expected)) expect_equal(v[[k]], expected[[k]], tolerance = 1e-7, label = k)
})

test_that("rectangle 2:1 at any rotation: elongation 0.5 and folded orientation", {
  base <- cbind(c(0, 20, 20, 0), c(0, 0, 10, 10))
  cases <- rbind(c(0, 0), c(10, 10), c(30, 30), c(60, 30), c(100, 10), c(135, 45))
  for (r in seq_len(nrow(cases))) {
    v <- bvals(shift(rot(base, cases[r, 1], 10, 5)))
    expect_equal(v$bld_elongation, 0.5, tolerance = 1e-7)
    expect_equal(v$bld_orientation, cases[r, 2], tolerance = 1e-6)
    expect_equal(v$bld_rectangularity, 1, tolerance = 1e-7)
    expect_equal(v$bld_eri, 1, tolerance = 1e-7)
    expect_equal(v$bld_area, 200, tolerance = 1e-7)
  }
  v <- bvals(shift(base))
  expect_equal(v$bld_lal, sqrt(20^2 + 10^2), tolerance = 1e-7)
  expect_equal(v$bld_sq_compact, (4 * sqrt(200) / 60)^2, tolerance = 1e-9)
})

test_that("L-shape: area, convexity, rectangularity, fractal, corners, centroid-corner", {
  pts <- cbind(c(0, 20, 20, 10, 10, 0), c(0, 0, 10, 10, 20, 20))
  v <- bvals(shift(pts))
  expect_equal(v$bld_area, 300, tolerance = 1e-9)
  expect_equal(v$bld_perimeter, 80, tolerance = 1e-9)
  expect_equal(v$bld_convexity, 300 / 350, tolerance = 1e-9)
  expect_equal(v$bld_rectangularity, 0.75, tolerance = 1e-9)
  expect_equal(v$bld_eri, sqrt(0.75), tolerance = 1e-9)
  expect_equal(v$bld_fractal, 2 * log(20) / log(300), tolerance = 1e-12)
  expect_equal(v$bld_corners, 6)
  expect_equal(v$bld_squareness, 0, tolerance = 1e-9)
  cx <- (200 * 10 + 100 * 5) / 300
  cy <- (200 * 5 + 100 * 15) / 300
  d <- sqrt((pts[, 1] - cx)^2 + (pts[, 2] - cy)^2)
  expect_equal(v$bld_cc_mean, mean(d), tolerance = 1e-9)
  expect_equal(v$bld_cc_std, sqrt(mean((d - mean(d))^2)), tolerance = 1e-9)
})

test_that("ring with a courtyard: area 800, courtyard 100, perimeter of both rings", {
  outer <- shift(cbind(c(0, 30, 30, 0), c(0, 0, 30, 30)))
  hole <- shift(cbind(c(10, 10, 20, 20), c(10, 20, 20, 10)))
  v <- bvals(list(outer, hole))
  expect_equal(v$bld_area, 800)
  expect_equal(v$bld_court_area, 100)
  expect_equal(v$bld_court_index, 0.125)
  expect_equal(v$bld_perimeter, 160)
  expect_equal(v$bld_corners, 4)
})

test_that("128-gon: area, circular compactness, no corners, squareness NA", {
  n <- 128
  a <- 2 * pi * (0:(n - 1)) / n
  v <- bvals(shift(cbind(10 * cos(a), 10 * sin(a))))
  ar <- 0.5 * n * 100 * sin(2 * pi / n)
  expect_equal(v$bld_area, ar, tolerance = 1e-9)
  expect_equal(v$bld_circ_compact, ar / (pi * 100), tolerance = 1e-7)
  expect_equal(v$bld_corners, 0)
  expect_true(is.na(v$bld_squareness))
  expect_equal(v$bld_elongation, 1, tolerance = 1e-3)
})

test_that("25 random polygons match the numpy reference geometry", {
  verts <- fixture("polygons.csv")
  ref <- fixture("polygon_shapes.csv")
  for (r in seq_len(nrow(ref))) {
    p <- as.matrix(verts[verts$id == ref$id[r], c("x", "y")])
    rec <- shape_record(p)
    for (k in c("area", "perimeter", "hull_area", "mrr_area", "mrr_length", "mrr_width",
                "mrr_angle", "sec_r", "corners", "squareness", "cc_mean", "cc_std", "cx", "cy")) {
      # the angle of a short hull edge moves by ~1e-9 degrees when a vertex parses one ulp
      # off (no long double: noLD builds, macOS arm64)
      tol <- if (k == "mrr_angle") 1e-7 else 1e-9
      expect_equal(rec[[k]], ref[[k]][r], tolerance = tol, label = paste(ref$id[r], k))
    }
  }
})

test_that("translation invariance of every shape value", {
  verts <- fixture("polygons.csv")
  for (id in 1:5) {
    p <- as.matrix(verts[verts$id == id, c("x", "y")])
    a <- shape_record(p)
    b <- shape_record(cbind(p[, 1] - X0 + 1234.5, p[, 2] - Y0 - 777.25))
    for (k in setdiff(names(a), c("cx", "cy"))) expect_equal(a[[k]], b[[k]], tolerance = 1e-8)
  }
})

test_that("densify: 30 m ring at 0.5 m gives 60 points, gaps at most 0.5", {
  d <- densify_ring(rect(0, 0, 10, 5), 0.5)
  expect_equal(nrow(d), 60)
  gaps <- sqrt(rowSums(diff(rbind(d, d[1, ]))^2))
  expect_lte(max(gaps), 0.5 + 1e-9)
})

test_that("convex hull, minimum rectangle and enclosing circle on simple inputs", {
  h <- convex_hull(rbind(c(0, 0), c(2, 0), c(1, 1), c(2, 2), c(0, 2), c(1, 0)))
  expect_equal(nrow(h), 4)
  expect_equal(abs(ring_area(h)), 4)
  m <- min_rotated_rectangle(rot(cbind(c(0, 20, 20, 0), c(0, 0, 10, 10)), 30))
  expect_equal(c(m$length, m$width, m$angle), c(20, 10, 30), tolerance = 1e-9)
  e <- enclosing_circle(rbind(c(0, 0), c(4, 0), c(2, 1)))
  expect_equal(unname(e), c(2, 0, 2), tolerance = 1e-12)
  expect_equal(cardinal_deviation(c(0, 10, 60, 135, NA)), c(0, 10, 30, 45, NA))
})

test_that("polygon distance, shared length, point in polygon, point on surface", {
  expect_equal(polygon_distance(rect(0, 0, 10, 10), rect(16, 0, 10, 10)), 6)
  expect_equal(polygon_distance(rect(0, 0, 10, 10), rect(10, 0, 10, 10)), 0)
  expect_equal(polygon_distance(rect(0, 0, 10, 10), rect(2, 2, 2, 2)), 0)
  expect_equal(polygon_distance(rect(0, 0, 10, 10), rect(13, 14, 5, 5)), 5)
  expect_equal(shared_length(rect(0, 0, 10, 10), rect(10, 5, 10, 10)), 5)
  expect_equal(shared_length(rect(0, 0, 10, 10), rect(20, 0, 10, 10)), 0)
  ring <- list(rect(0, 0, 30, 30), rect(10, 10, 10, 10))
  expect_equal(point_in_polygon(X0 + c(5, 15, 40), Y0 + c(5, 15, 5), ring), c(TRUE, FALSE, FALSE))
  frame <- list(rect(0, 0, 30, 30), rect(5, 5, 20, 20))
  ps <- point_on_surface(frame)
  expect_true(point_in_polygon(ps[["x"]], ps[["y"]], frame))
})
