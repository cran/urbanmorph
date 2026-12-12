grid25 <- lapply(0:24, function(t) rect(10 * (t %/% 5), 10 * (t %% 5), 10, 10))

test_that("queen 8 / rook 4 at the centre of a 5x5 grid, corner 3 / 2", {
  q <- contiguity(grid25, "queen")
  r <- contiguity(grid25, "rook")
  expect_equal(length(q$neighbours[[13]]), 8)
  expect_equal(length(r$neighbours[[13]]), 4)
  expect_equal(length(q$neighbours[[1]]), 3)
  expect_equal(length(r$neighbours[[1]]), 2)
})

test_that("higher order: 24 queen / 12 rook within two steps, 16 queen at exactly two", {
  q <- contiguity(grid25, "queen")
  r <- contiguity(grid25, "rook")
  expect_equal(length(higher_order(q, 2)$neighbours[[13]]), 24)
  expect_equal(length(higher_order(r, 2)$neighbours[[13]]), 12)
  expect_equal(length(higher_order(q, 2, lower_order = FALSE)$neighbours[[13]]), 16)
  expect_error(higher_order(q, 0), "at least 1")
})

test_that("vertices a few nanometres apart are matched; T-junctions follow libpysal", {
  a <- rect(0, 0, 10, 10)
  b <- rect(10, 0, 10, 10)
  b[c(1, 4), 1] <- b[c(1, 4), 1] + 3e-9
  expect_equal(contiguity(list(a, b), "rook")$neighbours[[1]], 2L)
  t3 <- list(rect(0, 0, 20, 10), rect(0, 10, 10, 10), rect(10, 10, 10, 10))
  expect_equal(contiguity(t3, "rook")$neighbours[[1]], integer(0))
})

test_that("kNN: ends take the two next points; distance band is inclusive", {
  xy <- cbind(X0 + 3 * (0:5), Y0)
  k <- knn_weights(xy, 2)
  expect_equal(k$neighbours[[1]], c(2L, 3L))
  expect_equal(k$neighbours[[4]], c(3L, 5L))
  d <- distance_band(xy, 6)
  expect_equal(d$neighbours[[1]], c(2L, 3L))
  expect_equal(cardinalities(d), c(2L, 3L, 4L, 4L, 3L, 2L))
  expect_output(print(d), "6 units")
})

test_that("weights from pairs and with_self", {
  w <- weights_from_pairs(4, c(1, 2, 3, 2), c(2, 3, 4, 1))
  expect_equal(w$neighbours, list(2L, c(1L, 3L), c(2L, 4L), 3L))
  expect_equal(with_self(w)[[2]], c(2L, 1L, 3L))
})
