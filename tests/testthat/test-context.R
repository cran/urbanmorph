# Analytic values, then the numpy reference values on a fixture
# (data-raw/make_fixtures.py).

full <- weights_from_pairs(4, c(1, 1, 1, 2, 2, 3), c(2, 3, 4, 3, 4, 4))
chain <- weights_from_pairs(4, c(1, 2, 3), c(2, 3, 4))

test_that("Gini, mean, median, IQR, IDR, Simpson of 1..4", {
  r <- describe_neighbourhoods(c(1, 2, 3, 4), with_self(full))
  expect_equal(r$gini[1], 0.25, tolerance = 1e-12)
  expect_equal(c(r$mean[1], r$median[1], r$iqr[1]), c(2.5, 2.5, 1.5))
  expect_equal(r$idr[1], 3.7 - 1.3, tolerance = 1e-12)
  expect_equal(r$simpson[1], 0.75, tolerance = 1e-12)
})

test_that("Theil of (0, 0, 0, 4) is ln 4; equal values give 0", {
  t <- describe_neighbourhoods(c(0, 0, 0, 4), with_self(full))
  expect_equal(t$theil[1], log(4), tolerance = 1e-12)
  e <- describe_neighbourhoods(rep(2, 4), with_self(full))
  expect_equal(c(e$theil[1], e$gini[1], e$simpson[1]), c(0, 0, 0))
})

test_that("missing values are skipped; all missing gives NA; negatives void Theil and Gini", {
  c1 <- describe_neighbourhoods(c(1, NA, 3, 5), with_self(chain))
  expect_equal(c1$mean[2], 2)
  a <- describe_neighbourhoods(rep(NA_real_, 4), with_self(chain))
  expect_true(all(is.na(as.matrix(a))))
  n <- describe_neighbourhoods(c(-1, 2, 3, 4), with_self(full))
  expect_true(is.na(n$theil[1]) && is.na(n$gini[1]))
  expect_error(describe_neighbourhoods(1:4, with_self(full), "mode"), "Unknown")
})

test_that("all seven statistics equal the numpy reference values", {
  x <- fixture("context_x.csv")$x
  ref <- fixture("context_expected.csv")
  n <- length(x)
  hoods <- lapply(seq_len(n), function(t) ((t - 1 + c(0, -1, 1, -2, 2)) %% n) + 1)
  got <- describe_neighbourhoods(x, hoods)
  for (s in names(got)) expect_equal(got[[s]], ref[[s]], tolerance = 1e-12, label = s)
})

test_that("contextual names its columns and lifts the order", {
  w <- weights_from_pairs(5, 1:4, 2:5)
  out <- contextual(data.frame(a = c(1, 2, 3, 4, 10)), w, stats = c("mean", "median"), order = 2)
  expect_equal(names(out), c("a_mean", "a_med"))
  expect_equal(out$a_mean[1], 2)
  expect_equal(out$a_med[3], 3)
  expect_error(contextual(data.frame(a = 1:3), w), "do not match")
})

test_that("an IQR or IDR of rounding noise is 0; a real small spread is kept", {
  x <- 1e5 * (1 + c(0, 2^-50, -2^-50, 2^-49))
  r <- describe_neighbourhoods(x, with_self(full), stats = c("iqr", "idr"))
  expect_identical(r$iqr, rep(0, 4))
  expect_identical(r$idr, rep(0, 4))
  s <- describe_neighbourhoods(c(1, 1.001, 1.002, 1.003), with_self(full), stats = "iqr")
  expect_equal(s$iqr[1], 0.0015, tolerance = 1e-9)
})
