test_that("type names follow the fixed thresholds", {
  expect_equal(type_name(list(area = 110, height = 6, cover = 0.35)), "Detached low-rise houses")
  expect_equal(type_name(list(area = 110, height = 6, cover = 0.05)),
               "Scattered low-rise small buildings")
  expect_equal(type_name(list(area = 900, height = 40, elong = 0.25, cover = 0.1)),
               "High-rise slabs in open space")
  expect_equal(type_name(list(area = 400, height = 50, cover = 0.1)),
               "High-rise point towers in open space")
  expect_equal(type_name(list(area = 300, height = 18, shared = 0.4)),
               "Attached mid-rise street-front blocks")
  expect_equal(type_name(list(area = 1200, height = 8)), "Large low-rise sheds and halls")
  expect_equal(type_name(list(area = 60, height = 10, square = 4)),
               "Irregular fine-grain low-rise fabric")
  expect_equal(type_name(list()), "Open space without buildings")
})

test_that("type cards: duplicate names are split, shares sum to 1", {
  x <- data.frame(bld_area = c(90, 110, 100, 95, 105, 98),
                  cell_coverage = c(0.5, 0.45, 0.48, 0.2, 0.22, 0.21))
  tc <- type_cards(x, c(1, 1, 1, 2, 2, 2))
  expect_equal(tc$cards$name, c("Detached houses (denser)", "Detached houses (looser)"))
  expect_equal(sum(tc$cards$share), 1)
  expect_equal(tc$cards$colour, type_palette()[1:2])
  expect_equal(unname(tc$medians[1, "bld_area"]), 100)
  expect_output(print(tc), "2 types")
  tc0 <- type_cards(x, c(0, 0, 0, 1, 1, 2))
  expect_equal(tc0$cards$cluster, 1:3)
  expect_true(grepl(" I$", tc0$cards$name[1]))
})

test_that("demo town: planted fabrics recovered end to end, deterministic", {
  town <- demo_town()
  expect_equal(length(town$cells), length(town$truth))
  expect_setequal(unique(town$truth), demo_fabrics())
  lab <- morph_typology(town$buildings, town$cells, town$building_of, town$height, k_max = 9)
  expect_lte(abs(lab$k - 6L), 1L)
  expect_gte(adjusted_rand_index(lab$labels, town$truth), 0.6)
  expect_equal(nrow(lab$types$cards), lab$k)
  expect_false(anyDuplicated(lab$types$cards$name) > 0)
  expect_equal(sum(lab$types$cards$share), 1)
  expect_true(all(lab$margin <= 1))
  again <- morph_typology(town$buildings, town$cells, town$building_of, town$height, k = lab$k)
  expect_identical(again$labels, lab$labels)
})

test_that("demo town: robust scaling no longer collapses to one component", {
  town <- demo_town()
  expect_warning(rob <- morph_typology(town$buildings, town$cells, town$building_of, town$height,
                                       standardise_method = "robust", k = 6),
                 "cell_circ_compact")
  expect_gt(ncol(rob$pca$scores), 1L)
  expect_lt(rob$pca$explained[1], 0.95)
  expect_gt(adjusted_rand_index(rob$labels, town$truth), 0.3)
})

test_that("a typology needs k >= 2", {
  town <- demo_town()
  for (k in list(1, 0, NA, c(3, 4))) {
    expect_error(morph_typology(town$buildings, town$cells, town$building_of, k = k), "at least two types")
  }
})

test_that("sf objects are accepted", {
  skip_if_not_installed("sf")
  town <- demo_town()
  close_ring <- function(r) rbind(r, r[1, ])
  g <- sf::st_sfc(lapply(town$buildings[1:20], function(r) sf::st_polygon(list(close_ring(r)))))
  ref <- building_characters(town$buildings[1:20])
  expect_equal(building_characters(g), ref)
  expect_equal(building_characters(sf::st_sf(id = 1:20, geometry = g)), ref)
  expect_equal(polygon_area(g[[1]]), as.numeric(sf::st_area(g[1])))
  mp <- sf::st_multipolygon(list(list(close_ring(town$buildings[[1]])),
                                 list(close_ring(town$buildings[[2]]))))
  expect_equal(polygon_area(mp), as.numeric(sf::st_area(mp)))
})
