# Analytic values of tests/smoke_typology.py of the plugin, then fixtures produced by
# the plugin's numpy cluster module (data-raw/make_fixtures.py).

test_that("silhouette, Calinski-Harabasz, Davies-Bouldin and ARI by hand", {
  X <- cbind(c(0, 1, 10, 11), 0)
  lab <- c(1, 1, 2, 2)
  expect_equal(silhouette_score(X, lab), (9.5 / 10.5 + 8.5 / 9.5) / 2)
  expect_equal(calinski_harabasz(X, lab), 200)
  expect_equal(davies_bouldin(X, lab), 0.1)
  expect_equal(adjusted_rand_index(c(0, 0, 1, 1), c(0, 0, 1, 1)), 1)
  expect_equal(adjusted_rand_index(c(0, 0, 1, 1), c("b", "b", "a", "a")), 1)
  expect_equal(adjusted_rand_index(c(0, 0, 1, 1), c(0, 0, 0, 1)), 0)
  expect_true(is.na(silhouette_score(X, rep(1, 4))))
})

test_that("z-scores: mean 0, NA to the centre, constant column to 0", {
  Z <- standardise(cbind(c(1, 2, 3), c(5, 5, NA)))$scores
  expect_equal(mean(Z[, 1]), 0)
  expect_true(all(Z[, 2] == 0))
})

test_that("PCA keeps 2 components for rank-2 data; largest loading positive", {
  set.seed(1)
  base <- matrix(rnorm(600), 300)
  Xp <- cbind(base, base %*% c(1, 2) + 1e-9 * rnorm(300))
  p <- pca(Xp, 0.999)
  expect_equal(ncol(p$scores), 2)
  expect_gt(sum(p$explained), 0.999)
  expect_true(all(apply(p$components, 1, function(c) c[which.max(abs(c))] > 0)))
})

test_that("z and robust scores and PCA equal the plugin's values", {
  X <- as.matrix(fixture("cluster_x.csv")[, c("x1", "x2", "x3")])
  ref <- fixture("cluster_scaled.csv")
  z <- standardise(X, "z")$scores
  r <- standardise(X, "robust")$scores
  expect_equal(unname(z), unname(as.matrix(ref[, c("z1", "z2", "z3")])), tolerance = 1e-12)
  expect_equal(unname(r), unname(as.matrix(ref[, c("r1", "r2", "r3")])), tolerance = 1e-12)
  p <- pca(z, 0.9)
  pr <- fixture("cluster_pca.csv")
  q <- nrow(pr)
  expect_equal(ncol(p$scores), q)
  expect_equal(p$explained, pr$explained, tolerance = 1e-10)
  expect_equal(unname(p$components), unname(as.matrix(pr[, c("l1", "l2", "l3")])), tolerance = 1e-9)
  expect_equal(unname(p$scores), unname(as.matrix(ref[, paste0("pc", seq_len(q))])), tolerance = 1e-9)
})

test_that("Ward labels and validity indices equal the plugin's values", {
  fx <- fixture("cluster_x.csv")
  z <- standardise(as.matrix(fx[, c("x1", "x2", "x3")]), "z")$scores
  wl <- fixture("cluster_ward.csv")
  sc <- fixture("cluster_scores.csv")
  for (j in seq_along(sc$k)) {
    lab <- cluster_fit(z, sc$k[j], "ward")
    expect_equal(lab, wl[[paste0("k", sc$k[j])]])
    # pairwise distances come from the expanded square, rounding differs near 0
    expect_equal(silhouette_score(z, lab), sc$silhouette[j], tolerance = 1e-9)
    expect_equal(calinski_harabasz(z, lab), sc$ch[j], tolerance = 1e-12)
    expect_equal(davies_bouldin(z, lab), sc$db[j], tolerance = 1e-12)
    expect_equal(adjusted_rand_index(fx$truth, lab), sc$ari_truth[j], tolerance = 1e-12)
  }
  expect_equal(cluster_margin(z, wl$k3), fixture("cluster_margin.csv")$margin, tolerance = 1e-12)
})

test_that("Kneedle elbow equals the plugin's", {
  kn <- fixture("kneedle.csv")
  expect_equal(kneedle(kn$k, kn$w), 4)
  expect_equal(kneedle(2:4, c(5, 5, 5)), 2)
})

test_that("four separated blobs are recovered; select_k finds them; seeds stay local", {
  set.seed(3)
  centres <- rbind(c(0, 0), c(10, 0), c(0, 10), c(10, 10))
  tr <- rep(1:4, each = 150)
  B <- centres[tr, ] + matrix(rnorm(1200), 600)
  state <- .Random.seed
  for (m in c("kmeans", "ward")) {
    expect_equal(adjusted_rand_index(tr, cluster_fit(B, 4, m, seed = 4)), 1)
  }
  expect_identical(.Random.seed, state)
  d <- select_k(B, 2, 8, seed = 4)
  expect_equal(d$chosen_k, 4L)
  expect_equal(nrow(d$curves), 7)
  a <- cluster_fit(B, 4, seed = 4)
  expect_identical(a, cluster_fit(B, 4, seed = 4))
  expect_true(all(diff(tabulate(a)) <= 0))
  big <- centres[rep(1:4, each = 1500), ] + matrix(rnorm(12000), 6000)
  expect_equal(adjusted_rand_index(rep(1:4, each = 1500), ward_clusters(big, 4, seed = 4)), 1)
  expect_error(kmeans_pp(B, 0), "outside")
})

test_that("relabel orders clusters by size", {
  expect_equal(relabel(c("b", "a", "a", "c", "a", "b")), c(2, 1, 1, 3, 1, 2))
})
