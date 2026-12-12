# Extracted from test-cluster.R:56

# test -------------------------------------------------------------------------
fx <- fixture("cluster_x.csv")
z <- standardise(as.matrix(fx[, c("x1", "x2", "x3")]), "z")$scores
wl <- fixture("cluster_ward.csv")
sc <- fixture("cluster_scores.csv")
for (j in seq_along(sc$k)) {
    lab <- cluster_fit(z, sc$k[j], "ward")
    expect_equal(lab, wl[[paste0("k", sc$k[j])]])
    expect_equal(silhouette_score(z, lab), sc$silhouette[j], tolerance = 1e-12)
    expect_equal(calinski_harabasz(z, lab), sc$ch[j], tolerance = 1e-12)
    expect_equal(davies_bouldin(z, lab), sc$db[j], tolerance = 1e-12)
    expect_equal(adjusted_rand_index(fx$truth, lab), sc$ari_truth[j], tolerance = 1e-12)
  }
