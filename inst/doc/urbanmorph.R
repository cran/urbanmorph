## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 7, fig.height = 5.2)

## -----------------------------------------------------------------------------
library(urbanmorph)
town <- demo_town()
length(town$buildings)
length(town$cells)
table(town$truth)

## -----------------------------------------------------------------------------
reg <- morph_indicators()
head(reg[, c("key", "formula", "unit")], 8)
b <- building_characters(town$buildings, height = town$height)
summary(b[, c("bld_area", "bld_elongation", "bld_shared_walls", "bld_height")])

## -----------------------------------------------------------------------------
w <- contiguity(town$cells, "queen")
w
cc <- cell_characters(town$cells, town$buildings, town$building_of, weights = w,
                      height = town$height)
bcell <- b[ifelse(is.na(town$building_of), 1L, town$building_of), ]
bcell[is.na(town$building_of), ] <- NA
primary <- cbind(bcell, cc)
varies <- function(v) isTRUE(stats::sd(v, na.rm = TRUE) > 0)
primary <- primary[, vapply(primary, varies, TRUE)]
ctx <- contextual(primary, w, stats = c("mean", "iqr", "simpson"), order = 3)
dim(ctx)

## -----------------------------------------------------------------------------
z <- standardise(cbind(primary, ctx))$scores
p <- pca(z, 0.95)
ncol(p$scores)
d <- select_k(p$scores, 2, 10, seed = 42)
d$curves[, c("k", "silhouette", "ch", "db", "inertia")]
d$chosen_k

## ----fig.height = 3.6---------------------------------------------------------
op <- par(mfrow = c(1, 2), mar = c(4, 4, 1, 1))
plot(d$curves$k, d$curves$inertia, type = "b", xlab = "k",
     ylab = "Within-cluster sum of squares")
points(d$chosen_k, d$curves$inertia[d$curves$k == d$chosen_k],
       cex = 2.2, col = "#C2410C", lwd = 2)
plot(d$curves$k, d$curves$silhouette, type = "b", xlab = "k", ylab = "Silhouette")
par(op)

## -----------------------------------------------------------------------------
labels <- cluster_fit(p$scores, d$chosen_k, "kmeans", seed = 42)
types <- type_cards(cbind(primary, ctx), labels, area = primary$cell_area,
                    profile = names(primary))
types
adjusted_rand_index(labels, town$truth)
table(type = labels, fabric = abbreviate(town$truth, 8))

## -----------------------------------------------------------------------------
types$distinctive[[1]]

## ----fig.height = 6.2---------------------------------------------------------
plot_cells <- function(cells, col) {
  xy <- do.call(rbind, cells)
  plot(NA, xlim = range(xy[, 1]), ylim = range(xy[, 2]), asp = 1,
       axes = FALSE, xlab = "", ylab = "")
  for (i in seq_along(cells)) {
    polygon(cells[[i]], col = col[i], border = "white", lwd = 0.4)
  }
}
shade <- grDevices::adjustcolor("black", 0.55)
layout(matrix(1:2), heights = c(5, 1.2))
op <- par(mar = c(0, 0, 0, 0))
plot_cells(town$cells, types$cards$colour[labels])
for (g in town$buildings) polygon(g, col = shade, border = NA)
plot.new()
legend("center", legend = types$cards$name, fill = types$cards$colour,
       ncol = 2, cex = 0.8, bty = "n")
par(op)
layout(1)

## -----------------------------------------------------------------------------
lab <- morph_typology(town$buildings, town$cells, town$building_of,
                      town$height, k_max = 10)
lab$k
adjusted_rand_index(lab$labels, town$truth)

