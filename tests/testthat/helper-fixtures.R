# Coordinates sit far from the projection origin, as in a UTM zone, so a precision
# problem cannot hide.
X0 <- 500000
Y0 <- 4250000

rect <- function(x, y, w, h) {
  rbind(c(X0 + x, Y0 + y), c(X0 + x + w, Y0 + y), c(X0 + x + w, Y0 + y + h), c(X0 + x, Y0 + y + h))
}

rot <- function(pts, deg, cx = 0, cy = 0) {
  a <- deg * pi / 180
  cbind(cx + (pts[, 1] - cx) * cos(a) - (pts[, 2] - cy) * sin(a),
        cy + (pts[, 1] - cx) * sin(a) + (pts[, 2] - cy) * cos(a))
}

shift <- function(pts) cbind(pts[, 1] + X0, pts[, 2] + Y0)

fixture <- function(name) {
  utils::read.csv(test_path("fixtures", name), na.strings = c("nan", "NA", "NaN"))
}

bvals <- function(g, h = NA_real_) {
  urbanmorph:::building_values(shape_record(g), h)
}
