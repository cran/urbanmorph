# Evaluate `expr` with a fixed seed and restore the caller's random number stream afterwards.
with_seed <- function(seed, expr) {
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = env, inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = env)
    } else if (exists(".Random.seed", envir = env, inherits = FALSE)) {
      rm(".Random.seed", envir = env)
    }
  })
  set.seed(seed)
  expr
}

as_num_matrix <- function(X) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  X
}

# Relative size below which a spread is floating-point noise.
noise_tol <- sqrt(.Machine$double.eps)

pop_sd <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) return(NA_real_)
  sqrt(mean((v - mean(v))^2))
}

# Robust scale IQR / 1.349 of the finite values of v. An IQR at noise size relative to
# the values counts as zero and the population standard deviation is used instead; a
# standard deviation of noise size gives 0 (no spread). `noisy` flags a non-zero IQR
# that was treated as zero.
robust_scale <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) return(list(scale = NA_real_, noisy = FALSE))
  tol <- noise_tol * max(1, stats::median(abs(v)))
  q <- stats::quantile(v, c(0.25, 0.75), names = FALSE, type = 7)
  iqr <- q[2L] - q[1L]
  if (iqr > tol) return(list(scale = iqr / 1.349, noisy = FALSE))
  s <- pop_sd(v)
  list(scale = if (s > tol) s else 0, noisy = iqr > 0)
}

#' Standardise characters
#'
#' Column-wise z-scores (population standard deviation) or robust scores
#' \eqn{(x - \tilde x) / (\mathrm{IQR} / 1.349)}{(x - median) / (IQR / 1.349)}.
#' Missing values are set to the column centre (0 after scaling); a column
#' without spread becomes 0.
#'
#' \deqn{z_{if} = \frac{x_{if} - \bar x_f}{s_f}, \qquad s_f = \sqrt{\tfrac{1}{n}\sum_i (x_{if} - \bar x_f)^2}}{z = (x - mean) / sd (population)}
#'
#' For the robust scores, an IQR no larger than
#' \eqn{\sqrt{\epsilon}\,\max(1, \operatorname{median}|x|)}{sqrt(eps) * max(1, median |x|)}
#' (\eqn{\epsilon}{eps} the machine precision, so about \eqn{1.5 \times 10^{-8}}{1.5e-8}
#' relative) is floating-point noise, not spread: such a column is scaled by its
#' population standard deviation instead, with a warning naming it, and a column
#' whose standard deviation is that small too becomes 0. Values that are equal
#' up to rounding would otherwise get scores of \eqn{10^{15}}{1e15}.
#'
#' @param X Numeric matrix or data frame.
#' @param method \code{"z"} or \code{"robust"}.
#' @param clip Optional bound; scores are clipped to \eqn{[-clip, clip]}.
#' @return List with \code{scores} (matrix), \code{centre} and \code{scale}.
#' @examples
#' standardise(cbind(c(1, 2, 3), c(5, 5, NA)))$scores
#' @export
standardise <- function(X, method = c("z", "robust"), clip = NULL) {
  method <- match.arg(method)
  X <- as_num_matrix(X)
  if (nrow(X) == 0L) stop("Nothing to standardise.", call. = FALSE)
  if (method == "z") {
    centre <- apply(X, 2L, function(v) if (any(is.finite(v))) mean(v[is.finite(v)]) else NA_real_)
    scale <- apply(X, 2L, pop_sd)
  } else {
    centre <- apply(X, 2L, function(v) if (any(is.finite(v))) stats::median(v[is.finite(v)]) else NA_real_)
    rs <- lapply(seq_len(ncol(X)), function(j) robust_scale(X[, j]))
    scale <- vapply(rs, function(r) r$scale, 0)
    noisy <- which(vapply(rs, function(r) r$noisy, TRUE))
    if (length(noisy)) {
      nm <- colnames(X)
      nm <- if (is.null(nm)) paste("column", noisy) else nm[noisy]
      shown <- paste(utils::head(nm, 6L), collapse = ", ")
      if (length(nm) > 6L) shown <- sprintf("%s and %d more", shown, length(nm) - 6L)
      warning(sprintf("The IQR of %s is at floating-point noise level; the standard deviation is used instead.",
                      shown), call. = FALSE)
    }
  }
  centre[!is.finite(centre)] <- 0
  scale[!(is.finite(scale) & scale > 0)] <- Inf
  Z <- sweep(sweep(X, 2L, centre), 2L, scale, "/")
  Z[!is.finite(Z)] <- 0
  if (!is.null(clip) && clip > 0) Z <- pmin(pmax(Z, -clip), clip)
  list(scores = Z, centre = centre, scale = scale)
}

#' Principal components
#'
#' SVD of the centred matrix; components are kept until their cumulative share
#' of variance reaches \code{variance}, and each component's sign makes its
#' largest loading positive.
#'
#' \deqn{q = \min \Big\{ q' : \sum_{c=1}^{q'} \lambda_c \Big/ \sum_{c} \lambda_c \ge \tau \Big\}}{q = smallest q' whose cumulative variance share reaches tau}
#'
#' @param Z Numeric matrix (normally standardised scores).
#' @param variance Share of variance \eqn{\tau \in (0, 1]}{tau in (0, 1]}.
#' @return List with \code{scores} (n x q), \code{components} (q x p) and
#'   \code{explained} (variance share of each kept component).
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(200), 100)
#' p <- pca(standardise(cbind(x, x[, 1] + x[, 2]))$scores, 0.99)
#' ncol(p$scores)
#' @export
pca <- function(Z, variance = 0.95) {
  Z <- as_num_matrix(Z)
  if (!(variance > 0 && variance <= 1)) stop("PCA variance share must be in (0, 1].", call. = FALSE)
  Zc <- sweep(Z, 2L, colMeans(Z))
  s <- svd(Zc)
  var <- s$d^2
  tot <- sum(var)
  vt <- t(s$v)
  if (tot <= 0) {
    return(list(scores = Zc[, 1L, drop = FALSE] * 0, components = vt[1L, , drop = FALSE],
                explained = 1))
  }
  ratio <- var / tot
  q <- sum(cumsum(ratio) < variance - 1e-12) + 1L
  q <- max(1L, min(q, length(s$d)))
  comps <- vt[seq_len(q), , drop = FALSE]
  sg <- sign(comps[cbind(seq_len(q), apply(abs(comps), 1L, which.max))])
  sg[sg == 0] <- 1
  comps <- comps * sg
  list(scores = Zc %*% t(comps), components = comps, explained = ratio[seq_len(q)])
}

sqdist <- function(X, C) {
  d <- outer(rowSums(X * X), rowSums(C * C), "+") - 2 * X %*% t(C)
  pmax(d, 0)
}

plusplus <- function(X, k, w) {
  n <- nrow(X)
  first <- sample.int(n, 1L, prob = w / sum(w))
  C <- X[first, , drop = FALSE]
  d <- sqdist(X, C)[, 1L]
  for (t in seq_len(k - 1L)) {
    p <- d * w
    tot <- sum(p)
    idx <- if (tot <= 0) sample.int(n, 1L) else sample.int(n, 1L, prob = p / tot)
    C <- rbind(C, X[idx, , drop = FALSE])
    d <- pmin(d, sqdist(X, X[idx, , drop = FALSE])[, 1L])
  }
  C
}

lloyd <- function(X, C, max_iter, tol, w) {
  labels <- NULL
  n <- nrow(X)
  k <- nrow(C)
  for (it in seq_len(max_iter)) {
    D <- -2 * X %*% t(C)
    D <- sweep(D, 2L, rowSums(C * C), "+")
    new <- max.col(-D, ties.method = "first")
    L <- matrix(0, n, k)
    L[cbind(seq_len(n), new)] <- w
    sums <- crossprod(L, X)
    cnt <- colSums(L)
    empty <- which(cnt == 0)
    if (length(empty)) {
      far <- order(-(D[cbind(seq_len(n), new)] + rowSums(X * X)))
      for (e in seq_along(empty)) {
        sums[empty[e], ] <- X[far[e], ] * w[far[e]]
        cnt[empty[e]] <- w[far[e]]
      }
    }
    C_new <- sums / cnt
    shift <- sum((C_new - C)^2)
    C <- C_new
    if (!is.null(labels) && identical(new, labels) && shift <= tol) break
    labels <- new
  }
  D <- sqdist(X, C)
  labels <- max.col(-D, ties.method = "first")
  list(labels = labels, centres = unname(C), inertia = sum(D[cbind(seq_len(n), labels)] * w))
}

#' k-means clustering with k-means++ seeding
#'
#' Arthur and Vassilvitskii (2007) seeding followed by Lloyd iterations; the best
#' of \code{n_init} starts by inertia. The caller's random number stream is left
#' unchanged.
#'
#' @param X Numeric matrix.
#' @param k Number of clusters.
#' @param seed Seed for the starts.
#' @param n_init Number of starts.
#' @param max_iter Largest number of Lloyd iterations per start.
#' @param tol Convergence tolerance on the squared centre shift.
#' @param weights Optional row weights.
#' @return List with \code{labels} (1..k), \code{centres} and \code{inertia}.
#' @examples
#' X <- rbind(matrix(rnorm(40), 20), matrix(rnorm(40, 8), 20))
#' table(kmeans_pp(X, 2)$labels)
#' @export
kmeans_pp <- function(X, k, seed = 42L, n_init = 30L, max_iter = 300L, tol = 1e-10, weights = NULL) {
  X <- as_num_matrix(X)
  n <- nrow(X)
  if (k < 1L || k > n) stop(sprintf("k = %d is outside 1..%d.", k, n), call. = FALSE)
  w <- if (is.null(weights)) rep(1, n) else as.numeric(weights)
  with_seed(seed, {
    best <- NULL
    for (s in seq_len(max(1L, n_init))) {
      C0 <- plusplus(X, k, w)
      res <- lloyd(X, C0, max_iter, tol, w)
      if (is.null(best) || res$inertia < best$inertia - 1e-12) best <- res
    }
    best
  })
}

ward_merges <- function(C, sizes) {
  m <- nrow(C)
  sizes <- as.numeric(sizes)
  sq <- sqdist(C, C)
  D <- (outer(sizes, sizes) / outer(sizes, sizes, "+")) * sq
  diag(D) <- Inf
  active <- rep(TRUE, m)
  merges <- matrix(NA_real_, 0L, 3L)
  chain <- integer(0)
  remaining <- m
  while (remaining > 1L) {
    if (!length(chain)) chain <- which(active)[1L]
    a <- chain[length(chain)]
    row <- ifelse(active, D[a, ], Inf)
    b <- which.min(row)
    lc <- length(chain)
    if (lc > 1L && row[chain[lc - 1L]] <= row[b]) b <- chain[lc - 1L]
    if (lc > 1L && b == chain[lc - 1L]) {
      chain <- chain[-c(lc - 1L, lc)]
      lo <- min(a, b)
      hi <- max(a, b)
      h <- D[a, b]
      merges <- rbind(merges, c(lo, hi, h))
      na <- sizes[lo]
      nb <- sizes[hi]
      nk <- sizes
      new <- ((na + nk) * D[lo, ] + (nb + nk) * D[hi, ] - nk * h) / (na + nb + nk)
      D[lo, ] <- new
      D[, lo] <- new
      D[lo, lo] <- Inf
      D[hi, ] <- Inf
      D[, hi] <- Inf
      sizes[lo] <- na + nb
      active[hi] <- FALSE
      remaining <- remaining - 1L
      chain <- chain[active[chain]]
    } else {
      chain <- c(chain, b)
    }
  }
  merges
}

ward_cut <- function(m, merges, k) {
  ord <- order(merges[, 3L], seq_len(nrow(merges)))
  parent <- seq_len(m)
  find <- function(x) {
    while (parent[x] != x) x <- parent[x]
    x
  }
  for (t in ord[seq_len(max(0L, m - k))]) {
    ra <- find(as.integer(merges[t, 1L]))
    rb <- find(as.integer(merges[t, 2L]))
    if (ra != rb) parent[max(ra, rb)] <- min(ra, rb)
  }
  vapply(seq_len(m), find, 0L)
}

#' Ward hierarchical clustering
#'
#' Ward (1963) agglomeration by the nearest-neighbour-chain algorithm with
#' Lance-Williams updates. Above \code{direct_max} rows it agglomerates
#' \code{micro} k-means micro-clusters weighted by size instead of single rows.
#'
#' @param X Numeric matrix.
#' @param k Number of clusters.
#' @param seed Seed for the micro-clusters (large inputs only).
#' @param direct_max Largest row count clustered directly.
#' @param micro Number of micro-clusters for large inputs.
#' @return Integer cluster id per row (not renumbered; see [cluster_fit()]).
#' @examples
#' X <- rbind(matrix(rnorm(40), 20), matrix(rnorm(40, 8), 20))
#' table(ward_clusters(X, 2))
#' @export
ward_clusters <- function(X, k, seed = 42L, direct_max = 2000L, micro = 300L) {
  X <- as_num_matrix(X)
  n <- nrow(X)
  if (k < 1L || k > n) stop(sprintf("k = %d is outside 1..%d.", k, n), call. = FALSE)
  if (n <= direct_max) return(ward_cut(n, ward_merges(X, rep(1, n)), k))
  m <- min(micro, n)
  km <- kmeans_pp(X, m, seed = seed, n_init = 1L, max_iter = 100L)
  sizes <- tabulate(km$labels, nbins = m)
  keep <- sizes > 0
  remap <- rep(NA_integer_, m)
  remap[keep] <- seq_len(sum(keep))
  C <- km$centres[keep, , drop = FALSE]
  roots <- ward_cut(nrow(C), ward_merges(C, sizes[keep]), k)
  roots[remap[km$labels]]
}

#' Renumber clusters by decreasing size
#'
#' @param labels Cluster labels of any type.
#' @return Integer labels 1..k, 1 the largest cluster (ties: the cluster met first).
#' @examples
#' relabel(c("b", "a", "a", "c", "a", "b"))
#' @export
relabel <- function(labels) {
  u <- unique(labels)
  cnt <- vapply(u, function(v) sum(labels == v), 0)
  first <- match(u, labels)
  ord <- order(-cnt, first)
  match(labels, u[ord])
}

#' Fit cluster labels
#'
#' @param X Numeric matrix.
#' @param k Number of clusters.
#' @param method \code{"kmeans"} or \code{"ward"}.
#' @param seed Seed.
#' @param n_init k-means starts.
#' @return Integer labels 1..k, renumbered by decreasing size.
#' @examples
#' X <- rbind(matrix(rnorm(40), 20), matrix(rnorm(40, 8), 20))
#' table(cluster_fit(X, 2, "ward"))
#' @export
cluster_fit <- function(X, k, method = c("kmeans", "ward"), seed = 42L, n_init = 30L) {
  method <- match.arg(method)
  lab <- if (method == "kmeans") kmeans_pp(X, k, seed = seed, n_init = n_init)$labels
         else ward_clusters(X, k, seed = seed)
  relabel(lab)
}

#' Cluster validity indices
#'
#' Silhouette (Rousseeuw 1987, on a seeded sample of at most \code{sample}
#' rows), Calinski-Harabasz (1974), Davies-Bouldin (1979), and the adjusted
#' Rand index between two labelings (Hubert and Arabie 1985).
#'
#' \deqn{s_i = \frac{b_i - a_i}{\max(a_i, b_i)}, \qquad \mathrm{CH} = \frac{B / (k - 1)}{W_k / (n - k)}, \qquad
#'  \mathrm{DB} = \frac{1}{k} \sum_{c} \max_{c' \ne c} \frac{S_c + S_{c'}}{\lVert \mu_c - \mu_{c'} \rVert}}{s = (b - a) / max(a, b); CH = (B / (k - 1)) / (W / (n - k)); DB = mean over c of max (S_c + S_c') / d(c, c')}
#'
#' @param X Numeric matrix.
#' @param labels Cluster labels.
#' @param sample Largest number of rows used by the silhouette.
#' @param seed Seed for the silhouette sample.
#' @param a,b Two labelings of the same units.
#' @return A number (\code{NA} when undefined).
#' @examples
#' X <- cbind(c(0, 1, 10, 11), 0)
#' lab <- c(1, 1, 2, 2)
#' silhouette_score(X, lab)
#' calinski_harabasz(X, lab)
#' davies_bouldin(X, lab)
#' adjusted_rand_index(c(1, 1, 2, 2), c("b", "b", "a", "a"))
#' @name cluster_indices
NULL

#' @rdname cluster_indices
#' @export
silhouette_score <- function(X, labels, sample = 4000L, seed = 42L) {
  X <- as_num_matrix(X)
  n <- nrow(X)
  if (length(unique(labels)) < 2L || n < 3L) return(NA_real_)
  if (n > sample) {
    idx <- sort(with_seed(seed, sample.int(n, sample)))
    X <- X[idx, , drop = FALSE]
    labels <- labels[idx]
  }
  lab <- match(labels, sort(unique(labels)))
  k <- max(lab)
  if (k < 2L) return(NA_real_)
  D <- sqrt(sqdist(X, X))
  L <- matrix(0, nrow(X), k)
  L[cbind(seq_len(nrow(X)), lab)] <- 1
  sums <- D %*% L
  cnt <- colSums(L)
  own <- cnt[lab] - 1
  rows <- seq_len(nrow(X))
  a <- ifelse(own > 0, sums[cbind(rows, lab)] / pmax(own, 1), 0)
  other <- sweep(sums, 2L, cnt, "/")
  other[cbind(rows, lab)] <- Inf
  b <- apply(other, 1L, min)
  s <- ifelse(own > 0, (b - a) / pmax(pmax(a, b), 1e-300), 0)
  mean(s)
}

#' @rdname cluster_indices
#' @export
calinski_harabasz <- function(X, labels) {
  X <- as_num_matrix(X)
  lab <- match(labels, sort(unique(labels)))
  k <- max(lab)
  n <- nrow(X)
  if (k < 2L || k >= n) return(NA_real_)
  mu <- colMeans(X)
  b <- 0
  w <- 0
  for (j in seq_len(k)) {
    xj <- X[lab == j, , drop = FALSE]
    cj <- colMeans(xj)
    b <- b + nrow(xj) * sum((cj - mu)^2)
    w <- w + sum(sweep(xj, 2L, cj)^2)
  }
  if (w <= 0) return(Inf)
  (b / (k - 1)) / (w / (n - k))
}

#' @rdname cluster_indices
#' @export
davies_bouldin <- function(X, labels) {
  X <- as_num_matrix(X)
  lab <- match(labels, sort(unique(labels)))
  k <- max(lab)
  if (k < 2L) return(NA_real_)
  C <- t(vapply(seq_len(k), function(j) colMeans(X[lab == j, , drop = FALSE]), numeric(ncol(X))))
  if (ncol(X) == 1L) C <- matrix(C, ncol = 1L)
  S <- vapply(seq_len(k), function(j) {
    mean(sqrt(rowSums(sweep(X[lab == j, , drop = FALSE], 2L, C[j, ])^2)))
  }, 0)
  M <- sqrt(sqdist(C, C))
  diag(M) <- Inf
  R <- outer(S, S, "+") / M
  mean(apply(R, 1L, max))
}

#' @rdname cluster_indices
#' @export
adjusted_rand_index <- function(a, b) {
  a <- match(a, unique(a))
  b <- match(b, unique(b))
  n <- length(a)
  if (n < 2L) return(NA_real_)
  cont <- table(a, b)
  c2 <- function(x) sum(x * (x - 1) / 2)
  s <- c2(cont)
  sa <- c2(rowSums(cont))
  sb <- c2(colSums(cont))
  ex <- sa * sb / (n * (n - 1) / 2)
  mx <- 0.5 * (sa + sb)
  if (mx == ex) return(1)
  (s - ex) / (mx - ex)
}

#' Cluster margin
#'
#' How firmly each unit sits in its cluster: \eqn{(b - a) / \max(a, b)}{(b - a) / max(a, b)},
#' with \eqn{a} the distance to its own cluster centre and \eqn{b} the distance
#' to the nearest other centre. 1 at the own centre, 0 half-way to the next
#' type, negative when nearer another centre.
#'
#' @param X Numeric matrix.
#' @param labels Cluster labels.
#' @return Numeric vector (\code{NA} with a single cluster).
#' @examples
#' cluster_margin(cbind(c(0, 1, 10, 11), 0), c(1, 1, 2, 2))
#' @export
cluster_margin <- function(X, labels) {
  X <- as_num_matrix(X)
  lab <- match(labels, sort(unique(labels)))
  k <- max(lab)
  if (k < 2L) return(rep(NA_real_, nrow(X)))
  C <- t(vapply(seq_len(k), function(j) colMeans(X[lab == j, , drop = FALSE]), numeric(ncol(X))))
  if (ncol(X) == 1L) C <- matrix(C, ncol = 1L)
  D <- sqrt(sqdist(X, C))
  rows <- seq_len(nrow(X))
  a <- D[cbind(rows, lab)]
  D[cbind(rows, lab)] <- Inf
  b <- apply(D, 1L, min)
  den <- pmax(a, b)
  ifelse(den > 0, (b - a) / ifelse(den > 0, den, 1), 0)
}

#' Elbow of a decreasing curve (Kneedle)
#'
#' After min-max scaling of both axes, the \eqn{k} farthest below the chord
#' joining the first and last point (Satopaa et al. 2011); ties go to the
#' smaller \eqn{k}.
#'
#' \deqn{k^{*} = \arg\max_{k} \left[ (1 - \tilde k) - \tilde W_k \right]}{k* = argmax over k of (1 - k~) - W~}
#'
#' Both axes are scaled by the first and last point, so the elbow is relative to
#' the range of \code{k} passed: adding or removing points at either end moves
#' the chord and can move the elbow.
#'
#' @param k Increasing numeric vector of cluster counts.
#' @param y Curve values (for example the within-cluster sum of squares).
#' @return The elbow \code{k}.
#' @examples
#' kneedle(2:8, c(1000, 520, 300, 250, 220, 205, 196))
#' @export
kneedle <- function(k, y) {
  x <- as.numeric(k)
  y <- as.numeric(y)
  if (length(x) < 3L || !all(is.finite(y)) || max(y) == min(y)) return(k[[1L]])
  xn <- (x - x[1L]) / (x[length(x)] - x[1L])
  yn <- (y - min(y)) / (max(y) - min(y))
  d <- (1 - xn) - yn
  k[[which(d >= max(d) - 1e-12)[1L]]]
}

#' Choose the number of clusters
#'
#' Fits every \code{k} in \code{k_min..k_max} and reports the silhouette,
#' Calinski-Harabasz, Davies-Bouldin and within-cluster sum of squares; the
#' chosen \code{k} is the elbow of the sum of squares by [kneedle()]. Above
#' \code{sample_max} rows the curves are read on a seeded subsample.
#'
#' The elbow depends on the search range. Kneedle measures each point against
#' the chord from \code{k_min} to \code{k_max}, so a different \code{k_max}
#' gives a different chord and can give a different \code{k}: on the data of
#' [demo_town()] the rule picks 4 for \code{k_max = 6}, 5 from 7 to 13 and 6
#' (the planted number) at 14. Treat \code{chosen_k} as a proposal, report the range with it
#' (the \code{rule} element names it), compare neighbouring values with the
#' indices in \code{curves}, and pass \code{k} explicitly when there is a
#' reason for a given number of types.
#'
#' @param X Numeric matrix.
#' @param k_min,k_max Range of cluster counts.
#' @param seed Seed.
#' @param method \code{"kmeans"} or \code{"ward"}.
#' @param n_init k-means starts per \code{k}; fewer than the 30 of [cluster_fit()]
#'   because only the curves are read.
#' @param sample_max Largest number of rows used for the curves.
#' @return List with a data frame \code{curves} (k, silhouette, ch, db,
#'   inertia, score), \code{chosen_k}, \code{rule} and \code{sample}.
#' @examples
#' X <- rbind(matrix(rnorm(60), 30), matrix(rnorm(60, 8), 30), cbind(rnorm(30, 16), rnorm(30)))
#' select_k(X, 2, 6)$chosen_k
#' @export
select_k <- function(X, k_min = 2L, k_max = 12L, seed = 42L, method = c("kmeans", "ward"),
                     n_init = 10L, sample_max = 10000L) {
  method <- match.arg(method)
  X <- as_num_matrix(X)
  n <- nrow(X)
  sampled <- n > sample_max
  if (sampled) {
    X <- X[sort(with_seed(seed, sample.int(n, sample_max))), , drop = FALSE]
    n <- nrow(X)
  }
  k_min <- max(2L, as.integer(k_min))
  k_max <- min(as.integer(k_max), n - 1L)
  if (k_max < k_min) {
    stop(sprintf("Too few units (%d) for k between %d and %d.", n, k_min, k_max), call. = FALSE)
  }
  ks <- k_min:k_max
  res <- lapply(ks, function(k) {
    if (method == "kmeans") {
      km <- kmeans_pp(X, k, seed = seed, n_init = n_init)
      lab <- km$labels
      iner <- km$inertia
    } else {
      lab <- ward_clusters(X, k, seed = seed)
      iner <- sum(vapply(unique(lab), function(j) {
        xj <- X[lab == j, , drop = FALSE]
        sum(sweep(xj, 2L, colMeans(xj))^2)
      }, 0))
    }
    c(silhouette = silhouette_score(X, lab, seed = seed), ch = calinski_harabasz(X, lab),
      db = davies_bouldin(X, lab), inertia = iner)
  })
  cur <- data.frame(k = ks, do.call(rbind, res))
  scaled <- function(v, higher = TRUE) {
    ok <- is.finite(v)
    out <- numeric(length(v))
    if (!any(ok)) return(out)
    lo <- min(v[ok]); hi <- max(v[ok])
    out[ok] <- if (hi > lo) (v[ok] - lo) / (hi - lo) else 1
    if (higher) out else ifelse(ok, 1 - out, 0)
  }
  cur$score <- (scaled(cur$silhouette) + scaled(cur$ch) + scaled(cur$db, FALSE)) / 3
  list(curves = cur, chosen_k = as.integer(kneedle(ks, cur$inertia)), method = method,
       rule = sprintf(paste("elbow of the within-cluster sum of squares over k = %d..%d",
                            "(Kneedle, Satopaa et al. 2011); ties to the smaller k"), k_min, k_max),
       sample = if (sampled) n else NA_integer_)
}
