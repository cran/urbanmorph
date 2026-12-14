context_stats <- c("mean", "median", "iqr", "idr", "simpson", "theil", "gini")
context_suffix <- c(mean = "mean", median = "med", iqr = "iqr", idr = "idr", simpson = "simp",
                    theil = "theil", gini = "gini")

gini_sorted <- function(v) {
  n <- length(v)
  tot <- sum(v)
  if (tot == 0) return(0)
  2 * sum(seq_len(n) * v) / (n * tot) - (n + 1) / n
}

#' Neighbourhood statistics of one variable
#'
#' For every unit, statistics of \code{x} over its neighbourhood (a list of
#' 1-based indices, normally from [with_self()]). Missing values are ignored; a
#' neighbourhood without a valid value gives \code{NA}. Quantiles interpolate
#' linearly (type 7). Simpson diversity uses seven bins cut at the global
#' quantiles of \code{x}; Theil and Gini are defined for non-negative values
#' only.
#'
#' An IQR or IDR no larger than \eqn{\sqrt{\epsilon}}{sqrt(eps)} (about
#' \eqn{1.5 \times 10^{-8}}{1.5e-8}) times the largest absolute value of the
#' neighbourhood (at least 1) is rounding noise of values that are equal in
#' substance, and is returned as 0.
#'
#' The statistics are
#' \deqn{\mathrm{IQR} = Q_{75} - Q_{25}, \qquad \mathrm{IDR} = Q_{90} - Q_{10},}{IQR = Q75 - Q25, IDR = Q90 - Q10,}
#' \deqn{D = 1 - \sum_b p_b^2, \qquad T = \frac{1}{n}\sum_j \frac{x_j}{\mu}\ln\frac{x_j}{\mu}, \qquad
#'   G = \frac{2\sum_r r\,x_{(r)}}{n\sum_j x_j} - \frac{n+1}{n}.}{D = 1 - sum p_b^2, T = mean((x/mu) log(x/mu)), G = 2 sum(r x_(r)) / (n sum x) - (n + 1) / n.}
#'
#' @param x Numeric vector, one value per unit.
#' @param hoods List of integer index vectors, one per unit.
#' @param stats Statistics to return, any of \code{"mean"}, \code{"median"},
#'   \code{"iqr"}, \code{"idr"}, \code{"simpson"}, \code{"theil"}, \code{"gini"}.
#' @param bins Number of Simpson bins.
#' @return Data frame, one column per statistic.
#' @examples
#' w <- weights_from_pairs(4, c(1, 1, 1, 2, 2, 3), c(2, 3, 4, 3, 4, 4))
#' describe_neighbourhoods(c(1, 2, 3, 4), with_self(w))[1, ]
#' @export
describe_neighbourhoods <- function(x, hoods, stats = context_stats, bins = 7L) {
  bad <- setdiff(stats, context_stats)
  if (length(bad)) stop("Unknown contextual statistic(s): ", paste(bad, collapse = ", "), call. = FALSE)
  x <- as.numeric(x)
  n <- length(hoods)
  fin <- x[is.finite(x)]
  inner <- numeric(0)
  if ("simpson" %in% stats && length(fin)) {
    edges <- unique(stats::quantile(fin, seq(0, 1, length.out = bins + 1L), names = FALSE, type = 7))
    edges <- sort(edges)
    inner <- edges[-c(1L, length(edges))]
  }
  nb <- length(inner) + 1L
  out <- matrix(NA_real_, n, length(stats), dimnames = list(NULL, stats))
  for (i in seq_len(n)) {
    v <- x[hoods[[i]]]
    v <- v[is.finite(v)]
    if (!length(v)) next
    vs <- sort(v)
    nv <- length(vs)
    q <- function(p) {
      pos <- 1 + (nv - 1) * p
      lo <- floor(pos)
      vs[lo] + (vs[ceiling(pos)] - vs[lo]) * (pos - lo)
    }
    neg <- any(v < 0)
    mu <- mean(v)
    # a spread at rounding-noise size relative to the values is 0 (see standardise())
    tiny <- noise_tol * max(1, abs(vs[1L]), abs(vs[nv]))
    spread <- function(d) if (d <= tiny) 0 else d
    for (s in stats) {
      out[i, s] <- switch(s,
        mean = mu,
        median = q(0.5),
        iqr = spread(q(0.75) - q(0.25)),
        idr = spread(q(0.9) - q(0.1)),
        simpson = if (length(fin)) {
          p <- tabulate(findInterval(v, inner) + 1L, nbins = nb) / length(v)
          1 - sum(p^2)
        } else NA_real_,
        theil = if (neg || mu <= 0) NA_real_ else {
          r <- v / mu
          sum(ifelse(r > 0, r * log(ifelse(r > 0, r, 1)), 0)) / length(v)
        },
        gini = if (neg) NA_real_ else gini_sorted(vs)
      )
    }
  }
  as.data.frame(out)
}

#' Contextual characters
#'
#' Statistics of primary characters over k-order neighbourhoods, the focal unit
#' included (Fleischmann et al. 2022). Column names are
#' \code{<character>_<mean|med|iqr|idr|simp|theil|gini>}.
#'
#' @param values Data frame (or named list) of primary characters, one row per unit.
#' @param weights A \code{morph_weights} object over the same units.
#' @param stats Statistics, see [describe_neighbourhoods()].
#' @param order Neighbourhood order; above 1 the weights are lifted with [higher_order()].
#' @return Data frame of contextual characters.
#' @examples
#' w <- weights_from_pairs(5, 1:4, 2:5)
#' contextual(data.frame(a = c(1, 2, 3, 4, 10)), w, order = 1)
#' @export
contextual <- function(values, weights, stats = c("mean", "iqr", "simpson"), order = 1L) {
  values <- as.data.frame(values)
  if (nrow(values) != weights$n) {
    stop("The weights do not match the values (different unit count).", call. = FALSE)
  }
  w <- if (order > 1L) higher_order(weights, order) else weights
  hoods <- with_self(w)
  cols <- list()
  for (f in names(values)) {
    d <- describe_neighbourhoods(values[[f]], hoods, stats)
    for (s in stats) cols[[paste0(f, "_", context_suffix[[s]])]] <- d[[s]]
  }
  as.data.frame(cols)
}
