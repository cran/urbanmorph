#' Colour palette of the type cards
#'
#' @return Character vector of twelve hex colours.
#' @examples
#' type_palette()[1:3]
#' @export
type_palette <- function() {
  c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948",
    "#7a5230", "#5f6b73", "#9aa800", "#0f8b94")
}

#' Robust z-scores
#'
#' \eqn{(x - \tilde x) / (\mathrm{IQR} / 1.349)}{(x - median) / (IQR / 1.349)}, with
#' the population standard deviation when the IQR is zero or at floating-point
#' noise level (see [standardise()]; a warning says so in the second case), and
#' 0 when the standard deviation is at noise level too.
#'
#' @param x Numeric vector.
#' @return Numeric vector (\code{NA} where \code{x} is missing).
#' @examples
#' robust_z(c(1, 2, 3, 4, 100))
#' @export
robust_z <- function(x) {
  res <- robust_z0(x)
  if (res$noisy) {
    warning("The IQR is at floating-point noise level; the standard deviation is used instead.",
            call. = FALSE)
  }
  res$z
}

# robust_z() without the warning; the type cards profile every column and only
# need the scores.
robust_z0 <- function(x) {
  x <- as.numeric(x)
  fin <- x[is.finite(x)]
  if (!length(fin)) return(list(z = rep(NA_real_, length(x)), noisy = FALSE))
  rs <- robust_scale(fin)
  if (!(rs$scale > 0)) return(list(z = ifelse(is.finite(x), 0, NA_real_), noisy = rs$noisy))
  list(z = (x - stats::median(fin)) / rs$scale, noisy = rs$noisy)
}

fin <- function(v) !is.null(v) && length(v) == 1L && is.finite(v)

#' Plain-English name of an urban-fabric type
#'
#' Built from cluster medians with fixed thresholds, so the same fabric gets
#' the same name in any city: grain from the footprint (below 150, 600, 1500
#' square metres), rise from the height (below 13 and 30 m), attached when the
#' shared-walls ratio is at least 0.2, linear when the elongation is below 0.4,
#' irregular when the squareness is at least 2.5 degrees or the alignment with
#' neighbours at least 8 degrees, open when the coverage is below 0.2.
#'
#' @param m Named list or vector with any of \code{area}, \code{height},
#'   \code{shared}, \code{elong}, \code{align}, \code{cover}, \code{square}.
#' @return A character string.
#' @examples
#' type_name(list(area = 110, height = 6, cover = 0.35))
#' type_name(list(area = 900, height = 40, elong = 0.25, cover = 0.1))
#' @export
type_name <- function(m) {
  g <- function(k) if (is.null(m[[k]])) NA_real_ else as.numeric(m[[k]])
  area <- g("area"); height <- g("height"); shared <- g("shared"); elong <- g("elong")
  align <- g("align"); cover <- g("cover"); square <- g("square")
  if (!is.finite(area)) return("Open space without buildings")
  grain <- if (area < 150) "fine-grain" else if (area < 600) "medium-grain" else if (area < 1500) "large" else "very large"
  rise <- ""
  if (is.finite(height)) rise <- if (height < 13) "low-rise" else if (height < 30) "mid-rise" else "high-rise"
  attached <- is.finite(shared) && shared >= 0.2
  linear <- is.finite(elong) && elong < 0.4
  irregular <- (is.finite(align) && align >= 8) || (is.finite(square) && square >= 2.5)
  open <- is.finite(cover) && cover < 0.2
  lead <- if (nzchar(rise)) paste0(rise, " ") else ""
  noun <- if (irregular && !linear) {
    paste0("irregular ", if (attached) "attached " else "", grain, " ", lead, "fabric")
  } else if (attached) {
    paste0("attached ", lead, "street-front blocks")
  } else if (linear) {
    paste0(lead, "slabs", if (open) " in open space" else "")
  } else if (area >= 600 && (!nzchar(rise) || rise == "low-rise")) {
    paste0(grain, " ", lead, "sheds and halls")
  } else if (rise == "high-rise") {
    paste0("high-rise point towers", if (open) " in open space" else "")
  } else if (area < 300) {
    if (!is.finite(cover) || cover >= 0.1) paste0("detached ", lead, "houses")
    else paste0("scattered ", lead, "small buildings")
  } else {
    paste0(if (open) "open " else "", grain, " ", lead, "detached buildings")
  }
  noun <- gsub("\\s+", " ", trimws(noun))
  paste0(toupper(substr(noun, 1L, 1L)), substr(noun, 2L, nchar(noun)))
}

roman <- function(i) as.character(utils::as.roman(i))

#' Type cards of a classification
#'
#' For every cluster: size, share of the total unit area, medians and the
#' median robust z-score of every profiled character, the most distinctive
#' characters (largest absolute median z), a rule-based name ([type_name()])
#' and a colour. When two clusters would share a name the denser one is marked
#' "(denser)" and the other "(looser)"; more than two get Roman numerals.
#'
#' \deqn{\zeta_{c,f} = \operatorname{median}_{i \in c} \frac{x_{if} - \tilde x_f}{\mathrm{IQR}_f / 1.349}}{zeta = median over the cluster of the robust z-score}
#'
#' The scores are those of [robust_z()], with the same fallback for an IQR at
#' noise level (without the warning).
#'
#' @param values Data frame of characters, one row per unit. Naming reads the
#'   columns \code{bld_area}, \code{bld_height}, \code{bld_shared_walls},
#'   \code{bld_elongation}, \code{nbr_alignment}, \code{cell_coverage} and
#'   \code{bld_squareness} when present.
#' @param labels Cluster labels 1..k (or 0..k-1).
#' @param area Unit areas for the share; equal weights when \code{NULL}.
#' @param profile Columns to profile; default every column of \code{values}.
#' @param top Number of distinctive characters per card.
#' @return An object of class \code{morph_types}: a list with \code{cards}
#'   (data frame: cluster, name, count, share, colour, description),
#'   \code{medians} and \code{zprofile} (matrices, cluster x character) and
#'   \code{distinctive} (list of named vectors).
#' @examples
#' x <- data.frame(bld_area = c(90, 110, 100, 900, 1100, 1000),
#'                 cell_coverage = c(0.40, 0.35, 0.38, 0.30, 0.32, 0.28),
#'                 bld_height = c(6, 7, 6, 8, 8, 9))
#' types <- type_cards(x, c(1, 1, 1, 2, 2, 2))
#' types$cards[, c("cluster", "name", "count")]
#' @export
type_cards <- function(values, labels, area = NULL, profile = NULL, top = 5L) {
  values <- as.data.frame(values)
  labels <- as.integer(labels)
  if (length(labels) != nrow(values)) stop("One label per row of 'values' is needed.", call. = FALSE)
  if (is.null(area)) area <- rep(1, length(labels))
  fields <- if (is.null(profile)) names(values) else intersect(profile, names(values))
  z <- lapply(values[fields], function(v) robust_z0(v)$z)
  total <- sum(area, na.rm = TRUE)
  if (!(total > 0)) total <- 1
  offset <- if (min(labels) == 0L) 1L else 0L
  cl <- sort(unique(labels))
  med <- function(v, mask) {
    v <- v[mask]
    v <- v[is.finite(v)]
    if (length(v)) stats::median(v) else NA_real_
  }
  col_med <- function(key, mask) if (key %in% names(values)) med(values[[key]], mask) else NA_real_
  pal <- type_palette()
  medians <- matrix(NA_real_, length(cl), length(fields), dimnames = list(NULL, fields))
  zprof <- medians
  cards <- vector("list", length(cl))
  dist <- vector("list", length(cl))
  cover <- numeric(length(cl))
  for (t in seq_along(cl)) {
    mask <- labels == cl[t]
    for (f in fields) {
      medians[t, f] <- med(values[[f]], mask)
      zprof[t, f] <- med(z[[f]], mask)
    }
    zp <- zprof[t, ]
    zp <- zp[is.finite(zp)]
    zp <- zp[order(-abs(zp), names(zp))]
    dist[[t]] <- utils::head(zp, top)
    m <- list(area = col_med("bld_area", mask), height = col_med("bld_height", mask),
              shared = col_med("bld_shared_walls", mask), elong = col_med("bld_elongation", mask),
              align = col_med("nbr_alignment", mask), cover = col_med("cell_coverage", mask),
              square = col_med("bld_squareness", mask))
    cover[t] <- m$cover
    share <- sum(area[mask], na.rm = TRUE) / total
    k <- cl[t] + offset
    desc <- sprintf("%d units, %.1f percent of the area", sum(mask), share * 100)
    if (is.finite(m$area)) desc <- paste0(desc, sprintf("; median footprint %.0f m\u00b2", m$area))
    if (is.finite(m$cover)) desc <- paste0(desc, sprintf("; coverage %.2f", m$cover))
    if (is.finite(m$height)) desc <- paste0(desc, sprintf("; height %.0f m", m$height))
    hi <- utils::head(names(dist[[t]])[dist[[t]] > 0], 2L)
    lo <- utils::head(names(dist[[t]])[dist[[t]] < 0], 2L)
    tail <- c(if (length(hi)) paste("high", paste(hi, collapse = " and ")),
              if (length(lo)) paste("low", paste(lo, collapse = " and ")))
    if (length(tail)) desc <- paste0(desc, "; stands out by ", paste(tail, collapse = ", "))
    cards[[t]] <- data.frame(cluster = k, name = type_name(m), count = sum(mask), share = share,
                             colour = pal[(k - 1L) %% length(pal) + 1L], description = paste0(desc, "."),
                             stringsAsFactors = FALSE)
  }
  cards <- do.call(rbind, cards)
  for (nm in unique(cards$name)) {
    idx <- which(cards$name == nm)
    if (length(idx) < 2L) next
    cv <- ifelse(is.finite(cover[idx]), cover[idx], -1)
    idx <- idx[order(-cv, cards$cluster[idx])]
    if (length(idx) == 2L) {
      cards$name[idx] <- paste(nm, c("(denser)", "(looser)"))
    } else {
      cards$name[idx] <- paste(nm, vapply(seq_along(idx), roman, ""))
    }
  }
  rownames(medians) <- rownames(zprof) <- cards$cluster
  names(dist) <- cards$cluster
  structure(list(cards = cards, medians = medians, zprofile = zprof, distinctive = dist),
            class = "morph_types")
}

#' @export
print.morph_types <- function(x, ...) {
  cat(sprintf("<morph_types> %d types\n", nrow(x$cards)))
  for (t in seq_len(nrow(x$cards))) {
    cat(sprintf("  %d  %-45s %5d units  %5.1f%%\n", x$cards$cluster[t], x$cards$name[t],
                x$cards$count[t], 100 * x$cards$share[t]))
  }
  invisible(x)
}
