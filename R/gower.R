#' Gower-centred inner product matrix
#'
#' Convert a dissimilarity matrix \eqn{D} to the McArdle & Anderson (2001)
#' inner-product matrix
#' \eqn{G = (I - 11'/n) A (I - 11'/n)} where \eqn{A = -½ D \odot D}.
#'
#' @param d A `dist` object or a square symmetric dissimilarity matrix.
#' @return A symmetric numeric matrix of class `gower_matrix` with attribute
#'   `ss_total` equal to `sum(diag(G))`.
#' @references
#' McArdle, B. H. and Anderson, M. J. (2001) Fitting multivariate models
#' to community data: a comment on distance-based redundancy analysis.
#' *Ecology* **82**, 290–297.
#' @examples
#' data(sim_nested)
#' D <- resemblance(sqrt(sim_nested$counts), method = "bray", percent = TRUE)
#' G <- gower_matrix(D)
#' dim(G)
#' @export
gower_matrix <- function(d) {
  D <- as_dist_matrix(d)
  n <- nrow(D)
  A <- -0.5 * D * D
  H <- center_hat(n)
  G <- H %*% A %*% H
  G <- (G + t(G)) / 2
  rownames(G) <- colnames(G) <- rownames(D)
  structure(G, class = c("gower_matrix", "matrix"),
            ss_total = sum(diag(G)), n = n)
}

#' Total sum of squares in resemblance space
#'
#' @param d A `dist` object, square matrix, or `gower_matrix`.
#' @return The trace of the Gower-centred matrix.
#' @examples
#' data(sim_nested)
#' D <- resemblance(sqrt(sim_nested$counts), method = "bray", percent = TRUE)
#' ss_total(D)
#' @export
ss_total <- function(d) {
  if (inherits(d, "gower_matrix")) {
    return(attr(d, "ss_total") %||% sum(diag(d)))
  }
  sum(diag(gower_matrix(d)))
}

#' Resemblance (dissimilarity) matrix
#'
#' Compute common ecological dissimilarities without requiring vegan.
#' If `method` is not one of the built-ins and vegan is installed, the
#' call is forwarded to [vegan::vegdist()].
#'
#' @param x A numeric matrix or data frame (samples in rows).
#' @param method Dissimilarity measure. Built-in: `"euclidean"`,
#'   `"manhattan"`, `"bray"`, `"jaccard"`.
#' @param binary Logical; convert `x` to presence/absence first.
#' @param percent Logical; multiply dissimilarities by 100 (PRIMER style).
#' @return An object of class `dist`.
#' @examples
#' data(sim_nested)
#' D <- resemblance(sqrt(sim_nested$counts), method = "bray", percent = TRUE)
#' round(as.matrix(D)[1:4, 1:4], 1)
#' @export
resemblance <- function(x, method = "bray", binary = FALSE, percent = FALSE) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  if (binary) {
    x <- ifelse(x > 0, 1, 0)
  }
  method <- tolower(method)
  d <- switch(
    method,
    euclidean = stats::dist(x, method = "euclidean"),
    manhattan = stats::dist(x, method = "manhattan"),
    bray = bray_dist(x),
    jaccard = jaccard_dist(x),
    {
      if (requireNamespace("vegan", quietly = TRUE)) {
        vegan::vegdist(x, method = method, binary = binary)
      } else {
        stop("Unknown method '", method, "'. Install vegan for extra measures.",
             call. = FALSE)
      }
    }
  )
  if (percent) {
    d <- d * 100
  }
  d
}

#' @keywords internal
bray_dist <- function(x) {
  n <- nrow(x)
  d <- matrix(0, n, n)
  rs <- rowSums(x)
  for (i in seq_len(n - 1L)) {
    for (j in (i + 1L):n) {
      num <- sum(abs(x[i, ] - x[j, ]))
      den <- rs[i] + rs[j]
      d[i, j] <- d[j, i] <- if (den <= 0) 0 else num / den
    }
  }
  rownames(d) <- colnames(d) <- rownames(x)
  stats::as.dist(d)
}

#' @keywords internal
jaccard_dist <- function(x) {
  x01 <- ifelse(x > 0, 1, 0)
  n <- nrow(x01)
  d <- matrix(0, n, n)
  for (i in seq_len(n - 1L)) {
    for (j in (i + 1L):n) {
      a <- sum(x01[i, ] == 1 & x01[j, ] == 1)
      bc <- sum(x01[i, ] + x01[j, ] == 1)
      den <- a + bc
      d[i, j] <- d[j, i] <- if (den <= 0) 0 else 1 - a / den
    }
  }
  rownames(d) <- colnames(d) <- rownames(x)
  stats::as.dist(d)
}

#' Coerce community data or distances to a Gower matrix
#'
#' @param x A `dist`, square matrix, community matrix, or `gower_matrix`.
#' @param method,binary,percent Passed to [resemblance()] when `x` is not
#'   already a dissimilarity.
#' @keywords internal
prepare_gower <- function(x, method = "bray", binary = FALSE, percent = FALSE) {
  if (inherits(x, "gower_matrix")) {
    return(x)
  }
  if (inherits(x, "dist") || (is.matrix(x) && nrow(x) == ncol(x) &&
                              isSymmetric(unname(as.matrix(x))))) {
    return(gower_matrix(x))
  }
  gower_matrix(resemblance(x, method = method, binary = binary,
                           percent = percent))
}
