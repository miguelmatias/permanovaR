#' Principal coordinates analysis
#'
#' Eigen-decomposition of the Gower-centred resemblance matrix.
#' Euclidean distances recover centred PCA.
#'
#' @param x A `dist`, square matrix, Gower matrix, or data matrix.
#' @param correction Correction for negative eigenvalues: `"none"`,
#'   `"lingoes"`, `"cailliez"`, or `"keep"` (retain imaginary axes).
#' @param method_dist,binary,percent Passed to [resemblance()] when
#'   `x` is a data matrix.
#' @param k Optional number of axes to retain.
#' @return An object of class `mspco`.
#' @examples
#' data(sim_nested)
#' D <- resemblance(sqrt(sim_nested$counts), method = "bray", percent = TRUE)
#' ord <- pco(D, k = 2)
#' ord
#' plot(ord, col = sim_nested$meta$Location)
#' @export
pco <- function(x, correction = c("none", "lingoes", "cailliez", "keep"),
                method_dist = "bray", binary = FALSE, percent = FALSE,
                k = NULL) {
  correction <- match.arg(correction)
  if (inherits(x, "dist") || (is.matrix(x) && nrow(x) == ncol(x) &&
                              isSymmetric(unname(as.matrix(x))))) {
    D <- as_dist_matrix(x)
  } else if (inherits(x, "gower_matrix")) {
    D <- NULL
    G <- x
  } else {
    D <- as.matrix(resemblance(x, method = method_dist, binary = binary,
                               percent = percent))
  }
  if (correction == "lingoes" && !is.null(D)) {
    D <- lingoes_correct(D)
  } else if (correction == "cailliez" && !is.null(D)) {
    D <- cailliez_correct(D)
  }
  if (!exists("G", inherits = FALSE) || correction %in% c("lingoes", "cailliez")) {
    G <- gower_matrix(D)
  }
  eg <- eigen((G + t(G)) / 2, symmetric = TRUE)
  values <- eg$values
  pos <- values > max(abs(values)) * 1e-12
  neg <- values < -max(abs(values)) * 1e-12
  if (correction == "keep") {
    keep <- pos | neg
  } else {
    keep <- pos
  }
  values_k <- values[keep]
  vec <- eg$vectors[, keep, drop = FALSE]
  if (!is.null(k)) {
    k <- min(as.integer(k), ncol(vec))
    values_k <- values_k[seq_len(k)]
    vec <- vec[, seq_len(k), drop = FALSE]
  }
  scores <- sweep(vec, 2, sqrt(abs(values_k)), `*`)
  colnames(scores) <- paste0("PCO", seq_len(ncol(scores)))
  rownames(scores) <- rownames(G)
  structure(
    list(
      eigenvalues = values,
      values_kept = values_k,
      scores = scores,
      G = G,
      correction = correction,
      negative = any(neg),
      call = match.call()
    ),
    class = "mspco"
  )
}

#' @keywords internal
lingoes_correct <- function(D) {
  # D'^2 = D^2 + 2 c, c = -min(eigen(G)) for the original G
  G <- gower_matrix(D)
  eg <- eigen((G + t(G)) / 2, symmetric = TRUE)$values
  c <- -min(eg)
  if (c < 0) c <- 0
  sqrt(pmax(D * D + 2 * c, 0))
}

#' @keywords internal
cailliez_correct <- function(D) {
  # smallest c such that D + c is Euclidean
  n <- nrow(D)
  P <- center_hat(n)
  # Cailliez constant from the 2n matrix
  S1 <- -0.5 * P %*% (D * D) %*% P
  S2 <- -P %*% D %*% P
  upper <- cbind(matrix(0, n, n), 2 * S1)
  lower <- cbind(-diag(n), -4 * S2)
  M <- rbind(upper, lower)
  ev <- eigen(M, only.values = TRUE)$values
  c <- max(Re(ev))
  if (c < 0) c <- 0
  D + c
}

#' @export
plot.mspco <- function(x, choices = c(1, 2), col = "black", pch = 19,
                       xlab = NULL, ylab = NULL, ...) {
  sc <- x$scores
  if (ncol(sc) < 2L) stop("Need at least 2 PCO axes to plot.", call. = FALSE)
  eig <- x$values_kept
  pct <- 100 * eig / sum(abs(x$eigenvalues))
  xlab <- xlab %||% sprintf("PCO%d (%.1f%%)", choices[1], pct[choices[1]])
  ylab <- ylab %||% sprintf("PCO%d (%.1f%%)", choices[2], pct[choices[2]])
  graphics::plot(sc[, choices], xlab = xlab, ylab = ylab, col = col,
                 pch = pch, asp = 1, ...)
  invisible(x)
}
