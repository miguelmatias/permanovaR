#' Distance-based redundancy analysis
#'
#' Eigen-analysis of the fitted Gower cloud from a DISTLM (or any
#' linear predictor matrix). This is the constrained ordination that
#' belongs with [distlm()]; it is not Anderson–Willis CAP.
#'
#' @param x A [distlm()] fit, or a `dist` / data matrix.
#' @param data Predictor data (required when `x` is not a DISTLM fit).
#' @param formula Predictor formula when `x` is not a DISTLM fit.
#' @param method_dist,binary,percent Passed to [resemblance()].
#' @return An object of class `msdbrda`.
#' @examples
#' data(sim_nested)
#' D <- resemblance(sqrt(sim_nested$counts), method = "bray", percent = TRUE)
#' set.seed(1)
#' env <- data.frame(depth = rnorm(80), temp = rnorm(80))
#' dbrda_fit(distlm(D, env, permutations = 0))
#' @export
dbrda_fit <- function(x, data = NULL, formula = NULL,
                      method_dist = "bray", binary = FALSE,
                      percent = FALSE) {
  if (inherits(x, "msdistlm")) {
    G <- x$G
    X <- x$X
  } else {
    G <- prepare_gower(x, method = method_dist, binary = binary,
                       percent = percent)
    if (is.null(data) || is.null(formula)) {
      stop("Supply data and formula, or a distlm() fit.", call. = FALSE)
    }
    X <- stats::model.matrix(formula, as.data.frame(data))
  }
  fit <- qr_hat_ss(G, X)
  Q <- fit$Q
  Gfit <- fitted_g(G, Q)
  eg <- eigen((Gfit + t(Gfit)) / 2, symmetric = TRUE)
  keep <- eg$values > max(abs(eg$values), 0) * 1e-10
  values <- eg$values[keep]
  vec <- eg$vectors[, keep, drop = FALSE]
  scores <- sweep(vec, 2, sqrt(pmax(values, 0)), `*`)
  colnames(scores) <- paste0("dbRDA", seq_len(ncol(scores)))
  rownames(scores) <- rownames(G)
  # predictor biplot: correlations of centred X with scores
  # drop the intercept (and any other constant column) by value, not by
  # name: distlm() fits carry an unnamed intercept column
  nonconst <- apply(X, 2, function(v) diff(range(v)) > 0)
  Xc <- scale(X[, nonconst, drop = FALSE], center = TRUE, scale = FALSE)
  biplot <- if (ncol(Xc) && ncol(scores)) {
    stats::cor(Xc, scores)
  } else {
    matrix(0, 0, ncol(scores))
  }
  structure(
    list(
      eigenvalues = values,
      scores = scores,
      biplot = biplot,
      G = G,
      Gfitted = Gfit,
      X = X,
      ss_fitted = fit$ss,
      ss_total = sum(diag(G)),
      call = match.call()
    ),
    class = "msdbrda"
  )
}

#' @export
plot.msdbrda <- function(x, choices = c(1, 2), scaling = 1, ...) {
  sc <- x$scores
  if (ncol(sc) < 2L) stop("Need at least 2 dbRDA axes to plot.", call. = FALSE)
  graphics::plot(sc[, choices], xlab = paste0("dbRDA", choices[1]),
                 ylab = paste0("dbRDA", choices[2]), pch = 19, asp = 1, ...)
  if (!is.null(x$biplot) && nrow(x$biplot)) {
    bp <- x$biplot[, choices, drop = FALSE]
    mul <- 0.8 * max(abs(sc[, choices])) / max(abs(bp))
    graphics::arrows(0, 0, bp[, 1] * mul, bp[, 2] * mul, length = 0.08,
                     col = "darkred")
    graphics::text(bp[, 1] * mul, bp[, 2] * mul, labels = rownames(bp),
                   col = "darkred", pos = 3, cex = 0.8)
  }
  invisible(x)
}
