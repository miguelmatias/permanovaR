#' Canonical analysis of principal coordinates (CAP)
#'
#' Anderson & Willis (2003) CAP: PCO followed by linear discriminant
#' analysis (groups) or canonical correlation (continuous predictors).
#' The number of PCO axes `m` is chosen by leave-one-out allocation
#' success when `m = NULL`. Conventions follow PRIMER: equal group
#' priors and spherical standardization of the within-group covariance.
#'
#' Despite the similar name, [vegan::capscale()] (constrained analysis of
#' principal coordinates) is a form of distance-based RDA, which is
#' available here as [dbrda_fit()]; CAP is the method of Anderson & Willis
#' (2003).
#'
#' @param x A `dist`, square matrix, or data matrix.
#' @param groups Grouping factor for discriminant CAP. Ignored if
#'   `predictors` is supplied.
#' @param predictors Optional numeric matrix / data frame for canonical
#'   correlation CAP.
#' @param m Number of PCO axes. `NULL` selects `m` by LOO success
#'   (discriminant) or maximum canonical correlation.
#' @param mmax Maximum `m` to search.
#' @param permutations Number of permutations for the trace test.
#' @param method_dist,binary,percent Passed to [resemblance()].
#' @param seed Optional seed.
#' @return An object of class `mscap`, including `canonical_cor` (the
#'   canonical correlations \eqn{\delta}) and `trace`, the trace statistic
#'   \eqn{\sum \delta^2} of Anderson & Willis (2003), with its permutation
#'   P-value `p`.
#' @references
#' Anderson, M. J. and Willis, T. J. (2003) Canonical analysis of
#' principal coordinates: a useful method of constrained ordination
#' for ecology. *Ecology* **84**, 511–525.
#' @examples
#' data(sim_nested)
#' D <- resemblance(sqrt(sim_nested$counts), method = "bray", percent = TRUE)
#' fit <- cap(D, groups = sim_nested$meta$Location, permutations = 199,
#'            seed = 1)
#' fit
#' @export
cap <- function(x, groups = NULL, predictors = NULL, m = NULL,
                mmax = 10, permutations = 999,
                method_dist = "bray", binary = FALSE,
                percent = FALSE, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  pc <- pco(x, correction = "none", method_dist = method_dist,
            binary = binary, percent = percent)
  scores <- pc$scores
  if (!ncol(scores)) {
    stop("PCO produced no positive axes.", call. = FALSE)
  }
  if (!is.null(predictors)) {
    cap_ccora(pc, predictors, m = m, mmax = mmax,
              permutations = permutations)
  } else {
    if (is.null(groups)) {
      stop("Supply groups (discriminant CAP) or predictors (CCorA).",
           call. = FALSE)
    }
    cap_lda(pc, groups, m = m, mmax = mmax, permutations = permutations)
  }
}

#' @keywords internal
cap_lda <- function(pc, groups, m, mmax, permutations) {
  groups <- droplevels(as.factor(groups))
  Q <- pc$scores
  n <- nrow(Q)
  g <- nlevels(groups)
  mmax <- min(as.integer(mmax), ncol(Q), n - g)
  if (mmax < 1L) {
    stop("Not enough residual degrees of freedom for CAP.", call. = FALSE)
  }
  if (is.null(m)) {
    loo <- vapply(seq_len(mmax), function(mm) {
      loo_success(Q[, seq_len(mm), drop = FALSE], groups)
    }, numeric(1))
    m <- which.max(loo)
    loo_path <- loo
  } else {
    m <- min(as.integer(m), mmax)
    loo_path <- NULL
  }
  Qm <- Q[, seq_len(m), drop = FALSE]
  Qs <- spherical_standardize(Qm, groups)
  fit <- lda_equal_priors(Qs, groups)
  alloc <- loo_allocate(Qs, groups)
  tr <- cap_trace(Qm, groups)
  p <- perm_cap_trace(Qm, groups, tr, permutations)
  structure(
    list(
      type = "discriminant",
      m = m,
      mmax = mmax,
      loo_path = loo_path,
      scores = Qs %*% fit$scaling,
      pco_scores = Qm,
      groups = groups,
      allocation = list(correct = mean(alloc == groups),
                        predicted = alloc),
      confusion = table(Observed = groups, Predicted = alloc),
      canonical_cor = sqrt(squared_cancor_groups(Qm, groups)),
      trace = tr,
      p = p,
      eigenvalues = fit$svd^2,
      call = match.call()
    ),
    class = "mscap"
  )
}

#' @keywords internal
cap_ccora <- function(pc, predictors, m, mmax, permutations) {
  Y <- scale(as.matrix(predictors), center = TRUE, scale = TRUE)
  Q <- pc$scores
  n <- nrow(Q)
  mmax <- min(as.integer(mmax), ncol(Q), ncol(Y), n - 2L)
  if (mmax < 1L) stop("Not enough dimensions for canonical CAP.", call. = FALSE)
  if (is.null(m)) {
    cors <- vapply(seq_len(mmax), function(mm) {
      cancor_first(Q[, seq_len(mm), drop = FALSE], Y)
    }, numeric(1))
    m <- which.max(cors)
    loo_path <- cors
  } else {
    m <- min(as.integer(m), mmax)
    loo_path <- NULL
  }
  Qm <- Q[, seq_len(m), drop = FALSE]
  cc <- stats::cancor(Qm, Y)
  tr <- sum(cc$cor^2)
  p <- perm_ccor_trace(Qm, Y, tr, permutations)
  structure(
    list(
      type = "ccora",
      m = m,
      mmax = mmax,
      loo_path = loo_path,
      scores = Qm %*% cc$xcoef[, 1:min(2, ncol(cc$xcoef)), drop = FALSE],
      canonical_cor = cc$cor,
      trace = tr,
      p = p,
      call = match.call()
    ),
    class = "mscap"
  )
}

#' Spherical standardization to a common within-group covariance
#' @keywords internal
spherical_standardize <- function(Q, groups) {
  W <- within_scatter(Q, groups)
  eg <- eigen((W + t(W)) / 2, symmetric = TRUE)
  vals <- pmax(eg$values, .Machine$double.eps)
  Winvsqrt <- eg$vectors %*% diag(1 / sqrt(vals), length(vals), length(vals)) %*%
    t(eg$vectors)
  scale(Q, center = TRUE, scale = FALSE) %*% Winvsqrt
}

#' @keywords internal
within_scatter <- function(Q, groups) {
  Q <- as.matrix(Q)
  W <- matrix(0, ncol(Q), ncol(Q))
  for (g in levels(groups)) {
    X <- Q[groups == g, , drop = FALSE]
    if (nrow(X) < 2L) next
    Xc <- scale(X, center = TRUE, scale = FALSE)
    W <- W + crossprod(Xc)
  }
  W
}

#' LDA with equal priors (PRIMER convention)
#' @keywords internal
lda_equal_priors <- function(Q, groups) {
  Q <- as.matrix(Q)
  g <- nlevels(groups)
  means <- rowsum(Q, groups) / as.numeric(table(groups))
  grand <- colMeans(Q)
  B <- crossprod(scale(means, center = grand, scale = FALSE) *
                   sqrt(as.numeric(table(groups))))
  W <- within_scatter(Q, groups)
  # solve W^{-1} B
  eg <- try(eigen(solve(W, B), symmetric = FALSE), silent = TRUE)
  if (inherits(eg, "try-error")) {
    eg <- eigen(MASS_ginv(W) %*% B)
  }
  keep <- Re(eg$values) > 1e-10
  scaling <- Re(eg$vectors[, keep, drop = FALSE])
  svd <- sqrt(pmax(Re(eg$values[keep]), 0))
  list(scaling = scaling, svd = svd, means = means)
}

#' @keywords internal
MASS_ginv <- function(A, tol = sqrt(.Machine$double.eps)) {
  sv <- svd(A)
  pos <- sv$d > max(tol * sv$d[1], 0)
  if (!any(pos)) {
    return(matrix(0, ncol(A), nrow(A)))
  }
  sv$v[, pos, drop = FALSE] %*% diag(1 / sv$d[pos], sum(pos)) %*%
    t(sv$u[, pos, drop = FALSE])
}

#' @keywords internal
loo_allocate <- function(Q, groups) {
  n <- nrow(Q)
  pred <- rep(NA_character_, n)
  levs <- levels(groups)
  for (i in seq_len(n)) {
    pred[i] <- as.character(lda_predict(Q[-i, , drop = FALSE], groups[-i],
                                        Q[i, , drop = FALSE], levs))
  }
  factor(pred, levels = levs)
}

#' @keywords internal
loo_success <- function(Q, groups) {
  mean(loo_allocate(Q, groups) == groups)
}

#' @keywords internal
lda_predict <- function(Qtrain, gtrain, qnew, levs) {
  gtrain <- droplevels(as.factor(gtrain))
  if (nlevels(gtrain) < 2L) {
    return(gtrain[1])
  }
  means <- rowsum(Qtrain, gtrain) / as.numeric(table(gtrain))
  W <- within_scatter(Qtrain, gtrain)
  Winv <- try(solve(W), silent = TRUE)
  if (inherits(Winv, "try-error")) Winv <- MASS_ginv(W)
  # equal priors: assign to nearest mean in the Mahalanobis metric
  d <- apply(means, 1, function(mu) {
    v <- as.numeric(qnew) - mu
    as.numeric(t(v) %*% Winv %*% v)
  })
  names(d) <- rownames(means)
  names(d)[which.min(d)]
}

#' CAP trace statistic
#'
#' The sum of the squared canonical correlations between the first `m`
#' PCO axes and the group indicators, \eqn{\sum \delta^2 =
#' \mathrm{tr}(\mathbf{U}'\mathbf{H}\mathbf{U})}, where \eqn{\mathbf{U}} is an
#' orthonormal basis of the centred axes and \eqn{\mathbf{H}} the
#' projection onto the groups (Anderson & Willis 2003). It is invariant
#' to linear transformations of the axes, so it is the same for raw or
#' spherically standardised scores, and it lies between 0 and
#' `min(m, g - 1)`.
#'
#' Up to version 0.1.3 this was the Hotelling-Lawley trace
#' \eqn{\mathrm{tr}(\mathbf{W}^{-1}\mathbf{B}) = \sum \delta^2/(1-\delta^2)}.
#' @keywords internal
cap_trace <- function(Q, groups) {
  cap_trace_u(cap_basis(Q), groups)
}

#' @keywords internal
cap_basis <- function(Q) {
  Qc <- scale(as.matrix(Q), center = TRUE, scale = FALSE)
  q <- qr(Qc, tol = 1e-10)
  qr.Q(q)[, seq_len(q$rank), drop = FALSE]
}

#' @keywords internal
cap_trace_u <- function(U, groups) {
  ng <- as.numeric(table(groups))
  means <- rowsum(U, groups) / ng
  sum(ng * means^2)
}

#' @keywords internal
squared_cancor_groups <- function(Q, groups) {
  U <- cap_basis(Q)
  means <- rowsum(U, groups) / as.numeric(table(groups))
  M <- means * sqrt(as.numeric(table(groups)))
  d <- svd(M, nu = 0, nv = 0)$d^2
  d[seq_len(min(length(d), nlevels(droplevels(as.factor(groups))) - 1L,
                ncol(U)))]
}

#' @keywords internal
between_scatter <- function(Q, groups) {
  means <- rowsum(Q, groups) / as.numeric(table(groups))
  grand <- colMeans(Q)
  Mc <- scale(means, center = grand, scale = FALSE)
  crossprod(Mc * sqrt(as.numeric(table(groups))))
}

#' @keywords internal
perm_cap_trace <- function(Q, groups, tr, nperm) {
  if (nperm < 1L) return(NA_real_)
  U <- cap_basis(Q)
  n_ge <- 0
  for (b in seq_len(nperm)) {
    gp <- groups[sample.int(length(groups))]
    if (cap_trace_u(U, gp) >= tr - 1e-10) n_ge <- n_ge + 1
  }
  (n_ge + 1) / (nperm + 1)
}

#' @keywords internal
cancor_first <- function(X, Y) {
  cc <- try(stats::cancor(X, Y), silent = TRUE)
  if (inherits(cc, "try-error") || !length(cc$cor)) return(0)
  cc$cor[1]
}

#' @keywords internal
perm_ccor_trace <- function(X, Y, tr, nperm) {
  if (nperm < 1L) return(NA_real_)
  n_ge <- 0
  n <- nrow(Y)
  for (b in seq_len(nperm)) {
    Yp <- Y[sample.int(n), , drop = FALSE]
    cc <- try(stats::cancor(X, Yp), silent = TRUE)
    trp <- if (inherits(cc, "try-error")) 0 else sum(cc$cor^2)
    if (trp >= tr) n_ge <- n_ge + 1
  }
  (n_ge + 1) / (nperm + 1)
}

#' @export
plot.mscap <- function(x, choices = c(1, 2), ...) {
  sc <- x$scores
  if (is.null(sc) || ncol(sc) < 1L) {
    stop("No CAP scores to plot.", call. = FALSE)
  }
  if (ncol(sc) == 1L) {
    graphics::boxplot(sc[, 1] ~ x$groups, ylab = "CAP1", ...)
    return(invisible(x))
  }
  col <- if (!is.null(x$groups)) as.integer(x$groups) else "black"
  graphics::plot(sc[, choices], col = col, pch = 19, asp = 1,
                 xlab = paste0("CAP", choices[1]),
                 ylab = paste0("CAP", choices[2]), ...)
  if (!is.null(x$groups)) {
    graphics::legend("topright", legend = levels(x$groups),
                     col = seq_along(levels(x$groups)), pch = 19, bty = "n")
  }
  invisible(x)
}
