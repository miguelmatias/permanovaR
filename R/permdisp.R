#' Homogeneity of multivariate dispersions (PERMDISP)
#'
#' Anderson (2006) distance-based test: PCO of the resemblance matrix,
#' distances to group centroids or spatial medians, then ANOVA /
#' permutation of those distances.
#'
#' @param x A `dist`, square matrix, or data matrix.
#' @param groups Grouping factor.
#' @param type `"centroid"` or `"median"` (spatial median).
#' @param permutations Number of permutations. The overall F permutes the
#'   least-squares residuals of the distances (Anderson 2006, as in
#'   `vegan::permutest.betadisper()`); pairwise t-tests permute the
#'   distances of the two groups.
#' @param pairwise Logical; add pairwise t-tests of mean distances.
#' @param method_dist,binary,percent Passed to [resemblance()].
#' @param seed Optional seed.
#' @return An object of class `mspermdisp`.
#' @references
#' Anderson, M. J. (2006) Distance-based tests for homogeneity of
#' multivariate dispersions. *Biometrics* **62**, 245–253.
#' @examples
#' data(sim_nested)
#' D <- resemblance(sqrt(sim_nested$counts), method = "bray", percent = TRUE)
#' permdisp(D, sim_nested$meta$Location, permutations = 199, seed = 1)
#' @export
permdisp <- function(x, groups, type = c("centroid", "median"),
                     permutations = 999, pairwise = FALSE,
                     method_dist = "bray", binary = FALSE,
                     percent = FALSE, seed = NULL) {
  type <- match.arg(type)
  if (!is.null(seed)) set.seed(seed)
  groups <- droplevels(as.factor(groups))
  pc <- pco(x, correction = "keep", method_dist = method_dist,
            binary = binary, percent = percent)
  scores <- pc$scores
  vals <- pc$values_kept
  real <- vals >= 0
  imag <- vals < 0
  z <- distance_to_centre(scores, groups, type = type, real = real,
                          imag = imag)
  fit <- stats::lm(z ~ groups)
  aov_tab <- as.data.frame(stats::anova(fit))
  Fobs <- aov_tab$`F value`[1]
  nperm <- as.integer(permutations)
  Fp <- if (nperm > 0) {
    perms <- t(replicate(nperm, sample.int(length(z))))
    permdisp_fperm(z, groups, perms)
  } else {
    numeric()
  }
  p <- if (nperm > 0 && !is.na(Fobs)) {
    permdisp_p(Fp, Fobs)
  } else {
    aov_tab$`Pr(>F)`[1]
  }
  mean_d <- tapply(z, groups, mean)
  pair_tab <- if (isTRUE(pairwise)) {
    pairwise_disp(z, groups, permutations = nperm)
  } else {
    NULL
  }
  aov_out <- data.frame(
    df = aov_tab$Df,
    SS = aov_tab$`Sum Sq`,
    MS = aov_tab$`Mean Sq`,
    F = aov_tab$`F value`,
    P = c(p, NA_real_),
    row.names = c("Groups", "Residual")
  )
  structure(
    list(
      aov = aov_out,
      distances = z,
      mean_distance = mean_d,
      groups = groups,
      scores = scores,
      centroid_type = type,
      permutations = nperm,
      pairwise = pair_tab,
      Fperm = Fp,
      call = match.call()
    ),
    class = "mspermdisp"
  )
}

#' Permutation F values for PERMDISP
#'
#' Anderson (2006): permute the least-squares residuals of the distances
#' to centroid (distance minus its group mean) and refit the one-way
#' ANOVA. The group means are *not* added back, so every permutation is
#' a draw under H0. Same scheme as `vegan::permutest.betadisper()`.
#'
#' @param z Distances to group centres.
#' @param groups Grouping factor.
#' @param perms Integer matrix, one permutation of `seq_along(z)` per row.
#' @keywords internal
permdisp_fperm <- function(z, groups, perms) {
  qr_g <- qr(stats::model.matrix(~ groups))
  p <- qr_g$rank
  rdf <- length(z) - p
  resid <- qr.resid(qr_g, z)
  apply(perms, 1L, function(take) {
    r_p <- resid[take]
    f <- qr.fitted(qr_g, r_p)
    mss <- sum((f - mean(f))^2)
    rss <- sum(qr.resid(qr_g, r_p)^2)
    (mss / (p - 1)) / (rss / rdf)
  })
}

#' Permutation P for PERMDISP, (n_ge + 1) / (nperm + 1)
#' @keywords internal
permdisp_p <- function(Fp, Fobs) {
  eps <- sqrt(.Machine$double.eps)
  (sum(Fp >= Fobs - eps, na.rm = TRUE) + 1) / (length(Fp) + 1)
}

#' @keywords internal
distance_to_centre <- function(scores, groups, type, real, imag) {
  n <- nrow(scores)
  z <- numeric(n)
  for (g in levels(groups)) {
    idx <- which(groups == g)
    X <- scores[idx, , drop = FALSE]
    ctr <- if (identical(type, "median") && ncol(X) >= 1L && nrow(X) >= 2L) {
      spatial_median(X)
    } else {
      colMeans(X)
    }
    d2_pos <- if (any(real)) {
      rowSums(sweep(X[, real, drop = FALSE], 2, ctr[real], `-`)^2)
    } else {
      rep(0, length(idx))
    }
    d2_neg <- if (any(imag)) {
      rowSums(sweep(X[, imag, drop = FALSE], 2, ctr[imag], `-`)^2)
    } else {
      rep(0, length(idx))
    }
    d2 <- d2_pos - d2_neg
    z[idx] <- ifelse(d2 < 0, 0, sqrt(d2))
  }
  z
}

#' Geometric spatial median (Weiszfeld)
#' @keywords internal
spatial_median <- function(X, maxit = 200, tol = 1e-8) {
  mu <- colMeans(X)
  for (i in seq_len(maxit)) {
    d <- sqrt(rowSums(sweep(X, 2, mu, `-`)^2))
    d[d < 1e-12] <- 1e-12
    w <- 1 / d
    mu_new <- colSums(X * w) / sum(w)
    if (max(abs(mu_new - mu)) < tol) {
      return(mu_new)
    }
    mu <- mu_new
  }
  mu
}

#' @keywords internal
pairwise_disp <- function(z, groups, permutations) {
  levs <- levels(groups)
  pairs <- utils::combn(levs, 2, simplify = FALSE)
  rows <- lapply(pairs, function(pr) {
    keep <- groups %in% pr
    zg <- z[keep]
    gg <- droplevels(groups[keep])
    tt <- stats::t.test(zg ~ gg, var.equal = TRUE)
    t_obs <- unname(tt$statistic)
    p_par <- tt$p.value
    p_perm <- if (permutations > 0) {
      n1 <- sum(gg == pr[1])
      n <- length(zg)
      tp <- replicate(permutations, {
        perm <- sample(zg)
        stats::t.test(perm[seq_len(n1)], perm[(n1 + 1):n],
                      var.equal = TRUE)$statistic
      })
      (sum(abs(tp) >= abs(t_obs), na.rm = TRUE) + 1) / (permutations + 1)
    } else {
      NA_real_
    }
    data.frame(
      Groups = paste(pr, collapse = " vs "),
      t = t_obs,
      P = p_perm,
      P_param = p_par,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' @export
plot.mspermdisp <- function(x, choices = c(1, 2), ...) {
  sc <- x$scores
  if (ncol(sc) < 2L) stop("Need at least 2 axes to plot.", call. = FALSE)
  col <- as.integer(x$groups)
  graphics::plot(sc[, choices], col = col, pch = 19, asp = 1,
                 xlab = paste0("PCO", choices[1]),
                 ylab = paste0("PCO", choices[2]), ...)
  graphics::legend("topright", legend = levels(x$groups),
                   col = seq_along(levels(x$groups)), pch = 19, bty = "n")
  invisible(x)
}
