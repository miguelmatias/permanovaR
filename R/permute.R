#' Permute a Gower matrix
#'
#' @keywords internal
permute_g <- function(G, perm) {
  G[perm, perm, drop = FALSE]
}

#' Residualise G under a projection Q (reduced or full model)
#'
#' @keywords internal
residualise_g <- function(G, Q) {
  if (is.null(Q) || !ncol(Q)) {
    return(G)
  }
  H <- tcrossprod(Q)
  I <- diag(nrow(G))
  R <- I - H
  Gres <- R %*% G %*% R
  (Gres + t(Gres)) / 2
}

#' Fitted G under a projection
#' @keywords internal
fitted_g <- function(G, Q) {
  if (is.null(Q) || !ncol(Q)) {
    return(matrix(0, nrow(G), ncol(G)))
  }
  H <- tcrossprod(Q)
  Gfit <- H %*% G %*% H
  (Gfit + t(Gfit)) / 2
}

#' Identify exchangeable units for a term
#'
#' Anderson & ter Braak (2003): the denominator mean square names the
#' exchangeable units. Residual MS -> individual samples; a nested or
#' interaction MS -> those blocks, with replicates kept together.
#'
#' @keywords internal
permutable_units <- function(term, f_info, design, mat, restricted = TRUE) {
  n <- mat$n
  if (!restricted) {
    return(list(id = factor(seq_len(n)), free = TRUE))
  }
  info <- f_info[[term]]
  den <- info$denominator
  if (isTRUE(info$quasi) || is.null(den) || is.na(den) ||
      identical(den, "Residual")) {
    return(list(id = factor(seq_len(n)), free = TRUE))
  }
  if (!den %in% names(mat$term_groups)) {
    return(list(id = factor(seq_len(n)), free = TRUE))
  }
  list(id = mat$term_groups[[den]], free = FALSE)
}

#' One permutation vector that respects units
#'
#' Units (e.g. sites) are shuffled as blocks. Observations inside a
#' unit stay together and in their original internal order. When units
#' differ in size, a unit is exchanged only with units of the same size,
#' so that every permutation is a true rearrangement of the samples
#' (no sample is repeated or dropped).
#'
#' @keywords internal
shuffle_units <- function(unit_id, within = NULL) {
  unit_id <- droplevels(as.factor(unit_id))
  n <- length(unit_id)
  if (!is.null(within)) {
    within <- droplevels(as.factor(within))
    if (nlevels(within) > 1L) {
      perm <- seq_len(n)
      for (w in levels(within)) {
        idx <- which(within == w)
        sub <- shuffle_units(unit_id[idx], within = NULL)
        perm[idx] <- idx[sub]
      }
      return(perm)
    }
  }
  if (nlevels(unit_id) == n) {
    return(sample.int(n))
  }
  units <- levels(unit_id)
  sizes <- as.integer(table(unit_id)[units])
  shuffled <- units
  for (s in unique(sizes)) {
    same <- which(sizes == s)
    if (length(same) > 1L) shuffled[same] <- units[same][sample.int(length(same))]
  }
  perm <- integer(n)
  for (i in seq_along(units)) {
    perm[unit_id == shuffled[i]] <- which(unit_id == units[i])
  }
  perm
}

#' Do all units have the same number of samples?
#' @keywords internal
equal_unit_sizes <- function(unit_id) {
  length(unique(as.integer(table(droplevels(as.factor(unit_id)))))) == 1L
}

#' Nesting parents that exact (raw-data) permutations must stay inside
#'
#' Used only for the exact test (`method = "raw"`). The reduced-model
#' default residualises those parents instead of restricting inside
#' them (Anderson & ter Braak 2003, recommendation (c)).
#'
#' @keywords internal
permutation_stratum <- function(term, design, mat) {
  tm <- design$terms[[term]]
  src <- tm$source_factor
  if (is.null(src) || is.na(src) || !src %in% names(design$specs)) {
    return(NULL)
  }
  par <- design$specs[[src]]$nested_in
  if (is.null(par) || !length(par)) {
    return(NULL)
  }
  interaction_id(mat$data, par)
}

#' Compare a permutation F to the observed value
#' @keywords internal
f_ge_obs <- function(fperm, obs, tol = 1e-8) {
  if (is.na(obs)) {
    return(rep(FALSE, length(fperm)))
  }
  !is.na(fperm) & fperm >= obs - tol * pmax(1, abs(obs))
}

#' All block-permutation vectors for a small unit factor
#' @keywords internal
all_unit_perms <- function(unit_id) {
  unit_id <- droplevels(as.factor(unit_id))
  units <- levels(unit_id)
  n_u <- length(units)
  idx <- lapply(units, function(u) which(unit_id == u))
  ords <- permute_integers(n_u)
  n <- length(unit_id)
  lapply(ords, function(ord) {
    perm <- integer(n)
    for (i in seq_len(n_u)) {
      perm[idx[[i]]] <- idx[[ord[i]]]
    }
    perm
  })
}

#' All permutations of 1:n
#' @keywords internal
permute_integers <- function(n) {
  n <- as.integer(n)
  if (n < 1L) {
    return(list(integer()))
  }
  if (n == 1L) {
    return(list(1L))
  }
  out <- vector("list", factorial(n))
  k <- 0L
  rec <- function(prefix, left) {
    if (!length(left)) {
      k <<- k + 1L
      out[[k]] <<- prefix
    } else {
      for (i in seq_along(left)) {
        rec(c(prefix, left[i]), left[-i])
      }
    }
  }
  rec(integer(), seq_len(n))
  out
}

#' Reduced-model basis for a term (Freedman & Lane permutation)
#'
#' Returns an orthonormal basis of the reduced model used to test `term`
#' by permutation of residuals. Its fitted values are kept fixed and its
#' residuals are permuted.
#'
#' The reduced model is built from the model columns (intercept and the
#' coded columns of each term, as used by [partition_ss()]), never from
#' the terms' partial projections: in unbalanced designs those neither
#' span the reduced model nor are mutually orthogonal.
#'
#' Which terms it contains:
#'
#' * Every term except the tested one, so that the effects of all other
#'   terms are removed before permuting. For Type III sums of squares
#'   this is the usual reduced model.
#' * When the denominator is a nested or interaction term (restricted
#'   permutation of its levels as whole units), the denominator and every
#'   term that contains the tested term are left out as well. Whole units
#'   of the denominator are exchanged, so the variation among and within
#'   them must stay in the permuted residuals: fitting it would remove
#'   the very variation the units carry and make nested tests too liberal
#'   (Anderson & ter Braak 2003). Any other term in a quasi-*F*
#'   denominator is also left out.
#'
#' Finally the basis is made orthogonal to the projections the pseudo-*F*
#' is built from (the tested term and its denominator terms). For Type
#' III this changes nothing. For Types I and II it removes from the
#' reduced model the part of the tested term that the sequential or
#' hierarchical SS assign to it, so the reduced model is exactly the
#' full model minus the tested direction, which is the null hypothesis
#' of those sums of squares. It also guarantees that the reduced-model
#' fit has no component in any projection used by [evaluate_f()], so
#' adding the fit back to the permuted residuals without cross terms
#' (`fitted + permuted residuals` in G space) gives exactly the same
#' pseudo-*F* as permuting the residuals of the raw data.
#'
#' @param term Tested term.
#' @param part Output of [partition_ss()].
#' @param design A `permanova_design`.
#' @param info The tested term's entry of [construct_pseudo_f()].
#' @param restricted_units Logical; are levels of the denominator
#'   permuted as whole units?
#' @keywords internal
reduced_Q <- function(term, part, design, info, restricted_units = FALSE) {
  n <- nrow(part$Q_full)
  den_terms <- setdiff(names(info$den_terms), "Residual")
  drop <- c(term, den_terms)
  if (isTRUE(restricted_units)) {
    drop <- c(drop, containing_terms(term, design))
  }
  keep <- setdiff(part$terms, drop)
  X <- cbind(intercept_matrix(n), cbind_terms(part$X_list, keep))
  q <- qr(X, tol = 1e-10)
  Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  stat_Q <- c(list(part$Q[[term]]), part$Q[den_terms])
  stat_Q <- stat_Q[vapply(stat_Q, function(x) !is.null(x) && ncol(x) > 0,
                          logical(1))]
  if (length(stat_Q)) {
    Q <- orthogonalize_to(Q, do.call(cbind, stat_Q))
  }
  Q
}

#' Null-model pieces for permuting one term
#'
#' The exchangeable units, the residual and fitted parts of G under the
#' null model of the chosen `method`, and (for `method = "raw"`) the
#' strata that permutations stay inside.
#'
#' @keywords internal
term_null_setup <- function(term, G, part, f_info, design, mat,
                            method = c("reduced", "raw", "full"),
                            restricted = TRUE) {
  method <- match.arg(method)
  units <- permutable_units(term, f_info, design, mat, restricted = restricted)
  Qred <- switch(
    method,
    raw = matrix(0, nrow(G), 0),
    reduced = reduced_Q(term, part, design, f_info[[term]],
                        restricted_units = !isTRUE(units$free)),
    full = part$Q_full
  )
  G_use <- if (method == "raw") G else residualise_g(G, Qred)
  # Reduced model (Freedman & Lane): permuted residuals are added back
  # to the reduced-model fit. Full model (ter Braak 1992): the statistic
  # is computed from the permuted full-model residuals alone. Adding the
  # full-model fit back would put the tested effect into every
  # permutation, giving P = 1.
  G_fit <- if (method == "reduced") {
    fitted_g(G, Qred)
  } else {
    matrix(0, nrow(G), ncol(G))
  }
  # Exact test restricts inside parents. Residual methods already
  # removed those parents, so extra restriction collapses the F
  # landscape (81 unique Site F instead of PRIMER's ~9800).
  stratum <- if (method == "raw") {
    permutation_stratum(term, design, mat)
  } else {
    NULL
  }
  list(units = units, G_use = G_use, G_fit = G_fit, stratum = stratum,
       Q_reduced = Qred)
}

#' Pseudo-F of one term after applying one permutation
#' @keywords internal
permuted_f <- function(setup, perm, part, f_info, term) {
  evaluate_f(permute_g(setup$G_use, perm) + setup$G_fit, part, f_info[term])
}

#' Permutation p-values for every term
#'
#' @keywords internal
permute_terms <- function(G, part, f_info, design, mat,
                          permutations = 999,
                          method = c("reduced", "raw", "full"),
                          restricted = TRUE,
                          seed = NULL) {
  method <- match.arg(method)
  if (!is.null(seed)) {
    set.seed(seed)
  }
  nperm <- as.integer(permutations)
  Fobs <- vapply(f_info, `[[`, numeric(1), "F")
  terms <- names(f_info)
  p <- named_zeros(terms)
  n_ge <- named_zeros(terms)
  unique_perms <- setNames(integer(length(terms)), terms)
  Fperm <- matrix(NA_real_, nperm, length(terms), dimnames = list(NULL, terms))

  if (nperm < 1L) {
    return(list(p = setNames(rep(NA_real_, length(terms)), terms),
                unique = unique_perms, Fperm = Fperm, Fobs = Fobs,
                n_ge = n_ge))
  }

  for (tm in terms) {
    setup <- term_null_setup(tm, G, part, f_info, design, mat,
                             method = method, restricted = restricted)
    units <- setup$units
    stratum <- setup$stratum
    n_u <- if (isTRUE(units$free)) nrow(G) else nlevels(droplevels(as.factor(units$id)))
    if (!isTRUE(units$free) && !equal_unit_sizes(units$id)) {
      warning("Term '", tm, "': the units being permuted (levels of '",
              f_info[[tm]]$denominator, "') differ in size, so each unit is ",
              "exchanged only with units of the same size.", call. = FALSE)
    }
    exact_space <- !isTRUE(units$free) && is.null(stratum) &&
      n_u >= 2L && n_u <= 8L && equal_unit_sizes(units$id)
    if (exact_space) {
      perms <- all_unit_perms(units$id)
      n_eval <- length(perms)
      Fcol <- numeric(n_eval)
      for (b in seq_len(n_eval)) {
        Fcol[b] <- permuted_f(setup, perms[[b]], part, f_info, tm)
      }
      if (n_eval <= nperm) {
        Fperm[seq_len(n_eval), tm] <- Fcol
      } else {
        Fperm[, tm] <- Fcol[seq_len(nperm)]
      }
      obs <- Fobs[[tm]]
      unique_perms[tm] <- length(unique(round(Fcol, 8)))
      if (is.na(obs)) {
        p[tm] <- NA_real_
      } else {
        n_ge[tm] <- sum(f_ge_obs(Fcol, obs))
        p[tm] <- n_ge[tm] / n_eval
      }
      next
    }
    for (b in seq_len(nperm)) {
      perm <- if (isTRUE(units$free)) {
        sample.int(nrow(G))
      } else {
        shuffle_units(units$id, within = stratum)
      }
      Fperm[b, tm] <- permuted_f(setup, perm, part, f_info, tm)
    }
    unique_perms[tm] <- length(unique(round(Fperm[, tm], 8)))
    obs <- Fobs[[tm]]
    if (is.na(obs)) {
      p[tm] <- NA_real_
    } else {
      n_ge[tm] <- sum(f_ge_obs(Fperm[, tm], obs))
      p[tm] <- (n_ge[tm] + 1) / (nperm + 1)
    }
  }
  list(p = p, unique = unique_perms, Fperm = Fperm, Fobs = Fobs, n_ge = n_ge)
}

#' Monte Carlo p-values from the asymptotic permutation distribution
#'
#' Anderson & Robinson (2003): under the null hypothesis the pseudo-*F*
#' is asymptotically a ratio of weighted sums of chi-squared variables,
#' \deqn{F = \frac{\sum_k \lambda_k \chi^2_{\nu_1,k} / \nu_1}
#'               {\sum_k \lambda_k \chi^2_{\nu_2,k} / \nu_2},}
#' where \eqn{\nu_1, \nu_2} are the numerator and denominator df and
#' the weights \eqn{\lambda_k} are the positive eigenvalues of the
#' denominator's sum-of-squares matrix (the residual, or the nested or
#' interaction term named by the EMS). Draws are made from that
#' distribution. Quasi-*F* tests get `NA`: they have no single
#' denominator from which to take the weights.
#'
#' @keywords internal
monte_carlo_p <- function(G, part, f_info, nsim = 999, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  terms <- names(f_info)
  p <- setNames(rep(NA_real_, length(terms)), terms)
  for (tm in terms) {
    info <- f_info[[tm]]
    if (isTRUE(info$quasi) || is.na(info$F) || is.na(info$denominator)) next
    Q_den <- if (identical(info$denominator, "Residual")) {
      part$Q_res
    } else {
      part$Q[[info$denominator]]
    }
    if (is.null(Q_den) || !ncol(Q_den)) next
    S <- crossprod(Q_den, G %*% Q_den)
    lam <- eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values
    lam <- lam[lam > max(lam) * 1e-10]
    if (!length(lam)) next
    nu1 <- info$df_num
    nu2 <- info$df_den
    k <- length(lam)
    num <- matrix(stats::rchisq(nsim * k, nu1), nsim, k) %*% lam / nu1
    den <- matrix(stats::rchisq(nsim * k, nu2), nsim, k) %*% lam / nu2
    Fsim <- as.numeric(num / den)
    p[tm] <- (sum(f_ge_obs(Fsim, info$F)) + 1) / (nsim + 1)
  }
  list(p = p, nsim = nsim)
}

#' Parametric (tabled F) p-values
#' @keywords internal
parametric_p <- function(f_info) {
  vapply(f_info, function(info) {
    if (is.na(info$F) || is.na(info$df_num) || is.na(info$df_den) ||
        info$df_num <= 0 || info$df_den <= 0) {
      return(NA_real_)
    }
    stats::pf(info$F, info$df_num, info$df_den, lower.tail = FALSE)
  }, numeric(1))
}
