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

#' Reduced-model Q for a term
#'
#' Fit every term except the tested term and its descendants (nested
#' children / higher-order relatives). Residualising the denominator
#' itself makes nested tests too liberal.
#'
#' @keywords internal
reduced_Q <- function(term, part, design = NULL) {
  drop <- term
  if (!is.null(design)) {
    drop <- c(drop, containing_terms(term, design))
  }
  others <- setdiff(names(part$Q), drop)
  if (!length(others)) {
    return(matrix(0, nrow(part$Q_full), 0))
  }
  Qs <- part$Q[others]
  Qs <- Qs[vapply(Qs, ncol, integer(1)) > 0]
  if (!length(Qs)) {
    return(matrix(0, nrow(part$Q_full), 0))
  }
  do.call(cbind, Qs)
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
    units <- permutable_units(tm, f_info, design, mat, restricted = restricted)
    Qred <- switch(
      method,
      raw = matrix(0, nrow(G), 0),
      reduced = reduced_Q(tm, part, design),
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
      permutation_stratum(tm, design, mat)
    } else {
      NULL
    }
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
        Gp <- permute_g(G_use, perms[[b]])
        if (method != "raw") {
          Gp <- Gp + G_fit
        }
        Fcol[b] <- evaluate_f(Gp, part, f_info[tm])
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
      Gp <- permute_g(G_use, perm)
      if (method != "raw") {
        Gp <- Gp + G_fit
      }
      Fperm[b, tm] <- evaluate_f(Gp, part, f_info[tm])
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
