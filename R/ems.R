#' Expected mean squares
#'
#' Balanced designs use the restricted Cornfield–Tukey rules (fixed
#' effects sum to zero), or the unrestricted ones when
#' `restricted = FALSE`. Unbalanced designs use quadratic-form
#' coefficients \eqn{\mathrm{tr}(Q_i Z_u Z_u') / \mathrm{df}_i}, which
#' correspond to the unrestricted mixed model; `restricted` is ignored
#' there.
#'
#' @keywords internal
expected_mean_squares <- function(design, mat, part, restricted = TRUE) {
  term_names <- c(names(design$terms), "Residual")
  n_comp <- length(term_names)
  C <- matrix(0, n_comp, n_comp,
              dimnames = list(term_names, term_names))
  if (isTRUE(mat$balanced)) {
    C <- ems_cornfield_tukey(design, mat, restricted = restricted)
  } else {
    C <- ems_quadratic(design, mat, part)
  }
  C
}

#' Restricted Cornfield–Tukey EMS coefficients
#'
#' Coefficient of component U in E(MS_T) is zero unless the factors of
#' T are a subset of those of U. Under the restricted model it is also
#' zero if any factor in U \\ T is fixed. Otherwise it equals
#' n_rep * product of per-parent levels of factors not in U.
#'
#' @keywords internal
ems_cornfield_tukey <- function(design, mat, restricted = TRUE) {
  terms <- design$terms
  labels <- c(names(terms), "Residual")
  C <- matrix(0, length(labels), length(labels),
              dimnames = list(labels, labels))
  n_rep <- mat$n_rep
  all_facs <- names(design$specs)
  fac_only <- all_facs[vapply(all_facs, function(f)
    identical(design$specs[[f]]$kind, "factor"), logical(1))]

  factor_set <- function(lab) {
    if (identical(lab, "Residual")) {
      return(character())
    }
    as.character(terms[[lab]]$factors)
  }
  is_fixed_fac <- function(f) {
    identical(design$specs[[f]]$type, "fixed")
  }

  for (tlab in labels) {
    Tset <- factor_set(tlab)
    for (ulab in labels) {
      if (identical(ulab, "Residual")) {
        C[tlab, ulab] <- 1
        next
      }
      Uset <- factor_set(ulab)
      if (identical(tlab, "Residual")) {
        C[tlab, ulab] <- 0
        next
      }
      if (!all(Tset %in% Uset)) {
        C[tlab, ulab] <- 0
        next
      }
      extra <- setdiff(Uset, Tset)
      if (restricted && length(extra) && any(vapply(extra, is_fixed_fac, logical(1)))) {
        C[tlab, ulab] <- 0
        next
      }
      others <- setdiff(fac_only, Uset)
      coef <- n_rep
      for (f in others) {
        coef <- coef * mat$per_parent_levels[[f]]
      }
      C[tlab, ulab] <- coef
    }
  }
  C
}

#' Unbalanced EMS via quadratic forms
#'
#' @keywords internal
ems_quadratic <- function(design, mat, part) {
  terms <- c(names(design$terms), "Residual")
  C <- matrix(0, length(terms), length(terms),
              dimnames = list(terms, terms))
  n <- mat$n
  Q_proj <- list()
  for (nm in names(design$terms)) {
    Q <- part$Q[[nm]]
    if (is.null(Q) || !ncol(Q)) {
      Q_proj[[nm]] <- matrix(0, n, n)
    } else {
      Q_proj[[nm]] <- tcrossprod(Q)
    }
  }
  Q_proj[["Residual"]] <- if (!is.null(part$Q_res) && ncol(part$Q_res)) {
    tcrossprod(part$Q_res)
  } else {
    diag(n) - tcrossprod(part$Q_full)
  }

  ZZt <- list()
  for (nm in names(design$terms)) {
    if (identical(design$terms[[nm]]$kind, "covariate")) {
      z <- scale(as.numeric(mat$groups[[design$terms[[nm]]$factors]]),
                 center = TRUE, scale = FALSE)
      ZZt[[nm]] <- tcrossprod(z)
    } else {
      Z <- incidence_matrix(mat$term_groups[[nm]])
      ZZt[[nm]] <- tcrossprod(Z)
    }
  }
  ZZt[["Residual"]] <- diag(n)

  # A fixed term other than T contributes nothing to E(MS_T): with
  # sum-to-zero coding its effects lie in col(X_U), which the Type III
  # projector Q_T annihilates. Using the raw incidence Z_U here would
  # wrongly add lower-order (main-effect) space and turn fixed
  # interactions into denominators. Only random terms enter via
  # tr(Q_T Z_U Z_U') (and T's own fixed component, for estimation).
  is_fixed_term <- function(lab) {
    !identical(lab, "Residual") &&
      !identical(design$terms[[lab]]$type, "random")
  }
  df <- c(part$df, Residual = part$df_res)
  for (tlab in terms) {
    df_t <- df[[tlab]]
    if (is.na(df_t) || df_t <= 0) next
    Qt <- Q_proj[[tlab]]
    for (ulab in terms) {
      if (!identical(ulab, tlab) && is_fixed_term(ulab)) {
        C[tlab, ulab] <- 0
        next
      }
      C[tlab, ulab] <- sum(Qt * ZZt[[ulab]]) / df_t
    }
  }
  C
}

#' Format an EMS row the way PRIMER does
#' @keywords internal
format_ems_row <- function(coefs, restricted = TRUE) {
  nms <- names(coefs)
  pieces <- character()
  for (i in seq_along(coefs)) {
    a <- coefs[i]
    if (abs(a) < 1e-10) next
    lab <- nms[i]
    tag <- if (identical(lab, "Residual")) {
      "V(Res)"
    } else if (grepl("covariate", lab, ignore.case = TRUE)) {
      paste0("S(", lab, ")")
    } else {
      # random vs fixed decided by caller via names attribute
      prefix <- attr(coefs, "kind")[i] %||% attr(coefs, "kinds")[lab]
      prefix <- prefix %||% "V"
      paste0(prefix, "(", lab, ")")
    }
    if (abs(a - 1) < 1e-8) {
      pieces <- c(pieces, paste0("1*", tag))
    } else {
      pieces <- c(pieces, sprintf("%s*%s",
                                  format(round(a, 4), nsmall = 0), tag))
    }
  }
  if (!length(pieces)) "0" else paste(pieces, collapse = " + ")
}

#' @keywords internal
component_kind <- function(design) {
  kinds <- c(vapply(design$terms, function(tm) {
    if (identical(tm$type, "random")) "V" else "S"
  }, character(1)), Residual = "V")
  names(kinds) <- c(names(design$terms), "Residual")
  kinds
}
