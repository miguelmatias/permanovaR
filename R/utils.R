#' @keywords internal
`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
}

#' @keywords internal
is_dist <- function(x) {
  inherits(x, "dist") ||
    (is.matrix(x) && isSymmetric(unname(as.matrix(x))) &&
       all(abs(diag(as.matrix(x))) < .Machine$double.eps^0.5, na.rm = TRUE))
}

#' @keywords internal
as_dist_matrix <- function(x) {
  if (inherits(x, "dist")) {
    return(as.matrix(x))
  }
  x <- as.matrix(x)
  if (nrow(x) != ncol(x)) {
    stop("Distance matrix must be square.", call. = FALSE)
  }
  storage.mode(x) <- "double"
  x
}

#' @keywords internal
center_hat <- function(n) {
  diag(n) - matrix(1 / n, n, n)
}

#' @keywords internal
qr_hat_ss <- function(G, X) {
  X <- as.matrix(X)
  n <- nrow(G)
  if (!nrow(X) || !ncol(X)) {
    return(list(ss = 0, rank = 0L, Q = matrix(0, n, 0)))
  }
  if (nrow(X) != n) {
    stop("Design matrix and Gower matrix have incompatible sizes.", call. = FALSE)
  }
  qr_x <- qr(X, tol = 1e-10)
  r <- qr_x$rank
  if (r < 1L) {
    return(list(ss = 0, rank = 0L, Q = matrix(0, n, 0)))
  }
  Q <- qr.Q(qr_x)[, seq_len(r), drop = FALSE]
  ss <- sum(diag(crossprod(Q, G %*% Q)))
  list(ss = as.numeric(ss), rank = as.integer(r), Q = Q)
}

#' @keywords internal
projection_ss <- function(G, Q) {
  if (is.null(Q) || !ncol(Q)) {
    return(0)
  }
  as.numeric(sum(diag(crossprod(Q, G %*% Q))))
}

#' @keywords internal
orthogonalize_to <- function(Q_new, Q_old, tol = 1e-8) {
  if (is.null(Q_new) || !ncol(Q_new)) {
    return(Q_new)
  }
  if (!is.null(Q_old) && ncol(Q_old)) {
    Q_new <- Q_new - Q_old %*% crossprod(Q_old, Q_new)
  }
  nrms <- sqrt(colSums(Q_new * Q_new))
  keep <- nrms > tol
  if (!any(keep)) {
    return(matrix(0, nrow(Q_new), 0))
  }
  Q_new <- Q_new[, keep, drop = FALSE]
  sv <- svd(Q_new, nv = 0)
  r <- sum(sv$d > tol * sv$d[1])
  if (r < 1L) {
    return(matrix(0, nrow(Q_new), 0))
  }
  sv$u[, seq_len(r), drop = FALSE]
}

#' @keywords internal
is_balanced_cells <- function(groups) {
  if (!length(groups)) {
    return(TRUE)
  }
  tab <- table(groups)
  length(unique(as.integer(tab))) == 1L
}

#' @keywords internal
factor_levels_n <- function(x) {
  nlevels(as.factor(x))
}

#' @keywords internal
safe_sqrt <- function(x) {
  x <- as.numeric(x)
  out <- rep(NA_real_, length(x))
  ok <- !is.na(x) & x >= 0
  out[ok] <- sqrt(x[ok])
  out
}

#' @keywords internal
format_p <- function(p) {
  ifelse(is.na(p), NA_character_, format.pval(p, digits = 3, eps = 1e-3))
}

#' @keywords internal
term_contains <- function(term, other) {
  all(other %in% term)
}

#' @keywords internal
set_equal <- function(a, b) {
  setequal(as.character(a), as.character(b))
}

#' @keywords internal
named_zeros <- function(nms) {
  setNames(numeric(length(nms)), nms)
}

#' @keywords internal
match_names <- function(x, data) {
  missing <- setdiff(x, names(data))
  if (length(missing)) {
    stop("Variable(s) not found in data: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  invisible(TRUE)
}

#' @keywords internal
as_factor_df <- function(data, vars) {
  out <- data[vars]
  for (v in vars) {
    if (!is.numeric(out[[v]]) || is.factor(out[[v]])) {
      out[[v]] <- droplevels(as.factor(out[[v]]))
    }
  }
  out
}

#' @keywords internal
interaction_id <- function(data, vars) {
  if (!length(vars)) {
    return(factor(rep(1L, nrow(data))))
  }
  interaction(data[vars], drop = TRUE, lex.order = TRUE)
}

#' @keywords internal
incidence_matrix <- function(groups) {
  groups <- droplevels(as.factor(groups))
  model.matrix(~ groups - 1, contrasts.arg = list(groups = "contr.treatment"))
}

#' @keywords internal
check_square_n <- function(n, data) {
  if (!is.null(data) && nrow(data) != n) {
    stop("Number of observations in 'data' (", nrow(data),
         ") does not match the resemblance matrix (", n, ").", call. = FALSE)
  }
}
