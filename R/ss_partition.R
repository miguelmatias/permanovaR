#' Partition sums of squares in resemblance space
#'
#' Type I is sequential. Type II is extra SS given other terms that do
#' not contain the term. Type III is partial extra SS given every other
#' term (sum-to-zero coding).
#'
#' @keywords internal
partition_ss <- function(G, design, mat, ss_type = 3, contrasts = NULL) {
  ss_type <- as.integer(ss_type)
  if (!ss_type %in% 1:3) {
    stop("ss_type must be 1, 2 or 3.", call. = FALSE)
  }
  contr <- if (ss_type == 3) "contr.sum" else (contrasts %||% "contr.sum")
  X_list <- term_model_matrices(design, mat, contrasts = contr)
  term_names <- names(design$terms)
  n <- nrow(G)
  X0 <- intercept_matrix(n)
  fit0 <- qr_hat_ss(G, X0)
  ss_int <- fit0$ss
  ss_total <- sum(diag(G))

  ss <- named_zeros(term_names)
  df <- setNames(integer(length(term_names)), term_names)
  Q_list <- list()
  rank_full <- fit0$rank

  if (ss_type == 1L) {
    Q_cum <- fit0$Q
    X_cum <- X0
    for (nm in term_names) {
      X_add <- X_list[[nm]]
      X_new <- cbind(X_cum, X_add)
      fit <- qr_hat_ss(G, X_new)
      Q_extra <- orthogonalize_to(fit$Q, Q_cum)
      df[nm] <- ncol(Q_extra)
      ss[nm] <- projection_ss(G, Q_extra)
      Q_list[[nm]] <- Q_extra
      Q_cum <- if (ncol(Q_extra)) cbind(Q_cum, Q_extra) else Q_cum
      X_cum <- X_new
      rank_full <- fit$rank
    }
    Q_full <- Q_cum
  } else {
    X_full <- cbind(X0, cbind_terms(X_list, term_names))
    fit_full <- qr_hat_ss(G, X_full)
    Q_full <- fit_full$Q
    rank_full <- fit_full$rank
    for (nm in term_names) {
      # Type II: SS(T | terms not containing T). The reference model drops
      # the terms that contain T; the reduced model also drops T.
      # Type III: SS(T | every other term), reference = full model.
      if (ss_type == 2L) {
        keep_ref <- setdiff(term_names, containing_terms(nm, design))
        fit_ref <- qr_hat_ss(G, cbind(X0, cbind_terms(X_list, keep_ref)))
      } else {
        keep_ref <- term_names
        fit_ref <- fit_full
      }
      keep <- setdiff(keep_ref, nm)
      X_red <- cbind(X0, cbind_terms(X_list, keep))
      fit_red <- qr_hat_ss(G, X_red)
      ss[nm] <- fit_ref$ss - fit_red$ss
      Q_extra <- orthogonalize_to(fit_ref$Q, fit_red$Q)
      df[nm] <- ncol(Q_extra)
      Q_list[[nm]] <- Q_extra
    }
  }

  # intercept is not part of the PERMANOVA table (centred G has no intercept SS)
  # With centred G, tr(H0 G H0) is ~0.
  df_res <- n - rank_full
  if (df_res < 0) df_res <- 0L
  Q_res <- orthogonalize_to(diag(n), Q_full)
  # Residual SS comes from the full model. Partial (Type II/III) SS do not
  # add up to the model SS when the design is unbalanced, so
  # ss_total - sum(ss) would be wrong there.
  ss_res <- if (ncol(Q_res)) projection_ss(G, Q_res) else 0

  list(
    terms = term_names,
    ss = ss,
    df = df,
    ss_res = as.numeric(ss_res),
    df_res = as.integer(df_res),
    ss_total = as.numeric(ss_total),
    df_total = as.integer(n - 1L),
    Q = Q_list,
    Q_full = Q_full,
    Q_res = Q_res,
    X_list = X_list,
    ss_type = ss_type
  )
}

#' Terms that contain `term` (higher-order relatives)
#' @keywords internal
containing_terms <- function(term, design) {
  facs <- design$terms[[term]]$factors
  out <- character()
  for (nm in names(design$terms)) {
    if (nm == term) next
    other <- design$terms[[nm]]$factors
    if (length(facs) < length(other) && all(facs %in% other)) {
      out <- c(out, nm)
    }
  }
  out
}

#' Recompute a single-term SS from a (possibly permuted) Gower matrix
#' @keywords internal
term_ss_from_Q <- function(G, Q) {
  projection_ss(G, Q)
}
