#' Construct pseudo-F ratios from EMS
#'
#' Finds an exact denominator MS whose EMS matches the numerator EMS
#' after the tested component is removed. Falls back to a Satterthwaite
#' linear combination when no single term matches.
#'
#' @keywords internal
construct_pseudo_f <- function(ems, ms, df) {
  terms <- setdiff(rownames(ems), "Residual")
  out <- lapply(terms, function(tm) {
    pair_denominator(tm, ems, ms, df)
  })
  names(out) <- terms
  out
}

#' @keywords internal
pair_denominator <- function(term, ems, ms, df) {
  df_t <- unname(df[[term]])
  if (is.na(df_t) || df_t <= 0) {
    # A term with no df has no test. Its EMS row is all zero, which would
    # otherwise "match" any other all-zero row as a denominator.
    return(list(term = term, numerator = term, denominator = NA_character_,
                num_coef = 1, den_terms = numeric(), quasi = FALSE,
                F = NA_real_, df_num = df_t, df_den = NA_real_))
  }
  target <- ems[term, ]
  target[term] <- 0
  others <- usable_terms(setdiff(rownames(ems), term), df)
  exact <- NULL
  for (ot in others) {
    cand <- ems[ot, ]
    if (length(cand) != length(target)) next
    if (max(abs(cand - target)) < 1e-6) {
      exact <- ot
      break
    }
  }
  ms_num <- unname(ms[[term]])
  df_num <- unname(df[[term]])
  if (!is.null(exact)) {
    ms_den <- unname(ms[[exact]])
    df_den <- unname(df[[exact]])
    Fval <- if (is.na(ms_den) || ms_den <= 0 || is.na(ms_num)) {
      NA_real_
    } else {
      ms_num / ms_den
    }
    return(list(
      term = term,
      numerator = term,
      denominator = exact,
      num_coef = 1,
      den_terms = setNames(1, exact),
      quasi = FALSE,
      F = Fval,
      df_num = df_num,
      df_den = df_den
    ))
  }
  satterthwaite_f(term, ems, ms, df, target)
}

#' Satterthwaite quasi-F when no exact denominator exists
#'
#' Solve `ems[-term, ] %*% w = target` for a linear combination of the
#' remaining mean squares.
#'
#' @keywords internal
satterthwaite_f <- function(term, ems, ms, df, target) {
  others <- usable_terms(setdiff(rownames(ems), term), df)
  A <- t(ems[others, , drop = FALSE])
  # include only components that appear in the target
  keep_comp <- which(abs(target) > 1e-10 | colSums(abs(ems[others, , drop = FALSE])) > 1e-10)
  if (!length(keep_comp)) {
    return(list(term = term, numerator = term, denominator = NA_character_,
                num_coef = 1, den_terms = numeric(), quasi = TRUE,
                F = NA_real_, df_num = unname(df[[term]]), df_den = NA_real_))
  }
  fit <- try(stats::lsfit(A, target, intercept = FALSE), silent = TRUE)
  if (inherits(fit, "try-error")) {
    w <- setNames(rep(0, length(others)), others)
  } else {
    w <- setNames(as.numeric(fit$coefficients), others)
    w[abs(w) < 1e-10] <- 0
  }
  ms_den <- sum(w * ms[others])
  ms_num <- unname(ms[[term]])
  Fval <- if (is.na(ms_den) || ms_den <= 0 || is.na(ms_num)) NA_real_ else ms_num / ms_den
  # Satterthwaite df
  num <- ms_den^2
  den <- sum((w^2) * (ms[others]^2) / pmax(df[others], 1e-12))
  df_den <- if (den <= 0) NA_real_ else num / den
  list(
    term = term,
    numerator = term,
    denominator = paste(sprintf("%g*%s", w[w != 0], names(w)[w != 0]),
                        collapse = " + "),
    num_coef = 1,
    den_terms = w[w != 0],
    quasi = TRUE,
    F = Fval,
    df_num = unname(df[[term]]),
    df_den = df_den
  )
}

#' Terms with positive df (the only ones that can form a denominator)
#' @keywords internal
usable_terms <- function(terms, df) {
  terms[vapply(terms, function(tm) {
    d <- df[[tm]]
    !is.null(d) && !is.na(d) && d > 0
  }, logical(1))]
}

#' @keywords internal
ms_vector <- function(part) {
  ms <- part$ss / pmax(part$df, 1e-12)
  ms[part$df <= 0] <- NA_real_
  ms_res <- if (part$df_res <= 0) NA_real_ else part$ss_res / part$df_res
  c(ms, Residual = ms_res)
}

#' @keywords internal
df_vector <- function(part) {
  c(part$df, Residual = part$df_res)
}

#' Evaluate F for a (possibly permuted) Gower matrix using stored Q
#' @keywords internal
evaluate_f <- function(G, part, f_info) {
  vapply(names(f_info), function(tm) {
    info <- f_info[[tm]]
    if (is.na(info$df_num) || info$df_num <= 0 ||
        (!isTRUE(info$quasi) && is.na(info$denominator))) {
      return(NA_real_)
    }
    ss_num <- term_ss_from_Q(G, part$Q[[tm]])
    df_num <- info$df_num
    ms_num <- if (df_num <= 0) NA_real_ else ss_num / df_num
    if (isTRUE(info$quasi)) {
      ms_den <- 0
      for (dn in names(info$den_terms)) {
        if (identical(dn, "Residual")) {
          ss_d <- residual_ss_from_part(G, part)
          df_d <- part$df_res
        } else {
          ss_d <- term_ss_from_Q(G, part$Q[[dn]])
          df_d <- part$df[[dn]]
        }
        ms_d <- if (df_d <= 0) 0 else ss_d / df_d
        ms_den <- ms_den + info$den_terms[[dn]] * ms_d
      }
    } else if (identical(info$denominator, "Residual")) {
      ss_d <- residual_ss_from_part(G, part)
      df_d <- part$df_res
      ms_den <- if (df_d <= 0) NA_real_ else ss_d / df_d
    } else {
      dn <- info$denominator
      ss_d <- term_ss_from_Q(G, part$Q[[dn]])
      df_d <- part$df[[dn]]
      ms_den <- if (df_d <= 0) NA_real_ else ss_d / df_d
    }
    if (is.na(ms_num) || is.na(ms_den) || ms_den <= 0) NA_real_ else ms_num / ms_den
  }, numeric(1))
}

#' Residual SS of a (possibly permuted) Gower matrix under the full model
#' @keywords internal
residual_ss_from_part <- function(G, part) {
  if (is.null(part$Q_res) || !ncol(part$Q_res)) return(0)
  max(term_ss_from_Q(G, part$Q_res), 0)
}
