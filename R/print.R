#' @export
print.permanovaR <- function(x, digits = 4, ...) {
  cat("PERMANOVA\n")
  cat("Sums of squares type: ", ss_type_label(x$ss_type), "\n", sep = "")
  cat("Fixed effects sum to zero for mixed terms: ",
      if (isTRUE(x$restricted_ems)) "Yes" else "No", "\n", sep = "")
  cat("Permutation method: ", perm_method_label(x$perm_method), "\n", sep = "")
  cat("Number of permutations: ", x$permutations, "\n\n", sep = "")

  tab <- x$aov
  show <- data.frame(
    df = tab$df,
    SS = round(tab$SS, digits),
    MS = round(tab$MS, digits),
    `Pseudo-F` = round(tab$PseudoF, digits),
    `P(perm)` = format_p(tab$P),
    `Unique perms` = tab$UniquePerms,
    check.names = FALSE,
    row.names = tab$Source
  )
  if (!is.null(tab$P_MC)) {
    show[["P(MC)"]] <- format_p(tab$P_MC)
  }
  # Leave cells with no value blank, as PRIMER does, rather than "NA".
  shown <- format(show)
  shown[is.na(show)] <- ""
  print(shown)
  cat("\nExpected mean squares\n")
  for (nm in names(x$ems_text)) {
    cat(sprintf("  %-20s %s\n", nm, x$ems_text[[nm]]))
  }
  cat("\nConstruction of pseudo-F\n")
  for (nm in names(x$f_text)) {
    extra <- if (isTRUE(x$f_info[[nm]]$quasi)) "" else
      sprintf("   (df = %s, %s)", x$f_info[[nm]]$df_num,
              x$f_info[[nm]]$df_den)
    cat(sprintf("  %-20s %s%s\n", nm, x$f_text[[nm]], extra))
  }
  cat("\nEstimates of components of variation\n")
  cmp <- x$components
  cmp_print <- data.frame(
    Estimate = round(cmp$Estimate, digits),
    Sq.root = round(cmp$Sq.root, digits),
    row.names = cmp$Source
  )
  if (!all(is.na(cmp$Percent))) {
    cmp_print$Percent <- round(cmp$Percent, 2)
  }
  print(cmp_print)
  invisible(x)
}

#' @keywords internal
ss_type_label <- function(type) {
  switch(as.character(type),
         "1" = "Type I (sequential)",
         "2" = "Type II (hierarchical)",
         "3" = "Type III (partial)",
         as.character(type))
}

#' @keywords internal
perm_method_label <- function(method) {
  switch(method,
         reduced = "Permutation of residuals under a reduced model",
         raw = "Unrestricted permutation of raw data",
         full = "Permutation of residuals under a full model",
         method)
}

#' @export
print.mspermdisp <- function(x, digits = 4, ...) {
  cat("PERMDISP\n")
  cat("Centroid: ", x$centroid_type, "\n", sep = "")
  cat("Number of permutations: ", x$permutations, "\n\n", sep = "")
  print(round_df(x$aov, digits))
  cat("\nMean distance to centroid\n")
  print(round(x$mean_distance, digits))
  if (!is.null(x$pairwise)) {
    cat("\nPairwise comparisons\n")
    print(x$pairwise, digits = digits)
  }
  invisible(x)
}

#' @export
print.mspco <- function(x, digits = 4, ...) {
  cat("Principal coordinates (PCO)\n")
  eig <- x$eigenvalues
  pct <- 100 * eig / sum(abs(eig))
  tab <- data.frame(
    Eigenvalue = round(eig, digits),
    Percent = round(pct, 2),
    Cumul = round(cumsum(pct), 2)
  )
  print(utils::head(tab, x$printed_axes %||% 10L))
  cat("\nScores are in $scores (", nrow(x$scores), " x ",
      ncol(x$scores), ")\n", sep = "")
  invisible(x)
}

#' @export
print.msdistlm <- function(x, digits = 4, ...) {
  cat("DISTLM\n")
  cat("Selection: ", x$selection, "   Criterion: ", x$criterion, "\n\n",
      sep = "")
  if (!is.null(x$marginal)) {
    cat("Marginal tests\n")
    print(round_df(x$marginal, digits))
    cat("\n")
  }
  if (!is.null(x$sequential)) {
    cat("Sequential / selected model\n")
    print(round_df(x$sequential, digits))
    cat("\n")
  }
  cat(sprintf("Overall R2 = %.4f   adj-R2 = %.4f\n",
              x$r2, x$adj_r2))
  invisible(x)
}

#' @export
print.msdbrda <- function(x, digits = 4, ...) {
  cat("dbRDA\n")
  eig <- x$eigenvalues
  pct <- 100 * eig / max(sum(pmax(eig, 0)), 1e-12)
  tab <- data.frame(
    Eigenvalue = round(eig, digits),
    Percent = round(pct, 2),
    Cumul = round(cumsum(pct), 2)
  )
  print(utils::head(tab, 10L))
  cat("\nConstrained scores in $scores; biplot in $biplot\n")
  invisible(x)
}

#' @export
print.mscap <- function(x, digits = 4, ...) {
  cat("Canonical analysis of principal coordinates (CAP)\n")
  cat("m (PCO axes) = ", x$m, "\n", sep = "")
  if (!is.null(x$allocation)) {
    cat(sprintf("Leave-one-out allocation success = %.1f%%\n",
                100 * x$allocation$correct))
  }
  if (!is.null(x$canonical_cor)) {
    cat("Squared canonical correlations: ",
        paste(formatC(x$canonical_cor^2, digits = digits, format = "f"),
              collapse = "  "), "\n", sep = "")
  }
  if (!is.null(x$trace)) {
    cat(sprintf("Trace statistic (sum of squared canonical correlations) = %.4f   P(perm) = %s\n",
                x$trace, format_p(x$p)))
  }
  if (!is.null(x$confusion)) {
    cat("\nLeave-one-out confusion matrix\n")
    print(x$confusion)
  }
  invisible(x)
}

#' @export
print.mspairwise <- function(x, digits = 4, ...) {
  cat("Pairwise PERMANOVA\n")
  if (!is.null(x$within)) {
    cat("Within: ", paste(x$within, collapse = ", "), "\n", sep = "")
  }
  print(round_df(x$table, digits))
  invisible(x)
}

#' @keywords internal
round_df <- function(df, digits) {
  out <- df
  for (j in seq_along(out)) {
    if (is.numeric(out[[j]])) {
      out[[j]] <- round(out[[j]], digits)
    }
  }
  out
}
